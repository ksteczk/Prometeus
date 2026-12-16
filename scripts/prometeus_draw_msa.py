#!/usr/bin/env python3
"""Standalone publication-ready DOCX alignment figure generator for Prometeus FASTA exports.

Depends only on the Python standard library and ``python-docx`` (no Prometeus or Qt imports).
Supports Prometeus ``>sele`` control rows with linear (``X``) and non-linear/permuted (``x``)
figure blocks, optional ``>sse`` secondary-structure tracks, conservation highlighting,
catalytic residue highlighting, consensus tracks (``hydroph`` / ``polar``), and landscape layout.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
import sys

try:
    from docx import Document
    from docx.enum.section import WD_ORIENT
    from docx.enum.style import WD_STYLE_TYPE
    from docx.enum.text import WD_COLOR_INDEX, WD_LINE_SPACING
    from docx.shared import Pt, RGBColor
except ImportError as exc:  # pragma: no cover - runtime guard for standalone CLI users
    raise SystemExit(
        "Missing dependency 'python-docx'. Install it with: pip install python-docx"
    ) from exc


_HYDROPHOBIC = frozenset("AVFPMILSTYHCNQWG")
_POLAR = frozenset("CDEHKNQRSTYW")
_SELE_CHARS = frozenset("Xx-_.")
_GAP_CHARS = frozenset("-._")


@dataclass
class DrawMsaOptions:
    """Configuration options mirroring Prometeus DOCX export and draw_msa.py."""

    threshold: float = 0.8
    ignore_gaps: bool = False
    color_mode: str = "conservation"  # "conservation" | "bw"
    include_sse: bool = True
    include_consensus_rows: bool = True
    include_sele: bool = False
    catalytic_spec: str = ""  # Format: "123:EDH;201:KR" (1-based FASTA column)
    landscape: bool = False
    font_size_pt: float = 6.0
    full_names: bool = False


@dataclass
class ParsedAlignment:
    """Normalized FASTA records and extracted block definitions."""

    sele_seq: str | None
    block_items: list[tuple[int, int, bool]]  # (start_col, end_col, is_nonlinear)
    sse_rows: list[tuple[str, str]]
    seq_rows: list[tuple[str, str]]
    num_cols: int


def parse_catalytic_spec(spec: str) -> dict[int, set[str]]:
    """Parse ``'123:EDH;201:KR'`` into 0-based column -> uppercase residue set."""
    out: dict[int, set[str]] = {}
    for entry in spec.split(";"):
        part = entry.strip()
        if not part or ":" not in part:
            continue
        col_str, res_str = part.split(":", 1)
        try:
            col_1based = int(col_str.strip())
        except ValueError:
            continue
        letters = {ch.upper() for ch in res_str.strip() if ch.isalpha()}
        if letters and col_1based >= 1:
            out[col_1based - 1] = letters
    return out


def parse_selection_blocks(sele_seq: str) -> list[tuple[int, int, bool]]:
    """Split a ``sele`` control string into contiguous ``(b0, b1, is_nonlinear)`` blocks."""
    blocks: list[tuple[int, int, bool]] = []
    cur_start: int | None = None
    cur_is_nl: bool | None = None
    for idx, ch in enumerate(sele_seq):
        if ch == "X":
            kind: bool | None = False
        elif ch == "x":
            kind = True
        else:
            kind = None
        if kind != cur_is_nl:
            if cur_start is not None and cur_is_nl is not None:
                blocks.append((cur_start, idx, cur_is_nl))
            cur_start = idx if kind is not None else None
            cur_is_nl = kind
    if cur_start is not None and cur_is_nl is not None:
        blocks.append((cur_start, len(sele_seq), cur_is_nl))
    return blocks


def _is_sse_header(rec_id: str) -> bool:
    low = rec_id.lower()
    return low == "sse" or low.startswith(("sse_", "sse-", "sse:"))


def parse_fasta(fasta_path: str | Path, *, full_names: bool = False) -> ParsedAlignment:
    """Read and validate an aligned FASTA file with optional ``>sele`` and ``>sse`` rows."""
    text = Path(fasta_path).read_text(encoding="utf-8-sig")
    raw_records: list[tuple[str, str]] = []
    cur_header: str | None = None
    cur_chunks: list[str] = []

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_header is not None:
                raw_records.append((cur_header, "".join(cur_chunks)))
            cur_header = line[1:].strip()
            cur_chunks = []
        else:
            if cur_header is None:
                raise ValueError(f"Sequence data found before first '>' header in {fasta_path}")
            cur_chunks.append("".join(line.split()))

    if cur_header is not None:
        raw_records.append((cur_header, "".join(cur_chunks)))

    if not raw_records:
        raise ValueError(f"No FASTA records found in {fasta_path}")

    max_len = max(len(seq) for _h, seq in raw_records)
    if max_len == 0:
        raise ValueError(f"All FASTA sequences are empty in {fasta_path}")

    padded: list[tuple[str, str, str]] = []
    for header, seq in raw_records:
        rec_id = header if full_names else (header.split(None, 1)[0] if header else "unnamed")
        padded_seq = seq.ljust(max_len, "-")
        padded.append((header, rec_id, padded_seq))

    sele_seq: str | None = None
    remaining = padded
    first_header, first_id, first_seq = padded[0]
    first_short = first_header.split(None, 1)[0].lower() if first_header else ""
    if first_short == "sele" or (first_seq and set(first_seq).issubset(_SELE_CHARS)):
        sele_seq = first_seq
        remaining = padded[1:]

    block_items = parse_selection_blocks(sele_seq) if sele_seq is not None else []
    if not block_items:
        block_items = [(0, max_len, False)]

    sse_rows: list[tuple[str, str]] = []
    seq_rows: list[tuple[str, str]] = []
    for header, rec_id, seq in remaining:
        short_id = header.split(None, 1)[0] if header else rec_id
        if _is_sse_header(short_id):
            sse_rows.append((rec_id, seq))
        else:
            norm_seq = "".join("-" if ch in _GAP_CHARS else ch.upper() for ch in seq)
            seq_rows.append((rec_id, norm_seq))

    if not seq_rows:
        raise ValueError(f"No protein sequences found in {fasta_path}")

    return ParsedAlignment(
        sele_seq=sele_seq,
        block_items=block_items,
        sse_rows=sse_rows,
        seq_rows=seq_rows,
        num_cols=max_len,
    )


def _build_col_to_res_map(seq: str) -> tuple[list[int | None], int]:
    """Return 0-based residue index per alignment column (None for gaps) and total residues."""
    col_to_res: list[int | None] = []
    res_idx = 0
    for ch in seq:
        if ch == "-":
            col_to_res.append(None)
        else:
            col_to_res.append(res_idx)
            res_idx += 1
    return col_to_res, res_idx


def _first_res_in_slice(
    col_to_res: list[int | None],
    c0: int,
    c1: int,
    *,
    reverse: bool = False,
) -> int | None:
    rng = range(min(c1, len(col_to_res)) - 1, max(0, c0) - 1, -1) if reverse else range(max(0, c0), min(c1, len(col_to_res)))
    for c in rng:
        val = col_to_res[c]
        if val is not None:
            return val
    return None


def _compute_row_slots(
    seq: str,
    block_items: list[tuple[int, int, bool]],
) -> list[tuple[int | None, bool]]:
    """Compute `(value, is_nonlinear)` for every slot `0..len(block_items)` of one sequence.

    Linear gap counts ignore non-linear ('x') blocks, matching Prometeus ``docx_export.py``.
    Non-linear slots hold the 1-based sequence residue number of the block's first non-gap residue.
    """
    col_to_res, total_res = _build_col_to_res_map(seq)
    num_blocks = len(block_items)
    slots: list[tuple[int | None, bool]] = []

    for g_i in range(num_blocks + 1):
        if g_i < num_blocks and block_items[g_i][2]:
            b0, b1, _ = block_items[g_i]
            first_idx = _first_res_in_slice(col_to_res, b0, b1, reverse=False)
            slots.append((first_idx + 1 if first_idx is not None else None, True))
            continue

        if g_i == num_blocks:
            last_x_res: int | None = None
            for k in range(num_blocks - 1, -1, -1):
                b0, b1, is_nl = block_items[k]
                if is_nl:
                    continue
                last_x_res = _first_res_in_slice(col_to_res, b0, b1, reverse=True)
                if last_x_res is not None:
                    break
            cnt = 0 if last_x_res is None else max(0, total_res - 1 - last_x_res)
            slots.append((cnt, False))
            continue

        cur_b0, cur_b1, _ = block_items[g_i]
        cur_first = _first_res_in_slice(col_to_res, cur_b0, cur_b1, reverse=False)
        if cur_first is None:
            slots.append((0, False))
            continue

        prev_last: int | None = None
        for k in range(g_i - 1, -1, -1):
            b0, b1, is_nl = block_items[k]
            if is_nl:
                continue
            prev_last = _first_res_in_slice(col_to_res, b0, b1, reverse=True)
            if prev_last is not None:
                break

        cnt = cur_first if prev_last is None else max(0, cur_first - prev_last - 1)
        slots.append((cnt, False))

    return slots


def render_fasta_to_docx(
    fasta_path: str | Path,
    out_path: str | Path,
    options: DrawMsaOptions | None = None,
) -> tuple[Path, ParsedAlignment]:
    """Parse ``fasta_path`` and write a formatted publication figure to ``out_path``."""
    opts = options or DrawMsaOptions()
    parsed = parse_fasta(fasta_path, full_names=opts.full_names)
    dest = Path(out_path)
    dest.parent.mkdir(parents=True, exist_ok=True)

    block_items = parsed.block_items
    blocks = [(b0, b1) for b0, b1, _ in block_items]
    has_nonlinear = any(nl for _, _, nl in block_items)
    num_gap_slots = len(block_items) + 1

    slot_values: list[list[tuple[int | None, bool]]] = []
    gap_widths = [1] * num_gap_slots
    for _name, seq in parsed.seq_rows:
        row_slots = _compute_row_slots(seq, block_items)
        slot_values.append(row_slots)
        for g_i, (val, is_nl) in enumerate(row_slots):
            if is_nl:
                if val is not None:
                    gap_widths[g_i] = max(gap_widths[g_i], len(str(val)))
            elif val is not None and val > 0:
                gap_widths[g_i] = max(gap_widths[g_i], len(str(val)))

    # Conservation indices across printed block columns (excluding sele/sse tracks)
    hindex: dict[int, float] = {}
    pindex: dict[int, float] = {}
    for b_start, b_end in blocks:
        for c in range(b_start, b_end):
            cnt = 0
            h_cnt = 0
            p_cnt = 0
            for _name, seq in parsed.seq_rows:
                ch = seq[c] if c < len(seq) else "-"
                if ch == "-" and opts.ignore_gaps:
                    continue
                cnt += 1
                if ch in _HYDROPHOBIC:
                    h_cnt += 1
                if ch in _POLAR:
                    p_cnt += 1
            hindex[c] = (h_cnt / cnt) if cnt > 0 else 0.0
            pindex[c] = (p_cnt / cnt) if cnt > 0 else 0.0

    cat_map = parse_catalytic_spec(opts.catalytic_spec)

    document = Document()
    if opts.landscape:
        sec = document.sections[-1]
        sec.orientation = WD_ORIENT.LANDSCAPE
        sec.page_width, sec.page_height = sec.page_height, sec.page_width

    styles = document.styles
    norm_style = styles["Normal"]
    norm_style.paragraph_format.space_after = Pt(0)
    norm_style.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
    norm_style.font.name = "Courier New"
    norm_style.font.size = Pt(opts.font_size_pt)

    legend_style = styles.add_style("legend", WD_STYLE_TYPE.PARAGRAPH)
    legend_style.paragraph_format.space_after = Pt(0)
    legend_style.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
    legend_style.font.name = "Arial"
    legend_style.font.size = Pt(opts.font_size_pt)

    gray_style = styles.add_style("gray", WD_STYLE_TYPE.PARAGRAPH)
    gray_style.paragraph_format.space_after = Pt(0)
    gray_style.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
    gray_style.font.name = "Courier New"
    gray_style.font.size = Pt(opts.font_size_pt)
    gray_style.font.color.rgb = RGBColor(120, 120, 120)

    def _add_gap_placeholder(paragraph, g_i: int, fill_char: str) -> None:
        paragraph.add_run(fill_char * (gap_widths[g_i] + 2))

    # Optional >sele debug/reference row
    if opts.include_sele and parsed.sele_seq is not None:
        p_sel = document.add_paragraph("sele", style="gray")
        p_sel.add_run("\t")
        for g_i in range(num_gap_slots):
            _add_gap_placeholder(p_sel, g_i, " ")
            if g_i < len(blocks):
                b0, b1 = blocks[g_i]
                p_sel.add_run(parsed.sele_seq[b0:b1])

    # Optional >sse tracks at the top
    if opts.include_sse and parsed.sse_rows:
        for sse_name, sse_seq in parsed.sse_rows:
            p_sse = document.add_paragraph(sse_name, style="gray")
            p_sse.add_run("\t")
            for g_i in range(num_gap_slots):
                _add_gap_placeholder(p_sse, g_i, " ")
                if g_i < len(blocks):
                    b0, b1 = blocks[g_i]
                    for c in range(b0, b1):
                        raw_ch = sse_seq[c].upper() if c < len(sse_seq) else " "
                        ss_ch = raw_ch if raw_ch in ("H", "E") else " "
                        ru = p_sse.add_run(ss_ch)
                        ru.font.bold = True
                        if ss_ch == "H":
                            ru.font.color.rgb = RGBColor(79, 129, 189)
                        elif ss_ch == "E":
                            ru.font.color.rgb = RGBColor(255, 192, 0)

    # Protein sequence rows
    for row_i, (name, seq) in enumerate(parsed.seq_rows):
        p = document.add_paragraph(name)
        p.add_run("\t")
        for g_i in range(num_gap_slots):
            slot_val, is_nl_slot = slot_values[row_i][g_i]
            if is_nl_slot:
                if slot_val is not None:
                    ru_nl = p.add_run("[" + str(slot_val).rjust(gap_widths[g_i]) + "]")
                    ru_nl.font.color.rgb = RGBColor(29, 78, 216)
                    ru_nl.font.bold = True
                else:
                    p.add_run("-" * (gap_widths[g_i] + 2))
            elif slot_val is not None and slot_val > 0:
                p.add_run("(" + str(slot_val).rjust(gap_widths[g_i]) + ")")
            else:
                p.add_run("-" * (gap_widths[g_i] + 2))

            if g_i < len(blocks):
                b0, b1 = blocks[g_i]
                for c in range(b0, b1):
                    ch = seq[c] if c < len(seq) else "-"
                    ru = p.add_run(ch)
                    if c in cat_map and ch in cat_map[c]:
                        ru.font.highlight_color = WD_COLOR_INDEX.BLACK
                        ru.font.bold = True
                        ru.font.color.rgb = RGBColor(255, 255, 255)
                    elif opts.color_mode == "bw":
                        continue
                    elif ch != "-":
                        if pindex.get(c, 0.0) > opts.threshold and ch in _POLAR:
                            ru.font.highlight_color = WD_COLOR_INDEX.GRAY_50
                        elif hindex.get(c, 0.0) > opts.threshold and ch in _HYDROPHOBIC:
                            ru.font.highlight_color = WD_COLOR_INDEX.YELLOW

    # Consensus rows (hydroph & polar)
    if opts.include_consensus_rows:
        for track_name, idx_map, marker in (("hydroph", hindex, "h"), ("polar", pindex, "p")):
            p_tr = document.add_paragraph(track_name, style="gray")
            p_tr.add_run("\t")
            for g_i in range(num_gap_slots):
                _add_gap_placeholder(p_tr, g_i, ".")
                if g_i < len(blocks):
                    b0, b1 = blocks[g_i]
                    for c in range(b0, b1):
                        p_tr.add_run(marker if idx_map.get(c, 0.0) > opts.threshold else ".")

    legend_text = f"Threshold used: {opts.threshold:.2f}"
    if has_nonlinear:
        legend_text += " | [n] = first residue number of non-linear block"
    document.add_paragraph(legend_text, style="legend")

    document.save(str(dest))
    return dest, parsed


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="prometeus_draw_msa.py",
        description=(
            "Generate a publication-ready DOCX alignment figure from a Prometeus FASTA "
            "export (with optional >sele 'X'/'x' blocks, >sse tracks, and extra sequences)."
        ),
    )
    parser.add_argument(
        "input_file",
        nargs="?",
        help="Input FASTA alignment file (can also be passed via -i / --in).",
    )
    parser.add_argument(
        "-i",
        "--in",
        "--input",
        dest="input_opt",
        help="Input FASTA alignment file.",
    )
    parser.add_argument(
        "-o",
        "--out",
        "--output",
        dest="output",
        help="Output DOCX file path (default: <input_stem>.docx).",
    )
    parser.add_argument(
        "-T",
        "--threshold",
        type=float,
        default=0.8,
        help="Conservation threshold in [0.0, 1.0] (default: 0.8).",
    )
    parser.add_argument(
        "-g",
        "--ignore-gaps",
        "--use_gaps",
        dest="ignore_gaps",
        action="store_true",
        help="Ignore gaps ('-') when computing column conservation fractions.",
    )
    parser.add_argument(
        "-b",
        "--bw",
        action="store_true",
        help="Black-and-white mode (no conservation highlighting).",
    )
    parser.add_argument(
        "--color-mode",
        choices=("conservation", "bw"),
        default="conservation",
        help="Column coloring mode (default: conservation).",
    )
    parser.add_argument(
        "-c",
        "--catalytic",
        default="",
        help="Catalytic residues as '123:EDH;201:KR' (1-based FASTA column indices).",
    )
    parser.add_argument(
        "--no-sse",
        action="store_true",
        help="Omit >sse secondary-structure rows even if present in the FASTA.",
    )
    parser.add_argument(
        "--no-consensus",
        action="store_true",
        help="Omit bottom 'hydroph' and 'polar' consensus rows.",
    )
    parser.add_argument(
        "--include-sele",
        action="store_true",
        help="Include the >sele 'X'/'x' control row above the alignment.",
    )
    parser.add_argument(
        "--landscape",
        action="store_true",
        help="Use landscape page orientation.",
    )
    parser.add_argument(
        "--font-size",
        type=float,
        default=6.0,
        help="Base font size in pt (default: 6.0).",
    )
    parser.add_argument(
        "--full-names",
        action="store_true",
        help="Keep full FASTA header text instead of only the first whitespace-delimited ID.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    raw_in = args.input_opt or args.input_file
    if not raw_in:
        parser.error("Input FASTA file is required (pass positional path or -i/--in).")

    in_path = Path(raw_in)
    if not in_path.is_file():
        parser.error(f"Input FASTA file not found: {in_path}")

    out_path = Path(args.output) if args.output else in_path.with_suffix(".docx")
    color_mode = "bw" if args.bw else args.color_mode

    opts = DrawMsaOptions(
        threshold=float(args.threshold),
        ignore_gaps=bool(args.ignore_gaps),
        color_mode=color_mode,
        include_sse=not args.no_sse,
        include_consensus_rows=not args.no_consensus,
        include_sele=bool(args.include_sele),
        catalytic_spec=args.catalytic,
        landscape=bool(args.landscape),
        font_size_pt=float(args.font_size),
        full_names=bool(args.full_names),
    )

    dest, parsed = render_fasta_to_docx(in_path, out_path, opts)
    n_nl = sum(1 for _, _, nl in parsed.block_items if nl)
    n_lin = len(parsed.block_items) - n_nl
    print(
        f"Wrote {dest} ({len(parsed.seq_rows)} sequences, "
        f"{len(parsed.block_items)} blocks: {n_lin} linear, {n_nl} non-linear)"
    )
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
