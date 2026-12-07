"""Publication-ready DOCX alignment figure exporter modeled after draw_msa.py."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.text import WD_COLOR_INDEX, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, RGBColor

from prometeus.core.project import ProjectState
from prometeus.core.structure import ProteinStructure

_HYDROPHOBIC = frozenset("AVFPMILSTYHCNQWG")
_POLAR = frozenset("CDEHKNQRSTYW")


@dataclass
class DocxExportOptions:
    """Configuration options mirroring draw_msa.py plus Prometeus extensions."""

    threshold: float = 0.8
    ignore_gaps: bool = False
    color_mode: str = "conservation"  # "conservation" | "user" | "bw"
    include_sse: bool = True
    include_consensus_rows: bool = True
    use_full_length_numbering: bool = True
    catalytic_spec: str = ""  # Format: "123:EDH;201:KR" (1-based alignment col)
    mark_selected_as_catalytic: bool = False
    landscape: bool = False
    font_size_pt: float = 6.0


def _parse_catalytic_spec(spec: str) -> dict[int, set[str]]:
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


def _set_run_shading(run, hex_rgb: str) -> None:
    """Apply exact RGB background shading to a python-docx Run."""
    rPr = run._r.get_or_add_rPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), hex_rgb)
    rPr.append(shd)


def _first_mapped_in_slice(
    st: ProteinStructure,
    cells: list[int | None],
    c0: int,
    c1: int,
    *,
    reverse: bool = False,
) -> int | None:
    if st.full_length_map is None:
        return None
    rng = range(c1 - 1, c0 - 1, -1) if reverse else range(c0, c1)
    for c in rng:
        if 0 <= c < len(cells):
            pos = cells[c]
            if pos is not None and 0 <= pos < len(st.full_length_map):
                fl_idx = st.full_length_map[pos]
                if fl_idx is not None:
                    return fl_idx
    return None


def _gap_residue_count(
    st: ProteinStructure,
    cells: list[int | None],
    blocks: list[tuple[int, int]],
    gap_idx: int,
    n_cols: int,
    use_full_length: bool,
) -> int:
    """Return unprinted residue count for gap slot `gap_idx` (0..len(blocks))."""
    num_blocks = len(blocks)
    g_start = 0 if gap_idx == 0 else blocks[gap_idx - 1][1]
    g_end = n_cols if gap_idx == num_blocks else blocks[gap_idx][0]
    slice_count = sum(1 for c in cells[g_start:g_end] if c is not None)

    if (
        not use_full_length
        or st.full_length_sequence is None
        or st.full_length_map is None
        or len(st.full_length_map) != len(st.protein_residue_indices)
    ):
        return slice_count

    fl_len = len(st.full_length_sequence)
    if gap_idx == 0:
        first_fl = _first_mapped_in_slice(st, cells, blocks[0][0], n_cols, reverse=False)
        if first_fl is not None:
            return max(0, first_fl)
        return slice_count

    if gap_idx == num_blocks:
        last_fl = _first_mapped_in_slice(st, cells, 0, blocks[-1][1], reverse=True)
        if last_fl is not None:
            return max(0, fl_len - 1 - last_fl)
        return slice_count

    prev_fl = _first_mapped_in_slice(st, cells, 0, blocks[gap_idx - 1][1], reverse=True)
    next_fl = _first_mapped_in_slice(st, cells, blocks[gap_idx][0], n_cols, reverse=False)
    if prev_fl is not None and next_fl is not None and next_fl > prev_fl:
        return max(0, next_fl - prev_fl - 1)
    return slice_count


def export_alignment_docx(
    project: ProjectState,
    out_path: str | Path,
    options: DocxExportOptions | None = None,
) -> Path:
    """Render the current alignment and figure blocks into a publication-style .docx document."""
    opts = options or DocxExportOptions()
    aln = project.alignment
    aln._normalize_lengths()
    n_cols = aln.num_cols
    dest = Path(out_path)
    dest.parent.mkdir(parents=True, exist_ok=True)

    blocks = aln.figure_blocks()
    if not blocks and n_cols > 0:
        blocks = [(0, n_cols)]

    seq_rows: list[tuple[ProteinStructure, list[int | None]]] = []
    for row in aln.rows:
        st = project.structure_by_id(row.structure_id)
        if st is not None:
            seq_rows.append((st, row.cells))

    # Pre-compute column residue letters (preferring full-length char when mapped)
    row_chars: list[list[str]] = []
    for st, cells in seq_rows:
        chars: list[str] = []
        use_fl = (
            opts.use_full_length_numbering
            and st.full_length_sequence is not None
            and st.full_length_map is not None
            and len(st.full_length_map) == len(st.protein_residue_indices)
        )
        for pos in cells:
            if pos is None:
                chars.append("-")
            else:
                res = st.residues[st.protein_residue_indices[pos]]
                ch = res.one_letter
                if use_fl:
                    fl_idx = st.full_length_map[pos]
                    if fl_idx is not None and 0 <= fl_idx < len(st.full_length_sequence):
                        ch = st.full_length_sequence[fl_idx]
                chars.append(ch)
        row_chars.append(chars)

    # Gap digit widths across all gap slots (including N-term=0 and C-term=len(blocks))
    num_gap_slots = len(blocks) + 1
    gap_counts: list[list[int]] = []
    gap_widths = [1] * num_gap_slots
    for st, cells in seq_rows:
        counts = [
            _gap_residue_count(st, cells, blocks, g_i, n_cols, opts.use_full_length_numbering)
            for g_i in range(num_gap_slots)
        ]
        gap_counts.append(counts)
        for g_i, cnt in enumerate(counts):
            if cnt > 0:
                gap_widths[g_i] = max(gap_widths[g_i], len(str(cnt)))

    # Conservation indices across block columns (identical logic to draw_msa.py)
    hindex: dict[int, float] = {}
    pindex: dict[int, float] = {}
    for b_start, b_end in blocks:
        for c in range(b_start, b_end):
            cnt = 0
            h_cnt = 0
            p_cnt = 0
            for chars in row_chars:
                ch = chars[c] if c < len(chars) else "-"
                if ch == "-" and opts.ignore_gaps:
                    continue
                cnt += 1
                if ch in _HYDROPHOBIC:
                    h_cnt += 1
                if ch in _POLAR:
                    p_cnt += 1
            hindex[c] = (h_cnt / cnt) if cnt > 0 else 0.0
            pindex[c] = (p_cnt / cnt) if cnt > 0 else 0.0

    cat_map = _parse_catalytic_spec(opts.catalytic_spec)

    # Active reference SSE track
    ref_struct = project.structure_by_id(project.active_structure_id) if project.active_structure_id else None
    if ref_struct is None and seq_rows:
        ref_struct = seq_rows[0][0]
    ref_row_cells: list[int | None] = []
    if ref_struct is not None:
        for st, cells in seq_rows:
            if st.id == ref_struct.id:
                ref_row_cells = cells
                break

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

    # Optional SSE track at the top
    if opts.include_sse and ref_struct is not None and ref_row_cells:
        p_sse = document.add_paragraph("sse", style="gray")
        p_sse.add_run("\t")
        for g_i in range(num_gap_slots):
            _add_gap_placeholder(p_sse, g_i, " ")
            if g_i < len(blocks):
                b0, b1 = blocks[g_i]
                for c in range(b0, b1):
                    pos = ref_row_cells[c] if c < len(ref_row_cells) else None
                    ss_ch = " "
                    if pos is not None:
                        res = ref_struct.residues[ref_struct.protein_residue_indices[pos]]
                        if res.sec_struct in ("H", "E"):
                            ss_ch = res.sec_struct
                    ru = p_sse.add_run(ss_ch)
                    ru.font.bold = True
                    if ss_ch == "H":
                        ru.font.color.rgb = RGBColor(79, 129, 189)
                    elif ss_ch == "E":
                        ru.font.color.rgb = RGBColor(255, 192, 0)

    # Sequence rows
    for row_i, ((st, cells), chars) in enumerate(zip(seq_rows, row_chars)):
        p = document.add_paragraph(st.name)
        p.add_run("\t")
        for g_i in range(num_gap_slots):
            cnt = gap_counts[row_i][g_i]
            if cnt > 0:
                p.add_run("(" + str(cnt).rjust(gap_widths[g_i]) + ")")
            else:
                p.add_run("-" * (gap_widths[g_i] + 2))

            if g_i < len(blocks):
                b0, b1 = blocks[g_i]
                for c in range(b0, b1):
                    ch = chars[c] if c < len(chars) else "-"
                    ru = p.add_run(ch)
                    pos = cells[c] if c < len(cells) else None
                    res_idx = st.protein_residue_indices[pos] if pos is not None else None

                    is_cat = False
                    if c in cat_map and ch in cat_map[c]:
                        is_cat = True
                    elif opts.mark_selected_as_catalytic and res_idx is not None and (st.id, res_idx) in project.selected_residues:
                        is_cat = True

                    if is_cat:
                        ru.font.highlight_color = WD_COLOR_INDEX.BLACK
                        ru.font.bold = True
                        ru.font.color.rgb = RGBColor(255, 255, 255)
                    elif opts.color_mode == "bw":
                        continue
                    elif opts.color_mode == "user" and res_idx is not None:
                        rs = st.residue_states[res_idx]
                        if rs.color is not None:
                            hex_rgb = f"{rs.color[0]:02X}{rs.color[1]:02X}{rs.color[2]:02X}"
                            _set_run_shading(ru, hex_rgb)
                            lum = 0.299 * rs.color[0] + 0.587 * rs.color[1] + 0.114 * rs.color[2]
                            ru.font.color.rgb = RGBColor(0, 0, 0) if lum > 145 else RGBColor(255, 255, 255)
                    elif opts.color_mode == "conservation" and ch != "-":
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

    fl_names = [st.name for st, _ in seq_rows if st.full_length_sequence]
    legend_text = f"Threshold used: {opts.threshold:.2f}"
    if opts.use_full_length_numbering and fl_names:
        legend_text += f" | Full-length numbering: {', '.join(fl_names)}"
    document.add_paragraph(legend_text, style="legend")

    document.save(str(dest))
    return dest
