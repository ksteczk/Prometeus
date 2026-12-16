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


def _first_mapped_in_linear_blocks(
    st: ProteinStructure,
    cells: list[int | None],
    block_items: list[tuple[int, int, bool]],
    indices,
    *,
    reverse: bool = False,
) -> int | None:
    """Scan only linear (`X`, `is_nl=False`) blocks in `indices` for a mapped full-length index."""
    for idx in indices:
        b0, b1, is_nl = block_items[idx]
        if is_nl:
            continue
        fl_idx = _first_mapped_in_slice(st, cells, b0, b1, reverse=reverse)
        if fl_idx is not None:
            return fl_idx
    return None


def _block_has_residue(st: ProteinStructure, cells: list[int | None], b0: int, b1: int) -> bool:
    """Return True if at least one column in `[b0, b1)` holds a valid protein residue."""
    n_prot = len(st.protein_residue_indices)
    for c in range(max(0, b0), min(len(cells), b1)):
        pos = cells[c]
        if pos is not None and 0 <= pos < n_prot:
            return True
    return False


def _gap_residue_count(
    st: ProteinStructure,
    cells: list[int | None],
    block_items: list[tuple[int, int, bool]],
    gap_idx: int,
    n_cols: int,
    use_full_length: bool,
) -> int:
    """Return unprinted residue count for linear gap slot `gap_idx`, ignoring non-linear ('x') blocks."""
    num_blocks = len(block_items)
    n_prot = len(st.protein_residue_indices)
    can_fl = (
        use_full_length
        and st.full_length_sequence is not None
        and st.full_length_map is not None
        and len(st.full_length_map) == n_prot
    )

    if gap_idx == num_blocks:
        last_nonempty_x = next(
            (
                k
                for k in range(num_blocks - 1, -1, -1)
                if not block_items[k][2] and _block_has_residue(st, cells, block_items[k][0], block_items[k][1])
            ),
            None,
        )
        if last_nonempty_x is None:
            return 0
        if can_fl:
            last_fl = _first_mapped_in_linear_blocks(
                st,
                cells,
                block_items,
                range(last_nonempty_x, -1, -1),
                reverse=True,
            )
            if last_fl is not None:
                return max(0, len(st.full_length_sequence) - 1 - last_fl)
        return sum(
            1
            for c in cells[block_items[last_nonempty_x][1] : n_cols]
            if c is not None and 0 <= c < n_prot
        )

    cur_b0, cur_b1, _ = block_items[gap_idx]
    if not _block_has_residue(st, cells, cur_b0, cur_b1):
        return 0

    prev_nonempty_x = next(
        (
            k
            for k in range(gap_idx - 1, -1, -1)
            if not block_items[k][2] and _block_has_residue(st, cells, block_items[k][0], block_items[k][1])
        ),
        None,
    )
    g_start = 0 if prev_nonempty_x is None else block_items[prev_nonempty_x][1]
    slice_count = sum(1 for c in cells[g_start:cur_b0] if c is not None and 0 <= c < n_prot)

    if can_fl:
        cur_first_fl = _first_mapped_in_slice(st, cells, cur_b0, cur_b1, reverse=False)
        if cur_first_fl is not None:
            if prev_nonempty_x is None:
                return max(0, cur_first_fl)
            prev_fl = _first_mapped_in_linear_blocks(
                st,
                cells,
                block_items,
                range(prev_nonempty_x, -1, -1),
                reverse=True,
            )
            if prev_fl is None:
                return max(0, cur_first_fl)
            if cur_first_fl > prev_fl:
                return max(0, cur_first_fl - prev_fl - 1)
    return slice_count


def _block_first_residue_number(
    st: ProteinStructure,
    cells: list[int | None],
    b0: int,
    b1: int,
    use_full_length: bool,
) -> int | None:
    """Return 1-based sequence number of the first non-gap residue inside `[b0, b1)`."""
    n_prot = len(st.protein_residue_indices)
    n_res = len(st.residues)
    can_fl = (
        use_full_length
        and st.full_length_sequence is not None
        and st.full_length_map is not None
        and len(st.full_length_map) == n_prot
    )
    for c in range(max(0, b0), min(len(cells), b1)):
        pos = cells[c]
        if pos is None or not (0 <= pos < n_prot):
            continue
        if can_fl:
            fl_idx = st.full_length_map[pos]
            if fl_idx is not None:
                return int(fl_idx) + 1
        r_idx = st.protein_residue_indices[pos]
        if 0 <= r_idx < n_res:
            return int(st.residues[r_idx].seq_num)
    return None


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

    block_items = aln.all_figure_blocks()
    if not block_items and n_cols > 0:
        block_items = [(0, n_cols, False)]
    blocks = [(b0, b1) for b0, b1, _nl in block_items]
    has_nonlinear = any(nl for _, _, nl in block_items)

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
        n_prot = len(st.protein_residue_indices)
        n_res = len(st.residues)
        for pos in cells:
            if pos is None or not (0 <= pos < n_prot):
                chars.append("-")
            else:
                r_idx = st.protein_residue_indices[pos]
                if not (0 <= r_idx < n_res):
                    chars.append("-")
                    continue
                res = st.residues[r_idx]
                ch = res.one_letter
                if use_fl:
                    fl_idx = st.full_length_map[pos]
                    if fl_idx is not None and 0 <= fl_idx < len(st.full_length_sequence):
                        ch = st.full_length_sequence[fl_idx]
                chars.append(ch)
        row_chars.append(chars)

    # Slot widths across all blocks (counts in brackets for linear gaps, first residue number for non-linear blocks)
    num_gap_slots = len(blocks) + 1
    slot_values: list[list[tuple[int | None, bool]]] = []
    gap_widths = [1] * num_gap_slots
    for st, cells in seq_rows:
        row_slots: list[tuple[int | None, bool]] = []
        for g_i in range(num_gap_slots):
            is_nl_slot = g_i < len(block_items) and block_items[g_i][2]
            if is_nl_slot:
                b0, b1, _ = block_items[g_i]
                val = _block_first_residue_number(st, cells, b0, b1, opts.use_full_length_numbering)
                row_slots.append((val, True))
                if val is not None:
                    gap_widths[g_i] = max(gap_widths[g_i], len(str(val)))
            else:
                cnt = _gap_residue_count(st, cells, block_items, g_i, n_cols, opts.use_full_length_numbering)
                row_slots.append((cnt, False))
                if cnt > 0:
                    gap_widths[g_i] = max(gap_widths[g_i], len(str(cnt)))
        slot_values.append(row_slots)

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
                    if pos is not None and 0 <= pos < len(ref_struct.protein_residue_indices):
                        r_idx = ref_struct.protein_residue_indices[pos]
                        if 0 <= r_idx < len(ref_struct.residues):
                            res = ref_struct.residues[r_idx]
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
                    ch = chars[c] if c < len(chars) else "-"
                    ru = p.add_run(ch)
                    pos = cells[c] if c < len(cells) else None
                    res_idx = (
                        st.protein_residue_indices[pos]
                        if pos is not None and 0 <= pos < len(st.protein_residue_indices)
                        else None
                    )
                    if res_idx is not None and not (0 <= res_idx < len(st.residue_states)):
                        res_idx = None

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
    if has_nonlinear:
        legend_text += " | [n] = first residue number of non-linear block"
    document.add_paragraph(legend_text, style="legend")

    document.save(str(dest))
    return dest
