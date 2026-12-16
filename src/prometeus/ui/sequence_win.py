"""Insight II-style independent Sequence Alignment window with interactive mouse dragging."""

from __future__ import annotations

from dataclasses import dataclass
import math

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QFontMetrics, QMouseEvent, QPainter, QPen
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QApplication,
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QMenu,
    QPushButton,
    QSizePolicy,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from prometeus.core.commands import (
    AlignmentSnapshotCommand,
    ColorResiduesCommand,
    ReorderStructuresCommand,
)
from prometeus.core.constants import RGB, SUPERPOSE_COLOR_1, SUPERPOSE_COLOR_2
from prometeus.core.project import InteractionMode, ProjectState


@dataclass(frozen=True, slots=True)
class _LayoutMetrics:
    char_w: int
    line_h: int
    left_gutter_w: int
    right_gutter_w: int
    seq_x0: int
    wrap_width: int
    num_blocks: int
    header_rows: int
    block_rows: int
    block_h: int
    total_w: int
    total_h: int


def compute_drag_column_delta(
    start_vcol: int,
    cur_vcol: int,
) -> int:
    """Return signed column delta between virtual linear columns."""
    return cur_vcol - start_vcol


class SequenceCanvasWidget(QAbstractScrollArea):
    """High-FPS custom QPainter sequence canvas replicating Insight II interaction."""

    geometryChanged = Signal()
    exportFastaRequested = Signal()
    structureSuperposeClicked = Signal(str)
    hoverInfoChanged = Signal(str)
    showOnlyRequested = Signal(str)
    showAllRequested = Signal()
    removeStructureRequested = Signal(str)
    renameStructureRequested = Signal(str)
    colorStructureRequested = Signal(str)
    resetStructureColorRequested = Signal(str)
    rebuildSidechainsRequested = Signal(str)
    figureMaskChanged = Signal()
    residueClicked = Signal(str, int)

    def __init__(self, project: ProjectState, parent=None) -> None:
        super().__init__(parent)
        self.project = project
        self.setMouseTracking(True)
        self.viewport().setMouseTracking(True)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setStyleSheet(
            "QAbstractScrollArea { background-color: #000000; border: none; }"
            "QAbstractScrollArea::corner { background-color: #161b22; }"
            "QScrollBar:horizontal {"
            "  background-color: #161b22; height: 15px; margin: 0px;"
            "  border-top: 1px solid #30363d;"
            "}"
            "QScrollBar::handle:horizontal {"
            "  background-color: #5a6577; min-width: 36px; border-radius: 4px; margin: 2px 3px;"
            "}"
            "QScrollBar::handle:horizontal:hover { background-color: #7c8aa0; }"
            "QScrollBar::handle:horizontal:pressed { background-color: #58a6ff; }"
            "QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal { width: 0px; background: none; border: none; }"
            "QScrollBar::add-page:horizontal, QScrollBar::sub-page:horizontal { background-color: #161b22; }"
            "QScrollBar:vertical {"
            "  background-color: #161b22; width: 15px; margin: 0px;"
            "  border-left: 1px solid #30363d;"
            "}"
            "QScrollBar::handle:vertical {"
            "  background-color: #5a6577; min-height: 36px; border-radius: 4px; margin: 3px 2px;"
            "}"
            "QScrollBar::handle:vertical:hover { background-color: #7c8aa0; }"
            "QScrollBar::handle:vertical:pressed { background-color: #58a6ff; }"
            "QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height: 0px; background: none; border: none; }"
            "QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical { background-color: #161b22; }"
        )

        # Drag & interaction state
        self._drag_kind: str | None = None  # "rmb_res" | "lmb_res" | "mmb_res" | "mmb_gap" | "reorder" | "color" | "mark" | "figure_mask"
        self._drag_row: int = -1
        self._drag_start_col: int = 0
        self._drag_start_vcol: int = 0
        self._drag_before_snap: list[tuple[str, list[int | None]]] | None = None
        self._drag_metrics: _LayoutMetrics | None = None
        self._reorder_target_row: int = -1
        self._color_drag_targets: dict[tuple[str, int], bool] = {}
        self._color_anchor_col: int | None = None
        self._mark_base_selection: set[tuple[str, int]] = set()
        self._mark_anchor_cell: tuple[int, int] | None = None
        self._mark_anchor_base: set[tuple[str, int]] = set()
        self._wrap_col_offset: int = 0
        self._syncing_scrollbars: bool = False
        self._fig_drag_start_col: int = 0
        self._fig_drag_val: bool = True
        self._fig_drag_nonlinear: bool = False
        self._fig_before_mask: list[bool] = []
        self._fig_before_nl_mask: list[bool] = []
        self._last_hover_text: str = ""
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOn)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOn)
        self.horizontalScrollBar().valueChanged.connect(self._on_hbar_value_changed)

    def _font(self) -> QFont:
        font = QFont("Consolas", self.project.preferences.sequence_font_size)
        font.setStyleHint(QFont.Monospace)
        font.setFixedPitch(True)
        return font

    def _compute_metrics(self) -> _LayoutMetrics:
        fm = QFontMetrics(self._font())
        char_w = max(6, fm.horizontalAdvance("W"))
        line_h = max(12, fm.height() + 3)

        # Left gutter: "*F " + 11 chars name + " (A1234) "
        left_gutter_w = char_w * 25
        right_gutter_w = char_w * 10
        seq_x0 = left_gutter_w

        n_rows = max(1, len(self.project.alignment.rows))
        n_cols = max(1, self.project.alignment.num_cols)
        vp_w = max(200, self.viewport().width())

        if self.project.preferences.sequence_wrap:
            avail_px = max(char_w * 10, vp_w - left_gutter_w - right_gutter_w - 16)
            wrap_width = max(10, avail_px // char_w)
            off = max(0, min(self._wrap_col_offset, wrap_width - 1))
            num_blocks = max(1, math.ceil((n_cols + off) / wrap_width))
            total_w = vp_w
        else:
            wrap_width = n_cols
            num_blocks = 1
            total_w = left_gutter_w + wrap_width * char_w + right_gutter_w + 16

        header_rows = 2 if self.project.mode == InteractionMode.FIGURE else 0
        block_rows = header_rows + n_rows + 2  # optional figure header + sequences + ruler + spacer
        block_h = block_rows * line_h
        total_h = max(line_h * 4, num_blocks * block_h + 12)

        return _LayoutMetrics(
            char_w=char_w,
            line_h=line_h,
            left_gutter_w=left_gutter_w,
            right_gutter_w=right_gutter_w,
            seq_x0=seq_x0,
            wrap_width=wrap_width,
            num_blocks=num_blocks,
            header_rows=header_rows,
            block_rows=block_rows,
            block_h=block_h,
            total_w=total_w,
            total_h=total_h,
        )

    def _on_hbar_value_changed(self, value: int) -> None:
        if self._syncing_scrollbars:
            return
        if self.project.preferences.sequence_wrap:
            val = max(0, int(value))
            if val != self._wrap_col_offset:
                self._wrap_col_offset = val
                self.sync_scrollbars()

    def reset_wrap_offset(self) -> None:
        self._wrap_col_offset = 0
        self.sync_scrollbars()

    def nudge_horizontal(self, delta_cols: int) -> None:
        """Shift alignment horizontally (adjusts wrap phase in Wrap mode, scrolls otherwise)."""
        hbar = self.horizontalScrollBar()
        if self.project.preferences.sequence_wrap:
            m = self._compute_metrics()
            max_off = max(0, m.wrap_width - 1)
            new_off = max(0, min(max_off, self._wrap_col_offset + int(delta_cols)))
            if new_off != self._wrap_col_offset:
                self._wrap_col_offset = new_off
                self.sync_scrollbars()
        else:
            m = self._compute_metrics()
            hbar.setValue(hbar.value() + int(delta_cols) * m.char_w)

    def sync_scrollbars(self) -> None:
        if self._syncing_scrollbars:
            return
        self._syncing_scrollbars = True
        try:
            m = self._compute_metrics()
            vp_w = max(1, self.viewport().width())
            vp_h = max(1, self.viewport().height())

            hbar = self.horizontalScrollBar()
            vbar = self.verticalScrollBar()
            if self.project.preferences.sequence_wrap:
                max_off = max(1, m.wrap_width - 1)
                self._wrap_col_offset = max(0, min(self._wrap_col_offset, m.wrap_width - 1))
                page_step = max(4, m.wrap_width // 4)
                if hbar.minimum() != 0 or hbar.maximum() != max_off:
                    hbar.setRange(0, max_off)
                if hbar.pageStep() != page_step:
                    hbar.setPageStep(page_step)
                if hbar.singleStep() != 1:
                    hbar.setSingleStep(1)
                if hbar.value() != self._wrap_col_offset:
                    hbar.setValue(self._wrap_col_offset)
            else:
                self._wrap_col_offset = 0
                hmax = max(0, m.total_w - vp_w)
                if hbar.minimum() != 0 or hbar.maximum() != hmax:
                    hbar.setRange(0, hmax)
                if hbar.pageStep() != vp_w:
                    hbar.setPageStep(vp_w)
                if hbar.singleStep() != m.char_w * 4:
                    hbar.setSingleStep(m.char_w * 4)

            vmax = max(0, m.total_h - vp_h)
            if vbar.minimum() != 0 or vbar.maximum() != vmax:
                vbar.setRange(0, vmax)
            if vbar.pageStep() != vp_h:
                vbar.setPageStep(vp_h)
            if vbar.singleStep() != m.line_h * 2:
                vbar.setSingleStep(m.line_h * 2)
            self.viewport().update()
        finally:
            self._syncing_scrollbars = False

    def scrollContentsBy(self, dx: int, dy: int) -> None:
        self.viewport().update()

    def resizeEvent(self, event) -> None:
        if self._drag_kind is not None and QApplication.mouseButtons() == Qt.NoButton:
            self._drag_kind = None
            self._drag_before_snap = None
            self._drag_metrics = None
            self._reorder_target_row = -1
        super().resizeEvent(event)
        self.sync_scrollbars()

    def _hit_test(self, pos: QPointF, metrics: _LayoutMetrics | None = None) -> tuple[str, int, int, int]:
        """Return (region, row_idx, global_col, virtual_col).

        region is 'figure_header', 'name', 'seq', or 'none'.
        """
        m = metrics or self._compute_metrics()
        wrapped = self.project.preferences.sequence_wrap
        off = min(self._wrap_col_offset, m.wrap_width - 1) if wrapped else 0
        eff_sx = 0 if wrapped else self.horizontalScrollBar().value()
        x = pos.x() + eff_sx
        y = pos.y() + self.verticalScrollBar().value() - 8

        n_rows = len(self.project.alignment.rows)
        if n_rows == 0 or y < 0:
            return ("none", -1, -1, -1)

        block_idx = int(y // m.block_h)
        if block_idx < 0:
            block_idx = 0
        if not self.project.preferences.sequence_wrap:
            block_idx = 0

        row_in_block = int((y - block_idx * m.block_h) // m.line_h)
        if m.header_rows > 0 and row_in_block in (0, 1):
            if x >= m.seq_x0:
                local_col = int((x - m.seq_x0) // m.char_w)
                local_col_clamped = max(0, min(m.wrap_width - 1, local_col))
                vcol = block_idx * m.wrap_width + local_col_clamped
                gcol = vcol - off
                if gcol < 0:
                    return ("none", -1, -1, -1)
                region_name = "figure_header" if row_in_block == 0 else "nonlinear_header"
                return (region_name, -1, gcol, vcol)
            return ("none", -1, -1, -1)

        local_row = row_in_block - m.header_rows
        if local_row < 0 or local_row >= n_rows:
            return ("none", -1, -1, -1)

        if x < m.seq_x0:
            return ("name", local_row, -1, -1)

        local_col = int((x - m.seq_x0) // m.char_w)
        local_col_clamped = max(0, min(m.wrap_width - 1, local_col))
        vcol = block_idx * m.wrap_width + local_col_clamped
        gcol = vcol - off
        if gcol < 0:
            return ("none", -1, -1, -1)
        return ("seq", local_row, gcol, vcol)

    def _edge_labels(self, row_idx: int, start_c: int, end_c: int) -> tuple[str, str]:
        row = self.project.alignment.rows[row_idx]
        st = self.project.structure_by_id(row.structure_id)
        if st is None or start_c >= len(row.cells):
            return ("( gap )", "( gap )")
        slice_cells = row.cells[start_c:end_c]
        first_pos = next((c for c in slice_cells if c is not None), None)
        last_pos = next((c for c in reversed(slice_cells) if c is not None), None)
        if first_pos is not None and 0 <= first_pos < len(st.protein_residue_indices):
            r_idx = st.protein_residue_indices[first_pos]
            left_tag = f"({st.residue_label(r_idx):>5})" if 0 <= r_idx < len(st.residues) else "( gap )"
        else:
            left_tag = "( gap )"
        if last_pos is not None and 0 <= last_pos < len(st.protein_residue_indices):
            r_idx = st.protein_residue_indices[last_pos]
            right_tag = f"({st.residue_label(r_idx):>5})" if 0 <= r_idx < len(st.residues) else "( gap )"
        else:
            right_tag = "( gap )"
        return (left_tag, right_tag)

    def paintEvent(self, event) -> None:
        vp = self.viewport()
        if vp is None or vp.width() <= 0 or vp.height() <= 0:
            return
        rows = self.project.alignment.rows
        m = self._compute_metrics() if rows else None

        painter = QPainter()
        if not painter.begin(vp):
            return
        try:
            painter.fillRect(vp.rect(), QColor(0, 0, 0))
            painter.setFont(self._font())
            fm = painter.fontMetrics()

            if not rows or m is None:
                painter.setPen(QColor(140, 150, 165))
                painter.drawText(20, 34, "No structures loaded. Drag & drop PDB/mmCIF files or use File -> Open.")
                return

            wrapped = self.project.preferences.sequence_wrap
            off = min(self._wrap_col_offset, m.wrap_width - 1) if wrapped else 0
            sx = 0 if wrapped else self.horizontalScrollBar().value()
            sy = self.verticalScrollBar().value()
            vp_h = vp.height()
            vp_w = vp.width()
            n_cols = self.project.alignment.num_cols
            color_mode = self.project.preferences.sequence_color_mode

            fig_mask = self.project.alignment.figure_mask
            nl_mask = self.project.alignment.nonlinear_mask
            in_fig = self.project.mode == InteractionMode.FIGURE
            in_mark = self.project.mode == InteractionMode.MARK

            for b_idx in range(m.num_blocks):
                block_y = 8 + b_idx * m.block_h - sy
                if block_y + m.block_h < 0 or block_y > vp_h:
                    continue

                v_start = b_idx * m.wrap_width
                v_end = min(off + n_cols, v_start + m.wrap_width)
                col_start = max(0, v_start - off)
                col_end = max(col_start, min(n_cols, v_end - off))

                if in_fig and m.header_rows > 0:
                    hdr0_text_y = block_y + fm.ascent() + 1
                    hdr1_y = block_y + m.line_h
                    hdr1_text_y = hdr1_y + fm.ascent() + 1
                    painter.setPen(QColor(74, 222, 128))
                    painter.drawText(6 - sx, hdr0_text_y, "Figure [X]:")
                    painter.setPen(QColor(96, 165, 250))
                    painter.drawText(6 - sx, hdr1_text_y, "Non-lin [x]:")
                    sq_size = max(6, min(m.char_w - 2, m.line_h - 4))
                    seq_top_y = block_y + m.header_rows * m.line_h
                    for c in range(col_start, col_end):
                        cell_x = m.seq_x0 + (c + off - v_start) * m.char_w - sx
                        if cell_x + m.char_w < 0 or cell_x > vp_w:
                            continue
                        active_nl = c < len(nl_mask) and nl_mask[c]
                        active_col = (not active_nl) and (c < len(fig_mask) and fig_mask[c])
                        if active_nl:
                            painter.fillRect(
                                QRectF(cell_x, seq_top_y, m.char_w, len(rows) * m.line_h),
                                QColor(59, 130, 246, 38),
                            )
                        elif active_col:
                            painter.fillRect(
                                QRectF(cell_x, seq_top_y, m.char_w, len(rows) * m.line_h),
                                QColor(34, 197, 94, 34),
                            )

                        sq_x = cell_x + (m.char_w - sq_size) * 0.5
                        sq0_y = block_y + (m.line_h - sq_size) * 0.5
                        if active_col:
                            painter.fillRect(QRectF(sq_x, sq0_y, sq_size, sq_size), QColor(34, 197, 94))
                            painter.setPen(QPen(QColor(187, 247, 208), 1))
                        else:
                            painter.setPen(QPen(QColor(110, 120, 135), 1))
                        painter.drawRect(QRectF(sq_x, sq0_y, sq_size, sq_size))

                        sq1_y = hdr1_y + (m.line_h - sq_size) * 0.5
                        if active_nl:
                            painter.fillRect(QRectF(sq_x, sq1_y, sq_size, sq_size), QColor(59, 130, 246))
                            painter.setPen(QPen(QColor(191, 219, 254), 1))
                        else:
                            painter.setPen(QPen(QColor(110, 120, 135), 1))
                        painter.drawRect(QRectF(sq_x, sq1_y, sq_size, sq_size))

                for r_idx, row in enumerate(rows):
                    st = self.project.structure_by_id(row.structure_id)
                    if st is None:
                        continue
                    row_y = block_y + (m.header_rows + r_idx) * m.line_h
                    text_y = row_y + fm.ascent() + 1

                    # Left gutter: * + F badge + name + start tag
                    left_tag, right_tag = self._edge_labels(r_idx, col_start, col_end)
                    short_name = st.name[:11]
                    is_active = st.id == self.project.active_structure_id
                    prefix = "*" if is_active else " "
                    if self.project.mode == InteractionMode.SUPERPOSE:
                        if st.id == self.project.superpose.struct1_id:
                            name_col = QColor(*SUPERPOSE_COLOR_1)
                        elif st.id == self.project.superpose.struct2_id:
                            name_col = QColor(*SUPERPOSE_COLOR_2)
                        else:
                            name_col = QColor(120, 235, 255) if is_active else QColor(205, 212, 222)
                    else:
                        name_col = QColor(120, 235, 255) if is_active else QColor(205, 212, 222)
                    if self._drag_kind == "reorder" and self._reorder_target_row == r_idx:
                        painter.fillRect(
                            QRectF(4 - sx, row_y, m.left_gutter_w - 8, m.line_h),
                            QColor(40, 75, 110),
                        )
                    painter.setPen(name_col)
                    painter.drawText(6 - sx, text_y, prefix)
                    if st.full_length_sequence:
                        painter.setPen(QColor(250, 204, 21))
                        painter.drawText(6 + m.char_w - sx, text_y, "F")
                    painter.setPen(name_col)
                    painter.drawText(6 + m.char_w * 3 - sx, text_y, f"{short_name:<11} {left_tag}")

                    # Sequence columns
                    for c in range(col_start, col_end):
                        cell_x = m.seq_x0 + (c + off - v_start) * m.char_w - sx
                        if cell_x + m.char_w < 0 or cell_x > vp_w:
                            continue
                        cell_val = row.cells[c] if c < len(row.cells) else None
                        if cell_val is None or not (0 <= cell_val < len(st.protein_residue_indices)):
                            painter.setPen(QColor(55, 185, 200))
                            painter.drawText(cell_x, text_y, "-")
                        else:
                            res_idx = st.protein_residue_indices[cell_val]
                            if not (0 <= res_idx < len(st.residues)):
                                painter.setPen(QColor(55, 185, 200))
                                painter.drawText(cell_x, text_y, "-")
                                continue
                            res = st.residues[res_idx]
                            rs = st.residue_states[res_idx]
                            is_marked = (st.id, res_idx) in self.project.selected_residues
                            ch = res.one_letter
                            prefs = self.project.preferences
                            if prefs.color_scheme == "secondary_structure":
                                eff_col: RGB | None = prefs.ss_color_for(res.sec_struct)
                            else:
                                eff_col = rs.color
                            if is_marked and in_mark:
                                painter.fillRect(QRectF(cell_x, row_y, m.char_w, m.line_h), QColor(0, 200, 200, 55))
                            if eff_col is not None and color_mode == "block":
                                bg = QColor(*eff_col)
                                painter.fillRect(QRectF(cell_x, row_y, m.char_w, m.line_h), bg)
                                lum = 0.299 * eff_col[0] + 0.587 * eff_col[1] + 0.114 * eff_col[2]
                                painter.setPen(QColor(0, 0, 0) if lum > 145 else QColor(255, 255, 255))
                            elif eff_col is not None:
                                painter.setPen(QColor(*eff_col))
                            else:
                                painter.setPen(QColor(230, 230, 230))
                            painter.drawText(cell_x, text_y, ch)

                            if is_marked:
                                painter.setPen(QPen(QColor(0, 240, 240), 1))
                                painter.drawRect(QRectF(cell_x, row_y, m.char_w - 1, m.line_h - 1))

                    # Right gutter: end tag
                    right_x = m.seq_x0 + max(1, v_end - v_start) * m.char_w + m.char_w - sx
                    painter.setPen(QColor(180, 188, 200))
                    painter.drawText(right_x, text_y, right_tag)

                # Bottom Insight II tick ruler under this block
                ruler_y = block_y + (m.header_rows + len(rows)) * m.line_h + 3
                ruler_x0 = m.seq_x0 + max(0, col_start + off - v_start) * m.char_w - sx
                ruler_x1 = m.seq_x0 + max(1, v_end - v_start) * m.char_w - sx
                painter.setPen(QPen(QColor(135, 145, 160), 1))
                painter.drawLine(int(ruler_x0), int(ruler_y), int(ruler_x1), int(ruler_y))
                for c in range(col_start, col_end):
                    if (c + 1) % 10 == 0 or c == col_start:
                        tx = int(m.seq_x0 + (c + off - v_start) * m.char_w + m.char_w * 0.5 - sx)
                        painter.drawLine(tx, int(ruler_y), tx, int(ruler_y + 5))
        finally:
            if painter.isActive():
                painter.end()

    # ------------------------------------------------------------------
    # Mouse interaction (Insight II + Color mode + Reorder)
    # ------------------------------------------------------------------

    def _emit_hover(self, text: str) -> None:
        if text != self._last_hover_text:
            self._last_hover_text = text
            self.hoverInfoChanged.emit(text)

    def _collect_column_targets(self, col_a: int, col_b: int) -> list[tuple[str, int]]:
        c0 = max(0, min(col_a, col_b))
        c1 = max(col_a, col_b)
        targets: list[tuple[str, int]] = []
        for row in self.project.alignment.rows:
            st = self.project.structure_by_id(row.structure_id)
            if st is None:
                continue
            limit = min(c1 + 1, len(row.cells))
            for c in range(c0, limit):
                cell_val = row.cells[c]
                if cell_val is not None and 0 <= cell_val < len(st.protein_residue_indices):
                    targets.append((st.id, st.protein_residue_indices[cell_val]))
        return targets

    def _show_name_context_menu(self, structure_id: str, global_pos) -> None:
        st = self.project.structure_by_id(structure_id)
        if st is None:
            return
        menu = QMenu(self)
        act_rename = menu.addAction(f"Rename '{st.name}'...")
        menu.addSeparator()
        act_col = menu.addAction(f"Color Whole '{st.name}'...")
        act_elem = menu.addAction(f"Reset '{st.name}' to Element Colors")
        menu.addSeparator()
        act_rebuild = menu.addAction(f"Rebuild Missing Sidechains in '{st.name}'")
        menu.addSeparator()
        act_only = menu.addAction(f"Show Only '{st.name}'")
        act_all = menu.addAction("Show All Structures")
        menu.addSeparator()
        act_remove = menu.addAction(f"Remove '{st.name}' from Project")
        chosen = menu.exec(global_pos)
        if chosen == act_rename:
            self.renameStructureRequested.emit(st.id)
        elif chosen == act_col:
            self.colorStructureRequested.emit(st.id)
        elif chosen == act_elem:
            self.resetStructureColorRequested.emit(st.id)
        elif chosen == act_rebuild:
            self.rebuildSidechainsRequested.emit(st.id)
        elif chosen == act_only:
            self.showOnlyRequested.emit(st.id)
        elif chosen == act_all:
            self.showAllRequested.emit()
        elif chosen == act_remove:
            self.removeStructureRequested.emit(st.id)

    def leaveEvent(self, event) -> None:
        self._emit_hover("")
        super().leaveEvent(event)

    def _apply_mark_rect(self, r0: int, c0: int, r1: int, c1: int) -> None:
        lo_r, hi_r = max(0, min(r0, r1)), min(len(self.project.alignment.rows) - 1, max(r0, r1))
        lo_c, hi_c = max(0, min(c0, c1)), max(c0, c1)
        new_sel = set(self._mark_base_selection)
        for ri in range(lo_r, hi_r + 1):
            row = self.project.alignment.rows[ri]
            st = self.project.structure_by_id(row.structure_id)
            if st is None:
                continue
            limit = min(hi_c + 1, len(row.cells))
            for ci in range(lo_c, limit):
                val = row.cells[ci]
                if val is not None and 0 <= val < len(st.protein_residue_indices):
                    new_sel.add((st.id, st.protein_residue_indices[val]))
        if new_sel != self.project.selected_residues:
            self.project.selected_residues = new_sel
            self.project.notify("selection")

    def _apply_figure_range(self, cur_col: int) -> None:
        aln = self.project.alignment
        aln._normalize_lengths()
        aln.figure_mask = list(self._fig_before_mask)
        aln.nonlinear_mask = list(self._fig_before_nl_mask)
        lo_c = max(0, min(self._fig_drag_start_col, cur_col))
        hi_c = min(aln.num_cols - 1, max(self._fig_drag_start_col, cur_col))
        if self._fig_drag_nonlinear:
            aln.set_nonlinear_columns(range(lo_c, hi_c + 1), self._fig_drag_val)
        else:
            aln.set_figure_columns(range(lo_c, hi_c + 1), self._fig_drag_val)
        self.viewport().update()
        self.figureMaskChanged.emit()

    def _residue_at_cell(self, row_idx: int, gcol: int) -> tuple[str, int] | None:
        if not (0 <= row_idx < len(self.project.alignment.rows)):
            return None
        row = self.project.alignment.rows[row_idx]
        if not (0 <= gcol < len(row.cells)):
            return None
        cell_val = row.cells[gcol]
        if cell_val is None:
            return None
        st = self.project.structure_by_id(row.structure_id)
        if st is None or not (0 <= cell_val < len(st.protein_residue_indices)):
            return None
        res_idx = st.protein_residue_indices[cell_val]
        if not (0 <= res_idx < len(st.residues)):
            return None
        return (st.id, res_idx)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if not self.project.alignment.rows:
            return
        m = self._compute_metrics()
        region, row_idx, gcol, vcol = self._hit_test(event.position(), m)
        mods = event.modifiers()

        if region in ("figure_header", "nonlinear_header") and event.button() == Qt.LeftButton:
            aln = self.project.alignment
            aln._normalize_lengths()
            if 0 <= gcol < aln.num_cols:
                self._drag_kind = "figure_mask"
                self._fig_drag_nonlinear = (region == "nonlinear_header")
                self._fig_drag_start_col = gcol
                self._fig_before_mask = list(aln.figure_mask)
                self._fig_before_nl_mask = list(aln.nonlinear_mask)
                cur_val = aln.nonlinear_mask[gcol] if self._fig_drag_nonlinear else aln.figure_mask[gcol]
                self._fig_drag_val = not bool(cur_val)
                self._apply_figure_range(gcol)
            event.accept()
            return

        if region == "none" or row_idx < 0:
            return

        row = self.project.alignment.rows[row_idx]

        if region == "name" and event.button() == Qt.RightButton:
            if row.structure_id != self.project.active_structure_id:
                self.project.active_structure_id = row.structure_id
                self.project.notify("selection")
            self._show_name_context_menu(row.structure_id, event.globalPosition().toPoint())
            event.accept()
            return

        if self.project.mode == InteractionMode.MARK and event.button() == Qt.LeftButton:
            if region == "name":
                if row.structure_id != self.project.active_structure_id:
                    self.project.active_structure_id = row.structure_id
                    self.project.notify("selection")
                event.accept()
                return
            if region == "seq" and 0 <= gcol < self.project.alignment.num_cols:
                self._drag_kind = "mark"
                has_shift = bool(mods & Qt.ShiftModifier)
                has_ctrl = bool(mods & Qt.ControlModifier)
                anchor = self._mark_anchor_cell
                n_rows = len(self.project.alignment.rows)
                n_cols = self.project.alignment.num_cols
                if (
                    has_shift
                    and anchor is not None
                    and 0 <= anchor[0] < n_rows
                    and 0 <= anchor[1] < n_cols
                ):
                    ar, ac = anchor
                    self._drag_row = ar
                    self._drag_start_col = ac
                    self._mark_base_selection = set(self._mark_anchor_base)
                    self._apply_mark_rect(ar, ac, row_idx, gcol)
                else:
                    base = set(self.project.selected_residues) if has_ctrl else set()
                    self._mark_anchor_cell = (row_idx, gcol)
                    self._mark_anchor_base = set(base)
                    self._drag_row = row_idx
                    self._drag_start_col = gcol
                    self._mark_base_selection = base
                    self._apply_mark_rect(row_idx, gcol, row_idx, gcol)
                hit = self._residue_at_cell(row_idx, gcol)
                if hit is not None:
                    self.residueClicked.emit(*hit)
                event.accept()
                return

        if not (
            self.project.mode in (InteractionMode.COLOR, InteractionMode.MARK)
            and region == "seq"
            and (mods & (Qt.ControlModifier | Qt.ShiftModifier))
        ):
            if row.structure_id != self.project.active_structure_id:
                self.project.active_structure_id = row.structure_id
                self.project.notify("selection")

        if self.project.mode == InteractionMode.SUPERPOSE and event.button() == Qt.LeftButton:
            self.structureSuperposeClicked.emit(row.structure_id)
            event.accept()
            return

        # Color mode: paint residues in sequence window -> immediately syncs 3D
        if self.project.mode == InteractionMode.COLOR and event.button() == Qt.LeftButton and region == "seq":
            if (mods & Qt.ShiftModifier) and self._color_anchor_col is not None:
                targets = self._collect_column_targets(self._color_anchor_col, gcol)
                if targets:
                    self.project.execute(
                        ColorResiduesCommand(targets, self.project.active_color, "Color alignment column range"),
                        topic="color",
                    )
                self._color_anchor_col = gcol
                hit = self._residue_at_cell(row_idx, gcol)
                if hit is not None:
                    self.residueClicked.emit(*hit)
                event.accept()
                return
            if mods & Qt.ControlModifier:
                targets = self._collect_column_targets(gcol, gcol)
                if targets:
                    self.project.execute(
                        ColorResiduesCommand(targets, self.project.active_color, "Color alignment column"),
                        topic="color",
                    )
                self._color_anchor_col = gcol
                hit = self._residue_at_cell(row_idx, gcol)
                if hit is not None:
                    self.residueClicked.emit(*hit)
                event.accept()
                return

            self._color_anchor_col = gcol
            self._drag_kind = "color"
            self._color_drag_targets.clear()
            self._paint_cell_if_residue(row_idx, gcol)
            hit = self._residue_at_cell(row_idx, gcol)
            if hit is not None:
                self.residueClicked.emit(*hit)
            event.accept()
            return

        if region == "name" and (
            event.button() == Qt.MiddleButton
            or (event.button() == Qt.LeftButton and self.project.mode != InteractionMode.SUPERPOSE)
        ):
            self._drag_kind = "reorder"
            self._drag_row = row_idx
            self._reorder_target_row = row_idx
            self.viewport().update()
            event.accept()
            return

        if region == "seq":
            if gcol < 0 or gcol >= len(row.cells):
                return
            cell_val = row.cells[gcol]
            self._drag_before_snap = self.project.alignment.to_snapshot()
            self._drag_metrics = m
            self._drag_row = row_idx
            self._drag_start_col = gcol
            self._drag_start_vcol = vcol

            btn = event.button()
            if btn == Qt.RightButton:
                self._drag_kind = "rmb_res"
            elif btn == Qt.LeftButton:
                self._drag_kind = "lmb_res"
            elif btn == Qt.MiddleButton and cell_val is not None:
                self._drag_kind = "mmb_res"
            elif btn == Qt.MiddleButton and cell_val is None:
                self._drag_kind = "mmb_gap"
            else:
                self._drag_kind = None
                self._drag_before_snap = None
            hit = self._residue_at_cell(row_idx, gcol)
            if hit is not None:
                self.residueClicked.emit(*hit)
            event.accept()

    def _paint_cell_if_residue(self, row_idx: int, gcol: int) -> None:
        if not (0 <= row_idx < len(self.project.alignment.rows)):
            return
        row = self.project.alignment.rows[row_idx]
        if not (0 <= gcol < len(row.cells)):
            return
        cell_val = row.cells[gcol]
        if cell_val is None:
            return
        st = self.project.structure_by_id(row.structure_id)
        if st is None or not (0 <= cell_val < len(st.protein_residue_indices)):
            return
        res_idx = st.protein_residue_indices[cell_val]
        key = (st.id, res_idx)
        if key not in self._color_drag_targets:
            self._color_drag_targets[key] = True
            cmd = ColorResiduesCommand([key], self.project.active_color, "Color residue in sequence")
            self.project.execute(cmd, topic="color")

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._drag_kind is not None and event.buttons() == Qt.NoButton:
            self._drag_kind = None
            self._drag_before_snap = None
            self._drag_metrics = None
            self._reorder_target_row = -1
        if self._drag_kind is None:
            if event.buttons() == Qt.NoButton and self.project.alignment.rows:
                region, row_idx, gcol, _vcol = self._hit_test(event.position())
                if region == "seq" and 0 <= row_idx < len(self.project.alignment.rows):
                    row = self.project.alignment.rows[row_idx]
                    if 0 <= gcol < len(row.cells) and row.cells[gcol] is not None:
                        cell_val = row.cells[gcol]
                        st = self.project.structure_by_id(row.structure_id)
                        if st is not None and 0 <= cell_val < len(st.protein_residue_indices):
                            res_idx = st.protein_residue_indices[cell_val]
                            if 0 <= res_idx < len(st.residues):
                                res = st.residues[res_idx]
                                ins = res.ins_code.strip()
                                self._emit_hover(
                                    f"{st.name} | Chain {res.chain_id} | {res.res_name} {res.seq_num}{ins} ({res.one_letter})"
                                )
                                return
                self._emit_hover("")
            return

        if self._drag_kind == "figure_mask":
            region, _row_idx, gcol, _vcol = self._hit_test(event.position())
            if gcol >= 0:
                self._apply_figure_range(gcol)
            event.accept()
            return

        if self._drag_kind == "mark":
            region, row_idx, gcol, _vcol = self._hit_test(event.position())
            if row_idx >= 0 and gcol >= 0:
                self._apply_mark_rect(self._drag_row, self._drag_start_col, row_idx, gcol)
            event.accept()
            return

        if self._drag_kind == "color":
            region, row_idx, gcol, _vcol = self._hit_test(event.position())
            if region == "seq":
                self._paint_cell_if_residue(row_idx, gcol)
            event.accept()
            return

        if self._drag_kind == "reorder":
            _region, row_idx, _gcol, _vcol = self._hit_test(event.position())
            if row_idx >= 0 and row_idx != self._reorder_target_row:
                self._reorder_target_row = row_idx
                self.viewport().update()
            event.accept()
            return

        if self._drag_before_snap is None or self._drag_metrics is None:
            return

        m = self._drag_metrics
        # Compute virtual column cleanly using frozen drag metrics (wrap-aware!)
        eff_sx = 0 if self.project.preferences.sequence_wrap else self.horizontalScrollBar().value()
        x = event.position().x() + eff_sx
        y = event.position().y() + self.verticalScrollBar().value() - 8
        block_idx = max(0, int(y // m.block_h)) if self.project.preferences.sequence_wrap else 0
        local_col = max(0, min(m.wrap_width - 1, int((x - m.seq_x0) // m.char_w)))
        cur_vcol = block_idx * m.wrap_width + local_col
        delta = compute_drag_column_delta(self._drag_start_vcol, cur_vcol)

        aln = self.project.alignment
        aln.restore_snapshot(self._drag_before_snap)

        if self._drag_kind == "rmb_res":
            if delta > 0:
                aln.shift_suffix_right(self._drag_row, self._drag_start_col, delta)
            elif delta < 0:
                aln.pull_suffix_left(self._drag_row, self._drag_start_col, -delta)
        elif self._drag_kind == "lmb_res":
            if delta < 0:
                aln.shift_prefix_left(self._drag_row, self._drag_start_col, -delta)
            elif delta > 0:
                aln.pull_prefix_right(self._drag_row, self._drag_start_col, delta)
        elif self._drag_kind == "mmb_res":
            if delta != 0:
                aln.shift_whole_row(self._drag_row, delta)
        elif self._drag_kind == "mmb_gap":
            if delta != 0:
                aln.shift_gap_block(self._drag_row, self._drag_start_col, delta)

        self.sync_scrollbars()
        event.accept()

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        kind = self._drag_kind
        self._drag_kind = None

        if kind == "reorder":
            target = self._reorder_target_row
            self._reorder_target_row = -1
            if 0 <= target < len(self.project.alignment.rows) and target != self._drag_row:
                self.project.execute(ReorderStructuresCommand(self._drag_row, target), topic="order")
            else:
                self.viewport().update()
            event.accept()
            return

        if kind in ("rmb_res", "lmb_res", "mmb_res", "mmb_gap") and self._drag_before_snap is not None:
            self.project.alignment.trim_common_edges()
            after = self.project.alignment.to_snapshot()
            before = self._drag_before_snap
            self._drag_before_snap = None
            self._drag_metrics = None
            if after != before:
                self.project.execute(AlignmentSnapshotCommand(before, after, "Shift sequence alignment"), topic="alignment")
            else:
                self.sync_scrollbars()
            event.accept()
            return

        self._drag_before_snap = None
        self._drag_metrics = None


class SequenceWindow(QWidget):
    """Independent Insight II-style Sequence Alignment window."""

    exportFastaRequested = Signal()
    exportDocxRequested = Signal()
    hoverInfoChanged = Signal(str)
    showOnlyRequested = Signal(str)
    showAllRequested = Signal()
    removeStructureRequested = Signal(str)
    renameStructureRequested = Signal(str)
    colorStructureRequested = Signal(str)
    resetStructureColorRequested = Signal(str)
    rebuildSidechainsRequested = Signal(str)
    markModeRequested = Signal()
    figureModeRequested = Signal()
    fitBySelectionRequested = Signal()
    figureMaskChanged = Signal()
    residueClicked = Signal(str, int)

    def __init__(self, project: ProjectState, parent=None) -> None:
        super().__init__(parent)
        self.project = project
        self.setWindowTitle("Prometeus — Sequence Alignment")
        self.resize(1020, 480)

        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(0)

        bar = QWidget(self)
        bar.setMinimumWidth(200)
        bar.setStyleSheet("background-color: #161a20; color: #dbe2ec; border-bottom: 1px solid #30363d;")
        bar_layout = QHBoxLayout(bar)
        bar_layout.setContentsMargins(8, 5, 8, 5)
        bar_layout.setSpacing(8)

        self.chk_wrap = QCheckBox("Wrap")
        self.chk_wrap.setChecked(project.preferences.sequence_wrap)
        self.chk_wrap.toggled.connect(self._on_wrap_toggled)
        bar_layout.addWidget(self.chk_wrap)

        self.btn_shift_left = QPushButton("◀")
        self.btn_shift_left.setFixedWidth(26)
        self.btn_shift_left.setToolTip("Shift entire alignment view/wrap left by 5 columns")
        self.btn_shift_left.clicked.connect(lambda: self.canvas.nudge_horizontal(-5))
        bar_layout.addWidget(self.btn_shift_left)

        self.btn_shift_right = QPushButton("▶")
        self.btn_shift_right.setFixedWidth(26)
        self.btn_shift_right.setToolTip("Shift entire alignment view/wrap right by 5 columns")
        self.btn_shift_right.clicked.connect(lambda: self.canvas.nudge_horizontal(5))
        bar_layout.addWidget(self.btn_shift_right)

        bar_layout.addWidget(QLabel("Font:"))
        self.spin_font = QSpinBox()
        self.spin_font.setRange(8, 28)
        self.spin_font.setValue(project.preferences.sequence_font_size)
        self.spin_font.valueChanged.connect(self._on_font_changed)
        bar_layout.addWidget(self.spin_font)

        self.combo_style = QComboBox()
        self.combo_style.addItem("Colored Letters", "text")
        self.combo_style.addItem("Colored Blocks", "block")
        idx = self.combo_style.findData(project.preferences.sequence_color_mode)
        if idx >= 0:
            self.combo_style.setCurrentIndex(idx)
        self.combo_style.currentIndexChanged.connect(self._on_color_style_changed)
        bar_layout.addWidget(self.combo_style)

        self.btn_mark = QPushButton("Mark [m]")
        self.btn_mark.setToolTip("Mark blocks across sequences for Fit by Selection")
        self.btn_mark.clicked.connect(self.markModeRequested.emit)
        bar_layout.addWidget(self.btn_mark)

        self.btn_fit_sel = QPushButton("Fit by Sel")
        self.btn_fit_sel.setToolTip("Superpose structures using currently marked residues")
        self.btn_fit_sel.clicked.connect(self.fitBySelectionRequested.emit)
        bar_layout.addWidget(self.btn_fit_sel)

        self.btn_figure = QPushButton("Figure [f]")
        self.btn_figure.setToolTip("Mark alignment blocks for publication DOCX export")
        self.btn_figure.clicked.connect(self.figureModeRequested.emit)
        bar_layout.addWidget(self.btn_figure)

        btn_fasta = QPushButton("FASTA...")
        btn_fasta.clicked.connect(self.exportFastaRequested.emit)
        bar_layout.addWidget(btn_fasta)

        btn_docx = QPushButton("DOCX...")
        btn_docx.setToolTip("Export publication alignment figure (.docx)")
        btn_docx.clicked.connect(self.exportDocxRequested.emit)
        bar_layout.addWidget(btn_docx)

        bar_layout.addStretch(1)
        hint = QLabel("c+Ctrl/Shift: col/range | m: mark | f: fig blocks | L/R/M drag: align")
        hint.setStyleSheet("color: #8b949e; font-size: 11px;")
        hint.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        bar_layout.addWidget(hint)

        root.addWidget(bar)

        self.canvas = SequenceCanvasWidget(project, self)
        self.canvas.hoverInfoChanged.connect(self.hoverInfoChanged.emit)
        self.canvas.showOnlyRequested.connect(self.showOnlyRequested.emit)
        self.canvas.showAllRequested.connect(self.showAllRequested.emit)
        self.canvas.removeStructureRequested.connect(self.removeStructureRequested.emit)
        self.canvas.renameStructureRequested.connect(self.renameStructureRequested.emit)
        self.canvas.colorStructureRequested.connect(self.colorStructureRequested.emit)
        self.canvas.resetStructureColorRequested.connect(self.resetStructureColorRequested.emit)
        self.canvas.rebuildSidechainsRequested.connect(self.rebuildSidechainsRequested.emit)
        self.canvas.figureMaskChanged.connect(self.figureMaskChanged.emit)
        self.canvas.residueClicked.connect(self.residueClicked.emit)
        root.addWidget(self.canvas, 1)

    def _on_wrap_toggled(self, checked: bool) -> None:
        self.project.preferences.sequence_wrap = checked
        self.canvas.reset_wrap_offset()

    def _on_font_changed(self, size: int) -> None:
        self.project.preferences.sequence_font_size = size
        self.canvas.sync_scrollbars()

    def _on_color_style_changed(self) -> None:
        self.project.preferences.sequence_color_mode = str(self.combo_style.currentData())
        self.canvas.viewport().update()

    def refresh(self) -> None:
        self.chk_wrap.blockSignals(True)
        self.chk_wrap.setChecked(self.project.preferences.sequence_wrap)
        self.chk_wrap.blockSignals(False)

        self.spin_font.blockSignals(True)
        self.spin_font.setValue(self.project.preferences.sequence_font_size)
        self.spin_font.blockSignals(False)

        idx = self.combo_style.findData(self.project.preferences.sequence_color_mode)
        if idx >= 0:
            self.combo_style.blockSignals(True)
            self.combo_style.setCurrentIndex(idx)
            self.combo_style.blockSignals(False)

        self.canvas.sync_scrollbars()
