"""Insight II-style independent Sequence Alignment window with interactive mouse dragging."""

from __future__ import annotations

from dataclasses import dataclass
import math

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QFontMetrics, QMouseEvent, QPainter, QPen
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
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

    def __init__(self, project: ProjectState, parent=None) -> None:
        super().__init__(parent)
        self.project = project
        self.setMouseTracking(True)
        self.viewport().setMouseTracking(True)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setStyleSheet("QAbstractScrollArea { background-color: #000000; border: none; }")

        # Drag state
        self._drag_kind: str | None = None  # "rmb_res" | "lmb_res" | "mmb_res" | "mmb_gap" | "reorder" | "color"
        self._drag_row: int = -1
        self._drag_start_col: int = 0
        self._drag_start_vcol: int = 0
        self._drag_before_snap: list[tuple[str, list[int | None]]] | None = None
        self._drag_metrics: _LayoutMetrics | None = None
        self._reorder_target_row: int = -1
        self._color_drag_targets: dict[tuple[str, int], bool] = {}

    def _font(self) -> QFont:
        font = QFont("Consolas", self.project.preferences.sequence_font_size)
        font.setStyleHint(QFont.Monospace)
        font.setFixedPitch(True)
        return font

    def _compute_metrics(self) -> _LayoutMetrics:
        fm = QFontMetrics(self._font())
        char_w = max(6, fm.horizontalAdvance("W"))
        line_h = max(12, fm.height() + 3)

        # Left gutter: 14 chars name + " (A1234) "
        left_gutter_w = char_w * 23
        right_gutter_w = char_w * 10
        seq_x0 = left_gutter_w

        n_rows = max(1, len(self.project.alignment.rows))
        n_cols = max(1, self.project.alignment.num_cols)
        vp_w = max(200, self.viewport().width())

        if self.project.preferences.sequence_wrap:
            avail_px = max(char_w * 10, vp_w - left_gutter_w - right_gutter_w - 16)
            wrap_width = max(10, avail_px // char_w)
            num_blocks = max(1, math.ceil(n_cols / wrap_width))
            total_w = vp_w
        else:
            wrap_width = n_cols
            num_blocks = 1
            total_w = left_gutter_w + wrap_width * char_w + right_gutter_w + 16

        block_rows = n_rows + 2  # sequences + ruler + spacer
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
            block_rows=block_rows,
            block_h=block_h,
            total_w=total_w,
            total_h=total_h,
        )

    def sync_scrollbars(self) -> None:
        m = self._compute_metrics()
        vp_w = max(1, self.viewport().width())
        vp_h = max(1, self.viewport().height())

        hbar = self.horizontalScrollBar()
        vbar = self.verticalScrollBar()
        hbar.setRange(0, max(0, m.total_w - vp_w))
        hbar.setPageStep(vp_w)
        hbar.setSingleStep(m.char_w * 4)

        vbar.setRange(0, max(0, m.total_h - vp_h))
        vbar.setPageStep(vp_h)
        vbar.setSingleStep(m.line_h * 2)
        self.viewport().update()

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self.sync_scrollbars()

    def _hit_test(self, pos: QPointF, metrics: _LayoutMetrics | None = None) -> tuple[str, int, int, int]:
        """Return (region, row_idx, global_col, virtual_col).

        region is 'name', 'seq', or 'none'.
        """
        m = metrics or self._compute_metrics()
        x = pos.x() + self.horizontalScrollBar().value()
        y = pos.y() + self.verticalScrollBar().value() - 8

        n_rows = len(self.project.alignment.rows)
        if n_rows == 0 or y < 0:
            return ("none", -1, -1, -1)

        block_idx = int(y // m.block_h)
        if block_idx < 0:
            block_idx = 0
        if not self.project.preferences.sequence_wrap:
            block_idx = 0

        local_row = int((y - block_idx * m.block_h) // m.line_h)
        if local_row < 0 or local_row >= n_rows:
            return ("none", -1, -1, -1)

        if x < m.seq_x0:
            return ("name", local_row, -1, -1)

        local_col = int((x - m.seq_x0) // m.char_w)
        local_col_clamped = max(0, min(m.wrap_width - 1, local_col))
        vcol = block_idx * m.wrap_width + local_col_clamped
        gcol = vcol
        return ("seq", local_row, gcol, vcol)

    def _edge_labels(self, row_idx: int, start_c: int, end_c: int) -> tuple[str, str]:
        row = self.project.alignment.rows[row_idx]
        st = self.project.structure_by_id(row.structure_id)
        if st is None or start_c >= len(row.cells):
            return ("( gap )", "( gap )")
        slice_cells = row.cells[start_c:end_c]
        first_pos = next((c for c in slice_cells if c is not None), None)
        last_pos = next((c for c in reversed(slice_cells) if c is not None), None)
        if first_pos is None:
            left_tag = "( gap )"
        else:
            r_idx = st.protein_residue_indices[first_pos]
            left_tag = f"({st.residue_label(r_idx):>5})"
        if last_pos is None:
            right_tag = "( gap )"
        else:
            r_idx = st.protein_residue_indices[last_pos]
            right_tag = f"({st.residue_label(r_idx):>5})"
        return (left_tag, right_tag)

    def paintEvent(self, event) -> None:
        painter = QPainter(self.viewport())
        painter.fillRect(self.viewport().rect(), QColor(0, 0, 0))
        painter.setFont(self._font())
        fm = painter.fontMetrics()

        rows = self.project.alignment.rows
        if not rows:
            painter.setPen(QColor(140, 150, 165))
            painter.drawText(20, 34, "No structures loaded. Drag & drop PDB/mmCIF files or use File -> Open.")
            painter.end()
            return

        m = self._compute_metrics()
        sx = self.horizontalScrollBar().value()
        sy = self.verticalScrollBar().value()
        vp_h = self.viewport().height()
        n_cols = self.project.alignment.num_cols
        color_mode = self.project.preferences.sequence_color_mode

        for b_idx in range(m.num_blocks):
            block_y = 8 + b_idx * m.block_h - sy
            if block_y + m.block_h < 0 or block_y > vp_h:
                continue

            col_start = b_idx * m.wrap_width
            col_end = min(n_cols, col_start + m.wrap_width)

            for r_idx, row in enumerate(rows):
                st = self.project.structure_by_id(row.structure_id)
                if st is None:
                    continue
                row_y = block_y + r_idx * m.line_h
                text_y = row_y + fm.ascent() + 1

                # Left gutter: name + start tag
                left_tag, right_tag = self._edge_labels(r_idx, col_start, col_end)
                short_name = st.name[:11]
                is_active = st.id == self.project.active_structure_id
                prefix = "* " if is_active else "  "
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
                painter.drawText(6 - sx, text_y, f"{prefix}{short_name:<11} {left_tag}")

                # Sequence columns
                for c in range(col_start, col_end):
                    cell_x = m.seq_x0 + (c - col_start) * m.char_w - sx
                    if cell_x + m.char_w < 0 or cell_x > self.viewport().width():
                        continue
                    cell_val = row.cells[c] if c < len(row.cells) else None
                    if cell_val is None:
                        painter.setPen(QColor(55, 185, 200))
                        painter.drawText(cell_x, text_y, "-")
                    else:
                        res_idx = st.protein_residue_indices[cell_val]
                        res = st.residues[res_idx]
                        rs = st.residue_states[res_idx]
                        ch = res.one_letter
                        if rs.color is not None and color_mode == "block":
                            bg = QColor(*rs.color)
                            painter.fillRect(QRectF(cell_x, row_y, m.char_w, m.line_h), bg)
                            lum = 0.299 * rs.color[0] + 0.587 * rs.color[1] + 0.114 * rs.color[2]
                            painter.setPen(QColor(0, 0, 0) if lum > 145 else QColor(255, 255, 255))
                        elif rs.color is not None:
                            painter.setPen(QColor(*rs.color))
                        else:
                            painter.setPen(QColor(230, 230, 230))
                        painter.drawText(cell_x, text_y, ch)

                        if (st.id, res_idx) in self.project.selected_residues:
                            painter.setPen(QPen(QColor(0, 240, 240), 1))
                            painter.drawRect(QRectF(cell_x, row_y, m.char_w - 1, m.line_h - 1))

                # Right gutter: end tag
                right_x = m.seq_x0 + (col_end - col_start) * m.char_w + m.char_w - sx
                painter.setPen(QColor(180, 188, 200))
                painter.drawText(right_x, text_y, right_tag)

            # Bottom Insight II tick ruler under this block
            ruler_y = block_y + len(rows) * m.line_h + 3
            ruler_x0 = m.seq_x0 - sx
            ruler_x1 = m.seq_x0 + max(1, col_end - col_start) * m.char_w - sx
            painter.setPen(QPen(QColor(135, 145, 160), 1))
            painter.drawLine(int(ruler_x0), int(ruler_y), int(ruler_x1), int(ruler_y))
            for c in range(col_start, col_end):
                if (c + 1) % 10 == 0 or c == col_start:
                    tx = int(m.seq_x0 + (c - col_start) * m.char_w + m.char_w * 0.5 - sx)
                    painter.drawLine(tx, int(ruler_y), tx, int(ruler_y + 5))

        painter.end()

    # ------------------------------------------------------------------
    # Mouse interaction (Insight II + Color mode + Reorder)
    # ------------------------------------------------------------------

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if not self.project.alignment.rows:
            return
        m = self._compute_metrics()
        region, row_idx, gcol, vcol = self._hit_test(event.position(), m)
        if region == "none" or row_idx < 0:
            return

        row = self.project.alignment.rows[row_idx]
        if row.structure_id != self.project.active_structure_id:
            self.project.active_structure_id = row.structure_id
            self.project.notify("selection")

        if self.project.mode == InteractionMode.SUPERPOSE and event.button() == Qt.LeftButton:
            self.structureSuperposeClicked.emit(row.structure_id)
            event.accept()
            return

        # Color mode: paint residues in sequence window -> immediately syncs 3D
        if self.project.mode == InteractionMode.COLOR and event.button() == Qt.LeftButton and region == "seq":
            self._drag_kind = "color"
            self._color_drag_targets.clear()
            self._paint_cell_if_residue(row_idx, gcol)
            event.accept()
            return

        if region == "name" and event.button() == Qt.LeftButton:
            self._drag_kind = "reorder"
            self._drag_row = row_idx
            self._reorder_target_row = row_idx
            self.viewport().update()
            event.accept()
            return

        if region == "seq":
            if gcol >= len(row.cells):
                return
            cell_val = row.cells[gcol]
            self._drag_before_snap = self.project.alignment.to_snapshot()
            self._drag_metrics = m
            self._drag_row = row_idx
            self._drag_start_col = gcol
            self._drag_start_vcol = vcol

            btn = event.button()
            if btn == Qt.RightButton and cell_val is not None:
                self._drag_kind = "rmb_res"
            elif btn == Qt.LeftButton and cell_val is not None:
                self._drag_kind = "lmb_res"
            elif btn == Qt.MiddleButton and cell_val is not None:
                self._drag_kind = "mmb_res"
            elif btn == Qt.MiddleButton and cell_val is None:
                self._drag_kind = "mmb_gap"
            else:
                self._drag_kind = None
                self._drag_before_snap = None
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
        if st is None:
            return
        res_idx = st.protein_residue_indices[cell_val]
        key = (st.id, res_idx)
        if key not in self._color_drag_targets:
            self._color_drag_targets[key] = True
            cmd = ColorResiduesCommand([key], self.project.active_color, "Color residue in sequence")
            self.project.execute(cmd, topic="color")

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._drag_kind is None:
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
        x = event.position().x() + self.horizontalScrollBar().value()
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
                self.project.execute(ReorderStructuresCommand(self._drag_row, target), topic="alignment")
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

    def __init__(self, project: ProjectState, parent=None) -> None:
        super().__init__(parent)
        self.project = project
        self.setWindowTitle("Prometeus — Sequence Alignment")
        self.resize(960, 480)

        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(0)

        bar = QWidget(self)
        bar.setStyleSheet("background-color: #161a20; color: #dbe2ec; border-bottom: 1px solid #30363d;")
        bar_layout = QHBoxLayout(bar)
        bar_layout.setContentsMargins(8, 5, 8, 5)
        bar_layout.setSpacing(10)

        self.chk_wrap = QCheckBox("Wrap lines")
        self.chk_wrap.setChecked(project.preferences.sequence_wrap)
        self.chk_wrap.toggled.connect(self._on_wrap_toggled)
        bar_layout.addWidget(self.chk_wrap)

        bar_layout.addWidget(QLabel("Font:"))
        self.spin_font = QSpinBox()
        self.spin_font.setRange(8, 28)
        self.spin_font.setValue(project.preferences.sequence_font_size)
        self.spin_font.valueChanged.connect(self._on_font_changed)
        bar_layout.addWidget(self.spin_font)

        bar_layout.addWidget(QLabel("Color style:"))
        self.combo_style = QComboBox()
        self.combo_style.addItem("Colored Letters", "text")
        self.combo_style.addItem("Colored Blocks", "block")
        idx = self.combo_style.findData(project.preferences.sequence_color_mode)
        if idx >= 0:
            self.combo_style.setCurrentIndex(idx)
        self.combo_style.currentIndexChanged.connect(self._on_color_style_changed)
        bar_layout.addWidget(self.combo_style)

        btn_fasta = QPushButton("Export FASTA...")
        btn_fasta.clicked.connect(self.exportFastaRequested.emit)
        bar_layout.addWidget(btn_fasta)

        bar_layout.addStretch(1)
        hint = QLabel("Click seq: set ref | RMB: shift right/pull left | LMB: shift left/pull right | MMB: move row/gap | Drag name: reorder")
        hint.setStyleSheet("color: #8b949e; font-size: 11px;")
        bar_layout.addWidget(hint)

        root.addWidget(bar)

        self.canvas = SequenceCanvasWidget(project, self)
        root.addWidget(self.canvas, 1)

    def _on_wrap_toggled(self, checked: bool) -> None:
        self.project.preferences.sequence_wrap = checked
        self.canvas.sync_scrollbars()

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
