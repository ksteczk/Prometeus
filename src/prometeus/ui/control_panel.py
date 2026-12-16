"""SPDBV/CLANS-inspired independent Control Panel for structures, residues, and ligands."""

from __future__ import annotations

from PySide6.QtCore import QEvent, Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QColorDialog,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QMenu,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from prometeus.core.commands import (
    BatchStructureVisibilityCommand,
    ColorResiduesCommand,
    RemoveStructureCommand,
    RenameStructureCommand,
    ReorderStructuresCommand,
    StructureVisibilityCommand,
    VisibilityCommand,
)
from prometeus.core.constants import RGB
from prometeus.core.project import InteractionMode, ProjectState
from prometeus.core.structure import ProteinStructure


def _structure_swatch_info(st: ProteinStructure) -> tuple[RGB | None, str]:
    """Summarize protein residue colors of *st* into ``(uniform_rgb, label)``."""
    colors = {st.residue_states[i].color for i in st.protein_residue_indices}
    if not colors or colors == {None}:
        return (None, "Elem")
    if len(colors) == 1:
        sole = next(iter(colors))
        if sole is not None:
            return (sole, "")
    return (None, "Mix")


def _apply_swatch_item(col_it: QTableWidgetItem, color: RGB | None, empty_label: str = "Elem") -> None:
    """Apply consistent color swatch styling and text to a table cell."""
    col_it.setData(Qt.UserRole + 1, (color, empty_label))
    if color is not None:
        col_it.setBackground(QColor(*color))
        col_it.setText("")
        col_it.setForeground(QColor(255, 255, 255))
    else:
        col_it.setBackground(QColor(55, 60, 68))
        col_it.setForeground(QColor(220, 227, 236))
        col_it.setText(empty_label)


class ControlPanelWindow(QWidget):
    """Floating Control Panel for managing loaded structures, residues, and ligands."""

    resetPivotRequested = Signal()
    fitViewRequested = Signal()
    fitBySelectionRequested = Signal()
    rebuildSidechainsRequested = Signal(str)

    def __init__(self, project: ProjectState, parent=None) -> None:
        super().__init__(parent)
        self.project = project
        self.setWindowTitle("Prometeus — Control Panel")
        self.resize(410, 720)
        self._refreshing = False
        self._rendered_active_id: str | None = None
        self._drag_paint_col: int | None = None
        self._drag_paint_state: bool | None = None
        self._mark_drag_start_row: int | None = None
        self._mark_anchor_row: int | None = None
        self._mark_anchor_base: set[tuple[str, int]] = set()
        self._mark_base_selection: set[tuple[str, int]] = set()
        self._struct_reorder_from_row: int | None = None
        self._res_idx_to_row: dict[int, int] = {}
        self._lig_idx_to_row: dict[int, int] = {}

        root = QVBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)
        root.setSpacing(6)

        # Quick view buttons
        top_btns = QHBoxLayout()
        btn_fit = QPushButton("Fit View")
        btn_fit.clicked.connect(self.fitViewRequested.emit)
        btn_pivot = QPushButton("Reset Pivot (COM)")
        btn_pivot.clicked.connect(self.resetPivotRequested.emit)
        self.btn_show_only = QPushButton("Show Only *")
        self.btn_show_only.setToolTip("Hide all structures except the active (*) reference structure")
        self.btn_show_only.clicked.connect(self.show_only_active)
        self.btn_show_all = QPushButton("Show All")
        self.btn_show_all.setToolTip("Make all loaded structures visible")
        self.btn_show_all.clicked.connect(self.show_all_structures)
        top_btns.addWidget(btn_fit)
        top_btns.addWidget(btn_pivot)
        top_btns.addWidget(self.btn_show_only)
        top_btns.addWidget(self.btn_show_all)
        root.addLayout(top_btns)

        all_btns = QHBoxLayout()
        self.btn_all_bb_on = QPushButton("ALL BB On")
        self.btn_all_bb_on.clicked.connect(lambda: self.set_all_aspect("backbone", True))
        self.btn_all_bb_off = QPushButton("ALL BB Off")
        self.btn_all_bb_off.clicked.connect(lambda: self.set_all_aspect("backbone", False))
        self.btn_all_sc_on = QPushButton("ALL SC On")
        self.btn_all_sc_on.clicked.connect(lambda: self.set_all_aspect("sidechain", True))
        self.btn_all_sc_off = QPushButton("ALL SC Off")
        self.btn_all_sc_off.clicked.connect(lambda: self.set_all_aspect("sidechain", False))
        self.btn_fit_sel = QPushButton("Fit by Sel")
        self.btn_fit_sel.setToolTip("Superpose structures using marked/selected residues")
        self.btn_fit_sel.clicked.connect(self.fitBySelectionRequested.emit)
        for b in (self.btn_all_bb_on, self.btn_all_bb_off, self.btn_all_sc_on, self.btn_all_sc_off, self.btn_fit_sel):
            all_btns.addWidget(b)
        root.addLayout(all_btns)

        splitter = QSplitter(Qt.Vertical, self)
        root.addWidget(splitter, 1)

        # --- Structures list ---
        struct_box = QWidget(splitter)
        sl = QVBoxLayout(struct_box)
        sl.setContentsMargins(0, 0, 0, 0)
        sl.setSpacing(3)
        lbl_s = QLabel("Structures (click row; MMB drag: reorder; RMB: menu)")
        lbl_s.setStyleSheet("font-weight: bold;")
        sl.addWidget(lbl_s)

        self.struct_table = QTableWidget(0, 8, struct_box)
        self.struct_table.setHorizontalHeaderLabels(["Vis", "Name", "Cα", "BB", "SC", "Lig", "Col", ""])
        self.struct_table.verticalHeader().setVisible(False)
        self.struct_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.struct_table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.struct_table.setContextMenuPolicy(Qt.CustomContextMenu)
        self.struct_table.customContextMenuRequested.connect(self._on_struct_context_menu)
        self.struct_table.viewport().installEventFilter(self)
        hdr = self.struct_table.horizontalHeader()
        hdr.setSectionResizeMode(0, QHeaderView.Fixed)
        self.struct_table.setColumnWidth(0, 30)
        hdr.setSectionResizeMode(1, QHeaderView.Stretch)
        for col, w in ((2, 28), (3, 28), (4, 28), (5, 28), (6, 38), (7, 26)):
            hdr.setSectionResizeMode(col, QHeaderView.Fixed)
            self.struct_table.setColumnWidth(col, w)
        if (it_scol := self.struct_table.horizontalHeaderItem(6)) is not None:
            it_scol.setToolTip("Click a structure's Col cell to color whole protein (Shift-click: Element colors)")
        self.struct_table.itemChanged.connect(self._on_struct_item_changed)
        self.struct_table.cellClicked.connect(self._on_struct_cell_clicked)
        sl.addWidget(self.struct_table)

        # --- Active Structure Residues (SPDBV-style) ---
        res_box = QWidget(splitter)
        rl = QVBoxLayout(res_box)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(3)
        self.lbl_res_title = QLabel("Residues (click header Cα/BB/SC/Col to apply)")
        self.lbl_res_title.setStyleSheet("font-weight: bold;")
        rl.addWidget(self.lbl_res_title)

        self.res_table = QTableWidget(0, 7, res_box)
        self.res_table.setHorizontalHeaderLabels(["Ch", "SS", "Group", "Cα", "BB", "SC", "Col"])
        self.res_table.verticalHeader().setVisible(False)
        self.res_table.verticalHeader().setDefaultSectionSize(20)
        self.res_table.setSelectionMode(QAbstractItemView.NoSelection)
        rhdr = self.res_table.horizontalHeader()
        rhdr.setSectionResizeMode(2, QHeaderView.Stretch)
        for col, w in ((0, 30), (1, 26), (3, 30), (4, 30), (5, 30), (6, 44)):
            rhdr.setSectionResizeMode(col, QHeaderView.Fixed)
            self.res_table.setColumnWidth(col, w)
        if (it_rcol := self.res_table.horizontalHeaderItem(6)) is not None:
            it_rcol.setToolTip(
                "Click: color selected residues (or whole active structure if none selected) | Shift-click: Element colors"
            )
        rhdr.sectionClicked.connect(self._on_res_header_clicked)
        self.res_table.itemChanged.connect(self._on_res_item_changed)
        self.res_table.cellClicked.connect(self._on_res_cell_clicked)
        self.res_table.cellPressed.connect(self._on_res_cell_pressed)
        self.res_table.cellEntered.connect(self._on_res_cell_entered)
        rl.addWidget(self.res_table)

        # --- Ligands / HETATM ---
        lig_box = QWidget(splitter)
        ll = QVBoxLayout(lig_box)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.setSpacing(3)
        lbl_l = QLabel("Ligands / HETATM (active structure)")
        lbl_l.setStyleSheet("font-weight: bold;")
        ll.addWidget(lbl_l)

        self.lig_table = QTableWidget(0, 5, lig_box)
        self.lig_table.setHorizontalHeaderLabels(["Ch", "Ligand", "Num", "Show", "Col"])
        self.lig_table.verticalHeader().setVisible(False)
        self.lig_table.verticalHeader().setDefaultSectionSize(20)
        self.lig_table.setSelectionMode(QAbstractItemView.NoSelection)
        lhdr = self.lig_table.horizontalHeader()
        lhdr.setSectionResizeMode(1, QHeaderView.Stretch)
        for col, w in ((0, 30), (2, 48), (3, 40), (4, 44)):
            lhdr.setSectionResizeMode(col, QHeaderView.Fixed)
            self.lig_table.setColumnWidth(col, w)
        lhdr.sectionClicked.connect(self._on_lig_header_clicked)
        self.lig_table.itemChanged.connect(self._on_lig_item_changed)
        self.lig_table.cellClicked.connect(self._on_lig_cell_clicked)
        ll.addWidget(self.lig_table)

        splitter.setSizes([160, 400, 130])

    def eventFilter(self, watched, event) -> bool:
        if watched is self.struct_table.viewport():
            etype = event.type()
            if etype == QEvent.MouseButtonPress and event.button() == Qt.MiddleButton:
                row = self.struct_table.rowAt(int(event.position().y()))
                if 0 <= row < len(self.project.structures):
                    self._struct_reorder_from_row = row
                    self.struct_table.selectRow(row)
                    self.struct_table.viewport().setCursor(Qt.SizeVerCursor)
                    return True
            elif etype == QEvent.MouseMove and self._struct_reorder_from_row is not None:
                n = self.struct_table.rowCount()
                if n > 0:
                    y = int(event.position().y())
                    row = self.struct_table.rowAt(y)
                    if row < 0:
                        row = 0 if y < 0 else n - 1
                    self.struct_table.selectRow(row)
                return True
            elif etype == QEvent.MouseButtonRelease and event.button() == Qt.MiddleButton and self._struct_reorder_from_row is not None:
                src = self._struct_reorder_from_row
                self._struct_reorder_from_row = None
                self.struct_table.viewport().unsetCursor()
                n = len(self.project.structures)
                if n > 1:
                    y = int(event.position().y())
                    dst = self.struct_table.rowAt(y)
                    if dst < 0:
                        dst = 0 if y < 0 else n - 1
                    if 0 <= dst < n and dst != src:
                        self.project.execute(
                            ReorderStructuresCommand(src, dst, "Reorder structures"),
                            topic="order",
                        )
                return True
        return super().eventFilter(watched, event)

    def _active_structure(self) -> ProteinStructure | None:
        if self.project.active_structure_id:
            st = self.project.structure_by_id(self.project.active_structure_id)
            if st is not None:
                return st
        return self.project.structures[0] if self.project.structures else None

    def refresh(self) -> None:
        self._refreshing = True
        self.struct_table.blockSignals(True)
        self.res_table.blockSignals(True)
        self.lig_table.blockSignals(True)
        self.struct_table.setUpdatesEnabled(False)
        self.res_table.setUpdatesEnabled(False)
        self.lig_table.setUpdatesEnabled(False)
        try:
            self._populate_structures()
            self._populate_residues_and_ligands()
        finally:
            self.struct_table.setUpdatesEnabled(True)
            self.res_table.setUpdatesEnabled(True)
            self.lig_table.setUpdatesEnabled(True)
            self.struct_table.blockSignals(False)
            self.res_table.blockSignals(False)
            self.lig_table.blockSignals(False)
            self._refreshing = False

    def refresh_colors(self) -> None:
        """Fast in-place color swatch update without recreating table rows or widgets."""
        st = self._active_structure()
        if st is None:
            if self.res_table.rowCount() != 0 or self.lig_table.rowCount() != 0:
                self.refresh()
            return
        if (
            self._rendered_active_id != st.id
            or self.res_table.rowCount() != len(st.protein_residue_indices)
            or self.lig_table.rowCount() != len(st.ligand_residue_indices)
        ):
            self.refresh()
            return

        self._refreshing = True
        self.struct_table.blockSignals(True)
        self.res_table.blockSignals(True)
        self.lig_table.blockSignals(True)
        try:
            for row_i, s_it in enumerate(self.project.structures):
                scol_it = self.struct_table.item(row_i, 6)
                if scol_it is None:
                    continue
                swatch_key = _structure_swatch_info(s_it)
                if scol_it.data(Qt.UserRole + 1) != swatch_key:
                    _apply_swatch_item(scol_it, swatch_key[0], swatch_key[1])

            for row_i, r_idx in enumerate(st.protein_residue_indices):
                rs = st.residue_states[r_idx]
                col_it = self.res_table.item(row_i, 6)
                if col_it is None:
                    continue
                if col_it.data(Qt.UserRole + 1) != (rs.color, "Elem"):
                    _apply_swatch_item(col_it, rs.color, "Elem")

            for row_i, r_idx in enumerate(st.ligand_residue_indices):
                rs = st.residue_states[r_idx]
                col_it = self.lig_table.item(row_i, 4)
                if col_it is None:
                    continue
                if col_it.data(Qt.UserRole + 1) != (rs.color, "Elem"):
                    _apply_swatch_item(col_it, rs.color, "Elem")
        finally:
            self.struct_table.blockSignals(False)
            self.res_table.blockSignals(False)
            self.lig_table.blockSignals(False)
            self._refreshing = False

    def refresh_display(self) -> None:
        """Fast in-place checkbox state update without recreating table rows or widgets."""
        active = self._active_structure()
        if self.struct_table.rowCount() != len(self.project.structures):
            self.refresh()
            return
        if active is None:
            if self.res_table.rowCount() != 0 or self.lig_table.rowCount() != 0:
                self.refresh()
            return
        if (
            self._rendered_active_id != active.id
            or self.res_table.rowCount() != len(active.protein_residue_indices)
            or self.lig_table.rowCount() != len(active.ligand_residue_indices)
        ):
            self.refresh()
            return

        def _sync_check(item: QTableWidgetItem | None, desired: bool) -> None:
            if item is None:
                return
            state = Qt.Checked if desired else Qt.Unchecked
            if item.checkState() != state:
                item.setCheckState(state)

        self._refreshing = True
        self.struct_table.blockSignals(True)
        self.res_table.blockSignals(True)
        self.lig_table.blockSignals(True)
        self.struct_table.setUpdatesEnabled(False)
        self.res_table.setUpdatesEnabled(False)
        self.lig_table.setUpdatesEnabled(False)
        try:
            for row_i, st in enumerate(self.project.structures):
                prot_states = [st.residue_states[i] for i in st.protein_residue_indices]
                lig_states = [st.residue_states[i] for i in st.ligand_residue_indices]
                _sync_check(self.struct_table.item(row_i, 0), st.visible)
                _sync_check(self.struct_table.item(row_i, 2), any(rs.show_ca for rs in prot_states))
                _sync_check(self.struct_table.item(row_i, 3), any(rs.show_backbone for rs in prot_states))
                _sync_check(self.struct_table.item(row_i, 4), any(rs.show_sidechain for rs in prot_states))
                _sync_check(self.struct_table.item(row_i, 5), any(rs.show_ligand for rs in lig_states))

            for row_i, r_idx in enumerate(active.protein_residue_indices):
                rs = active.residue_states[r_idx]
                _sync_check(self.res_table.item(row_i, 3), rs.show_ca)
                _sync_check(self.res_table.item(row_i, 4), rs.show_backbone)
                _sync_check(self.res_table.item(row_i, 5), rs.show_sidechain)

            for row_i, r_idx in enumerate(active.ligand_residue_indices):
                rs = active.residue_states[r_idx]
                _sync_check(self.lig_table.item(row_i, 3), rs.show_ligand)
        finally:
            self.struct_table.setUpdatesEnabled(True)
            self.res_table.setUpdatesEnabled(True)
            self.lig_table.setUpdatesEnabled(True)
            self.struct_table.blockSignals(False)
            self.res_table.blockSignals(False)
            self.lig_table.blockSignals(False)
            self._refreshing = False

    def refresh_selection(self) -> None:
        """Highlight marked/selected protein residues with a blue background on the Group column."""
        st = self._active_structure()
        if st is None:
            if self._rendered_active_id is not None:
                self.refresh()
            return
        if (
            self._rendered_active_id != st.id
            or self.res_table.rowCount() != len(st.protein_residue_indices)
        ):
            self.refresh()
            return

        self._refreshing = True
        self.res_table.blockSignals(True)
        try:
            blue_bg = QColor(37, 99, 235)
            white_fg = QColor(255, 255, 255)
            for row_i, r_idx in enumerate(st.protein_residue_indices):
                it_grp = self.res_table.item(row_i, 2)
                if it_grp is None:
                    continue
                if (st.id, r_idx) in self.project.selected_residues:
                    it_grp.setBackground(blue_bg)
                    it_grp.setForeground(white_fg)
                else:
                    it_grp.setData(Qt.BackgroundRole, None)
                    it_grp.setData(Qt.ForegroundRole, None)
        finally:
            self.res_table.blockSignals(False)
            self._refreshing = False

    def _make_check_item(self, checked: bool, user_data=None) -> QTableWidgetItem:
        it = QTableWidgetItem()
        it.setFlags(Qt.ItemIsEnabled | Qt.ItemIsUserCheckable | Qt.ItemIsSelectable)
        it.setCheckState(Qt.Checked if checked else Qt.Unchecked)
        if user_data is not None:
            it.setData(Qt.UserRole, user_data)
        return it

    def _populate_structures(self) -> None:
        self.struct_table.setRowCount(len(self.project.structures))
        active = self._active_structure()
        for row_i, st in enumerate(self.project.structures):
            self.struct_table.setItem(row_i, 0, self._make_check_item(st.visible, st.id))

            name_it = QTableWidgetItem(st.name)
            name_it.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            name_it.setData(Qt.UserRole, st.id)
            self.struct_table.setItem(row_i, 1, name_it)

            prot_states = [st.residue_states[i] for i in st.protein_residue_indices]
            lig_states = [st.residue_states[i] for i in st.ligand_residue_indices]
            any_ca = any(rs.show_ca for rs in prot_states)
            any_bb = any(rs.show_backbone for rs in prot_states)
            any_sc = any(rs.show_sidechain for rs in prot_states)
            any_lig = any(rs.show_ligand for rs in lig_states)

            self.struct_table.setItem(row_i, 2, self._make_check_item(any_ca, st.id))
            self.struct_table.setItem(row_i, 3, self._make_check_item(any_bb, st.id))
            self.struct_table.setItem(row_i, 4, self._make_check_item(any_sc, st.id))
            self.struct_table.setItem(row_i, 5, self._make_check_item(any_lig, st.id))

            scol_it = QTableWidgetItem("")
            scol_it.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            scol_it.setData(Qt.UserRole, st.id)
            scol_it.setToolTip(f"Color whole '{st.name}' (Shift-click: reset to Element colors)")
            s_rgb, s_lbl = _structure_swatch_info(st)
            _apply_swatch_item(scol_it, s_rgb, s_lbl)
            self.struct_table.setItem(row_i, 6, scol_it)

            btn_del = QPushButton("×")
            btn_del.setFixedWidth(26)
            btn_del.setToolTip(f"Remove {st.name}")
            btn_del.clicked.connect(
                lambda _checked=False, sid=st.id: self.project.execute(RemoveStructureCommand(sid), topic="all")
            )
            self.struct_table.setCellWidget(row_i, 7, btn_del)

            if active is not None and st.id == active.id:
                self.struct_table.selectRow(row_i)

    def _populate_residues_and_ligands(self) -> None:
        st = self._active_structure()
        self._res_idx_to_row.clear()
        self._lig_idx_to_row.clear()
        if st is None:
            self._rendered_active_id = None
            self.lbl_res_title.setText("Residues (no structure loaded)")
            self.res_table.setRowCount(0)
            self.lig_table.setRowCount(0)
            return

        if self._rendered_active_id != st.id:
            self._mark_anchor_row = None
            self._mark_anchor_base = set()
        self._rendered_active_id = st.id
        self.lbl_res_title.setText(f"Residues — {st.name} (click Cα/BB/SC/Col header)")
        self.res_table.setRowCount(len(st.protein_residue_indices))
        for row_i, r_idx in enumerate(st.protein_residue_indices):
            self._res_idx_to_row[r_idx] = row_i
            res = st.residues[r_idx]
            rs = st.residue_states[r_idx]

            it_ch = QTableWidgetItem(res.chain_id)
            it_ch.setFlags(Qt.ItemIsEnabled)
            it_ss = QTableWidgetItem(res.sec_struct if res.sec_struct != " " else "")
            it_ss.setFlags(Qt.ItemIsEnabled)
            it_grp = QTableWidgetItem(res.display_label)
            it_grp.setFlags(Qt.ItemIsEnabled)
            it_grp.setData(Qt.UserRole, r_idx)
            if (st.id, r_idx) in self.project.selected_residues:
                it_grp.setBackground(QColor(37, 99, 235))
                it_grp.setForeground(QColor(255, 255, 255))

            self.res_table.setItem(row_i, 0, it_ch)
            self.res_table.setItem(row_i, 1, it_ss)
            self.res_table.setItem(row_i, 2, it_grp)
            self.res_table.setItem(row_i, 3, self._make_check_item(rs.show_ca, r_idx))
            self.res_table.setItem(row_i, 4, self._make_check_item(rs.show_backbone, r_idx))
            self.res_table.setItem(row_i, 5, self._make_check_item(rs.show_sidechain, r_idx))

            col_it = QTableWidgetItem("")
            col_it.setFlags(Qt.ItemIsEnabled)
            col_it.setData(Qt.UserRole, r_idx)
            _apply_swatch_item(col_it, rs.color, "Elem")
            self.res_table.setItem(row_i, 6, col_it)

        self.lig_table.setRowCount(len(st.ligand_residue_indices))
        for row_i, r_idx in enumerate(st.ligand_residue_indices):
            self._lig_idx_to_row[r_idx] = row_i
            res = st.residues[r_idx]
            rs = st.residue_states[r_idx]
            it_ch = QTableWidgetItem(res.chain_id)
            it_ch.setFlags(Qt.ItemIsEnabled)
            it_nm = QTableWidgetItem(res.res_name)
            it_nm.setFlags(Qt.ItemIsEnabled)
            it_num = QTableWidgetItem(f"{res.seq_num}{res.ins_code.strip()}")
            it_num.setFlags(Qt.ItemIsEnabled)

            self.lig_table.setItem(row_i, 0, it_ch)
            self.lig_table.setItem(row_i, 1, it_nm)
            self.lig_table.setItem(row_i, 2, it_num)
            self.lig_table.setItem(row_i, 3, self._make_check_item(rs.show_ligand, r_idx))

            col_it = QTableWidgetItem("")
            col_it.setFlags(Qt.ItemIsEnabled)
            col_it.setData(Qt.UserRole, r_idx)
            _apply_swatch_item(col_it, rs.color, "Elem")
            self.lig_table.setItem(row_i, 4, col_it)

    # ------------------------------------------------------------------
    # Handlers & Global Visibility Helpers
    # ------------------------------------------------------------------

    def scroll_to_residue(self, structure_id: str, residue_idx: int) -> bool:
        """Scroll the active residue/ligand table so *residue_idx* of *structure_id* is centered in view."""
        st = self._active_structure()
        if st is None or st.id != structure_id:
            return False
        if self._rendered_active_id != st.id:
            self.refresh()
        for s_row, s_it in enumerate(self.project.structures):
            if s_it.id == structure_id:
                name_it = self.struct_table.item(s_row, 1)
                if name_it is not None:
                    self.struct_table.scrollToItem(name_it, QAbstractItemView.EnsureVisible)
                break
        row_i = self._res_idx_to_row.get(residue_idx)
        if row_i is not None and 0 <= row_i < self.res_table.rowCount():
            it = self.res_table.item(row_i, 2)
            if it is not None:
                self.res_table.setCurrentCell(row_i, 2)
                self.res_table.scrollToItem(it, QAbstractItemView.PositionAtCenter)
                return True
        lig_row = self._lig_idx_to_row.get(residue_idx)
        if lig_row is not None and 0 <= lig_row < self.lig_table.rowCount():
            it = self.lig_table.item(lig_row, 1)
            if it is not None:
                self.lig_table.setCurrentCell(lig_row, 1)
                self.lig_table.scrollToItem(it, QAbstractItemView.PositionAtCenter)
                return True
        return False

    def show_only_active(self, structure_id: str | None = None) -> None:
        if not self.project.structures:
            return
        target_id = structure_id or self.project.active_structure_id or self.project.structures[0].id
        target_st = self.project.structure_by_id(target_id)
        if target_st is None:
            return
        vmap = {st.id: (st.id == target_st.id) for st in self.project.structures}
        self.project.execute(BatchStructureVisibilityCommand(vmap, f"Show only {target_st.name}"), topic="display")

    def show_all_structures(self) -> None:
        if not self.project.structures:
            return
        vmap = {st.id: True for st in self.project.structures}
        self.project.execute(BatchStructureVisibilityCommand(vmap, "Show all structures"), topic="display")

    def set_all_aspect(self, aspect: str, visible: bool) -> None:
        targets = [
            (st.id, r_idx)
            for st in self.project.structures
            for r_idx in st.protein_residue_indices
        ]
        if targets:
            verb = "Show" if visible else "Hide"
            self.project.execute(
                VisibilityCommand(targets, aspect, visible, f"{verb} all {aspect}"),
                topic="display",
            )

    def color_structure(self, structure_id: str, color: RGB | None = None, *, prompt: bool = False) -> bool:
        """Color all protein residues of a structure (or reset to Element colors if *color* is None)."""
        st = self.project.structure_by_id(structure_id)
        if st is None or not st.protein_residue_indices:
            return False
        rgb = color
        if prompt:
            cur_rgb, _ = _structure_swatch_info(st)
            init = QColor(*cur_rgb) if cur_rgb else QColor(255, 255, 255)
            chosen = QColorDialog.getColor(init, self, f"Choose Color for Structure '{st.name}'")
            if not chosen.isValid():
                return False
            rgb = (chosen.red(), chosen.green(), chosen.blue())
        targets = [(st.id, r_idx) for r_idx in st.protein_residue_indices]
        label = f"Color {st.name}" if rgb is not None else f"Reset {st.name} colors"
        self.project.dirty_structure_ids = {st.id}
        self.project.execute(ColorResiduesCommand(targets, rgb, label), topic="color")
        return True

    def color_selection(self, color: RGB | None = None, *, prompt: bool = False) -> bool:
        """Color all currently selected/marked residues (or reset to Element colors if *color* is None)."""
        targets = list(self.project.selected_residues)
        if not targets:
            return False
        rgb = color
        if prompt:
            init = QColor(255, 255, 255)
            for sid, r_idx in targets:
                st = self.project.structure_by_id(sid)
                if st is not None and 0 <= r_idx < len(st.residue_states) and st.residue_states[r_idx].color is not None:
                    init = QColor(*st.residue_states[r_idx].color)
                    break
            chosen = QColorDialog.getColor(init, self, f"Choose Color for {len(targets)} Selected Residue(s)")
            if not chosen.isValid():
                return False
            rgb = (chosen.red(), chosen.green(), chosen.blue())
        label = "Color selected residues" if rgb is not None else "Reset selected residues color"
        self.project.dirty_structure_ids = {sid for sid, _ in targets}
        self.project.execute(ColorResiduesCommand(targets, rgb, label), topic="color")
        return True

    def rename_structure(self, structure_id: str, new_name: str | None = None, *, prompt: bool = True) -> bool:
        """Rename a loaded structure object with Undo/Redo support."""
        st = self.project.structure_by_id(structure_id)
        if st is None:
            return False
        name = new_name
        if prompt:
            entered, ok = QInputDialog.getText(
                self,
                "Rename Structure",
                f"New name for '{st.name}':",
                text=st.name,
            )
            if not ok:
                return False
            name = entered
        if name is None or not name.strip() or name.strip() == st.name:
            return False
        self.project.execute(
            RenameStructureCommand(st.id, name.strip(), f"Rename {st.name}"),
            topic="all",
        )
        return True

    def _on_struct_context_menu(self, pos) -> None:
        item = self.struct_table.itemAt(pos)
        if item is None:
            return
        row = item.row()
        name_it = self.struct_table.item(row, 1)
        if name_it is None:
            return
        sid = str(name_it.data(Qt.UserRole))
        st = self.project.structure_by_id(sid)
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
        act_rem = menu.addAction(f"Remove '{st.name}'")
        chosen = menu.exec(self.struct_table.viewport().mapToGlobal(pos))
        if chosen == act_rename:
            self.rename_structure(sid, prompt=True)
        elif chosen == act_col:
            self.color_structure(sid, prompt=True)
        elif chosen == act_elem:
            self.color_structure(sid, None, prompt=False)
        elif chosen == act_rebuild:
            self.rebuildSidechainsRequested.emit(sid)
        elif chosen == act_only:
            self.show_only_active(sid)
        elif chosen == act_all:
            self.show_all_structures()
        elif chosen == act_rem:
            self.project.execute(RemoveStructureCommand(sid), topic="all")

    def _on_struct_cell_clicked(self, row: int, col: int) -> None:
        it = self.struct_table.item(row, 1)
        if it is None:
            return
        sid = str(it.data(Qt.UserRole))
        if sid != self.project.active_structure_id:
            self.project.active_structure_id = sid
            self.project.notify("selection")
        if col == 6:
            shift = bool(QApplication.keyboardModifiers() & Qt.ShiftModifier)
            self.color_structure(sid, None, prompt=not shift)

    def _on_struct_item_changed(self, item: QTableWidgetItem) -> None:
        if self._refreshing:
            return
        col = item.column()
        sid = str(item.data(Qt.UserRole))
        st = self.project.structure_by_id(sid)
        if st is None:
            return
        checked = item.checkState() == Qt.Checked
        if col == 0:
            self.project.execute(StructureVisibilityCommand(sid, checked), topic="display")
        elif col in (2, 3, 4):
            aspect = {2: "ca", 3: "backbone", 4: "sidechain"}[col]
            targets = [(sid, r_idx) for r_idx in st.protein_residue_indices]
            if targets:
                self.project.execute(VisibilityCommand(targets, aspect, checked), topic="display")
        elif col == 5:
            targets = [(sid, r_idx) for r_idx in st.ligand_residue_indices]
            if targets:
                self.project.execute(VisibilityCommand(targets, "ligand", checked), topic="display")

    def _on_res_header_clicked(self, col: int) -> None:
        st = self._active_structure()
        if st is None:
            return
        if col == 6:
            shift = bool(QApplication.keyboardModifiers() & Qt.ShiftModifier)
            if self.project.selected_residues:
                self.color_selection(None, prompt=not shift)
            else:
                self.color_structure(st.id, None, prompt=not shift)
            return
        if col not in (3, 4, 5):
            return
        aspect = {3: "ca", 4: "backbone", 5: "sidechain"}[col]
        attr = {3: "show_ca", 4: "show_backbone", 5: "show_sidechain"}[col]
        any_on = any(getattr(st.residue_states[i], attr) for i in st.protein_residue_indices)
        targets = [(st.id, i) for i in st.protein_residue_indices]
        if targets:
            self.project.execute(VisibilityCommand(targets, aspect, not any_on), topic="display")

    def _on_lig_header_clicked(self, col: int) -> None:
        st = self._active_structure()
        if st is None or not st.ligand_residue_indices:
            return
        if col == 4:
            shift = bool(QApplication.keyboardModifiers() & Qt.ShiftModifier)
            targets = [(st.id, i) for i in st.ligand_residue_indices]
            if shift:
                self.project.dirty_structure_ids = {st.id}
                self.project.execute(ColorResiduesCommand(targets, None, f"Reset {st.name} ligands color"), topic="color")
                return
            cur = next((st.residue_states[i].color for i in st.ligand_residue_indices if st.residue_states[i].color is not None), None)
            chosen = QColorDialog.getColor(QColor(*cur) if cur else QColor(255, 255, 255), self, f"Choose Color for '{st.name}' Ligands")
            if chosen.isValid():
                rgb = (chosen.red(), chosen.green(), chosen.blue())
                self.project.dirty_structure_ids = {st.id}
                self.project.execute(ColorResiduesCommand(targets, rgb, f"Color {st.name} ligands"), topic="color")
            return
        if col != 3:
            return
        any_on = any(st.residue_states[i].show_ligand for i in st.ligand_residue_indices)
        targets = [(st.id, i) for i in st.ligand_residue_indices]
        self.project.execute(VisibilityCommand(targets, "ligand", not any_on), topic="display")

    def _on_res_item_changed(self, item: QTableWidgetItem) -> None:
        if self._refreshing:
            return
        col = item.column()
        if col not in (3, 4, 5):
            return
        st = self._active_structure()
        if st is None:
            return
        r_idx = int(item.data(Qt.UserRole))
        aspect = {3: "ca", 4: "backbone", 5: "sidechain"}[col]
        checked = item.checkState() == Qt.Checked
        self.project.execute(VisibilityCommand([(st.id, r_idx)], aspect, checked), topic="display")

    def _apply_res_mark_range(self, row0: int, row1: int) -> None:
        st = self._active_structure()
        if st is None:
            return
        lo = max(0, min(row0, row1))
        hi = min(len(st.protein_residue_indices) - 1, max(row0, row1))
        new_sel = set(self._mark_base_selection)
        for ri in range(lo, hi + 1):
            new_sel.add((st.id, st.protein_residue_indices[ri]))
        if new_sel != self.project.selected_residues:
            self.project.selected_residues = new_sel
            self.project.notify("selection")

    def _on_res_cell_pressed(self, row: int, col: int) -> None:
        if col in (3, 4, 5):
            self._mark_drag_start_row = None
            it = self.res_table.item(row, col)
            if it is not None:
                self._drag_paint_col = col
                self._drag_paint_state = it.checkState() != Qt.Checked
        elif col == 2 and self.project.mode in (InteractionMode.MARK, InteractionMode.NAVIGATE):
            self._drag_paint_col = None
            mods = QApplication.keyboardModifiers()
            if (mods & Qt.ShiftModifier) and self._mark_anchor_row is not None:
                self._mark_drag_start_row = self._mark_anchor_row
                self._mark_base_selection = (
                    set(self.project.selected_residues) if (mods & Qt.ControlModifier) else set(self._mark_anchor_base)
                )
                self._apply_res_mark_range(self._mark_anchor_row, row)
            else:
                self._mark_anchor_row = row
                self._mark_anchor_base = set(self.project.selected_residues) if (mods & Qt.ControlModifier) else set()
                self._mark_base_selection = set(self._mark_anchor_base)
                self._mark_drag_start_row = row
                self._apply_res_mark_range(row, row)
        else:
            self._drag_paint_col = None
            self._mark_drag_start_row = None

    def _on_res_cell_entered(self, row: int, col: int) -> None:
        if not (QApplication.mouseButtons() & Qt.LeftButton):
            self._drag_paint_col = None
            self._mark_drag_start_row = None
            return
        if self._mark_drag_start_row is not None and self.project.mode in (InteractionMode.MARK, InteractionMode.NAVIGATE):
            self._apply_res_mark_range(self._mark_drag_start_row, row)
            return
        if self._drag_paint_col is not None and col == self._drag_paint_col and self._drag_paint_state is not None:
            it = self.res_table.item(row, col)
            if it is not None:
                want = Qt.Checked if self._drag_paint_state else Qt.Unchecked
                if it.checkState() != want:
                    it.setCheckState(want)

    def _on_res_cell_clicked(self, row: int, col: int) -> None:
        self._drag_paint_col = None
        self._mark_drag_start_row = None
        if col != 6:
            return
        st = self._active_structure()
        if st is None:
            return
        r_idx = int(self.res_table.item(row, 6).data(Qt.UserRole))
        cur = st.residue_states[r_idx].color
        chosen = QColorDialog.getColor(QColor(*cur) if cur else QColor(255, 255, 255), self, "Choose Residue Color")
        if chosen.isValid():
            rgb = (chosen.red(), chosen.green(), chosen.blue())
            self.project.execute(ColorResiduesCommand([(st.id, r_idx)], rgb), topic="color")

    def _on_lig_item_changed(self, item: QTableWidgetItem) -> None:
        if self._refreshing or item.column() != 3:
            return
        st = self._active_structure()
        if st is None:
            return
        r_idx = int(item.data(Qt.UserRole))
        checked = item.checkState() == Qt.Checked
        self.project.execute(VisibilityCommand([(st.id, r_idx)], "ligand", checked), topic="display")

    def _on_lig_cell_clicked(self, row: int, col: int) -> None:
        if col != 4:
            return
        st = self._active_structure()
        if st is None:
            return
        r_idx = int(self.lig_table.item(row, 4).data(Qt.UserRole))
        cur = st.residue_states[r_idx].color
        chosen = QColorDialog.getColor(QColor(*cur) if cur else QColor(255, 255, 255), self, "Choose Ligand Color")
        if chosen.isValid():
            rgb = (chosen.red(), chosen.green(), chosen.blue())
            self.project.execute(ColorResiduesCommand([(st.id, r_idx)], rgb), topic="color")
