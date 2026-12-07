"""SPDBV/CLANS-inspired independent Control Panel for structures, residues, and ligands."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QAbstractItemView,
    QColorDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from prometeus.core.commands import (
    ColorResiduesCommand,
    RemoveStructureCommand,
    StructureVisibilityCommand,
    VisibilityCommand,
)
from prometeus.core.project import ProjectState
from prometeus.core.structure import ProteinStructure


class ControlPanelWindow(QWidget):
    """Floating Control Panel for managing loaded structures, residues, and ligands."""

    resetPivotRequested = Signal()
    fitViewRequested = Signal()

    def __init__(self, project: ProjectState, parent=None) -> None:
        super().__init__(parent)
        self.project = project
        self.setWindowTitle("Prometeus — Control Panel")
        self.resize(410, 720)
        self._refreshing = False
        self._rendered_active_id: str | None = None
        self._drag_paint_col: int | None = None
        self._drag_paint_state: bool | None = None

        root = QVBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)
        root.setSpacing(6)

        # Quick view buttons
        top_btns = QHBoxLayout()
        btn_fit = QPushButton("Fit View")
        btn_fit.clicked.connect(self.fitViewRequested.emit)
        btn_pivot = QPushButton("Reset Pivot (COM)")
        btn_pivot.clicked.connect(self.resetPivotRequested.emit)
        top_btns.addWidget(btn_fit)
        top_btns.addWidget(btn_pivot)
        root.addLayout(top_btns)

        splitter = QSplitter(Qt.Vertical, self)
        root.addWidget(splitter, 1)

        # --- Structures list ---
        struct_box = QWidget(splitter)
        sl = QVBoxLayout(struct_box)
        sl.setContentsMargins(0, 0, 0, 0)
        sl.setSpacing(3)
        lbl_s = QLabel("Structures (click row to inspect residues)")
        lbl_s.setStyleSheet("font-weight: bold;")
        sl.addWidget(lbl_s)

        self.struct_table = QTableWidget(0, 7, struct_box)
        self.struct_table.setHorizontalHeaderLabels(["Vis", "Name", "Cα", "BB", "SC", "Lig", ""])
        self.struct_table.verticalHeader().setVisible(False)
        self.struct_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.struct_table.setSelectionMode(QAbstractItemView.SingleSelection)
        hdr = self.struct_table.horizontalHeader()
        hdr.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        hdr.setSectionResizeMode(1, QHeaderView.Stretch)
        for col in (2, 3, 4, 5, 6):
            hdr.setSectionResizeMode(col, QHeaderView.ResizeToContents)
        self.struct_table.itemChanged.connect(self._on_struct_item_changed)
        self.struct_table.cellClicked.connect(self._on_struct_cell_clicked)
        sl.addWidget(self.struct_table)

        # --- Active Structure Residues (SPDBV-style) ---
        res_box = QWidget(splitter)
        rl = QVBoxLayout(res_box)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(3)
        self.lbl_res_title = QLabel("Residues (click header Cα/BB/SC to toggle all)")
        self.lbl_res_title.setStyleSheet("font-weight: bold;")
        rl.addWidget(self.lbl_res_title)

        self.res_table = QTableWidget(0, 7, res_box)
        self.res_table.setHorizontalHeaderLabels(["Ch", "SS", "Group", "Cα", "BB", "SC", "Col"])
        self.res_table.verticalHeader().setVisible(False)
        self.res_table.verticalHeader().setDefaultSectionSize(20)
        self.res_table.setSelectionMode(QAbstractItemView.NoSelection)
        rhdr = self.res_table.horizontalHeader()
        rhdr.setSectionResizeMode(2, QHeaderView.Stretch)
        for col in (0, 1, 3, 4, 5, 6):
            rhdr.setSectionResizeMode(col, QHeaderView.ResizeToContents)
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
        for col in (0, 2, 3, 4):
            lhdr.setSectionResizeMode(col, QHeaderView.ResizeToContents)
        lhdr.sectionClicked.connect(self._on_lig_header_clicked)
        self.lig_table.itemChanged.connect(self._on_lig_item_changed)
        self.lig_table.cellClicked.connect(self._on_lig_cell_clicked)
        ll.addWidget(self.lig_table)

        splitter.setSizes([160, 400, 130])

    def _active_structure(self) -> ProteinStructure | None:
        if self.project.active_structure_id:
            st = self.project.structure_by_id(self.project.active_structure_id)
            if st is not None:
                return st
        return self.project.structures[0] if self.project.structures else None

    def refresh(self) -> None:
        self._refreshing = True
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
        try:
            for row_i, r_idx in enumerate(st.protein_residue_indices):
                rs = st.residue_states[r_idx]
                col_it = self.res_table.item(row_i, 6)
                if col_it is None:
                    continue
                if col_it.data(Qt.UserRole + 1) != rs.color:
                    col_it.setData(Qt.UserRole + 1, rs.color)
                    if rs.color is not None:
                        col_it.setBackground(QColor(*rs.color))
                        col_it.setText("")
                    else:
                        col_it.setBackground(QColor(55, 60, 68))
                        col_it.setText("Elem")

            for row_i, r_idx in enumerate(st.ligand_residue_indices):
                rs = st.residue_states[r_idx]
                col_it = self.lig_table.item(row_i, 4)
                if col_it is None:
                    continue
                if col_it.data(Qt.UserRole + 1) != rs.color:
                    col_it.setData(Qt.UserRole + 1, rs.color)
                    if rs.color is not None:
                        col_it.setBackground(QColor(*rs.color))
                        col_it.setText("")
                    else:
                        col_it.setBackground(QColor(55, 60, 68))
                        col_it.setText("Elem")
        finally:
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

            btn_del = QPushButton("×")
            btn_del.setFixedWidth(26)
            btn_del.setToolTip(f"Remove {st.name}")
            btn_del.clicked.connect(
                lambda _checked=False, sid=st.id: self.project.execute(RemoveStructureCommand(sid), topic="all")
            )
            self.struct_table.setCellWidget(row_i, 6, btn_del)

            if active is not None and st.id == active.id:
                self.struct_table.selectRow(row_i)

    def _populate_residues_and_ligands(self) -> None:
        st = self._active_structure()
        if st is None:
            self._rendered_active_id = None
            self.lbl_res_title.setText("Residues (no structure loaded)")
            self.res_table.setRowCount(0)
            self.lig_table.setRowCount(0)
            return

        self._rendered_active_id = st.id
        self.lbl_res_title.setText(f"Residues — {st.name} (click Cα/BB/SC header to toggle all)")
        self.res_table.setRowCount(len(st.protein_residue_indices))
        for row_i, r_idx in enumerate(st.protein_residue_indices):
            res = st.residues[r_idx]
            rs = st.residue_states[r_idx]

            it_ch = QTableWidgetItem(res.chain_id)
            it_ch.setFlags(Qt.ItemIsEnabled)
            it_ss = QTableWidgetItem(res.sec_struct if res.sec_struct != " " else "")
            it_ss.setFlags(Qt.ItemIsEnabled)
            it_grp = QTableWidgetItem(res.display_label)
            it_grp.setFlags(Qt.ItemIsEnabled)

            self.res_table.setItem(row_i, 0, it_ch)
            self.res_table.setItem(row_i, 1, it_ss)
            self.res_table.setItem(row_i, 2, it_grp)
            self.res_table.setItem(row_i, 3, self._make_check_item(rs.show_ca, r_idx))
            self.res_table.setItem(row_i, 4, self._make_check_item(rs.show_backbone, r_idx))
            self.res_table.setItem(row_i, 5, self._make_check_item(rs.show_sidechain, r_idx))

            col_it = QTableWidgetItem("")
            col_it.setFlags(Qt.ItemIsEnabled)
            col_it.setData(Qt.UserRole, r_idx)
            col_it.setData(Qt.UserRole + 1, rs.color)
            if rs.color is not None:
                col_it.setBackground(QColor(*rs.color))
            else:
                col_it.setBackground(QColor(55, 60, 68))
                col_it.setText("Elem")
            self.res_table.setItem(row_i, 6, col_it)

        self.lig_table.setRowCount(len(st.ligand_residue_indices))
        for row_i, r_idx in enumerate(st.ligand_residue_indices):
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
            col_it.setData(Qt.UserRole + 1, rs.color)
            if rs.color is not None:
                col_it.setBackground(QColor(*rs.color))
            else:
                col_it.setBackground(QColor(55, 60, 68))
                col_it.setText("Elem")
            self.lig_table.setItem(row_i, 4, col_it)

    # ------------------------------------------------------------------
    # Handlers
    # ------------------------------------------------------------------

    def _on_struct_cell_clicked(self, row: int, col: int) -> None:
        it = self.struct_table.item(row, 1)
        if it is None:
            return
        sid = str(it.data(Qt.UserRole))
        if sid != self.project.active_structure_id:
            self.project.active_structure_id = sid
            self.project.notify("selection")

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
        if st is None or col not in (3, 4, 5):
            return
        aspect = {3: "ca", 4: "backbone", 5: "sidechain"}[col]
        attr = {3: "show_ca", 4: "show_backbone", 5: "show_sidechain"}[col]
        any_on = any(getattr(st.residue_states[i], attr) for i in st.protein_residue_indices)
        targets = [(st.id, i) for i in st.protein_residue_indices]
        if targets:
            self.project.execute(VisibilityCommand(targets, aspect, not any_on), topic="display")

    def _on_lig_header_clicked(self, col: int) -> None:
        st = self._active_structure()
        if st is None or col != 3 or not st.ligand_residue_indices:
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

    def _on_res_cell_pressed(self, row: int, col: int) -> None:
        if col in (3, 4, 5):
            it = self.res_table.item(row, col)
            if it is not None:
                self._drag_paint_col = col
                self._drag_paint_state = it.checkState() != Qt.Checked
        else:
            self._drag_paint_col = None

    def _on_res_cell_entered(self, row: int, col: int) -> None:
        from PySide6.QtWidgets import QApplication

        if not (QApplication.mouseButtons() & Qt.LeftButton):
            self._drag_paint_col = None
            return
        if self._drag_paint_col is not None and col == self._drag_paint_col and self._drag_paint_state is not None:
            it = self.res_table.item(row, col)
            if it is not None:
                want = Qt.Checked if self._drag_paint_state else Qt.Unchecked
                if it.checkState() != want:
                    it.setCheckState(want)

    def _on_res_cell_clicked(self, row: int, col: int) -> None:
        self._drag_paint_col = None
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
