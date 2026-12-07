"""Main application window with anchored 3D canvas, toolbar, menus, and one-hand key orchestration."""

from __future__ import annotations

import os
from pathlib import Path

from PySide6.QtCore import QEvent, QTimer, Qt, QUrl
from PySide6.QtGui import QAction, QDragEnterEvent, QDropEvent, QKeyEvent, QKeySequence
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QApplication,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QStatusBar,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from prometeus import __version__
from prometeus.core.commands import (
    AddStructuresCommand,
    AlignmentSnapshotCommand,
    ColorResiduesCommand,
    SuperposeCommand,
    VisibilityCommand,
)
from prometeus.core.constants import QUICK_COLORS_1_TO_9, RGB
from prometeus.core.io.project_io import load_project, save_project
from prometeus.core.io.structure_io import (
    export_all_structures_pdb,
    inspect_structure_file,
    load_structures_from_file,
)
from prometeus.core.project import InteractionMode, ProjectState
from prometeus.core.superposition import kabsch_superpose, tmalign_superpose
from prometeus.render.gl_canvas import MolCanvasWidget
from prometeus.ui.control_panel import ControlPanelWindow
from prometeus.ui.dialogs import LoadStructureDialog, PreferencesDialog
from prometeus.ui.popups import ColorMatrixPopup, DisplayModePopup
from prometeus.ui.sequence_win import SequenceWindow

_SUPPORTED_STRUCT_EXTS = (".pdb", ".ent", ".cif", ".mmcif", ".pdb.gz", ".cif.gz", ".mmcif.gz", ".ent.gz")


class MainWindow(QMainWindow):
    """Primary Prometeus window hosting the anchored 3D OpenGL canvas."""

    def __init__(self, project: ProjectState | None = None) -> None:
        super().__init__()
        self.project = project if project is not None else ProjectState()
        self.current_project_path: Path | None = None
        self._active_popup: QWidget | None = None
        self._pending_dirty_struct_ids: set[str] | None = None
        self._dirty_since_autosave: bool = False

        self.setWindowTitle(f"Prometeus {__version__} — 3D Structural Alignment")
        self.resize(1120, 780)
        self.setAcceptDrops(True)

        # Central container: optional TM-align notification bar + anchored 3D canvas
        central = QWidget(self)
        c_layout = QVBoxLayout(central)
        c_layout.setContentsMargins(0, 0, 0, 0)
        c_layout.setSpacing(0)

        self.tm_banner = QFrame(central)
        self.tm_banner.setVisible(False)
        self.tm_banner.setStyleSheet(
            "QFrame { background-color: #182738; color: #e6f0ff; border-bottom: 1px solid #3b6ea5; }"
        )
        tm_layout = QHBoxLayout(self.tm_banner)
        tm_layout.setContentsMargins(10, 5, 10, 5)
        self.lbl_tm_info = QLabel("")
        self.btn_tm_transfer = QPushButton("Transfer TM-align to Sequence Alignment")
        self.btn_tm_transfer.clicked.connect(self._transfer_tm_alignment)
        btn_tm_close = QPushButton("Dismiss")
        btn_tm_close.clicked.connect(lambda: self.tm_banner.setVisible(False))
        tm_layout.addWidget(self.lbl_tm_info)
        tm_layout.addStretch(1)
        tm_layout.addWidget(self.btn_tm_transfer)
        tm_layout.addWidget(btn_tm_close)
        c_layout.addWidget(self.tm_banner)

        self.canvas = MolCanvasWidget(self.project, central)
        c_layout.addWidget(self.canvas, 1)
        self.setCentralWidget(central)

        # Independent windows
        self.sequence_win = SequenceWindow(self.project)
        self.control_panel = ControlPanelWindow(self.project)

        self._build_menus()
        self._build_toolbar()
        self.setStatusBar(QStatusBar(self))
        self.statusBar().showMessage("Ready — Drop PDB/mmCIF files here or use File -> Open")

        # Wire signals
        self.project.add_listener(self._on_project_changed)
        self.canvas.atomColorClicked.connect(self._on_canvas_color_click)
        self.canvas.atomDisplayClicked.connect(self._on_canvas_display_click)
        self.canvas.atomSuperposeClicked.connect(self._on_canvas_superpose_click)
        self.canvas.selectionChanged.connect(lambda: self.sequence_win.canvas.viewport().update())
        self.canvas.statusMessage.connect(lambda msg: self.statusBar().showMessage(msg, 5000))
        self.sequence_win.exportFastaRequested.connect(self.export_fasta_dialog)
        self.sequence_win.canvas.structureSuperposeClicked.connect(self._on_sequence_superpose_click)
        self.control_panel.resetPivotRequested.connect(self.canvas.reset_pivot_to_center_of_mass)
        self.control_panel.fitViewRequested.connect(self.canvas.fit_view)

        # Global one-hand shortcut filter across all 3 windows
        app = QApplication.instance()
        if app is not None:
            app.installEventFilter(self)

        self._autosave_timer = QTimer(self)
        self._autosave_timer.timeout.connect(self.perform_autosave)
        self._sync_autosave_timer()

        self._refresh_all("all")
        self._dirty_since_autosave = False

    def show_satellite_windows(self) -> None:
        self.sequence_win.show()
        self.control_panel.show()

    # ------------------------------------------------------------------
    # Menus & Toolbar
    # ------------------------------------------------------------------

    def _build_menus(self) -> None:
        mb = self.menuBar()

        m_file = mb.addMenu("&File")
        act_open = m_file.addAction("Open Structure(s)...")
        act_open.setShortcut(QKeySequence.Open)
        act_open.triggered.connect(self.open_structures_dialog)

        act_open_proj = m_file.addAction("Open Project (.prometeus)...")
        act_open_proj.triggered.connect(self.open_project_dialog)

        act_save_proj = m_file.addAction("Save Project")
        act_save_proj.setShortcut(QKeySequence.Save)
        act_save_proj.triggered.connect(self.save_project_quick)

        act_save_as = m_file.addAction("Save Project As...")
        act_save_as.setShortcut(QKeySequence("Ctrl+Shift+S"))
        act_save_as.triggered.connect(self.save_project_as_dialog)

        m_file.addSeparator()
        act_fasta = m_file.addAction("Export Sequence Alignment (FASTA)...")
        act_fasta.triggered.connect(self.export_fasta_dialog)

        act_pdb_export = m_file.addAction("Export Superposed Structures (PDB)...")
        act_pdb_export.triggered.connect(self.export_structures_pdb_dialog)

        m_file.addSeparator()
        act_exit = m_file.addAction("Exit")
        act_exit.triggered.connect(self.close)

        m_edit = mb.addMenu("&Edit")
        self.act_undo = m_edit.addAction("Undo")
        self.act_undo.setShortcut(QKeySequence.Undo)
        self.act_undo.triggered.connect(self.project.undo)

        self.act_redo = m_edit.addAction("Redo")
        self.act_redo.setShortcut(QKeySequence.Redo)
        self.act_redo.triggered.connect(self.project.redo)

        m_edit.addSeparator()
        act_clear_sel = m_edit.addAction("Clear Residue Selection")
        act_clear_sel.triggered.connect(self._clear_selection)

        m_view = mb.addMenu("&View")
        act_fit = m_view.addAction("Fit All Visible Structures")
        act_fit.triggered.connect(self.canvas.fit_view)
        act_pivot = m_view.addAction("Reset Rotation Pivot to Center of Mass")
        act_pivot.triggered.connect(self.canvas.reset_pivot_to_center_of_mass)

        m_sup = mb.addMenu("&Superpose")
        act_sup_mode = m_sup.addAction("Enter Superpose Mode [s]")
        act_sup_mode.triggered.connect(self._enter_superpose_mode)
        act_sup_apply = m_sup.addAction("Apply Pairwise Kabsch [Enter]")
        act_sup_apply.triggered.connect(self._apply_manual_kabsch)
        act_sup_auto = m_sup.addAction("Prepare Auto TM-align [a]")
        act_sup_auto.triggered.connect(self._arm_auto_tmalign)
        act_sup_cancel = m_sup.addAction("Cancel / Navigate Mode [Esc]")
        act_sup_cancel.triggered.connect(self._exit_to_navigate)

        m_win = mb.addMenu("&Windows")
        act_seq = m_win.addAction("Show Sequence Alignment Window")
        act_seq.triggered.connect(lambda: (self.sequence_win.show(), self.sequence_win.raise_()))
        act_ctrl = m_win.addAction("Show Control Panel")
        act_ctrl.triggered.connect(lambda: (self.control_panel.show(), self.control_panel.raise_()))

        m_set = mb.addMenu("&Settings")
        act_prefs = m_set.addAction("Preferences...")
        act_prefs.triggered.connect(self.open_preferences_dialog)

    def _build_toolbar(self) -> None:
        tb = QToolBar("Quick Controls", self)
        tb.setMovable(False)
        self.addToolBar(Qt.TopToolBarArea, tb)

        act_open = QAction("Open", self)
        act_open.triggered.connect(self.open_structures_dialog)
        tb.addAction(act_open)

        act_save = QAction("Save", self)
        act_save.triggered.connect(self.save_project_quick)
        tb.addAction(act_save)

        tb.addSeparator()

        # Predefined colors 1-9 + 0 reset
        self._quick_color_buttons: list[QPushButton] = []
        for idx, rgb in enumerate(QUICK_COLORS_1_TO_9, start=1):
            btn = QPushButton(str(idx), self)
            btn.setFixedSize(26, 26)
            lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
            fg = "#111111" if lum > 145 else "#ffffff"
            btn.setToolTip(f"Color {idx} (in 'c' mode press '{idx}', Shift-click to paint selection)")
            btn.setStyleSheet(
                f"QPushButton {{ background-color: rgb({rgb[0]}, {rgb[1]}, {rgb[2]}); color: {fg}; "
                "font-weight: bold; border: 1px solid #30363d; border-radius: 3px; }"
            )
            btn.clicked.connect(lambda _checked=False, c=rgb: self._on_toolbar_color_btn(c))
            tb.addWidget(btn)
            self._quick_color_buttons.append(btn)

        btn_reset_col = QPushButton("0", self)
        btn_reset_col.setFixedSize(26, 26)
        btn_reset_col.setToolTip("Reset to element colors [0] (Shift-click to reset selection)")
        btn_reset_col.setStyleSheet(
            "QPushButton { background-color: #2b313a; color: #f0f4f8; font-weight: bold; "
            "border: 1px solid #6b7688; border-radius: 3px; }"
        )
        btn_reset_col.clicked.connect(lambda _checked=False: self._on_toolbar_color_btn(None))
        tb.addWidget(btn_reset_col)
        self._btn_reset_color = btn_reset_col

        tb.addSeparator()

        btn_nav = QPushButton("Navigate [Esc]", self)
        btn_nav.clicked.connect(self._exit_to_navigate)
        tb.addWidget(btn_nav)

        btn_sup = QPushButton("Superpose [s]", self)
        btn_sup.clicked.connect(self._enter_superpose_mode)
        tb.addWidget(btn_sup)

        btn_pivot = QPushButton("Reset Pivot", self)
        btn_pivot.clicked.connect(self.canvas.reset_pivot_to_center_of_mass)
        tb.addWidget(btn_pivot)

        btn_fit = QPushButton("Fit", self)
        btn_fit.clicked.connect(self.canvas.fit_view)
        tb.addWidget(btn_fit)

        tb.addSeparator()

        btn_seq = QPushButton("Sequence", self)
        btn_seq.clicked.connect(lambda: (self.sequence_win.show(), self.sequence_win.raise_()))
        tb.addWidget(btn_seq)

        btn_ctrl = QPushButton("Control Panel", self)
        btn_ctrl.clicked.connect(lambda: (self.control_panel.show(), self.control_panel.raise_()))
        tb.addWidget(btn_ctrl)

    # ------------------------------------------------------------------
    # Global One-Hand Keyboard Shortcuts
    # ------------------------------------------------------------------

    def eventFilter(self, watched, event) -> bool:
        if event.type() == QEvent.KeyPress and isinstance(event, QKeyEvent):
            if self._handle_global_key(event):
                return True
        return super().eventFilter(watched, event)

    def _handle_global_key(self, event: QKeyEvent) -> bool:
        focus = QApplication.focusWidget()
        if isinstance(focus, (QLineEdit, QAbstractSpinBox)):
            return False

        # Only intercept when one of our app windows is active
        active_win = QApplication.activeWindow()
        if active_win not in (self, self.sequence_win, self.control_panel, self._active_popup):
            return False

        key = event.key()
        mods = event.modifiers()

        if event.isAutoRepeat():
            if key in (
                Qt.Key_C,
                Qt.Key_D,
                Qt.Key_H,
                Qt.Key_S,
                Qt.Key_A,
                Qt.Key_Escape,
                Qt.Key_Return,
                Qt.Key_Enter,
                Qt.Key_0,
            ) or (Qt.Key_1 <= key <= Qt.Key_9):
                return True

        if mods & Qt.ControlModifier:
            if key == Qt.Key_S:
                if mods & Qt.ShiftModifier:
                    self.save_project_as_dialog()
                else:
                    self.save_project_quick()
                return True
            if key == Qt.Key_Z:
                if mods & Qt.ShiftModifier:
                    self.project.redo()
                else:
                    self.project.undo()
                return True
            if key == Qt.Key_Y:
                self.project.redo()
                return True
            return False

        if key == Qt.Key_Escape:
            self._exit_to_navigate()
            return True

        if key == Qt.Key_C:
            self._trigger_color_mode_popup()
            return True

        if key == Qt.Key_D:
            self._trigger_display_popup(is_hide=False)
            return True

        if key == Qt.Key_H:
            self._trigger_display_popup(is_hide=True)
            return True

        if key == Qt.Key_S and not (mods & Qt.ControlModifier):
            self._enter_superpose_mode()
            return True

        if key == Qt.Key_A and self.project.mode == InteractionMode.SUPERPOSE:
            self._arm_auto_tmalign()
            return True

        if key in (Qt.Key_Return, Qt.Key_Enter) and self.project.mode == InteractionMode.SUPERPOSE:
            self._apply_manual_kabsch()
            return True

        # Keys 1-9 and 0 ONLY active in COLOR mode (as specified!)
        if self.project.mode == InteractionMode.COLOR:
            if Qt.Key_1 <= key <= Qt.Key_9:
                idx = key - Qt.Key_1
                self._set_active_color(QUICK_COLORS_1_TO_9[idx])
                return True
            if key == Qt.Key_0:
                self._set_active_color(None)
                return True

        return False

    # ------------------------------------------------------------------
    # Mode & Popup Actions
    # ------------------------------------------------------------------

    def _close_active_popup(self) -> None:
        if self._active_popup is not None:
            popup = self._active_popup
            self._active_popup = None
            popup.close()

    def _on_popup_destroyed(self, obj=None) -> None:
        if self._active_popup is obj:
            self._active_popup = None

    def _exit_to_navigate(self) -> None:
        self._close_active_popup()
        was_sup = self.project.mode == InteractionMode.SUPERPOSE
        self.project.mode = InteractionMode.NAVIGATE
        self.project.superpose.reset()
        self.canvas.mark_geometry_dirty(structure_ids=None if was_sup else set())
        self.statusBar().showMessage("Navigate mode")

    def _trigger_color_mode_popup(self) -> None:
        self._close_active_popup()
        was_sup = self.project.mode == InteractionMode.SUPERPOSE
        self.project.mode = InteractionMode.COLOR
        self.project.superpose.reset()
        self.canvas.mark_geometry_dirty(structure_ids=None if was_sup else set())
        popup = ColorMatrixPopup(selection_count=len(self.project.selected_residues), parent=self)
        popup.colorSelected.connect(self._on_popup_color_chosen)
        popup.cancelled.connect(self._exit_to_navigate)
        popup.destroyed.connect(self._on_popup_destroyed)
        self._active_popup = popup
        popup.popup_at_cursor()

    def _on_popup_color_chosen(self, col: RGB | None, apply_to_sel: bool) -> None:
        self._set_active_color(col)
        if apply_to_sel and self.project.selected_residues:
            self.project.execute(
                ColorResiduesCommand(list(self.project.selected_residues), col, "Color selected residues"),
                topic="color",
            )

    def _on_toolbar_color_btn(self, col: RGB | None) -> None:
        self.project.mode = InteractionMode.COLOR
        self._set_active_color(col)
        if (QApplication.keyboardModifiers() & Qt.ShiftModifier) and self.project.selected_residues:
            self.project.execute(
                ColorResiduesCommand(list(self.project.selected_residues), col, "Color selected residues"),
                topic="color",
            )

    def _set_active_color(self, col: RGB | None) -> None:
        self.project.active_color = col
        self.canvas.update()
        desc = "Element [0]" if col is None else f"RGB{col}"
        self.statusBar().showMessage(f"Color mode active: {desc}")

    def _trigger_display_popup(self, *, is_hide: bool) -> None:
        self._close_active_popup()
        was_sup = self.project.mode == InteractionMode.SUPERPOSE
        self.project.mode = InteractionMode.HIDE if is_hide else InteractionMode.DISPLAY
        self.project.superpose.reset()
        self.canvas.mark_geometry_dirty(structure_ids=None if was_sup else set())
        popup = DisplayModePopup(
            is_hide=is_hide,
            selection_count=len(self.project.selected_residues),
            parent=self,
        )
        popup.aspectSelected.connect(self._on_display_aspect_chosen)
        popup.cancelled.connect(self._exit_to_navigate)
        popup.destroyed.connect(self._on_popup_destroyed)
        self._active_popup = popup
        popup.popup_at_cursor()

    def _on_display_aspect_chosen(self, aspect: str, apply_to_sel: bool) -> None:
        self.project.active_display_aspect = aspect
        visible = self.project.mode == InteractionMode.DISPLAY
        verb = "Display" if visible else "Hide"
        self.statusBar().showMessage(f"{verb} mode active: {aspect} (click atom in 3D)")
        self.canvas.update()
        if apply_to_sel and self.project.selected_residues:
            self.project.execute(
                VisibilityCommand(list(self.project.selected_residues), aspect, visible, f"{verb} {aspect}"),
                topic="display",
            )

    def _on_canvas_color_click(self, sid: str, res_idx: int) -> None:
        self._pending_dirty_struct_ids = {sid}
        self.project.execute(
            ColorResiduesCommand([(sid, res_idx)], self.project.active_color, "Color residue"),
            topic="color",
        )

    def _on_canvas_display_click(self, sid: str, res_idx: int) -> None:
        visible = self.project.mode == InteractionMode.DISPLAY
        aspect = self.project.active_display_aspect
        self.project.execute(
            VisibilityCommand([(sid, res_idx)], aspect, visible, f"{'Show' if visible else 'Hide'} {aspect}"),
            topic="display",
        )

    def _clear_selection(self) -> None:
        self.project.selected_residues.clear()
        self.canvas.mark_geometry_dirty(structure_ids=set())
        self.sequence_win.canvas.viewport().update()

    # ------------------------------------------------------------------
    # Superposition ('s' and 's -> a')
    # ------------------------------------------------------------------

    def _enter_superpose_mode(self) -> None:
        if len(self.project.structures) < 2:
            self.statusBar().showMessage("Load at least 2 structures to superpose", 4000)
            return
        self.project.mode = InteractionMode.SUPERPOSE
        self.project.superpose.reset()
        self.canvas.mark_geometry_dirty()
        self.statusBar().showMessage("Superpose [s]: click structure 1 (Green), then structure 2 (Orange)")

    def _arm_auto_tmalign(self) -> None:
        if self.project.mode != InteractionMode.SUPERPOSE:
            self._enter_superpose_mode()
            return
        sup = self.project.superpose
        if sup.struct1_id is None or sup.struct2_id is None:
            self.statusBar().showMessage("First click structure 1 (Green) and structure 2 (Orange), then press 'a'", 4000)
            return
        sup.awaiting_auto_click = True
        self.canvas.update()
        self.statusBar().showMessage("Click either Green or Orange structure to align it onto the other via TM-align")

    def _on_canvas_superpose_click(self, sid: str, _res_idx: int, atom_idx: int) -> None:
        sup = self.project.superpose
        if sup.struct1_id is None:
            sup.struct1_id = sid
            st = self.project.structure_by_id(sid)
            self.canvas.mark_geometry_dirty()
            self.sequence_win.canvas.viewport().update()
            self.statusBar().showMessage(f"Structure 1 (Green): {st.name if st else sid} — now click structure 2 (Orange)")
            return

        if sup.struct2_id is None:
            if sid == sup.struct1_id:
                self.statusBar().showMessage("Pick a DIFFERENT structure for structure 2 (Orange)", 4000)
                return
            sup.struct2_id = sid
            st = self.project.structure_by_id(sid)
            self.canvas.mark_geometry_dirty()
            self.sequence_win.canvas.viewport().update()
            self.statusBar().showMessage(
                f"Structure 2 (Orange): {st.name if st else sid} — press 'a'+click for TM-align, or click atom pairs"
            )
            return

        if sid not in (sup.struct1_id, sup.struct2_id):
            self.statusBar().showMessage("Click atoms belonging to the Green or Orange structure", 3000)
            return

        if sup.awaiting_auto_click:
            mobile_id = sid
            target_id = sup.struct2_id if sid == sup.struct1_id else sup.struct1_id
            self._run_tmalign(mobile_id, target_id, exit_mode=True)
            return

        # Manual pair picking: first atom of each pair indicates mobile -> target direction
        if sup.pending_first_atom is None:
            sup.pending_first_atom = (sid, atom_idx)
            self.canvas.mark_geometry_dirty()
            self.statusBar().showMessage("Picked first atom of pair — click matching atom on the other structure")
            return

        first_sid, first_atom = sup.pending_first_atom
        if sid == first_sid:
            # Replace pending atom on same structure
            sup.pending_first_atom = (sid, atom_idx)
            self.canvas.mark_geometry_dirty()
            return

        # Determine pair ordering as (struct1_atom, struct2_atom) and remember direction from first click
        if not sup.pairs:
            # Direction set by order of clicks: first structure clicked -> mobile onto second -> target
            sup.last_tm_result = None
            self._manual_mobile_id = first_sid
            self._manual_target_id = sid
        if first_sid == sup.struct1_id:
            sup.pairs.append((first_atom, atom_idx))
        else:
            sup.pairs.append((atom_idx, first_atom))
        sup.pending_first_atom = None
        self.canvas.mark_geometry_dirty()
        self.statusBar().showMessage(
            f"Pair {len(sup.pairs)} added"
            + (" — Press Enter to superpose (Kabsch)" if len(sup.pairs) >= 3 else f" (need {3 - len(sup.pairs)} more)")
        )

    def _apply_manual_kabsch(self) -> None:
        sup = self.project.superpose
        if len(sup.pairs) < 3 or sup.struct1_id is None or sup.struct2_id is None:
            self.statusBar().showMessage("Pick at least 3 atom pairs before applying Kabsch superposition", 4000)
            return

        mobile_id = getattr(self, "_manual_mobile_id", sup.struct2_id)
        target_id = sup.struct2_id if mobile_id == sup.struct1_id else sup.struct1_id
        s1 = self.project.structure_by_id(sup.struct1_id)
        s2 = self.project.structure_by_id(sup.struct2_id)
        if s1 is None or s2 is None:
            return

        w1 = s1.world_coords()
        w2 = s2.world_coords()
        pts1 = np.vstack([w1[a1] for a1, _ in sup.pairs])
        pts2 = np.vstack([w2[a2] for _, a2 in sup.pairs])
        mobile_pts, target_pts = (pts1, pts2) if mobile_id == s1.id else (pts2, pts1)
        mobile_st = s1 if mobile_id == s1.id else s2

        res = kabsch_superpose(mobile_pts, target_pts)
        old_tf = mobile_st.transform.copy()
        mobile_st.apply_rigid_transform(res.rotation, res.translation)
        new_tf = mobile_st.transform.copy()
        mobile_st.transform = old_tf

        self.project.execute(SuperposeCommand(mobile_st.id, old_tf, new_tf, "Manual Kabsch superposition"), topic="transform")
        self.statusBar().showMessage(f"Superposed {mobile_st.name} (pair RMSD: {res.rmsd:.3f} Å)", 6000)
        self._exit_to_navigate()

    def _on_sequence_superpose_click(self, sid: str) -> None:
        sup = self.project.superpose
        if sup.struct1_id is None:
            sup.struct1_id = sid
            st = self.project.structure_by_id(sid)
            self.canvas.mark_geometry_dirty()
            self.sequence_win.canvas.viewport().update()
            self.statusBar().showMessage(
                f"Structure 1 (Green): {st.name if st else sid} — now click structure 2 (Orange)"
            )
            return

        if sup.struct2_id is None:
            if sid == sup.struct1_id:
                self.statusBar().showMessage("Pick a DIFFERENT structure for structure 2 (Orange)", 4000)
                return
            sup.struct2_id = sid
            st = self.project.structure_by_id(sid)
            self.canvas.mark_geometry_dirty()
            self.sequence_win.canvas.viewport().update()
            self.statusBar().showMessage(
                f"Structure 2 (Orange): {st.name if st else sid} — press 'a'+click for TM-align, or click atom pairs in 3D"
            )
            return

        if sup.awaiting_auto_click and sid in (sup.struct1_id, sup.struct2_id):
            target_id = sup.struct2_id if sid == sup.struct1_id else sup.struct1_id
            self._run_tmalign(sid, target_id, exit_mode=True)
            return

        self.statusBar().showMessage(
            "Structures chosen — press 'a' + click sequence/3D for TM-align, or click atom pairs in 3D",
            4000,
        )

    def _run_tmalign(self, mobile_id: str, target_id: str, *, exit_mode: bool) -> None:
        mobile_st = self.project.structure_by_id(mobile_id)
        target_st = self.project.structure_by_id(target_id)
        if mobile_st is None or target_st is None:
            return
        try:
            res = tmalign_superpose(mobile_st, target_st)
        except Exception as exc:
            QMessageBox.warning(self, "TM-align Failed", str(exc))
            return

        old_tf = mobile_st.transform.copy()
        mobile_st.apply_rigid_transform(res.rotation, res.translation)
        new_tf = mobile_st.transform.copy()
        mobile_st.transform = old_tf

        self.project.execute(SuperposeCommand(mobile_st.id, old_tf, new_tf, f"TM-align {mobile_st.name}"), topic="transform")

        tm = res.tm_score_mobile or 0.0
        self.project.superpose.last_tm_result = {
            "mobile_id": mobile_id,
            "target_id": target_id,
            "aligned_mobile_cells": res.aligned_mobile_cells,
            "aligned_target_cells": res.aligned_target_cells,
            "tm_score": tm,
            "rmsd": res.rmsd,
        }
        self.lbl_tm_info.setText(
            f"TM-align: {mobile_st.name} → {target_st.name}  |  TM-score: {tm:.3f}  |  RMSD: {res.rmsd:.2f} Å"
        )
        self.tm_banner.setVisible(True)
        self.statusBar().showMessage(f"TM-align complete: TM={tm:.3f}, RMSD={res.rmsd:.2f} Å", 6000)
        if exit_mode:
            self._exit_to_navigate()

    def _transfer_tm_alignment(self) -> None:
        info = self.project.superpose.last_tm_result
        if not info:
            return
        before = self.project.alignment.to_snapshot()
        self.project.alignment.apply_pairwise_alignment(
            info["mobile_id"],
            info["target_id"],
            info["aligned_mobile_cells"],
            info["aligned_target_cells"],
        )
        after = self.project.alignment.to_snapshot()
        self.project.alignment.restore_snapshot(before)
        if after != before:
            self.project.execute(AlignmentSnapshotCommand(before, after, "Apply TM-align to sequence"), topic="alignment")
        self.tm_banner.setVisible(False)

    # ------------------------------------------------------------------
    # File Opening, Drag & Drop, Project Save/Load, FASTA Export
    # ------------------------------------------------------------------

    def dragEnterEvent(self, event: QDragEnterEvent) -> None:
        if event.mimeData().hasUrls():
            event.acceptProposedAction()

    def dropEvent(self, event: QDropEvent) -> None:
        urls: list[QUrl] = event.mimeData().urls()
        paths = [Path(u.toLocalFile()) for u in urls if u.isLocalFile()]
        if paths:
            self.load_paths(paths)
            event.acceptProposedAction()

    def load_paths(self, paths: list[Path]) -> None:
        had_structures = len(self.project.structures) > 0
        for p in paths:
            lower = p.name.lower()
            if lower.endswith(".prometeus"):
                self._load_project_file(p)
                had_structures = len(self.project.structures) > 0
                continue
            if not lower.endswith(_SUPPORTED_STRUCT_EXTS):
                continue

            try:
                insp = inspect_structure_file(p)
            except Exception as exc:
                QMessageBox.warning(self, "Failed to Read Structure", f"{p.name}: {exc}")
                continue

            selected_chains: list[str] | None = None
            combine = False
            inc_lig = True
            inc_wat = False

            if len(insp.chains) > 1 or self.project.preferences.always_show_chain_dialog:
                dlg = LoadStructureDialog(insp, self)
                if dlg.exec() != LoadStructureDialog.Accepted:
                    continue
                selected_chains = dlg.selected_chains()
                if not selected_chains and insp.chains:
                    continue
                combine = dlg.combine_chains
                inc_lig = dlg.include_ligands
                inc_wat = dlg.include_waters

            try:
                loaded = load_structures_from_file(
                    p,
                    selected_chains=selected_chains,
                    combine_chains=combine,
                    include_ligands=inc_lig,
                    include_waters=inc_wat,
                    default_display=self.project.preferences.default_display,
                )
            except Exception as exc:
                QMessageBox.warning(self, "Failed to Load Structure", f"{p.name}: {exc}")
                continue

            if not loaded:
                continue

            existing_ref_id = self.project.active_structure_id or (
                self.project.structures[0].id if self.project.structures else None
            )
            self.project.execute(AddStructuresCommand(loaded, f"Load {p.name}"), topic="all")
            if self.project.preferences.auto_superpose_on_load and len(self.project.structures) >= 2:
                ref_id = existing_ref_id or self.project.structures[0].id
                for st in loaded:
                    if st.id != ref_id and len(st.protein_residue_indices) >= 3:
                        self._run_tmalign(st.id, ref_id, exit_mode=False)

        if not had_structures and self.project.structures:
            self.canvas.fit_view()

    def open_structures_dialog(self) -> None:
        files, _ = QFileDialog.getOpenFileNames(
            self,
            "Open Protein Structure(s)",
            "",
            "Structure Files (*.pdb *.ent *.cif *.mmcif *.pdb.gz *.cif.gz *.mmcif.gz);;All Files (*)",
        )
        if files:
            self.load_paths([Path(f) for f in files])

    def open_project_dialog(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Open Prometeus Project", "", "Prometeus Project (*.prometeus)")
        if path:
            self._load_project_file(Path(path))

    def _load_project_file(self, path: Path) -> None:
        try:
            loaded_proj = load_project(path)
        except Exception as exc:
            QMessageBox.warning(self, "Failed to Load Project", str(exc))
            return

        self.project.structures = loaded_proj.structures
        self.project.alignment = loaded_proj.alignment
        self.project.preferences = loaded_proj.preferences
        self.project.active_structure_id = loaded_proj.active_structure_id
        self.project.selected_residues.clear()
        self.project.undo_stack.clear()
        self.project.superpose.reset()
        self.project.mode = InteractionMode.NAVIGATE
        if loaded_proj.camera_state:
            self.canvas.camera.from_dict(loaded_proj.camera_state)
        else:
            self.canvas.fit_view()
        self.current_project_path = path
        self.setWindowTitle(f"Prometeus {__version__} — {path.name}")
        self._sync_autosave_timer()
        self._refresh_all("all")
        self._dirty_since_autosave = False

    def save_project_quick(self) -> None:
        if self.current_project_path is None:
            self.save_project_as_dialog()
            return
        save_project(self.project, self.current_project_path, camera_state=self.canvas.camera.to_dict())
        self._dirty_since_autosave = False
        self.statusBar().showMessage(f"Saved project to {self.current_project_path}", 4000)

    def save_project_as_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Save Prometeus Project", "", "Prometeus Project (*.prometeus)")
        if not path:
            return
        out = Path(path)
        if out.suffix.lower() != ".prometeus":
            out = out.with_suffix(".prometeus")
        save_project(self.project, out, camera_state=self.canvas.camera.to_dict())
        self.current_project_path = out
        self._dirty_since_autosave = False
        self.setWindowTitle(f"Prometeus {__version__} — {out.name}")
        self.statusBar().showMessage(f"Saved project to {out}", 4000)

    def autosave_path(self) -> Path:
        if self.current_project_path is not None:
            return self.current_project_path.with_name(f"{self.current_project_path.stem}.autosave.prometeus")
        return Path.home() / ".prometeus" / "autosave.prometeus"

    def _sync_autosave_timer(self) -> None:
        if self.project.preferences.autosave_enabled:
            mins = max(1, int(self.project.preferences.autosave_interval_minutes))
            self._autosave_timer.start(mins * 60_000)
        else:
            self._autosave_timer.stop()

    def perform_autosave(self) -> Path | None:
        if not self.project.preferences.autosave_enabled:
            return None
        if not self.project.structures or not self._dirty_since_autosave:
            return None
        dest = self.autosave_path()
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".prometeus.tmp")
        try:
            save_project(self.project, tmp, camera_state=self.canvas.camera.to_dict())
            os.replace(tmp, dest)
            self._dirty_since_autosave = False
            self.statusBar().showMessage(f"Autosaved: {dest.name}", 4000)
            return dest
        except Exception as exc:
            self.statusBar().showMessage(f"Autosave failed: {exc}", 5000)
            return None

    def export_fasta_dialog(self) -> None:
        if not self.project.structures:
            QMessageBox.information(self, "Export FASTA", "No structures loaded to export.")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Alignment as FASTA", "", "FASTA (*.fasta *.fa *.aln)")
        if not path:
            return
        by_id = {st.id: st for st in self.project.structures}
        fasta_text = self.project.alignment.export_fasta(by_id)
        Path(path).write_text(fasta_text, encoding="utf-8")
        self.statusBar().showMessage(f"Exported FASTA alignment to {path}", 4000)

    def export_structures_pdb_dialog(self) -> None:
        if not self.project.structures:
            QMessageBox.information(self, "Export PDB", "No structures loaded to export.")
            return
        folder = QFileDialog.getExistingDirectory(self, "Select Folder for Exported PDB Files")
        if not folder:
            return
        try:
            written = export_all_structures_pdb(self.project.structures, Path(folder))
        except Exception as exc:
            QMessageBox.warning(self, "Export PDB Failed", str(exc))
            return
        self.statusBar().showMessage(f"Exported {len(written)} PDB file(s) to {folder}", 5000)

    def open_preferences_dialog(self) -> None:
        dlg = PreferencesDialog(self.project.preferences, self)
        if dlg.exec() == PreferencesDialog.Accepted:
            dlg.apply_to(self.project.preferences)
            self._sync_autosave_timer()
            self.statusBar().showMessage("Preferences updated", 3000)

    # ------------------------------------------------------------------
    # Synchronization
    # ------------------------------------------------------------------

    def _on_project_changed(self, topic: str) -> None:
        self._refresh_all(topic)

    def _refresh_all(self, topic: str) -> None:
        dirty_ids = self._pending_dirty_struct_ids
        self._pending_dirty_struct_ids = None
        if self.project.dirty_structure_ids is not None:
            if dirty_ids is None:
                dirty_ids = self.project.dirty_structure_ids
            else:
                dirty_ids = dirty_ids | self.project.dirty_structure_ids
        self.project.dirty_structure_ids = None

        self.act_undo.setEnabled(self.project.undo_stack.can_undo)
        self.act_redo.setEnabled(self.project.undo_stack.can_redo)
        if topic in ("all", "color", "display", "transform", "alignment"):
            self._dirty_since_autosave = True

        if topic == "color":
            self.canvas.mark_geometry_dirty(structure_ids=dirty_ids)
            self.sequence_win.canvas.viewport().update()
            self.control_panel.refresh_colors()
            return

        if topic == "selection":
            self.canvas.mark_geometry_dirty(structure_ids=set())
            self.sequence_win.canvas.viewport().update()
            if self.control_panel._rendered_active_id != self.project.active_structure_id:
                self.control_panel.refresh()
            return

        if topic == "alignment":
            self.sequence_win.refresh()
            return

        if topic == "display":
            self.canvas.invalidate_pick_cache()
            self.canvas.mark_geometry_dirty(structure_ids=dirty_ids)
            self.control_panel.refresh_display()
            return

        if topic == "transform":
            self.canvas.invalidate_pick_cache()
            self.canvas.mark_geometry_dirty(structure_ids=dirty_ids)
            return

        if topic == "all":
            self.canvas.invalidate_pick_cache()
            self.canvas.mark_geometry_dirty(structure_ids=None)
            self.sequence_win.refresh()
            self.control_panel.refresh()

    def closeEvent(self, event) -> None:
        self.sequence_win.close()
        self.control_panel.close()
        super().closeEvent(event)
