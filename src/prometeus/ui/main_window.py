"""Main application window with anchored 3D canvas, toolbar, menus, and one-hand key orchestration."""

from __future__ import annotations

import os
from pathlib import Path
import sys

import numpy as np
try:
    import shiboken6
except ImportError:  # pragma: no cover
    shiboken6 = None
from PySide6.QtCore import QEvent, QTimer, Qt, QUrl
from PySide6.QtGui import QAction, QDragEnterEvent, QDropEvent, QGuiApplication, QKeyEvent, QKeySequence
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QApplication,
    QDialog,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QSizePolicy,
    QStatusBar,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from prometeus import __version__
from prometeus.core.commands import (
    AddStructuresCommand,
    AlignmentSnapshotCommand,
    BatchSuperposeCommand,
    ColorResiduesCommand,
    DeleteResiduesCommand,
    RebuildSidechainsCommand,
    RemoveStructureCommand,
    SuperposeCommand,
    VisibilityCommand,
)
from prometeus.core.constants import QUICK_COLORS_1_TO_9, RGB
from prometeus.core.full_length import match_full_length_sequences, parse_fasta_file
from prometeus.core.io.docx_export import export_alignment_docx
from prometeus.core.io.project_io import load_project, save_project
from prometeus.core.io.spdbv_io import import_spdbv_project, is_spdbv_project_file
from prometeus.core.io.structure_io import (
    export_all_structures_pdb,
    inspect_structure_file,
    load_structures_from_inspection,
)
from prometeus.core.project import InteractionMode, ProjectState
from prometeus.core.superposition import improve_fit_superpose, kabsch_superpose, tmalign_superpose
from prometeus.render.gl_canvas import MolCanvasWidget
from prometeus.ui.control_panel import ControlPanelWindow
from prometeus.ui.dialogs import ExportDocxDialog, ImproveFitDialog, LoadStructureDialog, PreferencesDialog
from prometeus.ui.popups import ColorMatrixPopup, DisplayModePopup
from prometeus.ui.sequence_win import SequenceWindow
from prometeus.ui.splash import load_clean_splash_pixmap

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
        self._last_superposed_pair: tuple[str, str] | None = None
        self._improve_fit_opts: tuple[str, str, float, bool] = ("HE", "3d_dp", 3.5, False)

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
        sb = QStatusBar(self)
        sb.setMinimumWidth(120)
        sb.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        sb.setStyleSheet("QStatusBar { color: #111111; } QStatusBar::item { border: none; }")
        self.setStatusBar(sb)
        self._lbl_hover_info = QLabel("Hover: —", self)
        self._lbl_hover_info.setStyleSheet("color: #111111; font-weight: bold; padding: 0 8px;")
        self._lbl_mode_info = QLabel("Mode: NAVIGATE", self)
        self._lbl_mode_info.setStyleSheet("color: #15803d; font-weight: bold; padding: 0 8px;")
        self._lbl_cam_info = QLabel("", self)
        self._lbl_cam_info.setStyleSheet("color: #111111; padding: 0 8px;")
        self._lbl_version = QLabel(f"Prometeus v{__version__}", self)
        self._lbl_version.setStyleSheet("color: #111111; padding: 0 6px;")
        sb.addPermanentWidget(self._lbl_hover_info)
        sb.addPermanentWidget(self._lbl_mode_info)
        sb.addPermanentWidget(self._lbl_cam_info)
        sb.addPermanentWidget(self._lbl_version)
        sb.showMessage("Ready — Drop PDB/mmCIF files here or use File -> Open")

        # Sync initial camera projection with preferences
        self.canvas.camera.orthographic = bool(self.project.preferences.orthographic)

        # Wire signals
        self.project.add_listener(self._on_project_changed)
        self.canvas.atomColorClicked.connect(self._on_canvas_color_click)
        self.canvas.atomDisplayClicked.connect(self._on_canvas_display_click)
        self.canvas.atomSuperposeClicked.connect(self._on_canvas_superpose_click)
        self.canvas.residueClicked.connect(self._on_canvas_residue_clicked)
        self.canvas.selectionChanged.connect(
            lambda: (
                self.sequence_win.canvas.viewport().update(),
                self.control_panel.refresh_selection(),
                self._update_status_indicators(),
            )
        )
        self.canvas.statusMessage.connect(lambda msg: self.statusBar().showMessage(msg, 5000))
        self.canvas.hoverInfoChanged.connect(self._on_hover_info_changed)
        self.canvas.cameraChanged.connect(self._update_status_indicators)
        self.sequence_win.exportFastaRequested.connect(self.export_fasta_dialog)
        self.sequence_win.exportDocxRequested.connect(self.export_docx_dialog)
        self.sequence_win.hoverInfoChanged.connect(self._on_hover_info_changed)
        self.sequence_win.showOnlyRequested.connect(self.control_panel.show_only_active)
        self.sequence_win.showAllRequested.connect(self.control_panel.show_all_structures)
        self.sequence_win.removeStructureRequested.connect(
            lambda sid: self.project.execute(RemoveStructureCommand(sid), topic="all")
        )
        self.sequence_win.renameStructureRequested.connect(
            lambda sid: self.control_panel.rename_structure(sid, prompt=True)
        )
        self.sequence_win.colorStructureRequested.connect(
            lambda sid: self.control_panel.color_structure(sid, prompt=True)
        )
        self.sequence_win.resetStructureColorRequested.connect(
            lambda sid: self.control_panel.color_structure(sid, None, prompt=False)
        )
        self.sequence_win.rebuildSidechainsRequested.connect(self.rebuild_sidechains_for_structure)
        self.sequence_win.markModeRequested.connect(self._enter_mark_mode)
        self.sequence_win.figureModeRequested.connect(self._enter_figure_mode)
        self.sequence_win.fitBySelectionRequested.connect(self.fit_by_selection)
        self.sequence_win.figureMaskChanged.connect(self.canvas.update_hud)
        self.sequence_win.residueClicked.connect(self._on_sequence_residue_clicked)
        self.sequence_win.canvas.structureSuperposeClicked.connect(self._on_sequence_superpose_click)
        self.control_panel.resetPivotRequested.connect(self.canvas.reset_pivot_to_center_of_mass)
        self.control_panel.fitViewRequested.connect(self.canvas.fit_view)
        self.control_panel.fitBySelectionRequested.connect(self.fit_by_selection)
        self.control_panel.rebuildSidechainsRequested.connect(self.rebuild_sidechains_for_structure)

        # Global one-hand shortcut filter across all 3 windows
        app = QApplication.instance()
        if app is not None:
            app.installEventFilter(self)

        self._autosave_timer = QTimer(self)
        self._autosave_timer.timeout.connect(self.perform_autosave)
        self._sync_autosave_timer()
        self._sync_view_controls()
        self._update_status_indicators()

        self._refresh_all("all")
        self._dirty_since_autosave = False

    def show_satellite_windows(self) -> None:
        self.sequence_win.show()
        self.control_panel.show()
        self.arrange_default_layout()

    def arrange_default_layout(self) -> None:
        """Tile MainWindow (top-left), SequenceWindow (bottom-left), and ControlPanel (right)."""
        screen = self.screen() or QGuiApplication.primaryScreen()
        if screen is None:
            return
        avail = screen.availableGeometry()
        if avail.width() < 400 or avail.height() < 300:
            return

        def _frame_extra(win: QWidget) -> tuple[int, int]:
            fg = win.frameGeometry()
            g = win.geometry()
            fw = fg.width() - g.width()
            fh = fg.height() - g.height()
            if fw <= 0 and fh <= 0 and sys.platform == "win32":
                return (16, 39)
            return (max(0, fw), max(0, fh))

        gap = 6
        if avail.width() <= 960 or avail.height() <= 680:
            total_w = avail.width()
            total_h = avail.height()
        else:
            total_w = min(avail.width() - 32, max(1060, min(1380, int(avail.width() * 0.78))))
            total_h = min(avail.height() - 32, max(720, min(880, int(avail.height() * 0.84))))

        x0 = avail.left() + max(0, (avail.width() - total_w) // 2)
        y0 = avail.top() + max(0, (avail.height() - total_h) // 2)

        cp_outer_w = max(350, min(420, int(total_w * 0.28)))
        left_outer_w = max(440, total_w - cp_outer_w - gap)
        main_outer_h = max(320, int(total_h * 0.62))
        seq_outer_h = max(200, total_h - main_outer_h - gap)

        def _place(win: QWidget, ox: int, oy: int, ow: int, oh: int) -> None:
            fw, fh = _frame_extra(win)
            cw = max(240, ow - fw)
            ch = max(160, oh - fh)
            win.resize(cw, ch)
            win.move(ox, oy)

        _place(self, x0, y0, left_outer_w, main_outer_h)
        _place(self.sequence_win, x0, y0 + main_outer_h + gap, left_outer_w, seq_outer_h)
        _place(self.control_panel, x0 + left_outer_w + gap, y0, cp_outer_w, total_h)

    # ------------------------------------------------------------------
    # Menus & Toolbar
    # ------------------------------------------------------------------

    def _build_menus(self) -> None:
        mb = self.menuBar()

        m_file = mb.addMenu("&File")
        act_new = m_file.addAction("New Project")
        act_new.triggered.connect(self.new_project)

        act_open = m_file.addAction("Open Structure(s)...")
        act_open.setShortcut(QKeySequence.Open)
        act_open.triggered.connect(self.open_structures_dialog)

        act_open_proj = m_file.addAction("Open Project (.prometeus)...")
        act_open_proj.triggered.connect(self.open_project_dialog)

        act_full_len = m_file.addAction("Load Full-Length Sequences (FASTA)...")
        act_full_len.triggered.connect(self.load_full_length_sequences_dialog)

        m_import = m_file.addMenu("&Import")
        self.act_import_spdbv = m_import.addAction("Import SPDBV Project (.pdb)...")
        self.act_import_spdbv.triggered.connect(self.import_spdbv_dialog)

        act_save_proj = m_file.addAction("Save Project")
        act_save_proj.setShortcut(QKeySequence.Save)
        act_save_proj.triggered.connect(self.save_project_quick)

        act_save_as = m_file.addAction("Save Project As...")
        act_save_as.setShortcut(QKeySequence("Ctrl+Shift+S"))
        act_save_as.triggered.connect(self.save_project_as_dialog)

        m_file.addSeparator()
        act_fasta = m_file.addAction("Export Sequence Alignment (FASTA)...")
        act_fasta.triggered.connect(self.export_fasta_dialog)

        act_docx = m_file.addAction("Export Alignment Figure (DOCX)...")
        act_docx.triggered.connect(self.export_docx_dialog)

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
        act_del_sel = m_edit.addAction("Delete Selected Residues [Del]")
        act_del_sel.triggered.connect(self.delete_selected_residues)

        act_del_struct = m_edit.addAction("Remove Active Structure")
        act_del_struct.triggered.connect(self.remove_active_structure)

        act_clear_sel = m_edit.addAction("Clear Residue Selection")
        act_clear_sel.triggered.connect(self._clear_selection)

        m_edit.addSeparator()
        act_col_sel = m_edit.addAction("Color Selected Residues...")
        act_col_sel.triggered.connect(self.color_selected_residues_dialog)
        act_reset_sel = m_edit.addAction("Reset Selected Residues to Element Colors")
        act_reset_sel.triggered.connect(self.reset_selected_residues_color)
        act_col_struct = m_edit.addAction("Color Active Structure...")
        act_col_struct.triggered.connect(self.color_active_structure_dialog)
        act_reset_struct = m_edit.addAction("Reset Active Structure to Element Colors")
        act_reset_struct.triggered.connect(self.reset_active_structure_color)

        m_edit.addSeparator()
        act_rebuild_sc = m_edit.addAction("Rebuild Missing Sidechains (Active Structure)")
        act_rebuild_sc.triggered.connect(self.rebuild_active_sidechains)

        m_view = mb.addMenu("&View")
        act_fit = m_view.addAction("Fit All Visible Structures")
        act_fit.triggered.connect(self.canvas.fit_view)
        act_pivot = m_view.addAction("Reset Rotation Pivot to Center of Mass")
        act_pivot.triggered.connect(self.canvas.reset_pivot_to_center_of_mass)
        m_view.addSeparator()
        act_show_only = m_view.addAction("Show Only Active Structure (*)")
        act_show_only.triggered.connect(lambda: self.control_panel.show_only_active())
        act_show_all = m_view.addAction("Show All Structures")
        act_show_all.triggered.connect(self.control_panel.show_all_structures)
        m_view.addSeparator()
        act_bb_on = m_view.addAction("Show All Backbone (BB)")
        act_bb_on.triggered.connect(lambda: self.control_panel.set_all_aspect("backbone", True))
        act_bb_off = m_view.addAction("Hide All Backbone (BB)")
        act_bb_off.triggered.connect(lambda: self.control_panel.set_all_aspect("backbone", False))
        act_sc_on = m_view.addAction("Show All Sidechains (SC)")
        act_sc_on.triggered.connect(lambda: self.control_panel.set_all_aspect("sidechain", True))
        act_sc_off = m_view.addAction("Hide All Sidechains (SC)")
        act_sc_off.triggered.connect(lambda: self.control_panel.set_all_aspect("sidechain", False))
        m_view.addSeparator()
        self.act_ss_color = m_view.addAction("Color by Secondary Structure")
        self.act_ss_color.setCheckable(True)
        self.act_ss_color.toggled.connect(self._set_secondary_structure_coloring)
        self.act_ortho = m_view.addAction("Orthographic Projection")
        self.act_ortho.setCheckable(True)
        self.act_ortho.toggled.connect(self._set_orthographic_projection)
        act_fig_mode = m_view.addAction("Mark Figure Blocks Mode [f]")
        act_fig_mode.triggered.connect(self._enter_figure_mode)

        m_sup = mb.addMenu("&Superpose")
        act_sup_mode = m_sup.addAction("Enter Superpose Mode [s]")
        act_sup_mode.triggered.connect(self._enter_superpose_mode)
        act_sup_apply = m_sup.addAction("Apply Pairwise Kabsch [Enter]")
        act_sup_apply.triggered.connect(self._apply_manual_kabsch)
        act_sup_auto = m_sup.addAction("Prepare Auto TM-align [a]")
        act_sup_auto.triggered.connect(self._arm_auto_tmalign)
        act_improve = m_sup.addAction("Improve Fit...")
        act_improve.setShortcut(QKeySequence("Ctrl+I"))
        act_improve.triggered.connect(self.improve_fit_dialog)
        m_sup.addSeparator()
        act_mark_mode = m_sup.addAction("Mark Selection Mode [m]")
        act_mark_mode.triggered.connect(self._enter_mark_mode)
        act_fit_sel = m_sup.addAction("Fit by Selection")
        act_fit_sel.triggered.connect(self.fit_by_selection)
        m_sup.addSeparator()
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

        m_help = mb.addMenu("&Help")
        act_about = m_help.addAction("About Prometeus")
        act_about.triggered.connect(self._show_about_dialog)

    def _build_toolbar(self) -> None:
        tb = QToolBar("Quick Controls", self)
        tb.setMovable(False)
        tb.setMinimumWidth(120)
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
            btn.setToolTip(
                f"Color {idx} (in 'c' mode press '{idx}' | Shift-click: paint selection | Ctrl-click: color whole * protein)"
            )
            btn.setStyleSheet(
                f"QPushButton {{ background-color: rgb({rgb[0]}, {rgb[1]}, {rgb[2]}); color: {fg}; "
                "font-weight: bold; border: 1px solid #30363d; border-radius: 3px; }"
            )
            btn.clicked.connect(lambda _checked=False, c=rgb: self._on_toolbar_color_btn(c))
            tb.addWidget(btn)
            self._quick_color_buttons.append(btn)

        btn_reset_col = QPushButton("0", self)
        btn_reset_col.setFixedSize(26, 26)
        btn_reset_col.setToolTip(
            "Reset to element colors [0] (Shift-click: reset selection | Ctrl-click: reset whole * protein)"
        )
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

        btn_mark = QPushButton("Mark [m]", self)
        btn_mark.setToolTip("Mark blocks in Sequence/Control Panel/3D for Fit by Selection")
        btn_mark.clicked.connect(self._enter_mark_mode)
        tb.addWidget(btn_mark)

        btn_fit_sel = QPushButton("Fit by Sel", self)
        btn_fit_sel.setToolTip("Superpose structures using currently marked residues onto (*) reference")
        btn_fit_sel.clicked.connect(self.fit_by_selection)
        tb.addWidget(btn_fit_sel)

        btn_pivot = QPushButton("Reset Pivot", self)
        btn_pivot.clicked.connect(self.canvas.reset_pivot_to_center_of_mass)
        tb.addWidget(btn_pivot)

        btn_fit = QPushButton("Fit", self)
        btn_fit.clicked.connect(self.canvas.fit_view)
        tb.addWidget(btn_fit)

        tb.addSeparator()

        self.btn_ss_color = QPushButton("SS Color", self)
        self.btn_ss_color.setCheckable(True)
        self.btn_ss_color.setToolTip("Toggle between User Coloring and Secondary Structure Coloring")
        self.btn_ss_color.toggled.connect(self._set_secondary_structure_coloring)
        tb.addWidget(self.btn_ss_color)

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

        # Only intercept when one of our app windows is active (or None in headless unit tests)
        active_win = QApplication.activeWindow()
        own_windows = {
            w for w in (self, self.sequence_win, self.control_panel, self._get_active_popup()) if w is not None
        }
        if active_win is not None and active_win not in own_windows:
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
                Qt.Key_M,
                Qt.Key_F,
                Qt.Key_Escape,
                Qt.Key_Return,
                Qt.Key_Enter,
                Qt.Key_Delete,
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
            if key == Qt.Key_I:
                if not event.isAutoRepeat():
                    self.improve_fit_dialog()
                return True
            return False

        if key == Qt.Key_Escape:
            self._exit_to_navigate()
            return True

        if key == Qt.Key_Delete and not (mods & Qt.ControlModifier):
            self.delete_selected_residues()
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

        if key == Qt.Key_M and not (mods & Qt.ControlModifier):
            self._enter_mark_mode()
            return True

        if key == Qt.Key_F and not (mods & Qt.ControlModifier):
            self._enter_figure_mode()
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

    def _get_active_popup(self) -> QWidget | None:
        popup = self._active_popup
        if popup is None:
            return None
        if shiboken6 is not None and not shiboken6.isValid(popup):
            self._active_popup = None
            return None
        return popup

    def _clear_popup_ref(self, popup: QWidget | None = None) -> None:
        if self._active_popup is None:
            return
        if popup is None or self._active_popup is popup or (shiboken6 is not None and not shiboken6.isValid(self._active_popup)):
            self._active_popup = None

    def _close_active_popup(self) -> None:
        popup = self._get_active_popup()
        self._active_popup = None
        if popup is not None:
            try:
                popup.close()
            except RuntimeError:
                pass

    def _on_popup_destroyed(self, obj=None) -> None:
        self._clear_popup_ref(obj if obj is self._active_popup else None)

    def _exit_to_navigate(self) -> None:
        self._close_active_popup()
        was_sup = self.project.mode == InteractionMode.SUPERPOSE
        was_mark = self.project.mode == InteractionMode.MARK
        was_fig = self.project.mode == InteractionMode.FIGURE
        self.project.mode = InteractionMode.NAVIGATE
        self.project.superpose.reset()
        if was_sup:
            self.canvas.invalidate_pick_cache()
        self.canvas.mark_geometry_dirty(structure_ids=None if (was_sup or was_mark) else set())
        if was_fig:
            self.sequence_win.canvas.sync_scrollbars()
        else:
            self.sequence_win.canvas.viewport().update()
        self._update_status_indicators()
        self.statusBar().showMessage("Navigate mode")

    def _trigger_color_mode_popup(self) -> None:
        self._close_active_popup()
        was_sup = self.project.mode == InteractionMode.SUPERPOSE
        was_mark = self.project.mode == InteractionMode.MARK
        was_fig = self.project.mode == InteractionMode.FIGURE
        self.project.mode = InteractionMode.COLOR
        self.project.superpose.reset()
        if was_sup:
            self.canvas.invalidate_pick_cache()
        self.canvas.mark_geometry_dirty(structure_ids=None if (was_sup or was_mark) else set())
        if was_fig:
            self.sequence_win.canvas.sync_scrollbars()
        self._update_status_indicators()
        popup = ColorMatrixPopup(selection_count=len(self.project.selected_residues), parent=self)
        popup.colorSelected.connect(self._on_popup_color_chosen)
        popup.cancelled.connect(self._exit_to_navigate)
        popup.closed.connect(lambda p=popup: self._clear_popup_ref(p))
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
        was_sup = self.project.mode == InteractionMode.SUPERPOSE
        was_mark = self.project.mode == InteractionMode.MARK
        was_fig = self.project.mode == InteractionMode.FIGURE
        self.project.mode = InteractionMode.COLOR
        if was_sup:
            self.canvas.invalidate_pick_cache()
        if was_sup or was_mark:
            self.canvas.mark_geometry_dirty(structure_ids=None)
        if was_fig:
            self.sequence_win.canvas.sync_scrollbars()
        self._set_active_color(col)
        mods = QApplication.keyboardModifiers()
        if (mods & Qt.ShiftModifier) and self.project.selected_residues:
            self.control_panel.color_selection(col, prompt=False)
        elif mods & Qt.ControlModifier:
            sid = self.project.active_structure_id or (
                self.project.structures[0].id if self.project.structures else None
            )
            if sid:
                self.control_panel.color_structure(sid, col, prompt=False)

    def _color_scheme_note(self) -> str:
        if self.project.preferences.color_scheme == "secondary_structure":
            return " (note: switch 'User Color' on toolbar to view custom colors)"
        return ""

    def color_selected_residues_dialog(self) -> None:
        if not self.project.selected_residues:
            self.statusBar().showMessage("No residues selected — mark or lasso residues first", 4000)
            return
        if self.control_panel.color_selection(prompt=True):
            self.statusBar().showMessage(
                f"Colored {len(self.project.selected_residues)} selected residue(s){self._color_scheme_note()}",
                4000,
            )

    def reset_selected_residues_color(self) -> None:
        if not self.project.selected_residues:
            self.statusBar().showMessage("No residues selected to reset", 3000)
            return
        n = len(self.project.selected_residues)
        if self.control_panel.color_selection(None, prompt=False):
            self.statusBar().showMessage(
                f"Reset {n} selected residue(s) to Element colors{self._color_scheme_note()}",
                4000,
            )

    def color_active_structure_dialog(self) -> None:
        sid = self.project.active_structure_id or (
            self.project.structures[0].id if self.project.structures else None
        )
        if not sid:
            self.statusBar().showMessage("No structures loaded", 3000)
            return
        st = self.project.structure_by_id(sid)
        if self.control_panel.color_structure(sid, prompt=True) and st is not None:
            self.statusBar().showMessage(
                f"Colored whole structure '{st.name}'{self._color_scheme_note()}",
                4000,
            )

    def reset_active_structure_color(self) -> None:
        sid = self.project.active_structure_id or (
            self.project.structures[0].id if self.project.structures else None
        )
        if not sid:
            self.statusBar().showMessage("No structures loaded", 3000)
            return
        st = self.project.structure_by_id(sid)
        if self.control_panel.color_structure(sid, None, prompt=False) and st is not None:
            self.statusBar().showMessage(
                f"Reset '{st.name}' to Element colors{self._color_scheme_note()}",
                4000,
            )

    def rebuild_active_sidechains(self) -> None:
        sid = self.project.active_structure_id or (
            self.project.structures[0].id if self.project.structures else None
        )
        if not sid:
            self.statusBar().showMessage("No structures loaded", 3000)
            return
        self.rebuild_sidechains_for_structure(sid)

    def rebuild_sidechains_for_structure(self, structure_id: str) -> None:
        st = self.project.structure_by_id(structure_id)
        if st is None:
            return
        cmd = RebuildSidechainsCommand(structure_id, f"Rebuild sidechains in {st.name}")
        self.project.execute(cmd, topic="all")
        if cmd.added_atoms_count == 0:
            self.statusBar().showMessage(f"All heavy sidechain atoms are already present in '{st.name}'", 4000)
        else:
            self.statusBar().showMessage(
                f"Rebuilt missing sidechains in '{st.name}': {cmd.rebuilt_residues_count} residue(s), "
                f"+{cmd.added_atoms_count} atoms — Ctrl+Z to undo",
                6000,
            )

    def _set_active_color(self, col: RGB | None) -> None:
        self.project.active_color = col
        self.canvas.update_hud()
        self.canvas.update()
        self._update_status_indicators()
        desc = "Element [0]" if col is None else f"RGB{col}"
        self.statusBar().showMessage(f"Color mode active: {desc}")

    def _trigger_display_popup(self, *, is_hide: bool) -> None:
        self._close_active_popup()
        was_sup = self.project.mode == InteractionMode.SUPERPOSE
        was_mark = self.project.mode == InteractionMode.MARK
        was_fig = self.project.mode == InteractionMode.FIGURE
        self.project.mode = InteractionMode.HIDE if is_hide else InteractionMode.DISPLAY
        self.project.superpose.reset()
        if was_sup:
            self.canvas.invalidate_pick_cache()
        self.canvas.mark_geometry_dirty(structure_ids=None if (was_sup or was_mark) else set())
        if was_fig:
            self.sequence_win.canvas.sync_scrollbars()
        self._update_status_indicators()
        popup = DisplayModePopup(
            is_hide=is_hide,
            selection_count=len(self.project.selected_residues),
            parent=self,
        )
        popup.aspectSelected.connect(self._on_display_aspect_chosen)
        popup.cancelled.connect(self._exit_to_navigate)
        popup.closed.connect(lambda p=popup: self._clear_popup_ref(p))
        popup.destroyed.connect(self._on_popup_destroyed)
        self._active_popup = popup
        popup.popup_at_cursor()

    def _on_display_aspect_chosen(self, aspect: str, apply_to_sel: bool) -> None:
        self.project.active_display_aspect = aspect
        visible = self.project.mode == InteractionMode.DISPLAY
        verb = "Display" if visible else "Hide"
        self.statusBar().showMessage(f"{verb} mode active: {aspect} (click atom in 3D)")
        self.canvas.update_hud()
        self.canvas.update()
        self._update_status_indicators()
        if apply_to_sel and self.project.selected_residues:
            self.project.execute(
                VisibilityCommand(list(self.project.selected_residues), aspect, visible, f"{verb} {aspect}"),
                topic="display",
            )

    def _scroll_control_panel_to_residue(
        self,
        structure_id: str,
        residue_idx: int,
        *,
        allow_switch_structure: bool = True,
    ) -> None:
        if (
            allow_switch_structure
            and structure_id != self.project.active_structure_id
            and self.project.structure_by_id(structure_id) is not None
        ):
            self.project.active_structure_id = structure_id
            self.sequence_win.canvas.viewport().update()
            self.control_panel.refresh()
        self.control_panel.scroll_to_residue(structure_id, residue_idx)

    def _on_canvas_residue_clicked(self, sid: str, res_idx: int) -> None:
        self._scroll_control_panel_to_residue(
            sid,
            res_idx,
            allow_switch_structure=(self.project.mode != InteractionMode.MARK),
        )

    def _on_sequence_residue_clicked(self, sid: str, res_idx: int) -> None:
        self._scroll_control_panel_to_residue(
            sid,
            res_idx,
            allow_switch_structure=(self.project.mode not in (InteractionMode.MARK, InteractionMode.SUPERPOSE)),
        )

    def _on_canvas_color_click(self, sid: str, res_idx: int) -> None:
        self._pending_dirty_struct_ids = {sid}
        self.project.execute(
            ColorResiduesCommand([(sid, res_idx)], self.project.active_color, "Color residue"),
            topic="color",
        )
        self._scroll_control_panel_to_residue(sid, res_idx, allow_switch_structure=True)

    def _on_canvas_display_click(self, sid: str, res_idx: int) -> None:
        visible = self.project.mode == InteractionMode.DISPLAY
        aspect = self.project.active_display_aspect
        self.project.execute(
            VisibilityCommand([(sid, res_idx)], aspect, visible, f"{'Show' if visible else 'Hide'} {aspect}"),
            topic="display",
        )
        self._scroll_control_panel_to_residue(sid, res_idx, allow_switch_structure=True)

    def _clear_selection(self) -> None:
        self.project.selected_residues.clear()
        self.canvas.mark_geometry_dirty(structure_ids=None if self.project.mode == InteractionMode.MARK else set())
        self.sequence_win.canvas.viewport().update()
        self.control_panel.refresh_selection()
        self._update_status_indicators()

    def _enter_mark_mode(self) -> None:
        self._close_active_popup()
        was_sup = self.project.mode == InteractionMode.SUPERPOSE
        was_fig = self.project.mode == InteractionMode.FIGURE
        self.project.mode = InteractionMode.MARK
        self.project.superpose.reset()
        if was_sup:
            self.canvas.invalidate_pick_cache()
        self.canvas.mark_geometry_dirty(structure_ids=None)
        if was_fig:
            self.sequence_win.canvas.sync_scrollbars()
        else:
            self.sequence_win.canvas.viewport().update()
        self.control_panel.refresh_selection()
        self._update_status_indicators()
        self.statusBar().showMessage(
            "Mark [m]: drag residues in Sequence, Control Panel, or 3D (Ctrl adds); click name to set * ref"
        )

    def _enter_figure_mode(self) -> None:
        self._close_active_popup()
        was_sup = self.project.mode == InteractionMode.SUPERPOSE
        was_mark = self.project.mode == InteractionMode.MARK
        self.project.mode = InteractionMode.FIGURE
        self.project.superpose.reset()
        if was_sup:
            self.canvas.invalidate_pick_cache()
        self.canvas.mark_geometry_dirty(structure_ids=None if (was_sup or was_mark) else set())
        self.sequence_win.show()
        self.sequence_win.raise_()
        self.sequence_win.canvas.sync_scrollbars()
        self._update_status_indicators()
        self.statusBar().showMessage("Figure [f]: click/drag green [X] or blue [x] (non-linear) squares above alignment")

    def fit_by_selection(self) -> None:
        """Superpose marked mobile structures onto the (*) reference using marked residues (Kabsch RMSD)."""
        if not self.project.selected_residues:
            self.statusBar().showMessage("No residues marked — enter Mark mode [m] and select residues first", 4000)
            return

        # Group marked protein residues (with CA) by structure
        marked_by_sid: dict[str, list[int]] = {}
        for st in self.project.structures:
            sel_set = {
                r_idx
                for sid, r_idx in self.project.selected_residues
                if sid == st.id
                and 0 <= r_idx < len(st.residues)
                and st.residues[r_idx].is_protein
                and st.residues[r_idx].ca_atom_index is not None
            }
            if len(sel_set) >= 3:
                marked_by_sid[st.id] = [r_idx for r_idx in st.protein_residue_indices if r_idx in sel_set]

        if len(marked_by_sid) < 2:
            self.statusBar().showMessage("Mark at least 3 residues on >= 2 structures to Fit by Selection", 4000)
            return

        ref_id = self.project.active_structure_id
        if ref_id not in marked_by_sid:
            if len(marked_by_sid) == 2:
                ref_id = next(iter(marked_by_sid))
            else:
                self.statusBar().showMessage("Click a reference (*) structure with marked residues first", 4000)
                return

        ref_st = self.project.structure_by_id(ref_id)
        if ref_st is None:
            return
        ref_world = ref_st.world_coords()
        ref_marked_set = set(marked_by_sid[ref_id])

        aln = self.project.alignment
        ref_row_idx = aln.row_index_by_id(ref_id)
        ref_cells = aln.rows[ref_row_idx].cells if ref_row_idx is not None else []

        transforms: list[tuple[str, np.ndarray, np.ndarray]] = []
        rmsds: list[float] = []
        skipped: list[str] = []

        for st in self.project.structures:
            if st.id == ref_id or st.id not in marked_by_sid:
                continue
            mob_marked = marked_by_sid[st.id]
            mob_marked_set = set(mob_marked)
            mob_world = st.world_coords()

            # 1) Try co-aligned marked columns first
            mob_pts_list: list[np.ndarray] = []
            ref_pts_list: list[np.ndarray] = []
            mob_row_idx = aln.row_index_by_id(st.id)
            if ref_row_idx is not None and mob_row_idx is not None:
                mob_cells = aln.rows[mob_row_idx].cells
                n_c = min(len(ref_cells), len(mob_cells))
                for c in range(n_c):
                    r_pos = ref_cells[c]
                    m_pos = mob_cells[c]
                    if (
                        r_pos is None
                        or m_pos is None
                        or not (0 <= r_pos < len(ref_st.protein_residue_indices))
                        or not (0 <= m_pos < len(st.protein_residue_indices))
                    ):
                        continue
                    r_ridx = ref_st.protein_residue_indices[r_pos]
                    m_ridx = st.protein_residue_indices[m_pos]
                    if r_ridx in ref_marked_set and m_ridx in mob_marked_set:
                        ref_ca = ref_st.residues[r_ridx].ca_atom_index
                        mob_ca = st.residues[m_ridx].ca_atom_index
                        if ref_ca is not None and mob_ca is not None:
                            ref_pts_list.append(ref_world[ref_ca])
                            mob_pts_list.append(mob_world[mob_ca])

            # 2) Fallback: sequential 1-to-1 pairing when counts match
            if len(mob_pts_list) < 3 and len(mob_marked) == len(marked_by_sid[ref_id]):
                ref_pts_list = [ref_world[ref_st.residues[r_i].ca_atom_index] for r_i in marked_by_sid[ref_id]]
                mob_pts_list = [mob_world[st.residues[r_i].ca_atom_index] for r_i in mob_marked]

            if len(mob_pts_list) < 3:
                skipped.append(st.name)
                continue

            res = kabsch_superpose(np.vstack(mob_pts_list), np.vstack(ref_pts_list))
            old_tf = st.transform.copy()
            st.apply_rigid_transform(res.rotation, res.translation)
            new_tf = st.transform.copy()
            st.transform = old_tf
            transforms.append((st.id, old_tf, new_tf))
            rmsds.append(res.rmsd)

        if not transforms:
            msg = (
                f"Cannot pair marked residues ({', '.join(skipped)}): align marked columns or select equal counts"
                if skipped
                else "No pairable marked residues found"
            )
            self.statusBar().showMessage(msg, 5000)
            return

        self.project.execute(BatchSuperposeCommand(transforms, "Fit by selection"), topic="transform")
        self._last_superposed_pair = (transforms[-1][0], ref_st.id)
        avg_rmsd = sum(rmsds) / len(rmsds)
        extra = f" (skipped: {', '.join(skipped)})" if skipped else ""
        self.statusBar().showMessage(
            f"Fit by Selection: fitted {len(transforms)} structure(s) onto {ref_st.name} "
            f"(avg RMSD: {avg_rmsd:.3f} Å){extra}",
            6000,
        )

    def delete_selected_residues(self) -> None:
        if not self.project.selected_residues:
            self.statusBar().showMessage("No residues selected to delete", 3000)
            return
        cmd = DeleteResiduesCommand(list(self.project.selected_residues), "Delete selected residues")
        self.project.execute(cmd, topic="all")
        extra = (
            f" (removed structure: {', '.join(cmd.removed_structure_names)})"
            if cmd.removed_structure_names
            else ""
        )
        self.statusBar().showMessage(
            f"Deleted {cmd.deleted_residue_count} residue(s){extra} — Ctrl+Z to undo",
            5000,
        )

    def remove_active_structure(self) -> None:
        sid = self.project.active_structure_id or (
            self.project.structures[0].id if self.project.structures else None
        )
        if not sid:
            return
        st = self.project.structure_by_id(sid)
        name = st.name if st is not None else sid
        self.project.execute(RemoveStructureCommand(sid, f"Remove {name}"), topic="all")
        self.statusBar().showMessage(f"Removed structure '{name}' — Ctrl+Z to undo", 4000)

    def _set_secondary_structure_coloring(self, enabled: bool) -> None:
        scheme = "secondary_structure" if enabled else "user"
        if self.project.preferences.color_scheme == scheme:
            self._sync_view_controls()
            return
        self.project.preferences.color_scheme = scheme
        self._sync_view_controls()
        self.canvas.mark_geometry_dirty(structure_ids=None)
        self.sequence_win.canvas.viewport().update()
        self.statusBar().showMessage(
            "Coloring mode: Secondary Structure" if enabled else "Coloring mode: User Coloring",
            3000,
        )

    def _set_orthographic_projection(self, enabled: bool) -> None:
        self.project.preferences.orthographic = bool(enabled)
        if self.canvas.camera.orthographic == enabled:
            self._sync_view_controls()
            return
        self.canvas.camera.orthographic = bool(enabled)
        self._sync_view_controls()
        self._update_status_indicators()
        self.canvas.update()
        self.statusBar().showMessage(
            "Projection: Orthographic" if enabled else "Projection: Perspective",
            3000,
        )

    def _sync_view_controls(self) -> None:
        ss_on = self.project.preferences.color_scheme == "secondary_structure"
        ortho_on = bool(self.canvas.camera.orthographic)
        for w, checked in (
            (self.act_ss_color, ss_on),
            (self.btn_ss_color, ss_on),
            (self.act_ortho, ortho_on),
        ):
            w.blockSignals(True)
            w.setChecked(checked)
            w.blockSignals(False)
        self.btn_ss_color.setText("User Color" if ss_on else "SS Color")

    def _on_hover_info_changed(self, text: str) -> None:
        self._lbl_hover_info.setText(text if text else "Hover: —")

    def _update_status_indicators(self) -> None:
        mode = self.project.mode
        mode_colors = {
            InteractionMode.NAVIGATE: "#15803d",
            InteractionMode.COLOR: "#1d4ed8",
            InteractionMode.DISPLAY: "#0f766e",
            InteractionMode.HIDE: "#7e22ce",
            InteractionMode.SUPERPOSE: "#c2410c",
            InteractionMode.MARK: "#0e7490",
            InteractionMode.FIGURE: "#be185d",
        }
        if mode == InteractionMode.NAVIGATE:
            n_sel = len(self.project.selected_residues)
            m_txt = f"Mode: NAVIGATE{f' (Sel: {n_sel})' if n_sel else ''}"
        elif mode == InteractionMode.COLOR:
            col_desc = "Elem" if self.project.active_color is None else f"RGB{self.project.active_color}"
            m_txt = f"Mode: COLOR [{col_desc}]"
        elif mode == InteractionMode.DISPLAY:
            m_txt = f"Mode: DISPLAY [{self.project.active_display_aspect}]"
        elif mode == InteractionMode.HIDE:
            m_txt = f"Mode: HIDE [{self.project.active_display_aspect}]"
        elif mode == InteractionMode.SUPERPOSE:
            m_txt = "Mode: SUPERPOSE [s]"
        elif mode == InteractionMode.MARK:
            m_txt = f"Mode: MARK [m] ({len(self.project.selected_residues)} sel)"
        elif mode == InteractionMode.FIGURE:
            m_txt = f"Mode: FIGURE [f] ({len(self.project.alignment.figure_blocks())} blocks)"
        else:
            m_txt = f"Mode: {mode.name}"
        m_col = mode_colors.get(mode, "#1d4ed8")
        self._lbl_mode_info.setStyleSheet(f"color: {m_col}; font-weight: bold; padding: 0 8px;")
        self._lbl_mode_info.setText(m_txt)

        cam = self.canvas.camera
        proj_tag = "Ortho" if cam.orthographic else "Persp"
        off_str = f" ({cam.slab_offset:+.1f}Å)" if abs(cam.slab_offset) > 0.05 else ""
        self._lbl_cam_info.setText(f"{proj_tag} | Slab ±{cam.slab_half:.1f}Å{off_str}")

    def _show_about_dialog(self) -> None:
        dlg = QDialog(self)
        dlg.setWindowTitle(f"About Prometeus {__version__}")
        layout = QVBoxLayout(dlg)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.setSpacing(10)

        banner = load_clean_splash_pixmap(target_width=540, include_footer_strip=False)
        if not banner.isNull():
            lbl_img = QLabel(dlg)
            lbl_img.setPixmap(banner)
            lbl_img.setAlignment(Qt.AlignCenter)
            lbl_img.setStyleSheet("border: 1px solid #30363d; border-radius: 4px;")
            layout.addWidget(lbl_img)

        lbl_info = QLabel(
            f"<b>Prometeus {__version__}</b><br>"
            "3D Protein Structure Alignment &amp; Visualization<br><br>"
            "Created by Kamil Steczkiewicz<br>"
            "Institute of Biochemistry and Biophysics, Polish Academy of Sciences<br><br>"
            "<b>Controls:</b><br>"
            "• RMB drag: Rotate | MMB drag: Pan | MMB click: Pivot<br>"
            "• LMB + RMB drag (or Shift+Wheel): Zoom<br>"
            "• Wheel: Depth Cue thickness | Ctrl+Wheel: Shift Depth Cue<br>"
            "• LMB lasso + Del: Delete selected residues<br>"
            "• Keys: c (Color), d (Display), h (Hide), s (Superpose), m (Mark), f (Figure), Esc (Navigate)",
            dlg,
        )
        lbl_info.setWordWrap(True)
        lbl_info.setTextFormat(Qt.RichText)
        layout.addWidget(lbl_info)

        btn_row = QHBoxLayout()
        btn_row.addStretch(1)
        btn_ok = QPushButton("OK", dlg)
        btn_ok.setDefault(True)
        btn_ok.clicked.connect(dlg.accept)
        btn_row.addWidget(btn_ok)
        layout.addLayout(btn_row)

        dlg.exec()

    # ------------------------------------------------------------------
    # Superposition ('s' and 's -> a')
    # ------------------------------------------------------------------

    def _enter_superpose_mode(self) -> None:
        if len(self.project.structures) < 2:
            self.statusBar().showMessage("Load at least 2 structures to superpose", 4000)
            return
        was_fig = self.project.mode == InteractionMode.FIGURE
        self.project.mode = InteractionMode.SUPERPOSE
        self.project.superpose.reset()
        self.canvas.invalidate_pick_cache()
        self.canvas.mark_geometry_dirty()
        if was_fig:
            self.sequence_win.canvas.sync_scrollbars()
        self._update_status_indicators()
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
        self.canvas.update_hud()
        self.canvas.update()
        self.statusBar().showMessage("Click either Green or Orange structure to align it onto the other via TM-align")

    def _on_canvas_superpose_click(self, sid: str, _res_idx: int, atom_idx: int) -> None:
        self._scroll_control_panel_to_residue(sid, _res_idx, allow_switch_structure=False)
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
            self.canvas.invalidate_pick_cache()
            self.canvas.mark_geometry_dirty()
            self.sequence_win.canvas.viewport().update()
            self.statusBar().showMessage(
                f"Structure 2 (Orange): {st.name if st else sid} — isolating pair; press 'a'+click for TM-align, or click atom pairs"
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

        # If user clicks an atom already belonging to an existing pair, remove that pair
        pair_idx = next(
            (
                i
                for i, (a1, a2) in enumerate(sup.pairs)
                if (sid == sup.struct1_id and a1 == atom_idx)
                or (sid == sup.struct2_id and a2 == atom_idx)
            ),
            None,
        )
        if pair_idx is not None:
            sup.pairs.pop(pair_idx)
            sup.pending_first_atom = None
            self.canvas.mark_geometry_dirty()
            self.statusBar().showMessage(
                f"Removed pair (remaining: {len(sup.pairs)}"
                + (" — Press Enter to superpose (Kabsch))" if len(sup.pairs) >= 3 else f", need {3 - len(sup.pairs)} more)"),
                4000,
            )
            return

        # Manual pair picking: first atom of each pair indicates mobile -> target direction
        if sup.pending_first_atom is None:
            sup.pending_first_atom = (sid, atom_idx)
            self.canvas.mark_geometry_dirty()
            self.statusBar().showMessage("Picked first atom of pair — click matching atom on the other structure")
            return

        first_sid, first_atom = sup.pending_first_atom
        if sid == first_sid:
            if atom_idx == first_atom:
                sup.pending_first_atom = None
                self.canvas.mark_geometry_dirty()
                self.statusBar().showMessage("Cancelled pending pair atom", 3000)
                return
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
        self._last_superposed_pair = (mobile_st.id, target_id)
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
            self.canvas.invalidate_pick_cache()
            self.canvas.mark_geometry_dirty()
            self.sequence_win.canvas.viewport().update()
            self.statusBar().showMessage(
                f"Structure 2 (Orange): {st.name if st else sid} — isolating pair; press 'a'+click for TM-align, or click atom pairs in 3D"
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
        self._last_superposed_pair = (mobile_id, target_id)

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
            self.tm_banner.setVisible(False)
            return
        mob_st = self.project.structure_by_id(info["mobile_id"])
        tgt_st = self.project.structure_by_id(info["target_id"])
        if mob_st is None or tgt_st is None:
            self.tm_banner.setVisible(False)
            return
        mob_cells = info["aligned_mobile_cells"]
        tgt_cells = info["aligned_target_cells"]
        if (
            any(c is not None and not (0 <= c < len(mob_st.protein_residue_indices)) for c in mob_cells)
            or any(c is not None and not (0 <= c < len(tgt_st.protein_residue_indices)) for c in tgt_cells)
        ):
            self.project.superpose.last_tm_result = None
            self.tm_banner.setVisible(False)
            self.statusBar().showMessage("Cached TM-align no longer matches edited residues; re-run TM-align", 5000)
            return
        before = self.project.alignment.to_snapshot()
        self.project.alignment.apply_pairwise_alignment(
            info["mobile_id"],
            info["target_id"],
            mob_cells,
            tgt_cells,
        )
        after = self.project.alignment.to_snapshot()
        self.project.alignment.restore_snapshot(before)
        if after != before:
            self.project.execute(AlignmentSnapshotCommand(before, after, "Apply TM-align to sequence"), topic="alignment")
        self.tm_banner.setVisible(False)

    def _resolve_improve_fit_pair(self) -> tuple[str, str] | None:
        """Choose default (mobile_id, target_id) for Improve Fit.

        In 's' mode: picks the non-reference structure in the selected pair onto the reference (*).
        Otherwise: picks the most recently superposed (mobile, target) pair if still loaded,
        falling back to another loaded structure onto the active (*) reference.
        """
        if len(self.project.structures) < 2:
            return None
        sup = self.project.superpose
        if (
            self.project.mode == InteractionMode.SUPERPOSE
            and sup.struct1_id is not None
            and sup.struct2_id is not None
            and self.project.structure_by_id(sup.struct1_id) is not None
            and self.project.structure_by_id(sup.struct2_id) is not None
        ):
            ref_id = self.project.active_structure_id
            if ref_id == sup.struct2_id:
                return (sup.struct1_id, sup.struct2_id)
            if ref_id == sup.struct1_id:
                return (sup.struct2_id, sup.struct1_id)
            return (sup.struct2_id, sup.struct1_id)

        if self._last_superposed_pair is not None:
            mob_id, tgt_id = self._last_superposed_pair
            if (
                mob_id != tgt_id
                and self.project.structure_by_id(mob_id) is not None
                and self.project.structure_by_id(tgt_id) is not None
            ):
                return (mob_id, tgt_id)

        tgt_id = self.project.active_structure_id or self.project.structures[0].id
        for s in self.project.structures:
            if s.id != tgt_id and s.visible:
                return (s.id, tgt_id)
        for s in self.project.structures:
            if s.id != tgt_id:
                return (s.id, tgt_id)
        return None

    def improve_fit_dialog(self) -> None:
        pair = self._resolve_improve_fit_pair()
        if pair is None:
            self.statusBar().showMessage("Load at least 2 structures to run Improve Fit [Ctrl+I]", 4000)
            return
        mob_id, tgt_id = pair
        ss_f, mode_s, cut_s, upd_s = self._improve_fit_opts
        dlg = ImproveFitDialog(
            self.project,
            mob_id,
            tgt_id,
            default_ss_filter=ss_f,
            default_mode=mode_s,
            default_cutoff=cut_s,
            default_update_alignment=upd_s,
            parent=self,
        )
        if dlg.exec() != ImproveFitDialog.Accepted:
            return
        if dlg.mobile_id == dlg.target_id:
            self.statusBar().showMessage("Mobile and Reference structures must be different", 4000)
            return
        self._improve_fit_opts = (dlg.ss_filter, dlg.pairing_mode, dlg.cutoff, dlg.update_alignment)
        self.run_improve_fit(
            dlg.mobile_id,
            dlg.target_id,
            ss_filter=dlg.ss_filter,
            mode=dlg.pairing_mode,
            cutoff=dlg.cutoff,
            update_alignment=dlg.update_alignment,
        )

    def run_improve_fit(
        self,
        mobile_id: str,
        target_id: str,
        *,
        ss_filter: str = "HE",
        mode: str = "3d_dp",
        cutoff: float = 3.5,
        update_alignment: bool = False,
    ) -> bool:
        mobile_st = self.project.structure_by_id(mobile_id)
        target_st = self.project.structure_by_id(target_id)
        if mobile_st is None or target_st is None or mobile_id == target_id:
            return False
        try:
            res = improve_fit_superpose(
                mobile_st,
                target_st,
                ss_filter=ss_filter,
                mode=mode,
                alignment=self.project.alignment,
                cutoff=cutoff,
            )
        except Exception as exc:
            QMessageBox.warning(self, "Improve Fit Failed", str(exc))
            return False

        old_tf = mobile_st.transform.copy()
        mobile_st.apply_rigid_transform(res.rotation, res.translation)
        new_tf = mobile_st.transform.copy()
        mobile_st.transform = old_tf

        ss_labels = {"HE": "H+E", "E": "β-Strands", "H": "α-Helices", "ALL": "All"}
        lbl_ss = ss_labels.get(ss_filter, ss_filter)
        self.project.execute(
            SuperposeCommand(mobile_st.id, old_tf, new_tf, f"Improve Fit ({lbl_ss}) {mobile_st.name}"),
            topic="transform",
        )
        self._last_superposed_pair = (mobile_id, target_id)

        if update_alignment and res.aligned_mobile_cells is not None and res.aligned_target_cells is not None:
            before = self.project.alignment.to_snapshot()
            self.project.alignment.apply_pairwise_alignment(
                mobile_id,
                target_id,
                res.aligned_mobile_cells,
                res.aligned_target_cells,
            )
            after = self.project.alignment.to_snapshot()
            self.project.alignment.restore_snapshot(before)
            if after != before:
                self.project.execute(
                    AlignmentSnapshotCommand(before, after, f"Improve Fit alignment ({lbl_ss})"),
                    topic="alignment",
                )

        self.statusBar().showMessage(
            f"Improve Fit [{lbl_ss}]: {mobile_st.name} → {target_st.name} | "
            f"{res.num_pairs} pairs | RMSD {res.initial_rmsd:.3f} Å → {res.rmsd:.3f} Å ({res.iterations} iters)",
            6000,
        )
        return True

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

            if is_spdbv_project_file(p):
                if self.project.structures:
                    reply = QMessageBox.question(
                        self,
                        "Swiss-PdbViewer Project Detected",
                        f"'{p.name}' is a multi-layer Swiss-PdbViewer (SPDBV) project.\n"
                        "Replace the current project and import all SPDBV layers?",
                        QMessageBox.Yes | QMessageBox.No,
                        QMessageBox.Yes,
                    )
                    if reply != QMessageBox.Yes:
                        continue
                self._import_spdbv_file(p)
                had_structures = len(self.project.structures) > 0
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
                loaded = load_structures_from_inspection(
                    insp,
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

    def new_project(self) -> None:
        self._close_active_popup()
        self.project.structures.clear()
        self.project.alignment = type(self.project.alignment)()
        self.project.selected_residues.clear()
        self.project.undo_stack.clear()
        self.project.superpose.reset()
        self.project.active_structure_id = None
        self.project.mode = InteractionMode.NAVIGATE
        self.current_project_path = None
        self._last_superposed_pair = None
        self.tm_banner.setVisible(False)
        self.setWindowTitle(f"Prometeus {__version__} — 3D Structural Alignment")
        self.canvas.fit_view()
        self._refresh_all("all")
        self._dirty_since_autosave = False
        self.statusBar().showMessage("Started new empty project", 3000)

    def _replace_project_state(self, loaded_proj: ProjectState, window_subtitle: str, proj_path: Path | None) -> None:
        self.project.structures = loaded_proj.structures
        self.project.alignment = loaded_proj.alignment
        self.project.preferences = loaded_proj.preferences
        self.project.active_structure_id = loaded_proj.active_structure_id
        self._last_superposed_pair = None
        self.project.selected_residues.clear()
        self.project.undo_stack.clear()
        self.project.superpose.reset()
        self.project.mode = InteractionMode.NAVIGATE
        if loaded_proj.camera_state:
            self.canvas.camera.from_dict(loaded_proj.camera_state)
        else:
            self.canvas.camera.orthographic = bool(self.project.preferences.orthographic)
            self.canvas.fit_view()
        self.current_project_path = proj_path
        self.setWindowTitle(f"Prometeus {__version__} — {window_subtitle}")
        self._sync_autosave_timer()
        self._sync_view_controls()
        self._update_status_indicators()
        self._refresh_all("all")
        self._dirty_since_autosave = proj_path is None

    def _load_project_file(self, path: Path) -> None:
        try:
            loaded_proj = load_project(path)
        except Exception as exc:
            QMessageBox.warning(self, "Failed to Load Project", str(exc))
            return
        self._replace_project_state(loaded_proj, path.name, path)

    def _import_spdbv_file(self, path: Path) -> None:
        try:
            imported = import_spdbv_project(path)
        except Exception as exc:
            QMessageBox.warning(self, "Import SPDBV Project Failed", str(exc))
            return
        self._replace_project_state(imported, f"{path.name} (SPDBV)", None)
        self.statusBar().showMessage(f"Imported SPDBV project ({len(imported.structures)} layers)", 5000)

    def import_spdbv_dialog(self) -> None:
        if self.project.structures:
            QMessageBox.information(
                self,
                "Import SPDBV Project",
                "SPDBV project import is only allowed into an empty project. Use File -> New Project first.",
            )
            return
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Import Swiss-PdbViewer (SPDBV) Project",
            "",
            "PDB / SPDBV Files (*.pdb *.ent);;All Files (*)",
        )
        if not path:
            return
        self._import_spdbv_file(Path(path))

    def load_full_length_sequences_dialog(self) -> None:
        if not self.project.structures:
            QMessageBox.information(self, "Full-Length Sequences", "Load structure(s) before attaching full-length FASTA sequences.")
            return
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Load Full-Length Protein Sequences (FASTA)",
            "",
            "FASTA Files (*.fasta *.fa *.faa *.aln *.txt);;All Files (*)",
        )
        if not path:
            return
        try:
            records = parse_fasta_file(Path(path))
        except Exception as exc:
            QMessageBox.warning(self, "Failed to Read FASTA", str(exc))
            return
        if not records:
            QMessageBox.warning(self, "Full-Length Sequences", "No FASTA sequences found in the selected file.")
            return

        report = match_full_length_sequences(self.project.structures, records)
        self.sequence_win.canvas.viewport().update()
        self._dirty_since_autosave = True

        lines: list[str] = []
        if report.matched:
            lines.append(f"Matched {len(report.matched)} sequence(s):")
            for st_name, fid, fl_len, ident, cov, span in report.matched:
                lines.append(
                    f"  • {st_name} ← {fid} ({fl_len} aa, mapped {span[0]}..{span[1]}, "
                    f"id={ident * 100:.1f}%, cov={cov * 100:.1f}%)"
                )
        else:
            lines.append("No structures matched any sequence in the FASTA file.")
        if report.unmatched_fasta:
            lines.append("\nUnmatched FASTA sequences (no matching structure in project):")
            lines.extend(f"  • {hdr}" for hdr in report.unmatched_fasta)
        if report.unmatched_structures:
            lines.append("\nStructures without a matched full-length sequence:")
            lines.extend(f"  • {name}" for name in report.unmatched_structures)

        QMessageBox.information(self, "Full-Length Sequence Matching", "\n".join(lines))
        self.statusBar().showMessage(
            f"Full-length matched: {len(report.matched)} | Unmatched FASTA: {len(report.unmatched_fasta)}",
            6000,
        )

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

    def export_docx_dialog(self) -> None:
        if not self.project.structures:
            QMessageBox.information(self, "Export DOCX Figure", "No structures loaded to export.")
            return
        dlg = ExportDocxDialog(self.project, self)
        if dlg.exec() != ExportDocxDialog.Accepted:
            return
        opts = dlg.options()
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Save Alignment Figure (DOCX)",
            "alignment_figure.docx",
            "Word Document (*.docx)",
        )
        if not path:
            return
        out = Path(path)
        if out.suffix.lower() != ".docx":
            out = out.with_suffix(".docx")
        try:
            export_alignment_docx(self.project, out, opts)
        except Exception as exc:
            QMessageBox.warning(self, "Export DOCX Failed", str(exc))
            return
        self.statusBar().showMessage(f"Exported publication alignment figure to {out}", 5000)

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
            self.canvas.camera.orthographic = bool(self.project.preferences.orthographic)
            self._sync_autosave_timer()
            self._sync_view_controls()
            self._update_status_indicators()
            self.canvas.mark_geometry_dirty(structure_ids=None)
            self.sequence_win.canvas.viewport().update()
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
        self.act_import_spdbv.setEnabled(len(self.project.structures) == 0)
        if topic in ("all", "color", "display", "transform", "alignment", "order"):
            self._dirty_since_autosave = True
        self._update_status_indicators()

        if topic == "color":
            self.canvas.mark_geometry_dirty(structure_ids=dirty_ids)
            self.sequence_win.canvas.viewport().update()
            self.control_panel.refresh_colors()
            return

        if topic == "selection":
            self.canvas.mark_geometry_dirty(
                structure_ids=None if self.project.mode == InteractionMode.MARK else set()
            )
            self.sequence_win.canvas.viewport().update()
            if self.control_panel._rendered_active_id != self.project.active_structure_id:
                self.control_panel.refresh()
            else:
                self.control_panel.refresh_selection()
            return

        if topic == "alignment":
            self.sequence_win.refresh()
            return

        if topic == "order":
            self.sequence_win.refresh()
            self.control_panel.refresh()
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
            if self.project.superpose.last_tm_result is None:
                self.tm_banner.setVisible(False)
            self.sequence_win.refresh()
            self.control_panel.refresh()

    def closeEvent(self, event) -> None:
        app = QApplication.instance()
        if app is not None:
            app.removeEventFilter(self)
        self._close_active_popup()
        self.sequence_win.close()
        self.control_panel.close()
        super().closeEvent(event)
