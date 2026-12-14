"""Load chain selection dialog and application preferences dialog."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QCheckBox,
    QColorDialog,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QRadioButton,
    QSpinBox,
    QVBoxLayout,
)

from prometeus.core.constants import RGB
from prometeus.core.io.docx_export import DocxExportOptions
from prometeus.core.io.structure_io import FileInspection
from prometeus.core.project import Preferences, ProjectState


class LoadStructureDialog(QDialog):
    """Dialog for choosing chains, separate vs combined alignment rows, and ligands/waters."""

    def __init__(self, inspection: FileInspection, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle(f"Load Structure — {inspection.path.name}")
        self.resize(420, 380)

        layout = QVBoxLayout(self)
        n_prot = sum(1 for ch in inspection.chains if ch.chain_type == "Protein")
        n_nuc = sum(1 for ch in inspection.chains if ch.chain_type != "Protein")
        info = QLabel(
            f"Format: {inspection.source_format.upper()}  |  "
            f"Protein: {n_prot}  |  DNA/RNA: {n_nuc}  |  "
            f"Ligands: {inspection.ligand_count}  |  Waters: {inspection.water_count}"
        )
        layout.addWidget(info)

        chain_box = QGroupBox("Select chains to load")
        chain_layout = QVBoxLayout(chain_box)
        btn_row = QHBoxLayout()
        self.btn_select_all = QPushButton("Select All")
        self.btn_select_none = QPushButton("Select None")
        self.btn_select_all.clicked.connect(lambda: self._set_all_chains_checked(True))
        self.btn_select_none.clicked.connect(lambda: self._set_all_chains_checked(False))
        btn_row.addWidget(self.btn_select_all)
        btn_row.addWidget(self.btn_select_none)
        btn_row.addStretch(1)
        chain_layout.addLayout(btn_row)

        self.chain_list = QListWidget()
        for ch in inspection.chains:
            kind_lbl = "Protein" if ch.chain_type == "Protein" else "DNA/RNA"
            item = QListWidgetItem(
                f"Chain {ch.chain_id}  [{kind_lbl}]  ({ch.residue_count} residues: {ch.start_seq}..{ch.end_seq})"
            )
            item.setData(Qt.UserRole, ch.chain_id)
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
            item.setCheckState(Qt.Checked)
            self.chain_list.addItem(item)
        chain_layout.addWidget(self.chain_list)
        layout.addWidget(chain_box)

        mode_box = QGroupBox("Multi-chain alignment behavior")
        mode_layout = QVBoxLayout(mode_box)
        self.radio_separate = QRadioButton("Load each selected chain as a separate sequence/object")
        self.radio_combine = QRadioButton("Combine selected chains sequentially into one sequence/object")
        self.radio_separate.setChecked(True)
        mode_layout.addWidget(self.radio_separate)
        mode_layout.addWidget(self.radio_combine)
        layout.addWidget(mode_box)

        self.chk_ligands = QCheckBox(f"Include non-water ligands / HETATM ({inspection.ligand_count})")
        self.chk_ligands.setChecked(True)
        self.chk_waters = QCheckBox(f"Include water molecules ({inspection.water_count})")
        self.chk_waters.setChecked(False)
        layout.addWidget(self.chk_ligands)
        layout.addWidget(self.chk_waters)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _set_all_chains_checked(self, checked: bool) -> None:
        state = Qt.Checked if checked else Qt.Unchecked
        for i in range(self.chain_list.count()):
            item = self.chain_list.item(i)
            if item is not None:
                item.setCheckState(state)

    def selected_chains(self) -> list[str]:
        out: list[str] = []
        for i in range(self.chain_list.count()):
            item = self.chain_list.item(i)
            if item.checkState() == Qt.Checked:
                out.append(str(item.data(Qt.UserRole)))
        return out

    @property
    def combine_chains(self) -> bool:
        return self.radio_combine.isChecked()

    @property
    def include_ligands(self) -> bool:
        return self.chk_ligands.isChecked()

    @property
    def include_waters(self) -> bool:
        return self.chk_waters.isChecked()


class PreferencesDialog(QDialog):
    """Application behavior and display preferences."""

    def __init__(self, prefs: Preferences, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Prometeus Preferences")
        self.resize(470, 400)

        self._helix_rgb: RGB = tuple(prefs.ss_helix_color)
        self._strand_rgb: RGB = tuple(prefs.ss_strand_color)
        self._coil_rgb: RGB = tuple(prefs.ss_coil_color)

        layout = QVBoxLayout(self)
        form = QFormLayout()
        layout.addLayout(form)

        self.chk_auto_sup = QCheckBox(
            "Automatically superpose newly loaded structures onto active reference structure (TM-align)"
        )
        self.chk_auto_sup.setChecked(prefs.auto_superpose_on_load)
        form.addRow(self.chk_auto_sup)

        self.chk_chain_dlg = QCheckBox("Always ask chain selection when loading PDB/mmCIF")
        self.chk_chain_dlg.setChecked(prefs.always_show_chain_dialog)
        form.addRow(self.chk_chain_dlg)

        self.combo_default_disp = QComboBox()
        self.combo_default_disp.addItem("C-alpha trace", "ca_trace")
        self.combo_default_disp.addItem("Full backbone", "backbone")
        self.combo_default_disp.addItem("Full (backbone + sidechain)", "full")
        idx = self.combo_default_disp.findData(prefs.default_display)
        if idx >= 0:
            self.combo_default_disp.setCurrentIndex(idx)
        form.addRow("Default representation on load:", self.combo_default_disp)

        self.spin_lasso_thresh = QSpinBox()
        self.spin_lasso_thresh.setRange(0, 95)
        self.spin_lasso_thresh.setSuffix(" %")
        self.spin_lasso_thresh.setValue(int(round(prefs.lasso_visibility_threshold * 100)))
        form.addRow("Lasso depth-cue visibility threshold:", self.spin_lasso_thresh)

        self.spin_line_width = QDoubleSpinBox()
        self.spin_line_width.setRange(0.5, 8.0)
        self.spin_line_width.setSingleStep(0.5)
        self.spin_line_width.setSuffix(" px")
        self.spin_line_width.setValue(float(prefs.line_width))
        form.addRow("3D line width:", self.spin_line_width)

        self.chk_antialias = QCheckBox("Enable 3D line antialiasing (smooth edges)")
        self.chk_antialias.setChecked(prefs.antialiasing)
        form.addRow(self.chk_antialias)

        self.chk_ortho = QCheckBox("Use orthographic projection by default")
        self.chk_ortho.setChecked(prefs.orthographic)
        form.addRow(self.chk_ortho)

        self.chk_autosave = QCheckBox("Enable periodic project autosave")
        self.chk_autosave.setChecked(prefs.autosave_enabled)
        form.addRow(self.chk_autosave)

        self.spin_autosave_min = QSpinBox()
        self.spin_autosave_min.setRange(1, 60)
        self.spin_autosave_min.setSuffix(" min")
        self.spin_autosave_min.setValue(max(1, int(prefs.autosave_interval_minutes)))
        form.addRow("Autosave interval:", self.spin_autosave_min)

        ss_box = QGroupBox("Secondary Structure Coloring")
        ss_layout = QHBoxLayout(ss_box)
        self.btn_ss_helix = QPushButton("Helix (H)")
        self.btn_ss_strand = QPushButton("Strand (E)")
        self.btn_ss_coil = QPushButton("Coil / Loop")
        btn_ss_reset = QPushButton("Defaults")

        self.btn_ss_helix.clicked.connect(lambda: self._pick_ss_color("helix"))
        self.btn_ss_strand.clicked.connect(lambda: self._pick_ss_color("strand"))
        self.btn_ss_coil.clicked.connect(lambda: self._pick_ss_color("coil"))
        btn_ss_reset.clicked.connect(self._reset_ss_defaults)

        ss_layout.addWidget(self.btn_ss_helix)
        ss_layout.addWidget(self.btn_ss_strand)
        ss_layout.addWidget(self.btn_ss_coil)
        ss_layout.addWidget(btn_ss_reset)
        layout.addWidget(ss_box)
        self._refresh_ss_buttons()

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _style_color_btn(self, btn: QPushButton, rgb: RGB) -> None:
        lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
        fg = "#111111" if lum > 145 else "#ffffff"
        btn.setStyleSheet(
            f"QPushButton {{ background-color: rgb({rgb[0]}, {rgb[1]}, {rgb[2]}); color: {fg}; "
            "font-weight: bold; padding: 4px 10px; border: 1px solid #444; border-radius: 4px; }"
        )

    def _refresh_ss_buttons(self) -> None:
        self._style_color_btn(self.btn_ss_helix, self._helix_rgb)
        self._style_color_btn(self.btn_ss_strand, self._strand_rgb)
        self._style_color_btn(self.btn_ss_coil, self._coil_rgb)

    def _pick_ss_color(self, which: str) -> None:
        cur = {"helix": self._helix_rgb, "strand": self._strand_rgb, "coil": self._coil_rgb}[which]
        chosen = QColorDialog.getColor(QColor(*cur), self, f"Choose {which.title()} Color")
        if chosen.isValid():
            rgb = (chosen.red(), chosen.green(), chosen.blue())
            if which == "helix":
                self._helix_rgb = rgb
            elif which == "strand":
                self._strand_rgb = rgb
            else:
                self._coil_rgb = rgb
            self._refresh_ss_buttons()

    def _reset_ss_defaults(self) -> None:
        self._helix_rgb = (235, 64, 52)
        self._strand_rgb = (245, 215, 50)
        self._coil_rgb = (210, 215, 222)
        self._refresh_ss_buttons()

    def apply_to(self, prefs: Preferences) -> None:
        prefs.auto_superpose_on_load = self.chk_auto_sup.isChecked()
        prefs.always_show_chain_dialog = self.chk_chain_dlg.isChecked()
        prefs.default_display = str(self.combo_default_disp.currentData())
        prefs.lasso_visibility_threshold = self.spin_lasso_thresh.value() / 100.0
        prefs.line_width = float(self.spin_line_width.value())
        prefs.antialiasing = self.chk_antialias.isChecked()
        prefs.orthographic = self.chk_ortho.isChecked()
        prefs.autosave_enabled = self.chk_autosave.isChecked()
        prefs.autosave_interval_minutes = self.spin_autosave_min.value()
        prefs.ss_helix_color = self._helix_rgb
        prefs.ss_strand_color = self._strand_rgb
        prefs.ss_coil_color = self._coil_rgb


class ExportDocxDialog(QDialog):
    """Options dialog for publication-style Word (.docx) alignment figure export."""

    def __init__(self, project: ProjectState, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Export Alignment Figure (DOCX)")
        self.resize(470, 380)

        blocks = project.alignment.figure_blocks()
        fl_count = sum(1 for st in project.structures if st.full_length_sequence)

        layout = QVBoxLayout(self)
        info = QLabel(
            f"Figure blocks selected: {len(blocks) if blocks else 'All columns (no [f] blocks marked)'}  |  "
            f"Full-length sequences attached: {fl_count}/{len(project.structures)}"
        )
        info.setWordWrap(True)
        layout.addWidget(info)

        form = QFormLayout()
        layout.addLayout(form)

        self.spin_thresh = QDoubleSpinBox()
        self.spin_thresh.setRange(0.0, 1.0)
        self.spin_thresh.setSingleStep(0.05)
        self.spin_thresh.setValue(0.80)
        form.addRow("Conservation threshold:", self.spin_thresh)

        self.chk_ignore_gaps = QCheckBox("Ignore gaps when computing conservation (--use_gaps)")
        form.addRow(self.chk_ignore_gaps)

        self.combo_color = QComboBox()
        self.combo_color.addItem("Conservation (Yellow=Hydrophobic, Gray=Polar)", "conservation")
        self.combo_color.addItem("Prometeus User Colors", "user")
        self.combo_color.addItem("Black & White (--bw)", "bw")
        form.addRow("Color scheme:", self.combo_color)

        self.chk_sse = QCheckBox("Include 'sse' secondary structure track")
        self.chk_sse.setChecked(True)
        form.addRow(self.chk_sse)

        self.chk_cons = QCheckBox("Include 'hydroph' and 'polar' consensus tracks")
        self.chk_cons.setChecked(True)
        form.addRow(self.chk_cons)

        self.chk_full_len = QCheckBox("Use full-length numbering & sequences when loaded (F)")
        self.chk_full_len.setChecked(True)
        form.addRow(self.chk_full_len)

        self.edit_catalytic = QLineEdit()
        self.edit_catalytic.setPlaceholderText("e.g. 123:EDH;201:KR (1-based alignment col)")
        form.addRow("Catalytic columns:", self.edit_catalytic)

        self.chk_mark_cat = QCheckBox(
            f"Highlight marked/selected residues as catalytic ({len(project.selected_residues)} marked)"
        )
        self.chk_mark_cat.setChecked(bool(project.selected_residues))
        form.addRow(self.chk_mark_cat)

        self.chk_landscape = QCheckBox("Landscape page orientation")
        self.chk_landscape.setChecked(False)
        form.addRow(self.chk_landscape)

        self.spin_font_pt = QDoubleSpinBox()
        self.spin_font_pt.setRange(4.0, 14.0)
        self.spin_font_pt.setSingleStep(0.5)
        self.spin_font_pt.setSuffix(" pt")
        self.spin_font_pt.setValue(6.0)
        form.addRow("Font size:", self.spin_font_pt)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def options(self) -> DocxExportOptions:
        return DocxExportOptions(
            threshold=float(self.spin_thresh.value()),
            ignore_gaps=self.chk_ignore_gaps.isChecked(),
            color_mode=str(self.combo_color.currentData()),
            include_sse=self.chk_sse.isChecked(),
            include_consensus_rows=self.chk_cons.isChecked(),
            use_full_length_numbering=self.chk_full_len.isChecked(),
            catalytic_spec=self.edit_catalytic.text().strip(),
            mark_selected_as_catalytic=self.chk_mark_cat.isChecked(),
            landscape=self.chk_landscape.isChecked(),
            font_size_pt=float(self.spin_font_pt.value()),
        )


class ImproveFitDialog(QDialog):
    """Dialog for iterative SPDBV-style core refinement after rough/TM-align superposition."""

    def __init__(
        self,
        project: ProjectState,
        default_mobile_id: str,
        default_target_id: str,
        *,
        default_ss_filter: str = "HE",
        default_mode: str = "3d_dp",
        default_cutoff: float = 3.5,
        default_update_alignment: bool = False,
        parent=None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Improve Fit — Iterative Core Refinement [Ctrl+I]")
        self.resize(470, 340)

        layout = QVBoxLayout(self)
        form = QFormLayout()
        layout.addLayout(form)

        self.combo_mobile = QComboBox()
        self.combo_target = QComboBox()
        for st in project.structures:
            self.combo_mobile.addItem(st.name, st.id)
            self.combo_target.addItem(st.name, st.id)
        if (idx_m := self.combo_mobile.findData(default_mobile_id)) >= 0:
            self.combo_mobile.setCurrentIndex(idx_m)
        if (idx_t := self.combo_target.findData(default_target_id)) >= 0:
            self.combo_target.setCurrentIndex(idx_t)
        form.addRow("Structure to move (Mobile):", self.combo_mobile)
        form.addRow("Reference structure (Target):", self.combo_target)

        self.combo_ss = QComboBox()
        self.combo_ss.addItem("α-Helices + β-Strands (H + E)", "HE")
        self.combo_ss.addItem("β-Strands only (E)", "E")
        self.combo_ss.addItem("α-Helices only (H)", "H")
        self.combo_ss.addItem("All residues (H + E + Coil)", "ALL")
        if (idx_ss := self.combo_ss.findData(default_ss_filter)) >= 0:
            self.combo_ss.setCurrentIndex(idx_ss)
        form.addRow("Optimize fit on:", self.combo_ss)

        mode_box = QGroupBox("Residue pairing method")
        mode_layout = QVBoxLayout(mode_box)
        self.radio_3d_dp = QRadioButton("3D proximity DP (SPDBV-style: re-pairs closest Cα preserving sequence order)")
        self.radio_alignment = QRadioButton("Current Sequence Alignment (uses paired columns & prunes loops > cutoff)")
        if default_mode == "alignment":
            self.radio_alignment.setChecked(True)
        else:
            self.radio_3d_dp.setChecked(True)
        mode_layout.addWidget(self.radio_3d_dp)
        mode_layout.addWidget(self.radio_alignment)
        layout.addWidget(mode_box)

        form2 = QFormLayout()
        layout.addLayout(form2)
        self.spin_cutoff = QDoubleSpinBox()
        self.spin_cutoff.setRange(1.5, 10.0)
        self.spin_cutoff.setSingleStep(0.5)
        self.spin_cutoff.setSuffix(" Å")
        self.spin_cutoff.setValue(float(default_cutoff))
        form2.addRow("Pair distance cutoff:", self.spin_cutoff)

        self.chk_update_aln = QCheckBox("Update Sequence Alignment with refined 3D pairs (for 3D proximity DP)")
        self.chk_update_aln.setChecked(default_update_alignment)
        self.radio_3d_dp.toggled.connect(self.chk_update_aln.setEnabled)
        self.chk_update_aln.setEnabled(self.radio_3d_dp.isChecked())
        layout.addWidget(self.chk_update_aln)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    @property
    def mobile_id(self) -> str:
        return str(self.combo_mobile.currentData())

    @property
    def target_id(self) -> str:
        return str(self.combo_target.currentData())

    @property
    def ss_filter(self) -> str:
        return str(self.combo_ss.currentData())

    @property
    def pairing_mode(self) -> str:
        return "alignment" if self.radio_alignment.isChecked() else "3d_dp"

    @property
    def cutoff(self) -> float:
        return float(self.spin_cutoff.value())

    @property
    def update_alignment(self) -> bool:
        return self.chk_update_aln.isChecked() and self.pairing_mode == "3d_dp"
