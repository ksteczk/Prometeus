"""Load chain selection dialog and application preferences dialog."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QGroupBox,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QRadioButton,
    QSpinBox,
    QVBoxLayout,
)

from prometeus.core.io.structure_io import FileInspection
from prometeus.core.project import Preferences


class LoadStructureDialog(QDialog):
    """Dialog for choosing chains, separate vs combined alignment rows, and ligands/waters."""

    def __init__(self, inspection: FileInspection, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle(f"Load Structure — {inspection.path.name}")
        self.resize(420, 380)

        layout = QVBoxLayout(self)
        info = QLabel(
            f"Format: {inspection.source_format.upper()}  |  "
            f"Protein chains: {len(inspection.chains)}  |  "
            f"Ligands: {inspection.ligand_count}  |  Waters: {inspection.water_count}"
        )
        layout.addWidget(info)

        chain_box = QGroupBox("Select polymer chains to load")
        chain_layout = QVBoxLayout(chain_box)
        self.chain_list = QListWidget()
        for ch in inspection.chains:
            item = QListWidgetItem(
                f"Chain {ch.chain_id}  ({ch.residue_count} residues: {ch.start_seq}..{ch.end_seq})"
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
        self.resize(440, 240)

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

        self.chk_autosave = QCheckBox("Enable periodic project autosave")
        self.chk_autosave.setChecked(prefs.autosave_enabled)
        form.addRow(self.chk_autosave)

        self.spin_autosave_min = QSpinBox()
        self.spin_autosave_min.setRange(1, 60)
        self.spin_autosave_min.setSuffix(" min")
        self.spin_autosave_min.setValue(max(1, int(prefs.autosave_interval_minutes)))
        form.addRow("Autosave interval:", self.spin_autosave_min)

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def apply_to(self, prefs: Preferences) -> None:
        prefs.auto_superpose_on_load = self.chk_auto_sup.isChecked()
        prefs.always_show_chain_dialog = self.chk_chain_dlg.isChecked()
        prefs.default_display = str(self.combo_default_disp.currentData())
        prefs.lasso_visibility_threshold = self.spin_lasso_thresh.value() / 100.0
        prefs.autosave_enabled = self.chk_autosave.isChecked()
        prefs.autosave_interval_minutes = self.spin_autosave_min.value()
