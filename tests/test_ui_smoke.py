"""Offscreen Qt UI smoke tests verifying window creation, mode keys, and color sync."""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QKeyEvent
from PySide6.QtWidgets import QApplication

from prometeus.core.commands import AddStructuresCommand, ColorResiduesCommand, VisibilityCommand
from prometeus.core.constants import QUICK_COLORS_1_TO_9
from prometeus.core.io.structure_io import load_structures_from_file
from prometeus.core.project import InteractionMode, ProjectState
from prometeus.render.geometry import (
    build_scene_line_vertices,
    build_structure_line_vertices,
    collect_visible_pick_atoms,
)
from prometeus.ui.main_window import MainWindow


def test_ui_windows_and_color_sync_smoke(sample_pdb_file: Path) -> None:
    app = QApplication.instance() or QApplication([])

    proj = ProjectState()
    win = MainWindow(proj)
    structs = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=True)
    proj.execute(AddStructuresCommand(structs), topic="all")

    assert win.control_panel.struct_table.rowCount() == 1
    assert win.control_panel.res_table.rowCount() == len(structs[0].protein_residue_indices)
    assert win.control_panel.lig_table.rowCount() == len(structs[0].ligand_residue_indices)

    swatch_before = win.control_panel.res_table.item(0, 6)

    # Enter COLOR mode, press '2' -> active color becomes QUICK_COLORS_1_TO_9[1]
    proj.mode = InteractionMode.COLOR
    ev2 = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_2, Qt.NoModifier, "2")
    assert win._handle_global_key(ev2) is True
    assert proj.active_color == QUICK_COLORS_1_TO_9[1]

    # Color residue 0 and verify SequenceWindow and ControlPanel reflect it in-place
    proj.execute(ColorResiduesCommand([(structs[0].id, 0)], proj.active_color), topic="color")
    swatch_after = win.control_panel.res_table.item(0, 6)
    assert swatch_before is swatch_after
    assert structs[0].residue_states[0].color == QUICK_COLORS_1_TO_9[1]
    assert swatch_after.background().color().getRgb()[:3] == QUICK_COLORS_1_TO_9[1]

    # Press '0' in COLOR mode -> resets active_color to None (element coloring)
    ev0 = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_0, Qt.NoModifier, "0")
    assert win._handle_global_key(ev0) is True
    assert proj.active_color is None

    # Escape returns to NAVIGATE mode
    ev_esc = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_Escape, Qt.NoModifier)
    assert win._handle_global_key(ev_esc) is True
    assert proj.mode == InteractionMode.NAVIGATE

    # SequenceWindow paint smoke check
    win.sequence_win.resize(640, 320)
    win.sequence_win.refresh()
    win.sequence_win.canvas.viewport().repaint()

    win.close()
    app.processEvents()


def test_structure_line_vertices_color_update(sample_pdb_file: Path) -> None:
    proj = ProjectState()
    structs = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)
    proj.execute(AddStructuresCommand(structs), topic="all")
    st = proj.structures[0]

    v_before = build_structure_line_vertices(st)
    s_before = build_scene_line_vertices(proj)
    assert v_before.shape == s_before.shape
    assert len(v_before) == len(st.ca_bonds) * 4

    col = (255, 70, 70)
    proj.execute(ColorResiduesCommand([(st.id, 0)], col), topic="color")
    v_after = build_structure_line_vertices(st)
    s_after = build_scene_line_vertices(proj)
    assert v_after.shape == v_before.shape
    assert s_after.shape == v_after.shape
    # First half-bond of residue 0 should now carry the new RGB color
    expected_rgb = np.array([col[0] / 255.0, col[1] / 255.0, col[2] / 255.0], dtype=np.float32)
    assert np.allclose(v_after[0, 3:6], expected_rgb, atol=1e-5)
    assert np.allclose(v_after[1, 3:6], expected_rgb, atol=1e-5)
    # Second half-bond belongs to residue 1 (still default white)
    assert np.allclose(v_after[2, 3:6], [1.0, 1.0, 1.0], atol=1e-5)


def test_inplace_display_refresh_and_vectorized_bonds(sample_pdb_file: Path) -> None:
    app = QApplication.instance() or QApplication([])

    proj = ProjectState()
    win = MainWindow(proj)
    structs = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=True)
    proj.execute(AddStructuresCommand(structs), topic="all")
    st = proj.structures[0]

    bb_item_before = win.control_panel.res_table.item(0, 4)
    sc_item_before = win.control_panel.res_table.item(0, 5)

    # Toggle backbone and sidechain on all protein residues -> in-place checkbox update
    targets = [(st.id, r_i) for r_i in st.protein_residue_indices]
    proj.execute(VisibilityCommand(targets, "backbone", True), topic="display")
    proj.execute(VisibilityCommand(targets, "sidechain", True), topic="display")

    bb_item_after = win.control_panel.res_table.item(0, 4)
    sc_item_after = win.control_panel.res_table.item(0, 5)
    assert bb_item_before is bb_item_after
    assert sc_item_before is sc_item_after
    assert bb_item_after.checkState() == Qt.Checked
    assert sc_item_after.checkState() == Qt.Checked

    verts = build_structure_line_vertices(st)
    assert len(verts) > len(st.ca_bonds) * 4

    coords, meta = collect_visible_pick_atoms(proj)
    assert len(coords) == len(st.atoms)
    assert len(meta) == len(st.atoms)

    win.close()
    app.processEvents()


def test_sequence_superpose_click_and_active_ref_load(tmp_path: Path) -> None:
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])

    p1 = tmp_path / "ref1.pdb"
    p2 = tmp_path / "ref2.pdb"
    p3 = tmp_path / "mob3.pdb"
    p1.write_text(build_synthetic_pdb_text(num_res_chain_a=14, include_ligand=False, include_water=False), encoding="utf-8")
    p2.write_text(
        build_synthetic_pdb_text(
            num_res_chain_a=14,
            include_ligand=False,
            include_water=False,
            trans=np.array([10.0, 4.0, -2.0]),
        ),
        encoding="utf-8",
    )
    p3.write_text(
        build_synthetic_pdb_text(
            num_res_chain_a=14,
            include_ligand=False,
            include_water=False,
            trans=np.array([-6.0, 12.0, 5.0]),
        ),
        encoding="utf-8",
    )

    proj = ProjectState()
    win = MainWindow(proj)
    win.load_paths([p1, p2])
    assert len(proj.structures) == 2
    s1, s2 = proj.structures[0], proj.structures[1]

    # Sequence click in Superpose mode picks Green and Orange structures
    proj.mode = InteractionMode.SUPERPOSE
    win._on_sequence_superpose_click(s1.id)
    assert proj.superpose.struct1_id == s1.id
    win._on_sequence_superpose_click(s2.id)
    assert proj.superpose.struct2_id == s2.id
    win._exit_to_navigate()

    # Select s2 as active reference, enable auto_superpose_on_load, and load p3 -> aligns onto s2!
    proj.active_structure_id = s2.id
    proj.preferences.auto_superpose_on_load = True
    win.load_paths([p3])
    s3 = proj.structures[2]

    ca2, _, _ = s2.protein_ca_world_coords()
    ca3, _, _ = s3.protein_ca_world_coords()
    assert np.max(np.abs(ca3 - ca2)) < 0.05

    win.close()
    app.processEvents()


def test_global_ctrl_s_and_autosave(sample_pdb_file: Path, tmp_path: Path) -> None:
    app = QApplication.instance() or QApplication([])

    proj = ProjectState()
    win = MainWindow(proj)
    assert win.perform_autosave() is None  # No structures loaded yet

    structs = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)
    proj.execute(AddStructuresCommand(structs), topic="all")
    target_proj = tmp_path / "work.prometeus"
    win.current_project_path = target_proj

    # Global Ctrl+S saves directly to current_project_path and clears dirty flag
    ev_save = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_S, Qt.ControlModifier, "s")
    assert win._handle_global_key(ev_save) is True
    assert target_proj.exists()
    assert win.perform_autosave() is None  # Clean right after manual save

    # Mutate project -> perform_autosave writes companion .autosave.prometeus
    proj.execute(ColorResiduesCommand([(structs[0].id, 0)], (255, 70, 70)), topic="color")
    auto_file = win.perform_autosave()
    assert auto_file is not None
    assert auto_file.name == "work.autosave.prometeus"
    assert auto_file.exists()
    assert win.perform_autosave() is None  # Clean again until next edit

    win.close()
    app.processEvents()


def test_popup_single_instance_esc_and_slow_lasso_points() -> None:
    from PySide6.QtCore import QEvent, QPointF
    from PySide6.QtGui import QMouseEvent

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    win.show()
    win.activateWindow()
    app.processEvents()

    # First 'd' opens one popup; auto-repeated 'd' events must not spawn extra popups
    ev_d = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_D, Qt.NoModifier, "d", False, 1)
    assert win._handle_global_key(ev_d) is True
    first_popup = win._active_popup
    assert first_popup is not None

    ev_d_rep = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_D, Qt.NoModifier, "d", True, 1)
    assert win._handle_global_key(ev_d_rep) is True
    assert win._active_popup is first_popup

    # Esc inside popup closes it and returns to NAVIGATE
    ev_esc = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_Escape, Qt.NoModifier)
    first_popup.keyPressEvent(ev_esc)
    app.processEvents()
    assert proj.mode == InteractionMode.NAVIGATE

    # Slow 1px-per-event mouse moves during lasso must still accumulate trail points
    canvas = win.canvas
    canvas.resize(400, 300)
    press = QMouseEvent(QEvent.MouseButtonPress, QPointF(50, 50), QPointF(50, 50), Qt.LeftButton, Qt.LeftButton, Qt.NoModifier)
    canvas.mousePressEvent(press)
    for step in range(1, 25):
        pt = QPointF(50 + step, 50)
        mv = QMouseEvent(QEvent.MouseMove, pt, pt, Qt.NoButton, Qt.LeftButton, Qt.NoModifier)
        canvas.mouseMoveEvent(mv)
    assert len(canvas._lasso_points) >= 6

    win.close()
    app.processEvents()
