"""Tests for 0.1.4 features: Delete/ShowOnly/All-BB-SC, 2-struct superpose isolation, SS coloring, ortho/slab/wheel/zoom, HUD/status."""

from __future__ import annotations

import math
import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
from PySide6.QtCore import QEvent, QPoint, QPointF, Qt
from PySide6.QtGui import QColor, QKeyEvent, QMouseEvent, QWheelEvent
from PySide6.QtWidgets import QApplication, QColorDialog

from prometeus import __version__
from prometeus.core.bond_topology import infer_distance_bonds
from prometeus.core.commands import AddStructuresCommand, DeleteResiduesCommand
from prometeus.core.io.project_io import load_project, save_project
from prometeus.core.io.structure_io import (
    inspect_structure_file,
    load_structures_from_bytes,
    load_structures_from_file,
    load_structures_from_inspection,
)
from prometeus.core.project import InteractionMode, Preferences, ProjectState
from prometeus.render.camera import Camera
from prometeus.render.geometry import (
    build_scene_line_vertices,
    build_structure_line_vertices,
    collect_visible_pick_atoms,
)
from prometeus.ui.dialogs import PreferencesDialog
from prometeus.ui.main_window import MainWindow


def test_delete_selected_residues_alignment_project_roundtrip_and_undo(
    sample_pdb_file: Path, tmp_path: Path
) -> None:
    proj = ProjectState()
    s1 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=True)[0]
    s2 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
    s2.name = "Copy2"
    proj.execute(AddStructuresCommand([s1, s2]), topic="all")

    orig_prot_n = len(s1.protein_residue_indices)
    orig_res_n = len(s1.residues)
    # Select residues 1 and 2 of s1 for deletion (plus ligand residue if present)
    del_targets = [(s1.id, 1), (s1.id, 2)]
    proj.selected_residues = set(del_targets)

    cmd = DeleteResiduesCommand(del_targets)
    proj.execute(cmd, topic="all")
    assert cmd.deleted_residue_count == 2
    assert len(proj.selected_residues) == 0

    s1_pruned = proj.structure_by_id(s1.id)
    assert s1_pruned is not None
    assert len(s1_pruned.residues) == orig_res_n - 2
    assert len(s1_pruned.protein_residue_indices) == orig_prot_n - 2
    proj.alignment.validate_invariants({s.id: s for s in proj.structures})

    # Deleted positions must become gaps while later aligned columns remain aligned
    r1 = proj.alignment.rows[0]
    r2 = proj.alignment.rows[1]
    assert r1.cells[1] is None and r1.cells[2] is None
    assert r1.cells[3] == 1 and r2.cells[3] == 3

    # Save and reload .prometeus -> deleted residues must NOT come back
    saved_path = tmp_path / "pruned.prometeus"
    save_project(proj, saved_path)
    reloaded = load_project(saved_path)
    s1_rel = reloaded.structure_by_id(s1.id)
    assert s1_rel is not None
    assert len(s1_rel.protein_residue_indices) == orig_prot_n - 2
    reloaded.alignment.validate_invariants({s.id: s for s in reloaded.structures})

    # Undo restores original residues cleanly
    proj.undo()
    s1_restored = proj.structure_by_id(s1.id)
    assert s1_restored is not None
    assert len(s1_restored.protein_residue_indices) == orig_prot_n
    proj.alignment.validate_invariants({s.id: s for s in proj.structures})

    # Selecting ALL residues of s2 removes the entire structure on Del
    all_s2 = [(s2.id, r.index) for r in s2.residues]
    proj.execute(DeleteResiduesCommand(all_s2), topic="all")
    assert proj.structure_by_id(s2.id) is None
    assert len(proj.structures) == 1


def test_superpose_isolates_selected_pair_until_exit(tmp_path: Path) -> None:
    from tests.conftest import build_synthetic_pdb_text

    p1 = tmp_path / "a.pdb"
    p2 = tmp_path / "b.pdb"
    p3 = tmp_path / "c.pdb"
    p1.write_text(build_synthetic_pdb_text(num_res_chain_a=6, include_ligand=False, include_water=False), encoding="utf-8")
    p2.write_text(
        build_synthetic_pdb_text(num_res_chain_a=6, include_ligand=False, include_water=False, trans=np.array([15.0, 0.0, 0.0])),
        encoding="utf-8",
    )
    p3.write_text(
        build_synthetic_pdb_text(num_res_chain_a=6, include_ligand=False, include_water=False, trans=np.array([0.0, 25.0, 0.0])),
        encoding="utf-8",
    )

    proj = ProjectState()
    s1 = load_structures_from_file(p1, include_ligands=False)[0]
    s2 = load_structures_from_file(p2, include_ligands=False)[0]
    s3 = load_structures_from_file(p3, include_ligands=False)[0]
    proj.execute(AddStructuresCommand([s1, s2, s3]), topic="all")

    # Initially all 3 structures are rendered and pickable
    assert all(proj.is_structure_rendered(s) for s in proj.structures)
    full_verts = build_scene_line_vertices(proj)
    _, full_meta = collect_visible_pick_atoms(proj)
    assert s3.id in {m[0] for m in full_meta}

    # Enter Superpose mode and pick s1 + s2 -> s3 is cleanly hidden
    proj.mode = InteractionMode.SUPERPOSE
    proj.superpose.struct1_id = s1.id
    proj.superpose.struct2_id = s2.id
    assert proj.is_structure_rendered(s1) is True
    assert proj.is_structure_rendered(s2) is True
    assert proj.is_structure_rendered(s3) is False

    iso_verts = build_scene_line_vertices(proj)
    assert len(iso_verts) < len(full_verts)
    _, iso_meta = collect_visible_pick_atoms(proj)
    assert {m[0] for m in iso_meta} == {s1.id, s2.id}

    # Exiting superpose restores all 3 structures
    proj.mode = InteractionMode.NAVIGATE
    proj.superpose.reset()
    assert proj.is_structure_rendered(s3) is True


def test_show_only_and_all_bb_sc_controls(sample_pdb_file: Path) -> None:
    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    s1 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
    s2 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
    s3 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
    proj.execute(AddStructuresCommand([s1, s2, s3]), topic="all")
    proj.active_structure_id = s2.id

    # Show Only * hides s1 and s3, keeps s2 visible, and is undoable
    win.control_panel.show_only_active()
    assert s1.visible is False
    assert s2.visible is True
    assert s3.visible is False

    proj.undo()
    assert s1.visible is True and s2.visible is True and s3.visible is True

    # Show All BB / Hide All SC
    win.control_panel.set_all_aspect("backbone", True)
    assert all(rs.show_backbone for st in proj.structures for rs in st.residue_states)
    win.control_panel.set_all_aspect("sidechain", True)
    assert all(rs.show_sidechain for st in proj.structures for rs in st.residue_states)
    win.control_panel.set_all_aspect("backbone", False)
    assert not any(rs.show_backbone for st in proj.structures for rs in st.residue_states)

    win.close()
    app.processEvents()


def test_sequence_ctrl_column_and_shift_range_coloring(sample_pdb_file: Path) -> None:
    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    s1 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
    s2 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
    proj.execute(AddStructuresCommand([s1, s2]), topic="all")
    proj.mode = InteractionMode.COLOR
    col_red = (255, 70, 70)
    col_blue = (70, 150, 255)
    proj.active_color = col_red

    sc = win.sequence_win.canvas
    sc.resize(700, 300)
    m = sc._compute_metrics()

    # Ctrl+LMB at col 2 colors column 2 in BOTH sequences
    pos_c2 = QPointF(m.seq_x0 + 2.5 * m.char_w, 8 + 0.5 * m.line_h)
    ev_ctrl = QMouseEvent(QEvent.MouseButtonPress, pos_c2, pos_c2, Qt.LeftButton, Qt.LeftButton, Qt.ControlModifier)
    sc.mousePressEvent(ev_ctrl)
    assert s1.residue_states[s1.protein_residue_indices[2]].color == col_red
    assert s2.residue_states[s2.protein_residue_indices[2]].color == col_red
    assert s1.residue_states[s1.protein_residue_indices[5]].color is None

    # Switch active color and Shift+LMB at col 5 -> colors columns 2..5 in BOTH sequences
    proj.active_color = col_blue
    pos_c5 = QPointF(m.seq_x0 + 5.5 * m.char_w, 8 + 0.5 * m.line_h)
    ev_shift = QMouseEvent(QEvent.MouseButtonPress, pos_c5, pos_c5, Qt.LeftButton, Qt.LeftButton, Qt.ShiftModifier)
    sc.mousePressEvent(ev_shift)
    for c in range(2, 6):
        assert s1.residue_states[s1.protein_residue_indices[c]].color == col_blue
        assert s2.residue_states[s2.protein_residue_indices[c]].color == col_blue

    win.close()
    app.processEvents()


def _nerf_next(a: np.ndarray, b: np.ndarray, c: np.ndarray, bond_len: float, bond_ang_deg: float, torsion_deg: float) -> np.ndarray:
    """Place atom D given A, B, C using standard NeRF internal-coordinate kinematics."""
    bc = c - b
    bc /= np.linalg.norm(bc)
    ab = b - a
    n = np.cross(ab, bc)
    n /= np.linalg.norm(n)
    m = np.cross(n, bc)
    theta = math.radians(180.0 - bond_ang_deg)
    phi = math.radians(torsion_deg)
    d = bond_len * (
        math.cos(theta) * bc
        + math.sin(theta) * math.cos(phi) * m
        + math.sin(theta) * math.sin(phi) * n
    )
    return c + d


def test_secondary_structure_autodetect_and_color_scheme_switch(tmp_path: Path) -> None:
    # Build an idealized alpha-helix (phi=-57°, psi=-47°, omega=180°) WITHOUT any HELIX/SHEET records
    n_prev = np.array([0.0, 0.0, 0.0])
    ca_prev = np.array([1.458, 0.0, 0.0])
    c_prev = _nerf_next(np.array([-0.5, 1.0, 0.0]), n_prev, ca_prev, 1.525, 111.2, -57.0)

    atoms: list[tuple[str, str, int, np.ndarray]] = []
    o0 = _nerf_next(n_prev, ca_prev, c_prev, 1.231, 120.8, 133.0)
    atoms.extend([("N", "N", 1, n_prev), ("CA", "C", 1, ca_prev), ("C", "C", 1, c_prev), ("O", "O", 1, o0)])

    for r in range(2, 15):
        n_cur = _nerf_next(n_prev, ca_prev, c_prev, 1.329, 116.2, -47.0)
        ca_cur = _nerf_next(ca_prev, c_prev, n_cur, 1.458, 121.7, 180.0)
        c_cur = _nerf_next(c_prev, n_cur, ca_cur, 1.525, 111.2, -57.0)
        o_cur = _nerf_next(n_cur, ca_cur, c_cur, 1.231, 120.8, 133.0)
        atoms.extend([("N", "N", r, n_cur), ("CA", "C", r, ca_cur), ("C", "C", r, c_cur), ("O", "O", r, o_cur)])
        n_prev, ca_prev, c_prev = n_cur, ca_cur, c_cur

    lines = [
        f"ATOM  {serial:5d}  {aname:<3s} ALA A{r:4d}    "
        f"{pos[0]:8.3f}{pos[1]:8.3f}{pos[2]:8.3f}  1.00 20.00          {el:>2s}"
        for serial, (aname, el, r, pos) in enumerate(atoms, start=1)
    ]
    lines.append("END\n")
    raw = "\n".join(lines).encode("utf-8")

    st = load_structures_from_bytes(raw, "ideal_helix.pdb", include_ligands=False)[0]
    ss_chars = [st.residues[i].sec_struct for i in st.protein_residue_indices]
    assert "H" in ss_chars

    # User color scheme vs Secondary Structure scheme leaves user color intact
    st.residue_states[0].color = (0, 225, 225)
    helix_rgb = (255, 20, 40)
    strand_rgb = (255, 230, 30)
    coil_rgb = (180, 180, 180)
    verts_ss = build_structure_line_vertices(
        st,
        color_scheme="secondary_structure",
        ss_colors=(helix_rgb, strand_rgb, coil_rgb),
    )
    expected_helix_f = np.array([c / 255.0 for c in helix_rgb], dtype=np.float32)
    assert np.any(np.all(np.isclose(verts_ss[:, 3:6], expected_helix_f, atol=1e-4), axis=1))
    assert st.residue_states[0].color == (0, 225, 225)

    # Preferences dialog persists SS colors, line_width, and antialiasing
    app = QApplication.instance() or QApplication([])
    prefs = Preferences()
    dlg = PreferencesDialog(prefs)
    try:
        dlg._helix_rgb = (10, 200, 30)
        dlg.spin_line_width.setValue(3.5)
        dlg.chk_antialias.setChecked(False)
        dlg.apply_to(prefs)
        assert prefs.ss_helix_color == (10, 200, 30)
        assert prefs.line_width == 3.5
        assert prefs.antialiasing is False
    finally:
        dlg.close()


def test_camera_ortho_slab_wheel_chord_zoom_and_hud_status(sample_pdb_file: Path) -> None:
    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        st = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
        proj.execute(AddStructuresCommand([st]), topic="all")
        win.show()
        win.canvas.resize(500, 400)
        app.processEvents()

        cam = win.canvas.camera
        cam.fit_points(st.world_coords())
        cam.slab_offset = 12.0

        # Orthographic projection preserves screen-Y spread regardless of Z depth
        cam.orthographic = True
        p_ortho = cam.projection_matrix(1.25)
        assert p_ortho[3, 2] == 0.0 and p_ortho[3, 3] == 1.0
        two_pts = np.array([[0.0, 5.0, 0.0], [0.0, 5.0, -20.0]], dtype=np.float64)
        cam.pivot = np.zeros(3)
        cam.rotation = np.eye(3)
        proj_2d, _, _ = cam.project_points(two_pts, 500, 400)
        assert abs(proj_2d[0, 1] - proj_2d[1, 1]) < 1e-6

        # Wheel up (delta > 0) widens slab (inverted vs old), Ctrl+Wheel shifts slab_offset
        slab_before = cam.slab_half
        ev_wheel = QWheelEvent(QPointF(200, 200), QPointF(200, 200), QPoint(0, 0), QPoint(0, 120), Qt.NoButton, Qt.NoModifier, Qt.NoScrollPhase, False)
        win.canvas.wheelEvent(ev_wheel)
        assert cam.slab_half > slab_before

        off_before = cam.slab_offset
        ev_ctrl_wheel = QWheelEvent(QPointF(200, 200), QPointF(200, 200), QPoint(0, 0), QPoint(0, 120), Qt.NoButton, Qt.ControlModifier, Qt.NoScrollPhase, False)
        win.canvas.wheelEvent(ev_ctrl_wheel)
        assert cam.slab_offset > off_before

        # LMB + RMB + drag down (dy > 0) performs zoom-in and cancels lasso
        dist_before = cam.distance
        press_l = QMouseEvent(QEvent.MouseButtonPress, QPointF(200, 200), QPointF(200, 200), Qt.LeftButton, Qt.LeftButton, Qt.NoModifier)
        win.canvas.mousePressEvent(press_l)
        press_r = QMouseEvent(QEvent.MouseButtonPress, QPointF(200, 200), QPointF(200, 200), Qt.RightButton, Qt.LeftButton | Qt.RightButton, Qt.NoModifier)
        win.canvas.mousePressEvent(press_r)
        move_lr = QMouseEvent(QEvent.MouseMove, QPointF(200, 260), QPointF(200, 260), Qt.NoButton, Qt.LeftButton | Qt.RightButton, Qt.NoModifier)
        win.canvas.mouseMoveEvent(move_lr)
        assert cam.distance < dist_before
        assert win.canvas._is_lassoing is False

        # Green top-left HUD & bottom status bar version + hover labels
        assert "#4ade80" in win.canvas._hud_label.styleSheet()
        assert win.canvas._hud_label.isVisible()
        assert __version__ in win._lbl_version.text()

        hover_str = win.canvas._format_hover_info((st.id, 0, st.residues[0].ca_atom_index))
        assert st.name in hover_str and f"({st.residues[0].one_letter})" in hover_str and "CA" in hover_str
        win._on_hover_info_changed(hover_str)
        assert win._lbl_hover_info.text() == hover_str

        # Global Del key deletes selected residues
        proj.selected_residues = {(st.id, 0)}
        ev_del = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_Delete, Qt.NoModifier)
        assert win._handle_global_key(ev_del) is True
        assert len(proj.selected_residues) == 0
    finally:
        win.close()
        app.processEvents()


def test_single_parse_inspection_and_vectorized_bonds(sample_pdb_file: Path) -> None:
    insp = inspect_structure_file(sample_pdb_file)
    assert insp.raw_bytes is not None and insp._gemmi_structure is not None
    loaded = load_structures_from_inspection(insp, selected_chains=["A"], include_ligands=True)
    assert len(loaded) == 1 and len(loaded[0].protein_residue_indices) == 8

    # Vectorized bond inference produces expected covalent bonds for benzene-like 6-ring
    ang = np.linspace(0, 2 * np.pi, 6, endpoint=False)
    coords = np.column_stack([1.39 * np.cos(ang), 1.39 * np.sin(ang), np.zeros(6)])
    bonds = infer_distance_bonds(list(range(6)), ["C"] * 6, coords)
    assert len(bonds) == 6


def test_control_panel_col_header_colors_selection_and_whole_protein(
    sample_pdb_file: Path, monkeypatch
) -> None:
    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        st1 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
        st2 = load_structures_from_file(sample_pdb_file, selected_chains=["B"], include_ligands=False)[0]
        proj.execute(AddStructuresCommand([st1, st2]), topic="all")
        proj.active_structure_id = st1.id
        win.control_panel.refresh()

        monkeypatch.setattr(QColorDialog, "getColor", staticmethod(lambda *a, **kw: QColor(12, 234, 56)))

        # 1) With residue selection present: clicking res_table 'Col' header colors ONLY selected residues
        sel_r = st1.protein_residue_indices[1]
        other_r = st1.protein_residue_indices[0]
        proj.selected_residues = {(st1.id, sel_r)}
        win.control_panel._on_res_header_clicked(6)
        assert st1.residue_states[sel_r].color == (12, 234, 56)
        assert st1.residue_states[other_r].color is None

        proj.undo()
        assert st1.residue_states[sel_r].color is None

        # 2) With NO residue selection: clicking res_table 'Col' header colors ALL residues of active protein
        proj.selected_residues.clear()
        win.control_panel._on_res_header_clicked(6)
        assert all(st1.residue_states[r_i].color == (12, 234, 56) for r_i in st1.protein_residue_indices)
        assert all(st2.residue_states[r_i].color is None for r_i in st2.protein_residue_indices)
        swatch_item = win.control_panel.struct_table.item(0, 6)
        assert swatch_item is not None
        assert swatch_item.data(Qt.UserRole + 1) == ((12, 234, 56), "")

        # 3) Whole structure coloring & reset API
        assert win.control_panel.color_structure(st2.id, (200, 10, 20), prompt=False) is True
        assert all(st2.residue_states[r_i].color == (200, 10, 20) for r_i in st2.protein_residue_indices)
        assert win.control_panel.color_structure(st2.id, None, prompt=False) is True
        assert all(st2.residue_states[r_i].color is None for r_i in st2.protein_residue_indices)
    finally:
        win.close()
        app.processEvents()


def test_splash_screen_asset_and_widget() -> None:
    from prometeus.ui.splash import PrometeusSplashScreen, load_clean_splash_pixmap, splash_image_path

    app = QApplication.instance() or QApplication([])
    assert splash_image_path().is_file()
    full_pix = load_clean_splash_pixmap(include_footer_strip=True)
    banner_pix = load_clean_splash_pixmap(target_width=480, include_footer_strip=False)
    assert not full_pix.isNull()
    assert not banner_pix.isNull()
    assert banner_pix.width() == 480
    assert banner_pix.height() < full_pix.height()

    sp = PrometeusSplashScreen()
    try:
        sp.set_progress(0.5, "Testing...")
        assert abs(sp._progress - 0.5) < 1e-6
    finally:
        sp.close()
        app.processEvents()
