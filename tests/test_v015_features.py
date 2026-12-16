"""Tests for v0.1.5 features: defaults/UI polish, Mark ('m') + Fit by Selection, Full-Length SW, Figure ('f') DOCX, SPDBV import."""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from docx import Document
from docx.enum.text import WD_COLOR_INDEX
import numpy as np
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QColor, QKeyEvent, QMouseEvent
from PySide6.QtWidgets import QApplication

from prometeus.core.commands import AddStructuresCommand
from prometeus.core.constants import MARK_COLOR_TEAL, PALETTE_5X5, QUICK_COLORS_1_TO_9
from prometeus.core.full_length import match_full_length_sequences, parse_fasta_file, smith_waterman_align
from prometeus.core.io.docx_export import DocxExportOptions, export_alignment_docx
from prometeus.core.io.project_io import load_project, save_project
from prometeus.core.io.spdbv_io import import_spdbv_project
from prometeus.core.io.structure_io import load_structures_from_bytes, load_structures_from_file
from prometeus.core.project import InteractionMode, Preferences, ProjectState
from prometeus.render.geometry import build_scene_line_vertices
from prometeus.ui.main_window import MainWindow


def test_v015_defaults_statusbar_and_ss_user_button(sample_pdb_file: Path) -> None:
    prefs = Preferences()
    assert prefs.line_width == 2.0
    assert prefs.orthographic is True

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        assert win.canvas.camera.orthographic is True
        # Line width / Ortho / AA widgets removed from top toolbar
        assert not hasattr(win, "btn_ortho")
        assert not hasattr(win, "spin_line_width")
        assert not hasattr(win, "btn_aa")

        # Status bar labels use crisp black text
        assert "#111111" in win._lbl_hover_info.styleSheet()
        assert "#111111" in win._lbl_cam_info.styleSheet()
        assert "#111111" in win._lbl_version.styleSheet()

        # SS Color <-> User Color button label toggles cleanly
        assert win.btn_ss_color.text() == "SS Color"
        win.btn_ss_color.click()
        assert proj.preferences.color_scheme == "secondary_structure"
        assert win.btn_ss_color.text() == "User Color"
        win.btn_ss_color.click()
        assert proj.preferences.color_scheme == "user"
        assert win.btn_ss_color.text() == "SS Color"

        # SPDBV import disabled once a structure is loaded
        assert win.act_import_spdbv.isEnabled() is True
        st = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
        proj.execute(AddStructuresCommand([st]), topic="all")
        assert win.act_import_spdbv.isEnabled() is False
        win.new_project()
        assert len(proj.structures) == 0
        assert win.act_import_spdbv.isEnabled() is True
    finally:
        win.close()
        app.processEvents()


def test_mark_mode_sync_teal_blue_and_fit_by_selection(tmp_path: Path) -> None:
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    p1 = tmp_path / "ref.pdb"
    p2 = tmp_path / "mob.pdb"
    p1.write_text(build_synthetic_pdb_text(num_res_chain_a=10, include_ligand=False, include_water=False), encoding="utf-8")

    # Mobile rotated + translated
    ang = 0.6
    rot = np.array([[np.cos(ang), -np.sin(ang), 0.0], [np.sin(ang), np.cos(ang), 0.0], [0.0, 0.0, 1.0]])
    p2.write_text(
        build_synthetic_pdb_text(
            num_res_chain_a=10,
            include_ligand=False,
            include_water=False,
            rot=rot,
            trans=np.array([15.0, -8.0, 4.0]),
        ),
        encoding="utf-8",
    )

    proj = ProjectState()
    win = MainWindow(proj)
    try:
        s1 = load_structures_from_file(p1, include_ligands=False)[0]
        s2 = load_structures_from_file(p2, include_ligands=False)[0]
        proj.execute(AddStructuresCommand([s1, s2]), topic="all")

        # Enter Mark mode via 'm' shortcut
        ev_m = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_M, Qt.NoModifier, "m")
        assert win._handle_global_key(ev_m) is True
        assert proj.mode == InteractionMode.MARK

        # Click second sequence name in SequenceCanvasWidget -> sets * active reference to s2
        sc = win.sequence_win.canvas
        sc.resize(800, 320)
        m = sc._compute_metrics()
        pos_name2 = QPointF(20.0, 8 + 1.5 * m.line_h)
        sc.mousePressEvent(QMouseEvent(QEvent.MouseButtonPress, pos_name2, pos_name2, Qt.LeftButton, Qt.LeftButton, Qt.NoModifier))
        assert proj.active_structure_id == s2.id

        # Drag rectangular block across both sequences cols 1..4 in Sequence Window
        p_start = QPointF(m.seq_x0 + 1.5 * m.char_w, 8 + 0.5 * m.line_h)
        p_end = QPointF(m.seq_x0 + 4.5 * m.char_w, 8 + 1.5 * m.line_h)
        sc.mousePressEvent(QMouseEvent(QEvent.MouseButtonPress, p_start, p_start, Qt.LeftButton, Qt.LeftButton, Qt.NoModifier))
        sc.mouseMoveEvent(QMouseEvent(QEvent.MouseMove, p_end, p_end, Qt.NoButton, Qt.LeftButton, Qt.NoModifier))
        sc.mouseReleaseEvent(QMouseEvent(QEvent.MouseButtonRelease, p_end, p_end, Qt.LeftButton, Qt.NoButton, Qt.NoModifier))
        assert len(proj.selected_residues) == 8

        # Ctrl-additive mark in Control Panel (col 2, row 6..7) turns Group background blue and renders TEAL in 3D
        win.control_panel._mark_base_selection = set(proj.selected_residues)
        win.control_panel._apply_res_mark_range(6, 7)
        assert (s2.id, 6) in proj.selected_residues
        assert (s2.id, 7) in proj.selected_residues
        grp_item = win.control_panel.res_table.item(6, 2)
        assert grp_item is not None and grp_item.background().color() == QColor(37, 99, 235)

        verts = build_scene_line_vertices(proj)
        teal_f = np.array([c / 255.0 for c in MARK_COLOR_TEAL], dtype=np.float32)
        assert np.any(np.all(np.isclose(verts[:, 3:6], teal_f, atol=1e-4), axis=1))

        # Fit by Selection aligns s1 onto active ref s2 via marked residues (and supports undo!)
        proj.selected_residues = {(s1.id, i) for i in range(1, 5)} | {(s2.id, i) for i in range(1, 5)}
        win.fit_by_selection()
        ca1, _, _ = s1.protein_ca_world_coords()
        ca2, _, _ = s2.protein_ca_world_coords()
        assert np.max(np.abs(ca1 - ca2)) < 0.05

        proj.undo()
        ca1_undo, _, _ = s1.protein_ca_world_coords()
        assert np.max(np.abs(ca1_undo - ca2)) > 5.0
    finally:
        win.close()
        app.processEvents()


def test_full_length_smith_waterman_figure_blocks_and_docx_export(sample_pdb_file: Path, tmp_path: Path) -> None:
    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        s1 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
        s2 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], include_ligands=False)[0]
        s2.name = "Target2"
        proj.execute(AddStructuresCommand([s1, s2]), topic="all")
        # s1 seq is "AFDKAFDK". Construct full-length sequences:
        # s1 with 10 N-term + 6 C-term flanking residues (exact substring)
        # s2 with an inserted missing loop ("GGGGGG") in the middle + unmatched extra sequence
        fl1 = "MMMMMMMMMM" + "AFDKAFDK" + "TTTTTT"
        fl2 = "AAAAA" + "AFDK" + "GGGGGG" + "AFDK" + "VVV"
        fasta_path = tmp_path / "full.fasta"
        fasta_path.write_text(
            f">Prot1 full\n{fl1}\n>Prot2 loop\n{fl2}\n>Unrelated_Seq\nWWWWWWWWWWWWWWWWWWWW\n",
            encoding="utf-8",
        )

        records = parse_fasta_file(fasta_path)
        report = match_full_length_sequences(proj.structures, records)
        assert len(report.matched) == 2
        assert "Unrelated_Seq" in report.unmatched_fasta
        assert s1.full_length_sequence == fl1
        assert s1.full_length_map == list(range(10, 18))
        # Verify SW bridged missing loop for s2
        assert s2.full_length_sequence == fl2
        assert s2.full_length_map is not None
        assert s2.full_length_map[0] == 5 and s2.full_length_map[4] == 15

        # Enter Figure mode ('f') and mark two column blocks [1..3] and [5..7]
        ev_f = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_F, Qt.NoModifier, "f")
        assert win._handle_global_key(ev_f) is True
        assert proj.mode == InteractionMode.FIGURE
        proj.alignment.set_figure_columns(range(1, 4), True)
        proj.alignment.set_figure_columns(range(5, 8), True)
        assert proj.alignment.figure_blocks() == [(1, 4), (5, 8)]

        # Mark (s1.id, 1) as catalytic selection and export .docx
        proj.selected_residues = {(s1.id, 1)}
        docx_path = tmp_path / "figure.docx"
        opts = DocxExportOptions(
            threshold=0.8,
            color_mode="conservation",
            include_sse=True,
            include_consensus_rows=True,
            use_full_length_numbering=True,
            mark_selected_as_catalytic=True,
        )
        export_alignment_docx(proj, docx_path, opts)
        assert docx_path.exists()

        doc = Document(str(docx_path))
        texts = [p.text for p in doc.paragraphs]
        assert any(t.startswith("sse\t") for t in texts)
        assert any(t.startswith("hydroph\t") for t in texts)
        assert any(t.startswith("polar\t") for t in texts)
        assert any("Threshold used: 0.80" in t for t in texts)
        # s1 has N-term 10 + first col 0 = 11 unprinted before col 1 -> "(11)"
        s1_para = next(p for p in doc.paragraphs if p.text.startswith(f"{s1.name}\t"))
        assert "(11)" in s1_para.text
        # s2 has missing loop of 6 + col 4 between blocks -> gap between blocks prints "( 7)" or "(7)"
        s2_para = next(p for p in doc.paragraphs if p.text.startswith(f"{s2.name}\t"))
        assert "( 7)" in s2_para.text or "(7)" in s2_para.text
        # Marked catalytic residue run uses black highlight
        assert any(r.font.highlight_color == WD_COLOR_INDEX.BLACK for r in s1_para.runs)

        # Round-trip full_length_* and figure_mask through .prometeus ZIP archive
        proj_path = tmp_path / "with_fl.prometeus"
        save_project(proj, proj_path)
        reloaded = load_project(proj_path)
        assert reloaded.structures[0].full_length_sequence == fl1
        assert reloaded.structures[0].full_length_map == list(range(10, 18))
        assert reloaded.alignment.figure_blocks() == [(1, 4), (5, 8)]
    finally:
        win.close()
        app.processEvents()


def test_import_spdbv_project_synthetic_and_sample(tmp_path: Path) -> None:
    from tests.conftest import build_synthetic_pdb_text

    # Synthetic 2-layer SPDBV PDB with aligned gap column + custom colors + visibility flags
    layer1 = build_synthetic_pdb_text(num_res_chain_a=4, include_ligand=True, include_water=False).splitlines()[:-1]
    layer1 += [
        "SPDBVf    1  3  1  3  3  3",
        "SPDBVc 1.00 0.00 0.00 0.63 0.63 0.63 1.00 1.00 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.00",
        "SPDBVa    0    1    3    4 65535 65535    6    0",
        "SPDBVi    1 1 1 0 1",
        "SPDBVn    ProtA",
        "SPDBVE",
    ]
    layer2 = build_synthetic_pdb_text(
        num_res_chain_a=5, include_ligand=False, include_water=False, trans=np.array([1.0, 2.0, 3.0])
    ).splitlines()[:-1]
    layer2 += [
        "SPDBVf    1  1  1  1  1",
        "SPDBVc 0.00 1.00 0.00 0.00 1.00 0.00 0.00 1.00 0.00 0.00 1.00 0.00 0.00 1.00 0.00",
        "SPDBVa    0    1    2    3    4    5    1",
        "SPDBVi    2 1 0 0 0",
        "SPDBVn    ProtB",
        "END",
    ]
    sp_path = tmp_path / "proj_spdbv.pdb"
    sp_path.write_text("\n".join(layer1 + layer2) + "\n", encoding="utf-8")

    from prometeus.core.io.spdbv_io import is_spdbv_project_file

    assert is_spdbv_project_file(sp_path) is True
    proj = import_spdbv_project(sp_path)
    assert [st.name for st in proj.structures] == ["ProtA", "ProtB"]
    assert proj.structures[0].visible is True
    assert proj.structures[1].visible is False
    assert proj.structures[0].residue_states[0].color == (255, 0, 0)
    assert proj.structures[0].residue_states[1].show_sidechain is True
    assert proj.structures[0].residue_states[2].show_sidechain is False
    assert proj.alignment.rows[0].cells == [0, 1, None, 2, 3]
    proj.alignment.validate_invariants({s.id: s for s in proj.structures})

    # Verify save/reload roundtrip on SPDBV imported project
    saved = tmp_path / "spdbv_conv.prometeus"
    save_project(proj, saved)
    reloaded = load_project(saved)
    assert len(reloaded.structures) == 2

    # Also test against the user's real SPDBV files when accessible on Windows
    sample_spdbv = Path(r"G:\Mój dysk\Projekt programu 3d\test_spdbv_project.pdb")
    if sample_spdbv.exists():
        real_proj = import_spdbv_project(sample_spdbv)
        assert [st.name for st in real_proj.structures] == ["1GEF", "1HH1", "1OB8"]
        real_proj.alignment.validate_invariants({s.id: s for s in real_proj.structures})

        # Verify File -> Open / Drag & Drop (load_paths) auto-detects SPDBV project instead of merging into 1 PDB
        app = QApplication.instance() or QApplication([])
        win = MainWindow()
        try:
            win.load_paths([sample_spdbv])
            assert [st.name for st in win.project.structures] == ["1GEF", "1HH1", "1OB8"]
        finally:
            win.close()
            app.processEvents()

    super_spdbv = Path(r"G:\Mój dysk\Projekt programu 3d\super.pdb")
    if super_spdbv.exists():
        super_proj = import_spdbv_project(super_spdbv)
        assert len(super_proj.structures) == 18
        vis_names = [s.name for s in super_proj.structures if s.visible]
        assert vis_names == ["1ICE", "Q8IYW2", "7n6g-FAP46"]
        super_proj.alignment.validate_invariants({s.id: s for s in super_proj.structures})
        # 4rbm (row index 3) must keep aligned columns (width ~780, not sequential 0..452)
        rbm_row = super_proj.alignment.rows[3]
        assert any(c is None for c in rbm_row.cells[:200])


def test_default_tiled_window_layout_and_rename_structure() -> None:
    from tests.conftest import build_synthetic_pdb_text
    from prometeus.core.io.structure_io import load_structures_from_bytes

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        st = load_structures_from_bytes(build_synthetic_pdb_text().encode(), "orig.pdb")[0]
        proj.execute(AddStructuresCommand([st]), topic="all")
        win.show()
        win.show_satellite_windows()
        app.processEvents()

        # Sequence window sits below MainWindow; Control Panel sits to the right
        assert win.sequence_win.y() >= win.y() + win.height()
        assert win.control_panel.x() >= win.x() + win.width()

        # Undoable structure rename from Control Panel
        assert win.control_panel.rename_structure(st.id, "Caspase_Ref", prompt=False) is True
        assert st.name == "Caspase_Ref"
        assert "Caspase_Ref" in win.control_panel.lbl_res_title.text()
        proj.undo()
        assert st.name == "orig"
        proj.redo()
        assert st.name == "Caspase_Ref"
    finally:
        win.close()
        app.processEvents()


def test_mmb_reorder_sync_control_panel_and_alignment() -> None:
    from PySide6.QtCore import QPointF
    from PySide6.QtGui import QMouseEvent
    from tests.conftest import build_synthetic_pdb_text
    from prometeus.core.io.structure_io import load_structures_from_bytes

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        st1 = load_structures_from_bytes(build_synthetic_pdb_text().encode(), "first.pdb")[0]
        st2 = load_structures_from_bytes(build_synthetic_pdb_text().encode(), "second.pdb")[0]
        proj.execute(AddStructuresCommand([st1, st2]), topic="all")
        win.control_panel.refresh()
        win.sequence_win.refresh()
        app.processEvents()

        assert [s.name for s in proj.structures] == ["first", "second"]
        assert [r.structure_id for r in proj.alignment.rows] == [st1.id, st2.id]

        # MMB drag on Control Panel struct_table viewport from row 0 to row 1
        vp = win.control_panel.struct_table.viewport()
        y0 = win.control_panel.struct_table.rowViewportPosition(0) + 5
        y1 = win.control_panel.struct_table.rowViewportPosition(1) + 5
        assert win.control_panel.eventFilter(
            vp, QMouseEvent(QEvent.MouseButtonPress, QPointF(20, y0), QPointF(20, y0), Qt.MiddleButton, Qt.MiddleButton, Qt.NoModifier)
        ) is True
        assert win.control_panel.eventFilter(
            vp, QMouseEvent(QEvent.MouseMove, QPointF(20, y1), QPointF(20, y1), Qt.NoButton, Qt.MiddleButton, Qt.NoModifier)
        ) is True
        assert win.control_panel.eventFilter(
            vp, QMouseEvent(QEvent.MouseButtonRelease, QPointF(20, y1), QPointF(20, y1), Qt.MiddleButton, Qt.NoButton, Qt.NoModifier)
        ) is True

        assert [s.name for s in proj.structures] == ["second", "first"]
        assert [r.structure_id for r in proj.alignment.rows] == [st2.id, st1.id]
        assert win.control_panel.struct_table.item(0, 1).text() == "second"

        # Undo restores original order in both lists
        proj.undo()
        assert [s.name for s in proj.structures] == ["first", "second"]
        assert win.control_panel.struct_table.item(0, 1).text() == "first"

        # MMB drag on Sequence Window name gutter reorders both alignment and Control Panel
        sc = win.sequence_win.canvas
        m = sc._compute_metrics()
        ny0 = 8 + m.header_rows * m.line_h + m.line_h * 0.5
        ny1 = ny0 + m.line_h
        sc.mousePressEvent(QMouseEvent(QEvent.MouseButtonPress, QPointF(20, ny0), QPointF(20, ny0), Qt.MiddleButton, Qt.MiddleButton, Qt.NoModifier))
        sc.mouseMoveEvent(QMouseEvent(QEvent.MouseMove, QPointF(20, ny1), QPointF(20, ny1), Qt.NoButton, Qt.MiddleButton, Qt.NoModifier))
        sc.mouseReleaseEvent(QMouseEvent(QEvent.MouseButtonRelease, QPointF(20, ny1), QPointF(20, ny1), Qt.MiddleButton, Qt.NoButton, Qt.NoModifier))
        assert [s.name for s in proj.structures] == ["second", "first"]
        assert win.control_panel.struct_table.item(0, 1).text() == "second"
    finally:
        win.close()
        app.processEvents()


def test_non_protein_dna_chains_and_select_all_none(tmp_path: Path) -> None:
    from prometeus.core.io.structure_io import inspect_structure_file, load_structures_from_inspection
    from prometeus.ui.dialogs import LoadStructureDialog
    from tests.conftest import build_synthetic_pdb_text

    # Protein chain A + DNA chain B + HOH
    prot_lines = [l for l in build_synthetic_pdb_text(num_res_chain_a=4, include_ligand=False).splitlines() if l != "END"]
    dna_lines = [
        "ATOM    901  P    DA B   1      12.000   1.000   1.000  1.00 20.00           P",
        "ATOM    902  C4'  DA B   1      13.500   1.500   1.000  1.00 20.00           C",
        "ATOM    903  P    DT B   2      15.000   2.000   1.000  1.00 20.00           P",
        "ATOM    904  C4'  DT B   2      16.500   2.500   1.000  1.00 20.00           C",
        "TER",
        "END",
    ]
    pdb_path = tmp_path / "prot_dna.pdb"
    pdb_path.write_text("\n".join(prot_lines + dna_lines) + "\n", encoding="utf-8")

    insp = inspect_structure_file(pdb_path)
    assert [(c.chain_id, c.chain_type, c.residue_count) for c in insp.chains] == [
        ("A", "Protein", 4),
        ("B", "Nucleic", 2),
    ]

    app = QApplication.instance() or QApplication([])
    dlg = LoadStructureDialog(insp)
    try:
        assert dlg.selected_chains() == ["A", "B"]
        dlg.btn_select_none.click()
        assert dlg.selected_chains() == []
        dlg.btn_select_all.click()
        assert dlg.selected_chains() == ["A", "B"]
    finally:
        dlg.close()
        app.processEvents()

    # Selecting only chain A excludes DNA chain B cleanly (not added as ligand)
    only_a = load_structures_from_inspection(insp, selected_chains=["A"], include_ligands=True)
    assert len(only_a) == 1
    assert len(only_a[0].ligand_residue_indices) == 0


def test_rebuild_missing_sidechains_and_undo() -> None:
    from prometeus.core.bond_topology import _SIDECHAIN_BONDS
    from prometeus.core.io.structure_io import load_structures_from_bytes

    lines: list[str] = []
    atom_id = 1
    for idx, rname in enumerate(sorted(_SIDECHAIN_BONDS.keys())):
        if rname == "MSE":
            continue
        x0 = idx * 10.0
        lines.append(f"ATOM  {atom_id:5d}  N   {rname:3s} A{idx+1:4d}    {x0-1.2:8.3f}{0.8:8.3f}{0.0:8.3f}  1.00 20.00           N"); atom_id += 1
        lines.append(f"ATOM  {atom_id:5d}  CA  {rname:3s} A{idx+1:4d}    {x0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 20.00           C"); atom_id += 1
        lines.append(f"ATOM  {atom_id:5d}  C   {rname:3s} A{idx+1:4d}    {x0+1.2:8.3f}{0.9:8.3f}{0.0:8.3f}  1.00 20.00           C"); atom_id += 1
        lines.append(f"ATOM  {atom_id:5d}  O   {rname:3s} A{idx+1:4d}    {x0+1.2:8.3f}{2.1:8.3f}{0.0:8.3f}  1.00 20.00           O"); atom_id += 1
    lines.append("END")

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        st = load_structures_from_bytes("\n".join(lines).encode(), "7evo_E.pdb", default_display="backbone")[0]
        orig_atoms = len(st.atoms)
        proj.execute(AddStructuresCommand([st]), topic="all")
        win.rebuild_sidechains_for_structure(st.id)

        rebuilt = proj.structure_by_id(st.id)
        assert rebuilt is not None
        assert len(rebuilt.atoms) == orig_atoms + 87
        for r in rebuilt.residues:
            amap = {rebuilt.atoms[i].name: rebuilt.coords_local[i] for i in r.atom_indices}
            for a1, a2, _ in _SIDECHAIN_BONDS[r.res_name]:
                if r.res_name == "ILE" and a2 == "CD":
                    continue
                d = float(np.linalg.norm(amap[a1] - amap[a2]))
                assert 1.18 <= d <= 1.95
            if r.res_name != "GLY":
                assert rebuilt.residue_states[r.index].show_sidechain is True

        # Undo restores exact original backbone-only structure
        proj.undo()
        restored = proj.structure_by_id(st.id)
        assert restored is not None
        assert len(restored.atoms) == orig_atoms
    finally:
        win.close()
        app.processEvents()

    # Also verify ICM packer achieves 0 severe inter-residue SC-SC clashes on stripped 1GEF when accessible
    sample_spdbv = Path(r"G:\Mój dysk\Projekt programu 3d\test_spdbv_project.pdb")
    if sample_spdbv.exists():
        from prometeus.core.sidechain_rebuild import rebuild_missing_sidechains

        real_st = import_spdbv_project(sample_spdbv).structures[0]
        bb_lines = [
            l
            for l in real_st.raw_source_bytes.decode().splitlines()
            if l.startswith(("ATOM  ", "TER", "END"))
            and (not l.startswith("ATOM  ") or l[12:16].strip() in ("N", "CA", "C", "O"))
        ]
        st_bb = load_structures_from_bytes("\n".join(bb_lines).encode(), "1GEF_bb.pdb")[0]
        reb, n_res, n_at = rebuild_missing_sidechains(st_bb)
        assert n_res >= 100 and n_at >= 450
        sc_pts, sc_res = [], []
        for r in reb.residues:
            for ai in r.atom_indices:
                if reb.atoms[ai].name not in ("N", "CA", "C", "O", "CB"):
                    sc_pts.append(reb.coords_local[ai])
                    sc_res.append(r.index)
        pts = np.asarray(sc_pts)
        res_arr = np.asarray(sc_res)
        dmat = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)
        assert int(np.sum((dmat < 2.2) & (res_arr[:, None] != res_arr[None, :]))) == 0


def test_improve_fit_ss_filters_modes_and_ctrl_i_pair_selection(monkeypatch) -> None:
    import math
    from PySide6.QtGui import QKeyEvent
    from prometeus.core.alignment import AlignmentRow
    from prometeus.core.io.structure_io import load_structures_from_bytes
    from prometeus.core.superposition import improve_fit_superpose
    from prometeus.ui.dialogs import ImproveFitDialog
    from tests.conftest import build_synthetic_pdb_text

    # 10-residue structure: 0..4 are Helices ('H'), 5..9 are Strands ('E')
    pdb_txt = build_synthetic_pdb_text(num_res_chain_a=10, include_ligand=False)
    st1 = load_structures_from_bytes(pdb_txt.encode(), "ref.pdb")[0]
    st2 = load_structures_from_bytes(pdb_txt.encode(), "mob.pdb")[0]
    for r_i in range(5):
        st1.residues[r_i].sec_struct = "H"
        st2.residues[r_i].sec_struct = "H"
    for r_i in range(5, 10):
        st1.residues[r_i].sec_struct = "E"
        st2.residues[r_i].sec_struct = "E"

    # Perturb st2 slightly by a known rigid rotation + translation, plus shift strands (5..9) by 4.5 A
    ang = math.radians(12.0)
    rot_m = np.array(
        [[math.cos(ang), -math.sin(ang), 0.0], [math.sin(ang), math.cos(ang), 0.0], [0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    st2.coords_local = st2.coords_local @ rot_m.T + np.array([1.2, -0.8, 0.5])
    # Displace strands slightly so 'H' filter recovers < 0.05 A exact helix core
    for r_i in range(5, 10):
        for ai in st2.residues[r_i].atom_indices:
            st2.coords_local[ai] += np.array([0.0, 0.0, 4.5])

    res_h = improve_fit_superpose(st2, st1, ss_filter="H", mode="3d_dp", cutoff=3.5)
    assert res_h.num_pairs == 5
    assert res_h.rmsd < 0.05

    # Alignment mode on 'E' (strands) recovers exact strand alignment after applying strand transform
    from prometeus.core.alignment import AlignmentModel

    aln = AlignmentModel([
        AlignmentRow(st1.id, list(range(10))),
        AlignmentRow(st2.id, list(range(10))),
    ])
    res_e = improve_fit_superpose(st2, st1, ss_filter="E", mode="alignment", alignment=aln, cutoff=6.0)
    assert res_e.num_pairs == 5
    assert res_e.rmsd < 0.05

    # Verify UI pair resolution in 's' mode & outside 's' mode, Ctrl+I, and Undo
    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        proj.execute(AddStructuresCommand([st1, st2]), topic="all")
        proj.active_structure_id = st1.id

        # In 's' mode with struct1=st1 (active ref *), struct2=st2 -> mobile=st2, target=st1
        proj.mode = InteractionMode.SUPERPOSE
        proj.superpose.struct1_id = st1.id
        proj.superpose.struct2_id = st2.id
        assert win._resolve_improve_fit_pair() == (st2.id, st1.id)

        # If active ref (*) is st2, non-ref mobile is st1
        proj.active_structure_id = st2.id
        assert win._resolve_improve_fit_pair() == (st1.id, st2.id)

        # Outside 's' mode: tracks _last_superposed_pair
        proj.mode = InteractionMode.NAVIGATE
        win._last_superposed_pair = (st2.id, st1.id)
        assert win._resolve_improve_fit_pair() == (st2.id, st1.id)

        # Trigger Ctrl+I -> runs Improve Fit via monkeypatched dialog -> Undo restores transform
        monkeypatch.setattr(ImproveFitDialog, "exec", lambda self: ImproveFitDialog.Accepted)
        before_tf = st2.transform.copy()
        ev_ctrl_i = QKeyEvent(QKeyEvent.KeyPress, Qt.Key_I, Qt.ControlModifier)
        assert win._handle_global_key(ev_ctrl_i) is True
        assert not np.allclose(st2.transform, before_tf)

        proj.undo()
        assert np.allclose(st2.transform, before_tf)
    finally:
        win.close()
        app.processEvents()


def test_manual_kabsch_click_existing_pair_atom_removes_pair() -> None:
    from prometeus.core.io.structure_io import load_structures_from_bytes
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        pdb_txt = build_synthetic_pdb_text(num_res_chain_a=5, include_ligand=False)
        st1 = load_structures_from_bytes(pdb_txt.encode(), "s1.pdb")[0]
        st2 = load_structures_from_bytes(pdb_txt.encode(), "s2.pdb")[0]
        proj.execute(AddStructuresCommand([st1, st2]), topic="all")

        proj.mode = InteractionMode.SUPERPOSE
        proj.superpose.struct1_id = st1.id
        proj.superpose.struct2_id = st2.id

        # Add 2 pairs: (0, 0) and (4, 4)
        win._on_canvas_superpose_click(st1.id, 0, 0)
        win._on_canvas_superpose_click(st2.id, 0, 0)
        win._on_canvas_superpose_click(st1.id, 1, 4)
        win._on_canvas_superpose_click(st2.id, 1, 4)
        assert proj.superpose.pairs == [(0, 0), (4, 4)]

        # Clicking atom 0 on st2 removes pair (0, 0) without losing (4, 4)
        win._on_canvas_superpose_click(st2.id, 0, 0)
        assert proj.superpose.pairs == [(4, 4)]
        assert proj.superpose.pending_first_atom is None

        # Clicking pending atom twice cancels it cleanly
        win._on_canvas_superpose_click(st1.id, 2, 8)
        assert proj.superpose.pending_first_atom == (st1.id, 8)
        win._on_canvas_superpose_click(st1.id, 2, 8)
        assert proj.superpose.pending_first_atom is None
    finally:
        win.close()
        app.processEvents()


def test_vivid_palette_saturation() -> None:
    assert len(PALETTE_5X5) == 25
    assert PALETTE_5X5[-1] is None
    colored = [c for c in PALETTE_5X5[:24] if c is not None]
    assert len(colored) == 24
    assert len(set(colored)) == 24
    assert QUICK_COLORS_1_TO_9 == colored[:9]
    chromatic = [rgb for rgb in colored if max(rgb) - min(rgb) > 25]
    assert len(chromatic) >= 21
    for rgb in chromatic:
        assert max(rgb) - min(rgb) >= 100 and max(rgb) >= 165, f"Pastel or low-contrast color found: {rgb}"


def test_shift_click_domain_mark_cp_and_seq(monkeypatch) -> None:
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        pdb_txt = build_synthetic_pdb_text(num_res_chain_a=12, include_ligand=False)
        st1 = load_structures_from_bytes(pdb_txt.encode(), "dom1.pdb")[0]
        st2 = load_structures_from_bytes(pdb_txt.encode(), "dom2.pdb")[0]
        proj.execute(AddStructuresCommand([st1, st2]), topic="all")
        proj.active_structure_id = st1.id
        proj.mode = InteractionMode.MARK
        win._refresh_all("all")
        win.sequence_win.resize(900, 360)
        canvas = win.sequence_win.canvas
        canvas.resize(880, 300)
        canvas.sync_scrollbars()
        app.processEvents()

        # 1) Control Panel Shift+Click range selection + Ctrl+Click additional domain
        monkeypatch.setattr(QApplication, "keyboardModifiers", lambda: Qt.NoModifier)
        win.control_panel._on_res_cell_pressed(1, 2)
        assert proj.selected_residues == {(st1.id, 1)}

        monkeypatch.setattr(QApplication, "keyboardModifiers", lambda: Qt.ShiftModifier)
        win.control_panel._on_res_cell_pressed(4, 2)
        assert proj.selected_residues == {(st1.id, i) for i in range(1, 5)}

        monkeypatch.setattr(QApplication, "keyboardModifiers", lambda: Qt.ControlModifier)
        win.control_panel._on_res_cell_pressed(8, 2)
        assert proj.selected_residues == {(st1.id, i) for i in range(1, 5)} | {(st1.id, 8)}

        monkeypatch.setattr(QApplication, "keyboardModifiers", lambda: Qt.ShiftModifier)
        win.control_panel._on_res_cell_pressed(10, 2)
        expected_cp = {(st1.id, i) for i in range(1, 5)} | {(st1.id, i) for i in range(8, 11)}
        assert proj.selected_residues == expected_cp

        # 2) Sequence Window MARK ('m') Shift+Click rectangular block + Ctrl second domain
        m = canvas._compute_metrics()

        def _seq_click(row_idx: int, col_idx: int, mods: Qt.KeyboardModifiers) -> None:
            px = m.seq_x0 + col_idx * m.char_w + m.char_w * 0.5
            py = 8 + (m.header_rows + row_idx) * m.line_h + m.line_h * 0.5
            pos = QPointF(px, py)
            ev = QMouseEvent(QEvent.MouseButtonPress, pos, pos, Qt.LeftButton, Qt.LeftButton, mods)
            canvas.mousePressEvent(ev)
            ev_rel = QMouseEvent(QEvent.MouseButtonRelease, pos, pos, Qt.LeftButton, Qt.NoButton, mods)
            canvas.mouseReleaseEvent(ev_rel)

        _seq_click(0, 1, Qt.NoModifier)
        assert proj.selected_residues == {(st1.id, 1)}

        _seq_click(1, 5, Qt.ShiftModifier)
        block1 = {(st1.id, i) for i in range(1, 6)} | {(st2.id, i) for i in range(1, 6)}
        assert proj.selected_residues == block1

        _seq_click(0, 8, Qt.ControlModifier)
        assert proj.selected_residues == block1 | {(st1.id, 8)}

        _seq_click(0, 10, Qt.ShiftModifier)
        assert proj.selected_residues == block1 | {(st1.id, i) for i in range(8, 11)}
    finally:
        win.close()
        app.processEvents()


def test_sequence_always_hbar_wrap_shift_and_gap_split_drag() -> None:
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    proj.preferences.sequence_wrap = True
    win = MainWindow(proj)
    try:
        pdb_txt = build_synthetic_pdb_text(num_res_chain_a=12, include_ligand=False)
        st1 = load_structures_from_bytes(pdb_txt.encode(), "gap_a.pdb")[0]
        st2 = load_structures_from_bytes(pdb_txt.encode(), "gap_b.pdb")[0]
        proj.execute(AddStructuresCommand([st1, st2]), topic="all")
        # Create an insertion/gap run of 4 dashes inside row 0 at cols 1..4
        proj.alignment.shift_suffix_right(0, 1, 4)
        win._refresh_all("all")
        win.sequence_win.resize(520, 320)
        canvas = win.sequence_win.canvas
        canvas.resize(500, 260)
        canvas.sync_scrollbars()
        app.processEvents()

        assert canvas.horizontalScrollBarPolicy() == Qt.ScrollBarAlwaysOn
        assert canvas.horizontalScrollBar().maximum() >= 1

        fasta_before = proj.alignment.export_fasta({s.id: s for s in proj.structures})
        win.sequence_win.btn_shift_right.click()
        assert canvas._wrap_col_offset == 5
        assert canvas.horizontalScrollBar().value() == 5
        # Wrap phase shift changes visual alignment phase without altering FASTA data
        assert proj.alignment.export_fasta({s.id: s for s in proj.structures}) == fasta_before

        # Hit test respects wrap offset: empty left padding yields 'none'; col 0 sits at vcol 5
        m = canvas._compute_metrics()
        pad_pos = QPointF(m.seq_x0 + m.char_w * 0.5, 8 + m.line_h * 0.5)
        assert canvas._hit_test(pad_pos, m)[0] == "none"
        col0_pos = QPointF(m.seq_x0 + 5 * m.char_w + m.char_w * 0.5, 8 + m.line_h * 0.5)
        assert canvas._hit_test(col0_pos, m) == ("seq", 0, 0, 5)

        win.sequence_win.btn_shift_left.click()
        assert canvas._wrap_col_offset == 0

        def _seq_drag(row_idx: int, start_col: int, end_col: int, button: Qt.MouseButton) -> None:
            cm = canvas._compute_metrics()
            y = 8 + (cm.header_rows + row_idx) * cm.line_h + cm.line_h * 0.5
            p0 = QPointF(cm.seq_x0 + start_col * cm.char_w + cm.char_w * 0.5, y)
            p1 = QPointF(cm.seq_x0 + end_col * cm.char_w + cm.char_w * 0.5, y)
            canvas.mousePressEvent(QMouseEvent(QEvent.MouseButtonPress, p0, p0, button, button, Qt.NoModifier))
            canvas.mouseMoveEvent(QMouseEvent(QEvent.MouseMove, p1, p1, Qt.NoButton, button, Qt.NoModifier))
            canvas.mouseReleaseEvent(QMouseEvent(QEvent.MouseButtonRelease, p1, p1, button, Qt.NoButton, Qt.NoModifier))

        # Before split: row 0 = [0, None, None, None, None, 1, 2, ...]
        assert proj.alignment.rows[0].cells[:7] == [0, None, None, None, None, 1, 2]

        # 1) RMB drag right in the middle of the gap (col 2 -> col 4) splits gap cleanly
        _seq_drag(0, 2, 4, Qt.RightButton)
        assert proj.alignment.rows[0].cells[:9] == [0, None, None, None, None, None, None, 1, 2]

        # 2) LMB drag right on the middle of the gap (col 3 -> col 4) pulls prefix [0..3] right
        _seq_drag(0, 3, 4, Qt.LeftButton)
        assert proj.alignment.rows[0].cells[:9] == [None, 0, None, None, None, None, None, 1, 2]

        # 3) LMB drag left on the middle of the gap (col 3 -> col 2) splits/shifts prefix left
        _seq_drag(0, 3, 2, Qt.LeftButton)
        assert proj.alignment.rows[0].cells[:9] == [0, None, None, None, None, None, None, 1, 2]

        # 4) MMB drag left in the gap (col 2 -> col 1) moves the ENTIRE contiguous gap block
        _seq_drag(0, 2, 1, Qt.MiddleButton)
        assert proj.alignment.rows[0].cells[:9] == [None, None, None, None, None, None, 0, 1, 2]
    finally:
        win.close()
        app.processEvents()


def test_popup_close_does_not_leave_dangling_active_popup() -> None:
    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        win._trigger_color_mode_popup()
        app.processEvents()
        popup = win._get_active_popup()
        assert popup is not None
        popup._pick((255, 0, 0), False)
        app.processEvents()
        QApplication.sendPostedEvents(None, QEvent.DeferredDelete)
        app.processEvents()
        assert win._get_active_popup() is None

        # Subsequent Esc / c / d / h shortcuts must never raise deleted-C++-object RuntimeError
        for qt_key, txt in (
            (Qt.Key_Escape, ""),
            (Qt.Key_D, "d"),
            (Qt.Key_H, "h"),
            (Qt.Key_C, "c"),
            (Qt.Key_Escape, ""),
        ):
            ev = QKeyEvent(QEvent.KeyPress, qt_key, Qt.NoModifier, txt)
            assert win._handle_global_key(ev) is True
            app.processEvents()
            QApplication.sendPostedEvents(None, QEvent.DeferredDelete)
            app.processEvents()
        assert win._get_active_popup() is None
    finally:
        win.close()
        app.processEvents()


def test_sequence_scrollbars_visible_non_black_and_safe_resize() -> None:
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    proj.preferences.sequence_wrap = True
    win = MainWindow(proj)
    try:
        pdb_txt = build_synthetic_pdb_text(num_res_chain_a=120, include_ligand=False)
        sts = [load_structures_from_bytes(pdb_txt.encode(), f"sb_{i}.pdb")[0] for i in range(4)]
        proj.execute(AddStructuresCommand(sts), topic="all")
        win._refresh_all("all")
        win.sequence_win.resize(620, 260)
        win.sequence_win.show()
        app.processEvents()

        canvas = win.sequence_win.canvas
        assert canvas.horizontalScrollBarPolicy() == Qt.ScrollBarAlwaysOn
        assert canvas.verticalScrollBarPolicy() == Qt.ScrollBarAlwaysOn
        assert win.sequence_win.minimumSizeHint().width() < 950

        hbar = canvas.horizontalScrollBar()
        vbar = canvas.verticalScrollBar()
        assert hbar.isVisible() and vbar.isVisible()

        for bar in (hbar, vbar):
            img = bar.grab().toImage()
            has_non_black = any(
                max(
                    img.pixelColor(x, y).red(),
                    img.pixelColor(x, y).green(),
                    img.pixelColor(x, y).blue(),
                ) > 40
                for y in range(0, img.height(), max(1, img.height() // 8))
                for x in range(0, img.width(), max(1, img.width() // 24))
            )
            assert has_non_black, "Scrollbar rendered all black!"

        for wrap in (True, False):
            proj.preferences.sequence_wrap = wrap
            win.sequence_win.refresh()
            canvas._wrap_col_offset = 10 if wrap else 0
            for sz in ((300, 90), (500, 120), (1200, 500), (220, 60), (850, 320)):
                win.sequence_win.resize(*sz)
                app.processEvents()
                canvas.viewport().repaint()
                app.processEvents()
    finally:
        win.close()
        app.processEvents()


def test_click_residue_in_sequence_or_canvas_scrolls_control_panel() -> None:
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    proj.preferences.sequence_wrap = False
    win = MainWindow(proj)
    try:
        pdb_txt = build_synthetic_pdb_text(num_res_chain_a=100, include_ligand=False)
        st1 = load_structures_from_bytes(pdb_txt.encode(), "scr1.pdb")[0]
        st2 = load_structures_from_bytes(pdb_txt.encode(), "scr2.pdb")[0]
        proj.execute(AddStructuresCommand([st1, st2]), topic="all")
        proj.active_structure_id = st1.id
        win._refresh_all("all")

        win.control_panel.resize(410, 380)
        win.control_panel.show()
        win.sequence_win.resize(1300, 340)
        win.sequence_win.show()
        app.processEvents()

        res_table = win.control_panel.res_table
        assert res_table.verticalScrollBar().value() == 0

        canvas = win.sequence_win.canvas
        m = canvas._compute_metrics()
        sx = canvas.horizontalScrollBar().value()
        pos_s2_80 = QPointF(
            m.seq_x0 + 80 * m.char_w + m.char_w * 0.5 - sx,
            8 + (m.header_rows + 1) * m.line_h + m.line_h * 0.5,
        )
        canvas.mousePressEvent(QMouseEvent(QEvent.MouseButtonPress, pos_s2_80, pos_s2_80, Qt.LeftButton, Qt.LeftButton, Qt.NoModifier))
        canvas.mouseReleaseEvent(QMouseEvent(QEvent.MouseButtonRelease, pos_s2_80, pos_s2_80, Qt.LeftButton, Qt.NoButton, Qt.NoModifier))
        app.processEvents()

        assert proj.active_structure_id == st2.id
        assert res_table.verticalScrollBar().value() > 0
        it80 = res_table.item(80, 2)
        assert it80 is not None
        assert res_table.visualItemRect(it80).intersects(res_table.viewport().rect())

        # Clicking residue 75 on st1 in 3D canvas switches active structure and scrolls to 75
        win.canvas.residueClicked.emit(st1.id, 75)
        app.processEvents()
        assert proj.active_structure_id == st1.id
        assert res_table.verticalScrollBar().value() > 0
        it75 = res_table.item(75, 2)
        assert it75 is not None
        assert res_table.visualItemRect(it75).intersects(res_table.viewport().rect())

        # In MARK mode, clicking st2 residue keeps '*' ref st1.id, and clicking st1 residue 85 scrolls to 85
        proj.mode = InteractionMode.MARK
        pos_s2_10 = QPointF(
            m.seq_x0 + 10 * m.char_w + m.char_w * 0.5 - sx,
            8 + (m.header_rows + 1) * m.line_h + m.line_h * 0.5,
        )
        canvas.mousePressEvent(QMouseEvent(QEvent.MouseButtonPress, pos_s2_10, pos_s2_10, Qt.LeftButton, Qt.LeftButton, Qt.NoModifier))
        canvas.mouseReleaseEvent(QMouseEvent(QEvent.MouseButtonRelease, pos_s2_10, pos_s2_10, Qt.LeftButton, Qt.NoButton, Qt.NoModifier))
        app.processEvents()
        assert proj.active_structure_id == st1.id

        pos_s1_85 = QPointF(
            m.seq_x0 + 85 * m.char_w + m.char_w * 0.5 - sx,
            8 + m.header_rows * m.line_h + m.line_h * 0.5,
        )
        canvas.mousePressEvent(QMouseEvent(QEvent.MouseButtonPress, pos_s1_85, pos_s1_85, Qt.LeftButton, Qt.LeftButton, Qt.NoModifier))
        canvas.mouseReleaseEvent(QMouseEvent(QEvent.MouseButtonRelease, pos_s1_85, pos_s1_85, Qt.LeftButton, Qt.NoButton, Qt.NoModifier))
        app.processEvents()
        it85 = res_table.item(85, 2)
        assert it85 is not None
        assert res_table.visualItemRect(it85).intersects(res_table.viewport().rect())
    finally:
        win.close()
        app.processEvents()


def test_stale_alignment_indices_sanitized_and_tm_invalidated_on_delete(tmp_path: Path) -> None:
    from prometeus.core.commands import DeleteResiduesCommand
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        pdb_txt = build_synthetic_pdb_text(num_res_chain_a=12, include_ligand=False)
        st1 = load_structures_from_bytes(pdb_txt.encode(), "t1.pdb")[0]
        st2 = load_structures_from_bytes(pdb_txt.encode(), "t2.pdb")[0]
        proj.execute(AddStructuresCommand([st1, st2]), topic="all")

        # 1) Simulate stale TM-align result captured before deleting residues on st2
        win._run_tmalign(st2.id, st1.id, exit_mode=True)
        assert proj.superpose.last_tm_result is not None
        assert win.tm_banner.isVisibleTo(win) or not win.tm_banner.isHidden()

        proj.execute(DeleteResiduesCommand([(st2.id, 10), (st2.id, 11)]), topic="all")
        assert proj.superpose.last_tm_result is None
        assert win.tm_banner.isHidden() is True

        proj.undo()
        assert proj.superpose.last_tm_result is not None

        # 2) Simulate corrupted project with out-of-range cell indices beyond protein length
        proj.alignment.rows[1].cells.extend([99, 100])
        proj.alignment._normalize_lengths()
        by_id = {s.id: s for s in proj.structures}

        # Direct FASTA & DOCX export must still succeed without IndexError
        fasta_txt = proj.alignment.export_fasta(by_id)
        assert ">t2" in fasta_txt
        docx_out = tmp_path / "safe_export.docx"
        export_alignment_docx(proj, docx_out, DocxExportOptions(color_mode="user"))
        assert docx_out.is_file()

        # Saving and reloading automatically sanitizes the alignment
        proj_path = tmp_path / "corrupt.prometeus"
        save_project(proj, proj_path)
        reloaded = load_project(proj_path)
        reloaded.alignment.validate_invariants({s.id: s for s in reloaded.structures})
    finally:
        win.close()
        app.processEvents()


def test_figure_dual_markers_fasta_Xx_and_docx_nonlinear(tmp_path: Path) -> None:
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    proj.preferences.sequence_wrap = False
    win = MainWindow(proj)
    try:
        pdb_txt = build_synthetic_pdb_text(num_res_chain_a=12, include_ligand=False)
        st1 = load_structures_from_bytes(pdb_txt.encode(), "nl1.pdb")[0]
        st2 = load_structures_from_bytes(pdb_txt.encode(), "nl2.pdb")[0]
        # Attach full-length offset to st1 so fl numbering differs cleanly from PDB seq_num
        st1.full_length_sequence = "MMMMM" + "".join(st1.residues[i].one_letter for i in st1.protein_residue_indices)
        st1.full_length_map = [5 + i for i in range(len(st1.protein_residue_indices))]
        proj.execute(AddStructuresCommand([st1, st2]), topic="all")
        # Introduce a gap in st2 inside the non-linear block at col 7..8 -> wait: test both non-gap and all-gap!
        proj.mode = InteractionMode.FIGURE
        win._refresh_all("all")
        win.sequence_win.resize(900, 360)
        canvas = win.sequence_win.canvas
        canvas.resize(880, 300)
        canvas.sync_scrollbars()
        app.processEvents()

        m = canvas._compute_metrics()
        assert m.header_rows == 2

        def _drag_hdr(hdr_row: int, c0: int, c1: int) -> None:
            y = 8 + hdr_row * m.line_h + m.line_h * 0.5
            p0 = QPointF(m.seq_x0 + c0 * m.char_w + m.char_w * 0.5, y)
            p1 = QPointF(m.seq_x0 + c1 * m.char_w + m.char_w * 0.5, y)
            canvas.mousePressEvent(QMouseEvent(QEvent.MouseButtonPress, p0, p0, Qt.LeftButton, Qt.LeftButton, Qt.NoModifier))
            canvas.mouseMoveEvent(QMouseEvent(QEvent.MouseMove, p1, p1, Qt.NoButton, Qt.LeftButton, Qt.NoModifier))
            canvas.mouseReleaseEvent(QMouseEvent(QEvent.MouseButtonRelease, p1, p1, Qt.LeftButton, Qt.NoButton, Qt.NoModifier))

        # Row 0 (green 'X'): mark cols 1..3; Row 1 (blue 'x' non-linear): mark cols 7..9
        _drag_hdr(0, 1, 3)
        _drag_hdr(1, 7, 9)
        assert proj.alignment.all_figure_blocks() == [(1, 4, False), (7, 10, True)]

        # Marking blue over green col 3 switches it cleanly from 'X' to 'x' (mutually exclusive), then restore green
        _drag_hdr(1, 3, 3)
        assert proj.alignment.nonlinear_mask[3] is True and proj.alignment.figure_mask[3] is False
        _drag_hdr(0, 3, 3)
        assert proj.alignment.figure_mask[3] is True and proj.alignment.nonlinear_mask[3] is False

        # Export FASTA includes >sele first line with 'X' and 'x' and full-length st1 sequence
        by_id = {s.id: s for s in proj.structures}
        fasta = proj.alignment.export_fasta(by_id, line_width=80)
        lines = fasta.splitlines()
        assert lines[0] == ">sele"
        assert lines[1] == "------XXX---xxx--"
        assert lines[2] == f">{st1.name}"
        assert lines[3].startswith("MMMMM")
        assert lines[4] == f">{st2.name}"
        assert lines[5].startswith("-----")
        assert len(lines[1]) == len(lines[3]) == len(lines[5])

        # Structure-only export preserves compact 12-col FASTA when requested
        fasta_compact = proj.alignment.export_fasta(by_id, line_width=80, use_full_length=False)
        assert fasta_compact.splitlines()[1] == "-XXX---xxx--"

        # Export DOCX puts [start_res_num] before the non-linear block:
        # col 7 is prot_pos 7 -> st1 full_length 1-based = 5 + 7 + 1 = 13 -> [13]; st2 seq_num = 8 -> [ 8]
        docx_out = tmp_path / "nl_fig.docx"
        export_alignment_docx(proj, docx_out, DocxExportOptions(use_full_length_numbering=True))
        doc = Document(str(docx_out))
        p_st1 = next(p for p in doc.paragraphs if p.text.startswith(f"{st1.name}\t"))
        p_st2 = next(p for p in doc.paragraphs if p.text.startswith(f"{st2.name}\t"))
        assert "[13]" in p_st1.text
        assert "[ 8]" in p_st2.text or "[8]" in p_st2.text
        assert any("non-linear block" in p.text for p in doc.paragraphs)

        # Save/load roundtrip preserves nonlinear_mask
        pz = tmp_path / "nl.prometeus"
        save_project(proj, pz)
        reloaded = load_project(pz)
        assert reloaded.alignment.all_figure_blocks() == [(1, 4, False), (7, 10, True)]
    finally:
        win.close()
        app.processEvents()


def test_fasta_full_length_with_internal_loop_and_docx_ignores_nonlinear_blocks(tmp_path: Path) -> None:
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        # 12 residues in PDB: AFDKAFDKAFDK
        pdb_txt = build_synthetic_pdb_text(num_res_chain_a=12, include_ligand=False)
        st1 = load_structures_from_bytes(pdb_txt.encode(), "evo_like.pdb")[0]
        st2 = load_structures_from_bytes(pdb_txt.encode(), "perm_like.pdb")[0]

        # st1 full-length: 10 N-term + AFDK + 4 loop (PPPP) + AFDKAFDK + 7 C-term = 33 aa
        fl1 = "NNNNNNNNNN" + "AFDK" + "PPPP" + "AFDKAFDK" + "CCCCCCC"
        st1.full_length_sequence = fl1
        st1.full_length_map = [10, 11, 12, 13] + [18 + i for i in range(8)]

        # st2 full-length: 3 N-term + 12 aa + 5 C-term = 20 aa
        fl2 = "QQQ" + "".join(st2.residues[i].one_letter for i in st2.protein_residue_indices) + "RRRRR"
        st2.full_length_sequence = fl2
        st2.full_length_map = [3 + i for i in range(12)]

        proj.execute(AddStructuresCommand([st1, st2]), topic="all")
        # Shift st1 col 2..end right by 3 gaps so st2 has residues at cols 0..1 (in front of st1's first residue)
        # Wait: shift st1 prefix 0..end? Actually shift whole st1 right by 3 cols -> cols 0..2 are None in st1, active in st2!
        proj.alignment.shift_whole_row(0, 3)
        # Alignment cols (width 15):
        # st2: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, -, -, -]
        # st1: [-, -, -, 0, 1, 2, 3, 4, 5, 6, 7,  8,  9, 10, 11]
        # Mark blocks:
        #  - blue 'x' at [0..2) (empty in st1, non-empty in st2)
        #  - green 'X' at [4..6) (first residue in st1 here is prot_pos=1 -> fl_idx=11, so 11 aa precede it in fl1!)
        #  - blue 'x' at [6..8) (between green X blocks)
        #  - green 'X' at [8..11) (in st1 prot_pos=5..7 -> fl_idx=19..21; gap since col 5 fl_idx=12 is 19-12-1=6 incl loop PPPP)
        #  - blue 'x' at [12..14) (trailing non-linear block after last X block; C-term of st1 after last X fl_idx=21 is 33-1-21 = 11)
        proj.alignment.set_nonlinear_columns(range(0, 2), True)
        proj.alignment.set_figure_columns(range(4, 6), True)
        proj.alignment.set_nonlinear_columns(range(6, 8), True)
        proj.alignment.set_figure_columns(range(8, 11), True)
        proj.alignment.set_nonlinear_columns(range(12, 14), True)

        by_id = {s.id: s for s in proj.structures}
        fasta = proj.alignment.export_fasta(by_id, line_width=0)
        recs = {}
        cur_h = None
        for line in fasta.splitlines():
            if line.startswith(">"):
                cur_h = line[1:].strip()
                recs[cur_h] = ""
            elif cur_h is not None:
                recs[cur_h] += line.strip()

        assert "sele" in recs
        assert len(recs["sele"]) == len(recs[st1.name]) == len(recs[st2.name])
        assert recs[st1.name].replace("-", "") == fl1
        assert recs[st2.name].replace("-", "") == fl2
        assert recs["sele"].count("X") == 5 and recs["sele"].count("x") == 6

        docx_out = tmp_path / "ignore_nl.docx"
        export_alignment_docx(proj, docx_out, DocxExportOptions(use_full_length_numbering=True))
        doc = Document(str(docx_out))
        p_st1 = next(p for p in doc.paragraphs if p.text.startswith(f"{st1.name}\t"))
        p_st2 = next(p for p in doc.paragraphs if p.text.startswith(f"{st2.name}\t"))

        # st1: before col 4 (fl_idx=11) -> "(11)"; between block [4,6) (last fl_idx=12) and [8,11) (first fl_idx=19) -> "( 6)" or "(6)";
        # after block [8,11) (last fl_idx=21) to end (len=33) -> "(11)"
        assert "(11)" in p_st1.text
        assert "( 6)" in p_st1.text or "(6)" in p_st1.text
        assert p_st1.text.endswith("(11)")
        # st2 starts at col 4 (prot_pos=4 -> fl_idx=7) for first X block -> "( 7)" or "(7)"
        assert "( 7)" in p_st2.text or "(7)" in p_st2.text
    finally:
        win.close()
        app.processEvents()


def test_standalone_prometeus_draw_msa_script(tmp_path: Path) -> None:
    import os
    import subprocess
    import sys
    from docx import Document
    from docx.enum.section import WD_ORIENT
    from docx.enum.text import WD_COLOR_INDEX
    from docx.shared import Pt, RGBColor
    from tests.conftest import build_synthetic_pdb_text

    app = QApplication.instance() or QApplication([])
    proj = ProjectState()
    win = MainWindow(proj)
    try:
        pdb_txt = build_synthetic_pdb_text(num_res_chain_a=12, include_ligand=False)
        st1 = load_structures_from_bytes(pdb_txt.encode(), "evo_like.pdb")[0]
        st2 = load_structures_from_bytes(pdb_txt.encode(), "perm_like.pdb")[0]

        fl1 = "NNNNNNNNNN" + "AFDK" + "PPPP" + "AFDKAFDK" + "CCCCCCC"
        st1.full_length_sequence = fl1
        st1.full_length_map = [10, 11, 12, 13] + [18 + i for i in range(8)]

        fl2 = "QQQ" + "".join(st2.residues[i].one_letter for i in st2.protein_residue_indices) + "RRRRR"
        st2.full_length_sequence = fl2
        st2.full_length_map = [3 + i for i in range(12)]

        proj.execute(AddStructuresCommand([st1, st2]), topic="all")
        proj.alignment.shift_whole_row(0, 3)
        proj.alignment.set_nonlinear_columns(range(0, 2), True)
        proj.alignment.set_figure_columns(range(4, 6), True)
        proj.alignment.set_nonlinear_columns(range(6, 8), True)
        proj.alignment.set_figure_columns(range(8, 11), True)
        proj.alignment.set_nonlinear_columns(range(12, 14), True)

        by_id = {s.id: s for s in proj.structures}
        fasta_txt = proj.alignment.export_fasta(by_id, line_width=0)
    finally:
        win.close()
        app.processEvents()

    # Parse exported FASTA to inject an SSE row and an external homolog outside Prometeus
    lines = fasta_txt.splitlines()
    assert lines[0] == ">sele"
    sele_seq = lines[1]
    n_cols = len(sele_seq)

    # Locate 1-based FASTA column of st1's first 'F' inside block 'X' for catalytic test
    st1_seq = lines[3]
    assert lines[2] == f">{st1.name}"
    first_x_col = sele_seq.index("X")
    cat_col_0 = next(c for c in range(first_x_col, n_cols) if sele_seq[c] in ("X", "x") and st1_seq[c] == "F")
    cat_col_1 = cat_col_0 + 1

    sse_seq = "".join("H" if ch == "X" else ("E" if ch == "x" else "-") for ch in sele_seq)
    extra_seq = "".join("F" if c == cat_col_0 else ("A" if sele_seq[c] in ("X", "x") else "-") for c in range(n_cols))

    extended_lines = [
        ">sele",
        sele_seq,
        ">sse",
        sse_seq,
        *lines[2:],
        ">ExtraHomolog added externally",
        extra_seq,
    ]
    fasta_path = tmp_path / "extended_aln.fasta"
    fasta_path.write_text("\n".join(extended_lines) + "\n", encoding="utf-8")

    script_path = Path(__file__).resolve().parents[1] / "scripts" / "prometeus_draw_msa.py"
    assert script_path.is_file()

    # Clear PYTHONPATH to prove zero dependency on prometeus or PySide6
    clean_env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    clean_env["PYTHONPATH"] = ""

    docx_path = tmp_path / "standalone_fig.docx"
    proc = subprocess.run(
        [
            sys.executable,
            str(script_path),
            "-i",
            str(fasta_path),
            "-o",
            str(docx_path),
            "-T",
            "0.75",
            "-g",
            "-c",
            f"{cat_col_1}:F",
            "--landscape",
            "--font-size",
            "7.0",
        ],
        cwd=str(tmp_path),
        env=clean_env,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "3 sequences" in proc.stdout

    doc = Document(str(docx_path))
    assert doc.sections[-1].orientation == WD_ORIENT.LANDSCAPE
    assert doc.styles["Normal"].font.size == Pt(7.0)

    p_sse = next(p for p in doc.paragraphs if p.text.startswith("sse\t"))
    assert "H" in p_sse.text and "E" in p_sse.text
    p_st1 = next(p for p in doc.paragraphs if p.text.startswith(f"{st1.name}\t"))
    p_st2 = next(p for p in doc.paragraphs if p.text.startswith(f"{st2.name}\t"))
    p_ext = next(p for p in doc.paragraphs if p.text.startswith("ExtraHomolog\t"))
    assert any(p.text.startswith("hydroph\t") for p in doc.paragraphs)
    assert any(p.text.startswith("polar\t") for p in doc.paragraphs)
    assert any("Threshold used: 0.75" in p.text and "non-linear block" in p.text for p in doc.paragraphs)

    # st1 linear counts match Prometeus exactly (ignoring 'x' blocks)
    assert "(11)" in p_st1.text
    assert "( 6)" in p_st1.text or "(6)" in p_st1.text
    assert p_st1.text.endswith("(11)")
    assert "( 7)" in p_st2.text or "(7)" in p_st2.text

    # Non-linear [n] markers are bold blue on all 3 proteins including ExtraHomolog
    for p in (p_st1, p_st2, p_ext):
        nl_runs = [r for r in p.runs if r.text.startswith("[") and r.text.endswith("]")]
        assert nl_runs
        assert all(r.font.bold and r.font.color.rgb == RGBColor(29, 78, 216) for r in nl_runs)

    # Catalytic column F receives black highlight + white bold text
    cat_runs = [r for r in p_st1.runs if r.text == "F" and r.font.highlight_color == WD_COLOR_INDEX.BLACK]
    assert cat_runs and cat_runs[0].font.bold and cat_runs[0].font.color.rgb == RGBColor(255, 255, 255)

    # Also test black-and-white (-b) mode
    bw_docx = tmp_path / "standalone_bw.docx"
    subprocess.run(
        [sys.executable, str(script_path), str(fasta_path), "-o", str(bw_docx), "-b", "-c", f"{cat_col_1}:F"],
        cwd=str(tmp_path),
        env=clean_env,
        check=True,
        capture_output=True,
        text=True,
    )
    doc_bw = Document(str(bw_docx))
    p_st1_bw = next(p for p in doc_bw.paragraphs if p.text.startswith(f"{st1.name}\t"))
    assert not any(
        r.font.highlight_color in (WD_COLOR_INDEX.YELLOW, WD_COLOR_INDEX.GRAY_50) for r in p_st1_bw.runs
    )
    assert any(r.font.highlight_color == WD_COLOR_INDEX.BLACK for r in p_st1_bw.runs)
