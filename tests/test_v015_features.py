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
