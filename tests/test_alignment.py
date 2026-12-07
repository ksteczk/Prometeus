"""Tests for Insight II sequence alignment drag operations, TM-align sync, and FASTA export."""

from __future__ import annotations

from pathlib import Path

from prometeus.core.alignment import AlignmentModel
from prometeus.core.io.structure_io import load_structures_from_file
from prometeus.ui.sequence_win import compute_drag_column_delta


def _two_structures(tmp_path: Path):
    from tests.conftest import build_synthetic_pdb_text

    p1 = tmp_path / "p1.pdb"
    p2 = tmp_path / "p2.pdb"
    p1.write_text(build_synthetic_pdb_text(num_res_chain_a=6, include_ligand=False, include_water=False), encoding="utf-8")
    p2.write_text(build_synthetic_pdb_text(num_res_chain_a=6, include_ligand=False, include_water=False), encoding="utf-8")
    s1 = load_structures_from_file(p1)[0]
    s2 = load_structures_from_file(p2)[0]
    s1.name = "prot1"
    s2.name = "prot2"
    return s1, s2


def test_insight_drag_operations_and_invariants(tmp_path: Path) -> None:
    s1, s2 = _two_structures(tmp_path)
    by_id = {s1.id: s1, s2.id: s2}
    aln = AlignmentModel()
    aln.add_structure(s1)
    aln.add_structure(s2)

    # 1. RMB right at col 2 by 3 -> inserts 3 gaps before col 2
    aln.shift_suffix_right(0, 2, 3)
    assert aln.row_string(0, s1) == "AF---DKAF"
    assert aln.row_string(1, s2) == "AFDKAF---"
    aln.validate_invariants(by_id)

    # 2. RMB left at col 5 (where D now sits) by 2 -> shrinks insertion to 1
    aln.pull_suffix_left(0, 5, 2)
    aln.trim_common_edges()
    assert aln.row_string(0, s1) == "AF-DKAF"
    assert aln.row_string(1, s2) == "AFDKAF-"
    aln.validate_invariants(by_id)

    # 3. MMB on gap block at col 2, move right by 2
    aln.shift_gap_block(0, 2, 2)
    assert aln.row_string(0, s1) == "AFDK-AF"
    aln.validate_invariants(by_id)

    # 4. MMB on gap block at col 4, move left by 1
    aln.shift_gap_block(0, 4, -1)
    assert aln.row_string(0, s1) == "AFD-KAF"
    aln.validate_invariants(by_id)

    # 5. LMB drag left at col 2 ('D') by 2 -> prefix moves left, suffix stays aligned with row 1!
    # Row 0 before: "AFD-KAF" (K at col 4, A at 5, F at 6); Row 1: "AFDKAF-" (A at 4, F at 5)
    k_col_before = aln.residue_column(s1.id, 3)
    s2_res4_col_before = aln.residue_column(s2.id, 4)
    aln.shift_prefix_left(0, 2, 2)
    # Because row 0 had 0 leading gaps, all other rows got +2 leading gaps so suffix stays aligned!
    assert aln.residue_column(s1.id, 3) == k_col_before + 2
    assert aln.residue_column(s2.id, 4) == s2_res4_col_before + 2
    assert aln.residue_column(s1.id, 2) == 2  # prefix stayed left relative to shifted suffix!
    aln.validate_invariants(by_id)

    # 6. LMB drag right on residue at col 2 ('D') pulls prefix right into gap block
    aln.pull_prefix_right(0, 2, 2)
    aln.trim_common_edges()
    aln.validate_invariants(by_id)

    # 7. Whole row shift right & left
    aln.shift_whole_row(0, 2)
    assert aln.rows[0].cells[:2] == [None, None]
    aln.shift_whole_row(0, -2)
    aln.trim_common_edges()
    aln.validate_invariants(by_id)


def test_wrap_drag_delta_reorder_tmalign_and_fasta(tmp_path: Path) -> None:
    assert compute_drag_column_delta(start_vcol=5, cur_vcol=25) == 20
    assert compute_drag_column_delta(start_vcol=25, cur_vcol=5) == -20

    s1, s2 = _two_structures(tmp_path)
    by_id = {s1.id: s1, s2.id: s2}
    aln = AlignmentModel()
    aln.add_structure(s1)
    aln.add_structure(s2)

    aln.apply_pairwise_alignment(
        s1.id,
        s2.id,
        [0, 1, None, 2, 3, 4, 5],
        [0, 1, 2, None, 3, 4, 5],
    )
    assert aln.row_string(0, s1) == "AF-DKAF"
    assert aln.row_string(1, s2) == "AFD-KAF"
    aln.validate_invariants(by_id)

    aln.reorder_row(0, 1)
    fasta = aln.export_fasta(by_id, line_width=80)
    assert fasta.startswith(">prot2\nAFD-KAF\n>prot1\nAF-DKAF\n")


def test_tmalign_transfer_preserves_existing_manual_alignment(tmp_path: Path) -> None:
    from tests.conftest import build_synthetic_pdb_text

    p1 = tmp_path / "a.pdb"
    p2 = tmp_path / "b.pdb"
    p3 = tmp_path / "c.pdb"
    for p in (p1, p2, p3):
        p.write_text(build_synthetic_pdb_text(num_res_chain_a=6, include_ligand=False, include_water=False), encoding="utf-8")

    s_a = load_structures_from_file(p1)[0]
    s_b = load_structures_from_file(p2)[0]
    s_c = load_structures_from_file(p3)[0]
    s_a.name, s_b.name, s_c.name = "A", "B", "C"
    by_id = {s_a.id: s_a, s_b.id: s_b, s_c.id: s_c}

    aln = AlignmentModel()
    aln.add_structure(s_a)
    aln.add_structure(s_b)
    aln.add_structure(s_c)

    # Create manual alignment between A and B with gaps
    aln.shift_suffix_right(0, 2, 2)
    aln.shift_suffix_right(1, 5, 1)
    aln.trim_common_edges()
    aln.validate_invariants(by_id)

    # Record every column-level relationship between A and B before transfer
    pairs_ab_before = list(zip(aln.rows[0].cells, aln.rows[1].cells))

    # Transfer TM-align of C onto reference B, including insertions inside B and C
    aln.apply_pairwise_alignment(
        s_c.id,
        s_b.id,
        [0, 1, None, 2, 3, 4, 5],
        [0, 1, 2, 3, None, 4, 5],
    )
    aln.validate_invariants(by_id)

    # Every original (A, B) column correspondence must remain intact (only new gap-gap columns inserted)
    pairs_ab_after_nongap = [
        (a_c, b_c) for a_c, b_c in zip(aln.rows[0].cells, aln.rows[1].cells) if not (a_c is None and b_c is None)
    ]
    pairs_ab_before_nongap = [(a_c, b_c) for a_c, b_c in pairs_ab_before if not (a_c is None and b_c is None)]
    assert pairs_ab_after_nongap == pairs_ab_before_nongap
