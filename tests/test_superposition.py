"""Tests for Kabsch SVD and TM-align (tmtools) 3D superposition conventions."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from prometeus.core.io.structure_io import load_structures_from_file
from prometeus.core.superposition import kabsch_superpose, tmalign_superpose
from tests.conftest import build_synthetic_pdb_text


def _rotation_z(theta: float) -> np.ndarray:
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]], dtype=np.float64)


def test_kabsch_exact_recovery_and_validation() -> None:
    pts = np.array(
        [
            [1.0, 2.0, 0.5],
            [4.0, -1.0, 2.0],
            [0.5, 5.0, -3.0],
            [-2.0, 1.5, 4.0],
        ],
        dtype=np.float64,
    )
    rot_true = _rotation_z(1.1)
    trans_true = np.array([12.0, -7.5, 4.25], dtype=np.float64)
    target = pts @ rot_true.T + trans_true

    res = kabsch_superpose(pts, target)
    assert res.rmsd < 1e-12
    assert np.isclose(np.linalg.det(res.rotation), 1.0)
    aligned = pts @ res.rotation.T + res.translation
    assert np.allclose(aligned, target, atol=1e-10)

    with pytest.raises(ValueError):
        kabsch_superpose(pts[:2], target[:2])


def test_tmalign_superposes_mobile_onto_target(tmp_path: Path) -> None:
    rot_true = _rotation_z(0.85)
    trans_true = np.array([15.0, -8.0, 6.0], dtype=np.float64)

    p_mob = tmp_path / "mobile.pdb"
    p_tgt = tmp_path / "target.pdb"
    p_mob.write_text(build_synthetic_pdb_text(num_res_chain_a=24, include_ligand=False, include_water=False), encoding="utf-8")
    p_tgt.write_text(
        build_synthetic_pdb_text(num_res_chain_a=24, include_ligand=False, include_water=False, rot=rot_true, trans=trans_true),
        encoding="utf-8",
    )

    mobile = load_structures_from_file(p_mob)[0]
    target = load_structures_from_file(p_tgt)[0]

    res = tmalign_superpose(mobile, target)
    assert res.rmsd < 0.05
    assert res.tm_score_mobile is not None and res.tm_score_mobile > 0.99

    mobile.apply_rigid_transform(res.rotation, res.translation)
    m_ca, _seq, _ = mobile.protein_ca_world_coords()
    t_ca, _seq2, _ = target.protein_ca_world_coords()
    assert np.max(np.abs(m_ca - t_ca)) < 0.05
