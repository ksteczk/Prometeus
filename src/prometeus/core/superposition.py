"""Manual (Kabsch SVD) and automatic (TM-align) 3D protein superposition."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import tmtools

from prometeus.core.structure import ProteinStructure


@dataclass(frozen=True, slots=True)
class SuperpositionResult:
    """Rigid transformation mapping mobile -> target, plus alignment statistics."""

    rotation: np.ndarray        # (3, 3) float64
    translation: np.ndarray     # (3,) float64
    rmsd: float
    tm_score_mobile: float | None = None
    tm_score_target: float | None = None
    aligned_mobile_cells: list[int | None] | None = None
    aligned_target_cells: list[int | None] | None = None


def kabsch_superpose(mobile_pts: np.ndarray, target_pts: np.ndarray) -> SuperpositionResult:
    """Compute rigid transform (R, t) minimizing RMSD of (mobile @ R.T + t - target).

    Requires at least 3 atom pairs. Guarantees proper rotation (det(R) == +1).
    """
    mobile = np.asarray(mobile_pts, dtype=np.float64)
    target = np.asarray(target_pts, dtype=np.float64)
    if mobile.shape != target.shape or mobile.ndim != 2 or mobile.shape[1] != 3:
        raise ValueError("mobile_pts and target_pts must have identical shape (N, 3).")
    if mobile.shape[0] < 3:
        raise ValueError("At least 3 atom pairs are required for 3D Kabsch superposition.")

    m_mean = mobile.mean(axis=0)
    t_mean = target.mean(axis=0)
    m_centered = mobile - m_mean
    t_centered = target - t_mean

    cov = m_centered.T @ t_centered
    u, _s, vt = np.linalg.svd(cov)
    d = 1.0 if np.linalg.det(vt.T @ u.T) >= 0.0 else -1.0
    diag = np.diag([1.0, 1.0, d])
    rot = vt.T @ diag @ u.T
    trans = t_mean - rot @ m_mean

    transformed = mobile @ rot.T + trans
    rmsd = float(np.sqrt(np.mean(np.sum((transformed - target) ** 2, axis=1))))
    return SuperpositionResult(rotation=rot, translation=trans, rmsd=rmsd)


def _expand_tmtools_cells(
    aligned_seq: str,
    ca_prot_positions: list[int],
    total_protein_residues: int,
) -> list[int | None]:
    """Map TM-align sequence (with '-' gaps) onto full 0..total_protein_residues-1 indices."""
    ca_iter = iter(ca_prot_positions)
    raw_cells: list[int | None] = []
    for ch in aligned_seq:
        if ch == "-":
            raw_cells.append(None)
        else:
            raw_cells.append(next(ca_iter))

    # Fast path: all protein residues had CA
    if len(ca_prot_positions) == total_protein_residues:
        return raw_cells

    # Insert any non-CA protein residues right after the preceding CA residue
    present = set(ca_prot_positions)
    missing_after: dict[int, list[int]] = {}
    last_seen = -1
    for pos in range(total_protein_residues):
        if pos in present:
            last_seen = pos
        else:
            missing_after.setdefault(last_seen, []).append(pos)

    out: list[int | None] = []
    for m_pos in missing_after.get(-1, ()):
        out.append(m_pos)
    for cell in raw_cells:
        out.append(cell)
        if cell is not None and cell in missing_after:
            out.extend(missing_after[cell])
    return out


def tmalign_superpose(
    mobile_struct: ProteinStructure,
    target_struct: ProteinStructure,
) -> SuperpositionResult:
    """Run TM-align (via tmtools C++ bindings) to superpose `mobile_struct` onto `target_struct`."""
    m_coords, m_seq, m_res_indices = mobile_struct.protein_ca_world_coords()
    t_coords, t_seq, t_res_indices = target_struct.protein_ca_world_coords()

    if len(m_coords) < 3 or len(t_coords) < 3:
        raise ValueError("Both structures must have at least 3 C-alpha atoms for TM-align.")

    res = tmtools.tm_align(m_coords, t_coords, m_seq, t_seq)
    rot = np.asarray(res.u, dtype=np.float64)
    trans = np.asarray(res.t, dtype=np.float64)

    res_to_prot_m = {r_idx: i for i, r_idx in enumerate(mobile_struct.protein_residue_indices)}
    res_to_prot_t = {r_idx: i for i, r_idx in enumerate(target_struct.protein_residue_indices)}
    m_ca_prot = [res_to_prot_m[r] for r in m_res_indices]
    t_ca_prot = [res_to_prot_t[r] for r in t_res_indices]

    # Expand mobile and target aligned sequences simultaneously, keeping columns synchronized
    # when inserting rare non-CA protein residues.
    m_cells_raw = _expand_tmtools_cells(res.seqxA, m_ca_prot, len(mobile_struct.protein_residue_indices))
    t_cells_raw = _expand_tmtools_cells(res.seqyA, t_ca_prot, len(target_struct.protein_residue_indices))
    if len(m_cells_raw) != len(t_cells_raw):
        # Pad shorter if rare non-CA residues differed
        max_len = max(len(m_cells_raw), len(t_cells_raw))
        m_cells_raw.extend([None] * (max_len - len(m_cells_raw)))
        t_cells_raw.extend([None] * (max_len - len(t_cells_raw)))

    return SuperpositionResult(
        rotation=rot,
        translation=trans,
        rmsd=float(res.rmsd),
        tm_score_mobile=float(res.tm_norm_chain1),
        tm_score_target=float(res.tm_norm_chain2),
        aligned_mobile_cells=m_cells_raw,
        aligned_target_cells=t_cells_raw,
    )
