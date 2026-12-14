"""Manual (Kabsch SVD) and automatic (TM-align) 3D protein superposition."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import tmtools

from prometeus.core.structure import ProteinStructure

if TYPE_CHECKING:
    from prometeus.core.alignment import AlignmentModel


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


@dataclass(frozen=True, slots=True)
class ImproveFitResult:
    """Result of iterative SPDBV-style core refinement starting from current world pose."""

    rotation: np.ndarray        # (3, 3) float64 mapping initial mobile world coords -> refined world coords
    translation: np.ndarray     # (3,) float64
    rmsd: float
    initial_rmsd: float
    num_pairs: int
    iterations: int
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


def _sparse_order_preserving_dp(
    cur_m: np.ndarray,
    t_pts: np.ndarray,
    cutoff: float,
    m_ss: list[str] | None = None,
    t_ss: list[str] | None = None,
) -> list[tuple[int, int]]:
    """Find maximum-score strictly increasing 1-to-1 (i, j) pairs with ||cur_m[i] - t_pts[j]|| < cutoff."""
    m_len = len(cur_m)
    t_len = len(t_pts)
    if m_len == 0 or t_len == 0:
        return []

    diff = cur_m[:, None, :] - t_pts[None, :, :]
    dmat = np.sqrt(np.sum(diff * diff, axis=2))
    mask = dmat < cutoff
    if m_ss is not None and t_ss is not None:
        ss_ok = np.array([[a == b for b in t_ss] for a in m_ss], dtype=bool)
        mask &= ss_ok

    rows, cols = np.flatnonzero(mask) // t_len, np.flatnonzero(mask) % t_len
    if len(rows) == 0:
        return []

    scores = 1.0 - (dmat[rows, cols] / cutoff) ** 2 + 1e-4

    # Fenwick tree storing (best_score, node_idx) over target indices 1..t_len
    bit_score = np.zeros(t_len + 1, dtype=np.float64)
    bit_node = [-1] * (t_len + 1)

    def _query(idx_1based: int) -> tuple[float, int]:
        best_s = 0.0
        best_n = -1
        k = idx_1based
        while k > 0:
            if bit_score[k] > best_s:
                best_s = float(bit_score[k])
                best_n = bit_node[k]
            k -= k & -k
        return best_s, best_n

    def _update(idx_1based: int, val: float, node_id: int) -> None:
        k = idx_1based
        while k <= t_len:
            if val > bit_score[k]:
                bit_score[k] = val
                bit_node[k] = node_id
            k += k & -k

    nodes: list[tuple[int, int, int]] = []  # (i, j, prev_node)
    best_total = 0.0
    best_end_node = -1

    # Process grouped by row i so transitions are strictly i_prev < i and j_prev < j
    p = 0
    n_edges = len(rows)
    while p < n_edges:
        cur_i = int(rows[p])
        pending: list[tuple[int, float, int]] = []
        while p < n_edges and int(rows[p]) == cur_i:
            j = int(cols[p])
            prev_s, prev_n = _query(j)  # query j_1based - 1 == j (strict j_prev < j)
            cand_s = prev_s + float(scores[p])
            nid = len(nodes)
            nodes.append((cur_i, j, prev_n))
            pending.append((j + 1, cand_s, nid))
            if cand_s > best_total:
                best_total = cand_s
                best_end_node = nid
            p += 1
        for j1, val, nid in pending:
            _update(j1, val, nid)

    pairs: list[tuple[int, int]] = []
    cur_n = best_end_node
    while cur_n >= 0:
        i_idx, j_idx, prev_n = nodes[cur_n]
        pairs.append((i_idx, j_idx))
        cur_n = prev_n
    pairs.reverse()
    return pairs


def _pairs_to_full_alignment_cells(
    anchors: list[tuple[int, int]],
    total_mobile: int,
    total_target: int,
) -> tuple[list[int | None], list[int | None]]:
    """Build complete monotone alignment columns interleaving unmatched residues between anchors."""
    m_cells: list[int | None] = []
    t_cells: list[int | None] = []
    mi = 0
    ti = 0
    for mp, tp in anchors:
        while mi < mp:
            m_cells.append(mi)
            t_cells.append(None)
            mi += 1
        while ti < tp:
            m_cells.append(None)
            t_cells.append(ti)
            ti += 1
        m_cells.append(mp)
        t_cells.append(tp)
        mi = mp + 1
        ti = tp + 1
    while mi < total_mobile:
        m_cells.append(mi)
        t_cells.append(None)
        mi += 1
    while ti < total_target:
        m_cells.append(None)
        t_cells.append(ti)
        ti += 1
    return m_cells, t_cells


def improve_fit_superpose(
    mobile_struct: ProteinStructure,
    target_struct: ProteinStructure,
    *,
    ss_filter: str = "HE",
    mode: str = "3d_dp",
    alignment: AlignmentModel | None = None,
    cutoff: float = 3.5,
    max_iters: int = 8,
) -> ImproveFitResult:
    """Iteratively refine rigid superposition of *mobile_struct* onto *target_struct*.

    Parameters
    ----------
    ss_filter:
        ``"HE"`` (helices + strands), ``"E"`` (beta-strands only),
        ``"H"`` (alpha-helices only), or ``"ALL"`` (all residues).
    mode:
        ``"3d_dp"`` for SPDBV-style order-preserving 3D proximity refinement,
        or ``"alignment"`` to refine over already-aligned columns with outlier rejection.
    """
    allowed_ss: set[str] | None
    if ss_filter == "H":
        allowed_ss = {"H"}
    elif ss_filter == "E":
        allowed_ss = {"E"}
    elif ss_filter == "HE":
        allowed_ss = {"H", "E"}
    else:
        allowed_ss = None

    m_world = mobile_struct.world_coords()
    t_world = target_struct.world_coords()

    if mode == "alignment":
        if alignment is None:
            raise ValueError("Sequence alignment is required for 'alignment' Improve Fit mode.")
        r_m = alignment.row_index_by_id(mobile_struct.id)
        r_t = alignment.row_index_by_id(target_struct.id)
        if r_m is None or r_t is None:
            raise ValueError("Both structures must be present in the sequence alignment.")
        m_row = alignment.rows[r_m].cells
        t_row = alignment.rows[r_t].cells
        n_cols = min(len(m_row), len(t_row))
        pair_m_list: list[np.ndarray] = []
        pair_t_list: list[np.ndarray] = []
        pair_anchors: list[tuple[int, int]] = []
        for c in range(n_cols):
            mp = m_row[c]
            tp = t_row[c]
            if mp is None or tp is None:
                continue
            mr_idx = mobile_struct.protein_residue_indices[mp]
            tr_idx = target_struct.protein_residue_indices[tp]
            m_res = mobile_struct.residues[mr_idx]
            t_res = target_struct.residues[tr_idx]
            if m_res.ca_atom_index is None or t_res.ca_atom_index is None:
                continue
            if allowed_ss is not None:
                if m_res.sec_struct not in allowed_ss and t_res.sec_struct not in allowed_ss:
                    continue
                if m_res.sec_struct in ("H", "E") and t_res.sec_struct in ("H", "E") and m_res.sec_struct != t_res.sec_struct:
                    continue
            pair_m_list.append(m_world[m_res.ca_atom_index])
            pair_t_list.append(t_world[t_res.ca_atom_index])
            pair_anchors.append((mp, tp))

        if len(pair_m_list) < 3:
            raise ValueError("Fewer than 3 aligned C-alpha pairs match the selected secondary structure filter.")

        m_arr0 = np.vstack(pair_m_list)
        t_arr0 = np.vstack(pair_t_list)
        init_dists = np.linalg.norm(m_arr0 - t_arr0, axis=1)
        init_mask = init_dists < cutoff
        if int(np.sum(init_mask)) < 3:
            init_mask = np.ones(len(m_arr0), dtype=bool)
        initial_rmsd = float(np.sqrt(np.mean(init_dists[init_mask] ** 2)))

        cur_m = m_arr0.copy()
        keep = np.ones(len(m_arr0), dtype=bool)
        rot = np.eye(3, dtype=np.float64)
        trans = np.zeros(3, dtype=np.float64)
        prev_rmsd = initial_rmsd
        iters_done = 0

        for it in range(max(1, max_iters)):
            dists = np.linalg.norm(cur_m - t_arr0, axis=1)
            cand_keep = dists < cutoff
            if int(np.sum(cand_keep)) < 3:
                if it == 0:
                    cand_keep = np.ones(len(m_arr0), dtype=bool)
                else:
                    # Keep top-3 closest if everything exceeded cutoff slightly
                    cand_keep = np.zeros(len(m_arr0), dtype=bool)
                    cand_keep[np.argsort(dists)[:3]] = True
            res = kabsch_superpose(m_arr0[cand_keep], t_arr0[cand_keep])
            rot, trans = res.rotation, res.translation
            cur_m = m_arr0 @ rot.T + trans
            iters_done = it + 1
            if it > 0 and np.array_equal(cand_keep, keep) and abs(res.rmsd - prev_rmsd) < 1e-4:
                keep = cand_keep
                break
            keep = cand_keep
            prev_rmsd = res.rmsd

        final_anchors = [pair_anchors[i] for i in np.flatnonzero(keep)]
        m_cells, t_cells = _pairs_to_full_alignment_cells(
            final_anchors,
            len(mobile_struct.protein_residue_indices),
            len(target_struct.protein_residue_indices),
        )
        return ImproveFitResult(
            rotation=rot,
            translation=trans,
            rmsd=float(prev_rmsd),
            initial_rmsd=initial_rmsd,
            num_pairs=int(np.sum(keep)),
            iterations=iters_done,
            aligned_mobile_cells=m_cells,
            aligned_target_cells=t_cells,
        )

    # 3D Proximity DP refinement (SPDBV-style)
    def _collect_eligible(st: ProteinStructure, wcoords: np.ndarray) -> tuple[np.ndarray, list[int], list[str]]:
        pts_list: list[np.ndarray] = []
        pos_list: list[int] = []
        ss_list: list[str] = []
        for pos, r_idx in enumerate(st.protein_residue_indices):
            res = st.residues[r_idx]
            if res.ca_atom_index is None:
                continue
            if allowed_ss is not None and res.sec_struct not in allowed_ss:
                continue
            pts_list.append(wcoords[res.ca_atom_index])
            pos_list.append(pos)
            ss_list.append(res.sec_struct)
        if len(pts_list) < 3:
            return np.zeros((0, 3), dtype=np.float64), [], []
        return np.vstack(pts_list), pos_list, ss_list

    m_pts0, m_pos_list, m_ss_list = _collect_eligible(mobile_struct, m_world)
    t_pts, t_pos_list, t_ss_list = _collect_eligible(target_struct, t_world)
    if len(m_pts0) < 3 or len(t_pts) < 3:
        raise ValueError("Fewer than 3 residues match the selected secondary structure filter.")

    cur_m = m_pts0.copy()
    rot = np.eye(3, dtype=np.float64)
    trans = np.zeros(3, dtype=np.float64)
    prev_pairs: list[tuple[int, int]] = []
    prev_rmsd = 0.0
    initial_rmsd: float | None = None
    iters_done = 0

    for it in range(max(1, max_iters)):
        # Progressive gentle tightening on early iterations to pull core cleanly without trapping
        if it == 0:
            cur_cut = max(cutoff, cutoff + 1.0)
        elif it == 1:
            cur_cut = max(cutoff, cutoff + 0.5)
        else:
            cur_cut = cutoff

        pairs = _sparse_order_preserving_dp(
            cur_m,
            t_pts,
            cutoff=cur_cut,
            m_ss=m_ss_list if allowed_ss is not None else None,
            t_ss=t_ss_list if allowed_ss is not None else None,
        )
        if len(pairs) < 3 and it == 0:
            # Widen fallback search once if initial superposition was slightly loose
            pairs = _sparse_order_preserving_dp(
                cur_m,
                t_pts,
                cutoff=max(cur_cut + 2.5, 6.0),
                m_ss=m_ss_list if allowed_ss is not None else None,
                t_ss=t_ss_list if allowed_ss is not None else None,
            )
        if len(pairs) < 3:
            if it == 0:
                raise ValueError(
                    f"Only {len(pairs)} C-alpha pair(s) within {cutoff:.1f} Å — perform rough superposition first."
                )
            break

        m_idx = [p[0] for p in pairs]
        t_idx = [p[1] for p in pairs]
        if initial_rmsd is None:
            d0 = cur_m[m_idx] - t_pts[t_idx]
            initial_rmsd = float(np.sqrt(np.mean(np.sum(d0 * d0, axis=1))))

        res = kabsch_superpose(m_pts0[m_idx], t_pts[t_idx])
        rot, trans = res.rotation, res.translation
        cur_m = m_pts0 @ rot.T + trans
        iters_done = it + 1

        if it >= 2 and pairs == prev_pairs and abs(res.rmsd - prev_rmsd) < 1e-4:
            prev_rmsd = res.rmsd
            break
        prev_pairs = pairs
        prev_rmsd = res.rmsd

    if initial_rmsd is None or not prev_pairs:
        raise ValueError("Improve Fit could not find >= 3 equivalent C-alpha pairs.")

    anchors = [(m_pos_list[i], t_pos_list[j]) for i, j in prev_pairs]
    m_cells, t_cells = _pairs_to_full_alignment_cells(
        anchors,
        len(mobile_struct.protein_residue_indices),
        len(target_struct.protein_residue_indices),
    )
    return ImproveFitResult(
        rotation=rot,
        translation=trans,
        rmsd=float(prev_rmsd),
        initial_rmsd=float(initial_rmsd),
        num_pairs=len(prev_pairs),
        iterations=iters_done,
        aligned_mobile_cells=m_cells,
        aligned_target_cells=t_cells,
    )
