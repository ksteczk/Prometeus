"""Build 3D line-segment vertex buffers from ProteinStructure state."""

from __future__ import annotations

import numpy as np

from prometeus.core.constants import (
    MARK_COLOR_TEAL,
    RGB,
    SUPERPOSE_COLOR_1,
    SUPERPOSE_COLOR_2,
    element_color,
)
from prometeus.core.project import InteractionMode, ProjectState
from prometeus.core.structure import ProteinStructure


def _norm_rgb(rgb: RGB) -> tuple[float, float, float]:
    return (rgb[0] / 255.0, rgb[1] / 255.0, rgb[2] / 255.0)


def _atom_rgb(st: ProteinStructure, atom_idx: int, override_rgb: RGB | None) -> tuple[float, float, float]:
    if override_rgb is not None:
        return _norm_rgb(override_rgb)
    atom = st.atoms[atom_idx]
    res_col = st.residue_states[atom.residue_index].color
    if res_col is not None:
        return _norm_rgb(res_col)
    return _norm_rgb(element_color(atom.element))


def _residue_ca_rgb(st: ProteinStructure, res_idx: int, override_rgb: RGB | None) -> tuple[float, float, float]:
    if override_rgb is not None:
        return _norm_rgb(override_rgb)
    res_col = st.residue_states[res_idx].color
    if res_col is not None:
        return _norm_rgb(res_col)
    return (1.0, 1.0, 1.0)  # Default C-alpha color (white carbon)


def _bond_perpendicular(v: np.ndarray) -> np.ndarray:
    """Return a deterministic unit vector perpendicular to bond direction `v`."""
    ref = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    perp = np.cross(v, ref)
    norm = float(np.linalg.norm(perp))
    if norm < 1e-5:
        perp = np.cross(v, np.array([1.0, 0.0, 0.0], dtype=np.float64))
        norm = float(np.linalg.norm(perp))
    if norm < 1e-8:
        return np.array([0.0, 1.0, 0.0], dtype=np.float64)
    return perp / norm


def _emit_split_line(
    out: list[float],
    p1: np.ndarray,
    p2: np.ndarray,
    c1: tuple[float, float, float],
    c2: tuple[float, float, float],
) -> None:
    mid = 0.5 * (p1 + p2)
    out.extend((float(p1[0]), float(p1[1]), float(p1[2]), c1[0], c1[1], c1[2]))
    out.extend((float(mid[0]), float(mid[1]), float(mid[2]), c1[0], c1[1], c1[2]))
    out.extend((float(mid[0]), float(mid[1]), float(mid[2]), c2[0], c2[1], c2[2]))
    out.extend((float(p2[0]), float(p2[1]), float(p2[2]), c2[0], c2[1], c2[2]))


def _emit_bond_with_order(
    out: list[float],
    p1: np.ndarray,
    p2: np.ndarray,
    c1: tuple[float, float, float],
    c2: tuple[float, float, float],
    order: int,
) -> None:
    v = p2 - p1
    if order == 1:
        _emit_split_line(out, p1, p2, c1, c2)
        return

    perp = _bond_perpendicular(v)
    if order == 2:
        off = perp * 0.055
        _emit_split_line(out, p1 + off, p2 + off, c1, c2)
        _emit_split_line(out, p1 - off, p2 - off, c1, c2)
        return

    if order == 3:
        off = perp * 0.075
        _emit_split_line(out, p1, p2, c1, c2)
        _emit_split_line(out, p1 + off, p2 + off, c1, c2)
        _emit_split_line(out, p1 - off, p2 - off, c1, c2)
        return

    # order == 4 (aromatic): solid main bond + inset dashed parallel line
    _emit_split_line(out, p1, p2, c1, c2)
    off = perp * 0.075
    s1 = p1 + 0.14 * v + off
    e1 = p1 + 0.44 * v + off
    s2 = p1 + 0.56 * v + off
    e2 = p1 + 0.86 * v + off
    out.extend((float(s1[0]), float(s1[1]), float(s1[2]), c1[0], c1[1], c1[2]))
    out.extend((float(e1[0]), float(e1[1]), float(e1[2]), c1[0], c1[1], c1[2]))
    out.extend((float(s2[0]), float(s2[1]), float(s2[2]), c2[0], c2[1], c2[2]))
    out.extend((float(e2[0]), float(e2[1]), float(e2[2]), c2[0], c2[1], c2[2]))


def _emit_cross(out: list[float], p: np.ndarray, radius: float, col: tuple[float, float, float]) -> None:
    x, y, z = float(p[0]), float(p[1]), float(p[2])
    r, g, b = col
    out.extend((x - radius, y, z, r, g, b, x + radius, y, z, r, g, b))
    out.extend((x, y - radius, z, r, g, b, x, y + radius, z, r, g, b))
    out.extend((x, y, z - radius, r, g, b, x, y, z + radius, r, g, b))


def _bond_perpendiculars_vec(v: np.ndarray) -> np.ndarray:
    """Return unit vectors perpendicular to each row of v (K, 3)."""
    n = len(v)
    if n == 0:
        return np.zeros((0, 3), dtype=np.float64)
    ref_z = np.broadcast_to(np.array([0.0, 0.0, 1.0], dtype=np.float64), (n, 3))
    perp = np.cross(v, ref_z)
    norm = np.linalg.norm(perp, axis=1)
    small = norm < 1e-5
    if np.any(small):
        ref_x = np.broadcast_to(np.array([1.0, 0.0, 0.0], dtype=np.float64), (int(np.sum(small)), 3))
        perp[small] = np.cross(v[small], ref_x)
        norm[small] = np.linalg.norm(perp[small], axis=1)
    tiny = norm < 1e-8
    if np.any(tiny):
        perp[tiny] = np.array([0.0, 1.0, 0.0], dtype=np.float64)
        norm[tiny] = 1.0
    return perp / norm[:, None]


def _emit_split_lines_vec(
    p1: np.ndarray,
    p2: np.ndarray,
    c1: np.ndarray,
    c2: np.ndarray,
) -> np.ndarray:
    """Vectorized half-bond line emitter returning (K*4, 6) float32."""
    k = len(p1)
    if k == 0:
        return np.zeros((0, 6), dtype=np.float32)
    mid = 0.5 * (p1 + p2)
    out = np.empty((k, 4, 6), dtype=np.float32)
    out[:, 0, :3] = p1
    out[:, 0, 3:] = c1
    out[:, 1, :3] = mid
    out[:, 1, 3:] = c1
    out[:, 2, :3] = mid
    out[:, 2, 3:] = c2
    out[:, 3, :3] = p2
    out[:, 3, 3:] = c2
    return out.reshape(-1, 6)


def _ss_residue_rgb_array(
    st: ProteinStructure,
    ss_colors: tuple[RGB, RGB, RGB],
) -> np.ndarray:
    """Return float32 (N_res, 3) colors mapping each residue's sec_struct to SS colors."""
    helix_rgb = np.array(_norm_rgb(ss_colors[0]), dtype=np.float32)
    strand_rgb = np.array(_norm_rgb(ss_colors[1]), dtype=np.float32)
    coil_rgb = np.array(_norm_rgb(ss_colors[2]), dtype=np.float32)
    arr = np.empty((len(st.residues), 3), dtype=np.float32)
    for idx, res in enumerate(st.residues):
        if res.sec_struct == "H":
            arr[idx] = helix_rgb
        elif res.sec_struct == "E":
            arr[idx] = strand_rgb
        else:
            arr[idx] = coil_rgb
    return arr


def _build_ca_trace_vertices(
    st: ProteinStructure,
    world: np.ndarray,
    override_rgb: RGB | None,
    *,
    color_scheme: str = "user",
    ss_colors: tuple[RGB, RGB, RGB] | None = None,
    marked_res_indices: set[int] | None = None,
) -> np.ndarray:
    """Vectorized C-alpha trace half-bond segment builder (K*4, 6) float32."""
    ra = st.get_render_arrays()
    ca_arr = ra["ca_arr"]
    if len(ca_arr) == 0:
        return np.zeros((0, 6), dtype=np.float32)

    ca_vis = np.fromiter((rs.show_ca for rs in st.residue_states), dtype=bool, count=len(st.residue_states))
    mask = ca_vis[ca_arr[:, 2]] & ca_vis[ca_arr[:, 3]]
    if not np.any(mask):
        return np.zeros((0, 6), dtype=np.float32)

    vis = ca_arr[mask]
    p1 = world[vis[:, 0]]
    p2 = world[vis[:, 1]]

    if override_rgb is not None:
        ov = np.array(_norm_rgb(override_rgb), dtype=np.float32)
        c1 = np.broadcast_to(ov, (len(vis), 3))
        c2 = c1
    else:
        if color_scheme == "secondary_structure" and ss_colors is not None:
            res_cols = _ss_residue_rgb_array(st, ss_colors)
        else:
            res_cols = np.ones((len(st.residue_states), 3), dtype=np.float32)
            for idx, rs in enumerate(st.residue_states):
                if rs.color is not None:
                    res_cols[idx] = _norm_rgb(rs.color)
        if marked_res_indices:
            res_cols = res_cols.copy()
            teal = np.array(_norm_rgb(MARK_COLOR_TEAL), dtype=np.float32)
            for r_i in marked_res_indices:
                if 0 <= r_i < len(res_cols):
                    res_cols[r_i] = teal
        c1 = res_cols[vis[:, 2]]
        c2 = res_cols[vis[:, 3]]

    return _emit_split_lines_vec(p1, p2, c1, c2)


def _build_all_atom_bond_vertices(
    st: ProteinStructure,
    world: np.ndarray,
    override_rgb: RGB | None,
    *,
    color_scheme: str = "user",
    ss_colors: tuple[RGB, RGB, RGB] | None = None,
    marked_res_indices: set[int] | None = None,
) -> list[np.ndarray]:
    """Fully vectorized builder for backbone, sidechain, and ligand bonds + ion crosses."""
    n_res = len(st.residue_states)
    if n_res == 0:
        return []

    show_bb = np.fromiter((rs.show_backbone for rs in st.residue_states), dtype=bool, count=n_res)
    show_sc = np.fromiter((rs.show_sidechain for rs in st.residue_states), dtype=bool, count=n_res)
    show_lig = np.fromiter((rs.show_ligand for rs in st.residue_states), dtype=bool, count=n_res)
    if not (np.any(show_bb) or np.any(show_sc) or np.any(show_lig)):
        return []

    ra = st.get_render_arrays()
    n_atoms = len(st.atoms)
    if override_rgb is not None:
        atom_rgb = np.broadcast_to(np.array(_norm_rgb(override_rgb), dtype=np.float32), (n_atoms, 3))
    else:
        atom_rgb = ra["atom_elem_rgb"].copy()
        atom_res = ra["atom_res_idx"]
        if color_scheme == "secondary_structure" and ss_colors is not None:
            ss_res_cols = _ss_residue_rgb_array(st, ss_colors)
            atom_is_prot = ~ra["atom_is_lig"]
            atom_rgb[atom_is_prot] = ss_res_cols[atom_res[atom_is_prot]]
            # Keep user/element coloring on ligands
            lig_has_col = ra["res_is_lig"] & np.fromiter(
                (rs.color is not None for rs in st.residue_states), dtype=bool, count=n_res
            )
            if np.any(lig_has_col):
                lig_col_arr = np.zeros((n_res, 3), dtype=np.float32)
                for r_i in np.flatnonzero(lig_has_col):
                    lig_col_arr[r_i] = _norm_rgb(st.residue_states[int(r_i)].color)
                atom_lig_col = lig_has_col[atom_res]
                atom_rgb[atom_lig_col] = lig_col_arr[atom_res[atom_lig_col]]
        else:
            has_col = np.fromiter((rs.color is not None for rs in st.residue_states), dtype=bool, count=n_res)
            if np.any(has_col):
                res_col_arr = np.zeros((n_res, 3), dtype=np.float32)
                for r_i in np.flatnonzero(has_col):
                    res_col_arr[r_i] = _norm_rgb(st.residue_states[int(r_i)].color)
                atom_has_col = has_col[atom_res]
                atom_rgb[atom_has_col] = res_col_arr[atom_res[atom_has_col]]
        if marked_res_indices:
            marked_res_mask = np.zeros(n_res, dtype=bool)
            for r_i in marked_res_indices:
                if 0 <= r_i < n_res:
                    marked_res_mask[r_i] = True
            atom_rgb[marked_res_mask[atom_res]] = np.array(_norm_rgb(MARK_COLOR_TEAL), dtype=np.float32)

    chunks: list[np.ndarray] = []
    b_kind = ra["b_kind"]
    b_r1 = ra["b_r1"]
    b_r2 = ra["b_r2"]
    b_a1 = ra["b_a1"]
    b_a2 = ra["b_a2"]
    b_order = ra["b_order"]
    res_is_lig = ra["res_is_lig"]

    vis_mask = np.zeros(len(b_kind), dtype=bool)
    if len(b_kind) > 0:
        k0 = b_kind == 0
        if np.any(k0):
            vis_mask[k0] = show_bb[b_r1[k0]]
        k1 = b_kind == 1
        if np.any(k1):
            vis_mask[k1] = show_sc[b_r1[k1]]
        k2 = b_kind == 2
        if np.any(k2):
            vis_mask[k2] = show_bb[b_r1[k2]] & show_bb[b_r2[k2]]
        k3 = b_kind == 3
        if np.any(k3):
            vis_mask[k3] = show_sc[b_r1[k3]] & show_sc[b_r2[k3]]
        k4 = b_kind == 4
        if np.any(k4):
            vis_mask[k4] = ((~res_is_lig[b_r1[k4]]) | show_lig[b_r1[k4]]) & (
                (~res_is_lig[b_r2[k4]]) | show_lig[b_r2[k4]]
            )

    if np.any(vis_mask):
        va1 = b_a1[vis_mask]
        va2 = b_a2[vis_mask]
        vord = b_order[vis_mask]

        # Single bonds (order == 1)
        m1 = vord == 1
        if np.any(m1):
            a1, a2 = va1[m1], va2[m1]
            chunks.append(_emit_split_lines_vec(world[a1], world[a2], atom_rgb[a1], atom_rgb[a2]))

        # Double bonds (order == 2)
        m2 = vord == 2
        if np.any(m2):
            a1, a2 = va1[m2], va2[m2]
            p1, p2 = world[a1], world[a2]
            c1, c2 = atom_rgb[a1], atom_rgb[a2]
            off = _bond_perpendiculars_vec(p2 - p1) * 0.055
            chunks.append(_emit_split_lines_vec(p1 + off, p2 + off, c1, c2))
            chunks.append(_emit_split_lines_vec(p1 - off, p2 - off, c1, c2))

        # Triple bonds (order == 3)
        m3 = vord == 3
        if np.any(m3):
            a1, a2 = va1[m3], va2[m3]
            p1, p2 = world[a1], world[a2]
            c1, c2 = atom_rgb[a1], atom_rgb[a2]
            off = _bond_perpendiculars_vec(p2 - p1) * 0.075
            chunks.append(_emit_split_lines_vec(p1, p2, c1, c2))
            chunks.append(_emit_split_lines_vec(p1 + off, p2 + off, c1, c2))
            chunks.append(_emit_split_lines_vec(p1 - off, p2 - off, c1, c2))

        # Aromatic bonds (order == 4): main bond + inset dashed parallel line
        m4 = vord == 4
        if np.any(m4):
            a1, a2 = va1[m4], va2[m4]
            p1, p2 = world[a1], world[a2]
            c1, c2 = atom_rgb[a1], atom_rgb[a2]
            v = p2 - p1
            off = _bond_perpendiculars_vec(v) * 0.075
            chunks.append(_emit_split_lines_vec(p1, p2, c1, c2))
            dash = np.empty((len(a1), 4, 6), dtype=np.float32)
            dash[:, 0, :3] = p1 + 0.14 * v + off
            dash[:, 0, 3:] = c1
            dash[:, 1, :3] = p1 + 0.44 * v + off
            dash[:, 1, 3:] = c1
            dash[:, 2, :3] = p1 + 0.56 * v + off
            dash[:, 2, 3:] = c2
            dash[:, 3, :3] = p1 + 0.86 * v + off
            dash[:, 3, 3:] = c2
            chunks.append(dash.reshape(-1, 6))

    # Single-atom ligands / metal ions drawn as 3D crosses
    lig_atoms = ra["lig_atoms"]
    if len(lig_atoms) > 0 and np.any(show_lig):
        lig_atom_res = ra["lig_atom_res"]
        vis_lig_mask = show_lig[lig_atom_res]
        if np.any(vis_lig_mask):
            bonded_mask = np.zeros(n_atoms, dtype=bool)
            if len(b_kind) > 0:
                vis_k4 = vis_mask & (b_kind == 4)
                if np.any(vis_k4):
                    bonded_mask[b_a1[vis_k4]] = True
                    bonded_mask[b_a2[vis_k4]] = True
            single_atoms = lig_atoms[vis_lig_mask & (~bonded_mask[lig_atoms])]
            if len(single_atoms) > 0:
                verts_cross: list[float] = []
                for a_idx in single_atoms:
                    c = atom_rgb[int(a_idx)]
                    _emit_cross(verts_cross, world[int(a_idx)], 0.45, (float(c[0]), float(c[1]), float(c[2])))
                chunks.append(np.asarray(verts_cross, dtype=np.float32).reshape(-1, 6))

    return chunks


def build_structure_line_vertices(
    st: ProteinStructure,
    override_rgb: RGB | None = None,
    *,
    color_scheme: str = "user",
    ss_colors: tuple[RGB, RGB, RGB] | None = None,
    ignore_visibility: bool = False,
    marked_res_indices: set[int] | None = None,
) -> np.ndarray:
    """Build interleaved float32 GL_LINES buffer (x, y, z, r, g, b) for one ProteinStructure."""
    if not ignore_visibility and not st.visible:
        return np.zeros((0, 6), dtype=np.float32)
    world = st.world_coords()
    if len(world) == 0:
        return np.zeros((0, 6), dtype=np.float32)

    chunks: list[np.ndarray] = []

    ca_verts = _build_ca_trace_vertices(
        st,
        world,
        override_rgb,
        color_scheme=color_scheme,
        ss_colors=ss_colors,
        marked_res_indices=marked_res_indices,
    )
    if len(ca_verts) > 0:
        chunks.append(ca_verts)

    chunks.extend(
        _build_all_atom_bond_vertices(
            st,
            world,
            override_rgb,
            color_scheme=color_scheme,
            ss_colors=ss_colors,
            marked_res_indices=marked_res_indices,
        )
    )

    if not chunks:
        return np.zeros((0, 6), dtype=np.float32)
    return chunks[0] if len(chunks) == 1 else np.vstack(chunks)


def build_overlay_line_vertices(project: ProjectState) -> np.ndarray:
    """Build selection highlights and superposition pair lines/markers."""
    verts: list[float] = []

    if project.selected_residues:
        sel_col = (0.2, 1.0, 1.0)
        by_struct: dict[str, list[int]] = {}
        for sid, r_idx in project.selected_residues:
            by_struct.setdefault(sid, []).append(r_idx)
        for st in project.structures:
            if not project.is_structure_rendered(st):
                continue
            r_indices = by_struct.get(st.id)
            if not r_indices:
                continue
            world = st.world_coords()
            if len(world) == 0:
                continue
            for r_idx in r_indices:
                if not (0 <= r_idx < len(st.residues)):
                    continue
                res = st.residues[r_idx]
                if res.ca_atom_index is not None:
                    _emit_cross(verts, world[res.ca_atom_index], 0.55, sel_col)
                elif res.atom_indices:
                    centroid = world[res.atom_indices].mean(axis=0)
                    _emit_cross(verts, centroid, 0.55, sel_col)

    if project.mode == InteractionMode.SUPERPOSE:
        s1 = project.structure_by_id(project.superpose.struct1_id) if project.superpose.struct1_id else None
        s2 = project.structure_by_id(project.superpose.struct2_id) if project.superpose.struct2_id else None
        if s1 is not None and s2 is not None:
            w1 = s1.world_coords()
            w2 = s2.world_coords()
            for a1, a2 in project.superpose.pairs:
                if a1 < len(w1) and a2 < len(w2):
                    p1, p2 = w1[a1], w2[a2]
                    _emit_cross(verts, p1, 0.65, _norm_rgb(SUPERPOSE_COLOR_1))
                    _emit_cross(verts, p2, 0.65, _norm_rgb(SUPERPOSE_COLOR_2))
                    verts.extend((float(p1[0]), float(p1[1]), float(p1[2]), 1.0, 1.0, 1.0))
                    verts.extend((float(p2[0]), float(p2[1]), float(p2[2]), 1.0, 1.0, 1.0))
        if project.superpose.pending_first_atom is not None:
            psid, pa_idx = project.superpose.pending_first_atom
            pst = project.structure_by_id(psid)
            if pst is not None:
                pw = pst.world_coords()
                if pa_idx < len(pw):
                    _emit_cross(verts, pw[pa_idx], 0.75, (1.0, 1.0, 0.2))

    if not verts:
        return np.zeros((0, 6), dtype=np.float32)
    return np.asarray(verts, dtype=np.float32).reshape(-1, 6)


def build_scene_line_vertices(project: ProjectState) -> np.ndarray:
    """Build interleaved float32 GL_LINES buffer (x, y, z, r, g, b) for the full project."""
    chunks: list[np.ndarray] = []
    in_sup = project.mode == InteractionMode.SUPERPOSE
    in_mark = project.mode == InteractionMode.MARK
    prefs = project.preferences
    ss_colors = (prefs.ss_helix_color, prefs.ss_strand_color, prefs.ss_coil_color)

    marked_by_struct: dict[str, set[int]] = {}
    if in_mark and project.selected_residues:
        for sid, r_idx in project.selected_residues:
            marked_by_struct.setdefault(sid, set()).add(r_idx)

    for st in project.structures:
        if not project.is_structure_rendered(st):
            continue
        override_rgb: RGB | None = None
        if in_sup:
            if st.id == project.superpose.struct1_id:
                override_rgb = SUPERPOSE_COLOR_1
            elif st.id == project.superpose.struct2_id:
                override_rgb = SUPERPOSE_COLOR_2
        sv = build_structure_line_vertices(
            st,
            override_rgb,
            color_scheme=prefs.color_scheme,
            ss_colors=ss_colors,
            ignore_visibility=True,
            marked_res_indices=marked_by_struct.get(st.id) if in_mark else None,
        )
        if len(sv) > 0:
            chunks.append(sv)

    ov = build_overlay_line_vertices(project)
    if len(ov) > 0:
        chunks.append(ov)

    if not chunks:
        return np.zeros((0, 6), dtype=np.float32)
    return chunks[0] if len(chunks) == 1 else np.vstack(chunks)


def collect_visible_pick_atoms(
    project: ProjectState,
) -> tuple[np.ndarray, list[tuple[str, int, int]]]:
    """Collect world coordinates and (struct_id, residue_idx, atom_idx) for currently displayed atoms."""
    coords_chunks: list[np.ndarray] = []
    meta: list[tuple[str, int, int]] = []

    for st in project.structures:
        if not project.is_structure_rendered(st) or len(st.atoms) == 0:
            continue
        world = st.world_coords()
        ra = st.get_render_arrays()
        n_res = len(st.residue_states)
        show_ca = np.fromiter((rs.show_ca for rs in st.residue_states), dtype=bool, count=n_res)
        show_bb = np.fromiter((rs.show_backbone for rs in st.residue_states), dtype=bool, count=n_res)
        show_sc = np.fromiter((rs.show_sidechain for rs in st.residue_states), dtype=bool, count=n_res)
        show_lig = np.fromiter((rs.show_ligand for rs in st.residue_states), dtype=bool, count=n_res)

        res_idx_arr = ra["atom_res_idx"]
        is_lig = ra["atom_is_lig"]
        is_bb = ra["atom_is_bb"]
        is_ca = ra["atom_is_ca"]

        prot_mask = (~is_lig) & (
            (is_ca & show_ca[res_idx_arr])
            | (is_bb & show_bb[res_idx_arr])
            | ((~is_bb) & show_sc[res_idx_arr])
        )
        lig_mask = is_lig & show_lig[res_idx_arr]
        picked_indices = np.flatnonzero(prot_mask | lig_mask)

        if len(picked_indices) > 0:
            coords_chunks.append(world[picked_indices])
            sid = st.id
            meta.extend((sid, int(res_idx_arr[int(a_idx)]), int(a_idx)) for a_idx in picked_indices)

    if not coords_chunks:
        return np.zeros((0, 3), dtype=np.float64), []
    return np.vstack(coords_chunks), meta
