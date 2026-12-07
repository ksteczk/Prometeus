"""Core structural data model for proteins, residues, atoms, and transforms."""

from __future__ import annotations

from dataclasses import dataclass, field
import uuid

import numpy as np

from prometeus.core.bond_topology import Bond
from prometeus.core.constants import RGB, element_color


@dataclass(slots=True)
class Atom:
    """Single atom record belonging to a Residue in a ProteinStructure."""

    index: int
    name: str
    element: str
    residue_index: int
    is_backbone: bool
    b_factor: float = 0.0
    altloc: str = ""


@dataclass(slots=True)
class Residue:
    """Single residue (polymer amino acid or non-protein ligand/HETATM)."""

    index: int
    chain_id: str
    seq_num: int
    ins_code: str
    res_name: str
    one_letter: str
    is_protein: bool
    is_ligand: bool
    atom_indices: list[int] = field(default_factory=list)
    ca_atom_index: int | None = None
    c_atom_index: int | None = None
    n_atom_index: int | None = None
    sec_struct: str = " "  # 'H'=helix, 'E'=sheet, ' '=coil/loop

    @property
    def short_label(self) -> str:
        """Return compact Insight II-style residue identifier, e.g. 'A29'."""
        ins = self.ins_code.strip()
        return f"{self.chain_id}{self.seq_num}{ins}"

    @property
    def display_label(self) -> str:
        """Return SPDBV-style residue identifier, e.g. 'ALA 29'."""
        ins = self.ins_code.strip()
        return f"{self.res_name} {self.seq_num}{ins}"


@dataclass(slots=True)
class ResidueState:
    """Per-residue color and representation visibility state."""

    color: RGB | None = None  # None = element coloring (C white, O red, N blue, S yellow, H teal)
    show_ca: bool = True
    show_backbone: bool = False
    show_sidechain: bool = False
    show_ligand: bool = True


@dataclass
class ProteinStructure:
    """In-memory protein/ligand object with local coordinates and rigid 4x4 transform."""

    id: str
    name: str
    source_filename: str
    source_format: str  # "pdb" | "cif"
    raw_source_bytes: bytes
    selected_chains: list[str]
    atoms: list[Atom]
    coords_local: np.ndarray  # shape (N_atoms, 3), dtype float64
    residues: list[Residue]
    protein_residue_indices: list[int]
    ligand_residue_indices: list[int]
    bonds: list[Bond]
    ca_bonds: list[tuple[int, int, int, int]]  # (atom1, atom2, res1_idx, res2_idx)
    residue_states: list[ResidueState]
    transform: np.ndarray = field(default_factory=lambda: np.eye(4, dtype=np.float64))
    visible: bool = True
    combine_chains: bool = False
    include_ligands: bool = True
    include_waters: bool = False
    full_length_sequence: str | None = None
    full_length_header: str | None = None
    full_length_map: list[int | None] | None = None
    _render_arrays_cache: dict[str, np.ndarray] | None = field(
        default=None, init=False, repr=False, compare=False
    )

    def get_render_arrays(self) -> dict[str, np.ndarray]:
        """Return lazily cached NumPy arrays for fast vectorized rendering and picking."""
        if self._render_arrays_cache is not None:
            return self._render_arrays_cache

        n_atoms = len(self.atoms)
        n_res = len(self.residues)
        n_bonds = len(self.bonds)

        atom_res_idx = np.empty(n_atoms, dtype=np.int32)
        atom_is_ca = np.zeros(n_atoms, dtype=bool)
        atom_is_bb = np.zeros(n_atoms, dtype=bool)
        atom_is_lig = np.zeros(n_atoms, dtype=bool)
        atom_elem_rgb = np.empty((n_atoms, 3), dtype=np.float32)

        for i, at in enumerate(self.atoms):
            atom_res_idx[i] = at.residue_index
            is_lig = self.residues[at.residue_index].is_ligand
            atom_is_lig[i] = is_lig
            atom_is_bb[i] = at.is_backbone
            atom_is_ca[i] = (not is_lig) and (at.name == "CA")
            rgb = element_color(at.element)
            atom_elem_rgb[i] = (rgb[0] / 255.0, rgb[1] / 255.0, rgb[2] / 255.0)

        res_is_lig = np.fromiter((r.is_ligand for r in self.residues), dtype=bool, count=n_res)
        ca_arr = (
            np.asarray(self.ca_bonds, dtype=np.int64)
            if self.ca_bonds
            else np.zeros((0, 4), dtype=np.int64)
        )

        b_a1 = np.empty(n_bonds, dtype=np.int32)
        b_a2 = np.empty(n_bonds, dtype=np.int32)
        b_r1 = np.empty(n_bonds, dtype=np.int32)
        b_r2 = np.empty(n_bonds, dtype=np.int32)
        b_order = np.empty(n_bonds, dtype=np.int8)
        b_kind = np.empty(n_bonds, dtype=np.int8)

        for i, bond in enumerate(self.bonds):
            a1, a2 = bond.atom1, bond.atom2
            at1 = self.atoms[a1]
            at2 = self.atoms[a2]
            r1, r2 = at1.residue_index, at2.residue_index
            b_a1[i] = a1
            b_a2[i] = a2
            b_r1[i] = r1
            b_r2[i] = r2
            b_order[i] = bond.order
            if res_is_lig[r1] or res_is_lig[r2]:
                b_kind[i] = 4
            elif r1 != r2:
                b_kind[i] = 2 if (at1.is_backbone and at2.is_backbone) else 3
            else:
                b_kind[i] = 0 if (at1.is_backbone and at2.is_backbone) else 1

        lig_atoms_list: list[int] = []
        lig_atom_res_list: list[int] = []
        for r_idx in self.ligand_residue_indices:
            for a_idx in self.residues[r_idx].atom_indices:
                lig_atoms_list.append(a_idx)
                lig_atom_res_list.append(r_idx)

        self._render_arrays_cache = {
            "atom_res_idx": atom_res_idx,
            "atom_is_ca": atom_is_ca,
            "atom_is_bb": atom_is_bb,
            "atom_is_lig": atom_is_lig,
            "atom_elem_rgb": atom_elem_rgb,
            "res_is_lig": res_is_lig,
            "ca_arr": ca_arr,
            "b_a1": b_a1,
            "b_a2": b_a2,
            "b_r1": b_r1,
            "b_r2": b_r2,
            "b_order": b_order,
            "b_kind": b_kind,
            "lig_atoms": np.asarray(lig_atoms_list, dtype=np.int32),
            "lig_atom_res": np.asarray(lig_atom_res_list, dtype=np.int32),
        }
        return self._render_arrays_cache

    @staticmethod
    def new_id() -> str:
        return uuid.uuid4().hex[:12]

    def world_coords(self) -> np.ndarray:
        """Return transformed atom coordinates in world space, shape (N_atoms, 3)."""
        if len(self.coords_local) == 0:
            return self.coords_local.copy()
        rot = self.transform[:3, :3]
        trans = self.transform[:3, 3]
        return self.coords_local @ rot.T + trans

    def protein_ca_world_coords(self) -> tuple[np.ndarray, str, list[int]]:
        """Return (CA coords (M,3), 1-letter sequence, matching residue indices) for protein residues with CA."""
        world = self.world_coords()
        pts: list[np.ndarray] = []
        seq_chars: list[str] = []
        res_indices: list[int] = []
        for r_idx in self.protein_residue_indices:
            res = self.residues[r_idx]
            if res.ca_atom_index is not None:
                pts.append(world[res.ca_atom_index])
                seq_chars.append(res.one_letter)
                res_indices.append(r_idx)
        if not pts:
            return np.zeros((0, 3), dtype=np.float64), "", []
        return np.vstack(pts), "".join(seq_chars), res_indices

    def protein_sequence(self) -> str:
        """Return 1-letter sequence across protein_residue_indices."""
        return "".join(self.residues[idx].one_letter for idx in self.protein_residue_indices)

    def prot_pos_to_residue_index(self, prot_pos: int) -> int:
        """Map 0-based alignment residue index to `self.residues` index."""
        return self.protein_residue_indices[prot_pos]

    def residue_index_to_prot_pos(self, res_idx: int) -> int | None:
        """Map `self.residues` index to 0-based alignment residue index, or None for ligands."""
        res = self.residues[res_idx]
        if not res.is_protein:
            return None
        try:
            return self.protein_residue_indices.index(res_idx)
        except ValueError:
            return None

    def apply_rigid_transform(self, rot: np.ndarray, trans: np.ndarray) -> None:
        """Left-compose rigid transformation x' = R x + t onto `self.transform`."""
        delta = np.eye(4, dtype=np.float64)
        delta[:3, :3] = rot
        delta[:3, 3] = trans
        self.transform = delta @ self.transform

    def reset_transform(self) -> None:
        self.transform = np.eye(4, dtype=np.float64)

    def residue_label(self, res_idx: int) -> str:
        return self.residues[res_idx].short_label

    def set_all_ca(self, visible: bool) -> None:
        for idx in self.protein_residue_indices:
            self.residue_states[idx].show_ca = visible

    def set_all_backbone(self, visible: bool) -> None:
        for idx in self.protein_residue_indices:
            self.residue_states[idx].show_backbone = visible

    def set_all_sidechain(self, visible: bool) -> None:
        for idx in self.protein_residue_indices:
            self.residue_states[idx].show_sidechain = visible

    def set_all_ligands(self, visible: bool) -> None:
        for idx in self.ligand_residue_indices:
            self.residue_states[idx].show_ligand = visible
