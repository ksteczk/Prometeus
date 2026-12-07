"""Bond topology and bond-order assignment for protein residues and ligands."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Iterable, Sequence

import numpy as np

from prometeus.core.constants import COVALENT_RADII, DEFAULT_COVALENT_RADIUS


@dataclass(frozen=True, slots=True)
class Bond:
    """Covalent bond connecting two atom indices within a ProteinStructure."""

    atom1: int
    atom2: int
    order: int = 1  # 1=single, 2=double, 3=triple, 4=aromatic


# Backbone bonds shared across all standard amino acids
_BACKBONE_BONDS: tuple[tuple[str, str, int], ...] = (
    ("N", "CA", 1),
    ("CA", "C", 1),
    ("C", "O", 2),
    ("C", "OXT", 1),
)

# Sidechain bond templates (atom_name_1, atom_name_2, bond_order)
_SIDECHAIN_BONDS: dict[str, tuple[tuple[str, str, int], ...]] = {
    "GLY": (),
    "ALA": (("CA", "CB", 1),),
    "VAL": (("CA", "CB", 1), ("CB", "CG1", 1), ("CB", "CG2", 1)),
    "LEU": (("CA", "CB", 1), ("CB", "CG", 1), ("CG", "CD1", 1), ("CG", "CD2", 1)),
    "ILE": (
        ("CA", "CB", 1),
        ("CB", "CG1", 1),
        ("CB", "CG2", 1),
        ("CG1", "CD1", 1),
        ("CG1", "CD", 1),
    ),
    "PRO": (
        ("CA", "CB", 1),
        ("CB", "CG", 1),
        ("CG", "CD", 1),
        ("CD", "N", 1),
    ),
    "PHE": (
        ("CA", "CB", 1),
        ("CB", "CG", 1),
        ("CG", "CD1", 4),
        ("CG", "CD2", 4),
        ("CD1", "CE1", 4),
        ("CD2", "CE2", 4),
        ("CE1", "CZ", 4),
        ("CE2", "CZ", 4),
    ),
    "TYR": (
        ("CA", "CB", 1),
        ("CB", "CG", 1),
        ("CG", "CD1", 4),
        ("CG", "CD2", 4),
        ("CD1", "CE1", 4),
        ("CD2", "CE2", 4),
        ("CE1", "CZ", 4),
        ("CE2", "CZ", 4),
        ("CZ", "OH", 1),
    ),
    "TRP": (
        ("CA", "CB", 1),
        ("CB", "CG", 1),
        ("CG", "CD1", 4),
        ("CG", "CD2", 4),
        ("CD1", "NE1", 4),
        ("NE1", "CE2", 4),
        ("CD2", "CE2", 4),
        ("CD2", "CE3", 4),
        ("CE2", "CZ2", 4),
        ("CE3", "CZ3", 4),
        ("CZ2", "CH2", 4),
        ("CZ3", "CH2", 4),
    ),
    "SER": (("CA", "CB", 1), ("CB", "OG", 1)),
    "THR": (("CA", "CB", 1), ("CB", "OG1", 1), ("CB", "CG2", 1)),
    "CYS": (("CA", "CB", 1), ("CB", "SG", 1)),
    "MET": (("CA", "CB", 1), ("CB", "CG", 1), ("CG", "SD", 1), ("SD", "CE", 1)),
    "MSE": (("CA", "CB", 1), ("CB", "CG", 1), ("CG", "SE", 1), ("SE", "CE", 1)),
    "ASN": (("CA", "CB", 1), ("CB", "CG", 1), ("CG", "OD1", 2), ("CG", "ND2", 1)),
    "GLN": (("CA", "CB", 1), ("CB", "CG", 1), ("CG", "CD", 1), ("CD", "OE1", 2), ("CD", "NE2", 1)),
    "ASP": (("CA", "CB", 1), ("CB", "CG", 1), ("CG", "OD1", 2), ("CG", "OD2", 1)),
    "GLU": (("CA", "CB", 1), ("CB", "CG", 1), ("CG", "CD", 1), ("CD", "OE1", 2), ("CD", "OE2", 1)),
    "LYS": (("CA", "CB", 1), ("CB", "CG", 1), ("CG", "CD", 1), ("CD", "CE", 1), ("CE", "NZ", 1)),
    "ARG": (
        ("CA", "CB", 1),
        ("CB", "CG", 1),
        ("CG", "CD", 1),
        ("CD", "NE", 1),
        ("NE", "CZ", 1),
        ("CZ", "NH1", 1),
        ("CZ", "NH2", 2),
    ),
    "HIS": (
        ("CA", "CB", 1),
        ("CB", "CG", 1),
        ("CG", "ND1", 4),
        ("CG", "CD2", 4),
        ("ND1", "CE1", 4),
        ("CD2", "NE2", 4),
        ("CE1", "NE2", 4),
    ),
}

# Alias protonation/variant residue names to canonical templates
_TEMPLATE_ALIASES: dict[str, str] = {
    "HSD": "HIS",
    "HSE": "HIS",
    "HSP": "HIS",
    "HID": "HIS",
    "HIE": "HIS",
    "HIP": "HIS",
    "CYX": "CYS",
    "CYM": "CYS",
    "CSS": "CYS",
    "GLH": "GLU",
    "ASH": "ASP",
    "LYN": "LYS",
    "ARN": "ARG",
    "SEC": "CYS",
}


def _covalent_radius(element: str) -> float:
    return COVALENT_RADII.get(element.strip().upper(), DEFAULT_COVALENT_RADIUS)


def _infer_ligand_bond_order(el1: str, el2: str, dist: float) -> int:
    """Heuristic bond order from element pair and interatomic distance."""
    pair = tuple(sorted((el1.upper(), el2.upper())))
    if pair == ("C", "O") and dist < 1.29:
        return 2
    if pair == ("C", "N"):
        if dist < 1.20:
            return 3
        if dist < 1.32:
            return 2
    if pair == ("C", "C"):
        if dist < 1.24:
            return 3
        if dist < 1.38:
            return 2
    if pair == ("O", "P") and dist < 1.54:
        return 2
    if pair == ("O", "S") and dist < 1.49:
        return 2
    if pair == ("N", "N") and dist < 1.28:
        return 2
    return 1


def infer_distance_bonds(
    atom_indices: Sequence[int],
    elements: Sequence[str],
    coords: np.ndarray,
    *,
    infer_orders: bool = True,
    existing_pairs: set[tuple[int, int]] | None = None,
) -> list[Bond]:
    """Infer covalent bonds among `atom_indices` using covalent radii (vectorized)."""
    n = len(atom_indices)
    if n < 2:
        return []

    seen = set(existing_pairs) if existing_pairs else set()
    idx_arr = np.asarray(atom_indices, dtype=np.int64)
    sub_coords = coords[idx_arr]
    elems = [elements[idx].strip().upper() for idx in atom_indices]
    radii = np.array([_covalent_radius(el) for el in elems], dtype=np.float64)
    is_h = np.array([el in ("H", "D") for el in elems], dtype=bool)

    diff = sub_coords[:, None, :] - sub_coords[None, :, :]
    dist2 = np.sum(diff * diff, axis=2)
    max_d = radii[:, None] + radii[None, :] + 0.45

    tri = np.triu(np.ones((n, n), dtype=bool), k=1)
    hh_excl = is_h[:, None] & is_h[None, :]
    valid = tri & (~hh_excl) & (dist2 > 0.16) & (dist2 <= max_d * max_d)

    rows_i, cols_j = np.nonzero(valid)
    bonds: list[Bond] = []
    for k in range(len(rows_i)):
        i = int(rows_i[k])
        j = int(cols_j[k])
        ai = int(atom_indices[i])
        aj = int(atom_indices[j])
        pair = (ai, aj) if ai < aj else (aj, ai)
        if pair in seen:
            continue
        dist = math.sqrt(float(dist2[i, j]))
        order = _infer_ligand_bond_order(elems[i], elems[j], dist) if infer_orders else 1
        bonds.append(Bond(pair[0], pair[1], order))
        seen.add(pair)
    return bonds


def build_residue_bonds(
    res_name: str,
    atom_indices: Sequence[int],
    atom_names: Sequence[str],
    elements: Sequence[str],
    coords: np.ndarray,
    *,
    is_protein: bool,
    ccd_bonds: Iterable[tuple[str, str, int]] | None = None,
) -> list[Bond]:
    """Build intra-residue covalent bonds with bond orders."""
    name_to_idx: dict[str, int] = {}
    for idx in atom_indices:
        aname = atom_names[idx].strip()
        if aname not in name_to_idx:
            name_to_idx[aname] = idx

    bonds: list[Bond] = []
    seen_pairs: set[tuple[int, int]] = set()

    def add_named_bond(n1: str, n2: str, order: int) -> None:
        i1 = name_to_idx.get(n1)
        i2 = name_to_idx.get(n2)
        if i1 is None or i2 is None or i1 == i2:
            return
        pair = (i1, i2) if i1 < i2 else (i2, i1)
        if pair not in seen_pairs:
            seen_pairs.add(pair)
            bonds.append(Bond(pair[0], pair[1], order))

    upper_name = res_name.strip().upper()
    canonical = _TEMPLATE_ALIASES.get(upper_name, upper_name)

    if is_protein and canonical in _SIDECHAIN_BONDS:
        for n1, n2, order in _BACKBONE_BONDS:
            add_named_bond(n1, n2, order)
        for n1, n2, order in _SIDECHAIN_BONDS[canonical]:
            add_named_bond(n1, n2, order)

        # Attach hydrogens (if present in PDB/CIF) to nearest heavy atom by distance
        h_indices = [idx for idx in atom_indices if elements[idx].strip().upper() in ("H", "D")]
        if h_indices:
            h_set = set(h_indices)
            heavy_indices = [idx for idx in atom_indices if idx not in h_set]
            if heavy_indices:
                h_coords = coords[np.asarray(h_indices, dtype=np.int64)]
                heavy_coords = coords[np.asarray(heavy_indices, dtype=np.int64)]
                diff = h_coords[:, None, :] - heavy_coords[None, :, :]
                dist2 = np.sum(diff * diff, axis=2)
                best_cols = np.argmin(dist2, axis=1)
                for row_h, hi in enumerate(h_indices):
                    col_k = int(best_cols[row_h])
                    d2 = float(dist2[row_h, col_k])
                    if 0.16 < d2 < 1.65 * 1.65:
                        best_heavy = heavy_indices[col_k]
                        pair = (hi, best_heavy) if hi < best_heavy else (best_heavy, hi)
                        if pair not in seen_pairs:
                            seen_pairs.add(pair)
                            bonds.append(Bond(pair[0], pair[1], 1))
        return bonds

    # Non-standard residue or ligand: use CCD bonds if provided, plus distance fallback
    if ccd_bonds:
        for n1, n2, order in ccd_bonds:
            add_named_bond(n1, n2, order)
        if bonds:
            return bonds

    return infer_distance_bonds(atom_indices, elements, coords, infer_orders=True)
