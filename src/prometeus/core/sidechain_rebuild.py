"""Self-contained Dunbrack-style multi-rotamer sidechain packing & rebuilding."""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np

from prometeus.core.bond_topology import Bond, _TEMPLATE_ALIASES, build_residue_bonds
from prometeus.core.structure import Atom, ProteinStructure, Residue, ResidueState

# Van der Waals radii (Angstroms) for heavy-atom steric & packing energy
_VDW_RADIUS: dict[str, float] = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "SE": 1.90,
}

# Complementary H-bond / salt-bridge polarity tags:
# D = donor, A = acceptor, B = both donor & acceptor, + = positive ionizable, - = negative ionizable
_POLAR_ATOM_ROLE: dict[tuple[str, str], str] = {
    ("*", "N"): "D",
    ("*", "O"): "A",
    ("*", "OXT"): "-",
    ("SER", "OG"): "B",
    ("THR", "OG1"): "B",
    ("TYR", "OH"): "B",
    ("CYS", "SG"): "D",
    ("ASN", "OD1"): "A",
    ("ASN", "ND2"): "D",
    ("GLN", "OE1"): "A",
    ("GLN", "NE2"): "D",
    ("ASP", "OD1"): "-",
    ("ASP", "OD2"): "-",
    ("GLU", "OE1"): "-",
    ("GLU", "OE2"): "-",
    ("HIS", "ND1"): "+",
    ("HIS", "NE2"): "+",
    ("LYS", "NZ"): "+",
    ("ARG", "NE"): "+",
    ("ARG", "NH1"): "+",
    ("ARG", "NH2"): "+",
    ("TRP", "NE1"): "D",
}

# Template geometry builder per canonical amino acid.
# Steps use IUPAC-exact NeRF angles; chi1 / chi2 / chi3 placeholders are substituted per rotamer.
# Format: (atom_name, elem, p1, p2, p3, bond_len, bond_angle_deg, dihed_spec)
# dihed_spec is either float (fixed deg) or tuple (var_name, offset_deg).
_SC_TEMPLATES: dict[str, tuple[tuple[str, str, str, str, str, float, float, float | tuple[str, float]], ...]] = {
    "GLY": (),
    "ALA": (),
    "PRO": (),
    "VAL": (
        ("CG1", "C", "N", "CA", "CB", 1.521, 110.5, ("chi1", 0.0)),
        ("CG2", "C", "N", "CA", "CB", 1.521, 110.5, ("chi1", 122.0)),
    ),
    "LEU": (
        ("CG", "C", "N", "CA", "CB", 1.530, 116.3, ("chi1", 0.0)),
        ("CD1", "C", "CA", "CB", "CG", 1.521, 110.5, ("chi2", 0.0)),
        ("CD2", "C", "CA", "CB", "CG", 1.521, 110.5, ("chi2", 122.0)),
    ),
    "ILE": (
        ("CG1", "C", "N", "CA", "CB", 1.530, 110.4, ("chi1", 0.0)),
        ("CG2", "C", "N", "CA", "CB", 1.521, 110.5, ("chi1", -122.0)),
        ("CD1", "C", "CA", "CB", "CG1", 1.513, 113.8, ("chi2", 0.0)),
    ),
    "SER": (
        ("OG", "O", "N", "CA", "CB", 1.417, 110.8, ("chi1", 0.0)),
    ),
    "THR": (
        ("OG1", "O", "N", "CA", "CB", 1.433, 109.6, ("chi1", 0.0)),
        ("CG2", "C", "N", "CA", "CB", 1.521, 110.5, ("chi1", -120.0)),
    ),
    "CYS": (
        ("SG", "S", "N", "CA", "CB", 1.808, 114.4, ("chi1", 0.0)),
    ),
    "MET": (
        ("CG", "C", "N", "CA", "CB", 1.520, 114.1, ("chi1", 0.0)),
        ("SD", "S", "CA", "CB", "CG", 1.803, 112.7, ("chi2", 0.0)),
        ("CE", "C", "CB", "CG", "SD", 1.791, 100.9, ("chi3", 0.0)),
    ),
    "MSE": (
        ("CG", "C", "N", "CA", "CB", 1.520, 114.1, ("chi1", 0.0)),
        ("SE", "SE", "CA", "CB", "CG", 1.940, 112.7, ("chi2", 0.0)),
        ("CE", "C", "CB", "CG", "SE", 1.940, 100.0, ("chi3", 0.0)),
    ),
    "ASN": (
        ("CG", "C", "N", "CA", "CB", 1.516, 112.6, ("chi1", 0.0)),
        ("OD1", "O", "CA", "CB", "CG", 1.231, 120.8, ("chi2", 0.0)),
        ("ND2", "N", "CA", "CB", "CG", 1.328, 116.4, ("chi2", 180.0)),
    ),
    "ASP": (
        ("CG", "C", "N", "CA", "CB", 1.516, 112.6, ("chi1", 0.0)),
        ("OD1", "O", "CA", "CB", "CG", 1.249, 118.4, ("chi2", 0.0)),
        ("OD2", "O", "CA", "CB", "CG", 1.249, 118.4, ("chi2", 180.0)),
    ),
    "GLN": (
        ("CG", "C", "N", "CA", "CB", 1.520, 114.1, ("chi1", 0.0)),
        ("CD", "C", "CA", "CB", "CG", 1.516, 112.6, ("chi2", 0.0)),
        ("OE1", "O", "CB", "CG", "CD", 1.231, 120.8, ("chi3", 0.0)),
        ("NE2", "N", "CB", "CG", "CD", 1.328, 116.4, ("chi3", 180.0)),
    ),
    "GLU": (
        ("CG", "C", "N", "CA", "CB", 1.520, 114.1, ("chi1", 0.0)),
        ("CD", "C", "CA", "CB", "CG", 1.516, 112.6, ("chi2", 0.0)),
        ("OE1", "O", "CB", "CG", "CD", 1.249, 118.4, ("chi3", 0.0)),
        ("OE2", "O", "CB", "CG", "CD", 1.249, 118.4, ("chi3", 180.0)),
    ),
    "LYS": (
        ("CG", "C", "N", "CA", "CB", 1.520, 114.1, ("chi1", 0.0)),
        ("CD", "C", "CA", "CB", "CG", 1.520, 111.3, ("chi2", 0.0)),
        ("CE", "C", "CB", "CG", "CD", 1.520, 111.3, ("chi3", 0.0)),
        ("NZ", "N", "CG", "CD", "CE", 1.489, 111.9, ("chi4", 0.0)),
    ),
    "ARG": (
        ("CG", "C", "N", "CA", "CB", 1.520, 114.1, ("chi1", 0.0)),
        ("CD", "C", "CA", "CB", "CG", 1.520, 111.3, ("chi2", 0.0)),
        ("NE", "N", "CB", "CG", "CD", 1.460, 112.0, ("chi3", 0.0)),
        ("CZ", "C", "CG", "CD", "NE", 1.329, 124.2, ("chi4", 0.0)),
        ("NH1", "N", "CD", "NE", "CZ", 1.326, 120.0, 0.0),
        ("NH2", "N", "CD", "NE", "CZ", 1.326, 120.0, 180.0),
    ),
    # Planar aromatic rings verified under exact IUPAC NeRF
    "PHE": (
        ("CG", "C", "N", "CA", "CB", 1.502, 113.8, ("chi1", 0.0)),
        ("CD1", "C", "CA", "CB", "CG", 1.384, 120.7, ("chi2", 0.0)),
        ("CD2", "C", "CA", "CB", "CG", 1.384, 120.7, ("chi2", 180.0)),
        ("CE1", "C", "CB", "CG", "CD1", 1.382, 120.7, 180.0),
        ("CE2", "C", "CB", "CG", "CD2", 1.382, 120.7, 180.0),
        ("CZ", "C", "CG", "CD1", "CE1", 1.382, 120.0, 0.0),
    ),
    "TYR": (
        ("CG", "C", "N", "CA", "CB", 1.502, 113.8, ("chi1", 0.0)),
        ("CD1", "C", "CA", "CB", "CG", 1.389, 120.7, ("chi2", 0.0)),
        ("CD2", "C", "CA", "CB", "CG", 1.389, 120.7, ("chi2", 180.0)),
        ("CE1", "C", "CB", "CG", "CD1", 1.382, 121.0, 180.0),
        ("CE2", "C", "CB", "CG", "CD2", 1.382, 121.0, 180.0),
        ("CZ", "C", "CG", "CD1", "CE1", 1.378, 119.6, 0.0),
        ("OH", "O", "CD1", "CE1", "CZ", 1.376, 119.8, 180.0),
    ),
    "HIS": (
        ("CG", "C", "N", "CA", "CB", 1.497, 113.8, ("chi1", 0.0)),
        ("ND1", "N", "CA", "CB", "CG", 1.371, 122.7, ("chi2", 0.0)),
        ("CD2", "C", "CA", "CB", "CG", 1.354, 131.2, ("chi2", 180.0)),
        ("CE1", "C", "CB", "CG", "ND1", 1.320, 109.3, 180.0),
        ("NE2", "N", "CB", "CG", "CD2", 1.374, 107.2, 180.0),
    ),
    "TRP": (
        ("CG", "C", "N", "CA", "CB", 1.498, 113.6, ("chi1", 0.0)),
        ("CD1", "C", "CA", "CB", "CG", 1.365, 126.9, ("chi2", 0.0)),
        ("CD2", "C", "CA", "CB", "CG", 1.433, 126.8, ("chi2", 180.0)),
        ("NE1", "N", "CB", "CG", "CD1", 1.374, 110.2, 180.0),
        ("CE2", "C", "CB", "CG", "CD2", 1.409, 107.2, 180.0),
        ("CE3", "C", "CB", "CG", "CD2", 1.398, 133.9, 0.0),
        ("CZ2", "C", "CG", "CD2", "CE2", 1.394, 122.4, 180.0),
        ("CZ3", "C", "CG", "CD2", "CE3", 1.382, 118.9, 180.0),
        ("CH2", "C", "CD2", "CE2", "CZ2", 1.368, 117.5, 0.0),
    ),
}

# Backbone-dependent Dunbrack-style rotamer library:
# residue -> list of (chi1, chi2, chi3, chi4, p_H, p_E, p_L)
_ROTAMER_LIB: dict[str, tuple[tuple[float, float, float, float, float, float, float], ...]] = {
    "VAL": (
        (175.0, 0.0, 0.0, 0.0, 0.48, 0.78, 0.65),
        (-62.0, 0.0, 0.0, 0.0, 0.47, 0.14, 0.22),
        (65.0, 0.0, 0.0, 0.0, 0.05, 0.08, 0.13),
    ),
    "THR": (
        (-60.0, 0.0, 0.0, 0.0, 0.72, 0.36, 0.42),
        (62.0, 0.0, 0.0, 0.0, 0.14, 0.44, 0.38),
        (178.0, 0.0, 0.0, 0.0, 0.14, 0.20, 0.20),
    ),
    "SER": (
        (-62.0, 0.0, 0.0, 0.0, 0.62, 0.28, 0.35),
        (65.0, 0.0, 0.0, 0.0, 0.18, 0.44, 0.40),
        (178.0, 0.0, 0.0, 0.0, 0.20, 0.28, 0.25),
    ),
    "CYS": (
        (-62.0, 0.0, 0.0, 0.0, 0.72, 0.50, 0.56),
        (178.0, 0.0, 0.0, 0.0, 0.22, 0.34, 0.28),
        (65.0, 0.0, 0.0, 0.0, 0.06, 0.16, 0.16),
    ),
    "ILE": (
        (-62.0, 170.0, 0.0, 0.0, 0.62, 0.52, 0.50),
        (-62.0, -60.0, 0.0, 0.0, 0.18, 0.16, 0.18),
        (175.0, 170.0, 0.0, 0.0, 0.08, 0.16, 0.12),
        (175.0, 62.0, 0.0, 0.0, 0.04, 0.07, 0.06),
        (62.0, 170.0, 0.0, 0.0, 0.04, 0.05, 0.08),
        (-62.0, 62.0, 0.0, 0.0, 0.02, 0.02, 0.03),
        (62.0, -60.0, 0.0, 0.0, 0.02, 0.02, 0.03),
    ),
    "LEU": (
        (-64.0, 176.0, 0.0, 0.0, 0.56, 0.52, 0.52),
        (178.0, 64.0, 0.0, 0.0, 0.26, 0.32, 0.26),
        (-64.0, -64.0, 0.0, 0.0, 0.08, 0.06, 0.07),
        (178.0, 176.0, 0.0, 0.0, 0.04, 0.04, 0.05),
        (-64.0, 64.0, 0.0, 0.0, 0.03, 0.03, 0.05),
        (64.0, 176.0, 0.0, 0.0, 0.02, 0.02, 0.03),
        (64.0, 64.0, 0.0, 0.0, 0.01, 0.01, 0.02),
    ),
    "PHE": (
        (-65.0, 95.0, 0.0, 0.0, 0.56, 0.42, 0.46),
        (180.0, 75.0, 0.0, 0.0, 0.28, 0.36, 0.30),
        (65.0, 90.0, 0.0, 0.0, 0.04, 0.12, 0.12),
        (-65.0, -25.0, 0.0, 0.0, 0.08, 0.06, 0.07),
        (180.0, -75.0, 0.0, 0.0, 0.04, 0.04, 0.05),
    ),
    "TYR": (
        (-65.0, 95.0, 0.0, 0.0, 0.56, 0.42, 0.46),
        (180.0, 75.0, 0.0, 0.0, 0.28, 0.36, 0.30),
        (65.0, 90.0, 0.0, 0.0, 0.04, 0.12, 0.12),
        (-65.0, -25.0, 0.0, 0.0, 0.08, 0.06, 0.07),
        (180.0, -75.0, 0.0, 0.0, 0.04, 0.04, 0.05),
    ),
    "HIS": (
        (-65.0, -75.0, 0.0, 0.0, 0.42, 0.34, 0.36),
        (-65.0, 95.0, 0.0, 0.0, 0.24, 0.18, 0.20),
        (180.0, 70.0, 0.0, 0.0, 0.20, 0.26, 0.22),
        (180.0, -80.0, 0.0, 0.0, 0.10, 0.14, 0.12),
        (65.0, -80.0, 0.0, 0.0, 0.02, 0.04, 0.05),
        (65.0, 80.0, 0.0, 0.0, 0.02, 0.04, 0.05),
    ),
    "TRP": (
        (-65.0, 95.0, 0.0, 0.0, 0.46, 0.32, 0.36),
        (-65.0, -80.0, 0.0, 0.0, 0.22, 0.18, 0.20),
        (180.0, 75.0, 0.0, 0.0, 0.18, 0.26, 0.22),
        (180.0, -85.0, 0.0, 0.0, 0.10, 0.14, 0.12),
        (65.0, -90.0, 0.0, 0.0, 0.02, 0.05, 0.05),
        (65.0, 85.0, 0.0, 0.0, 0.02, 0.05, 0.05),
    ),
    "ASN": (
        (-65.0, -30.0, 0.0, 0.0, 0.52, 0.38, 0.42),
        (-65.0, 95.0, 0.0, 0.0, 0.18, 0.14, 0.18),
        (180.0, 20.0, 0.0, 0.0, 0.16, 0.26, 0.20),
        (180.0, -45.0, 0.0, 0.0, 0.08, 0.10, 0.08),
        (65.0, -10.0, 0.0, 0.0, 0.03, 0.06, 0.06),
        (65.0, 45.0, 0.0, 0.0, 0.03, 0.06, 0.06),
    ),
    "ASP": (
        (-65.0, -25.0, 0.0, 0.0, 0.54, 0.38, 0.42),
        (-65.0, 40.0, 0.0, 0.0, 0.18, 0.14, 0.18),
        (180.0, 15.0, 0.0, 0.0, 0.18, 0.28, 0.22),
        (180.0, -50.0, 0.0, 0.0, 0.06, 0.10, 0.08),
        (65.0, -10.0, 0.0, 0.0, 0.04, 0.10, 0.10),
    ),
    "MET": (
        (-65.0, 180.0, 180.0, 0.0, 0.34, 0.30, 0.30),
        (-65.0, 180.0, -70.0, 0.0, 0.26, 0.22, 0.22),
        (-65.0, -65.0, -70.0, 0.0, 0.18, 0.14, 0.16),
        (180.0, 180.0, 70.0, 0.0, 0.10, 0.16, 0.14),
        (180.0, 65.0, 70.0, 0.0, 0.06, 0.10, 0.10),
        (65.0, 180.0, 70.0, 0.0, 0.06, 0.08, 0.08),
    ),
    "GLN": (
        (-65.0, 180.0, -15.0, 0.0, 0.38, 0.32, 0.34),
        (-65.0, -65.0, -35.0, 0.0, 0.24, 0.16, 0.18),
        (180.0, 180.0, 20.0, 0.0, 0.18, 0.26, 0.22),
        (180.0, 65.0, -30.0, 0.0, 0.10, 0.12, 0.12),
        (-65.0, 65.0, 30.0, 0.0, 0.06, 0.08, 0.08),
        (65.0, 180.0, 15.0, 0.0, 0.04, 0.06, 0.06),
    ),
    "GLU": (
        (-65.0, 180.0, -10.0, 0.0, 0.40, 0.34, 0.35),
        (-65.0, -65.0, -25.0, 0.0, 0.24, 0.16, 0.18),
        (180.0, 180.0, 10.0, 0.0, 0.18, 0.26, 0.22),
        (180.0, 65.0, -25.0, 0.0, 0.08, 0.12, 0.12),
        (-65.0, 65.0, 30.0, 0.0, 0.06, 0.06, 0.07),
        (65.0, 180.0, 0.0, 0.0, 0.04, 0.06, 0.06),
    ),
    "LYS": (
        (-65.0, 180.0, 180.0, 180.0, 0.36, 0.32, 0.32),
        (-65.0, 180.0, -65.0, 180.0, 0.18, 0.16, 0.16),
        (-65.0, -65.0, 180.0, 180.0, 0.14, 0.10, 0.12),
        (180.0, 180.0, 180.0, 180.0, 0.16, 0.22, 0.20),
        (180.0, 65.0, 180.0, 180.0, 0.08, 0.10, 0.10),
        (180.0, 180.0, 65.0, 180.0, 0.04, 0.06, 0.05),
        (65.0, 180.0, 180.0, 180.0, 0.04, 0.04, 0.05),
    ),
    "ARG": (
        (-65.0, 180.0, 180.0, 180.0, 0.32, 0.28, 0.28),
        (-65.0, 180.0, -65.0, 175.0, 0.20, 0.16, 0.18),
        (-65.0, -65.0, 180.0, 180.0, 0.14, 0.10, 0.12),
        (180.0, 180.0, 180.0, 180.0, 0.16, 0.22, 0.20),
        (180.0, 180.0, 65.0, -175.0, 0.08, 0.10, 0.10),
        (180.0, 65.0, 180.0, 180.0, 0.06, 0.08, 0.06),
        (65.0, 180.0, 180.0, 180.0, 0.04, 0.06, 0.06),
    ),
}
_ROTAMER_LIB["MSE"] = _ROTAMER_LIB["MET"]


def _nerf(
    a: np.ndarray,
    b: np.ndarray,
    c: np.ndarray,
    length: float,
    angle_deg: float,
    dihed_deg: float,
) -> np.ndarray:
    """Place atom D bonded to C using exact IUPAC Natural Extension Reference Frame (A-B-C-D)."""
    bc = c - b
    bc_n = float(np.linalg.norm(bc))
    bc = bc / bc_n if bc_n > 1e-8 else np.array([1.0, 0.0, 0.0], dtype=np.float64)
    ab = b - a
    n = np.cross(ab, bc)
    n_norm = float(np.linalg.norm(n))
    if n_norm < 1e-8:
        perp = np.array([1.0, 0.0, 0.0]) if abs(bc[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        n = np.cross(perp, bc)
        n = n / float(np.linalg.norm(n))
    else:
        n = n / n_norm
    m = np.cross(n, bc)
    th = math.radians(angle_deg)
    ph = math.radians(dihed_deg)
    return c + length * (
        -math.cos(th) * bc
        + math.sin(th) * math.cos(ph) * m
        + math.sin(th) * math.sin(ph) * n
    )


def _dihedral_deg(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    b0 = -1.0 * (b - a)
    b1 = c - b
    b1_n = float(np.linalg.norm(b1))
    if b1_n < 1e-8:
        return 0.0
    b1 = b1 / b1_n
    b2 = d - c
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(float(np.dot(np.cross(b1, v), w)), float(np.dot(v, w))))


def _ramachandran_class(phi_deg: float | None, psi_deg: float | None) -> str:
    if phi_deg is None or psi_deg is None:
        return "L"
    if -125.0 <= phi_deg <= -25.0 and -75.0 <= psi_deg <= 15.0:
        return "H"
    if -180.0 <= phi_deg <= -45.0 and (psi_deg >= 75.0 or psi_deg <= -135.0):
        return "E"
    return "L"


def _place_l_cb(n_pos: np.ndarray, ca_pos: np.ndarray, c_pos: np.ndarray) -> np.ndarray:
    """Place ideal L-amino acid CB atom from backbone (N, CA, C)."""
    u = n_pos - ca_pos
    un = float(np.linalg.norm(u))
    u = u / un if un > 1e-8 else np.array([1.0, 0.0, 0.0], dtype=np.float64)

    v = c_pos - ca_pos
    vn = float(np.linalg.norm(v))
    v = v / vn if vn > 1e-8 else np.array([0.0, 1.0, 0.0], dtype=np.float64)

    bis = -(u + v)
    bn = float(np.linalg.norm(bis))
    bis = bis / bn if bn > 1e-8 else np.array([0.0, 0.0, 1.0], dtype=np.float64)

    n_up = np.cross(u, v)
    nn = float(np.linalg.norm(n_up))
    n_up = n_up / nn if nn > 1e-8 else np.array([0.0, 0.0, 1.0], dtype=np.float64)

    denom = max(0.2, float(-np.dot(bis, u)))
    c_bis = min(0.95, max(0.2, -math.cos(math.radians(110.4)) / denom))
    c_n = math.sqrt(max(0.0, 1.0 - c_bis * c_bis))
    return ca_pos + 1.530 * (c_bis * bis + c_n * n_up)


def _place_pro_cg_cb_ring(
    n_pos: np.ndarray,
    ca_pos: np.ndarray,
    c_pos: np.ndarray,
    existing: dict[str, np.ndarray],
) -> dict[str, np.ndarray]:
    """Place missing PRO ring atoms (CB, CD, CG) with tight N-CD-CG-CB closure."""
    added: dict[str, np.ndarray] = {}
    if "CB" not in existing:
        cb = _place_l_cb(n_pos, ca_pos, c_pos)
        added["CB"] = cb
        existing["CB"] = cb
    if "CD" not in existing:
        u_ca_n = n_pos - ca_pos
        u_ca_n = u_ca_n / max(1e-8, float(np.linalg.norm(u_ca_n)))
        cb_dir = existing["CB"] - ca_pos
        perp = cb_dir - np.dot(cb_dir, u_ca_n) * u_ca_n
        pn = float(np.linalg.norm(perp))
        perp = perp / pn if pn > 1e-8 else np.array([0.0, 1.0, 0.0], dtype=np.float64)
        cd_dir = math.cos(math.radians(72.0)) * (-u_ca_n) + math.sin(math.radians(72.0)) * perp
        cd = n_pos + 1.473 * (cd_dir / float(np.linalg.norm(cd_dir)))
        added["CD"] = cd
        existing["CD"] = cd
    if "CG" not in existing:
        cb = existing["CB"]
        cd = existing["CD"]
        mid = 0.5 * (cb + cd)
        half_d = 0.5 * float(np.linalg.norm(cd - cb))
        h_out = math.sqrt(max(0.05, 1.50 * 1.50 - half_d * half_d))
        out_dir = mid - 0.5 * (ca_pos + n_pos)
        on = float(np.linalg.norm(out_dir))
        out_dir = out_dir / on if on > 1e-8 else np.array([0.0, 0.0, 1.0], dtype=np.float64)
        cg = mid + h_out * out_dir
        added["CG"] = cg
        existing["CG"] = cg
    return added


def _build_missing_from_chis(
    steps: tuple[tuple[str, str, str, str, str, float, float, float | tuple[str, float]], ...],
    base_xyz: dict[str, np.ndarray],
    chi1: float,
    chi2: float,
    chi3: float,
    chi4: float,
) -> tuple[list[tuple[str, str]], np.ndarray]:
    """Evaluate missing sidechain atoms for a specific (chi1, chi2, chi3, chi4) rotamer."""
    chi_vals = {"chi1": chi1, "chi2": chi2, "chi3": chi3, "chi4": chi4}
    work = dict(base_xyz)
    meta: list[tuple[str, str]] = []
    pts: list[np.ndarray] = []
    for aname, elem, p1, p2, p3, blen, bang, dspec in steps:
        if aname in work:
            continue
        if p1 in work and p2 in work and p3 in work:
            if isinstance(dspec, tuple):
                dihed = chi_vals[dspec[0]] + dspec[1]
            else:
                dihed = float(dspec)
            pos = _nerf(work[p1], work[p2], work[p3], blen, bang, dihed)
            work[aname] = pos
            meta.append((aname, elem))
            pts.append(pos)
    arr = np.vstack(pts) if pts else np.zeros((0, 3), dtype=np.float64)
    return meta, arr


def _polar_role(res_name: str, atom_name: str) -> str:
    return _POLAR_ATOM_ROLE.get((res_name, atom_name)) or _POLAR_ATOM_ROLE.get(("*", atom_name), "")


def _is_polar_complementary(r1: str, r2: str) -> float:
    """Return favorable energy bonus (<= 0) for polar H-bond / salt-bridge pairs."""
    if not r1 or not r2:
        return 0.0
    if (r1 == "+" and r2 == "-") or (r1 == "-" and r2 == "+"):
        return -1.4
    d_set = ("D", "B", "+")
    a_set = ("A", "B", "-")
    if (r1 in d_set and r2 in a_set) or (r2 in d_set and r1 in a_set):
        return -0.75
    return 0.0


def _score_batch_vs_targets(
    cand_pts: np.ndarray,      # (K, A, 3)
    cand_radii: np.ndarray,    # (A,)
    cand_roles: list[str],     # len A
    tgt_pts: np.ndarray,       # (B, 3)
    tgt_radii: np.ndarray,     # (B,)
    tgt_roles: list[str],      # len B
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized vdW clash + packing + polar H-bond score for K rotamers vs one target atom group.

    Returns ``(total_energy[K], clash_energy[K])``.
    """
    k_cnt, a_cnt, _ = cand_pts.shape
    if a_cnt == 0 or len(tgt_pts) == 0:
        z = np.zeros(k_cnt, dtype=np.float64)
        return z, z

    diff = cand_pts[:, :, None, :] - tgt_pts[None, None, :, :]  # (K, A, B, 3)
    dist = np.sqrt(np.sum(diff * diff, axis=3) + 1e-12)         # (K, A, B)
    r_sum = cand_radii[None, :, None] + tgt_radii[None, None, :]  # (1, A, B)

    # Hard/soft repulsion for d < 0.82 * r_sum, gentle warning up to 0.90 * r_sum, packing well [0.90, 1.32] * r_sum
    d_clash = 0.82 * r_sum
    overlap = np.maximum(0.0, d_clash - dist)
    e_clash = 45.0 * np.sum((overlap / 0.55) ** 2, axis=(1, 2))

    soft_over = np.maximum(0.0, 0.90 * r_sum - dist)
    e_soft = 1.8 * np.sum((soft_over / 0.35) ** 2, axis=(1, 2))

    pack_mask = (dist >= 0.90 * r_sum) & (dist <= 1.32 * r_sum)
    e_pack = -0.10 * np.sum(pack_mask, axis=(1, 2))

    e_polar = np.zeros(k_cnt, dtype=np.float64)
    for ai, r_a in enumerate(cand_roles):
        if not r_a:
            continue
        for bj, r_b in enumerate(tgt_roles):
            bonus = _is_polar_complementary(r_a, r_b)
            if bonus >= 0.0:
                continue
            d_max = 3.85 if bonus <= -1.2 else 3.40
            hit = (dist[:, ai, bj] >= 2.50) & (dist[:, ai, bj] <= d_max)
            e_polar[hit] += bonus

    e_tot = e_clash + e_soft + e_pack + e_polar
    return e_tot, e_clash


def rebuild_missing_sidechains(st: ProteinStructure) -> tuple[ProteinStructure, int, int]:
    """Rebuild & pack missing heavy sidechain atoms on protein residues of *st*.

    Uses backbone-dependent Dunbrack-style rotamers and multi-pass ICM optimization
    to minimize steric clashes while rewarding vdW packing and polar contacts.
    Existing atom coordinates are preserved verbatim.
    Returns ``(new_struct, n_residues_rebuilt, n_atoms_added)``.
    """
    from prometeus.core.io.structure_io import structure_to_pdb_bytes

    coords = st.coords_local
    prot_set = set(st.protein_residue_indices)
    res_to_prot_pos = {r_idx: pos for pos, r_idx in enumerate(st.protein_residue_indices)}

    ca_by_prot_pos: dict[int, np.ndarray] = {}
    n_by_prot_pos: dict[int, np.ndarray] = {}
    c_by_prot_pos: dict[int, np.ndarray] = {}
    for pos, r_idx in enumerate(st.protein_residue_indices):
        r = st.residues[r_idx]
        if r.ca_atom_index is not None:
            ca_by_prot_pos[pos] = coords[r.ca_atom_index]
        if r.n_atom_index is not None:
            n_by_prot_pos[pos] = coords[r.n_atom_index]
        if r.c_atom_index is not None:
            c_by_prot_pos[pos] = coords[r.c_atom_index]

    # Compute (phi, psi) backbone torsion class per protein residue
    rama_by_res: dict[int, str] = {}
    m_prot = len(st.protein_residue_indices)
    for pos, r_idx in enumerate(st.protein_residue_indices):
        ch = st.residues[r_idx].chain_id
        phi = None
        psi = None
        if (
            pos > 0
            and st.residues[st.protein_residue_indices[pos - 1]].chain_id == ch
            and (pos - 1) in c_by_prot_pos
            and pos in n_by_prot_pos
            and pos in ca_by_prot_pos
            and pos in c_by_prot_pos
        ):
            if float(np.linalg.norm(c_by_prot_pos[pos - 1] - n_by_prot_pos[pos])) < 2.2:
                phi = _dihedral_deg(c_by_prot_pos[pos - 1], n_by_prot_pos[pos], ca_by_prot_pos[pos], c_by_prot_pos[pos])
        if (
            pos + 1 < m_prot
            and st.residues[st.protein_residue_indices[pos + 1]].chain_id == ch
            and pos in n_by_prot_pos
            and pos in ca_by_prot_pos
            and pos in c_by_prot_pos
            and (pos + 1) in n_by_prot_pos
        ):
            if float(np.linalg.norm(c_by_prot_pos[pos] - n_by_prot_pos[pos + 1])) < 2.2:
                psi = _dihedral_deg(n_by_prot_pos[pos], ca_by_prot_pos[pos], c_by_prot_pos[pos], n_by_prot_pos[pos + 1])
        rama_by_res[r_idx] = _ramachandran_class(phi, psi)

    # Collect per-residue candidate rotamer ensembles for residues missing sidechain atoms
    # Each entry in `pack_jobs`: dict with residue info + candidate arrays `(K, A, 3)`
    pack_jobs: list[dict] = []
    cb_fixed_additions: dict[int, tuple[str, str, np.ndarray]] = {}  # for ALA / CB when PRO uses fixed ring
    pro_fixed_additions: dict[int, list[tuple[str, str, np.ndarray]]] = {}

    # Fixed atom metadata for environment scoring (all pre-existing atoms)
    n_orig_atoms = len(st.atoms)
    orig_radii = np.array([_VDW_RADIUS.get(a.element, 1.70) for a in st.atoms], dtype=np.float64)
    orig_roles = [_polar_role(_TEMPLATE_ALIASES.get(st.residues[a.residue_index].res_name, st.residues[a.residue_index].res_name), a.name) for a in st.atoms]
    orig_res_idx = np.array([a.residue_index for a in st.atoms], dtype=np.int32)
    orig_atom_names = [a.name for a in st.atoms]

    for r_idx, res in enumerate(st.residues):
        if r_idx not in prot_set or not res.is_protein:
            continue
        tmpl = _TEMPLATE_ALIASES.get(res.res_name, res.res_name)
        steps = _SC_TEMPLATES.get(tmpl)
        if tmpl == "GLY" or steps is None:
            continue

        existing_xyz = {st.atoms[a_i].name: coords[a_i] for a_i in res.atom_indices}
        ca_pos = existing_xyz.get("CA")
        if ca_pos is None:
            continue

        n_pos = existing_xyz.get("N")
        c_pos = existing_xyz.get("C")
        if n_pos is None or c_pos is None:
            ppos = res_to_prot_pos[r_idx]
            prev_ca = ca_by_prot_pos.get(ppos - 1) if ppos > 0 and st.residues[st.protein_residue_indices[ppos - 1]].chain_id == res.chain_id else None
            next_ca = ca_by_prot_pos.get(ppos + 1) if ppos + 1 < m_prot and st.residues[st.protein_residue_indices[ppos + 1]].chain_id == res.chain_id else None
            if n_pos is None:
                if prev_ca is not None:
                    d = prev_ca - ca_pos
                    dn = float(np.linalg.norm(d))
                    n_pos = ca_pos + 1.458 * (d / dn if dn > 1e-8 else np.array([-1.0, 0.0, 0.0]))
                elif next_ca is not None:
                    d = ca_pos - next_ca
                    dn = float(np.linalg.norm(d))
                    n_pos = ca_pos + 1.458 * (d / dn if dn > 1e-8 else np.array([-1.0, 0.0, 0.0]))
                else:
                    n_pos = ca_pos + np.array([-1.458, 0.0, 0.0], dtype=np.float64)
            if c_pos is None:
                if next_ca is not None:
                    d = next_ca - ca_pos
                    dn = float(np.linalg.norm(d))
                    c_pos = ca_pos + 1.525 * (d / dn if dn > 1e-8 else np.array([1.0, 0.0, 0.0]))
                elif prev_ca is not None:
                    d = ca_pos - prev_ca
                    dn = float(np.linalg.norm(d))
                    c_pos = ca_pos + 1.525 * (d / dn if dn > 1e-8 else np.array([1.0, 0.0, 0.0]))
                else:
                    c_pos = ca_pos + np.array([0.5, 1.4, 0.0], dtype=np.float64)

        work = dict(existing_xyz)
        work.setdefault("N", n_pos)
        work.setdefault("C", c_pos)

        if tmpl == "PRO":
            pro_added = _place_pro_cg_cb_ring(n_pos, ca_pos, c_pos, work)
            if pro_added:
                pro_fixed_additions[r_idx] = [(nm, "C", pro_added[nm]) for nm in ("CB", "CG", "CD") if nm in pro_added]
            continue

        cb_added: tuple[str, str, np.ndarray] | None = None
        if "CB" not in work:
            cb_pos = _place_l_cb(n_pos, ca_pos, c_pos)
            work["CB"] = cb_pos
            cb_added = ("CB", "C", cb_pos)

        if tmpl == "ALA":
            if cb_added is not None:
                cb_fixed_additions[r_idx] = cb_added
            continue

        # Check if any downstream sidechain atoms are missing
        needed_names = [step[0] for step in steps if step[0] not in work]
        if not needed_names:
            if cb_added is not None:
                cb_fixed_additions[r_idx] = cb_added
            continue

        rots = _ROTAMER_LIB.get(tmpl, ((-62.0, 180.0, 180.0, 180.0, 0.5, 0.5, 0.5),))
        rama = rama_by_res.get(r_idx, "L")
        p_idx = 4 if rama == "H" else (5 if rama == "E" else 6)

        cand_mats: list[np.ndarray] = []
        priors: list[float] = []
        cand_chis: list[tuple[float, float, float, float]] = []
        meta: list[tuple[str, str]] = []

        for rot in rots:
            c1, c2, c3, c4 = rot[0], rot[1], rot[2], rot[3]
            prob = max(1e-3, float(rot[p_idx]))
            m_list, arr = _build_missing_from_chis(steps, work, c1, c2, c3, c4)
            if not meta:
                meta = m_list
            cand_mats.append(arr)
            priors.append(-0.45 * math.log(prob))
            cand_chis.append((c1, c2, c3, c4))

        if not meta:
            if cb_added is not None:
                cb_fixed_additions[r_idx] = cb_added
            continue

        cand_stack = np.stack(cand_mats, axis=0)  # (K, A_var, 3)
        cand_radii = np.array([_VDW_RADIUS.get(el, 1.70) for _, el in meta], dtype=np.float64)
        cand_roles = [_polar_role(tmpl, nm) for nm, _ in meta]

        pack_jobs.append(
            {
                "res_idx": r_idx,
                "tmpl": tmpl,
                "ca_pos": ca_pos,
                "n_pos": n_pos,
                "work": work,
                "steps": steps,
                "cb_added": cb_added,
                "meta": meta,
                "cand_stack": cand_stack,
                "cand_radii": cand_radii,
                "cand_roles": cand_roles,
                "priors": np.array(priors, dtype=np.float64),
                "chis": cand_chis,
                "rama": rama,
            }
        )

    # Run Dunbrack + ICM pairwise optimization across all packable residues
    chosen_arrays: dict[int, np.ndarray] = {}
    if pack_jobs:
        # 1) Precompute self-energy against pre-existing fixed atoms within 10.5 A of CA
        for job in pack_jobs:
            r_idx = job["res_idx"]
            ca_pos = job["ca_pos"]
            if n_orig_atoms > 0:
                d_ca = np.linalg.norm(coords - ca_pos, axis=1)
                mask = d_ca < 10.5
                # Exclude N, CA, C of residue itself (1-3 from CB / CG) while keeping O & all neighbors
                self_mask = (orig_res_idx == r_idx) & np.isin(orig_atom_names, ["N", "CA", "C", "CB"])
                mask &= ~self_mask
                idx_env = np.flatnonzero(mask)
            else:
                idx_env = np.zeros(0, dtype=np.int64)

            if len(idx_env) > 0:
                env_pts = coords[idx_env]
                env_rad = orig_radii[idx_env]
                env_roles = [orig_roles[int(i)] for i in idx_env]
                e_self, e_clash = _score_batch_vs_targets(
                    job["cand_stack"],
                    job["cand_radii"],
                    job["cand_roles"],
                    env_pts,
                    env_rad,
                    env_roles,
                )
            else:
                k_cnt = job["cand_stack"].shape[0]
                e_self = np.zeros(k_cnt, dtype=np.float64)
                e_clash = np.zeros(k_cnt, dtype=np.float64)

            job["e_self"] = e_self + job["priors"]
            job["env_pts"] = coords[idx_env] if len(idx_env) > 0 else np.zeros((0, 3))
            job["env_rad"] = orig_radii[idx_env] if len(idx_env) > 0 else np.zeros(0)
            job["env_roles"] = [orig_roles[int(i)] for i in idx_env] if len(idx_env) > 0 else []
            job["chosen_k"] = int(np.argmin(job["e_self"]))

        # 2) Build interacting neighbor lists among pack_jobs (CA-CA < 13.5 A)
        n_jobs = len(pack_jobs)
        ca_mat = np.vstack([j["ca_pos"] for j in pack_jobs])
        d_jobs = np.linalg.norm(ca_mat[:, None, :] - ca_mat[None, :, :], axis=2)
        nbrs: list[list[int]] = []
        for i in range(n_jobs):
            nbrs.append([j for j in range(n_jobs) if j != i and d_jobs[i, j] < 13.5])

        # 3) Multi-pass ICM sweeps (forward + backward alternating until convergence)
        for sweep in range(6):
            changes = 0
            order = range(n_jobs) if sweep % 2 == 0 else range(n_jobs - 1, -1, -1)
            for i in order:
                job_i = pack_jobs[i]
                k_cnt = job_i["cand_stack"].shape[0]
                if k_cnt <= 1:
                    continue
                total_e = job_i["e_self"].copy()
                for j in nbrs[i]:
                    job_j = pack_jobs[j]
                    tgt_pts = job_j["cand_stack"][job_j["chosen_k"]]
                    e_pair, _ = _score_batch_vs_targets(
                        job_i["cand_stack"],
                        job_i["cand_radii"],
                        job_i["cand_roles"],
                        tgt_pts,
                        job_j["cand_radii"],
                        job_j["cand_roles"],
                    )
                    total_e += e_pair
                best_k = int(np.argmin(total_e))
                if best_k != job_i["chosen_k"]:
                    job_i["chosen_k"] = best_k
                    changes += 1
            if changes == 0:
                break

        # 4) Fine-angle local chi1 refinement (+/- 15 deg) for any residue with remaining clash
        for i, job_i in enumerate(pack_jobs):
            chosen_pt = job_i["cand_stack"][job_i["chosen_k"] : job_i["chosen_k"] + 1]
            c1, c2, c3, c4 = job_i["chis"][job_i["chosen_k"]]

            # Check current total clash
            cur_clash = 0.0
            cur_e = float(job_i["e_self"][job_i["chosen_k"]])
            if len(job_i["env_pts"]) > 0:
                _, ec = _score_batch_vs_targets(
                    chosen_pt, job_i["cand_radii"], job_i["cand_roles"],
                    job_i["env_pts"], job_i["env_rad"], job_i["env_roles"],
                )
                cur_clash += float(ec[0])
            for j in nbrs[i]:
                job_j = pack_jobs[j]
                tgt_pts = job_j["cand_stack"][job_j["chosen_k"]]
                ep, ec = _score_batch_vs_targets(
                    chosen_pt, job_i["cand_radii"], job_i["cand_roles"],
                    tgt_pts, job_j["cand_radii"], job_j["cand_roles"],
                )
                cur_e += float(ep[0])
                cur_clash += float(ec[0])

            best_arr = chosen_pt[0]
            if cur_clash > 0.6:
                for delta in (-15.0, 15.0, -25.0, 25.0):
                    _, arr_jit = _build_missing_from_chis(
                        job_i["steps"], job_i["work"], c1 + delta, c2, c3, c4
                    )
                    cand_j = arr_jit[None, :, :]
                    je = float(job_i["priors"][job_i["chosen_k"]])
                    if len(job_i["env_pts"]) > 0:
                        ep, _ = _score_batch_vs_targets(
                            cand_j, job_i["cand_radii"], job_i["cand_roles"],
                            job_i["env_pts"], job_i["env_rad"], job_i["env_roles"],
                        )
                        je += float(ep[0])
                    for j in nbrs[i]:
                        job_j = pack_jobs[j]
                        tgt_pts = job_j["cand_stack"][job_j["chosen_k"]]
                        ep, _ = _score_batch_vs_targets(
                            cand_j, job_i["cand_radii"], job_i["cand_roles"],
                            tgt_pts, job_j["cand_radii"], job_j["cand_roles"],
                        )
                        je += float(ep[0])
                    if je < cur_e - 0.1:
                        cur_e = je
                        best_arr = arr_jit
                        # Update cand_stack so subsequent neighbors see relaxed coords
                        job_i["cand_stack"][job_i["chosen_k"]] = best_arr
            chosen_arrays[job_i["res_idx"]] = best_arr

    # Assemble final rebuilt ProteinStructure preserving existing atom order & coords
    jobs_by_res = {j["res_idx"]: j for j in pack_jobs}

    new_atoms: list[Atom] = []
    new_coords_list: list[np.ndarray] = []
    new_residues: list[Residue] = []
    new_states: list[ResidueState] = []
    old_to_new_atom: dict[int, int] = {}

    rebuilt_res_indices: set[int] = set()
    added_atoms_total = 0

    for r_idx, res in enumerate(st.residues):
        rs = st.residue_states[r_idx]
        cur_atom_indices: list[int] = []

        for old_a in res.atom_indices:
            a = st.atoms[old_a]
            new_a = len(new_atoms)
            old_to_new_atom[old_a] = new_a
            new_atoms.append(
                Atom(
                    index=new_a,
                    name=a.name,
                    element=a.element,
                    residue_index=r_idx,
                    is_backbone=a.is_backbone,
                    b_factor=a.b_factor,
                    altloc=a.altloc,
                )
            )
            new_coords_list.append(coords[old_a].copy())
            cur_atom_indices.append(new_a)

        to_append: list[tuple[str, str, np.ndarray]] = []
        if r_idx in pro_fixed_additions:
            to_append.extend(pro_fixed_additions[r_idx])
        elif r_idx in cb_fixed_additions:
            to_append.append(cb_fixed_additions[r_idx])
        elif r_idx in jobs_by_res:
            job = jobs_by_res[r_idx]
            if job["cb_added"] is not None:
                to_append.append(job["cb_added"])
            arr = chosen_arrays[r_idx]
            for (aname, elem), xyz in zip(job["meta"], arr):
                to_append.append((aname, elem, xyz))

        gained_atoms = False
        for aname, elem, xyz in to_append:
            new_a = len(new_atoms)
            new_atoms.append(
                Atom(
                    index=new_a,
                    name=aname,
                    element=elem,
                    residue_index=r_idx,
                    is_backbone=False,
                    b_factor=20.0,
                    altloc="",
                )
            )
            new_coords_list.append(xyz)
            cur_atom_indices.append(new_a)
            added_atoms_total += 1
            gained_atoms = True

        if gained_atoms:
            rebuilt_res_indices.add(r_idx)

        new_ca = old_to_new_atom[res.ca_atom_index] if res.ca_atom_index is not None else None
        new_c = old_to_new_atom[res.c_atom_index] if res.c_atom_index is not None else None
        new_n = old_to_new_atom[res.n_atom_index] if res.n_atom_index is not None else None
        new_residues.append(
            Residue(
                index=r_idx,
                chain_id=res.chain_id,
                seq_num=res.seq_num,
                ins_code=res.ins_code,
                res_name=res.res_name,
                one_letter=res.one_letter,
                is_protein=res.is_protein,
                is_ligand=res.is_ligand,
                atom_indices=cur_atom_indices,
                ca_atom_index=new_ca,
                c_atom_index=new_c,
                n_atom_index=new_n,
                sec_struct=res.sec_struct,
            )
        )
        new_states.append(
            ResidueState(
                color=rs.color,
                show_ca=rs.show_ca,
                show_backbone=rs.show_backbone or (gained_atoms and res.is_protein),
                show_sidechain=rs.show_sidechain or (gained_atoms and res.is_protein),
                show_ligand=rs.show_ligand,
            )
        )

    if not rebuilt_res_indices:
        return st, 0, 0

    new_coords = np.vstack(new_coords_list) if new_coords_list else np.zeros((0, 3), dtype=np.float64)
    new_atom_names = [a.name for a in new_atoms]
    new_elements = [a.element for a in new_atoms]

    new_bonds: list[Bond] = []
    for b in st.bonds:
        r1 = st.atoms[b.atom1].residue_index
        r2 = st.atoms[b.atom2].residue_index
        if r1 in rebuilt_res_indices and r1 == r2:
            continue
        na1 = old_to_new_atom[b.atom1]
        na2 = old_to_new_atom[b.atom2]
        new_bonds.append(Bond(min(na1, na2), max(na1, na2), b.order))

    for r_idx in sorted(rebuilt_res_indices):
        res = new_residues[r_idx]
        new_bonds.extend(
            build_residue_bonds(
                res.res_name,
                res.atom_indices,
                new_atom_names,
                new_elements,
                new_coords,
                is_protein=res.is_protein,
                ccd_bonds=None,
            )
        )

    new_ca_bonds = [
        (old_to_new_atom[a1], old_to_new_atom[a2], r1, r2)
        for a1, a2, r1, r2 in st.ca_bonds
    ]

    rebuilt_st = ProteinStructure(
        id=st.id,
        name=st.name,
        source_filename=st.source_filename,
        source_format="pdb",
        raw_source_bytes=b"",
        selected_chains=list(st.selected_chains),
        atoms=new_atoms,
        coords_local=new_coords,
        residues=new_residues,
        protein_residue_indices=list(st.protein_residue_indices),
        ligand_residue_indices=list(st.ligand_residue_indices),
        bonds=new_bonds,
        ca_bonds=new_ca_bonds,
        residue_states=new_states,
        combine_chains=st.combine_chains,
        include_ligands=st.include_ligands,
        include_waters=st.include_waters,
        visible=st.visible,
        transform=st.transform.copy(),
        full_length_sequence=st.full_length_sequence,
        full_length_header=st.full_length_header,
        full_length_map=list(st.full_length_map) if st.full_length_map is not None else None,
    )
    rebuilt_st.raw_source_bytes = structure_to_pdb_bytes(rebuilt_st, use_world_coords=False)
    return rebuilt_st, len(rebuilt_res_indices), added_atoms_total
