"""Shared fixtures and synthetic PDB/mmCIF generators for Prometeus tests."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest


def _pdb_atom_line(
    serial: int,
    name: str,
    res_name: str,
    chain_id: str,
    res_seq: int,
    x: float,
    y: float,
    z: float,
    element: str,
    record: str = "ATOM  ",
) -> str:
    aname = f" {name:<3}" if len(name) < 4 else name[:4]
    return (
        f"{record:<6}{serial:5d} {aname:<4} {res_name:>3} {chain_id:1}{res_seq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {element:>2}\n"
    )


def build_synthetic_pdb_text(
    *,
    num_res_chain_a: int = 8,
    include_chain_b: bool = False,
    include_ligand: bool = True,
    include_water: bool = True,
    rot: np.ndarray | None = None,
    trans: np.ndarray | None = None,
) -> str:
    """Create a valid PDB with PHE/ASP/ALA helical-like backbone + ligand + water."""
    lines: list[str] = []
    serial = 1
    r_mat = rot if rot is not None else np.eye(3)
    t_vec = trans if trans is not None else np.zeros(3)

    def xform(pt: tuple[float, float, float]) -> tuple[float, float, float]:
        p = np.array(pt, dtype=np.float64) @ r_mat.T + t_vec
        return (float(p[0]), float(p[1]), float(p[2]))

    res_cycle = ["ALA", "PHE", "ASP", "LYS"]
    for i in range(num_res_chain_a):
        res_seq = i + 1
        rname = res_cycle[i % len(res_cycle)]
        ang = i * 1.74  # ~100 deg/res helix turn
        cx, cy, cz = 2.3 * math.cos(ang), 2.3 * math.sin(ang), 1.5 * i

        n_pt = xform((cx - 0.9, cy - 0.4, cz - 0.5))
        ca_pt = xform((cx, cy, cz))
        c_pt = xform((cx + 0.9, cy + 0.3, cz + 0.6))
        o_pt = xform((cx + 1.2, cy + 1.4, cz + 0.6))

        lines.append(_pdb_atom_line(serial, "N", rname, "A", res_seq, *n_pt, "N"))
        serial += 1
        lines.append(_pdb_atom_line(serial, "CA", rname, "A", res_seq, *ca_pt, "C"))
        serial += 1
        lines.append(_pdb_atom_line(serial, "C", rname, "A", res_seq, *c_pt, "C"))
        serial += 1
        lines.append(_pdb_atom_line(serial, "O", rname, "A", res_seq, *o_pt, "O"))
        serial += 1

        if rname == "PHE":
            phe_atoms = [
                ("CB", (cx, cy + 1.5, cz), "C"),
                ("CG", (cx, cy + 3.0, cz), "C"),
                ("CD1", (cx + 1.2, cy + 3.7, cz), "C"),
                ("CD2", (cx - 1.2, cy + 3.7, cz), "C"),
                ("CE1", (cx + 1.2, cy + 5.1, cz), "C"),
                ("CE2", (cx - 1.2, cy + 5.1, cz), "C"),
                ("CZ", (cx, cy + 5.8, cz), "C"),
            ]
            for aname, pos, el in phe_atoms:
                lines.append(_pdb_atom_line(serial, aname, rname, "A", res_seq, *xform(pos), el))
                serial += 1
        elif rname == "ASP":
            asp_atoms = [
                ("CB", (cx, cy + 1.5, cz), "C"),
                ("CG", (cx, cy + 3.0, cz), "C"),
                ("OD1", (cx + 1.1, cy + 3.6, cz), "O"),
                ("OD2", (cx - 1.1, cy + 3.6, cz), "O"),
            ]
            for aname, pos, el in asp_atoms:
                lines.append(_pdb_atom_line(serial, aname, rname, "A", res_seq, *xform(pos), el))
                serial += 1

    if include_chain_b:
        for i in range(4):
            res_seq = i + 10
            cx, cy, cz = 20.0 + i * 3.8, 0.0, 0.0
            lines.append(_pdb_atom_line(serial, "N", "GLY", "B", res_seq, *xform((cx - 0.9, 0.0, 0.0)), "N"))
            serial += 1
            lines.append(_pdb_atom_line(serial, "CA", "GLY", "B", res_seq, *xform((cx, 0.0, 0.0)), "C"))
            serial += 1
            lines.append(_pdb_atom_line(serial, "C", "GLY", "B", res_seq, *xform((cx + 0.9, 0.0, 0.0)), "C"))
            serial += 1
            lines.append(_pdb_atom_line(serial, "O", "GLY", "B", res_seq, *xform((cx + 0.9, 1.2, 0.0)), "O"))
            serial += 1

    if include_ligand:
        # 2-atom ligand + 1 metal ion
        lines.append(_pdb_atom_line(serial, "C1", "LIG", "A", 901, *xform((8.0, 8.0, 2.0)), "C", record="HETATM"))
        serial += 1
        lines.append(_pdb_atom_line(serial, "O1", "LIG", "A", 901, *xform((9.2, 8.0, 2.0)), "O", record="HETATM"))
        serial += 1
        lines.append(_pdb_atom_line(serial, "ZN", "ZN", "A", 902, *xform((12.0, 8.0, 2.0)), "ZN", record="HETATM"))
        serial += 1

    if include_water:
        lines.append(_pdb_atom_line(serial, "O", "HOH", "A", 950, *xform((15.0, 15.0, 5.0)), "O", record="HETATM"))
        serial += 1

    lines.append("END\n")
    return "".join(lines)


@pytest.fixture
def sample_pdb_file(tmp_path: Path) -> Path:
    p = tmp_path / "sample_prot.pdb"
    p.write_text(build_synthetic_pdb_text(include_chain_b=True, include_ligand=True, include_water=True), encoding="utf-8")
    return p


@pytest.fixture
def sample_cif_file(tmp_path: Path) -> Path:
    import gemmi

    pdb_text = build_synthetic_pdb_text(include_chain_b=False, include_ligand=True, include_water=False)
    st = gemmi.read_pdb_string(pdb_text)
    cif_path = tmp_path / "sample_prot.cif"
    st.make_mmcif_document().write_file(str(cif_path))
    return cif_path
