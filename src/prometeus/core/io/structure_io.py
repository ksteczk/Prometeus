"""PDB and mmCIF inspection and loading via gemmi."""

from __future__ import annotations

from dataclasses import dataclass, field
import gzip
import math
from pathlib import Path
import re
from typing import Any, Sequence

import gemmi
import numpy as np

from prometeus.core.bond_topology import Bond, build_residue_bonds
from prometeus.core.constants import (
    AA_3TO1,
    BACKBONE_ATOM_NAMES,
    STANDARD_PROTEIN_RESIDUES,
    WATER_RESIDUE_NAMES,
)
from prometeus.core.structure import Atom, ProteinStructure, Residue, ResidueState


@dataclass(frozen=True, slots=True)
class ChainSummary:
    """Summary of one polymer chain inside a structure file."""

    chain_id: str
    residue_count: int
    start_seq: str
    end_seq: str
    chain_type: str = "Protein"  # "Protein" | "Nucleic"


@dataclass(frozen=True, slots=True)
class FileInspection:
    """Pre-load metadata extracted from a PDB or mmCIF file."""

    path: Path
    source_format: str
    chains: list[ChainSummary]
    ligand_count: int
    water_count: int
    raw_bytes: bytes | None = field(default=None, repr=False, compare=False)
    _gemmi_structure: Any = field(default=None, repr=False, compare=False)


def _detect_format(path: Path) -> str:
    lower = path.name.lower()
    if lower.endswith((".cif", ".cif.gz", ".mmcif", ".mmcif.gz")):
        return "cif"
    return "pdb"


def _parse_gemmi_structure_bytes(raw_bytes: bytes, filename: str) -> tuple[gemmi.Structure, str]:
    """Parse PDB/mmCIF bytes (including .gz) into a gemmi.Structure."""
    fmt = _detect_format(Path(filename))
    payload = raw_bytes
    if filename.lower().endswith(".gz"):
        payload = gzip.decompress(raw_bytes)
    text = payload.decode("utf-8", errors="replace")
    if fmt == "cif":
        doc = gemmi.cif.read_string(text)
        st = gemmi.make_structure_from_block(doc.sole_block())
    else:
        st = gemmi.read_pdb_string(text)
    st.merge_chain_parts()
    st.setup_entities()
    return st, fmt


_NUCLEIC_RESIDUES: frozenset[str] = frozenset({
    "DA", "DT", "DG", "DC", "DI", "DU",
    "A", "T", "G", "C", "U", "I",
    "ADE", "THY", "GUA", "CYT", "URA",
    "PSU", "OMG", "OMC", "5MC", "5MU", "7MG", "1MA", "2MG", "M2G", "H2U",
})


def _is_protein_residue(res: gemmi.Residue) -> bool:
    rname = res.name.strip().upper()
    if rname in STANDARD_PROTEIN_RESIDUES:
        return True
    if res.entity_type == gemmi.EntityType.Polymer and rname not in WATER_RESIDUE_NAMES:
        # Check whether it has CA or N/C backbone atoms (exclude DNA/RNA)
        has_ca = res.find_atom("CA", "*") is not None
        has_n = res.find_atom("N", "*") is not None
        has_c = res.find_atom("C", "*") is not None
        return has_ca and (has_n or has_c)
    return False


def _is_nucleic_residue(res: gemmi.Residue) -> bool:
    rname = res.name.strip().upper()
    if rname in WATER_RESIDUE_NAMES or rname in STANDARD_PROTEIN_RESIDUES:
        return False
    if rname in _NUCLEIC_RESIDUES:
        return True
    if res.entity_type == gemmi.EntityType.Polymer:
        has_sugar = res.find_atom("C4'", "*") is not None or res.find_atom("C3'", "*") is not None
        has_phos = res.find_atom("P", "*") is not None or res.find_atom("O3'", "*") is not None
        return has_sugar and (has_phos or res.find_atom("C1'", "*") is not None)
    return False


def _extract_sec_struct_map(st: gemmi.Structure) -> dict[tuple[str, int, str], str]:
    """Build (chain_id, seq_num, ins_code) -> 'H' or 'E' lookup in O(N_residues + N_ss)."""
    ss_map: dict[tuple[str, int, str], str] = {}
    if len(st) == 0 or (not st.helices and not st.sheets):
        return ss_map

    model = st[0]
    chain_index: dict[str, tuple[list[tuple[int, str]], dict[gemmi.SeqId, int]]] = {}
    for ch in model:
        keys: list[tuple[int, str]] = []
        seqid_to_pos: dict[gemmi.SeqId, int] = {}
        for idx, res in enumerate(ch):
            keys.append((int(res.seqid.num), str(res.seqid.icode).strip()))
            seqid_to_pos[res.seqid] = idx
        chain_index[ch.name] = (keys, seqid_to_pos)

    def _mark_span(chain_name: str, start_seqid: gemmi.SeqId, end_seqid: gemmi.SeqId, code: str) -> None:
        entry = chain_index.get(chain_name)
        if entry is None:
            return
        keys, seqid_to_pos = entry
        p0 = seqid_to_pos.get(start_seqid)
        p1 = seqid_to_pos.get(end_seqid)
        if p0 is None or p1 is None or p0 > p1:
            return
        for pos in range(p0, p1 + 1):
            snum, ic = keys[pos]
            ss_map[(chain_name, snum, ic)] = code

    for helix in st.helices:
        if helix.start.chain_name == helix.end.chain_name:
            _mark_span(helix.start.chain_name, helix.start.res_id.seqid, helix.end.res_id.seqid, "H")

    for sheet in st.sheets:
        for strand in sheet.strands:
            if strand.start.chain_name == strand.end.chain_name:
                _mark_span(strand.start.chain_name, strand.start.res_id.seqid, strand.end.res_id.seqid, "E")

    return ss_map


def _select_primary_atoms(res: gemmi.Residue) -> list[gemmi.Atom]:
    """Select one conformer per atom name (preferring blank or 'A' altloc, then highest occupancy)."""
    chosen: dict[str, gemmi.Atom] = {}
    order: list[str] = []
    for atom in res:
        alt = atom.altloc
        key = atom.name
        if key not in chosen:
            chosen[key] = atom
            order.append(key)
        else:
            prev = chosen[key]
            prev_pref = (0 if prev.altloc in (" ", "\x00", "") else (1 if prev.altloc == "A" else 2), -prev.occ)
            curr_pref = (0 if alt in (" ", "\x00", "") else (1 if alt == "A" else 2), -atom.occ)
            if curr_pref < prev_pref:
                chosen[key] = atom
    return [chosen[k] for k in order]


def inspect_structure_file(path: str | Path) -> FileInspection:
    """Inspect chains, ligands, and waters in a PDB or mmCIF file with a single disk read & parse."""
    file_path = Path(path)
    raw_bytes = file_path.read_bytes()
    st, fmt = _parse_gemmi_structure_bytes(raw_bytes, file_path.name)
    if len(st) == 0:
        return FileInspection(file_path, fmt, [], 0, 0, raw_bytes=raw_bytes, _gemmi_structure=st)

    model = st[0]
    chains: list[ChainSummary] = []
    ligand_count = 0
    water_count = 0

    for ch in model:
        first_prot: gemmi.Residue | None = None
        last_prot: gemmi.Residue | None = None
        prot_count = 0
        first_nuc: gemmi.Residue | None = None
        last_nuc: gemmi.Residue | None = None
        nuc_count = 0
        for r in ch:
            if _is_protein_residue(r):
                if first_prot is None:
                    first_prot = r
                last_prot = r
                prot_count += 1
            elif _is_nucleic_residue(r):
                if first_nuc is None:
                    first_nuc = r
                last_nuc = r
                nuc_count += 1
            else:
                rname = r.name.strip().upper()
                if rname in WATER_RESIDUE_NAMES or r.is_water():
                    water_count += 1
                else:
                    ligand_count += 1
        if prot_count > 0 and first_prot is not None and last_prot is not None:
            s0 = f"{first_prot.seqid.num}{str(first_prot.seqid.icode).strip()}"
            s1 = f"{last_prot.seqid.num}{str(last_prot.seqid.icode).strip()}"
            chains.append(ChainSummary(ch.name, prot_count, s0, s1, chain_type="Protein"))
        elif nuc_count > 0 and first_nuc is not None and last_nuc is not None:
            s0 = f"{first_nuc.seqid.num}{str(first_nuc.seqid.icode).strip()}"
            s1 = f"{last_nuc.seqid.num}{str(last_nuc.seqid.icode).strip()}"
            chains.append(ChainSummary(ch.name, nuc_count, s0, s1, chain_type="Nucleic"))

    return FileInspection(
        path=file_path,
        source_format=fmt,
        chains=chains,
        ligand_count=ligand_count,
        water_count=water_count,
        raw_bytes=raw_bytes,
        _gemmi_structure=st,
    )


def _build_single_structure(
    *,
    name: str,
    source_filename: str,
    source_format: str,
    raw_source_bytes: bytes,
    selected_chains: list[str],
    chain_objects: list[gemmi.Chain],
    extra_ligand_chains: list[gemmi.Chain],
    ss_map: dict[tuple[str, int, str], str],
    include_ligands: bool,
    include_waters: bool,
    default_display: str,
    combine_chains: bool,
    struct_id: str | None = None,
) -> ProteinStructure:
    atoms: list[Atom] = []
    coords_list: list[tuple[float, float, float]] = []
    atom_names: list[str] = []
    elements: list[str] = []
    residues: list[Residue] = []
    protein_residue_indices: list[int] = []
    ligand_residue_indices: list[int] = []
    residue_states: list[ResidueState] = []
    bonds: list[Bond] = []

    show_ca_def = default_display in ("ca_trace", "ca", "full_ca")
    show_bb_def = default_display in ("backbone", "full")
    show_sc_def = default_display in ("full", "full_ca")
    if not (show_ca_def or show_bb_def or show_sc_def):
        show_ca_def = True

    def add_residue(ch_name: str, gres: gemmi.Residue, is_prot: bool) -> None:
        rname = gres.name.strip().upper()
        seq_num = int(gres.seqid.num)
        ins_code = str(gres.seqid.icode).strip()
        one_letter = AA_3TO1.get(rname, "X") if is_prot else "?"

        res_idx = len(residues)
        res_atom_indices: list[int] = []
        ca_idx: int | None = None
        c_idx: int | None = None
        n_idx: int | None = None

        for gatom in _select_primary_atoms(gres):
            a_idx = len(atoms)
            aname = gatom.name.strip()
            el = gatom.element.name.strip().upper() or (aname[0] if aname else "C")
            is_bb = is_prot and (aname in BACKBONE_ATOM_NAMES)
            atoms.append(
                Atom(
                    index=a_idx,
                    name=aname,
                    element=el,
                    residue_index=res_idx,
                    is_backbone=is_bb,
                    b_factor=float(gatom.b_iso),
                    altloc=str(gatom.altloc).strip(),
                )
            )
            coords_list.append((float(gatom.pos.x), float(gatom.pos.y), float(gatom.pos.z)))
            atom_names.append(aname)
            elements.append(el)
            res_atom_indices.append(a_idx)
            if is_prot:
                if aname == "CA":
                    ca_idx = a_idx
                elif aname == "C":
                    c_idx = a_idx
                elif aname == "N":
                    n_idx = a_idx

        if not res_atom_indices:
            return

        ss = ss_map.get((ch_name, seq_num, ins_code), " ") if is_prot else " "
        residues.append(
            Residue(
                index=res_idx,
                chain_id=ch_name,
                seq_num=seq_num,
                ins_code=ins_code,
                res_name=rname,
                one_letter=one_letter,
                is_protein=is_prot,
                is_ligand=not is_prot,
                atom_indices=res_atom_indices,
                ca_atom_index=ca_idx,
                c_atom_index=c_idx,
                n_atom_index=n_idx,
                sec_struct=ss,
            )
        )
        if is_prot:
            protein_residue_indices.append(res_idx)
            residue_states.append(
                ResidueState(
                    color=None,
                    show_ca=show_ca_def,
                    show_backbone=show_bb_def,
                    show_sidechain=show_sc_def,
                    show_ligand=False,
                )
            )
        else:
            ligand_residue_indices.append(res_idx)
            residue_states.append(
                ResidueState(
                    color=None,
                    show_ca=False,
                    show_backbone=False,
                    show_sidechain=False,
                    show_ligand=True,
                )
            )

    # Add polymer residues and chain-associated ligands
    for ch in chain_objects:
        for gres in ch:
            if _is_protein_residue(gres):
                add_residue(ch.name, gres, is_prot=True)
            else:
                rname = gres.name.strip().upper()
                is_wat = rname in WATER_RESIDUE_NAMES or gres.is_water()
                if is_wat and include_waters:
                    add_residue(ch.name, gres, is_prot=False)
                elif (not is_wat) and include_ligands:
                    add_residue(ch.name, gres, is_prot=False)

    # Extra chains that contain only ligands (not in selected polymer chains)
    for ch in extra_ligand_chains:
        for gres in ch:
            if _is_protein_residue(gres):
                continue
            rname = gres.name.strip().upper()
            is_wat = rname in WATER_RESIDUE_NAMES or gres.is_water()
            if is_wat and include_waters:
                add_residue(ch.name, gres, is_prot=False)
            elif (not is_wat) and include_ligands:
                add_residue(ch.name, gres, is_prot=False)

    coords = np.asarray(coords_list, dtype=np.float64) if coords_list else np.zeros((0, 3), dtype=np.float64)

    # Intra-residue bonds
    for res in residues:
        bonds.extend(
            build_residue_bonds(
                res.res_name,
                res.atom_indices,
                atom_names,
                elements,
                coords,
                is_protein=res.is_protein,
                ccd_bonds=None,
            )
        )

    # Inter-residue peptide C(i) - N(i+1) bonds and CA trace bonds (broken across chains or >4.5 A)
    ca_bonds: list[tuple[int, int, int, int]] = []
    n_prot = len(protein_residue_indices)
    if n_prot >= 2:
        c_idx_arr = np.array(
            [residues[i].c_atom_index if residues[i].c_atom_index is not None else -1 for i in protein_residue_indices[:-1]],
            dtype=np.int64,
        )
        n_idx_arr = np.array(
            [residues[i].n_atom_index if residues[i].n_atom_index is not None else -1 for i in protein_residue_indices[1:]],
            dtype=np.int64,
        )
        ca1_arr = np.array(
            [residues[i].ca_atom_index if residues[i].ca_atom_index is not None else -1 for i in protein_residue_indices[:-1]],
            dtype=np.int64,
        )
        ca2_arr = np.array(
            [residues[i].ca_atom_index if residues[i].ca_atom_index is not None else -1 for i in protein_residue_indices[1:]],
            dtype=np.int64,
        )
        same_ch = np.array(
            [residues[protein_residue_indices[k]].chain_id == residues[protein_residue_indices[k + 1]].chain_id for k in range(n_prot - 1)],
            dtype=bool,
        )
        cn_valid = same_ch & (c_idx_arr >= 0) & (n_idx_arr >= 0)
        if np.any(cn_valid):
            d2_cn = np.sum((coords[c_idx_arr[cn_valid]] - coords[n_idx_arr[cn_valid]]) ** 2, axis=1)
            for k, ok in zip(np.flatnonzero(cn_valid), d2_cn < 4.0):
                if ok:
                    a1 = int(c_idx_arr[k])
                    a2 = int(n_idx_arr[k])
                    bonds.append(Bond(min(a1, a2), max(a1, a2), 1))

        ca_valid = same_ch & (ca1_arr >= 0) & (ca2_arr >= 0)
        if np.any(ca_valid):
            d2_ca = np.sum((coords[ca1_arr[ca_valid]] - coords[ca2_arr[ca_valid]]) ** 2, axis=1)
            for k, ok in zip(np.flatnonzero(ca_valid), d2_ca < 4.5 * 4.5):
                if ok:
                    r1_i = protein_residue_indices[int(k)]
                    r2_i = protein_residue_indices[int(k) + 1]
                    ca_bonds.append((int(ca1_arr[k]), int(ca2_arr[k]), r1_i, r2_i))

    # Disulfide bridges SG - SG (< 2.3 A)
    sg_atoms = [
        (r.index, idx)
        for r in residues
        if r.is_protein and r.res_name in ("CYS", "CYX", "CSS")
        for idx in r.atom_indices
        if atom_names[idx] == "SG"
    ]
    for i in range(len(sg_atoms)):
        r1_i, a1 = sg_atoms[i]
        for j in range(i + 1, len(sg_atoms)):
            r2_i, a2 = sg_atoms[j]
            if r1_i != r2_i and float(np.linalg.norm(coords[a1] - coords[a2])) < 2.3:
                bonds.append(Bond(min(a1, a2), max(a1, a2), 1))

    _assign_secondary_structure_if_missing(residues, atoms, coords, protein_residue_indices)

    return ProteinStructure(
        id=struct_id or ProteinStructure.new_id(),
        name=name,
        source_filename=source_filename,
        source_format=source_format,
        raw_source_bytes=raw_source_bytes,
        selected_chains=list(selected_chains),
        atoms=atoms,
        coords_local=coords,
        residues=residues,
        protein_residue_indices=protein_residue_indices,
        ligand_residue_indices=ligand_residue_indices,
        bonds=bonds,
        ca_bonds=ca_bonds,
        residue_states=residue_states,
        combine_chains=combine_chains,
        include_ligands=include_ligands,
        include_waters=include_waters,
    )


def _assign_secondary_structure_if_missing(
    residues: list[Residue],
    atoms: list[Atom],
    coords: np.ndarray,
    protein_residue_indices: list[int],
) -> None:
    """Assign 'H'/'E' secondary structure via Kabsch-Sander (or CA geometry) when missing."""
    m = len(protein_residue_indices)
    if m < 4:
        return
    if any(residues[idx].sec_struct in ("H", "E") for idx in protein_residue_indices):
        return

    n_xyz = np.full((m, 3), np.nan, dtype=np.float64)
    ca_xyz = np.full((m, 3), np.nan, dtype=np.float64)
    c_xyz = np.full((m, 3), np.nan, dtype=np.float64)
    o_xyz = np.full((m, 3), np.nan, dtype=np.float64)
    chains: list[str] = []
    res_names: list[str] = []

    for k, r_idx in enumerate(protein_residue_indices):
        res = residues[r_idx]
        chains.append(res.chain_id)
        res_names.append(res.res_name)
        if res.n_atom_index is not None:
            n_xyz[k] = coords[res.n_atom_index]
        if res.ca_atom_index is not None:
            ca_xyz[k] = coords[res.ca_atom_index]
        if res.c_atom_index is not None:
            c_xyz[k] = coords[res.c_atom_index]
        for a_idx in res.atom_indices:
            if atoms[a_idx].name == "O":
                o_xyz[k] = coords[a_idx]
                break

    has_bb = (
        np.isfinite(n_xyz[:, 0])
        & np.isfinite(ca_xyz[:, 0])
        & np.isfinite(c_xyz[:, 0])
        & np.isfinite(o_xyz[:, 0])
    )
    if int(np.sum(has_bb)) < max(4, m // 2):
        _assign_ca_only_ss(residues, ca_xyz, chains, protein_residue_indices)
        return

    # Approximate amide H positions for non-PRO residues with preceding C=O
    h_xyz = np.full((m, 3), np.nan, dtype=np.float64)
    for k in range(1, m):
        if chains[k] != chains[k - 1] or res_names[k] == "PRO":
            continue
        if not (np.isfinite(n_xyz[k, 0]) and np.isfinite(c_xyz[k - 1, 0]) and np.isfinite(o_xyz[k - 1, 0])):
            continue
        d_cn = float(np.linalg.norm(c_xyz[k - 1] - n_xyz[k]))
        if d_cn >= 2.2:
            continue
        co_vec = c_xyz[k - 1] - o_xyz[k - 1]
        co_len = float(np.linalg.norm(co_vec))
        if co_len > 1e-4:
            h_xyz[k] = n_xyz[k] + (co_vec / co_len) * 1.01

    valid_donor = np.isfinite(n_xyz[:, 0]) & np.isfinite(h_xyz[:, 0])
    valid_acc = np.isfinite(c_xyz[:, 0]) & np.isfinite(o_xyz[:, 0])
    valid_ca = np.isfinite(ca_xyz[:, 0])

    hb = np.zeros((m, m), dtype=bool)
    acc_idx = np.flatnonzero(valid_acc)
    if len(acc_idx) > 0 and np.any(valid_donor):
        donor_idx = np.flatnonzero(valid_donor)
        acc_c = c_xyz[acc_idx]
        acc_o = o_xyz[acc_idx]
        acc_ca = ca_xyz[acc_idx]
        chain_arr = np.asarray(chains)

        chunk = 128
        for start in range(0, len(donor_idx), chunk):
            di = donor_idx[start : start + chunk]
            # Coarse CA-CA filter (< 12 A) to avoid computing faraway pairs
            if np.all(valid_ca[di]) and np.all(valid_ca[acc_idx]):
                dca = np.linalg.norm(ca_xyz[di][:, None, :] - acc_ca[None, :, :], axis=2)
                near = dca < 12.0
            else:
                near = np.ones((len(di), len(acc_idx)), dtype=bool)

            # Exclude |i - j| < 3 within the same chain
            same_ch = chain_arr[di][:, None] == chain_arr[acc_idx][None, :]
            near &= (~same_ch) | (np.abs(di[:, None] - acc_idx[None, :]) >= 3)
            if not np.any(near):
                continue

            dn = n_xyz[di][:, None, :]
            dh = h_xyz[di][:, None, :]
            ac = acc_c[None, :, :]
            ao = acc_o[None, :, :]

            r_on = np.maximum(0.5, np.linalg.norm(dn - ao, axis=2))
            r_ch = np.maximum(0.5, np.linalg.norm(dh - ac, axis=2))
            r_oh = np.maximum(0.5, np.linalg.norm(dh - ao, axis=2))
            r_cn = np.maximum(0.5, np.linalg.norm(dn - ac, axis=2))

            energy = 27.888 * (1.0 / r_on + 1.0 / r_ch - 1.0 / r_oh - 1.0 / r_cn)
            hb[np.ix_(di, acc_idx)] = near & (energy < -0.5)

    ss = [" "] * m

    # Alpha-helix: consecutive 4-turns hb[i+4, i] & hb[i+5, i+1]
    for i in range(m - 5):
        if chains[i] == chains[i + 5] and hb[i + 4, i] and hb[i + 5, i + 1]:
            for k in range(i + 1, i + 5):
                ss[k] = "H"

    # 3_10 helix: consecutive 3-turns hb[i+3, i] & hb[i+4, i+1]
    for i in range(m - 4):
        if chains[i] == chains[i + 4] and hb[i + 3, i] and hb[i + 4, i + 1]:
            for k in range(i + 1, i + 4):
                if ss[k] == " ":
                    ss[k] = "H"

    # Beta-bridges & ladders (antiparallel + parallel)
    is_e = [False] * m
    for i in range(m):
        for j in range(i + 3, m):
            anti = (hb[i, j] and hb[j, i]) or (
                i > 0 and j > 0 and i + 1 < m and j + 1 < m and hb[i + 1, j - 1] and hb[j + 1, i - 1]
            )
            para = (
                i > 0 and j > 0 and i + 1 < m and j + 1 < m and (
                    (hb[i, j - 1] and hb[j + 1, i]) or (hb[j, i - 1] and hb[i + 1, j])
                )
            )
            if anti or para:
                if ss[i] == " ":
                    is_e[i] = True
                if ss[j] == " ":
                    is_e[j] = True

    for i in range(m):
        if ss[i] == " " and is_e[i]:
            ss[i] = "E"
    # Fill single-residue strand bulges flanked by 'E' on same chain
    for i in range(1, m - 1):
        if ss[i] == " " and chains[i - 1] == chains[i] == chains[i + 1] and ss[i - 1] == "E" and ss[i + 1] == "E":
            ss[i] = "E"

    for k, r_idx in enumerate(protein_residue_indices):
        residues[r_idx].sec_struct = ss[k]


def _assign_ca_only_ss(
    residues: list[Residue],
    ca_xyz: np.ndarray,
    chains: list[str],
    protein_residue_indices: list[int],
) -> None:
    """CA-only P-SEA geometry heuristic fallback when backbone N/C/O atoms are missing."""
    m = len(protein_residue_indices)
    valid = np.isfinite(ca_xyz[:, 0])
    ss = [" "] * m

    for i in range(m - 4):
        if chains[i] != chains[i + 4] or not np.all(valid[i : i + 5]):
            continue
        if any(np.linalg.norm(ca_xyz[k + 1] - ca_xyz[k]) > 4.5 for k in range(i, i + 4)):
            continue
        d2 = float(np.linalg.norm(ca_xyz[i + 2] - ca_xyz[i]))
        d3 = float(np.linalg.norm(ca_xyz[i + 3] - ca_xyz[i]))
        d4 = float(np.linalg.norm(ca_xyz[i + 4] - ca_xyz[i]))
        if 4.8 <= d2 <= 6.2 and 4.5 <= d3 <= 6.2 and 5.4 <= d4 <= 7.3:
            for k in range(i, i + 5):
                ss[k] = "H"

    # Extended geometry + strand partner proximity for sheets
    if np.all(valid):
        dca_all = np.linalg.norm(ca_xyz[:, None, :] - ca_xyz[None, :, :], axis=2)
    else:
        dca_all = None

    for i in range(m - 3):
        if ss[i] == "H" or chains[i] != chains[i + 3] or not np.all(valid[i : i + 4]):
            continue
        if any(np.linalg.norm(ca_xyz[k + 1] - ca_xyz[k]) > 4.5 for k in range(i, i + 3)):
            continue
        d2 = float(np.linalg.norm(ca_xyz[i + 2] - ca_xyz[i]))
        d3 = float(np.linalg.norm(ca_xyz[i + 3] - ca_xyz[i]))
        if 5.7 <= d2 <= 7.5 and 8.4 <= d3 <= 11.4 and dca_all is not None:
            has_partner = False
            for k in range(i, i + 4):
                non_adj = np.abs(np.arange(m) - k) >= 4
                if np.any(dca_all[k, non_adj] < 5.5):
                    has_partner = True
                    break
            if has_partner:
                for k in range(i, i + 4):
                    if ss[k] == " ":
                        ss[k] = "E"

    for k, r_idx in enumerate(protein_residue_indices):
        residues[r_idx].sec_struct = ss[k]


def load_structures_from_bytes(
    raw_bytes: bytes,
    filename: str,
    selected_chains: list[str] | None = None,
    *,
    combine_chains: bool = False,
    include_ligands: bool = True,
    include_waters: bool = False,
    default_display: str = "ca_trace",
    forced_ids: list[str] | None = None,
) -> list[ProteinStructure]:
    """Load ProteinStructure objects from raw PDB/mmCIF bytes."""
    st, fmt = _parse_gemmi_structure_bytes(raw_bytes, filename)
    return _load_from_gemmi_structure(
        st=st,
        raw_bytes=raw_bytes,
        filename=filename,
        source_format=fmt,
        selected_chains=selected_chains,
        combine_chains=combine_chains,
        include_ligands=include_ligands,
        include_waters=include_waters,
        default_display=default_display,
        forced_ids=forced_ids,
    )


def load_structures_from_inspection(
    inspection: FileInspection,
    selected_chains: list[str] | None = None,
    *,
    combine_chains: bool = False,
    include_ligands: bool = True,
    include_waters: bool = False,
    default_display: str = "ca_trace",
) -> list[ProteinStructure]:
    """Build ProteinStructure objects reusing already-parsed gemmi data from inspect_structure_file."""
    if inspection._gemmi_structure is not None and inspection.raw_bytes is not None:
        return _load_from_gemmi_structure(
            st=inspection._gemmi_structure,
            raw_bytes=inspection.raw_bytes,
            filename=inspection.path.name,
            source_format=inspection.source_format,
            selected_chains=selected_chains,
            combine_chains=combine_chains,
            include_ligands=include_ligands,
            include_waters=include_waters,
            default_display=default_display,
        )
    return load_structures_from_file(
        inspection.path,
        selected_chains=selected_chains,
        combine_chains=combine_chains,
        include_ligands=include_ligands,
        include_waters=include_waters,
        default_display=default_display,
    )


def load_structures_from_file(
    path: str | Path,
    selected_chains: list[str] | None = None,
    *,
    combine_chains: bool = False,
    include_ligands: bool = True,
    include_waters: bool = False,
    default_display: str = "ca_trace",
) -> list[ProteinStructure]:
    """Load one or more ProteinStructure objects from a PDB or mmCIF file."""
    file_path = Path(path)
    raw_bytes = file_path.read_bytes()
    st, fmt = _parse_gemmi_structure_bytes(raw_bytes, file_path.name)
    return _load_from_gemmi_structure(
        st=st,
        raw_bytes=raw_bytes,
        filename=file_path.name,
        source_format=fmt,
        selected_chains=selected_chains,
        combine_chains=combine_chains,
        include_ligands=include_ligands,
        include_waters=include_waters,
        default_display=default_display,
    )


def _load_from_gemmi_structure(
    *,
    st: gemmi.Structure,
    raw_bytes: bytes,
    filename: str,
    source_format: str,
    selected_chains: list[str] | None,
    combine_chains: bool,
    include_ligands: bool,
    include_waters: bool,
    default_display: str,
    forced_ids: list[str] | None = None,
) -> list[ProteinStructure]:
    if len(st) == 0:
        return []

    model = st[0]
    ss_map = _extract_sec_struct_map(st)
    stem = Path(filename).name
    for ext in (".mmcif.gz", ".cif.gz", ".pdb.gz", ".ent.gz", ".mmcif", ".cif", ".pdb", ".ent"):
        if stem.lower().endswith(ext):
            stem = stem[: -len(ext)]
            break

    polymer_chains = [
        ch
        for ch in model
        if any(_is_protein_residue(r) or _is_nucleic_residue(r) for r in ch)
    ]
    if selected_chains is None:
        chosen_chains = polymer_chains
    else:
        wanted = set(selected_chains)
        chosen_chains = [ch for ch in polymer_chains if ch.name in wanted]

    chosen_names = {ch.name for ch in chosen_chains}
    # Chains without polymer residues (e.g. standalone small-ligand chains) attach to first structure
    pure_ligand_chains = [
        ch
        for ch in model
        if ch.name not in chosen_names
        and not any(_is_protein_residue(r) or _is_nucleic_residue(r) for r in ch)
    ]

    if not chosen_chains:
        # File contains only ligands / non-polymer molecules
        all_chains = list(model)
        if not all_chains:
            return []
        return [
            _build_single_structure(
                name=stem,
                source_filename=filename,
                source_format=source_format,
                raw_source_bytes=raw_bytes,
                selected_chains=[ch.name for ch in all_chains],
                chain_objects=all_chains,
                extra_ligand_chains=[],
                ss_map=ss_map,
                include_ligands=include_ligands,
                include_waters=include_waters,
                default_display=default_display,
                combine_chains=combine_chains,
                struct_id=forced_ids[0] if forced_ids else None,
            )
        ]

    if combine_chains:
        ch_label = "+".join(ch.name for ch in chosen_chains)
        name = stem if len(chosen_chains) == 1 else f"{stem}_{ch_label}"
        return [
            _build_single_structure(
                name=name,
                source_filename=filename,
                source_format=source_format,
                raw_source_bytes=raw_bytes,
                selected_chains=[ch.name for ch in chosen_chains],
                chain_objects=chosen_chains,
                extra_ligand_chains=pure_ligand_chains,
                ss_map=ss_map,
                include_ligands=include_ligands,
                include_waters=include_waters,
                default_display=default_display,
                combine_chains=True,
                struct_id=forced_ids[0] if forced_ids else None,
            )
        ]

    structures: list[ProteinStructure] = []
    for idx, ch in enumerate(chosen_chains):
        name = stem if len(chosen_chains) == 1 else f"{stem}_{ch.name}"
        sid = forced_ids[idx] if forced_ids and idx < len(forced_ids) else None
        structures.append(
            _build_single_structure(
                name=name,
                source_filename=filename,
                source_format=source_format,
                raw_source_bytes=raw_bytes,
                selected_chains=[ch.name],
                chain_objects=[ch],
                extra_ligand_chains=pure_ligand_chains if idx == 0 else [],
                ss_map=ss_map,
                include_ligands=include_ligands,
                include_waters=include_waters,
                default_display=default_display,
                combine_chains=False,
                struct_id=sid,
            )
        )
    return structures


def _sanitize_filename(name: str) -> str:
    cleaned = re.sub(r'[<>:"/\\|?*\x00-\x1f]+', "_", name).strip().strip(".")
    return cleaned or "structure"


def _ss_header_lines(struct: ProteinStructure) -> list[str]:
    """Generate PDB HELIX and SHEET header records from Residue.sec_struct."""
    lines: list[str] = []
    helix_num = 1
    sheet_num = 1
    idx = 0
    prot_indices = struct.protein_residue_indices
    n = len(prot_indices)
    while idx < n:
        r0 = struct.residues[prot_indices[idx]]
        code = r0.sec_struct
        if code not in ("H", "E"):
            idx += 1
            continue
        end = idx
        while end + 1 < n:
            rn = struct.residues[prot_indices[end + 1]]
            if rn.chain_id != r0.chain_id or rn.sec_struct != code:
                break
            end += 1
        r1 = struct.residues[prot_indices[end]]
        ch = (r0.chain_id.strip() or "A")[:1]
        ic0 = (r0.ins_code.strip() or " ")[:1]
        ic1 = (r1.ins_code.strip() or " ")[:1]
        length = end - idx + 1
        if code == "H":
            lines.append(
                f"HELIX  {helix_num:3d} {helix_num:3d} {r0.res_name:<3s} {ch:1s} {r0.seq_num:4d}{ic0:1s}"
                f" {r1.res_name:<3s} {ch:1s} {r1.seq_num:4d}{ic1:1s}  1                                  {length:2d}"
            )
            helix_num += 1
        else:
            lines.append(
                f"SHEET  {1:3d} S{sheet_num:02d} 1 {r0.res_name:<3s} {ch:1s}{r0.seq_num:4d}{ic0:1s}"
                f" {r1.res_name:<3s} {ch:1s}{r1.seq_num:4d}{ic1:1s}  0"
            )
            sheet_num += 1
        idx = end + 1
    return lines


def structure_to_pdb_bytes(struct: ProteinStructure, *, use_world_coords: bool = True) -> bytes:
    """Serialize a ProteinStructure into PDB bytes using world or local coordinates."""
    coords = struct.world_coords() if use_world_coords else struct.coords_local
    st_out = gemmi.Structure()
    st_out.name = struct.name
    model = gemmi.Model("1")
    chains_by_id: dict[str, gemmi.Chain] = {}

    for res in struct.residues:
        ch_id = (res.chain_id.strip() or "A")[:1]
        gchain = chains_by_id.get(ch_id)
        if gchain is None:
            gchain = model.add_chain(gemmi.Chain(ch_id))
            chains_by_id[ch_id] = gchain

        gres = gemmi.Residue()
        gres.name = res.res_name
        ins = res.ins_code.strip() or " "
        gres.seqid = gemmi.SeqId(int(res.seq_num), ins)
        gres.het_flag = "H" if res.is_ligand else "A"

        for a_idx in res.atom_indices:
            at = struct.atoms[a_idx]
            pos = coords[a_idx]
            ga = gemmi.Atom()
            ga.name = at.name
            ga.element = gemmi.Element(at.element)
            ga.pos = gemmi.Position(float(pos[0]), float(pos[1]), float(pos[2]))
            ga.occ = 1.0
            ga.b_iso = float(at.b_factor)
            gres.add_atom(ga)

        gchain.add_residue(gres)

    st_out.add_model(model)
    st_out.setup_entities()
    pdb_body = st_out.make_pdb_string()
    ss_lines = _ss_header_lines(struct)
    if ss_lines:
        header = "\n".join(ss_lines) + "\n"
        pdb_body = header + pdb_body
    return pdb_body.encode("utf-8")


def prune_structure_residues(
    struct: ProteinStructure,
    delete_res_indices: set[int],
) -> ProteinStructure | None:
    """Return a pruned copy of `struct` removing `delete_res_indices`, or None if empty."""
    if not delete_res_indices:
        return struct

    kept_old_res = [r.index for r in struct.residues if r.index not in delete_res_indices]
    if not kept_old_res:
        return None

    new_atoms: list[Atom] = []
    new_coords_list: list[np.ndarray] = []
    new_residues: list[Residue] = []
    new_prot_res_indices: list[int] = []
    new_lig_res_indices: list[int] = []
    new_residue_states: list[ResidueState] = []
    old_to_new_atom: dict[int, int] = {}
    old_to_new_res: dict[int, int] = {}
    surviving_chains: list[str] = []

    for old_r_idx in kept_old_res:
        old_res = struct.residues[old_r_idx]
        old_rs = struct.residue_states[old_r_idx]
        new_r_idx = len(new_residues)
        old_to_new_res[old_r_idx] = new_r_idx

        if old_res.chain_id not in surviving_chains:
            surviving_chains.append(old_res.chain_id)

        new_atom_indices: list[int] = []
        for old_a_idx in old_res.atom_indices:
            old_atom = struct.atoms[old_a_idx]
            new_a_idx = len(new_atoms)
            old_to_new_atom[old_a_idx] = new_a_idx
            new_atom_indices.append(new_a_idx)
            new_atoms.append(
                Atom(
                    index=new_a_idx,
                    name=old_atom.name,
                    element=old_atom.element,
                    residue_index=new_r_idx,
                    is_backbone=old_atom.is_backbone,
                    b_factor=old_atom.b_factor,
                    altloc=old_atom.altloc,
                )
            )
            new_coords_list.append(struct.coords_local[old_a_idx])

        new_ca = old_to_new_atom.get(old_res.ca_atom_index) if old_res.ca_atom_index is not None else None
        new_c = old_to_new_atom.get(old_res.c_atom_index) if old_res.c_atom_index is not None else None
        new_n = old_to_new_atom.get(old_res.n_atom_index) if old_res.n_atom_index is not None else None

        new_residues.append(
            Residue(
                index=new_r_idx,
                chain_id=old_res.chain_id,
                seq_num=old_res.seq_num,
                ins_code=old_res.ins_code,
                res_name=old_res.res_name,
                one_letter=old_res.one_letter,
                is_protein=old_res.is_protein,
                is_ligand=old_res.is_ligand,
                atom_indices=new_atom_indices,
                ca_atom_index=new_ca,
                c_atom_index=new_c,
                n_atom_index=new_n,
                sec_struct=old_res.sec_struct,
            )
        )
        if old_res.is_protein:
            new_prot_res_indices.append(new_r_idx)
        else:
            new_lig_res_indices.append(new_r_idx)
        new_residue_states.append(
            ResidueState(
                color=old_rs.color,
                show_ca=old_rs.show_ca,
                show_backbone=old_rs.show_backbone,
                show_sidechain=old_rs.show_sidechain,
                show_ligand=old_rs.show_ligand,
            )
        )

    new_coords = np.vstack(new_coords_list).astype(np.float64) if new_coords_list else np.zeros((0, 3), dtype=np.float64)
    new_bonds = [
        Bond(old_to_new_atom[b.atom1], old_to_new_atom[b.atom2], b.order)
        for b in struct.bonds
        if b.atom1 in old_to_new_atom and b.atom2 in old_to_new_atom
    ]
    new_ca_bonds = [
        (old_to_new_atom[a1], old_to_new_atom[a2], old_to_new_res[r1], old_to_new_res[r2])
        for a1, a2, r1, r2 in struct.ca_bonds
        if a1 in old_to_new_atom and a2 in old_to_new_atom and r1 in old_to_new_res and r2 in old_to_new_res
    ]

    stem = Path(struct.source_filename).stem
    new_fl_map: list[int | None] | None = None
    if struct.full_length_map is not None and len(struct.full_length_map) == len(struct.protein_residue_indices):
        old_prot_pos = {r_idx: pos for pos, r_idx in enumerate(struct.protein_residue_indices)}
        new_fl_map = [
            struct.full_length_map[old_prot_pos[old_r_idx]]
            for old_r_idx in kept_old_res
            if struct.residues[old_r_idx].is_protein and old_r_idx in old_prot_pos
        ]

    pruned = ProteinStructure(
        id=struct.id,
        name=struct.name,
        source_filename=f"{stem}.pdb",
        source_format="pdb",
        raw_source_bytes=b"",
        selected_chains=surviving_chains,
        atoms=new_atoms,
        coords_local=new_coords,
        residues=new_residues,
        protein_residue_indices=new_prot_res_indices,
        ligand_residue_indices=new_lig_res_indices,
        bonds=new_bonds,
        ca_bonds=new_ca_bonds,
        residue_states=new_residue_states,
        transform=struct.transform.copy(),
        visible=struct.visible,
        combine_chains=struct.combine_chains,
        include_ligands=bool(new_lig_res_indices),
        include_waters=struct.include_waters,
        full_length_sequence=struct.full_length_sequence,
        full_length_header=struct.full_length_header,
        full_length_map=new_fl_map,
    )
    pruned.raw_source_bytes = structure_to_pdb_bytes(pruned, use_world_coords=False)
    return pruned


def export_structure_pdb(struct: ProteinStructure, out_path: str | Path) -> Path:
    """Export a single ProteinStructure in its current superposed world coordinates as PDB."""
    dest = Path(out_path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(structure_to_pdb_bytes(struct, use_world_coords=True))
    return dest


def export_all_structures_pdb(
    structures: Sequence[ProteinStructure],
    out_dir: str | Path,
    *,
    only_visible: bool = False,
) -> list[Path]:
    """Export all (or only visible) structures in world coordinates as individual PDB files."""
    target_dir = Path(out_dir)
    target_dir.mkdir(parents=True, exist_ok=True)

    used_names: set[str] = set()
    written: list[Path] = []
    for st in structures:
        if only_visible and not st.visible:
            continue
        base = _sanitize_filename(st.name)
        candidate = f"{base}.pdb"
        suffix = 2
        while candidate.lower() in used_names:
            candidate = f"{base}_{suffix}.pdb"
            suffix += 1
        used_names.add(candidate.lower())
        written.append(export_structure_pdb(st, target_dir / candidate))
    return written
