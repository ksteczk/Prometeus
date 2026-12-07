"""PDB and mmCIF inspection and loading via gemmi."""

from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
import re
from typing import Sequence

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
    """Summary of one polymer protein chain inside a structure file."""

    chain_id: str
    residue_count: int
    start_seq: str
    end_seq: str


@dataclass(frozen=True, slots=True)
class FileInspection:
    """Pre-load metadata extracted from a PDB or mmCIF file."""

    path: Path
    source_format: str
    chains: list[ChainSummary]
    ligand_count: int
    water_count: int


def _detect_format(path: Path) -> str:
    lower = path.name.lower()
    if lower.endswith((".cif", ".cif.gz", ".mmcif", ".mmcif.gz")):
        return "cif"
    return "pdb"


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


def _extract_sec_struct_map(st: gemmi.Structure) -> dict[tuple[str, int, str], str]:
    """Build (chain_id, seq_num, ins_code) -> 'H' or 'E' lookup from HELIX/SHEET records."""
    ss_map: dict[tuple[str, int, str], str] = {}
    for helix in st.helices:
        start = helix.start
        end = helix.end
        if start.chain_name != end.chain_name:
            continue
        chain = st[0].find_chain(start.chain_name) if len(st) > 0 else None
        if chain is None:
            continue
        in_range = False
        for res in chain:
            if res.seqid == start.res_id.seqid:
                in_range = True
            if in_range:
                ss_map[(start.chain_name, int(res.seqid.num), str(res.seqid.icode).strip())] = "H"
            if res.seqid == end.res_id.seqid:
                break

    for sheet in st.sheets:
        for strand in sheet.strands:
            start = strand.start
            end = strand.end
            if start.chain_name != end.chain_name:
                continue
            chain = st[0].find_chain(start.chain_name) if len(st) > 0 else None
            if chain is None:
                continue
            in_range = False
            for res in chain:
                if res.seqid == start.res_id.seqid:
                    in_range = True
                if in_range:
                    ss_map[(start.chain_name, int(res.seqid.num), str(res.seqid.icode).strip())] = "E"
                if res.seqid == end.res_id.seqid:
                    break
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


def _ccd_bonds_for_residue(res_name: str) -> list[tuple[str, str, int]] | None:
    """Query gemmi's built-in monomer/CCD table when available."""
    try:
        ccd = gemmi.cif.read_string("")  # pragma: no cover - placeholder check
    except Exception:
        ccd = None
    _ = ccd
    try:
        info = gemmi.find_tabulated_residue(res_name.strip().upper())
        _ = info
    except Exception:
        pass
    return None


def inspect_structure_file(path: str | Path) -> FileInspection:
    """Inspect chains, ligands, and waters in a PDB or mmCIF file without full build."""
    file_path = Path(path)
    st = gemmi.read_structure(str(file_path))
    if len(st) == 0:
        return FileInspection(file_path, _detect_format(file_path), [], 0, 0)

    model = st[0]
    chains: list[ChainSummary] = []
    ligand_count = 0
    water_count = 0

    for ch in model:
        prot_res = [r for r in ch if _is_protein_residue(r)]
        if prot_res:
            s0 = f"{prot_res[0].seqid.num}{str(prot_res[0].seqid.icode).strip()}"
            s1 = f"{prot_res[-1].seqid.num}{str(prot_res[-1].seqid.icode).strip()}"
            chains.append(ChainSummary(ch.name, len(prot_res), s0, s1))
        for r in ch:
            if _is_protein_residue(r):
                continue
            rname = r.name.strip().upper()
            if rname in WATER_RESIDUE_NAMES or r.is_water():
                water_count += 1
            else:
                ligand_count += 1

    return FileInspection(
        path=file_path,
        source_format=_detect_format(file_path),
        chains=chains,
        ligand_count=ligand_count,
        water_count=water_count,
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
        ccd = None if res.is_protein else _ccd_bonds_for_residue(res.res_name)
        bonds.extend(
            build_residue_bonds(
                res.res_name,
                res.atom_indices,
                atom_names,
                elements,
                coords,
                is_protein=res.is_protein,
                ccd_bonds=ccd,
            )
        )

    # Inter-residue peptide C(i) - N(i+1) bonds and CA trace bonds (broken across chains or >4.5 A)
    ca_bonds: list[tuple[int, int, int, int]] = []
    for k in range(len(protein_residue_indices) - 1):
        r1 = residues[protein_residue_indices[k]]
        r2 = residues[protein_residue_indices[k + 1]]
        if r1.chain_id != r2.chain_id:
            continue
        if r1.c_atom_index is not None and r2.n_atom_index is not None:
            d_cn = float(np.linalg.norm(coords[r1.c_atom_index] - coords[r2.n_atom_index]))
            if d_cn < 2.0:
                a1, a2 = r1.c_atom_index, r2.n_atom_index
                bonds.append(Bond(min(a1, a2), max(a1, a2), 1))
        if r1.ca_atom_index is not None and r2.ca_atom_index is not None:
            d_ca = float(np.linalg.norm(coords[r1.ca_atom_index] - coords[r2.ca_atom_index]))
            if d_ca < 4.5:
                ca_bonds.append((r1.ca_atom_index, r2.ca_atom_index, r1.index, r2.index))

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
    fmt = _detect_format(Path(filename))
    if fmt == "cif":
        doc = gemmi.cif.read_string(raw_bytes.decode("utf-8", errors="replace"))
        st = gemmi.make_structure_from_block(doc.sole_block())
    else:
        st = gemmi.read_pdb_string(raw_bytes.decode("utf-8", errors="replace"))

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
    st = gemmi.read_structure(str(file_path))
    return _load_from_gemmi_structure(
        st=st,
        raw_bytes=raw_bytes,
        filename=file_path.name,
        source_format=_detect_format(file_path),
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

    protein_chains = [ch for ch in model if any(_is_protein_residue(r) for r in ch)]
    if selected_chains is None:
        chosen_chains = protein_chains
    else:
        wanted = set(selected_chains)
        chosen_chains = [ch for ch in protein_chains if ch.name in wanted]

    chosen_names = {ch.name for ch in chosen_chains}
    # Chains without polymer residues (e.g. standalone ligand chains) attach to first structure
    pure_ligand_chains = [ch for ch in model if ch.name not in chosen_names and not any(_is_protein_residue(r) for r in ch)]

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


def export_structure_pdb(struct: ProteinStructure, out_path: str | Path) -> Path:
    """Export a single ProteinStructure in its current superposed world coordinates as PDB."""
    dest = Path(out_path)
    dest.parent.mkdir(parents=True, exist_ok=True)

    world = struct.world_coords()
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
            pos = world[a_idx]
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
    st_out.write_pdb(str(dest))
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
