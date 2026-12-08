"""Swiss-PdbViewer (SPDBV) project PDB importer."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from prometeus.core.alignment import AlignmentModel, AlignmentRow
from prometeus.core.constants import WATER_RESIDUE_NAMES
from prometeus.core.io.structure_io import load_structures_from_bytes, structure_to_pdb_bytes
from prometeus.core.project import ProjectState
from prometeus.core.structure import ProteinStructure, Residue


@dataclass(slots=True)
class _SpdbvLayerRaw:
    name: str
    visible: bool
    is_active: bool
    pdb_text: str
    sp_a: list[int]
    sp_f: list[int]
    sp_c: list[tuple[int, int, int] | None]
    key_to_slot: dict[tuple[str, str, str], int] = field(default_factory=dict)
    ordered_slots: list[int] = field(default_factory=list)


def is_spdbv_project_file(path: str | Path) -> bool:
    """Return True if *path* appears to be a multi-layer Swiss-PdbViewer (SPDBV) project PDB."""
    p = Path(path)
    if p.suffix.lower() not in (".pdb", ".ent"):
        return False
    try:
        text = p.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return False
    has_marker = False
    has_spdbv_meta = False
    for line in text.splitlines():
        if line.startswith(("SPDBVE", "SPDBVn")):
            has_marker = True
        elif line.startswith(("SPDBVi", "SPDBVf", "SPDBVc", "SPDBVa")):
            has_spdbv_meta = True
        if has_marker and has_spdbv_meta:
            return True
    return False


def _parse_spdbv_layer_section(lines: list[str], idx: int) -> _SpdbvLayerRaw | None:
    pdb_lines: list[str] = []
    name = f"Layer_{idx + 1}"
    visible = True
    is_active = False
    sp_a_tokens: list[str] = []
    sp_f_tokens: list[str] = []
    sp_c_tokens: list[str] = []

    key_to_slot: dict[tuple[str, str, str], int] = {}
    ordered_slots: list[int] = []
    last_key: tuple[str, str, str] | None = None
    slot_idx = 0

    for line in lines:
        if line.startswith("SPDBVn"):
            nm = line[6:].strip()
            if nm:
                name = nm
        elif line.startswith("SPDBVi"):
            toks = line[6:].strip().split()
            # Format: "<layer_num> <loaded_or_can_show> <visible> ... <flag>"
            if len(toks) >= 3:
                try:
                    visible = int(toks[2]) != 0
                except ValueError:
                    visible = True
            elif len(toks) >= 2:
                try:
                    visible = int(toks[1]) != 0
                except ValueError:
                    visible = True
            if toks:
                try:
                    is_active = int(toks[-1]) != 0
                except ValueError:
                    is_active = False
        elif line.startswith("SPDBVa"):
            sp_a_tokens.extend(line[6:].strip().split())
        elif line.startswith("SPDBVf"):
            sp_f_tokens.extend(line[6:].strip().split())
        elif line.startswith("SPDBVc"):
            sp_c_tokens.extend(line[6:].strip().split())
        elif line.startswith("SPDBV"):
            # Other SPDBV metadata lines (SPDBVT, SPDBVV, SPDBVo, SPDBVC, SPDBVl, SPDBVb, SPDBVg, SPDBVp)
            continue
        elif line.startswith(("ATOM  ", "HETATM", "TER", "HEADER", "TITLE ", "COMPND", "REMARK", "CRYST1", "HELIX ", "SHEET ", "SSBOND", "CONECT")):
            pdb_lines.append(line)
            if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 27:
                res_name = line[17:20].strip()
                chain_id = line[21:22]
                res_id = line[22:27].strip()
                key = (res_name, chain_id, res_id)
                if key != last_key and key not in key_to_slot:
                    key_to_slot[key] = slot_idx
                    ordered_slots.append(slot_idx)
                    slot_idx += 1
                last_key = key
            elif line.startswith("TER"):
                # SPDBV inserts one metadata slot in SPDBVf/SPDBVc/SPDBVa per TER record
                slot_idx += 1
                last_key = None

    has_atoms = any(l.startswith(("ATOM  ", "HETATM")) for l in pdb_lines)
    if not has_atoms:
        return None

    sp_a: list[int] = []
    for tok in sp_a_tokens:
        try:
            sp_a.append(int(tok))
        except ValueError:
            pass

    sp_f: list[int] = []
    for tok in sp_f_tokens:
        try:
            sp_f.append(int(tok))
        except ValueError:
            pass

    sp_c: list[tuple[int, int, int] | None] = []
    floats: list[float] = []
    for tok in sp_c_tokens:
        try:
            floats.append(float(tok))
        except ValueError:
            pass
    for i in range(0, len(floats) - 2, 3):
        r, g, b = floats[i], floats[i + 1], floats[i + 2]
        if r <= 0.005 and g <= 0.005 and b <= 0.005:
            sp_c.append(None)  # Black in SPDBV defaults cleanly to element colors on Prometeus's black canvas
        else:
            sp_c.append((
                max(0, min(255, int(round(r * 255.0)))),
                max(0, min(255, int(round(g * 255.0)))),
                max(0, min(255, int(round(b * 255.0)))),
            ))

    pdb_text = "\n".join(pdb_lines) + "\nEND\n"
    return _SpdbvLayerRaw(
        name=name,
        visible=visible,
        is_active=is_active,
        pdb_text=pdb_text,
        sp_a=sp_a,
        sp_f=sp_f,
        sp_c=sp_c,
        key_to_slot=key_to_slot,
        ordered_slots=ordered_slots,
    )


def _count_pdb_waters(pdb_text: str) -> int:
    seen: set[tuple[str, str, str]] = set()
    for line in pdb_text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 27:
            rname = line[17:20].strip().upper()
            if rname in WATER_RESIDUE_NAMES:
                seen.add((line[21:22], line[22:27].strip(), rname))
    return len(seen)


def _residue_slot_index(layer: _SpdbvLayerRaw, res: Residue, fallback_idx: int) -> int:
    key = (res.res_name, res.chain_id, f"{res.seq_num}{res.ins_code.strip()}")
    if key in layer.key_to_slot:
        return layer.key_to_slot[key]
    if 0 <= fallback_idx < len(layer.ordered_slots):
        return layer.ordered_slots[fallback_idx]
    return fallback_idx


def _build_aligned_row_cells(layer: _SpdbvLayerRaw, st: ProteinStructure) -> list[int | None]:
    """Reconstruct alignment row cells from SPDBVa using TER-aware slot mapping."""
    prot_indices = st.protein_residue_indices
    if not prot_indices:
        return []
    if len(layer.sp_a) < len(layer.ordered_slots):
        return list(range(len(prot_indices)))

    slot_cols: list[int | None] = []
    aligned_cols: list[int] = []
    for r_idx in prot_indices:
        s_idx = _residue_slot_index(layer, st.residues[r_idx], r_idx)
        if 0 <= s_idx < len(layer.sp_a):
            col = layer.sp_a[s_idx]
            if 0 <= col < 65535:
                slot_cols.append(col)
                aligned_cols.append(col)
                continue
        slot_cols.append(None)

    if not aligned_cols:
        return list(range(len(prot_indices)))

    # Verify aligned columns are strictly monotonic
    if any(b <= a for a, b in zip(aligned_cols, aligned_cols[1:])):
        return list(range(len(prot_indices)))

    cells: list[int | None] = [None] * (aligned_cols[-1] + 1)
    next_min_col = 0
    for prot_pos, col in enumerate(slot_cols):
        if col is not None:
            cells[col] = prot_pos
            next_min_col = max(next_min_col, col + 1)
        else:
            # Place unaligned residue (65535) in the earliest free slot preserving sequence order
            pos = next_min_col
            while pos < len(cells) and cells[pos] is not None:
                pos += 1
            if pos >= len(cells):
                cells.extend([None] * (pos - len(cells) + 1))
            cells[pos] = prot_pos
            next_min_col = pos + 1
    return cells


def import_spdbv_project(path: str | Path) -> ProjectState:
    """Import a Swiss-PdbViewer multi-layer project PDB into a fresh ProjectState."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    sections: list[list[str]] = []
    cur: list[str] = []
    for line in text.splitlines():
        if line.startswith("SPDBVE") or line.strip() == "END":
            if cur:
                sections.append(cur)
                cur = []
        else:
            cur.append(line)
    if cur:
        sections.append(cur)

    layers: list[_SpdbvLayerRaw] = []
    for idx, sec in enumerate(sections):
        parsed = _parse_spdbv_layer_section(sec, idx)
        if parsed is not None:
            layers.append(parsed)

    if not layers:
        raise ValueError("No valid SPDBV structure layers found in file.")

    structures: list[ProteinStructure] = []
    align_rows: list[AlignmentRow] = []
    active_sid: str | None = None
    first_visible_sid: str | None = None

    for layer in layers:
        water_cnt = _count_pdb_waters(layer.pdb_text)
        loaded_no_wat = load_structures_from_bytes(
            layer.pdb_text.encode("utf-8"),
            f"{layer.name}.pdb",
            combine_chains=True,
            include_ligands=True,
            include_waters=False,
        )
        if not loaded_no_wat:
            continue
        st = loaded_no_wat[0]
        if water_cnt > 0 and len(layer.ordered_slots) >= len(st.residues) + water_cnt:
            loaded_wat = load_structures_from_bytes(
                layer.pdb_text.encode("utf-8"),
                f"{layer.name}.pdb",
                combine_chains=True,
                include_ligands=True,
                include_waters=True,
            )
            if loaded_wat:
                st = loaded_wat[0]

        st.name = layer.name
        st.visible = layer.visible
        if layer.visible and first_visible_sid is None:
            first_visible_sid = st.id
        if layer.is_active and active_sid is None:
            active_sid = st.id

        n_res = len(st.residues)
        # Apply SPDBVf visibility bitmask (1=backbone/CA, 2=sidechain) and SPDBVc colors via TER-aware slots
        for r_idx in range(n_res):
            res = st.residues[r_idx]
            rs = st.residue_states[r_idx]
            slot_idx = _residue_slot_index(layer, res, r_idx)
            if 0 <= slot_idx < len(layer.sp_f):
                flags = layer.sp_f[slot_idx]
                if res.is_protein:
                    has_bb = bool(flags & 1)
                    has_sc = bool(flags & 2)
                    rs.show_ca = has_bb
                    rs.show_backbone = has_bb
                    rs.show_sidechain = has_sc
                else:
                    rs.show_ligand = bool(flags & 3)
            if 0 <= slot_idx < len(layer.sp_c):
                rs.color = layer.sp_c[slot_idx]

        # Normalize raw PDB bytes cleanly so .prometeus saves work seamlessly
        st.source_format = "pdb"
        st.raw_source_bytes = structure_to_pdb_bytes(st, use_world_coords=False)
        structures.append(st)

        cells = _build_aligned_row_cells(layer, st)
        align_rows.append(AlignmentRow(st.id, cells))

    if not structures:
        raise ValueError("No protein or ligand structures could be parsed from SPDBV file.")

    project = ProjectState()
    project.structures = structures
    project.alignment = AlignmentModel(align_rows)
    project.alignment.trim_common_edges()
    project.active_structure_id = active_sid or first_visible_sid or structures[0].id
    project.ensure_active_structure()
    return project
