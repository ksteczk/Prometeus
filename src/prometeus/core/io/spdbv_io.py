"""Swiss-PdbViewer (SPDBV) project PDB importer."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from prometeus.core.alignment import AlignmentModel, AlignmentRow
from prometeus.core.constants import WATER_RESIDUE_NAMES
from prometeus.core.io.structure_io import load_structures_from_bytes, structure_to_pdb_bytes
from prometeus.core.project import ProjectState
from prometeus.core.structure import ProteinStructure


@dataclass(slots=True)
class _SpdbvLayerRaw:
    name: str
    visible: bool
    is_active: bool
    pdb_text: str
    sp_a: list[int]
    sp_f: list[int]
    sp_c: list[tuple[int, int, int] | None]


def _parse_spdbv_layer_section(lines: list[str], idx: int) -> _SpdbvLayerRaw | None:
    pdb_lines: list[str] = []
    name = f"Layer_{idx + 1}"
    visible = True
    is_active = False
    sp_a_tokens: list[str] = []
    sp_f_tokens: list[str] = []
    sp_c_tokens: list[str] = []

    for line in lines:
        if line.startswith("SPDBVn"):
            nm = line[6:].strip()
            if nm:
                name = nm
        elif line.startswith("SPDBVi"):
            toks = line[6:].strip().split()
            # Format observed: "<layer_num> <visible> ... <is_active>"
            if len(toks) >= 2:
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
    )


def _count_pdb_waters(pdb_text: str) -> int:
    seen: set[tuple[str, str, str]] = set()
    water_res = set()
    for line in pdb_text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 27:
            rname = line[17:20].strip().upper()
            if rname in WATER_RESIDUE_NAMES:
                key = (line[21:22], line[22:27].strip(), rname)
                if key not in seen:
                    seen.add(key)
                    water_res.add(key)
    return len(water_res)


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
        if water_cnt > 0 and len(layer.sp_f) == len(st.residues) + water_cnt:
            st = load_structures_from_bytes(
                layer.pdb_text.encode("utf-8"),
                f"{layer.name}.pdb",
                combine_chains=True,
                include_ligands=True,
                include_waters=True,
            )[0]

        st.name = layer.name
        st.visible = layer.visible
        if layer.is_active and active_sid is None:
            active_sid = st.id

        n_res = len(st.residues)
        # Apply SPDBVf visibility bitmask (1=backbone/CA, 2=sidechain) and SPDBVc colors
        for r_idx in range(n_res):
            res = st.residues[r_idx]
            rs = st.residue_states[r_idx]
            if r_idx < len(layer.sp_f):
                flags = layer.sp_f[r_idx]
                if res.is_protein:
                    has_bb = bool(flags & 1)
                    has_sc = bool(flags & 2)
                    rs.show_ca = has_bb
                    rs.show_backbone = has_bb
                    rs.show_sidechain = has_sc
                else:
                    rs.show_ligand = bool(flags & 3)
            if r_idx < len(layer.sp_c):
                rs.color = layer.sp_c[r_idx]

        # Normalize raw PDB bytes cleanly so .prometeus saves work seamlessly
        st.source_format = "pdb"
        st.raw_source_bytes = structure_to_pdb_bytes(st, use_world_coords=False)
        structures.append(st)

        # Build aligned row from SPDBVa columns if present and strictly monotonic
        cells: list[int | None] | None = None
        if len(layer.sp_a) >= len(st.residues):
            mapped: list[tuple[int, int]] = []
            valid_a = True
            last_col = -1
            for prot_pos, r_idx in enumerate(st.protein_residue_indices):
                col = layer.sp_a[r_idx]
                if col >= 65535 or col <= last_col:
                    if col < 65535:
                        valid_a = False
                        break
                    # Unaligned residue in SPDBV -> fallback to sequential placement
                    valid_a = False
                    break
                mapped.append((col, prot_pos))
                last_col = col
            if valid_a and mapped:
                width = mapped[-1][0] + 1
                cells = [None] * width
                for col, prot_pos in mapped:
                    cells[col] = prot_pos
        if cells is None:
            cells = list(range(len(st.protein_residue_indices)))
        align_rows.append(AlignmentRow(st.id, cells))

    if not structures:
        raise ValueError("No protein or ligand structures could be parsed from SPDBV file.")

    project = ProjectState()
    project.structures = structures
    project.alignment = AlignmentModel(align_rows)
    project.alignment.trim_common_edges()
    project.active_structure_id = active_sid or structures[0].id
    project.ensure_active_structure()
    return project
