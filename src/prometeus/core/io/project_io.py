"""Save and load .prometeus ZIP project archives."""

from __future__ import annotations

import json
from pathlib import Path
import zipfile

import numpy as np

from prometeus import __version__
from prometeus.core.alignment import AlignmentModel, AlignmentRow
from prometeus.core.io.structure_io import load_structures_from_bytes
from prometeus.core.project import Preferences, ProjectState
from prometeus.core.structure import ProteinStructure

PROJECT_FORMAT_VERSION = 1


def save_project(project: ProjectState, path: str | Path, camera_state: dict | None = None) -> None:
    """Serialize ProjectState into a self-contained .prometeus ZIP archive."""
    out_path = Path(path)
    if camera_state is not None:
        project.camera_state = dict(camera_state)

    struct_entries: list[dict] = []
    source_blobs: dict[str, bytes] = {}

    for st in project.structures:
        ext = "cif" if st.source_format == "cif" else "pdb"
        blob_name = f"structures/{st.id}.{ext}"
        source_blobs[blob_name] = st.raw_source_bytes

        res_states_data = []
        for rs in st.residue_states:
            res_states_data.append(
                [
                    list(rs.color) if rs.color is not None else None,
                    bool(rs.show_ca),
                    bool(rs.show_backbone),
                    bool(rs.show_sidechain),
                    bool(rs.show_ligand),
                ]
            )

        struct_entries.append(
            {
                "id": st.id,
                "name": st.name,
                "source_filename": st.source_filename,
                "source_format": st.source_format,
                "blob_path": blob_name,
                "selected_chains": st.selected_chains,
                "combine_chains": st.combine_chains,
                "include_ligands": st.include_ligands,
                "include_waters": st.include_waters,
                "visible": st.visible,
                "transform": st.transform.tolist(),
                "residue_states": res_states_data,
                "full_length_sequence": st.full_length_sequence,
                "full_length_header": st.full_length_header,
                "full_length_map": st.full_length_map,
            }
        )

    manifest = {
        "format_version": PROJECT_FORMAT_VERSION,
        "app_version": __version__,
        "active_structure_id": project.active_structure_id,
        "preferences": project.preferences.to_dict(),
        "camera_state": project.camera_state,
        "structures": struct_entries,
        "alignment": [
            {"structure_id": r.structure_id, "cells": r.cells}
            for r in project.alignment.rows
        ],
        "figure_mask": list(project.alignment.figure_mask),
        "nonlinear_mask": list(project.alignment.nonlinear_mask),
    }

    with zipfile.ZipFile(out_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("manifest.json", json.dumps(manifest, indent=2))
        for blob_path, blob_bytes in source_blobs.items():
            zf.writestr(blob_path, blob_bytes)


def load_project(path: str | Path) -> ProjectState:
    """Restore a ProjectState from a .prometeus ZIP archive."""
    in_path = Path(path)
    with zipfile.ZipFile(in_path, "r") as zf:
        manifest = json.loads(zf.read("manifest.json").decode("utf-8"))
        structures: list[ProteinStructure] = []

        for entry in manifest.get("structures", []):
            raw_bytes = zf.read(entry["blob_path"])
            loaded = load_structures_from_bytes(
                raw_bytes,
                entry["source_filename"],
                selected_chains=entry.get("selected_chains"),
                combine_chains=bool(entry.get("combine_chains", False)),
                include_ligands=bool(entry.get("include_ligands", True)),
                include_waters=bool(entry.get("include_waters", False)),
                forced_ids=[entry["id"]],
            )
            if not loaded:
                continue
            st = loaded[0]
            st.id = entry["id"]
            st.name = entry["name"]
            st.visible = bool(entry.get("visible", True))
            st.transform = np.asarray(entry["transform"], dtype=np.float64).reshape(4, 4)

            saved_states = entry.get("residue_states", [])
            for idx, state_row in enumerate(saved_states):
                if idx >= len(st.residue_states):
                    break
                col, s_ca, s_bb, s_sc, s_lig = state_row
                rs = st.residue_states[idx]
                rs.color = (int(col[0]), int(col[1]), int(col[2])) if col is not None else None
                rs.show_ca = bool(s_ca)
                rs.show_backbone = bool(s_bb)
                rs.show_sidechain = bool(s_sc)
                rs.show_ligand = bool(s_lig)

            fl_seq = entry.get("full_length_sequence")
            fl_hdr = entry.get("full_length_header")
            fl_map = entry.get("full_length_map")
            if isinstance(fl_seq, str) and isinstance(fl_map, list) and len(fl_map) == len(st.protein_residue_indices):
                st.full_length_sequence = fl_seq
                st.full_length_header = fl_hdr if isinstance(fl_hdr, str) else None
                st.full_length_map = [int(v) if v is not None else None for v in fl_map]

            structures.append(st)

    project = ProjectState()
    project.structures = structures
    project.preferences = Preferences.from_dict(manifest.get("preferences", {}))
    project.camera_state = manifest.get("camera_state", {})
    project.active_structure_id = manifest.get("active_structure_id")
    project.ensure_active_structure()

    rows = [
        AlignmentRow(r["structure_id"], list(r["cells"]))
        for r in manifest.get("alignment", [])
        if project.structure_by_id(r["structure_id"]) is not None
    ]
    raw_mask = manifest.get("figure_mask")
    fig_mask = [bool(v) for v in raw_mask] if isinstance(raw_mask, list) else None
    raw_nl_mask = manifest.get("nonlinear_mask")
    nl_mask = [bool(v) for v in raw_nl_mask] if isinstance(raw_nl_mask, list) else None
    project.alignment = AlignmentModel(rows, figure_mask=fig_mask, nonlinear_mask=nl_mask)
    # Ensure any structure not in alignment gets added
    for st in project.structures:
        project.alignment.add_structure(st)
    # Repair any stale/out-of-range residue indices (e.g. from older saved projects)
    project.alignment.sanitize_for_structures(project.structures)

    return project
