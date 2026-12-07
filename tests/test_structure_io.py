"""Tests for PDB/mmCIF loading, bond orders, multi-chain modes, and ligands."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from prometeus.core.io.structure_io import (
    export_all_structures_pdb,
    inspect_structure_file,
    load_structures_from_file,
)


def test_inspect_and_load_pdb_separate_vs_combined(sample_pdb_file: Path) -> None:
    insp = inspect_structure_file(sample_pdb_file)
    assert insp.source_format == "pdb"
    assert [c.chain_id for c in insp.chains] == ["A", "B"]
    assert insp.chains[0].residue_count == 8
    assert insp.chains[1].residue_count == 4
    assert insp.ligand_count == 2
    assert insp.water_count == 1

    # Separate chains -> 2 structures, waters excluded by default
    sep = load_structures_from_file(sample_pdb_file, selected_chains=["A", "B"], combine_chains=False)
    assert len(sep) == 2
    assert sep[0].protein_sequence() == "AFDKAFDK"
    assert sep[1].protein_sequence() == "GGGG"
    assert len(sep[0].ligand_residue_indices) == 2
    assert len(sep[1].ligand_residue_indices) == 0

    # Combined chains -> 1 structure, CA trace must NOT bridge chain A to chain B
    comb = load_structures_from_file(sample_pdb_file, selected_chains=["A", "B"], combine_chains=True)
    assert len(comb) == 1
    st = comb[0]
    assert st.protein_sequence() == "AFDKAFDKGGGG"
    for _a1, _a2, r1, r2 in st.ca_bonds:
        assert st.residues[r1].chain_id == st.residues[r2].chain_id


def test_bond_orders_and_mmcif_loading(sample_cif_file: Path) -> None:
    structs = load_structures_from_file(sample_cif_file, include_ligands=True)
    assert len(structs) == 1
    st = structs[0]
    assert st.source_format == "cif"
    assert st.protein_sequence() == "AFDKAFDK"

    orders = set(b.order for b in st.bonds)
    # Single (1), double C=O / CG=OD1 (2), aromatic PHE (4)
    assert 1 in orders
    assert 2 in orders
    assert 4 in orders

    # Ligand C1-O1 at 1.20 A should be inferred as order 2
    lig_bonds = [
        b for b in st.bonds
        if st.residues[st.atoms[b.atom1].residue_index].res_name == "LIG"
    ]
    assert len(lig_bonds) == 1
    assert lig_bonds[0].order == 2


def test_exclude_ligands_and_include_waters(sample_pdb_file: Path) -> None:
    no_lig = load_structures_from_file(
        sample_pdb_file,
        selected_chains=["A"],
        include_ligands=False,
        include_waters=False,
    )
    assert len(no_lig[0].ligand_residue_indices) == 0

    with_wat = load_structures_from_file(
        sample_pdb_file,
        selected_chains=["A"],
        include_ligands=True,
        include_waters=True,
    )
    assert len(with_wat[0].ligand_residue_indices) == 3


def test_export_superposed_structures_pdb(sample_pdb_file: Path, tmp_path: Path) -> None:
    structs = load_structures_from_file(sample_pdb_file, selected_chains=["A", "B"], combine_chains=True)
    s1 = structs[0]
    s2 = load_structures_from_file(sample_pdb_file, selected_chains=["A"], combine_chains=False)[0]
    # Force duplicate name to verify unique filename disambiguation
    s1.name = "dup_model"
    s2.name = "dup_model"

    # Apply rotation + translation to s2
    ang = 0.6
    rot = np.array(
        [[math.cos(ang), -math.sin(ang), 0.0], [math.sin(ang), math.cos(ang), 0.0], [0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    trans = np.array([11.5, -4.25, 7.75], dtype=np.float64)
    s2.apply_rigid_transform(rot, trans)

    out_dir = tmp_path / "pdb_export"
    written = export_all_structures_pdb([s1, s2], out_dir)
    assert len(written) == 2
    assert written[0].name == "dup_model.pdb"
    assert written[1].name == "dup_model_2.pdb"

    # Reload exported PDBs and verify superposed world coordinates and chains/ligands match
    re1 = load_structures_from_file(written[0], selected_chains=["A", "B"], combine_chains=True)[0]
    re2 = load_structures_from_file(written[1], selected_chains=["A"], combine_chains=False)[0]
    assert np.allclose(re1.world_coords(), s1.world_coords(), atol=2e-3)
    assert np.allclose(re2.world_coords(), s2.world_coords(), atol=2e-3)
    assert len(re1.ligand_residue_indices) == len(s1.ligand_residue_indices)
