"""Tests for .prometeus ZIP project round-trip and Undo/Redo command history."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from prometeus.core.commands import (
    AddStructuresCommand,
    AlignmentSnapshotCommand,
    ColorResiduesCommand,
    SuperposeCommand,
    VisibilityCommand,
)
from prometeus.core.io.project_io import load_project, save_project
from prometeus.core.io.structure_io import load_structures_from_file
from prometeus.core.project import ProjectState


def test_project_save_load_roundtrip_and_undo(sample_pdb_file: Path, tmp_path: Path) -> None:
    proj = ProjectState()
    structs = load_structures_from_file(sample_pdb_file, selected_chains=["A", "B"], combine_chains=False)
    proj.execute(AddStructuresCommand(structs))

    s0 = proj.structures[0]
    proj.execute(ColorResiduesCommand([(s0.id, 1), (s0.id, 2)], (255, 70, 70)))
    proj.execute(VisibilityCommand([(s0.id, 1)], "sidechain", True))
    proj.execute(VisibilityCommand([(s0.id, 0)], "ca", False))

    before_aln = proj.alignment.to_snapshot()
    proj.alignment.shift_suffix_right(0, 2, 4)
    after_aln = proj.alignment.to_snapshot()
    proj.execute(AlignmentSnapshotCommand(before_aln, after_aln))

    old_tf = s0.transform.copy()
    new_tf = old_tf.copy()
    new_tf[:3, 3] = np.array([5.0, -3.0, 2.0])
    proj.execute(SuperposeCommand(s0.id, old_tf, new_tf))

    # Undo & redo transform check
    proj.undo()
    assert np.allclose(s0.transform, old_tf)
    proj.redo()
    assert np.allclose(s0.transform, new_tf)

    proj_file = tmp_path / "session.prometeus"
    cam_state = {"pivot": [1.0, 2.0, 3.0], "distance": 42.0, "slab_half": 18.0}
    save_project(proj, proj_file, camera_state=cam_state)

    restored = load_project(proj_file)
    assert len(restored.structures) == 2
    rs0 = restored.structures[0]
    assert np.allclose(rs0.transform, new_tf)
    assert rs0.residue_states[1].color == (255, 70, 70)
    assert rs0.residue_states[1].show_sidechain is True
    assert rs0.residue_states[0].show_ca is False
    assert restored.alignment.row_string(0, rs0) == "AF----DKAFDK"
    assert restored.camera_state["distance"] == 42.0
