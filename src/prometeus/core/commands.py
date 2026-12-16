"""Undo/Redo Command pattern for all Prometeus project mutations."""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import TYPE_CHECKING

import numpy as np

from prometeus.core.constants import RGB
from prometeus.core.structure import ProteinStructure

if TYPE_CHECKING:
    from prometeus.core.project import ProjectState


class Command(ABC):
    """Reversible mutation operating on a ProjectState."""

    description: str = "Action"

    @abstractmethod
    def redo(self, project: ProjectState) -> None: ...

    @abstractmethod
    def undo(self, project: ProjectState) -> None: ...


class UndoStack:
    """Bounded Undo/Redo command history."""

    def __init__(self, max_depth: int = 200) -> None:
        self.max_depth = max_depth
        self._undo: list[Command] = []
        self._redo: list[Command] = []

    def clear(self) -> None:
        self._undo.clear()
        self._redo.clear()

    @property
    def can_undo(self) -> bool:
        return bool(self._undo)

    @property
    def can_redo(self) -> bool:
        return bool(self._redo)

    def push_and_execute(self, cmd: Command, project: ProjectState) -> None:
        cmd.redo(project)
        self._undo.append(cmd)
        if len(self._undo) > self.max_depth:
            self._undo.pop(0)
        self._redo.clear()

    def undo(self, project: ProjectState) -> Command | None:
        if not self._undo:
            return None
        cmd = self._undo.pop()
        cmd.undo(project)
        self._redo.append(cmd)
        return cmd

    def redo(self, project: ProjectState) -> Command | None:
        if not self._redo:
            return None
        cmd = self._redo.pop()
        cmd.redo(project)
        self._undo.append(cmd)
        return cmd


class ColorResiduesCommand(Command):
    """Set or reset color for a list of (structure_id, residue_idx)."""

    def __init__(self, targets: list[tuple[str, int]], new_color: RGB | None, description: str = "Color residues") -> None:
        self.description = description
        self.targets = list(targets)
        self.new_color = new_color
        self._old_colors: list[tuple[str, int, RGB | None]] = []

    def redo(self, project: ProjectState) -> None:
        if not self._old_colors:
            for sid, r_idx in self.targets:
                st = project.structure_by_id(sid)
                if st is not None and 0 <= r_idx < len(st.residue_states):
                    self._old_colors.append((sid, r_idx, st.residue_states[r_idx].color))
        for sid, r_idx, _ in self._old_colors:
            st = project.structure_by_id(sid)
            if st is not None:
                st.residue_states[r_idx].color = self.new_color
        project.dirty_structure_ids = {sid for sid, _r, _c in self._old_colors}

    def undo(self, project: ProjectState) -> None:
        for sid, r_idx, old_col in self._old_colors:
            st = project.structure_by_id(sid)
            if st is not None and 0 <= r_idx < len(st.residue_states):
                st.residue_states[r_idx].color = old_col
        project.dirty_structure_ids = {sid for sid, _r, _c in self._old_colors}


class VisibilityCommand(Command):
    """Modify per-residue display flags (ca, backbone, sidechain, full, ligand)."""

    def __init__(
        self,
        targets: list[tuple[str, int]],
        aspect: str,  # "ca" | "backbone" | "sidechain" | "full" | "ligand"
        visible: bool,
        description: str = "Change display",
    ) -> None:
        self.description = description
        self.targets = list(targets)
        self.aspect = aspect
        self.visible = visible
        self._old_states: list[tuple[str, int, tuple[bool, bool, bool, bool]]] = []

    def redo(self, project: ProjectState) -> None:
        if not self._old_states:
            for sid, r_idx in self.targets:
                st = project.structure_by_id(sid)
                if st is not None and 0 <= r_idx < len(st.residue_states):
                    rs = st.residue_states[r_idx]
                    self._old_states.append(
                        (sid, r_idx, (rs.show_ca, rs.show_backbone, rs.show_sidechain, rs.show_ligand))
                    )
        for sid, r_idx, _ in self._old_states:
            st = project.structure_by_id(sid)
            if st is None:
                continue
            res = st.residues[r_idx]
            rs = st.residue_states[r_idx]
            if res.is_ligand:
                if self.aspect in ("ligand", "full"):
                    rs.show_ligand = self.visible
                continue
            if self.aspect == "ca":
                rs.show_ca = self.visible
            elif self.aspect == "backbone":
                rs.show_backbone = self.visible
            elif self.aspect == "sidechain":
                rs.show_sidechain = self.visible
            elif self.aspect == "full":
                rs.show_backbone = self.visible
                rs.show_sidechain = self.visible
            elif self.aspect == "ligand":
                rs.show_ligand = self.visible
        project.dirty_structure_ids = {sid for sid, _r, _s in self._old_states}

    def undo(self, project: ProjectState) -> None:
        for sid, r_idx, (ca, bb, sc, lig) in self._old_states:
            st = project.structure_by_id(sid)
            if st is not None and 0 <= r_idx < len(st.residue_states):
                rs = st.residue_states[r_idx]
                rs.show_ca = ca
                rs.show_backbone = bb
                rs.show_sidechain = sc
                rs.show_ligand = lig
        project.dirty_structure_ids = {sid for sid, _r, _s in self._old_states}


class AlignmentSnapshotCommand(Command):
    """Commit an alignment edit (e.g. a complete drag operation) with before/after snapshots."""

    def __init__(
        self,
        before: list[tuple[str, list[int | None]]],
        after: list[tuple[str, list[int | None]]],
        description: str = "Edit alignment",
    ) -> None:
        self.description = description
        self.before = before
        self.after = after

    def redo(self, project: ProjectState) -> None:
        project.alignment.restore_snapshot(self.after)

    def undo(self, project: ProjectState) -> None:
        project.alignment.restore_snapshot(self.before)


class SuperposeCommand(Command):
    """Apply a rigid 3D transformation to a mobile structure (and optional alignment snapshot)."""

    def __init__(
        self,
        mobile_id: str,
        old_transform: np.ndarray,
        new_transform: np.ndarray,
        description: str = "Superpose structure",
    ) -> None:
        self.description = description
        self.mobile_id = mobile_id
        self.old_transform = old_transform.copy()
        self.new_transform = new_transform.copy()

    def redo(self, project: ProjectState) -> None:
        st = project.structure_by_id(self.mobile_id)
        if st is not None:
            st.transform = self.new_transform.copy()
        project.dirty_structure_ids = {self.mobile_id}

    def undo(self, project: ProjectState) -> None:
        st = project.structure_by_id(self.mobile_id)
        if st is not None:
            st.transform = self.old_transform.copy()
        project.dirty_structure_ids = {self.mobile_id}


class BatchSuperposeCommand(Command):
    """Apply rigid 3D transformations to one or more mobile structures in one undoable step."""

    def __init__(
        self,
        transforms: list[tuple[str, np.ndarray, np.ndarray]],
        description: str = "Fit by selection",
    ) -> None:
        self.description = description
        self.transforms = [(sid, old_tf.copy(), new_tf.copy()) for sid, old_tf, new_tf in transforms]

    def redo(self, project: ProjectState) -> None:
        dirty: set[str] = set()
        for sid, _old_tf, new_tf in self.transforms:
            st = project.structure_by_id(sid)
            if st is not None:
                st.transform = new_tf.copy()
                dirty.add(sid)
        project.dirty_structure_ids = dirty

    def undo(self, project: ProjectState) -> None:
        dirty: set[str] = set()
        for sid, old_tf, _new_tf in self.transforms:
            st = project.structure_by_id(sid)
            if st is not None:
                st.transform = old_tf.copy()
                dirty.add(sid)
        project.dirty_structure_ids = dirty


class AddStructuresCommand(Command):
    """Add newly loaded structures (and optional alignment state) to the project."""

    def __init__(self, new_structures: list[ProteinStructure], description: str = "Load structure") -> None:
        self.description = description
        self.new_structures = list(new_structures)
        self._before_align: list[tuple[str, list[int | None]]] | None = None

    def redo(self, project: ProjectState) -> None:
        if self._before_align is None:
            self._before_align = project.alignment.to_snapshot()
        for st in self.new_structures:
            if project.structure_by_id(st.id) is None:
                project.structures.append(st)
                project.alignment.add_structure(st)

    def undo(self, project: ProjectState) -> None:
        ids = {st.id for st in self.new_structures}
        project.structures = [st for st in project.structures if st.id not in ids]
        if self._before_align is not None:
            project.alignment.restore_snapshot(self._before_align)
        project.selected_residues = {
            item for item in project.selected_residues if item[0] not in ids
        }


class RemoveStructureCommand(Command):
    """Remove a structure from the project."""

    def __init__(self, structure_id: str, description: str = "Remove structure") -> None:
        self.description = description
        self.structure_id = structure_id
        self._removed_struct: ProteinStructure | None = None
        self._removed_idx: int = -1
        self._before_align: list[tuple[str, list[int | None]]] | None = None
        self._before_tm_result: dict | None = None

    def redo(self, project: ProjectState) -> None:
        if self._removed_struct is None:
            for idx, st in enumerate(project.structures):
                if st.id == self.structure_id:
                    self._removed_struct = st
                    self._removed_idx = idx
                    break
            self._before_align = project.alignment.to_snapshot()
            self._before_tm_result = project.superpose.last_tm_result
        project.structures = [st for st in project.structures if st.id != self.structure_id]
        project.alignment.remove_structure(self.structure_id)
        project.selected_residues = {
            item for item in project.selected_residues if item[0] != self.structure_id
        }
        if self._before_tm_result is not None and self.structure_id in (
            self._before_tm_result.get("mobile_id"),
            self._before_tm_result.get("target_id"),
        ):
            project.superpose.last_tm_result = None

    def undo(self, project: ProjectState) -> None:
        if self._removed_struct is not None:
            idx = max(0, min(self._removed_idx, len(project.structures)))
            project.structures.insert(idx, self._removed_struct)
        if self._before_align is not None:
            project.alignment.restore_snapshot(self._before_align)
        if self._before_tm_result is not None:
            project.superpose.last_tm_result = self._before_tm_result


class ReorderStructuresCommand(Command):
    """Reorder a row in the alignment (and structures list)."""

    def __init__(self, from_idx: int, to_idx: int, description: str = "Reorder sequences") -> None:
        self.description = description
        self.from_idx = from_idx
        self.to_idx = to_idx

    def _move(self, project: ProjectState, src: int, dst: int) -> None:
        project.alignment.reorder_row(src, dst)
        # Keep project.structures order synchronized with alignment rows
        order = {r.structure_id: i for i, r in enumerate(project.alignment.rows)}
        project.structures.sort(key=lambda s: order.get(s.id, 999999))

    def redo(self, project: ProjectState) -> None:
        self._move(project, self.from_idx, self.to_idx)

    def undo(self, project: ProjectState) -> None:
        self._move(project, self.to_idx, self.from_idx)


class StructureVisibilityCommand(Command):
    """Toggle global visibility of an entire ProteinStructure."""

    def __init__(self, structure_id: str, visible: bool, description: str = "Toggle structure visibility") -> None:
        self.description = description
        self.structure_id = structure_id
        self.visible = visible
        self._old_visible: bool | None = None

    def redo(self, project: ProjectState) -> None:
        st = project.structure_by_id(self.structure_id)
        if st is not None:
            if self._old_visible is None:
                self._old_visible = st.visible
            st.visible = self.visible
        project.dirty_structure_ids = {self.structure_id}

    def undo(self, project: ProjectState) -> None:
        st = project.structure_by_id(self.structure_id)
        if st is not None and self._old_visible is not None:
            st.visible = self._old_visible
        project.dirty_structure_ids = {self.structure_id}


class BatchStructureVisibilityCommand(Command):
    """Set global visibility across multiple structures in a single undoable step."""

    def __init__(self, visibility_map: dict[str, bool], description: str = "Change structure visibility") -> None:
        self.description = description
        self.visibility_map = dict(visibility_map)
        self._old_visibility: dict[str, bool] = {}

    def redo(self, project: ProjectState) -> None:
        if not self._old_visibility:
            for sid in self.visibility_map:
                st = project.structure_by_id(sid)
                if st is not None:
                    self._old_visibility[sid] = st.visible
        for sid, vis in self.visibility_map.items():
            st = project.structure_by_id(sid)
            if st is not None:
                st.visible = vis
        project.dirty_structure_ids = None

    def undo(self, project: ProjectState) -> None:
        for sid, vis in self._old_visibility.items():
            st = project.structure_by_id(sid)
            if st is not None:
                st.visible = vis
        project.dirty_structure_ids = None


class DeleteResiduesCommand(Command):
    """Permanently delete selected residues (or whole structures if empty) from the project."""

    def __init__(self, targets: list[tuple[str, int]], description: str = "Delete selected residues") -> None:
        self.description = description
        self.targets = list(targets)
        self.deleted_residue_count: int = 0
        self.removed_structure_names: list[str] = []
        self._before_structures: list[ProteinStructure] | None = None
        self._before_align: list[tuple[str, list[int | None]]] | None = None
        self._before_selected: set[tuple[str, int]] | None = None
        self._before_active_id: str | None = None
        self._before_tm_result: dict | None = None

    def redo(self, project: ProjectState) -> None:
        from prometeus.core.io.structure_io import prune_structure_residues

        if self._before_structures is None:
            self._before_structures = list(project.structures)
            self._before_align = project.alignment.to_snapshot()
            self._before_selected = set(project.selected_residues)
            self._before_active_id = project.active_structure_id
            self._before_tm_result = project.superpose.last_tm_result
        else:
            project.alignment.restore_snapshot(self._before_align)

        by_struct: dict[str, set[int]] = {}
        for sid, r_idx in self.targets:
            by_struct.setdefault(sid, set()).add(r_idx)

        self.deleted_residue_count = 0
        self.removed_structure_names = []
        new_structures: list[ProteinStructure] = []

        for st in list(self._before_structures):
            del_set = by_struct.get(st.id)
            if not del_set:
                new_structures.append(st)
                continue

            valid_del = {r_idx for r_idx in del_set if 0 <= r_idx < len(st.residues)}
            self.deleted_residue_count += len(valid_del)
            pruned = prune_structure_residues(st, valid_del)
            if pruned is None:
                self.removed_structure_names.append(st.name)
                project.alignment.remove_structure(st.id)
                continue

            new_structures.append(pruned)
            # Remap protein residue alignment indices: deleted -> None (gap), surviving -> 0..new_M-1
            old_pos_to_new_pos: dict[int, int | None] = {}
            new_pos = 0
            for old_pos, old_r_idx in enumerate(st.protein_residue_indices):
                if old_r_idx in valid_del:
                    old_pos_to_new_pos[old_pos] = None
                else:
                    old_pos_to_new_pos[old_pos] = new_pos
                    new_pos += 1

            row_idx = project.alignment.row_index_by_id(st.id)
            if row_idx is not None:
                row = project.alignment.rows[row_idx]
                row.cells = [None if cell is None else old_pos_to_new_pos.get(cell, None) for cell in row.cells]

        project.structures = new_structures
        if self.removed_structure_names or self.deleted_residue_count > 0:
            project.alignment.trim_common_edges()
        project.selected_residues.clear()
        if project.superpose.struct1_id in by_struct or project.superpose.struct2_id in by_struct:
            project.superpose.reset()
        if project.superpose.last_tm_result is not None:
            tm_mob = project.superpose.last_tm_result.get("mobile_id")
            tm_tgt = project.superpose.last_tm_result.get("target_id")
            if tm_mob in by_struct or tm_tgt in by_struct:
                project.superpose.last_tm_result = None
        project.ensure_active_structure()
        project.dirty_structure_ids = None

    def undo(self, project: ProjectState) -> None:
        if self._before_structures is not None:
            project.structures = list(self._before_structures)
        if self._before_align is not None:
            project.alignment.restore_snapshot(self._before_align)
        if self._before_selected is not None:
            project.selected_residues = set(self._before_selected)
        if self._before_tm_result is not None:
            project.superpose.last_tm_result = self._before_tm_result
        project.active_structure_id = self._before_active_id
        project.ensure_active_structure()
        project.dirty_structure_ids = None


class RenameStructureCommand(Command):
    """Rename a structure object with Undo/Redo support."""

    def __init__(self, structure_id: str, new_name: str, description: str = "Rename structure") -> None:
        self.structure_id = structure_id
        self.new_name = new_name.strip()
        self.description = description
        self._old_name: str | None = None

    def redo(self, project: ProjectState) -> None:
        st = project.structure_by_id(self.structure_id)
        if st is None or not self.new_name:
            return
        if self._old_name is None:
            self._old_name = st.name
        st.name = self.new_name
        project.dirty_structure_ids = set()

    def undo(self, project: ProjectState) -> None:
        st = project.structure_by_id(self.structure_id)
        if st is None or self._old_name is None:
            return
        st.name = self._old_name
        project.dirty_structure_ids = set()


class RebuildSidechainsCommand(Command):
    """Rebuild missing heavy sidechain atoms on a protein structure (Undo/Redo supported)."""

    def __init__(self, structure_id: str, description: str = "Rebuild missing sidechains") -> None:
        self.structure_id = structure_id
        self.description = description
        self._old_struct: ProteinStructure | None = None
        self._new_struct: ProteinStructure | None = None
        self.rebuilt_residues_count: int = 0
        self.added_atoms_count: int = 0

    def redo(self, project: ProjectState) -> None:
        from prometeus.core.sidechain_rebuild import rebuild_missing_sidechains

        if self._old_struct is None:
            st = project.structure_by_id(self.structure_id)
            if st is None:
                return
            self._old_struct = st
            rebuilt, n_res, n_atoms = rebuild_missing_sidechains(st)
            self._new_struct = rebuilt
            self.rebuilt_residues_count = n_res
            self.added_atoms_count = n_atoms

        if self._new_struct is None or self.added_atoms_count == 0:
            return
        for i, s in enumerate(project.structures):
            if s.id == self.structure_id:
                project.structures[i] = self._new_struct
                break
        project.dirty_structure_ids = {self.structure_id}

    def undo(self, project: ProjectState) -> None:
        if self._old_struct is None or self.added_atoms_count == 0:
            return
        for i, s in enumerate(project.structures):
            if s.id == self.structure_id:
                project.structures[i] = self._old_struct
                break
        project.dirty_structure_ids = {self.structure_id}
