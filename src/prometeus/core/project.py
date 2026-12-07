"""Central ProjectState holding structures, alignment, preferences, selection, and undo history."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import Enum, auto
from typing import Any, Callable

import numpy as np

from prometeus.core.alignment import AlignmentModel
from prometeus.core.commands import Command, UndoStack
from prometeus.core.constants import QUICK_COLORS_1_TO_9, RGB
from prometeus.core.structure import ProteinStructure


class InteractionMode(Enum):
    NAVIGATE = auto()
    COLOR = auto()
    DISPLAY = auto()
    HIDE = auto()
    SUPERPOSE = auto()
    MARK = auto()
    FIGURE = auto()


@dataclass
class Preferences:
    """User-configurable application settings."""

    auto_superpose_on_load: bool = False
    default_display: str = "ca_trace"  # "ca_trace" | "backbone" | "full"
    lasso_visibility_threshold: float = 0.20
    always_show_chain_dialog: bool = False
    sequence_wrap: bool = True
    sequence_font_size: int = 12
    sequence_color_mode: str = "text"  # "text" | "block"
    autosave_enabled: bool = True
    autosave_interval_minutes: int = 5
    color_scheme: str = "user"  # "user" | "secondary_structure"
    ss_helix_color: RGB = (235, 64, 52)
    ss_strand_color: RGB = (245, 215, 50)
    ss_coil_color: RGB = (210, 215, 222)
    line_width: float = 2.0
    orthographic: bool = True
    antialiasing: bool = True

    def ss_color_for(self, sec_struct: str) -> RGB:
        if sec_struct == "H":
            return self.ss_helix_color
        if sec_struct == "E":
            return self.ss_strand_color
        return self.ss_coil_color

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> Preferences:
        valid = {k: v for k, v in data.items() if k in cls.__dataclass_fields__}
        for key in ("ss_helix_color", "ss_strand_color", "ss_coil_color"):
            if key in valid and isinstance(valid[key], (list, tuple)) and len(valid[key]) == 3:
                valid[key] = (int(valid[key][0]), int(valid[key][1]), int(valid[key][2]))
        return cls(**valid)


@dataclass
class SuperpositionSession:
    """Transient state while the user is in 's' (Superpose) mode."""

    struct1_id: str | None = None       # Green temporary highlight
    struct2_id: str | None = None       # Orange temporary highlight
    pairs: list[tuple[int, int]] = field(default_factory=list)  # (atom_idx_struct1, atom_idx_struct2)
    pending_first_atom: tuple[str, int] | None = None  # (struct_id, atom_idx) waiting for second click
    awaiting_auto_click: bool = False   # True after pressing 'a' in 's' mode
    last_tm_result: dict[str, Any] | None = None  # Holds latest TM-align alignment offer

    def reset(self) -> None:
        self.struct1_id = None
        self.struct2_id = None
        self.pairs.clear()
        self.pending_first_atom = None
        self.awaiting_auto_click = False


class ProjectState:
    """Central UI-independent model for a Prometeus session."""

    def __init__(self) -> None:
        self.structures: list[ProteinStructure] = []
        self.alignment: AlignmentModel = AlignmentModel()
        self.undo_stack: UndoStack = UndoStack(max_depth=200)
        self.selected_residues: set[tuple[str, int]] = set()
        self.active_structure_id: str | None = None
        self.preferences: Preferences = Preferences()
        self.mode: InteractionMode = InteractionMode.NAVIGATE
        self.active_color: RGB | None = QUICK_COLORS_1_TO_9[0]  # None = element reset
        self.active_display_aspect: str = "sidechain"  # "sidechain" | "backbone" | "full" | "ca" | "ligand"
        self.superpose: SuperpositionSession = SuperpositionSession()
        self.camera_state: dict[str, Any] = {}
        self.dirty_structure_ids: set[str] | None = None
        self._listeners: list[Callable[[str], None]] = []

    def add_listener(self, fn: Callable[[str], None]) -> None:
        if fn not in self._listeners:
            self._listeners.append(fn)

    def notify(self, topic: str = "all") -> None:
        for fn in list(self._listeners):
            fn(topic)

    def structure_by_id(self, structure_id: str) -> ProteinStructure | None:
        for st in self.structures:
            if st.id == structure_id:
                return st
        return None

    def execute(self, cmd: Command, topic: str = "all") -> None:
        self.undo_stack.push_and_execute(cmd, self)
        self.ensure_active_structure()
        self.notify(topic)

    def undo(self) -> Command | None:
        cmd = self.undo_stack.undo(self)
        if cmd is not None:
            self.ensure_active_structure()
            self.notify("all")
        return cmd

    def redo(self) -> Command | None:
        cmd = self.undo_stack.redo(self)
        if cmd is not None:
            self.ensure_active_structure()
            self.notify("all")
        return cmd

    def ensure_active_structure(self) -> None:
        if self.active_structure_id and self.structure_by_id(self.active_structure_id) is not None:
            return
        self.active_structure_id = self.structures[0].id if self.structures else None

    def is_structure_rendered(self, st: ProteinStructure) -> bool:
        """Return whether a structure should be displayed/picked right now.

        Once both structures (Green & Orange) are picked in SUPERPOSE mode,
        temporarily isolate only those two structures for a clean alignment view.
        """
        if (
            self.mode == InteractionMode.SUPERPOSE
            and self.superpose.struct1_id is not None
            and self.superpose.struct2_id is not None
        ):
            return st.id in (self.superpose.struct1_id, self.superpose.struct2_id)
        return st.visible

    def center_of_visible_structures(self) -> np.ndarray:
        pts: list[np.ndarray] = []
        for st in self.structures:
            if not self.is_structure_rendered(st):
                continue
            w = st.world_coords()
            if len(w) > 0:
                pts.append(w)
        if not pts:
            return np.zeros(3, dtype=np.float64)
        all_pts = np.vstack(pts)
        return all_pts.mean(axis=0)
