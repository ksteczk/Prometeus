"""Multiple sequence alignment model with Insight II-style interactive gap editing."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable

from prometeus.core.structure import ProteinStructure


@dataclass
class AlignmentRow:
    """One sequence row in the alignment, storing 0-based protein residue indices or None (gap)."""

    structure_id: str
    cells: list[int | None] = field(default_factory=list)

    def clone(self) -> AlignmentRow:
        return AlignmentRow(self.structure_id, list(self.cells))

    def residue_count(self) -> int:
        return sum(1 for c in self.cells if c is not None)


class AlignmentModel:
    """Column-synchronized multiple sequence alignment coupled 1:1 to ProteinStructure residues."""

    def __init__(self, rows: list[AlignmentRow] | None = None, figure_mask: list[bool] | None = None) -> None:
        self.rows: list[AlignmentRow] = rows if rows is not None else []
        self.figure_mask: list[bool] = list(figure_mask) if figure_mask is not None else []
        self._normalize_lengths()

    @property
    def num_cols(self) -> int:
        if not self.rows:
            return 0
        return max(len(r.cells) for r in self.rows)

    def _normalize_lengths(self) -> None:
        width = self.num_cols
        for row in self.rows:
            if len(row.cells) < width:
                row.cells.extend([None] * (width - len(row.cells)))
        if len(self.figure_mask) < width:
            self.figure_mask.extend([False] * (width - len(self.figure_mask)))
        elif len(self.figure_mask) > width:
            del self.figure_mask[width:]

    def set_figure_columns(self, cols: Iterable[int], value: bool) -> None:
        self._normalize_lengths()
        n = len(self.figure_mask)
        for c in cols:
            if 0 <= c < n:
                self.figure_mask[c] = bool(value)

    def clear_figure_mask(self) -> None:
        self.figure_mask = [False] * self.num_cols

    def figure_blocks(self) -> list[tuple[int, int]]:
        """Return contiguous half-open [start, end) column intervals marked for figure export."""
        self._normalize_lengths()
        blocks: list[tuple[int, int]] = []
        n = len(self.figure_mask)
        i = 0
        while i < n:
            if not self.figure_mask[i]:
                i += 1
                continue
            j = i + 1
            while j < n and self.figure_mask[j]:
                j += 1
            blocks.append((i, j))
            i = j
        return blocks

    def row_index_by_id(self, structure_id: str) -> int | None:
        for idx, r in enumerate(self.rows):
            if r.structure_id == structure_id:
                return idx
        return None

    def add_structure(self, struct: ProteinStructure) -> None:
        if self.row_index_by_id(struct.id) is not None:
            return
        cells: list[int | None] = list(range(len(struct.protein_residue_indices)))
        self.rows.append(AlignmentRow(struct.id, cells))
        self._normalize_lengths()

    def remove_structure(self, structure_id: str) -> None:
        self.rows = [r for r in self.rows if r.structure_id != structure_id]
        self.trim_common_edges()

    def reorder_row(self, from_idx: int, to_idx: int) -> None:
        if from_idx == to_idx or not (0 <= from_idx < len(self.rows)) or not (0 <= to_idx < len(self.rows)):
            return
        row = self.rows.pop(from_idx)
        self.rows.insert(to_idx, row)

    def to_snapshot(self) -> list[tuple[str, list[int | None]]]:
        return [(r.structure_id, list(r.cells)) for r in self.rows]

    def restore_snapshot(self, snap: list[tuple[str, list[int | None]]]) -> None:
        self.rows = [AlignmentRow(sid, list(cells)) for sid, cells in snap]
        self._normalize_lengths()

    def trim_common_edges(self) -> None:
        """Remove leading and trailing columns that are gaps across ALL rows."""
        self._normalize_lengths()
        if not self.rows or self.num_cols == 0:
            return
        n_cols = self.num_cols
        first_non_gap = 0
        while first_non_gap < n_cols and all(r.cells[first_non_gap] is None for r in self.rows):
            first_non_gap += 1
        if first_non_gap == n_cols:
            # All columns are gaps (e.g. empty sequences)
            for r in self.rows:
                r.cells.clear()
            self.figure_mask.clear()
            return
        last_non_gap = n_cols - 1
        while last_non_gap > first_non_gap and all(r.cells[last_non_gap] is None for r in self.rows):
            last_non_gap -= 1
        if first_non_gap > 0 or last_non_gap < n_cols - 1:
            for r in self.rows:
                r.cells = r.cells[first_non_gap : last_non_gap + 1]
            self.figure_mask = self.figure_mask[first_non_gap : last_non_gap + 1]

    # ------------------------------------------------------------------
    # Insight II mouse drag operations
    # ------------------------------------------------------------------

    def shift_suffix_right(self, row_idx: int, col: int, delta: int) -> int:
        """RMB drag right on residue at `col`: shift `col..end` right by `delta` gaps."""
        if delta <= 0 or not (0 <= row_idx < len(self.rows)):
            return 0
        row = self.rows[row_idx]
        col = max(0, min(col, len(row.cells)))
        row.cells[col:col] = [None] * delta
        self._normalize_lengths()
        return delta

    def pull_suffix_left(self, row_idx: int, col: int, delta: int) -> int:
        """RMB drag left on residue at `col`: shrink contiguous gaps immediately left of `col`."""
        if delta <= 0 or not (0 <= row_idx < len(self.rows)):
            return 0
        row = self.rows[row_idx]
        col = max(0, min(col, len(row.cells)))
        # Count contiguous gaps immediately before `col`
        gap_count = 0
        k = col - 1
        while k >= 0 and row.cells[k] is None and gap_count < delta:
            gap_count += 1
            k -= 1
        if gap_count == 0:
            return 0
        del row.cells[col - gap_count : col]
        row.cells.extend([None] * gap_count)
        self._normalize_lengths()
        return gap_count

    def shift_prefix_left(self, row_idx: int, col: int, delta: int) -> int:
        """LMB drag left on residue at `col`: symmetric to RMB drag right.

        Moves `0..col` left by `delta` relative to all other rows while keeping `col+1..end`
        aligned with the other rows.
        """
        if delta <= 0 or not (0 <= row_idx < len(self.rows)):
            return 0
        row = self.rows[row_idx]
        if col < 0 or col >= len(row.cells):
            return 0

        leading_gaps = 0
        while leading_gaps < len(row.cells) and row.cells[leading_gaps] is None:
            leading_gaps += 1

        consume = min(delta, leading_gaps)
        rem = delta - consume

        # Insert `delta` gaps immediately after `col` (before deleting leading gaps)
        row.cells[col + 1 : col + 1] = [None] * delta
        if consume > 0:
            del row.cells[:consume]
        if rem > 0:
            for idx, other in enumerate(self.rows):
                if idx != row_idx:
                    other.cells[0:0] = [None] * rem
        self._normalize_lengths()
        return delta

    def pull_prefix_right(self, row_idx: int, col: int, delta: int) -> int:
        """LMB drag right on residue at `col`: shrink contiguous gaps immediately right of `col`."""
        if delta <= 0 or not (0 <= row_idx < len(self.rows)):
            return 0
        row = self.rows[row_idx]
        if col < 0 or col >= len(row.cells):
            return 0

        gap_count = 0
        k = col + 1
        while k < len(row.cells) and row.cells[k] is None and gap_count < delta:
            gap_count += 1
            k += 1
        if gap_count == 0:
            return 0

        del row.cells[col + 1 : col + 1 + gap_count]
        row.cells[0:0] = [None] * gap_count
        self._normalize_lengths()
        return gap_count

    def shift_whole_row(self, row_idx: int, delta: int) -> int:
        """MMB drag on residue: shift the entire sequence left (<0) or right (>0)."""
        if delta == 0 or not (0 <= row_idx < len(self.rows)):
            return 0
        row = self.rows[row_idx]
        if delta > 0:
            row.cells[0:0] = [None] * delta
            self._normalize_lengths()
            return delta

        steps = -delta
        leading_gaps = 0
        while leading_gaps < len(row.cells) and row.cells[leading_gaps] is None:
            leading_gaps += 1
        consume = min(steps, leading_gaps)
        rem = steps - consume
        if consume > 0:
            del row.cells[:consume]
        if rem > 0:
            for idx, other in enumerate(self.rows):
                if idx != row_idx:
                    other.cells[0:0] = [None] * rem
        self._normalize_lengths()
        return -steps

    def shift_gap_block(self, row_idx: int, gap_col: int, delta: int) -> int:
        """MMB drag on a contiguous gap block `'-'`: slide the entire gap block left or right."""
        if delta == 0 or not (0 <= row_idx < len(self.rows)):
            return 0
        row = self.rows[row_idx]
        n = len(row.cells)
        if gap_col < 0 or gap_col >= n or row.cells[gap_col] is not None:
            return 0

        g_start = gap_col
        while g_start > 0 and row.cells[g_start - 1] is None:
            g_start -= 1
        g_end = gap_col + 1
        while g_end < n and row.cells[g_end] is None:
            g_end += 1
        g_len = g_end - g_start

        if delta > 0:
            avail = min(delta, n - g_end)
            if avail <= 0:
                return 0
            moved = row.cells[g_end : g_end + avail]
            row.cells[g_start : g_end + avail] = moved + [None] * g_len
            self._normalize_lengths()
            return avail

        steps = -delta
        avail = min(steps, g_start)
        if avail <= 0:
            return 0
        moved = row.cells[g_start - avail : g_start]
        row.cells[g_start - avail : g_end] = [None] * g_len + moved
        self._normalize_lengths()
        return -avail

    # ------------------------------------------------------------------
    # Applying pairwise TM-align correspondence & FASTA export
    # ------------------------------------------------------------------

    def apply_pairwise_alignment(
        self,
        mobile_id: str,
        target_id: str,
        aligned_mobile_cells: list[int | None],
        aligned_target_cells: list[int | None],
    ) -> None:
        """Update `mobile_id` alignment to match TM-align pairing with `target_id`.

        Existing columns of `target_id` (and all other rows) are preserved; wherever
        TM-align inserts gaps inside `target_id`, matching gap columns are inserted into
        all non-mobile rows so other aligned sequences stay synchronized.
        """
        m_idx = self.row_index_by_id(mobile_id)
        t_idx = self.row_index_by_id(target_id)
        if m_idx is None or t_idx is None or m_idx == t_idx:
            return
        if len(aligned_mobile_cells) != len(aligned_target_cells):
            raise ValueError("Aligned mobile and target cell lists must have equal length.")

        self._normalize_lengths()
        t_row = self.rows[t_idx].cells

        # Map target prot_pos -> current column index in alignment
        target_pos_to_col: dict[int, int] = {}
        for c_idx, val in enumerate(t_row):
            if val is not None:
                target_pos_to_col[val] = c_idx

        # Track gaps to insert before each original column (including end = len(t_row))
        # and which mobile cell sits in those new gaps or existing columns.
        extra_cols_before: dict[int, list[int | None]] = {}
        mobile_at_orig_col: dict[int, int | None] = {}

        next_min_orig_col = 0
        for m_val, t_val in zip(aligned_mobile_cells, aligned_target_cells):
            if t_val is not None and t_val in target_pos_to_col:
                orig_col = target_pos_to_col[t_val]
                mobile_at_orig_col[orig_col] = m_val
                next_min_orig_col = orig_col + 1
            else:
                # Gap in target: allocate a new gap column just before next_min_orig_col
                extra_cols_before.setdefault(next_min_orig_col, []).append(m_val)

        # Build updated rows column-by-column
        orig_len = len(t_row)
        new_rows: list[list[int | None]] = [[] for _ in self.rows]
        new_mask: list[bool] = []
        old_mask = self.figure_mask

        for orig_col in range(orig_len + 1):
            for m_val in extra_cols_before.get(orig_col, ()):
                new_mask.append(False)
                for r_i in range(len(self.rows)):
                    if r_i == m_idx:
                        new_rows[r_i].append(m_val)
                    else:
                        new_rows[r_i].append(None)
            if orig_col < orig_len:
                new_mask.append(old_mask[orig_col] if orig_col < len(old_mask) else False)
                for r_i, old_row in enumerate(self.rows):
                    if r_i == m_idx:
                        new_rows[r_i].append(mobile_at_orig_col.get(orig_col, None))
                    else:
                        new_rows[r_i].append(old_row.cells[orig_col])

        for r_i, row in enumerate(self.rows):
            row.cells = new_rows[r_i]
        self.figure_mask = new_mask
        self.trim_common_edges()

    def residue_column(self, structure_id: str, prot_pos: int) -> int | None:
        r_idx = self.row_index_by_id(structure_id)
        if r_idx is None:
            return None
        try:
            return self.rows[r_idx].cells.index(prot_pos)
        except ValueError:
            return None

    def row_string(self, row_idx: int, struct: ProteinStructure) -> str:
        row = self.rows[row_idx]
        chars = []
        for cell in row.cells:
            if cell is None:
                chars.append("-")
            else:
                res_idx = struct.protein_residue_indices[cell]
                chars.append(struct.residues[res_idx].one_letter)
        return "".join(chars)

    def export_fasta(
        self,
        structures_by_id: dict[str, ProteinStructure],
        *,
        line_width: int = 80,
    ) -> str:
        """Export current alignment as FASTA string."""
        self._normalize_lengths()
        lines: list[str] = []
        for idx, row in enumerate(self.rows):
            struct = structures_by_id.get(row.structure_id)
            if struct is None:
                continue
            seq = self.row_string(idx, struct)
            lines.append(f">{struct.name}")
            if line_width > 0:
                for start in range(0, max(1, len(seq)), line_width):
                    lines.append(seq[start : start + line_width])
            else:
                lines.append(seq)
        return "\n".join(lines) + ("\n" if lines else "")

    def validate_invariants(self, structures_by_id: dict[str, ProteinStructure]) -> None:
        """Verify equal column widths and strictly monotonic residue indices 0..N-1 per row."""
        if not self.rows:
            return
        expected_len = len(self.rows[0].cells)
        for row in self.rows:
            if len(row.cells) != expected_len:
                raise AssertionError(f"Row {row.structure_id} length {len(row.cells)} != {expected_len}")
            struct = structures_by_id[row.structure_id]
            expected_indices = list(range(len(struct.protein_residue_indices)))
            actual_indices = [c for c in row.cells if c is not None]
            if actual_indices != expected_indices:
                raise AssertionError(
                    f"Row {row.structure_id} residue order mismatch: {actual_indices[:10]} != {expected_indices[:10]}"
                )
