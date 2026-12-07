"""FASTA loading and affine-gap Smith-Waterman matching to attach full-length protein sequences."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re

import numpy as np

from prometeus.core.structure import ProteinStructure


@dataclass(frozen=True, slots=True)
class FullLengthMatchReport:
    """Summary of matching FASTA full-length sequences to loaded structures."""

    matched: list[tuple[str, str, int, float, float, tuple[int, int]]]
    unmatched_fasta: list[str]
    unmatched_structures: list[str]


def parse_fasta_file(path: str | Path) -> list[tuple[str, str]]:
    """Parse one or more FASTA entries into (header_text, uppercase_sequence)."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    records: list[tuple[str, str]] = []
    cur_header: str | None = None
    seq_chunks: list[str] = []

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_header is not None:
                seq = re.sub(r"[^A-Za-z*]", "", "".join(seq_chunks)).upper()
                if seq:
                    records.append((cur_header, seq))
            cur_header = line[1:].strip() or f"seq_{len(records) + 1}"
            seq_chunks = []
        elif cur_header is not None:
            seq_chunks.append(line)

    if cur_header is not None:
        seq = re.sub(r"[^A-Za-z*]", "", "".join(seq_chunks)).upper()
        if seq:
            records.append((cur_header, seq))

    return records


def smith_waterman_align(
    struct_seq: str,
    full_seq: str,
    *,
    match_score: float = 5.0,
    mismatch_score: float = -4.0,
    gap_open: float = -7.0,
    gap_extend: float = -0.5,
) -> tuple[float, list[int | None], float, float]:
    """Local Gotoh Smith-Waterman alignment mapping each `struct_seq` position to `full_seq` (0-based).

    Returns (score, mapping, identity, coverage).
    """
    n = len(struct_seq)
    m = len(full_seq)
    if n == 0 or m == 0:
        return (0.0, [None] * n, 0.0, 0.0)

    s_up = struct_seq.upper()
    f_up = full_seq.upper()

    # Exact contiguous fragment fast path
    exact_idx = f_up.find(s_up)
    if exact_idx >= 0:
        mapping: list[int | None] = list(range(exact_idx, exact_idx + n))
        return (float(n) * match_score, mapping, 1.0, 1.0)

    neg_inf = -1e15
    M = np.zeros((n + 1, m + 1), dtype=np.float64)
    Ix = np.full((n + 1, m + 1), neg_inf, dtype=np.float64)  # gap in full_seq (advance i)
    Iy = np.full((n + 1, m + 1), neg_inf, dtype=np.float64)  # gap in struct_seq (advance j)
    # Traceback state: 0=stop, 1=from M, 2=from Ix, 3=from Iy
    tr_M = np.zeros((n + 1, m + 1), dtype=np.int8)
    tr_Ix = np.zeros((n + 1, m + 1), dtype=np.int8)
    tr_Iy = np.zeros((n + 1, m + 1), dtype=np.int8)

    best_score = 0.0
    best_i = 0
    best_j = 0

    for i in range(1, n + 1):
        ch_i = s_up[i - 1]
        for j in range(1, m + 1):
            # Ix[i, j]: advancing i with gap in full_seq
            from_m_x = M[i - 1, j] + gap_open
            from_ix_x = Ix[i - 1, j] + gap_extend
            if from_m_x >= from_ix_x:
                Ix[i, j] = from_m_x
                tr_Ix[i, j] = 1
            else:
                Ix[i, j] = from_ix_x
                tr_Ix[i, j] = 2

            # Iy[i, j]: advancing j with gap in struct_seq (e.g., missing loop in PDB)
            from_m_y = M[i, j - 1] + gap_open
            from_iy_y = Iy[i, j - 1] + gap_extend
            if from_m_y >= from_iy_y:
                Iy[i, j] = from_m_y
                tr_Iy[i, j] = 1
            else:
                Iy[i, j] = from_iy_y
                tr_Iy[i, j] = 3

            sub = match_score if (ch_i == f_up[j - 1] or ch_i == "X") else mismatch_score
            c_m = M[i - 1, j - 1] + sub
            c_x = Ix[i - 1, j - 1] + sub
            c_y = Iy[i - 1, j - 1] + sub

            val = 0.0
            src = 0
            if c_m > val:
                val = c_m
                src = 1
            if c_x > val:
                val = c_x
                src = 2
            if c_y > val:
                val = c_y
                src = 3
            M[i, j] = val
            tr_M[i, j] = src
            if val > best_score:
                best_score = val
                best_i = i
                best_j = j

    mapping = [None] * n
    if best_score <= 0.0:
        return (0.0, mapping, 0.0, 0.0)

    i, j = best_i, best_j
    state = 1  # Always ends on M
    exact_matches = 0
    aligned_count = 0

    while i > 0 and j > 0 and state != 0:
        if state == 1:
            prev = int(tr_M[i, j])
            if prev == 0:
                break
            mapping[i - 1] = j - 1
            aligned_count += 1
            if s_up[i - 1] == f_up[j - 1]:
                exact_matches += 1
            i -= 1
            j -= 1
            state = prev
        elif state == 2:
            prev = int(tr_Ix[i, j])
            i -= 1
            state = prev
        else:  # state == 3
            prev = int(tr_Iy[i, j])
            j -= 1
            state = prev

    identity = exact_matches / max(1, aligned_count)
    coverage = aligned_count / max(1, n)
    return (float(best_score), mapping, identity, coverage)


def match_full_length_sequences(
    structures: list[ProteinStructure],
    fasta_records: list[tuple[str, str]],
    *,
    min_identity: float = 0.70,
    min_coverage: float = 0.65,
) -> FullLengthMatchReport:
    """Match FASTA records to structures via Smith-Waterman and attach full-length mappings."""
    candidates: list[tuple[float, int, int, list[int | None], float, float]] = []

    for s_idx, st in enumerate(structures):
        s_seq = st.protein_sequence()
        if not s_seq:
            continue
        for f_idx, (_hdr, f_seq) in enumerate(fasta_records):
            score, mapping, ident, cov = smith_waterman_align(s_seq, f_seq)
            if ident >= min_identity and cov >= min_coverage and score > 0.0:
                candidates.append((score, s_idx, f_idx, mapping, ident, cov))

    # Highest score greedy 1-to-1 matching
    candidates.sort(key=lambda item: (item[0], item[4], item[5]), reverse=True)
    used_structs: set[int] = set()
    used_fastas: set[int] = set()
    matched_report: list[tuple[str, str, int, float, float, tuple[int, int]]] = []

    for _score, s_idx, f_idx, mapping, ident, cov in candidates:
        if s_idx in used_structs or f_idx in used_fastas:
            continue
        used_structs.add(s_idx)
        used_fastas.add(f_idx)
        st = structures[s_idx]
        hdr, f_seq = fasta_records[f_idx]
        st.full_length_sequence = f_seq
        st.full_length_header = hdr
        st.full_length_map = mapping

        mapped_vals = [v for v in mapping if v is not None]
        span = (min(mapped_vals) + 1, max(mapped_vals) + 1) if mapped_vals else (0, 0)
        matched_report.append((st.name, hdr.split()[0], len(f_seq), ident, cov, span))

    unmatched_fasta = [fasta_records[i][0] for i in range(len(fasta_records)) if i not in used_fastas]
    unmatched_structs = [structures[i].name for i in range(len(structures)) if i not in used_structs]
    return FullLengthMatchReport(
        matched=matched_report,
        unmatched_fasta=unmatched_fasta,
        unmatched_structures=unmatched_structs,
    )
