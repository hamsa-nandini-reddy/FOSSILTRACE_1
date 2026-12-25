"""Pure-Python pairwise alignment (Smith-Waterman, affine gaps, BLOSUM62).

FOSSILTRACE uses its own implementation so the core pipeline does not depend on
compiled Biopython extensions. If the Biopython PairwiseAligner is importable it can be
selected with the environment variable FOSSILTRACE_USE_BIOPYTHON=1, but the tested
default and the reported algorithm is ``fossiltrace_sw_affine``.
"""
from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path
from typing import Any

RESOURCES = Path(__file__).resolve().parent / "resources"
BLOSUM62_PATH = RESOURCES / "BLOSUM62.txt"
ALGORITHM_NAME = "fossiltrace_sw_affine"
SOFTWARE_VERSION = "1.1.0"

_AA_STD = "ARNDCQEGHILKMFPSTWYVBZX*"


@lru_cache(maxsize=4)
def load_matrix(name: str = "BLOSUM62") -> dict[str, Any]:
    """Load a substitution matrix shipped as package resource."""
    path = BLOSUM62_PATH if name == "BLOSUM62" else RESOURCES / f"{name}.txt"
    lines = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            lines.append(line)
    header = lines[0].split()
    matrix: dict[str, dict[str, int]] = {}
    for line in lines[1:]:
        parts = line.split()
        row = parts[0]
        matrix[row] = {header[i]: int(parts[i + 1]) for i in range(len(header))}
    return {"matrix": matrix, "alphabet": header, "name": name}


@lru_cache(maxsize=4)
def load_matrix_flat(name: str = "BLOSUM62") -> tuple[list[list[int]], dict[str, int], int]:
    """Return a 2D list matrix, residue index map and gap score."""
    data = load_matrix(name)
    alpha = data["alphabet"]
    index = {a: i for i, a in enumerate(alpha)}
    flat = [[data["matrix"][r][c] for c in alpha] for r in alpha]
    gap = data["matrix"]["A"]["*"]  # BLOSUM62 gap penalty is -4 in half-bits; used only for display
    return flat, index, gap


def _codes(seq: str, index: dict[str, int]) -> list[int]:
    xi = index["X"]
    return [index.get(ch, xi) for ch in seq]


def local_align(
    query: str,
    ref: str,
    gap_open: int = 11,
    gap_extend: int = 1,
    traceback: bool = True,
    matrix_name: str = "BLOSUM62",
) -> dict[str, Any]:
    """Smith-Waterman local alignment with affine gaps.

    Scores are integer BLOSUM62 half-bit scores with gap_open=11, gap_extend=1.
    Coordinates are 0-based half-open on query and ref.
    """
    q = query.upper().replace("*", "X")
    r = ref.upper().replace("*", "X")
    n, m = len(q), len(r)
    if n == 0 or m == 0:
        return _empty_result()
    flat, index, _ = load_matrix_flat(matrix_name)
    qc = _codes(q, index)
    rc = _codes(r, index)
    # Ensure scoring rows are plain lists for speed
    prevH = [0] * (m + 1)
    prevF = [0] * (m + 1)
    best = 0
    best_i = 0
    best_j = 0
    go, ge = gap_open, gap_extend
    if traceback:
        pM = [bytearray(m) for _ in range(n)]
        pE = [bytearray(m) for _ in range(n)]
        pF = [bytearray(m) for _ in range(n)]
    for i in range(1, n + 1):
        srow = flat[qc[i - 1]]
        curH = [0] * (m + 1)
        curF = [0] * (m + 1)
        e = 0
        if traceback:
            rowM = pM[i - 1]
            rowE = pE[i - 1]
            rowF = pF[i - 1]
        for j in range(1, m + 1):
            # E: gap in query (consume ref), horizontal
            e_open = curH[j - 1] - go
            e_ext = e - ge
            if e_open >= e_ext:
                e = e_open
                e_src = 1
            else:
                e = e_ext
                e_src = 2
            # F: gap in ref (consume query), vertical
            f_open = prevH[j] - go
            f_ext = prevF[j] - ge
            if f_open >= f_ext:
                f = f_open
                f_src = 1
            else:
                f = f_ext
                f_src = 2
            curF[j] = f
            diag = prevH[j - 1] + srow[rc[j - 1]]
            h = diag
            direction = 1
            if e > h:
                h = e
                direction = 2
            if f > h:
                h = f
                direction = 3
            if h <= 0:
                h = 0
                direction = 0
            curH[j] = h
            if traceback:
                rowM[j - 1] = direction
                rowE[j - 1] = e_src
                rowF[j - 1] = f_src
            if h > best:
                best = h
                best_i = i
                best_j = j
        prevH = curH
        prevF = curF
    result = {
        "score": int(best),
        "algorithm": ALGORITHM_NAME,
        "software_version": SOFTWARE_VERSION,
        "matrix": matrix_name,
        "gap_open": gap_open,
        "gap_extend": gap_extend,
        "aligned_query": "",
        "aligned_ref": "",
        "q_start": 0,
        "q_end": 0,
        "r_start": 0,
        "r_end": 0,
        "alignment_length": 0,
        "identities": 0,
        "positives": 0,
        "gaps": 0,
        "pct_identity": 0.0,
        "pct_similarity": 0.0,
        "query_coverage": 0.0,
        "ref_coverage": 0.0,
    }
    if not traceback or best <= 0:
        return result
    aq: list[str] = []
    ar: list[str] = []
    i, j = best_i, best_j
    state = "H"
    guard = 0
    while i > 0 and j > 0 and guard < 4 * (n + m):
        guard += 1
        if state == "H":
            d = pM[i - 1][j - 1]
            if d == 0:
                break
            if d == 1:
                aq.append(q[i - 1])
                ar.append(r[j - 1])
                i -= 1
                j -= 1
            elif d == 2:
                state = "E"
            else:
                state = "F"
        elif state == "E":
            src = pE[i - 1][j - 1]
            aq.append("-")
            ar.append(r[j - 1])
            j -= 1
            if src == 1:
                state = "H"
        else:  # F
            src = pF[i - 1][j - 1]
            aq.append(q[i - 1])
            ar.append("-")
            i -= 1
            if src == 1:
                state = "H"
    aq.reverse()
    ar.reverse()
    aln_q = "".join(aq)
    aln_r = "".join(ar)
    aln_len = len(aln_q)
    ident = sum(1 for a, b in zip(aln_q, aln_r) if a == b and a != "-")
    pos = 0
    for a, b in zip(aln_q, aln_r):
        if a == "-" or b == "-":
            continue
        if a == b or flat[index.get(a, index["X"])][index.get(b, index["X"])] > 0:
            pos += 1
    gaps = sum(1 for a, b in zip(aln_q, aln_r) if a == "-" or b == "-")
    q_aligned_res = sum(1 for a in aln_q if a != "-")
    r_aligned_res = sum(1 for b in aln_r if b != "-")
    result.update(
        {
            "aligned_query": aln_q,
            "aligned_ref": aln_r,
            "q_start": int(i),
            "q_end": int(best_i),
            "r_start": int(j),
            "r_end": int(best_j),
            "alignment_length": aln_len,
            "identities": int(ident),
            "positives": int(pos),
            "gaps": int(gaps),
            "pct_identity": (100.0 * ident / aln_len) if aln_len else 0.0,
            "pct_similarity": (100.0 * pos / aln_len) if aln_len else 0.0,
            "query_coverage": q_aligned_res / n,
            "ref_coverage": r_aligned_res / m,
        }
    )
    return result


def _empty_result() -> dict[str, Any]:
    return {
        "score": 0,
        "algorithm": ALGORITHM_NAME,
        "software_version": SOFTWARE_VERSION,
        "matrix": "BLOSUM62",
        "gap_open": 11,
        "gap_extend": 1,
        "aligned_query": "",
        "aligned_ref": "",
        "q_start": 0,
        "q_end": 0,
        "r_start": 0,
        "r_end": 0,
        "alignment_length": 0,
        "identities": 0,
        "positives": 0,
        "gaps": 0,
        "pct_identity": 0.0,
        "pct_similarity": 0.0,
        "query_coverage": 0.0,
        "ref_coverage": 0.0,
    }


def format_alignment(aln_q: str, aln_r: str, width: int = 60) -> str:
    lines = []
    for i in range(0, len(aln_q), width):
        q = aln_q[i : i + width]
        r = aln_r[i : i + width]
        mid = "".join("|" if a == b and a != "-" else ("+" if a != "-" and b != "-" else " ") for a, b in zip(q, r))
        lines.extend([q, mid, r, ""])
    return "\n".join(lines)
