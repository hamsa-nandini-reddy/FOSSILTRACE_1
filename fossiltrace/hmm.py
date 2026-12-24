"""Profile-HMM engine for FOSSILTRACE.

Two back ends are supported:

1. ``ftpv`` (default, pure NumPy): parses Pfam HMMER3 text profiles and scores a
   sequence with a local, free-start/free-end Viterbi algorithm on profile log-odds.
   Scores are in bits (raw log-odds / ln 2). This is FOSSILTRACE's own engine, NOT
   HMMER: significance is obtained from empirical composition-preserving null
   distributions (see statistics.py), not from HMMER E-values.
2. ``pyhmmer`` (optional): if the ``pyhmmer`` package can be imported, profiles can be
   searched with HMMER3 through PyHMMER. If the import fails (for example because a
   local security policy blocks compiled extensions), the ftpv engine is used and the
   reason is recorded.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
AA_INDEX = {a: i for i, a in enumerate(AMINO_ACIDS)}
# HMMER3 default amino-acid null model (background) frequencies.
BACKGROUND = {
    "A": 0.0787945, "C": 0.0151600, "D": 0.0535222, "E": 0.0668298, "F": 0.0397062,
    "G": 0.0695071, "H": 0.0229198, "I": 0.0590092, "L": 0.0963728, "K": 0.0594422,
    "M": 0.0237718, "N": 0.0414386, "P": 0.0482904, "Q": 0.0395639, "R": 0.0540978,
    "S": 0.0683364, "T": 0.0540687, "V": 0.0673417, "W": 0.0114135, "Y": 0.0304133,
}
BG_VEC = np.array([BACKGROUND[a] for a in AMINO_ACIDS], dtype=np.float64)
BG_LOG = np.log(BG_VEC)
NEG = -1.0e9


@dataclass
class ProfileModel:
    name: str
    accession: str
    description: str
    length: int
    alphabet: str
    match_emit: np.ndarray  # (M, 20) log-odds
    insert_emit: np.ndarray  # (M, 20) log-odds
    mm: np.ndarray
    mi: np.ndarray
    md: np.ndarray
    im: np.ndarray
    ii: np.ndarray
    dm: np.ndarray
    dd: np.ndarray
    ga: float | None = None
    tc: float | None = None
    nc: float | None = None
    nseq: int | None = None
    effn: float | None = None
    consensus: str = ""
    source_file: str = ""
    raw_header: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self._cum_dd = np.concatenate(([0.0], np.cumsum(self.dd)))


def _neglog(value: str) -> float:
    if value == "*":
        return math.inf
    return float(value)


def _to_logp(value: str) -> float:
    v = _neglog(value)
    if math.isinf(v):
        return NEG
    return -v


def parse_hmm(text: str, source_file: str = "") -> ProfileModel:
    """Parse a single HMMER3 text HMM (Pfam format)."""
    lines = text.splitlines()
    header: dict[str, str] = {}
    idx = 0
    while idx < len(lines):
        line = lines[idx].strip()
        if line.startswith("HMM "):
            break
        if line and not line.startswith("#"):
            parts = line.split(None, 1)
            if len(parts) == 2:
                header[parts[0]] = parts[1].strip()
        idx += 1
    else:
        raise ValueError("No HMM section found")
    if "LENG" not in header:
        raise ValueError("HMM header has no LENG")
    M = int(header["LENG"].split()[0])
    alphabet = header.get("ALPH", "amino")
    if alphabet != "amino":
        raise ValueError(f"Unsupported alphabet: {alphabet}")
    idx += 2  # skip 'HMM ...' line and column header line
    while idx < len(lines) and not lines[idx].strip():
        idx += 1
    if idx < len(lines) and lines[idx].lstrip().startswith("COMPO"):
        # HMMER3 writes a 3-line COMPO block (consensus composition) before node 1
        idx += 3
        while idx < len(lines) and not lines[idx].strip():
            idx += 1
    match_emit = np.zeros((M, 20), dtype=np.float64)
    insert_emit = np.zeros((M, 20), dtype=np.float64)
    trans = np.zeros((M, 7), dtype=np.float64)
    row = 0
    while idx < len(lines) and row < M:
        line = lines[idx].strip()
        idx += 1
        if not line:
            continue
        if line.startswith("//"):
            break
        parts = line.split()
        if len(parts) < 21:
            raise ValueError(f"Malformed HMM emission line at node {parts[0] if parts else '?'}")
        for j, tok in enumerate(parts[1:21]):
            match_emit[row, j] = _to_logp(tok) - math.log(BG_VEC[j])
        while idx < len(lines) and not lines[idx].strip():
            idx += 1
        ins_parts = lines[idx].split()
        if len(ins_parts) < 20:
            raise ValueError(f"Malformed HMM insertion line at node {row + 1}")
        for j, tok in enumerate(ins_parts[:20]):
            insert_emit[row, j] = _to_logp(tok) - math.log(BG_VEC[j])
        idx += 1
        while idx < len(lines) and not lines[idx].strip():
            idx += 1
        tr_parts = lines[idx].split()
        if len(tr_parts) < 7:
            raise ValueError(f"Malformed HMM transition line at node {row + 1}")
        for j, tok in enumerate(tr_parts[:7]):
            trans[row, j] = _to_logp(tok)
        idx += 1
        row += 1
    if row != M:
        raise ValueError(f"Expected {M} nodes, parsed {row}")
    for key in ("GA", "TC", "NC"):
        if key in header:
            try:
                header[key] = header[key]
            except Exception:
                pass
    ga = _first_float(header.get("GA"))
    tc = _first_float(header.get("TC"))
    nc = _first_float(header.get("NC"))
    model = ProfileModel(
        name=header.get("NAME", "unnamed"),
        accession=header.get("ACC", header.get("NAME", "unnamed")),
        description=header.get("DESC", ""),
        length=M,
        alphabet=alphabet,
        match_emit=match_emit,
        insert_emit=insert_emit,
        mm=trans[:, 0], mi=trans[:, 1], md=trans[:, 2], im=trans[:, 3], ii=trans[:, 4], dm=trans[:, 5], dd=trans[:, 6],
        ga=ga, tc=tc, nc=nc,
        nseq=_first_int(header.get("NSEQ")), effn=_first_float(header.get("EFFN")),
        consensus="".join(AMINO_ACIDS[j] for j in match_emit.argmax(axis=1)),
        source_file=source_file,
        raw_header=header,
    )
    return model


def _first_float(s: str | None) -> float | None:
    if not s:
        return None
    try:
        return float(s.split()[0])
    except Exception:
        return None


def _first_int(s: str | None) -> int | None:
    if not s:
        return None
    try:
        return int(s.split()[0])
    except Exception:
        return None


def load_hmm(path: str | Path) -> ProfileModel:
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    return parse_hmm(text, source_file=str(path))


def _encode(seq: str) -> np.ndarray:
    seq = seq.upper().replace("*", "X")
    return np.array([AA_INDEX.get(ch, -1) for ch in seq], dtype=np.int32)


def score_profile(model: ProfileModel, sequence: str, traceback: bool = False, build_strings: bool = True) -> dict[str, Any]:
    """Score one sequence against a profile with the ftpv engine.

    Returns a dict with raw log-odds, bits (raw / ln 2), and, when traceback=True, the
    Viterbi path coordinates and coverage (matched profile positions). Aligned strings
    are built only when build_strings=True as well.
    """
    seq = re.sub(r"\s+", "", sequence.upper())
    N = len(seq)
    if N == 0:
        return {"score_raw": 0.0, "score_bits": 0.0, "seq_start": 0, "seq_end": 0, "hmm_start": 0, "hmm_end": 0, "matched": 0, "identity": 0.0}
    codes = _encode(seq)
    M = model.length
    emit = model.match_emit  # (M,20)
    ins_emit = model.insert_emit
    mm, mi, md, im, ii, dm, dd = model.mm, model.mi, model.md, model.im, model.ii, model.dm, model.dd
    cum = model._cum_dd
    valid = codes >= 0
    # Precompute per-position emission columns; unknown residues get 0 (X-like) so that they do not create score.
    emit_cols = np.zeros((N, M), dtype=np.float64)
    if valid.any():
        emit_cols[valid] = emit[:, codes[valid]].T
    ins_cols = np.zeros((N, M), dtype=np.float64)
    if valid.any():
        ins_cols[valid] = ins_emit[:, codes[valid]].T

    prevM = np.full(M, NEG)
    prevI = np.full(M, NEG)
    prevD = np.full(M, NEG)
    best = NEG
    best_i = 0
    best_k = 0
    best_state = "M"
    if traceback:
        pM = np.zeros((N, M), dtype=np.int8)
        pI = np.zeros((N, M), dtype=np.int8)
        pD = np.zeros((N, M), dtype=np.int8)
    for i in range(N):
        em = emit_cols[i]
        ie = ins_cols[i]
        if i == 0:
            curM = em.copy()
            curI = np.full(M, NEG)
            curD = np.full(M, NEG)
            if traceback:
                pM[i, :] = 0
        else:
            cand = np.empty(M)
            cand[0] = 0.0
            if M > 1:
                c1 = prevM[:-1] + mm[:-1]
                c2 = prevI[:-1] + im[:-1]
                c3 = prevD[:-1] + dm[:-1]
                cand[1:] = np.maximum(np.maximum(c1, c2), c3)
            start_mask = cand <= 0.0
            if traceback:
                # pointer: 0=start, 1=M[k-1], 2=I[k-1], 3=D[k-1]
                if M > 1:
                    stack = np.vstack([c1, c2, c3])
                    which = stack.argmax(axis=0) + 1
                    pM[i, 1:] = np.where(start_mask[1:], 0, which)
                pM[i, 0] = 0
            curM = em + np.maximum(cand, 0.0)
            # Insertion states
            m_to_i = prevM + mi
            i_to_i = prevI + ii
            curI = ie + np.maximum(m_to_i, i_to_i)
            if traceback:
                pI[i, :] = np.where(m_to_i >= i_to_i, 1, 2)
            # Deletion states via cumulative maximum
            if M > 1:
                cum_d = cum[1:M]
                A = curM[:-1] + md[:-1] - cum_d
                pref = np.maximum.accumulate(A)
                curD = np.full(M, NEG)
                curD[1:] = cum_d + pref
                if traceback:
                    # D[k] came from M[k-1] if A[k-1] >= previous max, else from D[k-1]
                    arg = np.zeros(M - 1, dtype=np.int8)
                    running = -np.inf
                    for k in range(M - 1):
                        if A[k] >= running:
                            arg[k] = 1  # from M
                            running = A[k]
                        else:
                            arg[k] = 2  # from D
                    pD[i, 1:] = arg
            else:
                curD = np.full(M, NEG)
        mx_m = curM.max() if M else NEG
        mx_i = curI.max() if M else NEG
        if mx_m >= mx_i and mx_m > best:
            best = float(mx_m)
            best_i = i
            best_k = int(curM.argmax())
            best_state = "M"
        elif mx_i > best:
            best = float(mx_i)
            best_i = i
            best_k = int(curI.argmax())
            best_state = "I"
        prevM, prevI, prevD = curM, curI, curD

    result: dict[str, Any] = {
        "score_raw": float(best),
        "score_bits": float(best / math.log(2.0)),
        "seq_start": 0, "seq_end": 0, "hmm_start": 0, "hmm_end": 0,
        "matched": 0, "identity": 0.0, "q_aligned": "", "t_aligned": "",
    }
    if not traceback:
        return result

    # Backtrack
    events: list[tuple[str, int, int]] = []  # (kind, k, seqpos)
    i, k, state = best_i, best_k, best_state
    guard = 0
    while i >= 0 and k >= 0 and guard < (N + M) * 4:
        guard += 1
        if state == "M":
            events.append(("M", k, i))
            ptr = int(pM[i, k])
            if ptr == 0:
                break
            i -= 1
            if ptr == 1:
                k -= 1
                state = "M"
            elif ptr == 2:
                k -= 1
                state = "I"
            else:
                k -= 1
                state = "D"
        elif state == "I":
            events.append(("I", k, i))
            ptr = int(pI[i, k])
            i -= 1
            if ptr == 1:
                state = "M"
            else:
                state = "I"
        else:  # D
            events.append(("D", k, i))
            ptr = int(pD[i, k])
            k -= 1
            state = "M" if ptr == 1 else "D"
    events.reverse()
    q_chars, t_chars = [], []
    match_positions = []
    for kind, kk, ii in events:
        if kind == "M":
            if build_strings:
                q_chars.append(seq[ii])
                t_chars.append(model.consensus[kk])
            match_positions.append((kk, ii))
        elif kind == "I":
            if build_strings:
                q_chars.append(seq[ii])
                t_chars.append("-")
        else:
            if build_strings:
                q_chars.append("-")
                if 0 <= kk < M:
                    t_chars.append(model.consensus[kk])
    if match_positions:
        hmm_start = match_positions[0][0] + 1
        hmm_end = match_positions[-1][0] + 1
        seq_start = min(p[1] for p in match_positions)
        seq_end = max(p[1] for p in match_positions) + 1
        same = sum(1 for (kk, ii) in match_positions if model.consensus[kk] == seq[ii])
        identity = same / len(match_positions)
        q_res = sum(1 for kind, _, _ in events if kind in ("M", "I"))
        result.update(
            {
                "seq_start": int(seq_start),
                "seq_end": int(seq_end),
                "hmm_start": int(hmm_start),
                "hmm_end": int(hmm_end),
                "matched": len(match_positions),
                "identity": float(identity),
                "q_residues": int(q_res),
                "hmm_coverage": len(match_positions) / M,
                "q_aligned": "".join(q_chars),
                "t_aligned": "".join(t_chars),
            }
        )
    return result


# ---------------------------------------------------------------------------
# Optional PyHMMER backend
# ---------------------------------------------------------------------------

def pyhmmer_available() -> tuple[bool, str]:
    try:
        import pyhmmer  # noqa: F401

        return True, f"PyHMMER {getattr(pyhmmer, '__version__', 'unknown')} available"
    except Exception as exc:  # pragma: no cover - depends on host security policy
        return False, f"PyHMMER not usable on this host: {type(exc).__name__}: {exc}"


def pyhmmer_search(hmm_path: str | Path, sequences: list[tuple[str, str]], cpus: int = 1) -> list[dict[str, Any]] | None:
    """Search sequences with PyHMMER/hmmsearch when available. Returns None if unavailable."""
    try:
        import pyhmmer
    except Exception:
        return None
    try:  # pragma: no cover - host dependent
        alphabet = pyhmmer.easel.Alphabet.amino()
        with pyhmmer.plan7.HMMFile(str(hmm_path)) as hf:
            hmm = hf.read()
        digital = [pyhmmer.easel.TextSequence(name=name.encode(), sequence=seq.replace("*", "X")).digitize(alphabet) for name, seq in sequences]
        hits = []
        for top in pyhmmer.hmmsearch(hmm, pyhmmer.easel.DigitalSequenceBlock(alphabet, digital), cpus=cpus):
            for hit in top:
                if hit.score is None:
                    continue
                hits.append(
                    {
                        "query": hit.name.decode() if isinstance(hit.name, bytes) else str(hit.name),
                        "score_bits": float(hit.score),
                        "evalue": float(hit.evalue) if hit.evalue is not None else None,
                        "bias": float(hit.bias) if hit.bias is not None else None,
                        "algorithm": "PyHMMER hmmsearch",
                    }
                )
        return hits
    except Exception:
        return None


def scan_profiles(models: dict[str, ProfileModel], sequence: str) -> dict[str, Any]:
    """Score one sequence against all profiles; return the best hit and all scores."""
    all_scores: dict[str, float] = {}
    best: dict[str, Any] | None = None
    for key, model in models.items():
        res = score_profile(model, sequence, traceback=False)
        all_scores[key] = res["score_bits"]
        if best is None or res["score_bits"] > best["score_bits"]:
            best = {"profile": key, "name": model.name, "accession": model.accession, **res}
    if best is None:
        return {"profile": "", "score_bits": 0.0, "all_scores": all_scores}
    best["all_scores"] = all_scores
    return best
