"""Training-partition profile-HMM construction (v1.1.0).

Builds a FOSSILTRACE ``ftpv`` profile model ONLY from a set of training protein
sequences. This is used by the independent benchmark so that no test-family
sequence contributes to the profile used to score it (family-level separation).

Method (documented as FOSSILTRACE's own, not HMMER's hmmbuild):
  * template = longest training sequence;
  * every other training sequence is locally aligned to the template with the
    FOSSILTRACE Smith-Waterman implementation;
  * per template position, residue counts from aligned columns are collected;
  * emission log-odds = ln( (count_i + alpha * bg_i) / (N_occ + alpha) / bg_i )
    with HMMER3 background frequencies and pseudocount weight alpha (default 2.0);
  * insert emissions are neutral (0 log-odds);
  * fixed transition log-probabilities are used (mm=0.96, mi=0.02, md=0.02,
    im=0.6, ii=0.4, dm=0.6, dd=0.4);
  * the consensus is the template sequence.

The resulting model plugs into ``hmm.score_profile`` and has the same scoring
behaviour (local free-start/free-end Viterbi). It has no HMMER E-values; all
significance comes from empirical null distributions.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from .align import local_align
from .hmm import AA_INDEX, BACKGROUND, BG_VEC, ProfileModel

_TRANS = {
    "mm": math.log(0.96), "mi": math.log(0.02), "md": math.log(0.02),
    "im": math.log(0.6), "ii": math.log(0.4), "dm": math.log(0.6), "dd": math.log(0.4),
}


def build_profile_from_sequences(
    sequences: list[str],
    name: str,
    accession: str = "",
    description: str = "training-partition profile built by FOSSILTRACE",
    pseudocount: float = 2.0,
    source: str = "",
) -> dict[str, Any]:
    """Construct an ftpv ProfileModel from training sequences only.

    Returns a dict with ``model`` (ProfileModel) and construction diagnostics.
    """
    seqs = [s for s in (seq.strip().upper().replace("*", "") for seq in sequences) if len(s) >= 10]
    if not seqs:
        raise ValueError("build_profile_from_sequences needs at least one sequence of length >= 10")
    template = max(seqs, key=len)
    L = len(template)
    counts = np.zeros((L, 20), dtype=np.float64)
    occupancy = np.zeros(L, dtype=np.float64)
    # template contributes its own residues
    for j, ch in enumerate(template):
        idx = AA_INDEX.get(ch, -1)
        if idx >= 0:
            counts[j, idx] += 1.0
            occupancy[j] += 1.0
    n_aligned = 1
    for seq in seqs:
        if seq == template:
            continue
        aln = local_align(seq, template, traceback=True)
        q, t = aln["aligned_query"], aln["aligned_ref"]
        cpos = int(aln["r_start"])  # 0-based position in template
        used = False
        for qc, tc in zip(q, t):
            if tc == "-":
                continue
            if 0 <= cpos < L:
                idx = AA_INDEX.get(qc, -1)
                if idx >= 0:
                    counts[cpos, idx] += 1.0
                    occupancy[cpos] += 1.0
                    used = True
            cpos += 1
        if used:
            n_aligned += 1
    bg = BG_VEC
    emit = np.zeros((L, 20), dtype=np.float64)
    for j in range(L):
        n = occupancy[j]
        if n <= 0:
            continue  # unoccupied template positions stay neutral (0 log-odds)
        probs = (counts[j] + pseudocount * bg) / (n + pseudocount)
        emit[j] = np.log(probs / bg)
    insert_emit = np.zeros((L, 20), dtype=np.float64)
    ones = np.ones(L, dtype=np.float64)
    model = ProfileModel(
        name=name,
        accession=accession or name,
        description=description,
        length=L,
        alphabet="amino",
        match_emit=emit,
        insert_emit=insert_emit,
        mm=ones * _TRANS["mm"],
        mi=ones * _TRANS["mi"],
        md=ones * _TRANS["md"],
        im=ones * _TRANS["im"],
        ii=ones * _TRANS["ii"],
        dm=ones * _TRANS["dm"],
        dd=ones * _TRANS["dd"],
        ga=None, tc=None, nc=None,
        nseq=len(seqs),
        effn=float(n_aligned),
        consensus=template,
        source_file=source,
        raw_header={"SOURCE": "FOSSILTRACE training-partition profile builder", "ALPH": "amino", "LENG": str(L), "NSEQ": str(len(seqs))},
    )
    return {
        "model": model,
        "n_sequences": len(seqs),
        "n_aligned": n_aligned,
        "template_length": L,
        "occupancy_mean": float(occupancy.mean()),
        "occupancy_fraction_ge_2": float(np.mean(occupancy >= 2)),
        "pseudocount": pseudocount,
        "method": "FOSSILTRACE training-only profile builder (template local alignment + pseudocount emissions; not hmmbuild)",
    }
