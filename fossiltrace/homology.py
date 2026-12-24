"""Homology detection engine: pairwise alignment and profile-HMM scanning.

Scores from the two methods are never compared directly. Each result records the
method, software version and parameters so the scales remain distinct.
"""
from __future__ import annotations

from typing import Any

from . import __version__
from .align import ALGORITHM_NAME, SOFTWARE_VERSION, local_align
from .hmm import ProfileModel, scan_profiles, score_profile
from .references import ReferenceProtein


def kmer_set(seq: str, k: int = 3) -> set[str]:
    return {seq[i : i + k] for i in range(len(seq) - k + 1)}


def prefilter_references(query: str, refs: list[ReferenceProtein], top_n: int = 6) -> list[ReferenceProtein]:
    """Rank reference proteins by shared 3-mer counts (cheap prefilter before alignment)."""
    if not refs:
        return []
    qk = kmer_set(query, 3)
    if not qk:
        return refs[:top_n]
    scored = []
    for r in refs:
        rk = kmer_set(r.sequence, 3)
        shared = len(qk & rk)
        scored.append((shared / max(1, len(qk)), r))
    scored.sort(key=lambda x: (-x[0], x[1].id))
    return [r for _, r in scored[:top_n]]


def pairwise_hit(query_seq: str, query_id: str, ref: ReferenceProtein, gap_open: int = 11, gap_extend: int = 1, traceback: bool = True) -> dict[str, Any]:
    aln = local_align(query_seq, ref.sequence, gap_open=gap_open, gap_extend=gap_extend, traceback=traceback)
    return {
        "query_id": query_id,
        "ref_id": ref.id,
        "ref_accession": ref.accession,
        "family": ref.family,
        "ref_length": len(ref.sequence),
        "ref_domain_start": ref.domain_start,
        "ref_domain_end": ref.domain_end,
        "algorithm": ALGORITHM_NAME,
        "software_version": SOFTWARE_VERSION,
        "gap_open": gap_open,
        "gap_extend": gap_extend,
        "matrix": "BLOSUM62",
        **aln,
    }


def pairwise_search(query_seq: str, query_id: str, refs: list[ReferenceProtein], top_n: int = 6, traceback: bool = True) -> dict[str, Any]:
    """Best pairwise hit for a query against a reference set using a 3-mer prefilter."""
    candidates = prefilter_references(query_seq, refs, top_n=top_n)
    best: dict[str, Any] | None = None
    for ref in candidates:
        hit = pairwise_hit(query_seq, query_id, ref, traceback=traceback)
        if best is None or hit["score"] > best["score"]:
            best = hit
    if best is None:
        return {"query_id": query_id, "ref_id": "", "score": 0, "algorithm": ALGORITHM_NAME, "software_version": SOFTWARE_VERSION}
    best["n_refs_screened"] = len(candidates)
    return best


def profile_scan(models: dict[str, ProfileModel], query_seq: str, query_id: str, traceback: bool = True, build_strings: bool = True) -> dict[str, Any]:
    """Best profile-HMM hit for a query against all profiles.

    traceback=True traces the Viterbi path so that profile coverage is reported;
    build_strings controls whether aligned query/consensus strings are built.
    """
    best: dict[str, Any] | None = None
    all_scores: dict[str, float] = {}
    for key, model in models.items():
        res = score_profile(model, query_seq, traceback=traceback, build_strings=build_strings)
        all_scores[key] = res["score_bits"]
        if best is None or res["score_bits"] > best["score_bits"]:
            best = {
                "query_id": query_id,
                "profile_key": key,
                "profile_name": model.name,
                "profile_accession": model.accession,
                "profile_length": model.length,
                "algorithm": "ftpv_profile_viterbi",
                "software_version": SOFTWARE_VERSION,
                **res,
            }
    if best is None:
        return {"query_id": query_id, "profile_key": "", "score_bits": 0.0, "all_scores": {}}
    best["all_scores"] = all_scores
    return best
