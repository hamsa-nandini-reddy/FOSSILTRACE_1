"""Transparent evidence framework and candidate classification (v1.1.0, corrected).

Categories are ordered and assigned by explicit rules, never by a single score:

  1 uninformative_similarity      no suggestive evidence of homology
  2 exploratory_candidate         suggestive or inconclusive signal (incl. resolution-limited)
  3 statistically_supported       empirical FDR-significant evidence in the declared testing
                                  family with sufficient coverage, not composition-biased
  4 independently_supported       category 3 PLUS independent genomic annotation context
                                  (RepeatMasker ERV internal region) AND ortholog-window
                                  cross-species presence evidence. Two sequence-similarity
                                  methods (profile-HMM and pairwise) are correlated views of
                                  the same similarity and are NOT counted as independent.
  5 biologically_validated        category 4 PLUS a curated external protein match meeting
                                  strict identity/coverage rules AND intact domain coverage.
                                  Similarity alone never assigns category 5.

Missing values are never treated as positive evidence. A cross-species flag derived from
a fixed permissive score threshold is no longer accepted; ``cross_species_support`` must
come from the annotated orthology module (``cross_species.py``).
"""
from __future__ import annotations

from typing import Any

CATEGORIES = {
    1: "Uninformative similarity",
    2: "Exploratory candidate",
    3: "Statistically supported candidate",
    4: "Independently supported candidate",
    5: "Biologically validated candidate",
}

CATEGORY_KEYS = {
    1: "uninformative_similarity",
    2: "exploratory_candidate",
    3: "statistically_supported",
    4: "independently_supported",
    5: "biologically_validated",
}

CROSS_SPECIES_SUPPORTED_STATUS = "supported_ancestral_consistent"


def _f(rec: dict[str, Any], key: str, default: float = 0.0) -> float:
    try:
        v = rec.get(key, default)
        if v is None or (isinstance(v, float) and v != v):
            return default
        return float(v)
    except Exception:
        return default


def evaluate_evidence(rec: dict[str, Any], cfg: dict[str, Any] | None = None) -> dict[str, Any]:
    """Compute evidence flags and category from a candidate record.

    Relevant ``rec`` fields: query_id, hmm_p, hmm_q, pairwise_p, pairwise_q,
    hmm_coverage, pairwise_query_coverage, hmm_score_bits, pairwise_score,
    low_complexity_fraction, hmm_z, pairwise_z, hmm_at_resolution_floor,
    pairwise_at_resolution_floor, in_erv_context, cross_species_status,
    cross_species_support, curated_external_match, domain_intact.
    """
    cfg = cfg or {}
    fdr = float(cfg.get("fdr_threshold", 0.05))
    min_cov = float(cfg.get("min_coverage", 0.20))

    q_pair = _f(rec, "pairwise_q", 1.0)
    q_hmm = _f(rec, "hmm_q", 1.0)
    p_pair = _f(rec, "pairwise_p", 1.0)
    p_hmm = _f(rec, "hmm_p", 1.0)
    cov = _f(rec, "pairwise_query_coverage", _f(rec, "pairwise_coverage", 0.0))
    hmm_cov = _f(rec, "hmm_coverage", _f(rec, "hmm_hmm_coverage", 0.0))
    lc = _f(rec, "low_complexity_fraction", 0.0)
    bits = _f(rec, "hmm_score_bits", 0.0)
    comp_bias = lc >= 0.5
    # Composition-biased candidates need a strong null z-score (>=3) to count as significant.
    pair_sig = (q_pair <= fdr) and (cov >= min_cov) and (not comp_bias or _f(rec, "pairwise_z") >= 3.0)
    hmm_sig = (q_hmm <= fdr) and (hmm_cov >= min_cov) and (bits > 0.0) and (not comp_bias or _f(rec, "hmm_z") >= 3.0)
    stat_supported = bool(pair_sig or hmm_sig)

    suggestive = bool(
        (bits >= 15.0 and hmm_cov >= 0.10)
        or (p_hmm <= 0.10 and hmm_cov >= 0.10)
        or (p_pair <= 0.10 and cov >= 0.10)
    )
    # Resolution-limited (inconclusive) signal: the observed score exceeded every null
    # replicate for a method (p at its resolution floor) but FDR significance was not reached.
    inconclusive = bool(
        (not stat_supported)
        and (
            (bool(rec.get("hmm_at_resolution_floor", False)) and bits >= 15.0)
            or (bool(rec.get("pairwise_at_resolution_floor", False)) and cov >= min_cov)
        )
    )

    genomic_context = bool(rec.get("in_erv_context", False))
    cross_status = str(rec.get("cross_species_status", "") or "")
    # Only the annotated orthology module can grant cross-species support. A legacy
    # boolean flag without a supported status is never accepted.
    cross = cross_status == CROSS_SPECIES_SUPPORTED_STATUS
    curated = bool(rec.get("curated_external_match", False))
    domain_intact = bool(rec.get("domain_intact", False))
    frame_intact = bool(rec.get("frame_intact", False))

    # Independent lines: sequence statistics (one line even if two methods agree),
    # genomic annotation context, ortholog-window cross-species evidence, curated match.
    independent_sources: list[str] = []
    if stat_supported:
        independent_sources.append("sequence_statistics")
    if genomic_context:
        independent_sources.append("genomic_annotation_context")
    if cross:
        independent_sources.append("ortholog_window_cross_species")
    if curated:
        independent_sources.append("curated_external_match")
    n_independent = len(independent_sources)

    if stat_supported:
        category = 3
        if genomic_context and cross:
            category = 4
            if curated and domain_intact:
                category = 5
    elif suggestive or inconclusive:
        category = 2
    else:
        category = 1

    evidence = {
        "pairwise_significant": pair_sig,
        "hmm_significant": hmm_sig,
        "statistically_supported": stat_supported,
        "suggestive_signal": suggestive,
        "inconclusive_resolution": inconclusive,
        "composition_biased": comp_bias,
        "erv_context": genomic_context,
        "cross_species_status": cross_status or ("supported" if cross else "not_assessed"),
        "cross_species_support": cross,
        "curated_external_match": curated,
        "domain_intact": domain_intact,
        "frame_intact": frame_intact,
        "independent_lines_of_evidence": n_independent,
        "independent_evidence_sources": ";".join(independent_sources),
        "method_correlation_note": "profile-HMM and pairwise similarity are correlated views of the same sequence similarity; they are not counted as independent evidence.",
    }

    if category == 1:
        reason = "No suggestive empirical evidence above coverage thresholds."
    elif category == 2:
        reasons: list[str] = []
        if not stat_supported:
            if inconclusive:
                reasons.append("signal is at the empirical resolution limit (inconclusive after FDR)")
            else:
                reasons.append("neither profile-HMM nor pairwise empirical evidence is FDR-significant with coverage")
        if comp_bias:
            reasons.append("high low-complexity content")
        reason = "Exploratory only: " + "; ".join(reasons) + "."
    elif category == 3:
        methods = []
        if hmm_sig:
            methods.append("profile-HMM")
        if pair_sig:
            methods.append("pairwise")
        reason = (
            "Empirical FDR-significant evidence (" + " and ".join(methods) + ") in the declared testing family with sufficient coverage. "
            "Independent genomic-context and ortholog-window evidence are both required for category 4."
        )
    elif category == 4:
        reason = (
            "FDR-significant sequence evidence plus independent genomic annotation (RepeatMasker ERV internal region) "
            "and ortholog-window cross-species presence of the same domain family. This is consistent with ancestral "
            "inheritance but does not prove base-pair orthology of the insertion."
        )
    else:
        reason = (
            "Category 3/4 evidence plus a curated external protein match (>=80% identity over >=70% of the curated "
            "reference) and intact domain coverage. It still requires literature curation and is not experimental validation."
        )

    evidence["category"] = category
    evidence["category_key"] = CATEGORY_KEYS[category]
    evidence["category_label"] = CATEGORIES[category]
    evidence["reason"] = reason
    evidence["uncertainty_note"] = (
        "Category reflects the current computational evidence only. Categories 1-4 are computational; "
        "category 4 cross-species evidence is domain-level presence in gene-anchored ortholog windows, "
        "not base-pair proof of the same insertion; category 5 requires a curated external match and still "
        "needs literature review. No category is experimental validation."
    )
    return evidence


def alternative_explanations(rec: dict[str, Any]) -> list[str]:
    out: list[str] = []
    lc = _f(rec, "low_complexity_fraction", 0.0)
    if lc >= 0.3:
        out.append("Low-complexity or biased composition can inflate local alignment scores.")
    if _f(rec, "hmm_score_bits", 0.0) > 0 and _f(rec, "hmm_q", 1.0) > 0.05:
        out.append("Profile-HMM hit is not FDR-significant; possible remote similarity, profile bias or limited replicate resolution.")
    if _f(rec, "pairwise_score", 0.0) > 0 and _f(rec, "pairwise_q", 1.0) > 0.05:
        out.append("Pairwise similarity is not FDR-significant in the declared testing family; possible spurious or composition-driven alignment.")
    if rec.get("inconclusive_resolution", False):
        out.append("The empirical null resolution cannot separate this candidate from the null after multiple-testing correction.")
    if not rec.get("frame_intact", False):
        out.append("Reading frame is interrupted by stop codons; the fragment is a degraded remnant, not an intact protein.")
    if not rec.get("in_erv_context", False):
        out.append("Genomic context is not annotated as an ERV internal region; host-gene or other repeat origin cannot be excluded.")
    cs = str(rec.get("cross_species_status", "") or "")
    if cs and cs not in (CROSS_SPECIES_SUPPORTED_STATUS,):
        if cs == "not_detected_in_ortholog_windows":
            out.append("The same domain family was not detected above the calibrated family threshold in any non-human ortholog window; independent insertions, divergence below detection, or assembly differences are all possible.")
        elif cs == "no_ortholog_or_unavailable":
            out.append("No usable non-human ortholog window was available for this locus; cross-species evidence is missing, not absent.")
        elif cs == "hit_without_confirmed_anchor_ortholog":
            out.append("A family hit exists in another species but without a confirmed anchor-gene ortholog; paralogy or independent insertion cannot be excluded.")
        elif cs == "not_assessed":
            out.append("Ortholog-window cross-species evidence was not assessed for this candidate.")
    if not out:
        out.append("No alternative explanation is excluded by computation alone; manual curation is required.")
    return out
