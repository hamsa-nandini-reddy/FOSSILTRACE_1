"""Transparent evidence framework and candidate classification.

Categories are ordered but assignment uses explicit criteria, never a single score:

  1 uninformative_similarity      no significant evidence of homology
  2 exploratory_candidate         suggestive signal, not FDR-significant or weak coverage
  3 statistically_supported       pairwise and profile-HMM both FDR-significant with coverage
  4 independently_supported       category 3 plus genomic ERV context and cross-species support
  5 biologically_validated        category 4 plus a curated external match (>=80% identity over
                                  >=70% coverage to a curated reference record) and intact domain

Category 5 is deliberately strict and is not assigned by numerical score alone.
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


def evaluate_evidence(rec: dict[str, Any], cfg: dict[str, Any] | None = None) -> dict[str, Any]:
    """Compute evidence flags and category from a candidate record.

    `rec` fields (all optional except query_id):
      query_id, pairwise_score, pairwise_p, pairwise_q, pairwise_coverage,
      hmm_score_bits, hmm_p, hmm_q, hmm_hmm_coverage, low_complexity_fraction,
      entropy, frame_intact, in_erv_context, cross_species_support (bool),
      curated_external_match (bool), domain_intact (bool)
    """
    cfg = cfg or {}
    fdr = float(cfg.get("fdr_threshold", 0.05))
    min_cov = float(cfg.get("min_coverage", 0.20))

    p_pair = float(rec.get("pairwise_p", 1.0))
    q_pair = float(rec.get("pairwise_q", 1.0))
    q_hmm = float(rec.get("hmm_q", 1.0))
    cov = float(rec.get("pairwise_query_coverage", rec.get("pairwise_coverage", 0.0)) or 0.0)
    hmm_cov = float(rec.get("hmm_coverage", rec.get("hmm_hmm_coverage", 0.0)) or 0.0)
    lc = float(rec.get("low_complexity_fraction", 0.0))
    comp_bias = lc >= 0.5
    pair_sig = (q_pair <= fdr) and (cov >= min_cov) and (not comp_bias or float(rec.get("pairwise_z", 0.0)) >= 3.0)
    hmm_sig = (q_hmm <= fdr) and (hmm_cov >= min_cov) and (float(rec.get("hmm_score_bits", 0.0)) > 0.0)
    suggestive = (p_pair <= 0.10 or float(rec.get("hmm_score_bits", 0.0)) >= 15.0) and cov >= 0.10

    independent_context = bool(rec.get("in_erv_context", False))
    cross = bool(rec.get("cross_species_support", False))
    curated = bool(rec.get("curated_external_match", False))
    domain_intact = bool(rec.get("domain_intact", False))
    frame_intact = bool(rec.get("frame_intact", False))

    n_independent = sum(bool(x) for x in [pair_sig, hmm_sig, independent_context, cross, frame_intact])

    if pair_sig and hmm_sig:
        category = 3
        if independent_context and cross:
            category = 4
            if curated and domain_intact:
                category = 5
    elif (pair_sig or hmm_sig) or suggestive:
        category = 2
    else:
        category = 1

    evidence = {
        "pairwise_significant": pair_sig,
        "hmm_significant": hmm_sig,
        "suggestive_signal": suggestive,
        "composition_biased": comp_bias,
        "erv_context": independent_context,
        "cross_species_support": cross,
        "curated_external_match": curated,
        "domain_intact": domain_intact,
        "frame_intact": frame_intact,
        "independent_lines_of_evidence": n_independent,
    }
    if category == 1:
        reason = "No FDR-significant pairwise or profile-HMM evidence above coverage thresholds."
    elif category == 2:
        reasons = []
        if not pair_sig:
            reasons.append("pairwise evidence not FDR-significant or coverage below threshold")
        if not hmm_sig:
            reasons.append("profile-HMM evidence not FDR-significant or HMM coverage below threshold")
        if comp_bias:
            reasons.append("high low-complexity content")
        reason = "Suggestive signal only: " + "; ".join(reasons) + "."
    elif category == 3:
        reason = "FDR-significant pairwise and profile-HMM evidence with sufficient coverage; independent context not yet sufficient."
    elif category == 4:
        reason = "FDR-significant pairwise and profile-HMM evidence, annotated ERV genomic context and cross-species comparative signal."
    else:
        reason = "All evidence layers agree, including a curated external protein match and intact domain architecture."
    evidence["category"] = category
    evidence["category_key"] = CATEGORY_KEYS[category]
    evidence["category_label"] = CATEGORIES[category]
    evidence["reason"] = reason
    evidence["uncertainty_note"] = (
        "Category reflects the current evidence only. Categories 1-4 are computational; "
        "only category 5 implies a curated external match and still needs literature review."
    )
    return evidence


def alternative_explanations(rec: dict[str, Any]) -> list[str]:
    out: list[str] = []
    lc = float(rec.get("low_complexity_fraction", 0.0))
    if lc >= 0.3:
        out.append("Low-complexity or biased composition can inflate local alignment scores.")
    if float(rec.get("hmm_score_bits", 0.0)) > 0 and float(rec.get("pairwise_p", 1.0)) > 0.05:
        out.append("Profile-HMM hit without composition-adjusted pairwise support; possible remote similarity or profile bias.")
    if float(rec.get("pairwise_p", 1.0)) <= 0.05 and float(rec.get("hmm_q", 1.0)) > 0.05:
        out.append("Pairwise similarity not supported by the profile-HMM; possible spurious or composition-driven alignment.")
    if not rec.get("frame_intact", False):
        out.append("Reading frame is interrupted by stop codons; the fragment is a degraded remnant, not an intact protein.")
    if not rec.get("in_erv_context", False):
        out.append("Genomic context is not annotated as an ERV/LTR element; host gene or other repeat origin cannot be excluded.")
    if not rec.get("cross_species_support", False):
        out.append("No cross-species support in the orthologous windows examined; lineage-specific or independent origin possible.")
    if not out:
        out.append("No alternative explanation is excluded by computation alone; manual curation is required.")
    return out
