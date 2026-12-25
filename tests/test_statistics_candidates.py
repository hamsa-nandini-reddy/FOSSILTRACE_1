"""Tests for the corrected v1.1.0 statistical framework and candidate evidence rules."""
from __future__ import annotations

import math

import numpy as np
import pytest

from fossiltrace.candidates import CATEGORIES, alternative_explanations, evaluate_evidence
from fossiltrace.statistics import (
    benjamini_hochberg,
    benjamini_yekutieli,
    bootstrap_ci,
    empirical_p,
    extend_null_distribution,
    multiple_testing_record,
    null_distribution,
    null_model_diagnostics,
    random_sequence,
    reversed_sequence,
    shuffle_dinucleotide,
    shuffle_sequence,
)
from fossiltrace.tail_model import calibration_check, fit_gumbel_mom, ks_goodness_of_fit, tail_probability


# --------------------------------------------------------------------------- null sequence generators
def test_shuffle_preserves_composition():
    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    rng = np.random.default_rng(42)
    sh = shuffle_sequence(seq, rng)
    assert sorted(sh) == sorted(seq)
    assert len(sh) == len(seq)
    assert sh != seq
    assert reversed_sequence(seq) == seq[::-1]
    r = random_sequence(50, rng)
    assert len(r) == 50 and set(r) <= set("ACDEFGHIKLMNPQRSTVWY")


def test_dinucleotide_shuffle_preserves_dinucleotide_counts_and_length():
    rng = np.random.default_rng(7)
    for dna in ["ACGTACGTAAACCCGGGTTTAGCTAGCTAGGCTA" * 4, "ATATATATATGCGCGCGCGCACACACACGTGTGTGTGT" * 2]:
        sh = shuffle_dinucleotide(dna, rng)
        assert len(sh) == len(dna)
        assert set(sh) <= set("ACGT")
        assert sorted(dna[i : i + 2] for i in range(len(dna) - 1)) == sorted(sh[i : i + 2] for i in range(len(sh) - 1))
        assert sorted(sh) == sorted(dna)


def test_dinucleotide_shuffle_is_reproducible_and_deterministic():
    dna = "ACGTACGTAAACCCGGGTTTAGCTAGCTAGGCTA" * 3
    a = shuffle_dinucleotide(dna, np.random.default_rng(11))
    b = shuffle_dinucleotide(dna, np.random.default_rng(11))
    assert a == b


def test_dinucleotide_shuffle_short_input_falls_back_safely():
    rng = np.random.default_rng(1)
    assert sorted(shuffle_dinucleotide("ACG", rng)) == sorted("ACG")


# --------------------------------------------------------------------------- empirical p-values
def test_empirical_p_formula_never_zero_and_resolution():
    null = [1.0, 2.0, 3.0] * 7  # n = 21
    res = empirical_p(2.0, null)
    # 2 null values >= 2.0 per triple * 7 = 14
    assert math.isclose(res["p_value"], (1 + 14) / (1 + 21))
    assert res["p_method"] == "empirical"
    assert res["n_replicates"] == 21
    assert res["resolution"] == pytest.approx(1 / 22)
    assert not res["at_resolution_floor"]
    res0 = empirical_p(-100.0, null)
    assert res0["p_value"] == 1.0
    resmax = empirical_p(3.0, null)
    assert resmax["p_value"] == (1 + 7) / 22
    # observed far above the null maximum: empirical bound is exactly 1/(n+1), never zero
    big = empirical_p(1000.0, null)
    assert big["p_value"] == pytest.approx(1 / 22)
    assert big["p_value"] > 0
    assert big["at_resolution_floor"] is True
    assert "p_tail" not in big


def test_empirical_p_ignores_legacy_tail_flag():
    rng = np.random.default_rng(0)
    null = rng.normal(10, 2, size=199)
    above = empirical_p(float(null.max()) + 15.0, null, tail_calibrate=True)
    assert above["p_method"] == "empirical"
    assert above["p_value"] == pytest.approx(1 / 200)
    assert above["resolution"] == pytest.approx(1 / 200)
    assert above["at_resolution_floor"] is True


def test_empirical_p_min_resolution_for_199_replicates():
    null = list(np.linspace(0, 10, 199))
    res = empirical_p(1e6, null)
    assert res["p_value"] == pytest.approx(1 / 200)
    assert res["resolution"] == pytest.approx(0.005)
    assert res["n_ge"] == 0


def test_empirical_p_edge_nulls():
    res = empirical_p(5.0, [])
    assert res["p_value"] == 1.0 and res["n_replicates"] == 0 and res["p_method"] == "not_calibrated"
    res_small = empirical_p(5.0, [1.0, 2.0])
    assert res_small["p_value"] > 0
    res_one = empirical_p(5.0, [1.0])
    assert res_one["p_value"] == pytest.approx(0.5)


def test_empirical_p_tied_and_missing_scores():
    # ties: all null equal to observed -> p = 1
    res = empirical_p(3.0, [3.0] * 10)
    assert res["p_value"] == 1.0
    # ties among nulls counted with >=
    res2 = empirical_p(2.0, [2.0, 2.0, 1.0, 2.0, 0.0])
    assert res2["n_ge"] == 3
    assert res2["p_value"] == pytest.approx(4 / 6)


def test_null_distribution_modes_and_reproducibility():
    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    scorer = lambda s: float(s.count("L") * 2 + s.count("K"))
    n1 = null_distribution(seq, scorer, 20, seed=123)
    n2 = null_distribution(seq, scorer, 20, seed=123)
    assert n1 == n2
    assert len(n1) == 20
    n3 = null_distribution(seq, scorer, 20, seed=124)
    assert n1 != n3 or len(set(n1)) == 1
    assert null_distribution(seq, scorer, 5, seed=1, mode="reverse" if False else "reversed") == [scorer(seq[::-1])]
    rnd = null_distribution(seq, len, 5, seed=1, mode="random")
    assert rnd == [len(seq)] * 5


def test_extend_null_distribution_is_reproducible_and_extends():
    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    scorer = lambda s: float(s.count("L") + s.count("K"))
    base = null_distribution(seq, scorer, 10, seed=5)
    ext1 = extend_null_distribution(seq, scorer, base, 15, seed=500)
    ext2 = extend_null_distribution(seq, scorer, base, 15, seed=500)
    assert ext1 == ext2
    assert len(ext1) == 25
    assert ext1[:10] == base
    # resolution floor after extension
    ep = empirical_p(max(ext1) + 100, ext1)
    assert ep["resolution"] == pytest.approx(1 / 26)
    assert ep["p_value"] == pytest.approx(1 / 26)
    assert extend_null_distribution(seq, scorer, base, 0, seed=500) == base


def test_null_model_diagnostics():
    diag = null_model_diagnostics([1.0, 2.0, 3.0] * 7, observed=3.0)
    assert diag["n"] == 21
    assert diag["max"] == 3.0
    assert diag["percentile"] == 100.0
    assert diag["resolution"] == pytest.approx(1 / 22)
    assert 0 < diag["empirical_tail_p"] <= 1.0
    assert null_model_diagnostics([])["n"] == 0


def test_bootstrap_ci():
    vals = list(np.linspace(1, 10, 50))
    ci = bootstrap_ci(vals, n_boot=200, seed=1)
    assert ci["ci_low"] <= ci["estimate"] <= ci["ci_high"]
    assert set(ci) >= {"estimate", "ci_low", "ci_high"}


# --------------------------------------------------------------------------- multiple testing
def test_benjamini_hochberg_monotone_and_bounds():
    p = [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216, 0.222, 0.251, 0.269, 0.275, 0.34, 0.341, 0.384, 0.569, 0.594, 0.696, 0.762, 0.94, 0.942, 0.945, 0.956]
    q = benjamini_hochberg(p)
    assert len(q) == len(p)
    assert all(0 <= x <= 1 for x in q)
    order = np.argsort(p)
    assert all(q[order[i]] <= q[order[i + 1]] + 1e-12 for i in range(len(p) - 1))
    assert q[0] == pytest.approx(0.025, rel=1e-3)
    assert benjamini_hochberg([]) == []
    assert all(x == 1.0 for x in benjamini_hochberg([1.0, 1.0]))


def test_benjamini_hochberg_ties_use_largest_position():
    # 30 tied p-values at the floor among 200 tests: q = p * 200 / 30
    p = [0.001] * 30 + [0.5] * 170
    q = benjamini_hochberg(p)
    assert q[0] == pytest.approx(0.001 * 200 / 30)
    assert q[29] == pytest.approx(0.001 * 200 / 30)
    assert q[30] == pytest.approx(0.5)


def test_benjamini_yekutieli_is_conservative():
    p = [0.001, 0.01, 0.02, 0.04, 0.2]
    bh = benjamini_hochberg(p)
    by = benjamini_yekutieli(p)
    assert all(b >= a - 1e-12 for a, b in zip(bh, by))
    assert all(0 <= x <= 1 for x in by)
    # single hypothesis: BY equals BH
    assert benjamini_yekutieli([0.03]) == pytest.approx([0.03])


def test_multiple_testing_edge_small_and_large_families():
    assert benjamini_hochberg([0.04]) == pytest.approx([0.04])
    assert benjamini_yekutieli([0.04]) == pytest.approx([0.04])
    rng = np.random.default_rng(0)
    big = list(rng.uniform(0, 1, size=5000))
    q_big = benjamini_hochberg(big)
    assert len(q_big) == 5000 and all(0 <= x <= 1 for x in q_big)
    # resolution-limited p-values in a large family cannot be promoted
    m = 5000
    p_floor = [1 / 200] * 10 + [0.9] * (m - 10)
    q = benjamini_hochberg(p_floor)
    # q for the floor p-values: min over j >= position of p_j*m/j = min(2.5, 0.9) = 0.9
    assert q[0] == pytest.approx(0.9)
    assert min(q) > 0.05, "resolution-limited p-values cannot be promoted in a large family"


def test_multiple_testing_record_declares_family():
    rec = multiple_testing_record(
        {"n_hypotheses_total": 10550, "n_screened": 10550, "family_definition": "calibrated candidates", "dependence_assumption": "PRDS", "selection_accounting": "prescreen conditional", "global_fdr_claim": False},
        200,
        "bh",
    )
    assert rec["n_tested"] == 200
    assert rec["n_not_tested"] == 10350
    assert rec["procedure"] == "Benjamini-Hochberg"
    assert rec["global_fdr_claim"] is False
    assert rec["family_definition"] == "calibrated candidates"


# --------------------------------------------------------------------------- optional tail model
def test_tail_model_fit_and_diagnostics():
    rng = np.random.default_rng(3)
    sample = 10.0 - 2.0 * np.log(-np.log(rng.uniform(1e-12, 1.0, size=2000)))
    fit = fit_gumbel_mom(sample)
    assert fit is not None and fit["beta"] > 0
    ks = ks_goodness_of_fit(sample, fit["mu"], fit["beta"])
    assert ks["ks_stat"] < 0.05 and ks["ks_p"] > 0.05


def test_tail_probability_insufficient_n_and_within_null():
    rng = np.random.default_rng(4)
    small = rng.normal(10, 2, 99)
    res = tail_probability(float(small.max()) + 5, small)
    assert res["status"] == "insufficient_n"
    assert res["p_tail"] is None
    assert res["p_empirical"] == pytest.approx(1 / 100)
    # empirical p is unchanged and available
    inside = tail_probability(float(np.median(small)), small)
    assert inside["status"] == "observed_within_null"
    assert inside["p_tail"] is None
    assert inside["p_empirical"] > 0.1


def test_tail_probability_accepts_gumbel_and_rejects_non_gumbel():
    rng = np.random.default_rng(5)
    gumbel = 10.0 - 2.0 * np.log(-np.log(rng.uniform(1e-12, 1.0, size=1500)))
    ok = tail_probability(float(gumbel.max()) + 0.5, gumbel, min_n=500, alpha=0.01, max_extrapolation_sd=2.0)
    assert ok["status"] == "ok"
    assert ok["p_tail"] is not None and 0 < ok["p_tail"] < ok["p_empirical"] <= 1 / 1500 * 2
    assert ok["extrapolation_beyond_null_max"] == pytest.approx(0.5)
    # exponential null is not Gumbel: the fit must be rejected often
    rejected = 0
    for seed in range(10):
        exp = np.random.default_rng(100 + seed).exponential(scale=3.0, size=1500)
        r = tail_probability(float(exp.max()) + 5.0, exp, min_n=500, alpha=0.01)
        rejected += r["status"] != "ok"
    assert rejected >= 5
    # degenerate constant null is rejected
    deg = tail_probability(10.0, [5.0] * 800)
    assert deg["status"] != "ok" and deg["p_tail"] is None


def test_tail_probability_far_extrapolation_is_rejected():
    rng = np.random.default_rng(6)
    sample = 10.0 - 2.0 * np.log(-np.log(rng.uniform(1e-12, 1.0, size=1500)))
    far = float(sample.max()) + 50.0
    res = tail_probability(far, sample, min_n=500, alpha=0.01, max_extrapolation_sd=1.0)
    assert res["status"] == "rejected"
    assert res["p_tail"] is None
    assert res["reason"]


def test_tail_model_calibration_check_runs():
    out = calibration_check(n_sim=30, n_null=800, seed=77)
    assert out["n_sim"] == 30
    assert 0.0 <= out["rejection_rate"] <= 1.0
    assert out["ratio_fitted_to_true_at_max_plus_half_beta"] is not None
    assert "exponential_null_rejection_rate" in out


# --------------------------------------------------------------------------- evidence categories (v1.1.0 rules)
def _base(**kw):
    rec = {
        "query_id": "q1",
        "hmm_p": 0.5, "hmm_q": 0.8, "pairwise_p": 0.5, "pairwise_q": 0.8,
        "hmm_coverage": 0.0, "pairwise_query_coverage": 0.0, "hmm_score_bits": 0.0, "pairwise_score": 0.0,
        "low_complexity_fraction": 0.1, "hmm_z": 0.0, "pairwise_z": 0.0,
        "hmm_at_resolution_floor": False, "pairwise_at_resolution_floor": False,
        "frame_intact": False, "in_erv_context": False,
        "cross_species_status": "not_assessed", "cross_species_support": False,
        "curated_external_match": False, "domain_intact": False,
    }
    rec.update(kw)
    return rec


def test_category_1_uninformative():
    ev = evaluate_evidence(_base())
    assert ev["category"] == 1
    assert ev["category_label"] == CATEGORIES[1]
    assert not ev["pairwise_significant"] and not ev["hmm_significant"]
    assert ev["reason"]


def test_category_2_exploratory_and_inconclusive():
    ev = evaluate_evidence(_base(pairwise_p=0.03, pairwise_q=0.2, pairwise_query_coverage=0.4))
    assert ev["category"] == 2
    ev2 = evaluate_evidence(_base(hmm_score_bits=20.0, hmm_coverage=0.3))
    assert ev2["category"] == 2
    # resolution-limited signal is inconclusive -> category 2, flagged
    inc = evaluate_evidence(_base(hmm_score_bits=60.0, hmm_coverage=0.5, hmm_p=1 / 1000, hmm_q=0.4, hmm_at_resolution_floor=True))
    assert inc["category"] == 2
    assert inc["inconclusive_resolution"] is True


def test_category_3_requires_fdr_significance_from_either_method():
    rec = _base(hmm_p=0.001, hmm_q=0.02, hmm_coverage=0.3, hmm_score_bits=60.0)
    ev = evaluate_evidence(rec)
    assert ev["category"] == 3
    assert ev["hmm_significant"] and not ev["pairwise_significant"]
    # coverage below threshold downgrades
    ev_low = evaluate_evidence(dict(rec, hmm_coverage=0.10))
    assert ev_low["category"] < 3
    # pairwise alone can also support category 3
    ev_pair = evaluate_evidence(_base(pairwise_p=0.002, pairwise_q=0.03, pairwise_query_coverage=0.4, pairwise_score=80))
    assert ev_pair["category"] == 3 and ev_pair["pairwise_significant"]


def test_category_4_requires_independent_evidence_not_similarity_alone():
    # two sequence-similarity methods together are NOT independent evidence
    both_methods = _base(hmm_p=0.001, hmm_q=0.02, hmm_coverage=0.5, hmm_score_bits=100.0, pairwise_p=0.002, pairwise_q=0.03, pairwise_query_coverage=0.5, pairwise_score=200, in_erv_context=True)
    ev = evaluate_evidence(both_methods)
    assert ev["category"] == 3, "ERV context alone without cross-species evidence cannot give category 4"
    assert ev["independent_lines_of_evidence"] == 2  # sequence_statistics + genomic_annotation_context
    # cross-species alone without annotation context also stays category 3
    ev2 = evaluate_evidence(dict(both_methods, in_erv_context=False, cross_species_status="supported_ancestral_consistent", cross_species_support=True))
    assert ev2["category"] == 3
    # both independent sources -> category 4
    ev3 = evaluate_evidence(dict(both_methods, cross_species_status="supported_ancestral_consistent", cross_species_support=True))
    assert ev3["category"] == 4
    assert "ortholog_window_cross_species" in ev3["independent_evidence_sources"]
    # old permissive boolean flag without the new status is not accepted when status is not supported
    ev4 = evaluate_evidence(dict(both_methods, cross_species_status="not_detected_in_ortholog_windows", cross_species_support=True))
    assert ev4["category"] == 3
    # a cross-species status that is not supported cannot give category 4 even with support=True legacy flag
    assert ev4["cross_species_support"] is False


def test_category_5_requires_curated_match_and_intact_domain_not_similarity():
    base4 = _base(hmm_p=0.001, hmm_q=0.02, hmm_coverage=0.6, hmm_score_bits=120.0, in_erv_context=True, cross_species_status="supported_ancestral_consistent", cross_species_support=True)
    assert evaluate_evidence(base4)["category"] == 4
    # similarity alone (even with two methods and strong scores) never gives category 5
    strong_similarity = dict(base4, pairwise_p=0.001, pairwise_q=0.01, pairwise_query_coverage=0.9, pairwise_score=3000)
    assert evaluate_evidence(strong_similarity)["category"] == 4
    rec5 = dict(strong_similarity, curated_external_match=True, domain_intact=True)
    ev5 = evaluate_evidence(rec5)
    assert ev5["category"] == 5
    assert evaluate_evidence(dict(rec5, curated_external_match=False))["category"] == 4
    assert evaluate_evidence(dict(rec5, domain_intact=False))["category"] == 4


def test_composition_bias_penalty_and_alternatives():
    rec = _base(pairwise_p=0.005, pairwise_q=0.01, pairwise_query_coverage=0.5, pairwise_score=80, hmm_score_bits=0.0, low_complexity_fraction=0.8, pairwise_z=1.0)
    ev = evaluate_evidence(rec)
    assert ev["composition_biased"]
    assert not ev["pairwise_significant"]
    assert ev["category"] == 2
    assert evaluate_evidence(dict(rec, pairwise_z=5.0))["pairwise_significant"]
    alts = alternative_explanations(rec)
    assert any("Low-complexity" in a for a in alts)
    plain = alternative_explanations(_base())
    assert len(plain) >= 2
