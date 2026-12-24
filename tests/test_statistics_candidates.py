"""Tests for empirical statistics, null models, FDR correction and evidence categories."""
from __future__ import annotations

import math

import numpy as np
import pytest

from fossiltrace.candidates import CATEGORIES, alternative_explanations, evaluate_evidence
from fossiltrace.statistics import (
    benjamini_hochberg,
    bootstrap_ci,
    empirical_p,
    null_distribution,
    null_model_diagnostics,
    random_sequence,
    reversed_sequence,
    shuffle_sequence,
)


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


def test_empirical_p_formula_never_zero():
    null = [1.0, 2.0, 3.0] * 7  # n = 21
    res = empirical_p(2.0, null, tail_calibrate=False)
    # 2 null values >= 2.0 per triple * 7 = 14
    assert math.isclose(res["p_value"], (1 + 14) / (1 + 21))
    assert res["n_replicates"] == 21
    res0 = empirical_p(-100.0, null, tail_calibrate=False)
    assert res0["p_value"] == 1.0
    resmax = empirical_p(3.0, null, tail_calibrate=False)
    assert resmax["p_value"] == (1 + 7) / 22
    assert resmax["p_value"] > 0
    # observed far above null max: empirical bound is 1/(n+1) and never zero
    big = empirical_p(1000.0, null, tail_calibrate=False)
    assert big["p_value"] == pytest.approx(1 / 22)
    assert big["p_value"] > 0


def test_empirical_p_tail_calibration_active_only_above_null_max():
    rng = np.random.default_rng(0)
    null = rng.normal(10, 2, size=199)
    inside = empirical_p(float(null.max()) - 0.5, null, tail_calibrate=True)
    assert inside["p_method"] == "empirical"
    assert inside["p_tail"] is None or inside["p_method"] == "empirical"
    above = empirical_p(float(null.max()) + 15.0, null, tail_calibrate=True)
    assert above["p_method"] in ("gumbel_tail", "empirical")
    assert above["p_empirical"] == pytest.approx(1 / 200)
    assert 0 < above["p_value"] < 1 / 200
    degenerate = empirical_p(5.0, [1.0] * 30)
    assert degenerate["p_method"] == "empirical"
    assert degenerate["p_value"] == pytest.approx(1 / 31)


def test_empirical_p_edge_nulls():
    res = empirical_p(5.0, [])
    assert res["p_value"] == 1.0 and res["n_replicates"] == 0
    res_small = empirical_p(5.0, [1.0, 2.0])
    assert res_small["p_value"] > 0


def test_benjamini_hochberg_monotone_and_bounds():
    p = [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216, 0.222, 0.251, 0.269, 0.275, 0.34, 0.341, 0.384, 0.569, 0.594, 0.696, 0.762, 0.94, 0.942, 0.945, 0.956]
    q = benjamini_hochberg(p)
    assert len(q) == len(p)
    assert all(0 <= x <= 1 for x in q)
    # monotone in p order
    order = np.argsort(p)
    assert all(q[order[i]] <= q[order[i + 1]] + 1e-12 for i in range(len(p) - 1))
    # known BH result: first p=0.001 * 25 / 1 = 0.025
    assert q[0] == pytest.approx(0.025, rel=1e-3)
    assert benjamini_hochberg([]) == []
    assert all(x == 1.0 for x in benjamini_hochberg([1.0, 1.0]))


def test_null_distribution_reproducible_and_diagnostics():
    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    scorer = lambda s: float(sum(ord(c) for c in s) % 97) if False else float(s.count("L") * 2 + s.count("K"))
    n1 = null_distribution(seq, scorer, 20, seed=123)
    n2 = null_distribution(seq, scorer, 20, seed=123)
    assert n1 == n2
    assert len(n1) == 20
    n3 = null_distribution(seq, scorer, 20, seed=124)
    assert n1 != n3 or len(set(n1)) == 1
    diag = null_model_diagnostics(n1, observed=max(n1) + 5)
    assert diag["n"] == 20
    assert diag["max"] == max(n1)
    assert diag["sd"] >= 0
    assert diag["percentile"] == 100.0
    assert 0 < diag["empirical_tail_p"] <= 1.0


def test_bootstrap_ci():
    vals = list(np.linspace(1, 10, 50))
    ci = bootstrap_ci(vals, n_boot=200, seed=1)
    assert ci["ci_low"] <= ci["estimate"] <= ci["ci_high"]
    assert set(ci) >= {"estimate", "ci_low", "ci_high"}


# ---------------------------------------------------------------- evidence categories
def _base(**kw):
    rec = {
        "query_id": "q1",
        "pairwise_p": 0.5,
        "pairwise_q": 0.8,
        "hmm_q": 0.8,
        "pairwise_query_coverage": 0.0,
        "hmm_coverage": 0.0,
        "hmm_score_bits": 0.0,
        "low_complexity_fraction": 0.1,
        "pairwise_z": 0.0,
        "frame_intact": False,
        "in_erv_context": False,
        "cross_species_support": False,
        "curated_external_match": False,
        "domain_intact": False,
    }
    rec.update(kw)
    return rec


def test_category_1_uninformative():
    ev = evaluate_evidence(_base())
    assert ev["category"] == 1
    assert ev["category_label"] == CATEGORIES[1]
    assert not ev["pairwise_significant"] and not ev["hmm_significant"]
    assert ev["reason"]


def test_category_2_exploratory():
    ev = evaluate_evidence(_base(pairwise_p=0.03, pairwise_q=0.2, pairwise_query_coverage=0.4))
    assert ev["category"] == 2
    ev2 = evaluate_evidence(_base(hmm_score_bits=20.0, pairwise_query_coverage=0.3))
    assert ev2["category"] == 2


def test_category_3_statistically_supported():
    rec = _base(pairwise_p=0.005, pairwise_q=0.01, hmm_q=0.02, pairwise_query_coverage=0.4, hmm_coverage=0.3, hmm_score_bits=60.0)
    ev = evaluate_evidence(rec)
    assert ev["category"] == 3
    assert ev["pairwise_significant"] and ev["hmm_significant"]
    # coverage below threshold downgrades
    rec_low = dict(rec, pairwise_query_coverage=0.10)
    ev_low = evaluate_evidence(rec_low)
    assert ev_low["category"] < 3


def test_category_4_independently_supported():
    rec = _base(pairwise_p=0.005, pairwise_q=0.01, hmm_q=0.02, pairwise_query_coverage=0.4, hmm_coverage=0.3, hmm_score_bits=60.0, in_erv_context=True, cross_species_support=True, frame_intact=True)
    ev = evaluate_evidence(rec)
    assert ev["category"] == 4
    # missing one independent layer keeps category 3
    ev3 = evaluate_evidence(dict(rec, cross_species_support=False))
    assert ev3["category"] == 3


def test_category_5_requires_curated_match_and_intact_domain():
    rec = _base(pairwise_p=0.005, pairwise_q=0.01, hmm_q=0.02, pairwise_query_coverage=0.4, hmm_coverage=0.6, hmm_score_bits=120.0, in_erv_context=True, cross_species_support=True, curated_external_match=True, domain_intact=True)
    ev = evaluate_evidence(rec)
    assert ev["category"] == 5
    assert ev["category_label"] == CATEGORIES[5]
    assert evaluate_evidence(dict(rec, curated_external_match=False))["category"] == 4
    assert evaluate_evidence(dict(rec, domain_intact=False))["category"] == 4


def test_composition_bias_penalty_and_alternatives():
    rec = _base(pairwise_p=0.005, pairwise_q=0.01, hmm_q=0.02, pairwise_query_coverage=0.5, hmm_coverage=0.3, hmm_score_bits=60.0, low_complexity_fraction=0.8, pairwise_z=1.0)
    ev = evaluate_evidence(rec)
    assert ev["composition_biased"]
    assert not ev["pairwise_significant"]
    assert ev["category"] == 2
    high_z = dict(rec, pairwise_z=5.0)
    assert evaluate_evidence(high_z)["pairwise_significant"]
    alts = alternative_explanations(rec)
    assert any("Low-complexity" in a for a in alts)
    plain = alternative_explanations(_base())
    assert len(plain) >= 2
