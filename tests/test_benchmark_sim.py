"""Tests for benchmark metrics, bundled benchmark/simulation outputs and figure/export helpers."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from fossiltrace.benchmark import _bootstrap_ci, average_precision_score, classification_metrics, confusion_counts, fit_logistic, predict_logistic, roc_auc_score
from fossiltrace.config import Config
from fossiltrace.dashboard.common import alignment_text, _html_escape


def test_classification_metrics_perfect_separation():
    y = np.array([1, 1, 1, 0, 0, 0])
    s = np.array([9.0, 8.0, 7.0, 2.0, 1.0, 0.5])
    d = s >= 5.0
    m = classification_metrics(y, s, d)
    assert m["roc_auc"] == 1.0
    assert m["pr_auc"] == 1.0
    assert m["sensitivity"] == 1.0 and m["specificity"] == 1.0
    assert m["precision"] == 1.0 and m["recall"] == 1.0 and m["f1"] == 1.0
    assert m["false_positive_rate"] == 0.0
    assert m["accuracy"] == 1.0
    assert (m["tp"], m["fp"], m["tn"], m["fn"]) == (3, 0, 3, 0)
    assert m["roc_auc_ci_low"] <= 1.0 <= m["roc_auc_ci_high"] + 1e-9
    assert m["sensitivity_ci_low"] <= 1.0 and m["fpr_ci_low"] >= 0.0


def test_classification_metrics_errors_and_partial():
    y = np.array([1, 1, 0, 0])
    s = np.array([0.9, 0.2, 0.8, 0.1])
    d = np.array([True, False, True, False])
    m = classification_metrics(y, s, d)
    assert m["tp"] == 1 and m["fp"] == 1 and m["fn"] == 1 and m["tn"] == 1
    assert m["sensitivity"] == 0.5 and m["specificity"] == 0.5
    assert m["precision"] == 0.5 and m["f1"] == 0.5
    assert m["false_positive_rate"] == 0.5
    assert 0.0 < m["roc_auc"] < 1.0
    single = classification_metrics(np.array([1, 1]), np.array([1.0, 2.0]), np.array([True, True]))
    assert np.isnan(single["roc_auc"])
    assert single["sensitivity"] == 1.0


def test_bootstrap_ci_bounds():
    rng = np.random.default_rng(0)
    y = np.array([1] * 30 + [0] * 30)
    s = np.concatenate([rng.normal(2, 1, 30), rng.normal(0, 1, 30)])
    lo, hi = _bootstrap_ci(roc_auc_score, y, s, n_boot=150)
    assert 0.5 < lo <= hi <= 1.0


def test_bundled_benchmark_results_present_and_consistent():
    root = Path(Config().results_dir).parent / "benchmark"
    summary = json.loads((root / "benchmark_summary.json").read_text(encoding="utf-8"))
    assert summary["mode"] == "benchmark"
    metrics = pd.read_csv(root / "benchmark_metrics.csv")
    assert {"profile_hmm", "pairwise_sw", "integrated"} <= set(metrics["method"])
    pooled = metrics[metrics["family"] == "ALL_POOLED"]
    assert len(pooled) == 3
    for col in ["roc_auc", "pr_auc", "sensitivity", "specificity", "precision", "recall", "f1", "false_positive_rate", "accuracy", "roc_auc_ci_low", "roc_auc_ci_high"]:
        assert col in metrics.columns, col
    for _, row in pooled.iterrows():
        assert 0.0 <= row["roc_auc"] <= 1.0
        assert row["roc_auc_ci_low"] <= row["roc_auc"] + 1e-9
        assert 0.0 <= row["sensitivity"] <= 1.0 and 0.0 <= row["specificity"] <= 1.0
    scores = pd.read_csv(root / "benchmark_scores.csv")
    # family-level leakage audit: only included test positives are scored; negatives are
    # 10 globin + 2 shuffled/reversed decoys per positive + 10 low-complexity + 10 random
    assert (scores["partition"] == "test").all()
    assert summary["leakage_audit"]["n_included"] == int(scores["label"].sum())
    per_fam = scores.groupby("family").agg(n=("label", "size"), pos=("label", "sum"))
    for fam, row in per_fam.iterrows():
        assert int(row["n"]) == 30 + 3 * int(row["pos"]), fam
    assert set(scores["control_set"]) >= {"heldout_positive", "globin", "shuffled", "reversed", "lowcomplexity", "random"}
    assert (root / "benchmark_leakage_audit.csv").exists()
    assert (root / "benchmark_training_profiles.json").exists()
    audit = pd.read_csv(root / "benchmark_leakage_audit.csv")
    assert {"related_to_training", "included_in_test", "max_identity_to_training"} <= set(audit.columns)
    # no included test sequence is related to training at the stated thresholds
    inc = audit[audit["included_in_test"]]
    assert not ((inc["max_identity_to_training"] >= inc["identity_threshold"]) & (inc["query_coverage_at_max_identity"] >= inc["coverage_threshold"])).any()
    diag = json.loads((root / "benchmark_training_profiles.json").read_text(encoding="utf-8"))
    assert "NOT built by Pfam" in diag["method_note"] or "not built by Pfam" in diag["method_note"].lower() or "Training-only" in diag["method_note"]
    deg = pd.read_csv(root / "benchmark_degradation_summary.csv")
    assert set(deg["degradation"]) >= {"substitution", "indel", "insertion", "deletion", "low_complexity_insertion", "truncation", "fragmentation"}
    dna = pd.read_csv(root / "benchmark_dna_summary.csv")
    assert len(dna) >= 1 and {"hmm_sensitivity", "pairwise_sensitivity", "integrated_sensitivity"} <= set(dna.columns)
    assert summary["calibration"].get("method")
    assert summary["calibration"].get("brier_score") is not None
    assert any("not biological validation" in lim for lim in summary["limitations"])
    assert (root / "figures" / "benchmark_overview.png").exists()
    assert (root / "manifest.json").exists()


def test_bundled_simulation_results_present_and_consistent():
    root = Path(Config().results_dir).parent / "simulation"
    summary = json.loads((root / "summary.json").read_text(encoding="utf-8"))
    assert summary["mode"] == "synthetic_simulation"
    assert "not biological validation" in summary["note"]
    res = pd.read_csv(root / "simulation_results.csv")
    assert len(res) > 50
    assert set(res["level"]) == {"protein", "dna_six_frame"}
    assert set(res["condition"]) >= {"substitution", "truncation", "fragmentation", "substitutions+frameshifts"}
    for col in ["detected_hmm", "detected_pairwise", "detected_integrated", "hmm_bits", "pairwise_score", "seed"]:
        assert col in res.columns
    sdf = pd.read_csv(root / "simulation_summary.csv")
    for col in ["hmm_detection_rate", "pairwise_detection_rate", "integrated_detection_rate", "n"]:
        assert col in sdf.columns
        assert sdf[col].between(0, 1).all() if col != "n" else (sdf[col] > 0).all()
    assert (root / "figures" / "simulation_detection.png").exists()
    assert (root / "manifest.json").exists()
    man = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    assert man["category"] == "simulation"


def test_dashboard_text_helpers():
    q = "MKTAYIAKQRQ"
    r = "MKTAYIAKQ-Q"
    txt = alignment_text(q, r, width=5)
    assert "MKTAY" in txt and "|" in txt
    assert _html_escape("<b>&") == "&lt;b&gt;&amp;"
