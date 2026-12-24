"""Independent benchmarking of homology detection on biological controls and synthetic degradation.

Positive controls: held-out Pfam/UniProt family members (not in the seed reference set).
Negative controls: unrelated globin proteins, composition-preserving shuffled positives,
reversed positives, synthetic low-complexity sequences and uniform random sequences.
Synthetic degradation is kept separate from biological benchmark results everywhere.
"""
from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd

from . import __version__
from .config import Config, get_logger
from .experiments import ExperimentStore, create_manifest, database_versions, finalize_manifest
from .experiments import new_experiment_id
from .genome import low_complexity_fraction, parse_fasta
from .hmm import score_profile
from .references import ReferenceLibrary, ReferenceProtein
from .simulation import best_pairwise_vs_family, degrade_protein, detect_dna_sequence, detect_protein_sequence, load_benchmark_reference_data, mutate_dna, protein_to_dna
from .statistics import shuffle_sequence
from .utils import utc_now, write_json

LOG = get_logger("fossiltrace.benchmark")
ProgressCb = Callable[[float, str], None] | None


# ---------------------------------------------------------------------------
# Metric helpers
# ---------------------------------------------------------------------------

def _bootstrap_ci(metric_fn: Callable[[np.ndarray, np.ndarray], float], y: np.ndarray, s: np.ndarray, n_boot: int = 400, seed: int = 7) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    vals = []
    n = len(y)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        try:
            v = metric_fn(y[idx], s[idx])
            if np.isfinite(v):
                vals.append(v)
        except Exception:
            continue
    if not vals:
        return (float("nan"), float("nan"))
    return (float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975)))


def roc_auc_score(y_true: Any, scores: Any) -> float:
    """Rank-based ROC-AUC with mid-ranks for ties (no external ML dependency)."""
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(scores, dtype=float)
    pos = y == 1
    n1 = int(pos.sum())
    n0 = int((~pos).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    order = np.argsort(s, kind="mergesort")
    sorted_s = s[order]
    ranks = np.empty(len(s), dtype=float)
    i = 0
    n = len(s)
    while i < n:
        j = i
        while j + 1 < n and sorted_s[j + 1] == sorted_s[i]:
            j += 1
        ranks[order[i : j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return float((ranks[pos].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def average_precision_score(y_true: Any, scores: Any) -> float:
    """Average precision (step-wise PR-AUC) with ties handled as equal thresholds."""
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(scores, dtype=float)
    P = int((y == 1).sum())
    if P == 0:
        return float("nan")
    order = np.argsort(-s, kind="mergesort")
    y_sorted = y[order]
    s_sorted = s[order]
    tp = np.cumsum(y_sorted == 1)
    distinct = np.where(np.diff(s_sorted) != 0)[0]
    idx = np.r_[distinct, len(s_sorted) - 1]
    tp_at = tp[idx].astype(float)
    prec = tp_at / (idx + 1.0)
    rec = tp_at / P
    rec_prev = np.r_[0.0, rec[:-1]]
    return float(np.sum((rec - rec_prev) * prec))


def confusion_counts(y_true: Any, decisions: Any) -> tuple[int, int, int, int]:
    y = np.asarray(y_true, dtype=int)
    d = np.asarray(decisions, dtype=bool)
    tp = int(np.sum((d == 1) & (y == 1)))
    fp = int(np.sum((d == 1) & (y == 0)))
    fn = int(np.sum((d == 0) & (y == 1)))
    tn = int(np.sum((d == 0) & (y == 0)))
    return tn, fp, fn, tp


def fit_logistic(X: Any, y: Any, l2: float = 1e-3, max_iter: int = 60) -> dict[str, Any]:
    """Ridge-stabilised logistic regression by Newton-IRLS (numpy only)."""
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    y = np.asarray(y, dtype=float)
    mean = X.mean(axis=0)
    sd = X.std(axis=0)
    sd[sd == 0] = 1.0
    Xs = (X - mean) / sd
    Xd = np.column_stack([np.ones(len(Xs)), Xs])
    w = np.zeros(Xd.shape[1])
    pen = np.r_[0.0, np.ones(Xd.shape[1] - 1)] * l2
    for _ in range(max_iter):
        z = np.clip(Xd @ w, -30, 30)
        p = 1.0 / (1.0 + np.exp(-z))
        W = np.clip(p * (1.0 - p), 1e-8, None)
        grad = Xd.T @ (p - y) + pen * w
        H = Xd.T @ (Xd * W[:, None]) + np.diag(pen + 1e-9)
        try:
            step = np.linalg.solve(H, grad)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(H, grad, rcond=None)[0]
        w = w - step
        if float(np.max(np.abs(step))) < 1e-8:
            break
    return {"w": w, "mean": mean, "sd": sd}


def predict_logistic(model: dict[str, Any], X: Any) -> np.ndarray:
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    Xs = (X - model["mean"]) / model["sd"]
    z = np.clip(model["w"][0] + Xs @ model["w"][1:], -30, 30)
    return 1.0 / (1.0 + np.exp(-z))


def classification_metrics(y_true: np.ndarray, scores: np.ndarray, decisions: np.ndarray) -> dict[str, Any]:
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(scores, dtype=float)
    d = np.asarray(decisions, dtype=bool)
    out: dict[str, Any] = {}
    if len(set(y.tolist())) >= 2:
        out["roc_auc"] = float(roc_auc_score(y, s))
        out["pr_auc"] = float(average_precision_score(y, s))
        lo, hi = _bootstrap_ci(lambda yy, ss: roc_auc_score(yy, ss), y, s)
        out["roc_auc_ci_low"], out["roc_auc_ci_high"] = lo, hi
        lo, hi = _bootstrap_ci(lambda yy, ss: average_precision_score(yy, ss), y, s)
        out["pr_auc_ci_low"], out["pr_auc_ci_high"] = lo, hi
    else:
        out.update({"roc_auc": float("nan"), "pr_auc": float("nan"), "roc_auc_ci_low": float("nan"), "roc_auc_ci_high": float("nan"), "pr_auc_ci_low": float("nan"), "pr_auc_ci_high": float("nan")})
    tn, fp, fn, tp = confusion_counts(y, d)
    sens = tp / (tp + fn) if (tp + fn) else float("nan")
    spec = tn / (tn + fp) if (tn + fp) else float("nan")
    prec = tp / (tp + fp) if (tp + fp) else float("nan")
    f1 = 2 * prec * sens / (prec + sens) if (prec + sens) and np.isfinite(prec) and np.isfinite(sens) else float("nan")
    fpr = fp / (fp + tn) if (fp + tn) else float("nan")
    acc = (tp + tn) / max(1, len(y))
    out.update(
        {
            "n_positive": int((y == 1).sum()),
            "n_negative": int((y == 0).sum()),
            "tp": int(tp), "fp": int(fp), "tn": int(tn), "fn": int(fn),
            "sensitivity": float(sens), "recall": float(sens), "specificity": float(spec),
            "precision": float(prec), "f1": float(f1), "false_positive_rate": float(fpr), "accuracy": float(acc),
        }
    )
    lo, hi = _bootstrap_ci(lambda yy, dd: float(np.mean((dd == 1) & (yy == 1)) / max(1, np.sum(yy == 1))), y, d.astype(float))
    out["sensitivity_ci_low"], out["sensitivity_ci_high"] = lo, hi
    lo, hi = _bootstrap_ci(lambda yy, dd: float(np.sum((dd == 1) & (yy == 0)) / max(1, np.sum(yy == 0))), y, d.astype(float))
    out["fpr_ci_low"], out["fpr_ci_high"] = lo, hi
    return out


def _low_complexity_sequences(n: int, length: int, rng: np.random.Generator) -> list[str]:
    units = ["AQ", "PA", "GS", "KE", "ST", "QP", "LAL", "PEST", "GPG", "TAA", "NPN"]
    out = []
    for _ in range(n):
        unit = units[int(rng.integers(0, len(units)))]
        s = (unit * (length // len(unit) + 1))[:length]
        out.append(s)
    return out


# ---------------------------------------------------------------------------
# Main benchmark
# ---------------------------------------------------------------------------

def run_benchmark(
    cfg: Config | None = None,
    options: dict[str, Any] | None = None,
    mirror: bool = True,
    progress: ProgressCb = None,
) -> dict[str, Any]:
    cfg = cfg or Config()
    cfg.ensure_dirs()
    options = options or {}
    store = ExperimentStore(cfg)
    eid, exp_dir = store.create("benchmark", prefix="bench")
    out_dir = exp_dir / "outputs"
    library = ReferenceLibrary.from_builtin(cfg.data_dir)
    data = load_benchmark_reference_data(cfg)
    positives_by_family = data["positives"]
    globin = data["negatives"]
    if not positives_by_family:
        raise ValueError("No held-out positive controls found in data/builtin/benchmark")
    families = sorted(positives_by_family)

    steps = [
        "Load held-out positives, unrelated globin negatives, shuffled/reversed/low-complexity/random controls",
        "Derive per-family empirical detection thresholds (95th percentile of negative-control scores)",
        "Biological classification benchmark: profile-HMM, pairwise SW, integrated score; ROC-AUC, PR-AUC, threshold metrics with bootstrap CIs",
        "Leave-one-family-out logistic calibration of the integrated score (Brier score, reliability bins)",
        "Synthetic protein-level degradation (substitutions, indels, truncation, fragmentation)",
        "Synthetic DNA-level degradation with frameshift indels, premature stops and six-frame translation",
        "Save separate biological and synthetic benchmark tables and manifest",
    ]
    manifest = create_manifest(
        eid,
        "benchmark",
        "Independent benchmark: held-out biological controls and synthetic degradation",
        [{"name": f"positives_{fam}", "path": f"benchmark/positives_{fam}.fasta", "sha256": ""} for fam in families],
        {"families": families, "seed_master": cfg.random_seed, **(options or {})},
        ["Pfam/InterPro + UniProt held-out family members", "globin unrelated proteins (UniProt)", "composition-preserving shuffles, reversed, low-complexity and random synthetic controls"],
        database_versions(cfg, library.meta),
        {
            "positive_controls": "Held-out UniProt members of each Pfam family, excluded from the seed reference proteins used for pairwise alignment. NOTE: the Pfam profile HMM was built by Pfam from seed and full family members, so profile-HMM sensitivity is optimistically biased and is reported as such.",
            "thresholds": "Per-family 95th percentile of negative-control scores (empirical)",
            "confidence_intervals": "non-parametric bootstrap (400 resamples)",
            "synthetic": "Synthetic degradation tests algorithmic behaviour only; it is not biological validation.",
        },
        steps,
        status="running",
    )
    store.save_manifest("benchmark", eid, manifest)
    start_seed = cfg.random_seed
    rows_metrics: list[dict[str, Any]] = []
    rows_scores: list[dict[str, Any]] = []
    rows_deg: list[dict[str, Any]] = []
    rows_dna: list[dict[str, Any]] = []
    thresholds_by_family: dict[str, dict[str, float]] = {}
    try:
        rng_master = np.random.default_rng(start_seed)
        if progress:
            progress(0.03, "Building biological control sets")
        # ---------------- biological classification benchmark
        for fam in families:
            positives = positives_by_family[fam]
            model = library.models.get(fam)
            refs = library.proteins_for_family(fam)
            pos_records: list[tuple[str, str, int]] = [(pid, seq, 1) for pid, seq in positives]
            neg_records: list[tuple[str, str, int]] = []
            for pid, seq in globin:
                neg_records.append((f"globin:{pid}", seq, 0))
            for i, (pid, seq) in enumerate(positives):
                neg_records.append((f"shuffled:{pid}:{i}", shuffle_sequence(seq, rng_master), 0))
                neg_records.append((f"reversed:{pid}:{i}", seq[::-1], 0))
            median_len = int(np.median([len(s) for _, s in positives])) if positives else 300
            lc_seqs = _low_complexity_sequences(10, median_len, rng_master)
            for i, s in enumerate(lc_seqs):
                neg_records.append((f"lowcomplexity:{i}", s, 0))
            for i in range(10):
                rnd = "".join("ACDEFGHIKLMNPQRSTVWY"[int(x)] for x in rng_master.integers(0, 20, size=median_len))
                neg_records.append((f"random:{i}", rnd, 0))
            # score all
            def score_seq(seq: str) -> dict[str, Any]:
                hb = float(score_profile(model, seq, traceback=False)["score_bits"]) if model is not None else 0.0
                ps, pref, pid = best_pairwise_vs_family(seq, refs) if refs else (0, "", 0.0)
                return {"hmm_bits": hb, "pairwise_score": float(ps), "pairwise_ref": pref, "pairwise_pct_identity": pid, "low_complexity_fraction": low_complexity_fraction(seq)}
            pos_scored = [(pid, score_seq(seq)) for pid, seq, _ in pos_records]
            neg_scored = [(pid, score_seq(seq)) for pid, seq, _ in neg_records]
            neg_hmm = np.array([s["hmm_bits"] for _, s in neg_scored])
            neg_pair = np.array([s["pairwise_score"] for _, s in neg_scored])
            hmm_thr = float(np.quantile(neg_hmm, 0.95))
            pair_thr = float(np.quantile(neg_pair, 0.95))
            # guard against pathological zero thresholds
            hmm_thr = max(hmm_thr, 1.0)
            pair_thr = max(pair_thr, 1.0)
            thresholds_by_family[fam] = {"hmm": hmm_thr, "pairwise": pair_thr}
            def integrated(sc: dict[str, Any]) -> float:
                return 0.5 * (sc["hmm_bits"] / hmm_thr) + 0.5 * (sc["pairwise_score"] / pair_thr) - 0.5 * sc["low_complexity_fraction"]
            for tag, scored in [("positive", pos_scored), ("negative", neg_scored)]:
                for pid, sc in scored:
                    rows_scores.append(
                        {
                            "family": fam,
                            "control_set": pid.split(":")[0] if ":" in pid else "heldout_positive",
                            "label": 1 if tag == "positive" else 0,
                            "sequence_id": pid,
                            "length": len(dict([(p, s) for p, s, _ in pos_records] + [(p, s) for p, s, _ in neg_records]).get(pid, "")),
                            "hmm_bits": round(sc["hmm_bits"], 3),
                            "pairwise_score": round(sc["pairwise_score"], 2),
                            "pairwise_pct_identity": round(float(sc["pairwise_pct_identity"]), 2),
                            "low_complexity_fraction": round(sc["low_complexity_fraction"], 4),
                            "integrated_score": round(float(integrated(sc)), 4),
                            "threshold_hmm": round(hmm_thr, 3),
                            "threshold_pairwise": round(pair_thr, 2),
                        }
                    )
            y = np.array([1] * len(pos_scored) + [0] * len(neg_scored))
            for method, key, dec in [
                ("profile_hmm", "hmm_bits", [s["hmm_bits"] >= hmm_thr for _, s in pos_scored] + [s["hmm_bits"] >= hmm_thr for _, s in neg_scored]),
                ("pairwise_sw", "pairwise_score", [s["pairwise_score"] >= pair_thr for _, s in pos_scored] + [s["pairwise_score"] >= pair_thr for _, s in neg_scored]),
                ("integrated", "integrated_score", [integrated(s) >= 1.0 for _, s in pos_scored] + [integrated(s) >= 1.0 for _, s in neg_scored]),
            ]:
                if method == "integrated":
                    s = np.array([integrated(sc) for _, sc in pos_scored] + [integrated(sc) for _, sc in neg_scored])
                else:
                    s = np.array([sc[key] for _, sc in pos_scored] + [sc[key] for _, sc in neg_scored])
                m = classification_metrics(y, s, np.array(dec, dtype=bool))
                rows_metrics.append({"family": fam, "method": method, **m})
            if progress:
                progress(0.05 + 0.2 * (families.index(fam) + 1) / len(families), f"Biological benchmark: {fam}")

        # pooled (micro) metrics across families
        scores_df = pd.DataFrame(rows_scores)
        for method, key, thr_key in [("profile_hmm", "hmm_bits", "threshold_hmm"), ("pairwise_sw", "pairwise_score", "threshold_pairwise"), ("integrated", "integrated_score", None)]:
            y = scores_df["label"].to_numpy()
            s = scores_df[key].to_numpy()
            if thr_key:
                # family-specific threshold: normalise by threshold
                s_norm = scores_df[key] / scores_df[thr_key]
                dec = s_norm.to_numpy() >= 1.0
                s_use = s_norm.to_numpy()
            else:
                dec = s >= 1.0
                s_use = s
            m = classification_metrics(y, s_use, dec)
            rows_metrics.append({"family": "ALL_POOLED", "method": method, **m})

        # ---------------- leave-one-family-out calibration
        rows_calib: list[dict[str, Any]] = []
        try:
            for fam in families:
                train = scores_df[scores_df["family"] != fam]
                test = scores_df[scores_df["family"] == fam]
                Xtr = np.column_stack([train["integrated_score"].to_numpy(), train["low_complexity_fraction"].to_numpy()])
                Xte = np.column_stack([test["integrated_score"].to_numpy(), test["low_complexity_fraction"].to_numpy()])
                lr = fit_logistic(Xtr, train["label"].to_numpy())
                prob = predict_logistic(lr, Xte)
                for pid, ptrue, pprob in zip(test["sequence_id"], test["label"], prob):
                    rows_calib.append({"family": fam, "sequence_id": pid, "true_label": int(ptrue), "predicted_probability": float(pprob)})
            calib_df = pd.DataFrame(rows_calib)
            brier = float(np.mean((calib_df["predicted_probability"] - calib_df["true_label"]) ** 2))
            bins = pd.qcut(calib_df["predicted_probability"], q=4, duplicates="drop")
            reliability = calib_df.groupby(bins, observed=True).agg(n=("true_label", "size"), mean_predicted=("predicted_probability", "mean"), observed_frequency=("true_label", "mean")).reset_index(drop=True)
            reliability.insert(0, "bin", range(1, len(reliability) + 1))
            reliability["brier_score_overall"] = brier
            reliability.to_csv(out_dir / "benchmark_calibration.csv", index=False)
            calibration_summary = {"brier_score": round(brier, 5), "method": "leave-one-family-out logistic calibration on integrated_score + low_complexity_fraction", "n": int(len(calib_df)), "reliability_bins": reliability.to_dict(orient="records")}
        except Exception as exc:  # noqa: BLE001
            LOG.warning("Calibration failed: %s", exc)
            calibration_summary = {"error": str(exc)}

        # ---------------- synthetic protein-level degradation
        if progress:
            progress(0.3, "Synthetic protein-level degradation benchmark")
        seeds = [101, 202]
        for fam in families:
            positives = positives_by_family[fam][:8]
            model = library.models.get(fam)
            refs = library.proteins_for_family(fam)
            thr = {"hmm": thresholds_by_family[fam]["hmm"], "pairwise": thresholds_by_family[fam]["pairwise"], "integrated_components": (thresholds_by_family[fam]["hmm"], thresholds_by_family[fam]["pairwise"])}
            for rate in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]:
                for seed in seeds:
                    for pid, seq in positives:
                        rng = np.random.default_rng(seed + int(rate * 100))
                        deg = degrade_protein(seq, substitution_rate=rate, rng=rng)[0]
                        d = detect_protein_sequence(deg, model, refs, thr)
                        rows_deg.append({"family": fam, "degradation": "substitution", "parameter": rate, "seed": seed, "sequence_id": pid, **d})
            for indel_rate in [0.02, 0.05]:
                for seed in seeds:
                    for pid, seq in positives:
                        rng = np.random.default_rng(seed + int(indel_rate * 1000))
                        deg = degrade_protein(seq, substitution_rate=0.3, indel_rate=indel_rate, rng=rng)[0]
                        d = detect_protein_sequence(deg, model, refs, thr)
                        rows_deg.append({"family": fam, "degradation": "indel", "parameter": indel_rate, "seed": seed, "sequence_id": pid, **d})
            for keep in [0.7, 0.5, 0.35]:
                for seed in seeds:
                    for pid, seq in positives:
                        rng = np.random.default_rng(seed + int(keep * 100))
                        deg = degrade_protein(seq, substitution_rate=0.25, truncation=keep, rng=rng)[0]
                        d = detect_protein_sequence(deg, model, refs, thr)
                        rows_deg.append({"family": fam, "degradation": "truncation", "parameter": keep, "seed": seed, "sequence_id": pid, **d})
            for pieces in [2, 3]:
                for seed in seeds:
                    for pid, seq in positives:
                        rng = np.random.default_rng(seed + pieces * 31)
                        parts = degrade_protein(seq, substitution_rate=0.25, fragment_pieces=pieces, rng=rng)
                        best = {"hmm_bits": 0.0, "pairwise_score": 0.0, "integrated_score": 0.0, "detected_hmm": False, "detected_pairwise": False, "detected_integrated": False, "low_complexity_fraction": 0.0}
                        for part in parts:
                            d = detect_protein_sequence(part, model, refs, thr)
                            for k in ("detected_hmm", "detected_pairwise", "detected_integrated"):
                                best[k] = best[k] or d[k]
                            for k in ("hmm_bits", "pairwise_score", "integrated_score"):
                                best[k] = max(best[k], d[k])
                        rows_deg.append({"family": fam, "degradation": "fragmentation", "parameter": float(pieces), "seed": seed, "sequence_id": pid, **best})
            if progress:
                progress(0.3 + 0.4 * (families.index(fam) + 1) / len(families), f"Synthetic protein degradation: {fam}")

        # ---------------- synthetic DNA-level benchmark (six-frame / frameshifts)
        if progress:
            progress(0.75, "Synthetic DNA-level frameshift benchmark")
        for fam in families:
            positives = positives_by_family[fam][:4]
            model = library.models.get(fam)
            refs = library.proteins_for_family(fam)
            thr = {"hmm": thresholds_by_family[fam]["hmm"], "pairwise": thresholds_by_family[fam]["pairwise"], "integrated_components": (thresholds_by_family[fam]["hmm"], thresholds_by_family[fam]["pairwise"])}
            conditions = [
                ("control", 0.0, 0, 0.0, 1.0, 1),
                ("substitutions_2pct", 0.02, 0, 0.0, 1.0, 1),
                ("frameshift_2", 0.01, 2, 0.0, 1.0, 1),
                ("frameshift_6", 0.01, 6, 0.0, 1.0, 1),
                ("premature_stops", 0.01, 0, 0.02, 1.0, 1),
                ("truncation_60pct", 0.01, 0, 0.0, 0.6, 1),
                ("fragmented_2", 0.01, 0, 0.0, 1.0, 2),
            ]
            for cname, subst, fs, stopr, trunc, pieces in conditions:
                for seed in [7, 13]:
                    for pid, seq in positives:
                        rng = np.random.default_rng(seed + 3000 + fs * 17 + int(subst * 1000))
                        dna = protein_to_dna(seq, rng)
                        if trunc < 1.0:
                            dna = dna[: max(60, int(len(dna) * trunc))]
                        if pieces > 1:
                            cut = len(dna) // 2
                            constructs = [dna[:cut], dna[cut:]]
                        else:
                            constructs = [mutate_dna(dna, subst_rate=subst, frameshift_count=fs, stop_introduction_rate=stopr, rng=rng)]
                        best = {"hmm_bits": 0.0, "pairwise_score": 0.0, "integrated_score": 0.0, "detected_hmm": False, "detected_pairwise": False, "detected_integrated": False, "frames_used": [], "n_fragments": 0}
                        for c in constructs:
                            d = detect_dna_sequence(c, model, refs, thr, min_aa=30)
                            best["n_fragments"] += int(d.get("n_fragments", 0))
                            best["frames_used"] = sorted(set(best["frames_used"]) | set(d.get("frames_used", [])))
                            for k in ("detected_hmm", "detected_pairwise", "detected_integrated"):
                                best[k] = best[k] or d[k]
                            for k in ("hmm_bits", "pairwise_score", "integrated_score"):
                                best[k] = max(best[k], d[k])
                        rows_dna.append({"family": fam, "condition": cname, "seed": seed, "sequence_id": pid, "substitution_rate": subst, "frameshift_count": fs, "stop_rate": stopr, "truncation": trunc, "pieces": pieces, **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in best.items() if k != "frames_used"}, "frames_used": ";".join(best["frames_used"])})
            if progress:
                progress(0.75 + 0.15 * (families.index(fam) + 1) / len(families), f"Synthetic DNA benchmark: {fam}")

        # ---------------- save tables
        metrics_df = pd.DataFrame(rows_metrics)
        metrics_df.to_csv(out_dir / "benchmark_metrics.csv", index=False)
        scores_df.to_csv(out_dir / "benchmark_scores.csv", index=False)
        deg_df = pd.DataFrame(rows_deg)
        deg_df.to_csv(out_dir / "benchmark_degradation.csv", index=False)
        dna_df = pd.DataFrame(rows_dna)
        dna_df.to_csv(out_dir / "benchmark_dna.csv", index=False)
        # synthetic summaries
        deg_summary = (
            deg_df.groupby(["family", "degradation", "parameter"])
            .agg(n=("detected_hmm", "size"), hmm_sensitivity=("detected_hmm", "mean"), pairwise_sensitivity=("detected_pairwise", "mean"), integrated_sensitivity=("detected_integrated", "mean"), mean_hmm_bits=("hmm_bits", "mean"), mean_pairwise_score=("pairwise_score", "mean"))
            .reset_index()
        )
        deg_summary.to_csv(out_dir / "benchmark_degradation_summary.csv", index=False)
        dna_summary = (
            dna_df.groupby(["family", "condition"])
            .agg(n=("detected_hmm", "size"), hmm_sensitivity=("detected_hmm", "mean"), pairwise_sensitivity=("detected_pairwise", "mean"), integrated_sensitivity=("detected_integrated", "mean"), mean_hmm_bits=("hmm_bits", "mean"), mean_fragments=("n_fragments", "mean"))
            .reset_index()
        )
        dna_summary.to_csv(out_dir / "benchmark_dna_summary.csv", index=False)

        # ---------------- figures
        try:
            _plot_benchmark(metrics_df, deg_summary, dna_summary, out_dir / "figures")
        except Exception as exc:  # noqa: BLE001
            LOG.warning("Benchmark figure failed: %s", exc)

        summary = {
            "experiment_id": eid,
            "mode": "benchmark",
            "created_utc": utc_now(),
            "elapsed_seconds": round(float(pd.Timestamp.utcnow().timestamp() - pd.Timestamp(manifest["created_utc"]).timestamp()), 2),
            "families": families,
            "thresholds_by_family": thresholds_by_family,
            "biological_metrics": rows_metrics,
            "pooled_metrics": {m: {k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in row.items() if k not in ("family", "method")} for m, row in [(r["method"], r) for r in rows_metrics if r["family"] == "ALL_POOLED"]},
            "calibration": calibration_summary,
            "synthetic_protein_summary": deg_summary.to_dict(orient="records"),
            "synthetic_dna_summary": dna_summary.to_dict(orient="records"),
            "counts": {"biological_sequences_scored": int(len(scores_df)), "degradation_replicates": int(len(deg_df)), "dna_constructs": int(len(dna_df))},
            "limitations": [
                "Pfam profile HMMs were built from family members, so profile-HMM sensitivity on held-out family members is optimistically biased (data leakage inherent to profile databases). Pairwise references come only from seed representatives, so the pairwise benchmark is leakage-free with respect to held-out positives.",
                "Synthetic degradation results are not biological validation.",
                "Negative controls include composition-preserving shuffles of positives; thresholds derived from them are composition-aware.",
                "Globin and held-out positives are single-domain (or full-length) proteins; performance on short degraded genomic fragments is expected to be lower and is tested by the synthetic benchmarks.",
            ],
        }
        write_json(out_dir / "benchmark_summary.json", summary)
        manifest = finalize_manifest(manifest, out_dir, status="completed")
        manifest["extra"]["summary"] = {"n_metrics_rows": int(len(metrics_df)), "n_synthetic_protein": int(len(deg_df)), "n_synthetic_dna": int(len(dna_df))}
        store.save_manifest("benchmark", eid, manifest)
        write_json(out_dir / "manifest.json", manifest)
        if mirror:
            mirror_dir = cfg.results_dir.parent / "benchmark"
            if mirror_dir.exists():
                shutil.rmtree(mirror_dir)
            mirror_dir.mkdir(parents=True, exist_ok=True)
            for p in out_dir.rglob("*"):
                if p.is_file():
                    rel = p.relative_to(out_dir)
                    (mirror_dir / rel).parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(p, mirror_dir / rel)
        if progress:
            progress(1.0, "Benchmark completed")
        return {"experiment_id": eid, "experiment_dir": str(exp_dir), "outputs_dir": str(out_dir), "summary": summary, "metrics": metrics_df, "scores": scores_df, "degradation": deg_df, "degradation_summary": deg_summary, "dna": dna_df, "dna_summary": dna_summary, "manifest": manifest}
    except Exception as exc:  # noqa: BLE001
        import traceback

        manifest = finalize_manifest(manifest, out_dir, status="failed", errors=[f"{type(exc).__name__}: {exc}"])
        manifest["extra"]["traceback"] = traceback.format_exc()
        store.save_manifest("benchmark", eid, manifest)
        raise


def _plot_benchmark(metrics_df: pd.DataFrame, deg_summary: pd.DataFrame, dna_summary: pd.DataFrame, fig_dir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_dir.mkdir(parents=True, exist_ok=True)
    pooled = metrics_df[metrics_df["family"] == "ALL_POOLED"]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8), dpi=150)
    methods = ["profile_hmm", "pairwise_sw", "integrated"]
    labels = ["Profile-HMM", "Pairwise SW", "Integrated"]
    colors = ["#4cc9f0", "#f4a261", "#7fd1c1"]
    x = np.arange(len(methods))
    aucs = [float(pooled[pooled["method"] == m]["roc_auc"].iloc[0]) if len(pooled[pooled["method"] == m]) else np.nan for m in methods]
    prs = [float(pooled[pooled["method"] == m]["pr_auc"].iloc[0]) if len(pooled[pooled["method"] == m]) else np.nan for m in methods]
    axes[0].bar(x - 0.18, aucs, width=0.36, label="ROC-AUC", color=colors)
    axes[0].bar(x + 0.18, prs, width=0.36, label="PR-AUC", color=colors, alpha=0.55)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, fontsize=8)
    axes[0].set_ylim(0, 1.05)
    axes[0].set_title("Held-out biological controls (pooled)", fontsize=9)
    axes[0].legend(fontsize=7)
    sub = deg_summary[deg_summary["degradation"] == "substitution"].groupby("parameter").agg(hmm=("hmm_sensitivity", "mean"), pair=("pairwise_sensitivity", "mean"), integ=("integrated_sensitivity", "mean")).reset_index()
    if len(sub):
        axes[1].plot(sub["parameter"] * 100, sub["hmm"], marker="o", label="Profile-HMM", color="#4cc9f0")
        axes[1].plot(sub["parameter"] * 100, sub["pair"], marker="o", label="Pairwise SW", color="#f4a261")
        axes[1].plot(sub["parameter"] * 100, sub["integ"], marker="o", label="Integrated", color="#7fd1c1")
    axes[1].set_ylim(-0.05, 1.05)
    axes[1].set_xlabel("Substitutions introduced (%)", fontsize=8)
    axes[1].set_ylabel("Sensitivity", fontsize=8)
    axes[1].set_title("Synthetic degradation (protein level)", fontsize=9)
    axes[1].legend(fontsize=7)
    for ax in axes:
        ax.set_facecolor("#0e141b")
        ax.tick_params(colors="#c9d1d9", labelsize=7)
        for sp in ax.spines.values():
            sp.set_color("#37414d")
        ax.xaxis.label.set_color("#c9d1d9")
        ax.yaxis.label.set_color("#c9d1d9")
        ax.title.set_color("#e6edf3")
    fig.patch.set_facecolor("#0e141b")
    fig.tight_layout()
    fig.savefig(fig_dir / "benchmark_overview.png", facecolor=fig.get_facecolor())
    fig.savefig(fig_dir / "benchmark_overview.svg", facecolor=fig.get_facecolor())
    plt.close(fig)
    # DNA summary figure
    if len(dna_summary):
        fig, ax = plt.subplots(figsize=(7.5, 3.6), dpi=150)
        piv = dna_summary.groupby("condition").agg(hmm=("hmm_sensitivity", "mean"), pair=("pairwise_sensitivity", "mean"), integ=("integrated_sensitivity", "mean"))
        piv.plot(kind="bar", ax=ax, color=["#4cc9f0", "#f4a261", "#7fd1c1"])
        ax.set_ylim(0, 1.05)
        ax.set_ylabel("Sensitivity (any retained fragment)", fontsize=8)
        ax.set_title("Synthetic DNA-level reading-frame disruption (six-frame translation)", fontsize=9)
        ax.legend(fontsize=7, labels=["Profile-HMM", "Pairwise SW", "Integrated"])
        ax.tick_params(axis="x", rotation=25, labelsize=7)
        ax.set_facecolor("#0e141b")
        ax.tick_params(colors="#c9d1d9")
        for sp in ax.spines.values():
            sp.set_color("#37414d")
        ax.xaxis.label.set_color("#c9d1d9")
        ax.yaxis.label.set_color("#c9d1d9")
        ax.title.set_color("#e6edf3")
        fig.patch.set_facecolor("#0e141b")
        fig.tight_layout()
        fig.savefig(fig_dir / "benchmark_dna.png", facecolor=fig.get_facecolor())
        fig.savefig(fig_dir / "benchmark_dna.svg", facecolor=fig.get_facecolor())
        plt.close(fig)
