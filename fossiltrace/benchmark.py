"""Independent benchmark with family-level separation (v1.1.0, corrected).

Changes from v1.0.0:
  * Primary profile-HMM scoring uses a profile built ONLY from training-partition
    sequences (FOSSILTRACE training-partition profile builder, see
    ``profile_build.py``). Pfam's full-family HMM is not used for the primary
    numbers because it contains family members related to the test positives.
  * Leakage audit: every held-out test positive is aligned against every
    training sequence of its family. Test sequences with >=40% identity over
    >=50% query coverage to any training sequence (near-duplicates) or identical
    accessions/sequences are EXCLUDED from the test partition and reported.
  * Pairwise reference set = training-partition proteins only.
  * The old leaky Pfam-HMM performance is reported separately in
    ``benchmark_reference_leaky.csv`` for comparison only.
  * Negative controls: unrelated globin proteins, composition-preserving
    shuffled decoys of the test positives, reversed positives, synthetic
    low-complexity sequences and uniform random sequences.
  * All metrics: ROC-AUC, PR-AUC, sensitivity/recall, specificity, precision, F1,
    false-positive rate, false-negative rate, accuracy, bootstrap 95% CIs;
    per family, pooled, and by degradation condition.
  * Synthetic protein/DNA degradation is kept separate from biological results.
"""
from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd

from . import __version__
from .align import local_align
from .config import Config, get_logger
from .experiments import ExperimentStore, create_manifest, database_versions, finalize_manifest
from .genome import low_complexity_fraction, parse_fasta
from .hmm import score_profile
from .profile_build import build_profile_from_sequences
from .references import ReferenceLibrary, ReferenceProtein
from .simulation import (
    best_pairwise_vs_family,
    degrade_protein,
    detect_dna_sequence,
    detect_protein_sequence,
    load_benchmark_reference_data,
    mutate_dna,
    protein_to_dna,
)
from .statistics import shuffle_sequence
from .utils import utc_now, write_json

LOG = get_logger("fossiltrace.benchmark")
ProgressCb = Callable[[float, str], None] | None

IDENTITY_EXCLUSION = 0.40
COVERAGE_EXCLUSION = 0.50


# --------------------------------------------------------------------------- metric helpers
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
    fnr = fn / (fn + tp) if (fn + tp) else float("nan")
    acc = (tp + tn) / max(1, len(y))
    out.update(
        {
            "n_positive": int((y == 1).sum()), "n_negative": int((y == 0).sum()),
            "tp": int(tp), "fp": int(fp), "tn": int(tn), "fn": int(fn),
            "sensitivity": float(sens), "recall": float(sens), "specificity": float(spec),
            "precision": float(prec), "f1": float(f1), "false_positive_rate": float(fpr),
            "false_negative_rate": float(fnr), "accuracy": float(acc),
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


def _random_protein(length: int, rng: np.random.Generator) -> str:
    return "".join("ACDEFGHIKLMNPQRSTVWY"[int(x)] for x in rng.integers(0, 20, size=length))


# --------------------------------------------------------------------------- leakage audit
def training_partition_for_family(cfg: Config, library: ReferenceLibrary, family: str) -> list[ReferenceProtein]:
    """Training-partition sequences for one family: Pfam seed alignment + reference proteins.

    The Pfam seed alignment is the training data from which the Pfam profile was
    built; reference-library proteins of the family are added. The held-out test
    positives are NOT part of this list; the leakage audit checks this.
    """
    entries: list[ReferenceProtein] = []
    seen: set[str] = set()
    model = library.models.get(family)
    if model is not None:
        acc = str(getattr(model, "accession", "") or "").split(".")[0]
        seed_path = Path(cfg.data_dir) / "references" / "pfam" / f"{acc}_seed.fasta"
        if seed_path.exists():
            for rec in parse_fasta(seed_path):
                seq = rec.sequence.replace("-", "").replace(".", "").replace("*", "")
                if len(seq) < 10 or seq in seen:
                    continue
                seen.add(seq)
                entries.append(
                    ReferenceProtein(
                        id=f"pfamseed:{family}:{rec.id}", family=family, accession=rec.id,
                        description=f"{family} Pfam seed alignment member (training partition)",
                        source="Pfam seed alignment", version=str(getattr(model, "release", "Pfam 116")), sequence=seq,
                    )
                )
    for r in library.proteins_for_family(family):
        if r.sequence in seen:
            continue
        seen.add(r.sequence)
        entries.append(r)
    return entries


def leakage_audit(
    positives: dict[str, list[tuple[str, str]]],
    training_by_family: dict[str, list[ReferenceProtein]],
    identity_threshold: float = IDENTITY_EXCLUSION,
    coverage_threshold: float = COVERAGE_EXCLUSION,
) -> tuple[dict[str, list[tuple[str, str]]], pd.DataFrame]:
    """Family-level split audit: flag test sequences related to training sequences.

    A test sequence is related if (a) its identifier or sequence equals a training
    entry, or (b) a local alignment against any training sequence of the same
    family reaches >= identity_threshold over >= coverage_threshold of the query.
    Related test sequences are excluded from the primary benchmark.
    """
    rows: list[dict[str, Any]] = []
    included: dict[str, list[tuple[str, str]]] = {}
    for fam, seqs in positives.items():
        train = training_by_family.get(fam, [])
        train_ids = {r.accession for r in train} | {r.id for r in train}
        train_seqs = {r.sequence for r in train}
        kept: list[tuple[str, str]] = []
        for pid, seq in seqs:
            best_id = 0.0
            best_cov = 0.0
            related = False
            reason = "included"
            if pid in train_ids or seq in train_seqs:
                related = True
                best_id, best_cov = 1.0, 1.0
                reason = "identical_identifier_or_sequence"
            else:
                for ref in train:
                    aln = local_align(seq, ref.sequence, traceback=True)
                    ident = float(aln["pct_identity"]) / 100.0
                    cov = float(aln["query_coverage"])
                    if ident > best_id or (ident == best_id and cov > best_cov):
                        best_id, best_cov = ident, cov
                    if ident >= identity_threshold and cov >= coverage_threshold:
                        related = True
                        reason = f"near_duplicate_of_training_sequence_identity_{ident:.2f}_coverage_{cov:.2f}"
            rows.append(
                {
                    "family": fam, "sequence_id": pid, "length": len(seq),
                    "max_identity_to_training": round(best_id, 4),
                    "query_coverage_at_max_identity": round(best_cov, 4),
                    "identity_threshold": identity_threshold, "coverage_threshold": coverage_threshold,
                    "related_to_training": bool(related), "included_in_test": bool(not related), "reason": reason,
                }
            )
            if not related:
                kept.append((pid, seq))
        included[fam] = kept
    return included, pd.DataFrame(rows)


def _profile_sanity(model: Any, training: list[ReferenceProtein], rng: np.random.Generator) -> dict[str, Any]:
    """Check that a training-only profile scores training sequences above shuffled controls."""
    train_scores = [float(score_profile(model, r.sequence, traceback=False)["score_bits"]) for r in training]
    shuf_scores = []
    for r in training:
        for _ in range(2):
            shuf_scores.append(float(score_profile(model, shuffle_sequence(r.sequence, rng), traceback=False)["score_bits"]))
    ts = np.asarray(train_scores, dtype=float)
    ss = np.asarray(shuf_scores, dtype=float)
    return {
        "n_training": len(training),
        "training_score_median_bits": float(np.median(ts)) if ts.size else float("nan"),
        "shuffled_score_q95_bits": float(np.quantile(ss, 0.95)) if ss.size else float("nan"),
        "separation_ok": bool(ts.size and ss.size and float(np.quantile(ts, 0.25)) > float(np.quantile(ss, 0.95))),
    }


# --------------------------------------------------------------------------- main benchmark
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
    out_dir.mkdir(parents=True, exist_ok=True)
    library = ReferenceLibrary.from_builtin(cfg.data_dir)
    data = load_benchmark_reference_data(cfg)
    positives_by_family = data["positives"]
    globin = data["negatives"]
    if not positives_by_family:
        raise ValueError("No held-out positive controls found in data/builtin/benchmark")
    families = sorted(positives_by_family)
    training_by_family: dict[str, list[ReferenceProtein]] = {fam: training_partition_for_family(cfg, library, fam) for fam in families}
    training_seqs_by_family = {fam: [r.sequence for r in rows] for fam, rows in training_by_family.items()}
    if any(not v for v in training_seqs_by_family.values()):
        raise ValueError("A benchmark family has no training-partition sequences")
    # pairwise reference subset: training-partition proteins only. Prefer the family's
    # reference-library seed representatives when available (all are training proteins);
    # otherwise up to 8 longest Pfam seed alignment members.
    training_refs_by_family: dict[str, list[ReferenceProtein]] = {}
    for fam in families:
        lib_refs = library.proteins_for_family(fam)
        training_refs_by_family[fam] = lib_refs if lib_refs else sorted(training_by_family[fam], key=lambda r: len(r.sequence), reverse=True)[:8]

    steps = [
        "Family-level separation audit: align every held-out test positive to every training sequence; exclude near-duplicates",
        "Build training-partition-only profile for each family (FOSSILTRACE profile builder) and check separation from shuffled controls",
        "Score held-out test positives and negative controls (globin, shuffled decoys, reversed, low-complexity, random) with training-only profile, training-only pairwise and integrated score",
        "Derive per-family thresholds (95th percentile of negative-control scores); compute metrics with bootstrap CIs per family, pooled and by degradation condition",
        "Leave-one-family-out logistic calibration of the integrated score (Brier score, reliability bins)",
        "Reference-only comparison: full Pfam HMM on the same test set (contains related family members; reported separately, not leakage-free)",
        "Synthetic protein-level degradation (substitutions, insertions, deletions, truncation, fragmentation, low-complexity insertion)",
        "Synthetic DNA-level degradation with frameshift indels, premature stops, truncation and fragmentation",
        "Save biological and synthetic tables separately with manifest",
    ]
    manifest = create_manifest(
        eid,
        "benchmark",
        "Independent benchmark: family-separated held-out controls and synthetic degradation",
        [{"name": f"positives_{fam}", "path": f"benchmark/positives_{fam}.fasta", "sha256": ""} for fam in families],
        {"families": families, "seed_master": cfg.random_seed, "identity_exclusion": IDENTITY_EXCLUSION, "coverage_exclusion": COVERAGE_EXCLUSION, **(options or {})},
        ["Pfam seed representative proteins (training partition only)", "UniProt held-out family members (test partition after leakage audit)", "globin unrelated proteins (UniProt)", "composition-preserving shuffles, reversed, low-complexity and random synthetic controls"],
        database_versions(cfg, library.meta),
        {
            "family_separation": "Test sequences related to any training sequence (>=40% identity over >=50% query coverage, or identical identifier/sequence) are excluded. Profiles are built only from training sequences with the FOSSILTRACE profile builder. Full Pfam HMMs are not used for primary numbers.",
            "thresholds": "Per-family 95th percentile of negative-control scores (empirical)",
            "confidence_intervals": "non-parametric bootstrap (400 resamples)",
            "synthetic": "Synthetic degradation tests algorithmic behaviour only; it is not biological validation.",
        },
        steps,
        status="running",
    )
    store.save_manifest("benchmark", eid, manifest)
    rng_master = np.random.default_rng(cfg.random_seed)
    rows_metrics: list[dict[str, Any]] = []
    rows_scores: list[dict[str, Any]] = []
    rows_leaky: list[dict[str, Any]] = []
    rows_deg: list[dict[str, Any]] = []
    rows_dna: list[dict[str, Any]] = []
    thresholds_by_family: dict[str, dict[str, float]] = {}
    profile_diag: dict[str, dict[str, Any]] = {}
    try:
        if progress:
            progress(0.02, "Family-level leakage audit")
        included, audit_df = leakage_audit(positives_by_family, training_by_family)
        audit_df.to_csv(out_dir / "benchmark_leakage_audit.csv", index=False)
        test_families = [fam for fam in families if included.get(fam)]
        training_models: dict[str, Any] = {}
        for fam in test_families:
            train = training_by_family[fam]
            built = build_profile_from_sequences(
                [r.sequence for r in train], name=f"FOSSILTRACE_training_profile_{fam}", accession=f"TRAINPROF_{fam}",
                description=f"Training-partition-only profile for {fam} (FOSSILTRACE profile builder; not Pfam HMM)",
                source="training partition of held-out benchmark",
            )
            training_models[fam] = built["model"]
            profile_diag[fam] = {**{k: v for k, v in built.items() if k != "model"}, **_profile_sanity(built["model"], train, rng_master)}
        write_json(out_dir / "benchmark_training_profiles.json", {"method_note": "Training-only profiles built by FOSSILTRACE profile_build.build_profile_from_sequences; NOT built by Pfam or HMMER hmmbuild.", "diagnostics": profile_diag})

        # ---------------- biological classification benchmark (training-only)
        if progress:
            progress(0.1, "Biological benchmark with training-only profiles and pairwise references")
        for fam in test_families:
            test_pos = included[fam]
            train = training_by_family[fam]
            model = training_models[fam]
            # pairwise references: training-partition proteins only. Prefer reference-library
            # proteins of the family (seed representatives) when available; otherwise use up to
            # 8 longest Pfam seed alignment members.
            refs = training_refs_by_family[fam]
            pos_records = [(pid, seq, 1) for pid, seq in test_pos]
            neg_records: list[tuple[str, str, int]] = []
            for pid, seq in globin:
                neg_records.append((f"globin:{pid}", seq, 0))
            for i, (pid, seq) in enumerate(test_pos):
                neg_records.append((f"shuffled:{pid}:{i}", shuffle_sequence(seq, rng_master), 0))
                neg_records.append((f"reversed:{pid}:{i}", seq[::-1], 0))
            median_len = int(np.median([len(s) for _, s in test_pos])) if test_pos else 300
            for i, s in enumerate(_low_complexity_sequences(10, median_len, rng_master)):
                neg_records.append((f"lowcomplexity:{i}", s, 0))
            for i in range(10):
                neg_records.append((f"random:{i}", _random_protein(median_len, rng_master), 0))

            def score_seq(seq: str) -> dict[str, Any]:
                hb = float(score_profile(model, seq, traceback=False)["score_bits"])
                ps, pref, pid_ = best_pairwise_vs_family(seq, refs) if refs else (0, "", 0.0)
                return {"hmm_bits": hb, "pairwise_score": float(ps), "pairwise_ref": pref, "pairwise_pct_identity": pid_, "low_complexity_fraction": low_complexity_fraction(seq)}

            pos_scored = [(pid, score_seq(seq)) for pid, seq, _ in pos_records]
            neg_scored = [(pid, score_seq(seq)) for pid, seq, _ in neg_records]
            neg_hmm = np.array([s["hmm_bits"] for _, s in neg_scored])
            neg_pair = np.array([s["pairwise_score"] for _, s in neg_scored])
            hmm_thr = max(1.0, float(np.quantile(neg_hmm, 0.95)))
            pair_thr = max(1.0, float(np.quantile(neg_pair, 0.95)))
            thresholds_by_family[fam] = {"hmm": hmm_thr, "pairwise": pair_thr}

            def integrated(sc: dict[str, Any]) -> float:
                return 0.5 * (sc["hmm_bits"] / hmm_thr) + 0.5 * (sc["pairwise_score"] / pair_thr) - 0.5 * sc["low_complexity_fraction"]

            seq_len_map = {pid: len(seq) for pid, seq, _ in pos_records} | {pid: len(seq) for pid, seq, _ in neg_records}
            for tag, scored in [("positive", pos_scored), ("negative", neg_scored)]:
                for pid, sc in scored:
                    rows_scores.append(
                        {
                            "family": fam,
                            "partition": "test",
                            "control_set": pid.split(":")[0] if ":" in pid else "heldout_positive",
                            "label": 1 if tag == "positive" else 0,
                            "sequence_id": pid,
                            "length": seq_len_map.get(pid, 0),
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
            for method, key, dec, s in [
                ("profile_hmm", "hmm_bits", [sc["hmm_bits"] >= hmm_thr for _, sc in pos_scored] + [sc["hmm_bits"] >= hmm_thr for _, sc in neg_scored], [sc["hmm_bits"] for _, sc in pos_scored] + [sc["hmm_bits"] for _, sc in neg_scored]),
                ("pairwise_sw", "pairwise_score", [sc["pairwise_score"] >= pair_thr for _, sc in pos_scored] + [sc["pairwise_score"] >= pair_thr for _, sc in neg_scored], [sc["pairwise_score"] for _, sc in pos_scored] + [sc["pairwise_score"] for _, sc in neg_scored]),
                ("integrated", "integrated_score", [integrated(sc) >= 1.0 for _, sc in pos_scored] + [integrated(sc) >= 1.0 for _, sc in neg_scored], [integrated(sc) for _, sc in pos_scored] + [integrated(sc) for _, sc in neg_scored]),
            ]:
                m = classification_metrics(y, np.asarray(s, dtype=float), np.asarray(dec, dtype=bool))
                rows_metrics.append({"family": fam, "method": method, "profile_source": "training_partition_built", "leakage_free": True, **m})

            # reference-only comparison with full Pfam HMM (NOT leakage-free)
            pfam_model = library.models.get(fam)
            if pfam_model is not None:
                pf_pos = [(pid, float(score_profile(pfam_model, seq, traceback=False)["score_bits"])) for pid, seq, _ in pos_records]
                pf_neg = [(pid, float(score_profile(pfam_model, seq, traceback=False)["score_bits"])) for pid, seq, _ in neg_records]
                pf_thr = max(1.0, float(np.quantile([s for _, s in pf_neg], 0.95)))
                y_pf = np.array([1] * len(pf_pos) + [0] * len(pf_neg))
                s_pf = np.array([s for _, s in pf_pos] + [s for _, s in pf_neg])
                d_pf = s_pf >= pf_thr
                m_pf = classification_metrics(y_pf, s_pf, d_pf)
                rows_leaky.append({"family": fam, "method": "pfam_full_hmm_reference_only", "leakage_free": False, "threshold_bits": round(pf_thr, 3), **m_pf})
            if progress:
                progress(0.1 + 0.25 * (test_families.index(fam) + 1) / len(test_families), f"Biological benchmark: {fam}")

        scores_df = pd.DataFrame(rows_scores)
        for method, key, thr_key in [("profile_hmm", "hmm_bits", "threshold_hmm"), ("pairwise_sw", "pairwise_score", "threshold_pairwise"), ("integrated", "integrated_score", None)]:
            y = scores_df["label"].to_numpy()
            if thr_key:
                s_use = (scores_df[key] / scores_df[thr_key]).to_numpy()
                dec = s_use >= 1.0
            else:
                s_use = scores_df[key].to_numpy()
                dec = s_use >= 1.0
            m = classification_metrics(y, s_use, dec)
            rows_metrics.append({"family": "ALL_POOLED", "method": method, "profile_source": "training_partition_built", "leakage_free": True, **m})
        leaky_df = pd.DataFrame(rows_leaky)
        if len(leaky_df):
            y_l = scores_df["label"].to_numpy()
            # pooled Pfam reference metrics are not directly comparable without scores; keep per-family table only
        leaky_df.to_csv(out_dir / "benchmark_reference_leaky.csv", index=False)

        # ---------------- leave-one-family-out calibration
        rows_calib: list[dict[str, Any]] = []
        try:
            for fam in test_families:
                train_df = scores_df[scores_df["family"] != fam]
                test_df = scores_df[scores_df["family"] == fam]
                if len(train_df) == 0 or len(test_df) == 0:
                    continue
                Xtr = np.column_stack([train_df["integrated_score"].to_numpy(), train_df["low_complexity_fraction"].to_numpy()])
                Xte = np.column_stack([test_df["integrated_score"].to_numpy(), test_df["low_complexity_fraction"].to_numpy()])
                lr = fit_logistic(Xtr, train_df["label"].to_numpy())
                prob = predict_logistic(lr, Xte)
                for pid, ptrue, pprob in zip(test_df["sequence_id"], test_df["label"], prob):
                    rows_calib.append({"family": fam, "sequence_id": pid, "true_label": int(ptrue), "predicted_probability": float(pprob)})
            calib_df = pd.DataFrame(rows_calib)
            brier = float(np.mean((calib_df["predicted_probability"] - calib_df["true_label"]) ** 2))
            bins = pd.qcut(calib_df["predicted_probability"], q=4, duplicates="drop")
            reliability = calib_df.groupby(bins, observed=True).agg(n=("true_label", "size"), mean_predicted=("predicted_probability", "mean"), observed_frequency=("true_label", "mean")).reset_index(drop=True)
            reliability.insert(0, "bin", range(1, len(reliability) + 1))
            reliability["brier_score_overall"] = brier
            reliability.to_csv(out_dir / "benchmark_calibration.csv", index=False)
            calibration_summary = {"brier_score": round(brier, 5), "method": "leave-one-family-out logistic calibration on integrated_score + low_complexity_fraction (training-only features)", "n": int(len(calib_df)), "reliability_bins": reliability.to_dict(orient="records")}
        except Exception as exc:  # noqa: BLE001
            LOG.warning("Calibration failed: %s", exc)
            calibration_summary = {"error": str(exc)}

        # ---------------- synthetic protein-level degradation
        if progress:
            progress(0.4, "Synthetic protein-level degradation benchmark")
        seeds = [101, 202]
        for fam in test_families:
            positives = included[fam][:8]
            model = training_models[fam]
            refs = training_refs_by_family[fam]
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
            # insertions only / deletions only (rate 0.05 each side)
            for kind in ("insertion", "deletion"):
                for seed in seeds:
                    for pid, seq in positives:
                        rng = np.random.default_rng(seed + (37 if kind == "insertion" else 53))
                        arr = list(seq)
                        rate = 0.05
                        i = 0
                        while i < len(arr):
                            if rng.random() < rate:
                                if kind == "insertion":
                                    ins = "".join("ACDEFGHIKLMNPQRSTVWY"[int(rng.integers(0, 20))] for _ in range(int(rng.integers(1, 4))))
                                    arr[i:i] = list(ins)
                                elif len(arr) > 20:
                                    del arr[i : i + int(rng.integers(1, 4))]
                                    continue
                            i += 1
                        p_part = "".join(arr)
                        d = detect_protein_sequence(p_part, model, refs, thr)
                        rows_deg.append({"family": fam, "degradation": kind, "parameter": rate, "seed": seed, "sequence_id": pid, **d})
            # low-complexity insertion (30% of length)
            for seed in seeds:
                for pid, seq in positives:
                    rng = np.random.default_rng(seed + 71)
                    lc = _low_complexity_sequences(1, max(10, int(len(seq) * 0.3)), rng)[0]
                    cut = len(seq) // 2
                    merged = seq[:cut] + lc + seq[cut:]
                    d = detect_protein_sequence(merged, model, refs, thr)
                    rows_deg.append({"family": fam, "degradation": "low_complexity_insertion", "parameter": 0.30, "seed": seed, "sequence_id": pid, **d})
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
                progress(0.4 + 0.35 * (test_families.index(fam) + 1) / len(test_families), f"Synthetic protein degradation: {fam}")

        # ---------------- synthetic DNA-level benchmark
        if progress:
            progress(0.8, "Synthetic DNA-level frameshift benchmark")
        for fam in test_families:
            positives = included[fam][:4]
            model = training_models[fam]
            refs = training_refs_by_family[fam]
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
                progress(0.8 + 0.15 * (test_families.index(fam) + 1) / len(test_families), f"Synthetic DNA benchmark: {fam}")

        # ---------------- save tables
        metrics_df = pd.DataFrame(rows_metrics)
        metrics_df.to_csv(out_dir / "benchmark_metrics.csv", index=False)
        scores_df.to_csv(out_dir / "benchmark_scores.csv", index=False)
        deg_df = pd.DataFrame(rows_deg)
        deg_df.to_csv(out_dir / "benchmark_degradation.csv", index=False)
        dna_df = pd.DataFrame(rows_dna)
        dna_df.to_csv(out_dir / "benchmark_dna.csv", index=False)
        deg_summary = (
            deg_df.groupby(["family", "degradation", "parameter"])
            .agg(n=("detected_hmm", "size"), hmm_sensitivity=("detected_hmm", "mean"), pairwise_sensitivity=("detected_pairwise", "mean"), integrated_sensitivity=("detected_integrated", "mean"), mean_hmm_bits=("hmm_bits", "mean"), mean_pairwise_score=("pairwise_score", "mean"))
            .reset_index()
        )
        deg_summary.to_csv(out_dir / "benchmark_degradation_summary.csv", index=False)
        if len(dna_df):
            dna_summary = (
                dna_df.groupby(["family", "condition"])
                .agg(n=("detected_hmm", "size"), hmm_sensitivity=("detected_hmm", "mean"), pairwise_sensitivity=("detected_pairwise", "mean"), integrated_sensitivity=("detected_integrated", "mean"), mean_hmm_bits=("hmm_bits", "mean"), mean_fragments=("n_fragments", "mean"))
                .reset_index()
            )
        else:
            dna_summary = pd.DataFrame()
        dna_summary.to_csv(out_dir / "benchmark_dna_summary.csv", index=False)

        # ---------------- figures
        try:
            _plot_benchmark(metrics_df, deg_summary, dna_summary, out_dir / "figures")
        except Exception as exc:  # noqa: BLE001
            LOG.warning("Benchmark figure failed: %s", exc)

        audit_summary = {
            "n_test_sequences_total": int(len(audit_df)),
            "n_included": int(audit_df["included_in_test"].sum()) if len(audit_df) else 0,
            "n_excluded_related": int(audit_df["related_to_training"].sum()) if len(audit_df) else 0,
            "per_family_tested": {fam: len(included.get(fam, [])) for fam in families},
            "per_family_excluded": {fam: int(((audit_df["family"] == fam) & audit_df["related_to_training"]).sum()) if len(audit_df) else 0 for fam in families},
            "identity_threshold": IDENTITY_EXCLUSION, "coverage_threshold": COVERAGE_EXCLUSION,
            "rule": "Test positives are excluded if identical (ID or sequence) or >=40% identity over >=50% query coverage to any training sequence of the same family. Training-only profiles are built exclusively from training sequences.",
        }
        summary = {
            "experiment_id": eid,
            "fossiltrace_version": __version__,
            "mode": "benchmark",
            "created_utc": utc_now(),
            "elapsed_seconds": round(float(pd.Timestamp.utcnow().timestamp() - pd.Timestamp(manifest["created_utc"]).timestamp()), 2),
            "families": families,
            "test_families": test_families,
            "leakage_audit": audit_summary,
            "training_profile_diagnostics": profile_diag,
            "thresholds_by_family": thresholds_by_family,
            "biological_metrics": rows_metrics,
            "pooled_metrics": {m: {k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in row.items() if k not in ("family", "method", "profile_source", "leakage_free")} for m, row in [(r["method"], r) for r in rows_metrics if r["family"] == "ALL_POOLED"]},
            "calibration": calibration_summary,
            "synthetic_protein_summary": deg_summary.to_dict(orient="records"),
            "synthetic_dna_summary": dna_summary.to_dict(orient="records") if len(dna_summary) else [],
            "counts": {"biological_sequences_scored": int(len(scores_df)), "degradation_replicates": int(len(deg_df)), "dna_constructs": int(len(dna_df)), "test_positives_included": audit_summary["n_included"], "test_positives_excluded": audit_summary["n_excluded_related"]},
            "limitations": [
                "Family-level separation: test positives related to training sequences (>=40% identity over >=50% query coverage, or identical records) are excluded, and primary profile-HMM scores use profiles built only from training-partition sequences with the FOSSILTRACE profile builder (not Pfam's HMM).",
                "The training-only profile builder is simpler than Pfam's HMMER profile construction (no sequence weighting, no Dirichlet mixture, fixed transitions) and may give lower sensitivity than a curated Pfam profile.",
                "Full Pfam HMM performance on the same test set is reported separately in benchmark_reference_leaky.csv; it is NOT leakage-free because Pfam models contain family members related to the test positives.",
                "The number of test positives per family after the leakage audit is small (<=10), so per-family metrics have wide confidence intervals and family-level generalization is only weakly established.",
                "Synthetic degradation results test algorithmic behaviour only; they are not biological validation.",
                "Globin and held-out positives are full-length proteins; performance on short degraded genomic fragments is expected to be lower and is tested only by synthetic benchmarks.",
            ],
        }
        write_json(out_dir / "benchmark_summary.json", summary)
        manifest = finalize_manifest(manifest, out_dir, status="completed")
        manifest["extra"]["summary"] = {"n_metrics_rows": int(len(metrics_df)), "n_synthetic_protein": int(len(deg_df)), "n_synthetic_dna": int(len(dna_df)), "test_positives_included": audit_summary["n_included"], "test_positives_excluded": audit_summary["n_excluded_related"]}
        manifest["extra"]["leakage_audit"] = audit_summary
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
    labels = ["Training-only profile", "Pairwise SW", "Integrated"]
    colors = ["#4cc9f0", "#f4a261", "#7fd1c1"]
    x = np.arange(len(methods))
    aucs = [float(pooled[pooled["method"] == m]["roc_auc"].iloc[0]) if len(pooled[pooled["method"] == m]) else np.nan for m in methods]
    prs = [float(pooled[pooled["method"] == m]["pr_auc"].iloc[0]) if len(pooled[pooled["method"] == m]) else np.nan for m in methods]
    axes[0].bar(x - 0.18, aucs, width=0.36, label="ROC-AUC", color=colors)
    axes[0].bar(x + 0.18, prs, width=0.36, label="PR-AUC", color=colors, alpha=0.55)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, fontsize=8)
    axes[0].set_ylim(0, 1.05)
    axes[0].set_title("Family-separated benchmark (pooled)", fontsize=9)
    axes[0].legend(fontsize=7)
    sub = deg_summary[deg_summary["degradation"] == "substitution"].groupby("parameter").agg(hmm=("hmm_sensitivity", "mean"), pair=("pairwise_sensitivity", "mean"), integ=("integrated_sensitivity", "mean")).reset_index()
    if len(sub):
        axes[1].plot(sub["parameter"] * 100, sub["hmm"], marker="o", label="Training-only profile", color="#4cc9f0")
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
    if len(dna_summary):
        fig, ax = plt.subplots(figsize=(7.5, 3.6), dpi=150)
        piv = dna_summary.groupby("condition").agg(hmm=("hmm_sensitivity", "mean"), pair=("pairwise_sensitivity", "mean"), integ=("integrated_sensitivity", "mean"))
        piv.plot(kind="bar", ax=ax, color=["#4cc9f0", "#f4a261", "#7fd1c1"])
        ax.set_ylim(0, 1.05)
        ax.set_ylabel("Sensitivity (any retained fragment)", fontsize=8)
        ax.set_title("Synthetic DNA-level reading-frame disruption (six-frame translation)", fontsize=9)
        ax.legend(fontsize=7, labels=["Training-only profile", "Pairwise SW", "Integrated"])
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
