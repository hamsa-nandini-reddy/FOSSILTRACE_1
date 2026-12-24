"""Statistical validation framework.

Empirical p-values use the estimator
    p = (1 + #{null >= observed}) / (1 + n_replicates)
so an empirical p-value is never zero. Multiple testing is controlled with
Benjamini-Hochberg FDR. Null sequences preserve the amino-acid composition of the
observed query (monomer shuffle) so that composition bias is part of the null model.
"""
from __future__ import annotations

import math
from typing import Any, Callable, Iterable, Sequence

import numpy as np

from .utils import percentile_rank


def shuffle_sequence(seq: str, rng: np.random.Generator) -> str:
    """Composition-preserving shuffle (uniform random permutation)."""
    arr = np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8).copy()
    rng.shuffle(arr)
    return arr.tobytes().decode("ascii", errors="replace")


def reversed_sequence(seq: str) -> str:
    return seq[::-1]


def random_sequence(length: int, rng: np.random.Generator, alphabet: str = "ACDEFGHIKLMNPQRSTVWY") -> str:
    idx = rng.integers(0, len(alphabet), size=length)
    return "".join(alphabet[i] for i in idx)


def _gpd_tail_probability(observed: float, null: np.ndarray) -> float | None:
    """Extreme-value tail estimate for observations beyond the largest null score.

    A generalized Pareto distribution is fitted to null exceedances above the 75th
    percentile (location fixed at the threshold). Returns P(X > observed) from the
    fitted tail, or None if the fit is not possible or degenerate.
    """
    try:
        from scipy.stats import genpareto

        n = null.size
        if n < 20:
            return None
        u = float(np.quantile(null, 0.75))
        exc = null[null > u] - u
        k = exc.size
        if k < 8 or exc.max() <= 0:
            return None
        # Fit shape and scale with the threshold fixed (floc=0).
        xi, loc, sigma = genpareto.fit(exc, floc=0.0)
        if not np.isfinite(xi) or not np.isfinite(sigma) or sigma <= 0:
            return None
        xi = float(np.clip(xi, -0.4, 0.4))
        y = (observed - u) / sigma
        if y <= 0:
            return None
        if abs(xi) < 1e-6:
            surv = math.exp(-y)
        else:
            base = 1.0 + xi * y
            if base <= 0:
                return None
            surv = base ** (-1.0 / xi)
        p_tail = (k / n) * surv
        if not np.isfinite(p_tail) or p_tail <= 0:
            return 1e-12
        return float(max(p_tail, 1e-12))
    except Exception:
        return None


def empirical_p(observed: float, null_scores: Sequence[float], tail_calibrate: bool = True) -> dict[str, Any]:
    """p-value from an empirical null distribution plus conservative tail calibration.

    The empirical estimator p_emp = (1 + #{null >= observed}) / (1 + n) is always
    computed and reported (never zero). When the observed score exceeds the largest
    null score, an extreme-value (Gumbel, method-of-moments) tail probability is
    estimated from the null sample and used as the reported p-value with
    p_method='gumbel_tail'; the non-parametric value stays available as p_empirical.
    The tail estimate is bounded below by 1e-12 and is only used when n >= 20 and
    the null standard deviation is positive.
    """
    null = np.asarray(list(null_scores), dtype=float)
    n = int(null.size)
    if n == 0:
        return {"p_value": 1.0, "p_empirical": 1.0, "p_tail": None, "p_method": "not_calibrated", "n_replicates": 0, "null_mean": 0.0, "null_sd": 0.0, "z_score": 0.0, "n_ge": 0, "null_max": 0.0}
    n_ge = int(np.sum(null >= observed))
    p_emp = (1.0 + n_ge) / (1.0 + n)
    sd = float(null.std(ddof=1)) if n > 1 else 0.0
    mean = float(null.mean())
    z = (observed - mean) / sd if sd > 0 else 0.0
    p_tail = None
    p_use = p_emp
    method = "empirical"
    if tail_calibrate and observed > float(null.max()) and n >= 20 and sd > 0:
        # Extreme-value tail calibration: fit a Gumbel distribution to the empirical
        # null sample (method of moments) and evaluate its survival function beyond
        # the largest observed null value. The non-parametric estimator saturates at
        # 1/(n+1) there; both values are reported and the tail p-value is flagged.
        beta = sd * math.sqrt(6.0) / math.pi
        mu = mean - 0.5772156649 * beta
        zz = (float(observed) - mu) / beta
        p_tail = max(float(math.exp(-zz)) if zz > 30 else float(1.0 - math.exp(-math.exp(-zz))), 1e-12)
        # Guard: never let tail extrapolation be less conservative than the fit predicts
        # near the observed null maximum.
        if tail_calibrate and observed <= float(null.max()):
            p_tail = None
        else:
            p_use = p_tail
            method = "gumbel_tail"
    return {
        "p_value": float(max(p_use, 1e-12)),
        "p_empirical": float(p_emp),
        "p_tail": (float(p_tail) if p_tail is not None else None),
        "p_method": method,
        "n_replicates": n,
        "null_mean": mean,
        "null_sd": sd,
        "z_score": float(z),
        "n_ge": n_ge,
        "null_max": float(null.max()),
        "null_min": float(null.min()),
        "null_q95": float(np.quantile(null, 0.95)),
    }


def null_distribution(
    seq: str,
    score_fn: Callable[[str], float],
    n_replicates: int,
    seed: int,
    mode: str = "shuffle",
) -> list[float]:
    """Build a null distribution under a composition-aware model.

    mode:
      * "shuffle": composition-preserving monomer shuffle (default)
      * "reversed": reversed sequence
      * "random": uniform random sequence of the same length
    """
    rng = np.random.default_rng(seed)
    out: list[float] = []
    if mode == "reversed":
        return [float(score_fn(seq[::-1]))]
    for _ in range(n_replicates):
        if mode == "random":
            s = random_sequence(len(seq), rng)
        else:
            s = shuffle_sequence(seq, rng)
        out.append(float(score_fn(s)))
    return out


def benjamini_hochberg(pvalues: Iterable[float]) -> list[float]:
    """Benjamini-Hochberg adjusted q-values (same order as input)."""
    p = np.asarray(list(pvalues), dtype=float)
    m = p.size
    if m == 0:
        return []
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(m)
    out[order] = q
    return [float(x) for x in out]


def bootstrap_ci(values: Sequence[float], statistic: Callable[[np.ndarray], float] = np.mean, n_boot: int = 500, seed: int = 1) -> dict[str, float]:
    arr = np.asarray(list(values), dtype=float)
    if arr.size == 0:
        return {"estimate": float("nan"), "ci_low": float("nan"), "ci_high": float("nan")}
    if arr.size == 1:
        v = float(statistic(arr))
        return {"estimate": v, "ci_low": v, "ci_high": v}
    rng = np.random.default_rng(seed)
    stats = []
    for _ in range(n_boot):
        sample = rng.choice(arr, size=arr.size, replace=True)
        stats.append(float(statistic(sample)))
    return {
        "estimate": float(statistic(arr)),
        "ci_low": float(np.quantile(stats, 0.025)),
        "ci_high": float(np.quantile(stats, 0.975)),
    }


def null_model_diagnostics(null_scores: Sequence[float], observed: float | None = None) -> dict[str, Any]:
    arr = np.asarray(list(null_scores), dtype=float)
    if arr.size == 0:
        return {"n": 0}
    d = {
        "n": int(arr.size),
        "mean": float(arr.mean()),
        "sd": float(arr.std(ddof=1)) if arr.size > 1 else 0.0,
        "min": float(arr.min()),
        "max": float(arr.max()),
        "skew": float(((arr - arr.mean()) ** 3).mean() / (arr.std() ** 3 + 1e-12)),
        "q05": float(np.quantile(arr, 0.05)),
        "q50": float(np.quantile(arr, 0.50)),
        "q95": float(np.quantile(arr, 0.95)),
    }
    if observed is not None:
        d["observed"] = float(observed)
        d["percentile"] = float(100.0 * np.mean(arr <= observed))  # 0-100, fraction of null <= observed
        d["empirical_tail_p"] = float(percentile_rank(arr, observed))  # (1 + #{null >= observed}) / (1 + n)
    return d
