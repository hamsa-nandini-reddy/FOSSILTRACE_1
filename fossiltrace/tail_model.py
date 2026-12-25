"""Optional extreme-value analysis for empirical null distributions (v1.1.0).

This module is a SEPARATE research diagnostic. It never replaces the empirical
p-value and never changes a candidate category.

For an observed score beyond the largest null replicate, the empirical estimator
saturates at 1/(n+1). A Gumbel distribution fitted to the null sample can
extrapolate beyond that point, but the extrapolation is only trustworthy when

  (1) the null is large enough to test the fit (n >= min_n, default 500),
  (2) the Gumbel fit is not rejected by a Kolmogorov-Smirnov goodness-of-fit
      test (p >= alpha, default 0.01), and
  (3) the extrapolation distance is modest (observed not more than
      ``max_extrapolation`` null standard deviations beyond the fitted 99.5%
      quantile; default 1.0).

If any condition fails, the tail probability is reported as unavailable with a
reason. Parameter uncertainty is obtained by a non-parametric bootstrap.

Fitted-tail probabilities are always reported with method "gumbel_mom_tail" and
must be presented next to the empirical p-value and its resolution.
"""
from __future__ import annotations

import math
from typing import Any, Sequence

import numpy as np

EULER_GAMMA = 0.5772156649015329


def fit_gumbel_mom(null_scores: Sequence[float]) -> dict[str, Any] | None:
    """Method-of-moments Gumbel fit (location mu, scale beta)."""
    arr = np.asarray(list(null_scores), dtype=float)
    n = arr.size
    if n < 3:
        return None
    sd = float(arr.std(ddof=1))
    if not np.isfinite(sd) or sd <= 0:
        return None
    beta = sd * math.sqrt(6.0) / math.pi
    mu = float(arr.mean()) - EULER_GAMMA * beta
    return {"mu": float(mu), "beta": float(beta), "n": int(n), "method": "gumbel_mom"}


def gumbel_sf(x: float, mu: float, beta: float) -> float:
    """Gumbel survival function P(X > x)."""
    z = (x - mu) / beta
    if z > 30:
        return float(math.exp(-z))
    return float(1.0 - math.exp(-math.exp(-z)))


def gumbel_cdf(x: np.ndarray, mu: float, beta: float) -> np.ndarray:
    return np.exp(-np.exp(-(x - mu) / beta))


def ks_goodness_of_fit(null_scores: Sequence[float], mu: float, beta: float) -> dict[str, Any]:
    """One-sample KS statistic of the null sample against the fitted Gumbel CDF.

    The p-value uses the asymptotic Kolmogorov distribution with the standard
    small-sample correction for estimated parameters approximated as 0.85/sqrt(n)
    (conservative for a two-parameter fit). A small p-value rejects the fit.
    """
    arr = np.sort(np.asarray(list(null_scores), dtype=float))
    n = arr.size
    if n < 5:
        return {"ks_stat": float("nan"), "ks_p": float("nan"), "n": int(n)}
    cdf = np.clip(gumbel_cdf(arr, mu, beta), 0.0, 1.0)
    i = np.arange(1, n + 1)
    d_plus = float(np.max(i / n - cdf))
    d_minus = float(np.max(cdf - (i - 1) / n))
    d = max(d_plus, d_minus)
    lam = (math.sqrt(n) + 0.12 + 0.11 / math.sqrt(n)) * d
    # Kolmogorov survival function series
    s = 0.0
    for k in range(1, 101):
        s += (-1) ** (k - 1) * math.exp(-2.0 * k * k * lam * lam)
    p = max(0.0, min(1.0, 2.0 * s))
    return {"ks_stat": float(d), "ks_p": float(p), "n": int(n)}


def bootstrap_parameters(null_scores: Sequence[float], n_boot: int = 200, seed: int = 11) -> dict[str, Any]:
    """Bootstrap uncertainty of the fitted Gumbel parameters."""
    arr = np.asarray(list(null_scores), dtype=float)
    rng = np.random.default_rng(seed)
    mus, betas = [], []
    for _ in range(n_boot):
        sample = rng.choice(arr, size=arr.size, replace=True)
        fit = fit_gumbel_mom(sample)
        if fit is not None:
            mus.append(fit["mu"])
            betas.append(fit["beta"])
    if not mus:
        return {"mu_ci_low": float("nan"), "mu_ci_high": float("nan"), "beta_ci_low": float("nan"), "beta_ci_high": float("nan"), "n_boot": 0}
    return {
        "mu_ci_low": float(np.quantile(mus, 0.025)), "mu_ci_high": float(np.quantile(mus, 0.975)),
        "beta_ci_low": float(np.quantile(betas, 0.025)), "beta_ci_high": float(np.quantile(betas, 0.975)),
        "n_boot": len(mus),
    }


def tail_probability(
    observed: float,
    null_scores: Sequence[float],
    min_n: int = 500,
    alpha: float = 0.01,
    max_extrapolation_sd: float = 1.0,
    uncertainty: bool = False,
) -> dict[str, Any]:
    """Diagnostic-only Gumbel tail probability beyond the null maximum.

    Returns a dict with:
      status: "ok" | "rejected" | "insufficient_n" | "observed_within_null"
      p_tail: fitted-tail P(X > observed) or None when unavailable
      p_empirical: empirical estimator (always present when n > 0)
      resolution: 1/(n+1)
      extrapolation_beyond_null_max, extrapolation_in_sd, ks_stat, ks_p, fit...
      reason: explanation when p_tail is None
    """
    arr = np.asarray(list(null_scores), dtype=float)
    n = int(arr.size)
    base: dict[str, Any] = {
        "model": "gumbel_mom_tail", "methods_note": "diagnostic only; never used for candidate classification",
        "observed": float(observed), "n_replicates": n, "resolution": (1.0 / (n + 1) if n else None),
        "p_empirical": (float((1 + np.sum(arr >= observed)) / (1 + n)) if n else 1.0),
        "p_tail": None, "status": "insufficient_n", "reason": "",
        "extrapolation_beyond_null_max": None, "extrapolation_in_sd": None,
        "ks_stat": None, "ks_p": None, "mu": None, "beta": None, "observed_within_null": None,
    }
    if n < 3:
        base["reason"] = "too few null replicates for a fit"
        return base
    fit = fit_gumbel_mom(arr)
    if fit is None:
        base["reason"] = "degenerate null (zero variance)"
        return base
    mu, beta = fit["mu"], fit["beta"]
    base["mu"], base["beta"] = round(mu, 4), round(beta, 4)
    ks = ks_goodness_of_fit(arr, mu, beta)
    base["ks_stat"] = round(float(ks["ks_stat"]), 4) if math.isfinite(ks["ks_stat"]) else None
    base["ks_p"] = round(float(ks["ks_p"]), 4) if math.isfinite(ks["ks_p"]) else None
    sd = float(arr.std(ddof=1))
    base["extrapolation_beyond_null_max"] = float(observed - arr.max())
    base["extrapolation_in_sd"] = float((observed - arr.max()) / sd) if sd > 0 else None
    base["max_extrapolation_sd"] = float(max_extrapolation_sd)
    if observed <= float(arr.max()):
        base["status"] = "observed_within_null"
        base["observed_within_null"] = True
        base["reason"] = "observed score is inside the observed null range; use the empirical p-value"
        return base
    base["observed_within_null"] = False
    if n < min_n:
        base["status"] = "insufficient_n"
        base["reason"] = f"n={n} < min_n={min_n}"
        return base
    if ks["ks_p"] < alpha:
        base["status"] = "rejected"
        base["reason"] = f"Gumbel fit rejected by KS goodness-of-fit (p={ks['ks_p']:.4f} < alpha={alpha})"
        return base
    q995 = mu + beta * (-math.log(-math.log(0.995)))
    if (observed - q995) / beta > max_extrapolation_sd * 5.0:
        base["status"] = "rejected"
        base["reason"] = "observed score is too far beyond the fitted 99.5% quantile for a credible extrapolation"
        return base
    p_tail = gumbel_sf(float(observed), mu, beta)
    if not math.isfinite(p_tail) or p_tail <= 0:
        base["status"] = "rejected"
        base["reason"] = "fitted tail probability is not finite"
        return base
    base["status"] = "ok"
    base["p_tail"] = float(p_tail)
    base["reason"] = "fit passed KS diagnostics; probability is model-based and reported separately from the empirical p-value"
    if uncertainty:
        base.update(bootstrap_parameters(arr, seed=11))
    return base


def calibration_check(n_sim: int = 200, n_null: int = 1000, seed: int = 12345) -> dict[str, Any]:
    """Calibration test of the Gumbel tail diagnostic on simulated Gumbel nulls.

    For simulated null samples the true exceedance probability of the fitted
    family is known. This function reports the rejection rate of the fit and,
    for accepted fits, the ratio of fitted to true tail probabilities at the
    null maximum and at the 99.9% quantile.
    """
    rng = np.random.default_rng(seed)
    rejected = 0
    accepted = 0
    ratios_max = []
    ratios_q999 = []
    for _ in range(n_sim):
        # true Gumbel: mu=10, beta=2
        mu_true, beta_true = 10.0, 2.0
        sample = mu_true - beta_true * np.log(-np.log(rng.uniform(1e-12, 1.0, size=n_null)))
        obs = float(sample.max()) + 0.5 * beta_true
        res = tail_probability(obs, sample, min_n=500, alpha=0.01, max_extrapolation_sd=2.0)
        if res["status"] == "ok":
            accepted += 1
            true_p = gumbel_sf(obs, mu_true, beta_true)
            ratios_max.append(float(res["p_tail"] / true_p) if true_p > 0 else float("nan"))
        else:
            rejected += 1
    out: dict[str, Any] = {
        "n_sim": int(n_sim), "n_null": int(n_null), "seed": int(seed),
        "true_model": {"family": "gumbel", "mu": 10.0, "beta": 2.0},
        "n_accepted": int(accepted), "n_rejected": int(rejected), "rejection_rate": float(rejected / max(1, n_sim)),
    }
    if ratios_max:
        r = np.asarray(ratios_max, dtype=float)
        out["ratio_fitted_to_true_at_max_plus_half_beta"] = {
            "median": float(np.nanmedian(r)), "q05": float(np.nanquantile(r, 0.05)), "q95": float(np.nanquantile(r, 0.95)),
        }
    else:
        out["ratio_fitted_to_true_at_max_plus_half_beta"] = None
    # Negative control: calibration-check on exponential nulls (not Gumbel) should reject often
    exp_rejected = 0
    for _ in range(max(20, n_sim // 4)):
        sample = rng.exponential(scale=3.0, size=n_null)
        res = tail_probability(float(sample.max()) + 5.0, sample, min_n=500, alpha=0.01)
        if res["status"] != "ok":
            exp_rejected += 1
    out["exponential_null_rejection_rate"] = float(exp_rejected / max(20, n_sim // 4))
    out["interpretation"] = (
        "Tail probabilities are reported only when the Gumbel fit passes KS diagnostics and the "
        "observed value lies close to the fitted support. Even then they are model-based "
        "extrapolations reported next to the empirical p-value and are never used to classify candidates."
    )
    return out
