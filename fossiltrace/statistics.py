"""Statistical validation framework (v1.1.0, corrected).

Empirical p-values use only the non-parametric estimator

    p = (1 + #{null >= observed}) / (1 + n_replicates)

so an empirical p-value is never zero. For n replicates the smallest attainable
p-value (the resolution floor) is 1/(n+1) and is reported with every p-value.
Extreme-value extrapolation is NOT used here; see ``tail_model.py`` for an
optional, diagnostic-only extreme-value analysis that never replaces the
empirical p-value and never changes a candidate category.

Null models available (each matched to a different question):

* ``shuffle``       monomer (amino-acid composition preserving) shuffle of a
                    protein fragment: "is the score explained by composition?"
* ``dinucleotide``  dinucleotide-preserving shuffle of a DNA sequence
                    (Altschul-Erickson style Eulerian walk): "is the DNA-level
                    signal explained by local base composition?"
* ``reverse``       reversed sequence (weak, non-compositional control).
* ``random``        uniform random sequence of the same length.

Multiple testing: Benjamini-Hochberg (BH, independence / positive dependence) and
Benjamini-Yekutieli (BY, arbitrary dependence) are provided. The caller must
declare the testing family explicitly; see ``multiple_testing_record``.
"""
from __future__ import annotations

import math
from typing import Any, Callable, Iterable, Sequence

import numpy as np

from .utils import percentile_rank

ALPHABET_AA = "ACDEFGHIKLMNPQRSTVWY"


# --------------------------------------------------------------------------- null sequence generators
def shuffle_sequence(seq: str, rng: np.random.Generator) -> str:
    """Composition-preserving shuffle (uniform random permutation)."""
    arr = np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8).copy()
    rng.shuffle(arr)
    return arr.tobytes().decode("ascii", errors="replace")


def shuffle_dinucleotide(seq: str, rng: np.random.Generator) -> str:
    """Dinucleotide-preserving DNA shuffle (randomised Eulerian trail).

    Treats the sequence as a trail through a directed multigraph whose vertices
    are nucleotides and whose edges are dinucleotides. A randomised Hierholzer
    walk over the full edge multiset yields a new sequence with exactly the
    same dinucleotide counts (and therefore the same mononucleotide counts).
    """
    s = seq.upper()
    if len(s) < 4:
        return shuffle_sequence(s, rng)
    alphabet = sorted(set(s))
    idx = {b: i for i, b in enumerate(alphabet)}
    k = len(alphabet)
    edges: list[list[int]] = [[] for _ in range(k)]
    for a, b in zip(s[:-1], s[1:]):
        edges[idx[a]].append(idx[b])
    # choose a valid start vertex for an Eulerian trail: out - in == 1 if present
    outdeg = np.array([len(e) for e in edges], dtype=int)
    indeg = np.zeros(k, dtype=int)
    for e in edges:
        for v in e:
            indeg[v] += 1
    diff = outdeg - indeg
    if np.any(diff == 1):
        start = int(np.flatnonzero(diff == 1)[0])
    else:
        # closed trail: start at the original first base so that mononucleotide
        # counts are identical to the input
        start = idx[s[0]]
    # randomised Hierholzer: random outgoing edge order at every vertex
    for e in edges:
        rng.shuffle(e)
    pointer = [0] * k
    stack = [start]
    trail: list[int] = []
    while stack:
        v = stack[-1]
        if pointer[v] < len(edges[v]):
            w = edges[v][pointer[v]]
            pointer[v] += 1
            stack.append(w)
        else:
            trail.append(stack.pop())
    trail.reverse()
    if len(trail) != len(s):
        return shuffle_sequence(s, rng)
    return "".join(alphabet[v] for v in trail)


def reversed_sequence(seq: str) -> str:
    return seq[::-1]


def random_sequence(length: int, rng: np.random.Generator, alphabet: str = ALPHABET_AA) -> str:
    idx = rng.integers(0, len(alphabet), size=length)
    return "".join(alphabet[i] for i in idx)


NULL_MODELS: dict[str, dict[str, str]] = {
    "shuffle": {
        "name": "composition-preserving monomer shuffle",
        "null_hypothesis": "The score is explained by amino-acid composition alone.",
        "assumptions": "Residue frequencies are fixed; sequence order is exchangeable.",
        "limitations": "Destroys local motifs and low-complexity runs; may be too easy for structured composition bias.",
    },
    "dinucleotide": {
        "name": "dinucleotide-preserving DNA shuffle",
        "null_hypothesis": "The DNA-level signal is explained by local base composition and dinucleotide usage.",
        "assumptions": "Dinucleotide counts are fixed; codons are not treated as units.",
        "limitations": "Does not preserve codon usage exactly; occasional degenerate draws for unusual compositions.",
    },
    "reverse": {
        "name": "reversed sequence",
        "null_hypothesis": "The score is explained by amino-acid composition without directional motifs.",
        "assumptions": "None beyond composition.",
        "limitations": "Only one draw per sequence; not a distribution.",
    },
    "random": {
        "name": "uniform random sequence",
        "null_hypothesis": "The score is explained by sequence length alone.",
        "assumptions": "Uniform amino-acid frequencies.",
        "limitations": "Ignores composition; use only as a weak negative control.",
    },
}


def null_distribution(
    seq: str,
    score_fn: Callable[[str], float],
    n_replicates: int,
    seed: int,
    mode: str = "shuffle",
) -> list[float]:
    """Build null scores under a named null model (see NULL_MODELS)."""
    rng = np.random.default_rng(seed)
    out: list[float] = []
    if mode == "reversed":
        return [float(score_fn(seq[::-1]))]
    for _ in range(n_replicates):
        if mode == "random":
            s = random_sequence(len(seq), rng)
        elif mode == "dinucleotide":
            s = shuffle_dinucleotide(seq, rng)
        else:
            s = shuffle_sequence(seq, rng)
        out.append(float(score_fn(s)))
    return out


def extend_null_distribution(
    seq: str,
    score_fn: Callable[[str], float],
    existing: Sequence[float],
    n_extra: int,
    seed: int,
    mode: str = "shuffle",
) -> list[float]:
    """Additional null replicates with an independent deterministic stream.

    The returned list is a new list: existing + additional replicates. The seed is
    recorded by the caller so the total null sample is exactly reproducible.
    """
    if n_extra <= 0:
        return [float(x) for x in existing]
    extra = null_distribution(seq, score_fn, int(n_extra), int(seed), mode=mode)
    return [float(x) for x in existing] + extra


# --------------------------------------------------------------------------- empirical p-values
def empirical_p(observed: float, null_scores: Sequence[float], tail_calibrate: bool = False) -> dict[str, Any]:
    """Empirical p-value from a null distribution.

    p = (1 + #{null >= observed}) / (1 + n_replicates); never zero.
    The parameter ``tail_calibrate`` is accepted for backward compatibility only
    and has no effect: extrapolated tail probabilities are never reported here.
    """
    null = np.asarray(list(null_scores), dtype=float)
    n = int(null.size)
    if n == 0:
        return {
            "p_value": 1.0, "p_empirical": 1.0, "p_method": "not_calibrated", "n_replicates": 0,
            "resolution": None, "at_resolution_floor": False, "n_ge": 0,
            "null_mean": 0.0, "null_sd": 0.0, "z_score": 0.0, "null_max": 0.0, "null_min": 0.0, "null_q95": 0.0,
        }
    n_ge = int(np.sum(null >= observed))
    p_emp = (1.0 + n_ge) / (1.0 + n)
    sd = float(null.std(ddof=1)) if n > 1 else 0.0
    mean = float(null.mean())
    z = (float(observed) - mean) / sd if sd > 0 else 0.0
    resolution = 1.0 / (1.0 + n)
    at_floor = bool(p_emp <= resolution + 1e-12)
    return {
        "p_value": float(p_emp),
        "p_empirical": float(p_emp),
        "p_method": "empirical",
        "resolution": float(resolution),
        "at_resolution_floor": at_floor,
        "n_replicates": n,
        "n_ge": n_ge,
        "null_mean": mean,
        "null_sd": sd,
        "z_score": float(z),
        "null_max": float(null.max()),
        "null_min": float(null.min()),
        "null_q95": float(np.quantile(null, 0.95)),
    }


# --------------------------------------------------------------------------- multiple testing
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


def benjamini_yekutieli(pvalues: Iterable[float]) -> list[float]:
    """Benjamini-Yekutieli adjusted q-values (arbitrary dependence)."""
    p = np.asarray(list(pvalues), dtype=float)
    m = p.size
    if m == 0:
        return []
    c = float(np.sum(1.0 / np.arange(1, m + 1)))
    q = np.asarray(benjamini_hochberg(p), dtype=float) * c
    return [float(min(1.0, max(0.0, x))) for x in q]


def adjust_pvalues(pvalues: Iterable[float], method: str = "bh") -> list[float]:
    method = method.lower()
    if method == "bh":
        return benjamini_hochberg(pvalues)
    if method == "by":
        return benjamini_yekutieli(pvalues)
    raise ValueError(f"Unknown multiple-testing method: {method}")


def multiple_testing_record(
    hypotheses: dict[str, Any],
    n_tests: int,
    method: str = "bh",
) -> dict[str, Any]:
    """Describe the declared testing family and correction procedure."""
    return {
        "procedure": {"bh": "Benjamini-Hochberg", "by": "Benjamini-Yekutieli"}.get(method.lower(), method),
        "method": method.lower(),
        "n_hypotheses_total": int(hypotheses.get("n_hypotheses_total", 0)),
        "n_screened": int(hypotheses.get("n_screened", 0)),
        "n_tested": int(n_tests),
        "n_not_tested": int(max(0, int(hypotheses.get("n_hypotheses_total", 0)) - int(n_tests))),
        "family_definition": hypotheses.get("family_definition", ""),
        "dependence_assumption": hypotheses.get("dependence_assumption", ""),
        "selection_accounting": hypotheses.get("selection_accounting", ""),
        "global_fdr_claim": bool(hypotheses.get("global_fdr_claim", False)),
    }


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
        "resolution": float(1.0 / (1.0 + arr.size)),
    }
    if observed is not None:
        d["observed"] = float(observed)
        d["percentile"] = float(100.0 * np.mean(arr <= observed))  # 0-100, fraction of null <= observed
        d["empirical_tail_p"] = float(percentile_rank(arr, observed))  # (1 + #{null >= observed}) / (1 + n)
    return d
