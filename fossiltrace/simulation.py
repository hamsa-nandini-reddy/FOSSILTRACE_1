"""Synthetic degradation and simulation laboratory.

Synthetic data are used ONLY to test algorithmic behaviour under controlled conditions.
They are never presented as biological validation and are stored in experiments/simulation/.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Callable

import numpy as np

from . import __version__
from .align import local_align
from .config import Config, get_logger
from .experiments import ExperimentStore, create_manifest, database_versions, finalize_manifest
from .genome import low_complexity_fraction
from .hmm import ProfileModel, score_profile
from .references import ReferenceLibrary, ReferenceProtein
from .translate import find_stop_delimited_segments, six_frame_translate, translate_region
from .utils import utc_now, write_json

LOG = get_logger("fossiltrace.simulation")
AA = "ACDEFGHIKLMNPQRSTVWY"
CODONS_FOR = {
    "A": ["GCT", "GCC", "GCA", "GCG"], "R": ["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"], "N": ["AAT", "AAC"],
    "D": ["GAT", "GAC"], "C": ["TGT", "TGC"], "Q": ["CAA", "CAG"], "E": ["GAA", "GAG"], "G": ["GGT", "GGC", "GGA", "GGG"],
    "H": ["CAT", "CAC"], "I": ["ATT", "ATC", "ATA"], "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"],
    "K": ["AAA", "AAG"], "M": ["ATG"], "F": ["TTT", "TTC"], "P": ["CCT", "CCC", "CCA", "CCG"],
    "S": ["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"], "T": ["ACT", "ACC", "ACA", "ACG"],
    "W": ["TGG"], "Y": ["TAT", "TAC"], "V": ["GTT", "GTC", "GTA", "GTG"],
}
STOPS = ["TAA", "TAG", "TGA"]

ProgressCb = Callable[[float, str], None] | None


# ---------------------------------------------------------------------------
# Degradation primitives
# ---------------------------------------------------------------------------

def substitute_protein(seq: str, rate: float, rng: np.random.Generator) -> str:
    out = []
    for ch in seq:
        if rng.random() < rate:
            choices = [a for a in AA if a != ch]
            out.append(choices[int(rng.integers(0, len(choices)))])
        else:
            out.append(ch)
    return "".join(out)


def indel_protein(seq: str, rate: float, rng: np.random.Generator, max_indel: int = 3) -> str:
    """Random amino-acid insertions and deletions."""
    out = list(seq)
    i = 0
    while i < len(out):
        r = rng.random()
        if r < rate / 2 and len(out) > 20:
            del out[i : i + int(rng.integers(1, max_indel + 1))]
            continue
        elif r < rate:
            ins = "".join(AA[int(rng.integers(0, 20))] for _ in range(int(rng.integers(1, max_indel + 1))))
            out[i:i] = list(ins)
        i += 1
    return "".join(out)


def truncate_protein(seq: str, keep_fraction: float, rng: np.random.Generator, mode: str = "right") -> str:
    if keep_fraction >= 1.0:
        return seq
    n = max(20, int(len(seq) * keep_fraction))
    if mode == "right":
        return seq[:n]
    if mode == "left":
        return seq[-n:]
    start = int(rng.integers(0, max(1, len(seq) - n + 1)))
    return seq[start : start + n]


def fragment_protein(seq: str, n_pieces: int, rng: np.random.Generator) -> list[str]:
    if n_pieces <= 1:
        return [seq]
    cuts = sorted(int(rng.integers(0, len(seq))) for _ in range(n_pieces - 1))
    pieces = []
    prev = 0
    for c in cuts + [len(seq)]:
        if c - prev >= 20:
            pieces.append(seq[prev:c])
        prev = c
    return pieces or [seq]


def degrade_protein(
    seq: str,
    substitution_rate: float = 0.0,
    indel_rate: float = 0.0,
    truncation: float = 1.0,
    fragment_pieces: int = 1,
    rng: np.random.Generator | None = None,
) -> list[str]:
    """Apply protein-level degradation; returns the list of degraded fragments."""
    rng = rng or np.random.default_rng(0)
    s = seq
    if substitution_rate > 0:
        s = substitute_protein(s, substitution_rate, rng)
    if indel_rate > 0:
        s = indel_protein(s, indel_rate, rng)
    if truncation < 1.0:
        s = truncate_protein(s, truncation, rng)
    return fragment_protein(s, fragment_pieces, rng)


def protein_to_dna(seq: str, rng: np.random.Generator) -> str:
    """Encode a protein with random synonymous codons (synthetic DNA for simulation only)."""
    out = []
    for ch in seq:
        codons = CODONS_FOR.get(ch)
        if not codons:
            continue
        out.append(codons[int(rng.integers(0, len(codons)))])
    return "".join(out) + "TAA"


def mutate_dna(
    dna: str,
    subst_rate: float = 0.0,
    frameshift_count: int = 0,
    stop_introduction_rate: float = 0.0,
    rng: np.random.Generator | None = None,
) -> str:
    """Apply DNA-level substitutions, frameshift-causing indels and premature stops."""
    rng = rng or np.random.default_rng(0)
    arr = list(dna)
    bases = "ACGT"
    if subst_rate > 0:
        for i in range(len(arr)):
            if rng.random() < subst_rate:
                arr[i] = bases[int(rng.integers(0, 3))]
    # frameshift indels (insertion or deletion of 1-2 bases) at random positions
    for _ in range(frameshift_count):
        if len(arr) < 30:
            break
        pos = int(rng.integers(5, len(arr) - 5))
        if rng.random() < 0.5:
            del arr[pos : pos + int(rng.integers(1, 3))]
        else:
            arr[pos:pos] = [bases[int(rng.integers(0, 4))] for _ in range(int(rng.integers(1, 3)))]
    # premature stop codons
    if stop_introduction_rate > 0:
        n_codons = len(arr) // 3
        for c in range(1, n_codons):
            if rng.random() < stop_introduction_rate:
                stop = STOPS[int(rng.integers(0, 3))]
                arr[3 * c : 3 * c + 3] = list(stop)
    return "".join(arr)


# ---------------------------------------------------------------------------
# Detection helpers (shared with benchmark.py)
# ---------------------------------------------------------------------------

_FAST_ALIGNER: Any = None
_FAST_ALIGNER_CHECKED = False


def _fast_align_score(seq: str, ref: str) -> float | None:
    """Optional Biopython C aligner (local, BLOSUM62, gap open 11, extend 1).

    Validated once on probe sequences against ``fossiltrace.align.local_align`` before
    use; if any score differs or Biopython is unavailable, returns None so the
    caller uses the FOSSILTRACE aligner. Only used for high-volume blank scoring
    in benchmark/simulation sweeps; the production pipeline always uses local_align.
    """
    global _FAST_ALIGNER, _FAST_ALIGNER_CHECKED
    if not _FAST_ALIGNER_CHECKED:
        _FAST_ALIGNER_CHECKED = True
        try:
            from Bio import Align
            from Bio.Align import substitution_matrices

            al = Align.PairwiseAligner()
            al.mode = "local"
            al.substitution_matrix = substitution_matrices.load("BLOSUM62")
            al.open_gap_score = -11
            al.extend_gap_score = -1
            probes = [
                ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKKVQVKVKALPDAQFEVVHSLAKWK"),
                ("MKTAYIAKQRQISFVKSHFSRQLEERL", "MKTAYIAKQRRQISFVKSHFSRQLEERL"),
                ("ACDEFGHIKLMNPQRSTVWYACDEFGHIKL", "YYACDEFGHIKLMNPQRSTVWYACDEFGWW"),
            ]
            ok = all(float(al.score(a, b)) == float(local_align(a, b, traceback=False)["score"]) for a, b in probes)
            _FAST_ALIGNER = al if ok else None
        except Exception:
            _FAST_ALIGNER = None
    if _FAST_ALIGNER is None:
        return None
    try:
        return float(_FAST_ALIGNER.score(seq, ref))
    except Exception:
        return None


def best_pairwise_vs_family(seq: str, refs: list[ReferenceProtein]) -> tuple[int, str, float]:
    best_score = -1.0
    best_id = ""
    best_ref_seq = ""
    for ref in refs:
        sc = _fast_align_score(seq, ref.sequence)
        if sc is None:
            sc = float(local_align(seq, ref.sequence, traceback=False)["score"])
        if sc > best_score:
            best_score, best_id, best_ref_seq = sc, ref.id, ref.sequence
    if not best_id:
        return (0, "", 0.0)
    # identity is reported for the best-scoring reference only (FOSSILTRACE traceback)
    aln = local_align(seq, best_ref_seq, traceback=True) if _FAST_ALIGNER is not None else None
    pct_identity = float(aln["pct_identity"]) if aln is not None else float(local_align(seq, best_ref_seq, traceback=False)["pct_identity"])
    return (int(round(max(0.0, best_score))), best_id, pct_identity)


def detect_protein_sequence(
    seq: str,
    model: ProfileModel | None,
    refs: list[ReferenceProtein],
    thresholds: dict[str, float],
) -> dict[str, Any]:
    hmm_bits = float(score_profile(model, seq, traceback=False)["score_bits"]) if model is not None else 0.0
    pair_score, pair_ref, pair_id = best_pairwise_vs_family(seq, refs) if refs else (0, "", 0.0)
    lc = low_complexity_fraction(seq)
    hmm_dec = hmm_bits >= thresholds.get("hmm", 1e9)
    pair_dec = pair_score >= thresholds.get("pairwise", 1e9)
    integrated = thresholds.get("integrated_components")
    if integrated:
        integ_score = 0.5 * (hmm_bits / max(1e-6, integrated[0])) + 0.5 * (pair_score / max(1e-6, integrated[1])) - 0.5 * lc
        integ_dec = integ_score >= 1.0
    else:
        integ_score = 0.0
        integ_dec = False
    return {
        "hmm_bits": round(hmm_bits, 3),
        "pairwise_score": float(pair_score),
        "pairwise_ref": pair_ref,
        "pairwise_pct_identity": round(pair_id, 2),
        "low_complexity_fraction": round(lc, 4),
        "integrated_score": round(float(integ_score), 4),
        "detected_hmm": bool(hmm_dec),
        "detected_pairwise": bool(pair_dec),
        "detected_integrated": bool(integ_dec),
    }


def detect_dna_sequence(
    dna: str,
    model: ProfileModel | None,
    refs: list[ReferenceProtein],
    thresholds: dict[str, float],
    min_aa: int = 30,
) -> dict[str, Any]:
    """Six-frame translate DNA, keep all stop-delimited fragments, detect on any fragment."""
    res = translate_region(dna, "sim", chrom="sim", region_start=0, min_aa=min_aa)
    frags = res["fragments"]
    best = {"hmm_bits": 0.0, "pairwise_score": 0.0, "detected_hmm": False, "detected_pairwise": False, "detected_integrated": False, "integrated_score": 0.0, "n_fragments": len(frags), "frames_used": [], "low_complexity_fraction": 0.0}
    for f in frags:
        d = detect_protein_sequence(f.sequence, model, refs, thresholds)
        if d["hmm_bits"] > best["hmm_bits"]:
            best["hmm_bits"] = d["hmm_bits"]
        if d["pairwise_score"] > best["pairwise_score"]:
            best["pairwise_score"] = d["pairwise_score"]
        if d["integrated_score"] >= best["integrated_score"]:
            best["integrated_score"] = d["integrated_score"]
        best["detected_hmm"] = best["detected_hmm"] or d["detected_hmm"]
        best["detected_pairwise"] = best["detected_pairwise"] or d["detected_pairwise"]
        best["detected_integrated"] = best["detected_integrated"] or d["detected_integrated"]
        if d["detected_hmm"] or d["detected_pairwise"] or d["detected_integrated"]:
            best["frames_used"].append(f.frame_name)
    best["frames_used"] = sorted(set(best["frames_used"]))
    return best


# ---------------------------------------------------------------------------
# Simulation laboratory experiment
# ---------------------------------------------------------------------------

def default_simulation_options() -> dict[str, Any]:
    return {
        "family": "RVT_1",
        "n_sequences": 4,
        "seeds": [11, 29, 47],
        "substitution_rates": [0.0, 0.2, 0.4, 0.6],
        "indel_rate": 0.0,
        "frameshift_counts": [0, 2, 6],
        "stop_rate": 0.02,
        "level": "both",
        "min_fragment_aa": 30,
        "random_seed": 20261224,
    }


def load_benchmark_reference_data(cfg: Config) -> dict[str, Any]:
    """Return held-out positive sequences and negative controls grouped by family."""
    from .genome import parse_fasta

    bench = cfg.data_dir / "benchmark"
    positives: dict[str, list[tuple[str, str]]] = {}
    for p in sorted(bench.glob("positives_*.fasta")):
        fam = p.stem.replace("positives_", "")
        positives[fam] = [(r.id, r.sequence) for r in parse_fasta(p)]
    negatives: list[tuple[str, str]] = []
    neg_path = bench / "negatives_globin.fasta"
    if neg_path.exists():
        negatives = [(r.id, r.sequence) for r in parse_fasta(neg_path)]
    return {"positives": positives, "negatives": negatives}


def run_simulation_experiment(cfg: Config, options: dict[str, Any] | None = None, mirror: bool = True, progress: ProgressCb = None) -> dict[str, Any]:
    """Run a configurable synthetic degradation experiment and store it as an experiment."""
    cfg = cfg or Config()
    cfg.ensure_dirs()
    opts = {**default_simulation_options(), **(options or {})}
    store = ExperimentStore(cfg)
    eid, exp_dir = store.create("simulation", prefix="sim")
    out_dir = exp_dir / "outputs"
    library = ReferenceLibrary.from_builtin(cfg.data_dir)
    data = load_benchmark_reference_data(cfg)
    fam = opts["family"]
    positives = data["positives"].get(fam, [])
    if not positives:
        raise ValueError(f"No held-out positive sequences for family {fam}")
    refs = library.proteins_for_family(fam)
    # Training-partition-only profile: the Pfam full-family HMM is not used, so that
    # no test-family information enters the model used on degraded test positives.
    from .profile_build import build_profile_from_sequences

    model = build_profile_from_sequences(
        [r.sequence for r in refs], name=f"FOSSILTRACE_training_profile_{fam}", accession=f"TRAINPROF_{fam}",
        description=f"Training-partition-only profile for simulation ({fam}); not Pfam HMM",
    )["model"] if refs else None
    # Empirical thresholds from negative controls: 95th percentile of negative scores.
    rng_t = np.random.default_rng(int(opts.get("random_seed", 1)))
    neg_scores_hmm = []
    neg_scores_pair = []
    for _, seq in data["negatives"]:
        if model is not None:
            neg_scores_hmm.append(float(score_profile(model, seq, traceback=False)["score_bits"]))
        if refs:
            neg_scores_pair.append(float(best_pairwise_vs_family(seq, refs)[0]))
    # add composition-matched shuffles of positives as extra negatives
    from .statistics import shuffle_sequence

    for _, seq in positives[: opts.get("n_sequences", 4)]:
        for _ in range(3):
            sh = shuffle_sequence(seq, rng_t)
            if model is not None:
                neg_scores_hmm.append(float(score_profile(model, sh, traceback=False)["score_bits"]))
            if refs:
                neg_scores_pair.append(float(best_pairwise_vs_family(sh, refs)[0]))
    hmm_thr = float(np.quantile(neg_scores_hmm, 0.95)) if neg_scores_hmm else float("inf")
    pair_thr = float(np.quantile(neg_scores_pair, 0.95)) if neg_scores_pair else float("inf")
    thresholds = {"hmm": hmm_thr, "pairwise": pair_thr, "integrated_components": (max(1.0, hmm_thr), max(1.0, pair_thr))}

    steps = [
        "Select held-out family positives, unrelated globin negatives and shuffled controls",
        "Derive empirical 95th-percentile detection thresholds from negative controls",
        "Apply synthetic protein-level degradation and DNA-level frameshift/stop simulation",
        "Score every replicate with profile-HMM, pairwise alignment and integrated score",
        "Report detection rates by condition; store results separately from biological data",
    ]
    manifest = create_manifest(
        eid,
        "simulation",
        f"Synthetic degradation simulation for {fam}",
        [{"name": "positives", "path": f"benchmark/positives_{fam}.fasta", "sha256": ""}],
        {**opts, "threshold_hmm": hmm_thr, "threshold_pairwise": pair_thr},
        ["held-out UniProt/Pfam members (positive controls)", "globin unrelated proteins and composition-preserving shuffles (negative controls)", "synthetic degradation (this experiment)"],
        database_versions(cfg, library.meta),
        {
            "synthetic_only": True,
            "threshold_method": "95th percentile of negative-control scores for the family",
            "profile_source": "training-partition-only profile built by FOSSILTRACE (Pfam full-family HMM not used)",
            "note": "Synthetic experiments test algorithmic behaviour only; they are not biological validation.",
        },
        steps,
        status="running",
    )
    store.save_manifest("simulation", eid, manifest)
    rows: list[dict[str, Any]] = []
    try:
        n_seq = max(1, int(opts.get("n_sequences", 4)))
        seeds = list(opts.get("seeds", [11]))
        work = positives[:n_seq]
        if progress:
            progress(0.05, "Simulating protein-level degradation")
        # Protein-level: substitution rates
        for rate in opts.get("substitution_rates", []):
            for seed in seeds:
                for pid, seq in work:
                    rng = np.random.default_rng(int(seed) + int(rate * 1000))
                    deg = degrade_protein(seq, substitution_rate=float(rate), indel_rate=float(opts.get("indel_rate", 0.0)), rng=rng)
                    d = detect_protein_sequence(deg[0], model, refs, thresholds)
                    rows.append({"level": "protein", "condition": "substitution", "parameter": float(rate), "seed": int(seed), "sequence_id": pid, **d})
        # Protein-level: indels
        for ind in [0.01, 0.03, 0.06]:
            for seed in seeds:
                for pid, seq in work:
                    rng = np.random.default_rng(int(seed) + 500 + int(ind * 1000))
                    deg = degrade_protein(seq, substitution_rate=0.2, indel_rate=float(ind), rng=rng)
                    d = detect_protein_sequence(deg[0], model, refs, thresholds)
                    rows.append({"level": "protein", "condition": "indel", "parameter": float(ind), "seed": int(seed), "sequence_id": pid, **d})
        # Protein-level: truncation and fragmentation
        for tr in [0.75, 0.5, 0.35]:
            for seed in seeds:
                for pid, seq in work:
                    rng = np.random.default_rng(int(seed) + 900 + int(tr * 100))
                    deg = degrade_protein(seq, substitution_rate=0.15, truncation=float(tr), rng=rng)
                    d = detect_protein_sequence(deg[0], model, refs, thresholds)
                    rows.append({"level": "protein", "condition": "truncation", "parameter": float(tr), "seed": int(seed), "sequence_id": pid, **d})
        for pieces in [2, 3, 4]:
            for seed in seeds:
                for pid, seq in work:
                    rng = np.random.default_rng(int(seed) + 1300 + pieces)
                    pieces_list = degrade_protein(seq, substitution_rate=0.15, fragment_pieces=pieces, rng=rng)
                    best = {"hmm_bits": 0.0, "pairwise_score": 0.0, "integrated_score": 0.0, "detected_hmm": False, "detected_pairwise": False, "detected_integrated": False, "low_complexity_fraction": 0.0}
                    for piece in pieces_list:
                        d = detect_protein_sequence(piece, model, refs, thresholds)
                        for k in ("detected_hmm", "detected_pairwise", "detected_integrated"):
                            best[k] = best[k] or d[k]
                        for k in ("hmm_bits", "pairwise_score", "integrated_score"):
                            best[k] = max(best[k], d[k])
                    rows.append({"level": "protein", "condition": "fragmentation", "parameter": float(pieces), "seed": int(seed), "sequence_id": pid, **best})
        if progress:
            progress(0.45, "Simulating DNA-level reading-frame disruption (six-frame translation)")
        # DNA-level: substitutions and frameshifts
        for subst in [0.0, 0.02, 0.05]:
            for fs in opts.get("frameshift_counts", [0, 2, 6]):
                for seed in seeds:
                    for pid, seq in work[: max(2, n_seq // 2)]:
                        rng = np.random.default_rng(int(seed) + 2000 + int(subst * 1000) + int(fs) * 13)
                        dna = protein_to_dna(seq, rng)
                        mut = mutate_dna(dna, subst_rate=float(subst), frameshift_count=int(fs), stop_introduction_rate=float(opts.get("stop_rate", 0.0)), rng=rng)
                        d = detect_dna_sequence(mut, model, refs, thresholds, min_aa=int(opts.get("min_fragment_aa", 30)))
                        rows.append({"level": "dna_six_frame", "condition": "substitutions+frameshifts", "parameter": float(fs), "seed": int(seed), "sequence_id": pid, "substitution_rate": float(subst), **d})
        if progress:
            progress(0.8, "Summarising detection rates")
        import pandas as pd

        df = pd.DataFrame(rows)
        df.to_csv(out_dir / "simulation_results.csv", index=False)
        # summary
        summary_rows = []
        for (level, cond, param), grp in df.groupby(["level", "condition", "parameter"]):
            summary_rows.append(
                {
                    "level": level,
                    "condition": cond,
                    "parameter": float(param),
                    "n": int(len(grp)),
                    "hmm_detection_rate": round(float(grp["detected_hmm"].mean()), 4),
                    "pairwise_detection_rate": round(float(grp["detected_pairwise"].mean()), 4),
                    "integrated_detection_rate": round(float(grp["detected_integrated"].mean()), 4),
                    "mean_hmm_bits": round(float(grp["hmm_bits"].mean()), 2),
                    "mean_pairwise_score": round(float(grp["pairwise_score"].mean()), 2),
                }
            )
        sdf = pd.DataFrame(summary_rows).sort_values(["level", "condition", "parameter"])
        sdf.to_csv(out_dir / "simulation_summary.csv", index=False)
        summary = {
            "experiment_id": eid,
            "mode": "synthetic_simulation",
            "family": fam,
            "created_utc": utc_now(),
            "thresholds": thresholds,
            "n_replicates": int(len(df)),
            "options": opts,
            "summary_table": summary_rows,
            "note": "Synthetic experiment: results describe algorithm behaviour under controlled degradation, not biological validation.",
        }
        write_json(out_dir / "summary.json", summary)
        # figure: detection vs parameter
        try:
            _plot_simulation(sdf, out_dir / "figures" / "simulation_detection.png", fam)
        except Exception as exc:  # noqa: BLE001
            LOG.warning("Simulation figure failed: %s", exc)
        manifest = finalize_manifest(manifest, out_dir, status="completed")
        manifest["extra"]["summary"] = {"n_replicates": int(len(df)), "family": fam}
        store.save_manifest("simulation", eid, manifest)
        write_json(out_dir / "manifest.json", manifest)
        if mirror:
            mirror_dir = cfg.results_dir.parent / "simulation"
            mirror_dir.mkdir(parents=True, exist_ok=True)
            for p in out_dir.rglob("*"):
                if p.is_file():
                    rel = p.relative_to(out_dir)
                    (mirror_dir / rel).parent.mkdir(parents=True, exist_ok=True)
                    import shutil

                    shutil.copy2(p, mirror_dir / rel)
        if progress:
            progress(1.0, "Simulation completed")
        return {"experiment_id": eid, "experiment_dir": str(exp_dir), "outputs_dir": str(out_dir), "summary": summary, "results": df, "summary_table": sdf, "manifest": manifest}
    except Exception as exc:  # noqa: BLE001
        import traceback

        manifest = finalize_manifest(manifest, out_dir, status="failed", errors=[f"{type(exc).__name__}: {exc}"])
        manifest["extra"]["traceback"] = traceback.format_exc()
        store.save_manifest("simulation", eid, manifest)
        raise


def _plot_simulation(sdf: Any, out_png: Path, family: str) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), dpi=150)
    prot = sdf[sdf["level"] == "protein"]
    sub = prot[prot["condition"] == "substitution"]
    for method, label, color in [("hmm_detection_rate", "Profile-HMM", "#4cc9f0"), ("pairwise_detection_rate", "Pairwise SW", "#f4a261"), ("integrated_detection_rate", "Integrated", "#7fd1c1")]:
        axes[0].plot(sub["parameter"] * 100, sub[method], marker="o", label=label, color=color)
    axes[0].set_xlabel("Substitutions introduced (%)")
    axes[0].set_ylabel("Detection rate")
    axes[0].set_title(f"{family}: protein-level degradation")
    axes[0].set_ylim(-0.05, 1.05)
    axes[0].legend(fontsize=7)
    dna = sdf[sdf["level"] == "dna_six_frame"]
    if len(dna):
        piv = dna.groupby("parameter")[["hmm_detection_rate", "pairwise_detection_rate", "integrated_detection_rate"]].mean()
        piv.plot(ax=axes[1], marker="o")
        axes[1].set_xlabel("Frameshift-causing indels per construct")
        axes[1].set_title(f"{family}: six-frame DNA simulation")
        axes[1].set_ylim(-0.05, 1.05)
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
    fig.savefig(out_png, facecolor=fig.get_facecolor())
    fig.savefig(out_png.with_suffix(".svg"), facecolor=fig.get_facecolor())
    plt.close(fig)
