"""FOSSILTRACE analysis pipeline: the shared scientific engine for both pathways.

Pathway A (built-in investigation) and Pathway B (user uploads) call the same
tested functions in this module. Built-in, user and synthetic data are kept in
separate directories and separate experiment manifests.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd

from . import __version__
from .align import local_align
from .candidates import alternative_explanations, evaluate_evidence
from .config import Config, get_logger
from .evolution import build_evolution_tables
from .experiments import ExperimentStore, create_manifest, database_versions, finalize_manifest, new_experiment_id
from .genome import parse_fasta, validate_nucleotide
from .hmm import pyhmmer_available, score_profile
from .homology import kmer_set, profile_scan
from .phylogeny import draw_tree, run_phylogeny
from .cross_species import compute_family_null_thresholds, evaluate_cross_species
from .references import ReferenceLibrary, ReferenceProtein
from .statistics import (
    NULL_MODELS,
    benjamini_hochberg,
    extend_null_distribution,
    benjamini_yekutieli,
    empirical_p,
    multiple_testing_record,
    null_distribution,
    shuffle_sequence,
)
from .tail_model import tail_probability
from .translate import find_stop_delimited_segments as _split_stops
from .translate import translate_region
from .utils import atomic_write_text, read_json, sha256_text, utc_now, write_json
from .validation import annotate_fragment_context

LOG = get_logger("fossiltrace.pipeline")
ProgressCb = Callable[[float, str], None] | None


@dataclass
class Region:
    region_id: str
    sequence: str
    species: str = ""
    chrom: str = ""
    start: int = 0  # 0-based genomic coordinate of first base (plus strand)
    strand: str = "+"
    role: str = "focal"  # focal | context | ortholog | user
    locus_id: str = ""
    label: str = ""
    element_id: str = ""
    in_erv_context: bool = False
    feature: dict[str, Any] = field(default_factory=dict)
    is_protein: bool = False
    group: str = ""


def _load_fasta_sequence(path: Path) -> tuple[str, str]:
    recs = parse_fasta(path)
    if not recs:
        raise ValueError(f"No sequences in {path}")
    return recs[0].id, recs[0].sequence


# ---------------------------------------------------------------------------
# Region construction for the built-in dataset
# ---------------------------------------------------------------------------

def load_builtin_inputs(cfg: Config) -> tuple[dict[str, Any], ReferenceLibrary, list[Region], list[dict[str, Any]]]:
    dataset = read_json(cfg.data_dir / "dataset.json", None)
    if not dataset:
        raise FileNotFoundError(f"Built-in dataset not found at {cfg.data_dir}. Run scripts/build_dataset.py first.")
    library = ReferenceLibrary.from_builtin(cfg.data_dir)
    regions: list[Region] = []
    window_rows: list[dict[str, Any]] = []
    human_seqs: dict[str, tuple[str, str]] = {}
    for lm in dataset.get("loci", []):
        lid = lm["locus_id"]
        path = cfg.data_dir / lm["sequence_file"]
        header, seq = _load_fasta_sequence(path)
        human_seqs[lid] = (header, seq)
        for el in lm.get("erv_internal_regions", []):
            s0 = int(el["start_1based"]) - 1
            e0 = int(el["end_1based"])
            off = s0 - (int(lm["start"]) - 1)
            elem_seq = seq[off : off + (e0 - s0)]
            regions.append(
                Region(
                    region_id=el["element_id"],
                    sequence=elem_seq,
                    species="homo_sapiens",
                    chrom=lm["chrom"],
                    start=s0,
                    strand="+",
                    role="focal",
                    locus_id=lid,
                    label=f"{el['repName']} ({lid})",
                    element_id=el["element_id"],
                    in_erv_context=True,
                    feature=el,
                    group="builtin_human_erv",
                )
            )
        window_region_id = f"{lid}__human_window"
        regions.append(
            Region(
                region_id=window_region_id,
                sequence=seq,
                species="homo_sapiens",
                chrom=lm["chrom"],
                start=int(lm["start"]) - 1,
                strand="+",
                role="context",
                locus_id=lid,
                label=f"{lm['label']} window",
                group="builtin_human_window",
            )
        )
        window_rows.append(
            {
                "region_id": window_region_id,
                "locus_id": lid,
                "species": "homo_sapiens",
                "label": "Human",
                "clade": "Primates",
                "status": "ok",
                "chrom": lm["chrom"],
                "window_start_1based": int(lm["start"]),
                "window_end_1based": int(lm["end"]),
                "length_bp": len(seq),
            }
        )
    for row in dataset.get("windows", []):
        if row.get("species") == "homo_sapiens":
            continue
        lid = row["locus_id"]
        rid = f"{lid}__{row['species']}"
        rec = dict(row)
        rec["region_id"] = rid
        if str(row.get("status", "")).startswith("ok") and row.get("sequence_file"):
            path = cfg.data_dir / row["sequence_file"]
            if path.exists():
                header, seq = _load_fasta_sequence(path)
                regions.append(
                    Region(
                        region_id=rid,
                        sequence=seq,
                        species=row["species"],
                        chrom=str(row.get("chrom", "")),
                        start=int(row["window_start_1based"]) - 1,
                        strand="+",
                        role="ortholog",
                        locus_id=lid,
                        label=f"{row.get('label', row['species'])} ({lid})",
                        group="builtin_ortholog_window",
                    )
                )
        window_rows.append(rec)
    return dataset, library, regions, window_rows


# ---------------------------------------------------------------------------
# Fragment generation
# ---------------------------------------------------------------------------

def fragments_from_regions(regions: list[Region], min_aa: int = 50, annotations: list[dict[str, Any]] | None = None) -> list[dict[str, Any]]:
    fragments: list[dict[str, Any]] = []
    seen: set[str] = set()
    for reg in regions:
        if reg.is_protein:
            seq = reg.sequence.replace("*", "").replace("X", "X")
            # keep stop-delimited segments
            raw = reg.sequence
            for s, e in _split_stops(raw, min_aa=min_aa):
                seg = raw[s:e]
                if not seg or seg == "*":
                    continue
                fid = f"{reg.region_id}__p_{s}_{e}"
                if fid in seen:
                    continue
                seen.add(fid)
                fragments.append(
                    {
                        "fragment_id": fid,
                        "region_id": reg.region_id,
                        "role": reg.role,
                        "locus_id": reg.locus_id,
                        "species": reg.species,
                        "label": reg.label,
                        "chrom": reg.chrom,
                        "strand": "+",
                        "frame_name": "protein",
                        "frame": 0,
                        "aa_start": s,
                        "aa_end": e,
                        "genomic_start": 0,
                        "genomic_end": 0,
                        "length_aa": len(seg),
                        "partial_5prime": s == 0,
                        "partial_3prime": e >= len(raw),
                        "sequence": seg,
                        "element_id": reg.element_id,
                        "in_erv_context": reg.in_erv_context,
                        "erv_feature": "",
                        "group": reg.group,
                    }
                )
            continue
        res = translate_region(reg.sequence, reg.region_id, reg.chrom, reg.start, min_aa=min_aa)
        for i, f in enumerate(res["fragments"]):
            fid = f"{reg.region_id}__{f.frame_name}_{f.genomic_start}_{f.genomic_end}"
            if fid in seen:
                fid = fid + f"_{i}"
            seen.add(fid)
            fragments.append(
                {
                    "fragment_id": fid,
                    "region_id": reg.region_id,
                    "role": reg.role,
                    "locus_id": reg.locus_id,
                    "species": reg.species,
                    "label": reg.label,
                    "chrom": reg.chrom,
                    "strand": f.strand,
                    "frame_name": f.frame_name,
                    "frame": f.frame,
                    "aa_start": f.aa_start,
                    "aa_end": f.aa_end,
                    "genomic_start": int(f.genomic_start),
                    "genomic_end": int(f.genomic_end),
                    "length_aa": f.length_aa,
                    "partial_5prime": bool(f.partial_5prime),
                    "partial_3prime": bool(f.partial_3prime),
                    "sequence": f.sequence,
                    "element_id": reg.element_id,
                    "in_erv_context": reg.in_erv_context,
                    "erv_feature": "",
                    "group": reg.group,
                }
            )
    if annotations:
        annotate_fragment_context(fragments, annotations)
    return fragments


# ---------------------------------------------------------------------------
# Homology scan and statistical calibration
# ---------------------------------------------------------------------------

def _rank_refs(query: str, refs: list[ReferenceProtein], top_n: int = 6, kmer_cache: dict[str, set[str]] | None = None) -> list[ReferenceProtein]:
    qk = kmer_set(query, 3)
    if not qk or not refs:
        return refs[:top_n]
    scored = []
    for r in refs:
        rk = kmer_cache.get(r.id) if kmer_cache is not None else None
        if rk is None:
            rk = kmer_set(r.sequence, 3)
            if kmer_cache is not None:
                kmer_cache[r.id] = rk
        scored.append((len(qk & rk) / len(qk), r))
    scored.sort(key=lambda x: (-x[0], x[1].id))
    return [r for _, r in scored[:top_n]]


def scan_regions(
    regions: list[Region],
    library: ReferenceLibrary,
    cfg: Config,
    calibration_replicates: int | None = None,
    pairwise_replicates: int | None = None,
    calibration_cap: int = 220,
    nonfocal_cap: int = 60,
    annotations: list[dict[str, Any]] | None = None,
    progress: ProgressCb = None,
    refs: list[ReferenceProtein] | None = None,
) -> dict[str, Any]:
    """Six-frame translate (or take protein input), scan profiles and references, calibrate."""
    t_start = time.time()
    warnings: list[str] = []
    n_cal = int(calibration_replicates if calibration_replicates is not None else cfg.calibration_replicates)
    n_pair = int(pairwise_replicates if pairwise_replicates is not None else cfg.shuffle_replicates)
    adaptive = bool(getattr(cfg, "adaptive_calibration", True))
    n_hmm_max = int(getattr(cfg, "adaptive_hmm_replicates", 999))
    n_pair_max = int(getattr(cfg, "adaptive_pairwise_replicates", 199))
    refs = list(refs) if refs is not None else list(library.proteins)
    models = library.models
    if not models:
        warnings.append("No profile HMM profiles are loaded; profile-HMM evidence is unavailable.")
    if not refs:
        warnings.append("No reference proteins are loaded; pairwise evidence is unavailable.")

    if progress:
        progress(0.02, "Building fragments from genomic regions / uploaded sequences")
    fragments = fragments_from_regions(regions, min_aa=cfg.min_fragment_aa, annotations=annotations)
    if progress:
        progress(0.08, f"Six-frame translation produced {len(fragments)} fragments")

    # ---------------- profile-HMM scan
    hmm_rows: list[dict[str, Any]] = []
    hmm_all: list[dict[str, Any]] = []
    total = max(1, len(fragments))
    for idx, frag in enumerate(fragments):
        seq = frag["sequence"]
        if models:
            best = profile_scan(models, seq, frag["fragment_id"], traceback=True, build_strings=False)
        else:
            best = {"profile_key": "", "score_bits": 0.0, "hmm_coverage": 0.0, "matched": 0, "identity": 0.0, "seq_start": 0, "seq_end": 0, "hmm_start": 0, "hmm_end": 0, "all_scores": {}}
        row = {
            "query_id": frag["fragment_id"],
            "region_id": frag["region_id"],
            "role": frag["role"],
            "species": frag["species"],
            "locus_id": frag["locus_id"],
            "length_aa": frag["length_aa"],
            "profile_key": best.get("profile_key", ""),
            "profile_accession": best.get("profile_accession", ""),
            "score_bits": round(float(best.get("score_bits", 0.0)), 4),
            "hmm_seq_start": int(best.get("seq_start", 0) or 0),
            "hmm_seq_end": int(best.get("seq_end", 0) or 0),
            "hmm_start": int(best.get("hmm_start", 0) or 0),
            "hmm_end": int(best.get("hmm_end", 0) or 0),
            "matched": int(best.get("matched", 0) or 0),
            "hmm_coverage": round(float(best.get("hmm_coverage", 0.0) or 0.0), 4),
            "hmm_identity": round(float(best.get("identity", 0.0) or 0.0), 4),
            "algorithm": "ftpv_profile_viterbi",
            "software_version": __version__,
        }
        hmm_rows.append(row)
        allsc = {"query_id": frag["fragment_id"]}
        allsc.update({k: round(float(v), 3) for k, v in (best.get("all_scores") or {}).items()})
        hmm_all.append(allsc)
        if progress and idx % 100 == 0:
            progress(0.08 + 0.42 * idx / total, f"Profile-HMM scan: {idx}/{total} fragments")
    hmm_by_q = {r["query_id"]: r for r in hmm_rows}

    # ---------------- pairwise screen (prefiltered)
    # All focal fragments and the top 12 non-focal fragments per region (by profile
    # score) are screened against the reference library; this keeps the screen
    # tractable on large ortholog windows without changing the focal analysis.
    pair_ids: set[str] = {f["fragment_id"] for f in fragments if f["role"] == "focal"}
    per_region: dict[str, list[tuple[float, str]]] = {}
    for f in fragments:
        if f["role"] == "focal":
            continue
        per_region.setdefault(f["region_id"], []).append((float(hmm_by_q[f["fragment_id"]]["score_bits"]), f["fragment_id"]))
    for rid, lst in per_region.items():
        lst.sort(reverse=True)
        for _, fid in lst[:12]:
            pair_ids.add(fid)
    if len(pair_ids) > 700:
        # keep all focal candidates, then highest profile-scoring others
        focal_ids = {f["fragment_id"] for f in fragments if f["role"] == "focal"}
        others = sorted((fid for fid in pair_ids if fid not in focal_ids), key=lambda fid: -float(hmm_by_q[fid]["score_bits"]))
        pair_ids = focal_ids | set(others[: max(0, 700 - len(focal_ids))])
        warnings.append("Pairwise screening capped at 700 fragments (all focal fragments + top non-focal fragments by profile score).")
    pair_scope: dict[str, Any] = {"n_focal_fragments": sum(1 for f in fragments if f["role"] == "focal"), "n_screened": len(pair_ids), "rule": "all focal fragments plus top 12 non-focal fragments per region by profile score (cap 700)"}
    ref_kmer_cache: dict[str, set[str]] = {}
    pair_rows: list[dict[str, Any]] = []
    pair_by_q: dict[str, dict[str, Any]] = {}
    for idx, frag in enumerate(fragments):
        if frag["fragment_id"] not in pair_ids:
            continue
        seq = frag["sequence"]
        hmm_bits = float(hmm_by_q[frag["fragment_id"]]["score_bits"])
        top_refs = _rank_refs(seq, refs, top_n=4, kmer_cache=ref_kmer_cache) if refs else []
        kmer_frac = 0.0
        if top_refs:
            qk = kmer_set(seq, 3)
            rk = ref_kmer_cache.get(top_refs[0].id) or kmer_set(top_refs[0].sequence, 3)
            kmer_frac = len(qk & rk) / max(1, len(qk))
        if not top_refs or (hmm_bits < cfg.hmm_prescreen_bits and kmer_frac < 0.25):
            continue
        best_hit: dict[str, Any] | None = None
        for ref in top_refs:
            # Traceback is needed for identity and coverage reporting.
            aln = local_align(seq, ref.sequence, traceback=True)
            if best_hit is None or aln["score"] > best_hit["score"]:
                best_hit = aln
                best_hit["ref"] = ref
        if best_hit is None:
            continue
        ref = best_hit["ref"]
        row = {
            "query_id": frag["fragment_id"],
            "region_id": frag["region_id"],
            "role": frag["role"],
            "species": frag["species"],
            "locus_id": frag["locus_id"],
            "length_aa": frag["length_aa"],
            "ref_id": ref.id,
            "ref_accession": ref.accession,
            "family": ref.family,
            "ref_length": len(ref.sequence),
            "score": int(best_hit["score"]),
            "identities": int(best_hit["identities"]),
            "positives": int(best_hit["positives"]),
            "alignment_length": int(best_hit["alignment_length"]),
            "gaps": int(best_hit["gaps"]),
            "pct_identity": round(float(best_hit["pct_identity"]), 2),
            "pct_similarity": round(float(best_hit["pct_similarity"]), 2),
            "q_start": int(best_hit["q_start"]),
            "q_end": int(best_hit["q_end"]),
            "r_start": int(best_hit["r_start"]),
            "r_end": int(best_hit["r_end"]),
            "query_coverage": round(float(best_hit["query_coverage"]), 4),
            "ref_coverage": round(float(best_hit["ref_coverage"]), 4),
            "kmer_fraction_top_ref": round(kmer_frac, 4),
            "algorithm": best_hit["algorithm"],
            "software_version": best_hit["software_version"],
            "gap_open": best_hit["gap_open"],
            "gap_extend": best_hit["gap_extend"],
            "matrix": best_hit["matrix"],
        }
        pair_rows.append(row)
        pair_by_q[frag["fragment_id"]] = row
        if progress and idx % 100 == 0:
            progress(0.5 + 0.2 * idx / total, f"Pairwise alignment: {idx}/{total} fragments")
    if progress:
        progress(0.72, "Selecting candidate fragments for empirical calibration")

    # ---------------- candidate selection
    def rank_score(frag: dict[str, Any]) -> float:
        hb = float(hmm_by_q[frag["fragment_id"]]["score_bits"])
        ps = float((pair_by_q.get(frag["fragment_id"]) or {}).get("score", 0))
        return max(hb, 0.7 * ps)

    focal_pass = [f for f in fragments if f["role"] == "focal" and (float(hmm_by_q[f["fragment_id"]]["score_bits"]) >= 8.0 or float((pair_by_q.get(f["fragment_id"]) or {}).get("score", 0)) >= 25)]
    nonfocal_pool = [f for f in fragments if f["role"] != "focal" and (float(hmm_by_q[f["fragment_id"]]["score_bits"]) >= 15.0 or float((pair_by_q.get(f["fragment_id"]) or {}).get("score", 0)) >= 35)]
    nonfocal_pool.sort(key=rank_score, reverse=True)
    cal_frags = focal_pass + nonfocal_pool[:nonfocal_cap]
    if len(cal_frags) > calibration_cap:
        warnings.append(f"Calibration capped at {calibration_cap} candidates ({len(cal_frags)} passed prescreen); lower-ranked candidates were not calibrated.")
        cal_frags = sorted(cal_frags, key=rank_score, reverse=True)[:calibration_cap]
    cal_ids = {f["fragment_id"] for f in cal_frags}
    if len(fragments) > len(cal_ids):
        pass

    # ---------------- statistical calibration (empirical p only; adaptive replicates)
    refs_by_id = {r.id: r for r in refs}
    results: list[dict[str, Any]] = []
    nulls: dict[str, dict[str, list[float]]] = {}
    alignments: dict[str, dict[str, Any]] = {}
    nc = max(1, len(cal_frags))
    adaptive_log: list[dict[str, Any]] = []
    tail_notes: list[dict[str, Any]] = []
    from .genome import low_complexity_fraction, shannon_entropy

    for ci, frag in enumerate(cal_frags):
        fid = frag["fragment_id"]
        seq = frag["sequence"]
        h = hmm_by_q[fid]
        p = pair_by_q.get(fid, {})
        seed = int(cfg.random_seed + int(hashlib.sha256(fid.encode()).hexdigest()[:8], 16) % 1_000_000)
        prof_key = h.get("profile_key", "")
        model = models.get(prof_key)
        hmm_null: list[float] = []
        if model is not None:
            hmm_null = null_distribution(seq, lambda s, m=model: score_profile(m, s, traceback=False)["score_bits"], n_cal, seed, mode="shuffle")
        hmm_ep = empirical_p(float(h["score_bits"]), hmm_null)
        ref = refs_by_id.get(p.get("ref_id", "")) if p else None
        pair_null: list[float] = []
        if ref is not None and int(p.get("score", 0)) > 0:
            pair_null = null_distribution(seq, lambda s, r=ref.sequence: local_align(s, r, traceback=False)["score"], n_pair, seed + 7, mode="shuffle")
        pair_ep = empirical_p(float(p.get("score", 0)) if p else 0.0, pair_null)
        # ---- adaptive extension: extend replicate counts for promising candidates that
        # reached the stage-1 resolution floor, up to the declared budget.
        extended = False
        hmm_bits_obs = float(h.get("score_bits", 0.0))
        hmm_cov_obs = float(h.get("hmm_coverage", 0.0) or 0.0)
        pair_score_obs = float(p.get("score", 0) or 0)
        pair_cov_obs = float(p.get("query_coverage", 0.0) or 0.0)
        promising = (hmm_bits_obs >= 15.0 and hmm_cov_obs >= 0.2) or (pair_score_obs >= 25.0 and pair_cov_obs >= 0.2)
        if adaptive and promising and model is not None and (hmm_ep["at_resolution_floor"] or (pair_ep["n_replicates"] > 0 and pair_ep["at_resolution_floor"])):
            extended = True
            if n_hmm_max > n_cal and hmm_ep["at_resolution_floor"]:
                extra = n_hmm_max - n_cal
                hmm_null = extend_null_distribution(seq, lambda s, m=model: score_profile(m, s, traceback=False)["score_bits"], hmm_null, extra, seed + 100003, mode="shuffle")
                hmm_ep = empirical_p(hmm_bits_obs, hmm_null)
            if ref is not None and pair_null and n_pair_max > n_pair and pair_ep["at_resolution_floor"]:
                extra = n_pair_max - n_pair
                pair_null = extend_null_distribution(seq, lambda s, r=ref.sequence: local_align(s, r, traceback=False)["score"], pair_null, extra, seed + 200003, mode="shuffle")
                pair_ep = empirical_p(pair_score_obs, pair_null)
            adaptive_log.append({"query_id": fid, "trigger": "resolution_floor_with_promising_signal", "hmm_replicates": int(hmm_ep["n_replicates"]), "pairwise_replicates": int(pair_ep["n_replicates"])})
        # ---- optional extreme-value diagnostic: never used for classification
        hmm_tail = tail_probability(hmm_bits_obs, hmm_null) if hmm_null else {"status": "not_calibrated", "p_tail": None, "reason": "no null replicates"}
        pair_tail = tail_probability(pair_score_obs if p else 0.0, pair_null) if pair_null else {"status": "not_calibrated", "p_tail": None, "reason": "no null replicates"}
        tail_notes.append({"query_id": fid, "hmm_status": hmm_tail.get("status"), "pairwise_status": pair_tail.get("status")})
        lc = low_complexity_fraction(seq)
        ent = shannon_entropy(seq)
        frame_intact = (not frag["partial_5prime"]) and (not frag["partial_3prime"])
        rec = {
            "query_id": fid,
            "region_id": frag["region_id"],
            "element_id": frag["element_id"],
            "locus_id": frag["locus_id"],
            "species": frag["species"],
            "role": frag["role"],
            "label": frag["label"],
            "chrom": frag["chrom"],
            "strand": frag["strand"],
            "frame_name": frag["frame_name"],
            "genomic_start": int(frag["genomic_start"]),
            "genomic_end": int(frag["genomic_end"]),
            "length_aa": int(frag["length_aa"]),
            "partial_5prime": bool(frag["partial_5prime"]),
            "partial_3prime": bool(frag["partial_3prime"]),
            "frame_intact": bool(frame_intact),
            "hmm_profile": prof_key,
            "hmm_score_bits": round(float(h["score_bits"]), 3),
            "hmm_coverage": round(float(h.get("hmm_coverage", 0.0)), 4),
            "hmm_identity": round(float(h.get("hmm_identity", 0.0)), 4),
            "hmm_p": float(hmm_ep["p_value"]),
            "hmm_p_empirical": float(hmm_ep["p_empirical"]),
            "hmm_p_method": "empirical",
            "hmm_resolution": hmm_ep["resolution"],
            "hmm_at_resolution_floor": bool(hmm_ep["at_resolution_floor"]),
            "hmm_n_ge": int(hmm_ep["n_ge"]),
            "hmm_z": round(float(hmm_ep["z_score"]), 3),
            "hmm_null_mean": round(float(hmm_ep["null_mean"]), 3),
            "hmm_null_sd": round(float(hmm_ep["null_sd"]), 3),
            "hmm_null_max": round(float(hmm_ep["null_max"]), 3),
            "hmm_replicates": int(hmm_ep["n_replicates"]),
            "hmm_tail_status": str(hmm_tail.get("status")),
            "hmm_tail_p_optional": (round(float(hmm_tail["p_tail"]), 12) if hmm_tail.get("p_tail") is not None else ""),
            "hmm_tail_ks_p": (hmm_tail.get("ks_p") if hmm_tail.get("ks_p") is not None else ""),
            "hmm_tail_note": str(hmm_tail.get("reason", ""))[:220],
            "pair_ref": p.get("ref_id", ""),
            "pair_family": p.get("family", ""),
            "pairwise_score": int(p.get("score", 0)),
            "pairwise_pct_identity": round(float(p.get("pct_identity", 0.0)), 2),
            "pairwise_alignment_length": int(p.get("alignment_length", 0)),
            "pairwise_identities": int(p.get("identities", 0)),
            "pairwise_query_coverage": round(float(p.get("query_coverage", 0.0)), 4),
            "pairwise_ref_coverage": round(float(p.get("ref_coverage", 0.0)), 4),
            "pairwise_p": float(pair_ep["p_value"]),
            "pairwise_p_empirical": float(pair_ep["p_empirical"]),
            "pairwise_p_method": "empirical",
            "pairwise_resolution": pair_ep.get("resolution"),
            "pairwise_at_resolution_floor": bool(pair_ep.get("at_resolution_floor", False)),
            "pairwise_n_ge": int(pair_ep.get("n_ge", 0)),
            "pairwise_z": round(float(pair_ep["z_score"]), 3),
            "pairwise_null_mean": round(float(pair_ep["null_mean"]), 3),
            "pairwise_null_sd": round(float(pair_ep["null_sd"]), 3),
            "pairwise_null_max": round(float(pair_ep.get("null_max", 0.0)), 3),
            "pairwise_replicates": int(pair_ep["n_replicates"]),
            "pairwise_tail_status": str(pair_tail.get("status")),
            "pairwise_tail_p_optional": (round(float(pair_tail["p_tail"]), 12) if pair_tail.get("p_tail") is not None else ""),
            "pairwise_tail_ks_p": (pair_tail.get("ks_p") if pair_tail.get("ks_p") is not None else ""),
            "pairwise_tail_note": str(pair_tail.get("reason", ""))[:220],
            "adaptive_extended": bool(extended),
            "low_complexity_fraction": round(float(lc), 4),
            "entropy_bits": round(float(ent), 3),
            "in_erv_context": bool(frag.get("in_erv_context", False)),
            "erv_feature": frag.get("erv_feature", ""),
            "cross_species_support": False,
            "cross_species_status": "not_assessed",
            "cross_species_species": "",
            "cross_species_n_species_tested": 0,
            "cross_species_n_species_with_hit": 0,
            "cross_species_threshold_bits": None,
            "cross_species_null_method": "",
            "orthology_evidence": "",
            "curated_ref": "",
            "curated_pct_identity": 0.0,
            "curated_ref_coverage": 0.0,
            "curated_query_coverage": 0.0,
            "curated_external_match": False,
            "domain_intact": bool(float(h.get("hmm_coverage", 0.0)) >= 0.5 and float(h.get("score_bits", 0.0)) > 0),
            "null_generation_method": NULL_MODELS["shuffle"]["name"] + " of the query fragment (" + NULL_MODELS["shuffle"]["null_hypothesis"].lower() + ")",
        }
        results.append(rec)
        nulls[fid] = {"hmm": [round(float(x), 4) for x in hmm_null], "pairwise": [round(float(x), 4) for x in pair_null]}
        if progress and ci % 10 == 0:
            progress(0.72 + 0.25 * ci / nc, f"Empirical calibration: {ci}/{nc} candidates")

    # ---------------- multiple testing correction (declared testing family)
    testing_family = multiple_testing_record(
        {
            "n_hypotheses_total": len(fragments),
            "n_screened": len(fragments),
            "n_tested": len(results),
            "family_definition": (
                "Calibrated candidate fragments: every focal fragment and the top non-focal fragments that pass the "
                "declared prescreen rules (profile score/coverage), each tested with its single best profile-HMM hit and "
                "its single best pairwise reference hit."
            ),
            "dependence_assumption": (
                "BH assumes independence or positive regression dependence (PRDS). Benjamini-Yekutieli q-values are "
                "recorded alongside as a dependence-robust sensitivity analysis."
            ),
            "selection_accounting": (
                "Fragments excluded by the prescreen were not tested and are not counted. q-values are conditional on "
                "the prescreen selection and are NOT a genome-wide FDR over all translated fragments."
            ),
            "global_fdr_claim": False,
        },
        len(results),
        "bh",
    )
    if results:
        q_hmm = benjamini_hochberg([r["hmm_p"] for r in results])
        q_pair = benjamini_hochberg([r["pairwise_p"] for r in results])
        q_hmm_by = benjamini_yekutieli([r["hmm_p"] for r in results])
        q_pair_by = benjamini_yekutieli([r["pairwise_p"] for r in results])
        for r, qh, qp, qhb, qpb in zip(results, q_hmm, q_pair, q_hmm_by, q_pair_by):
            r["hmm_q"] = float(qh)
            r["pairwise_q"] = float(qp)
            r["hmm_q_by"] = float(qhb)
            r["pairwise_q_by"] = float(qpb)
        for r in results:
            ev = evaluate_evidence(r, {"fdr_threshold": cfg.fdr_threshold, "min_coverage": cfg.min_coverage})
            r.update(
                {
                    "pairwise_significant": ev["pairwise_significant"],
                    "hmm_significant": ev["hmm_significant"],
                    "statistically_supported": ev["statistically_supported"],
                    "suggestive_signal": ev["suggestive_signal"],
                    "inconclusive_resolution": ev["inconclusive_resolution"],
                    "composition_biased": ev["composition_biased"],
                    "independent_lines_of_evidence": ev["independent_lines_of_evidence"],
                    "independent_evidence_sources": ev["independent_evidence_sources"],
                    "category": ev["category"],
                    "category_key": ev["category_key"],
                    "category_label": ev["category_label"],
                    "category_reason": ev["reason"],
                }
            )
            r["alternative_explanations"] = " | ".join(alternative_explanations(r))
        results.sort(key=lambda r: (r["category"], r["hmm_score_bits"], r["pairwise_score"]), reverse=True)

    # ---------------- alignments for the best candidates (traceback)
    for r in results[:60]:
        frag = next((f for f in cal_frags if f["fragment_id"] == r["query_id"]), None)
        if frag is None:
            continue
        seq = frag["sequence"]
        entry: dict[str, Any] = {"query_id": r["query_id"], "length_aa": len(seq)}
        model = models.get(r["hmm_profile"])
        if model is not None:
            pr = score_profile(model, seq, traceback=True)
            entry["hmm"] = {
                "profile_key": r["hmm_profile"],
                "profile_accession": model.accession,
                "score_bits": round(pr["score_bits"], 3),
                "q_aligned": pr.get("q_aligned", ""),
                "t_aligned": pr.get("t_aligned", ""),
                "hmm_start": pr.get("hmm_start", 0),
                "hmm_end": pr.get("hmm_end", 0),
            }
        ref = refs_by_id.get(r.get("pair_ref", ""))
        if ref is not None:
            aln = local_align(seq, ref.sequence, traceback=True)
            entry["pairwise"] = {
                "ref_id": ref.id,
                "ref_accession": ref.accession,
                "family": ref.family,
                "score": aln["score"],
                "pct_identity": round(aln["pct_identity"], 2),
                "q_aligned": aln["aligned_query"],
                "r_aligned": aln["aligned_ref"],
                "q_start": aln["q_start"],
                "q_end": aln["q_end"],
                "r_start": aln["r_start"],
                "r_end": aln["r_end"],
            }
        entry["query_aligned"] = seq[:2000]
        alignments[r["query_id"]] = entry

    elapsed = time.time() - t_start
    if progress:
        progress(0.99, "Scan complete")
    return {
        "fragments": fragments,
        "hmm_rows": hmm_rows,
        "hmm_all": hmm_all,
        "pairwise_rows": pair_rows,
        "candidates": results,
        "nulls": nulls,
        "alignments": alignments,
        "calibrated_ids": sorted(cal_ids),
        "params": {
            "min_fragment_aa": cfg.min_fragment_aa,
            "min_aa": cfg.min_fragment_aa,
            "hmm_prescreen_bits": cfg.hmm_prescreen_bits,
            "pairwise_min_score_prescreen": cfg.pairwise_min_score,
            "calibration_replicates_stage1": n_cal,
            "pairwise_replicates_stage1": n_pair,
            "adaptive_calibration": adaptive,
            "adaptive_hmm_replicates_max": n_hmm_max,
            "adaptive_pairwise_replicates_max": n_pair_max,
            "adaptive_trigger": "promising signal (HMM >=15 bits and coverage >=0.2, or pairwise >=25 with coverage >=0.2) at the stage-1 empirical resolution floor",
            "adaptive_n_extended": len(adaptive_log),
            "calibration_replicates": n_cal,
            "pairwise_replicates": n_pair,
            "calibration_cap": calibration_cap,
            "nonfocal_cap": nonfocal_cap,
            "random_seed": cfg.random_seed,
            "fdr_threshold": cfg.fdr_threshold,
            "min_coverage": cfg.min_coverage,
        },
        "warnings": warnings,
        "elapsed_seconds": round(elapsed, 2),
        "n_fragments": len(fragments),
        "n_hmm_scanned": len(hmm_rows),
        "n_pairwise_screened": len(pair_rows),
        "n_calibrated": len(results),
        "pairwise_scope": pair_scope,
        "testing_family": testing_family,
        "adaptive_log": adaptive_log,
        "tail_diagnostics_summary": {
            "method": "optional gumbel_mom_tail diagnostic only; never affects p-values or categories",
            "hmm_status_counts": {s: sum(1 for t in tail_notes if t["hmm_status"] == s) for s in sorted({t["hmm_status"] for t in tail_notes})},
            "pairwise_status_counts": {s: sum(1 for t in tail_notes if t["pairwise_status"] == s) for s in sorted({t["pairwise_status"] for t in tail_notes})},
        },
        "null_models": {"candidate_calibration": NULL_MODELS["shuffle"], "all_null_models": NULL_MODELS},
    }


# ---------------------------------------------------------------------------
# Curated external match and cross-species support for built-in candidates
# ---------------------------------------------------------------------------

def _curated_matches(candidates: list[dict[str, Any]], fragments_by_id: dict[str, dict[str, Any]], library: ReferenceLibrary) -> None:
    curated = [p for p in library.proteins if p.family in ("ERVK_Pol", "ORF2_like")]
    if not curated:
        return
    for r in candidates:
        if r["role"] != "focal":
            continue
        seq = fragments_by_id[r["query_id"]]["sequence"]
        best = None
        for ref in curated:
            aln = local_align(seq, ref.sequence, traceback=True)
            if best is None or aln["score"] > best[0]:
                best = (aln["score"], ref, aln)
        if best is None:
            continue
        score, ref, aln = best
        r["curated_ref"] = ref.id
        r["curated_pct_identity"] = round(float(aln["pct_identity"]), 2)
        r["curated_ref_coverage"] = round(float(aln["ref_coverage"]), 4)
        r["curated_query_coverage"] = round(float(aln["query_coverage"]), 4)
        r["curated_external_match"] = bool(aln["pct_identity"] >= 80.0 and aln["ref_coverage"] >= 0.70 and aln["alignment_length"] >= 80 and score >= 100)


def _reevaluate_candidates(candidates: list[dict[str, Any]], cfg: Config) -> None:
    for r in candidates:
        ev = evaluate_evidence(r, {"fdr_threshold": cfg.fdr_threshold, "min_coverage": cfg.min_coverage})
        r.update(
            {
                "pairwise_significant": ev["pairwise_significant"],
                "hmm_significant": ev["hmm_significant"],
                "statistically_supported": ev["statistically_supported"],
                "suggestive_signal": ev["suggestive_signal"],
                "inconclusive_resolution": ev["inconclusive_resolution"],
                "composition_biased": ev["composition_biased"],
                "independent_lines_of_evidence": ev["independent_lines_of_evidence"],
                "independent_evidence_sources": ev["independent_evidence_sources"],
                "category": ev["category"],
                "category_key": ev["category_key"],
                "category_label": ev["category_label"],
                "category_reason": ev["reason"],
            }
        )
        r["alternative_explanations"] = " | ".join(alternative_explanations(r))
    candidates.sort(key=lambda r: (r["category"], r["hmm_score_bits"], r["pairwise_score"]), reverse=True)


# ---------------------------------------------------------------------------
# Saving results
# ---------------------------------------------------------------------------

def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    df = pd.DataFrame(rows) if rows else pd.DataFrame()
    df.to_csv(path, index=False, encoding="utf-8")


def save_analysis_results(out_dir: Path, scan: dict[str, Any], extra: dict[str, Any] | None = None) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    extra = extra or {}
    frags = scan["fragments"]
    frag_rows = [{k: v for k, v in f.items() if k != "sequence"} for f in frags]
    _write_csv(out_dir / "fragments.csv", frag_rows)
    with open(out_dir / "fragments.fasta", "w", encoding="utf-8") as fh:
        for f in frags:
            fh.write(f">{f['fragment_id']} {f['species']} {f['chrom']}:{f['genomic_start']}-{f['genomic_end']} {f['strand']} frame={f['frame_name']} role={f['role']}\n")
            s = f["sequence"]
            for i in range(0, len(s), 70):
                fh.write(s[i : i + 70] + "\n")
    _write_csv(out_dir / "hmm_hits.csv", scan["hmm_rows"])
    _write_csv(out_dir / "hmm_all_scores.csv", scan["hmm_all"])
    _write_csv(out_dir / "pairwise_hits.csv", scan["pairwise_rows"])
    _write_csv(out_dir / "candidates.csv", scan["candidates"])
    with open(out_dir / "candidates.fasta", "w", encoding="utf-8") as fh:
        seqs = {f["fragment_id"]: f["sequence"] for f in frags}
        for c in scan["candidates"]:
            seq = seqs.get(c["query_id"], "")
            fh.write(f">{c['query_id']} category={c['category']} profile={c['hmm_profile']} bits={c['hmm_score_bits']} ref={c['pair_ref']} score={c['pairwise_score']}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i : i + 70] + "\n")
    write_json(out_dir / "alignments.json", scan["alignments"])
    write_json(out_dir / "null_distributions.json", scan["nulls"])
    qc = extra.get("qc", {})
    write_json(out_dir / "qc.json", qc)
    summary = extra.get("summary", {})
    write_json(out_dir / "summary.json", summary)
    if extra.get("elements"):
        _write_csv(out_dir / "elements.csv", extra["elements"])
    if extra.get("evolution") is not None:
        write_json(out_dir / "evolution.json", extra["evolution"])
    if extra.get("phylogeny") is not None:
        write_json(out_dir / "phylogeny.json", extra["phylogeny"])
    if extra.get("cross_species") is not None:
        write_json(out_dir / "cross_species.json", extra["cross_species"])
    if extra.get("statistics") is not None:
        write_json(out_dir / "statistics_metadata.json", extra["statistics"])
    return {"files": sorted(p.name for p in out_dir.iterdir() if p.is_file())}


# ---------------------------------------------------------------------------
# Built-in investigation (Pathway A)
# ---------------------------------------------------------------------------

def run_builtin_investigation(
    cfg: Config | None = None,
    calibration_cap: int = 200,
    nonfocal_cap: int = 50,
    calibration_replicates: int | None = None,
    pairwise_replicates: int | None = None,
    mirror_to_results: bool = True,
    experiment_id: str | None = None,
    progress: ProgressCb = None,
) -> dict[str, Any]:
    cfg = cfg or Config()
    cfg.ensure_dirs()
    store = ExperimentStore(cfg)
    dataset, library, regions, window_rows = load_builtin_inputs(cfg)
    lib_val = library.validate(cfg.data_dir)
    lib_meta = read_json(cfg.data_dir / "references" / "reference_library.json", {})
    eid, exp_dir = store.create("builtin", prefix="builtin", experiment_id=experiment_id)
    out_dir = exp_dir / "outputs"
    input_entries = [
        {"name": "dataset.json", "path": "data/builtin/dataset.json", "sha256": sha256_text(json.dumps(dataset, sort_keys=True))},
        {"name": "reference_library.json", "path": "data/builtin/references/reference_library.json", "sha256": hashlib.sha256((cfg.data_dir / "references" / "reference_library.json").read_bytes()).hexdigest() if (cfg.data_dir / "references" / "reference_library.json").exists() else ""},
    ]
    steps = [
        "Load dataset manifest, genomic windows and RepeatMasker ERV annotations",
        "Load curated reference library (Pfam HMM profiles, seed representatives, NCBI records)",
        "Extract ERV internal regions; build gene-anchored ortholog window set",
        "Six-frame translate every region; keep stop-delimited fragments >= min length",
        "Scan fragments with profile-HMM engine (ftpv profile Viterbi)",
        "Screen fragments with pairwise Smith-Waterman against curated references (3-mer prefilter)",
        "Calibrate candidate fragments with composition-preserving shuffles; BH FDR",
        "Evaluate transparent evidence categories; enrich with genomic context, cross-species and curated evidence",
        "Evolutionary comparison: presence/absence, ORF erosion, domain retention",
        "Exploratory phylogenetic analysis for families with sufficient homologous sequences",
        "Save tables, alignments, null distributions, figures and manifest",
    ]
    manifest = create_manifest(
        eid,
        "builtin",
        "Built-in real biological investigation: ERV protein fossils in selected vertebrate loci",
        input_entries,
        {"calibration_cap": calibration_cap, "nonfocal_cap": nonfocal_cap, "calibration_replicates": calibration_replicates or cfg.calibration_replicates, "pairwise_replicates": pairwise_replicates or cfg.shuffle_replicates, **cfg.as_dict()},
        ["UCSC hg38 (GRCh38) sequence + RepeatMasker track", "Ensembl REST (sequence regions, Compara orthologues, assembly metadata)", "InterPro/Pfam (HMM profiles, seed alignments, UniProt members)", "NCBI Protein (RefSeq curated records)"],
        database_versions(cfg, lib_meta),
        {
            "null_model": "composition-preserving monomer shuffle of the query sequence (amino-acid composition fixed, order randomised); selected per hypothesis",
            "null_models_available": {k: v["null_hypothesis"] for k, v in NULL_MODELS.items()},
            "empirical_p_estimator": "p = (1 + #{null >= observed}) / (1 + n_replicates); never zero; resolution 1/(n+1) recorded per candidate",
            "extreme_value_policy": "No extrapolated tail probability replaces the empirical p-value. An optional Gumbel diagnostic (tail_model.py) is reported separately when its goodness-of-fit diagnostics pass and is never used for classification.",
            "adaptive_calibration": "Stage 1 uses the configured replicates for every calibrated candidate; promising candidates at the stage-1 resolution floor get additional replicates up to the declared maximum; per-candidate replicate counts, seeds and resolution are recorded.",
            "multiple_testing": "Benjamini-Hochberg FDR across calibrated candidate fragments, separately for profile-HMM and pairwise p-values; Benjamini-Yekutieli recorded as dependence-robust sensitivity; conditional on prescreen selection, not genome-wide FDR.",
            "two_stage_design": "Only prescreened candidate fragments are calibrated; q-values are conditional on the declared testing family (calibrated candidates).",
            "scope": "Candidate profiles are evaluated in gene-anchored orthologous windows; presence/absence is not proof of orthology at base-pair level.",
        },
        steps,
        status="running",
        extra={"progress": {"stage": "starting"}},
    )
    store.save_manifest("builtin", eid, manifest)
    start = time.time()
    try:
        scan = scan_regions(regions, library, cfg, calibration_replicates=calibration_replicates, pairwise_replicates=pairwise_replicates, calibration_cap=calibration_cap, nonfocal_cap=nonfocal_cap, progress=progress)
        cands = scan["candidates"]
        frags_by_id = {f["fragment_id"]: f for f in scan["fragments"]}
        if progress:
            progress(0.93, "Curated reference matching and cross-species evidence")
        _curated_matches(cands, frags_by_id, library)
        if progress:
            progress(0.94, "Cross-species evidence: calibrated family thresholds and orthology assessment")
        cand_families = {str(c.get("hmm_profile", "")) for c in cands if c.get("hmm_profile")}
        cs_models = {k: m for k, m in library.models.items() if k in cand_families} or dict(library.models)
        cs_threshold_info = compute_family_null_thresholds(
            scan["hmm_all"], frags_by_id, cs_models, window_rows,
            max_fragments_per_window=40, n_shuffle=2, seed=cfg.random_seed + 9001,
        )
        cross_species = evaluate_cross_species(cands, scan["hmm_all"], frags_by_id, window_rows, cs_threshold_info)
        _reevaluate_candidates(cands, cfg)
        el_history = cross_species.get("element_history", {})

        # element-level summary
        elements: list[dict[str, Any]] = []
        focal_frags = [f for f in scan["fragments"] if f["role"] == "focal"]
        for lm in dataset.get("loci", []):
            for el in lm.get("erv_internal_regions", []):
                ef = [f for f in focal_frags if f["region_id"] == el["element_id"]]
                eids = {f["fragment_id"] for f in ef}
                ec = [c for c in cands if c["query_id"] in eids]
                hmm_for_el = [h for h in scan["hmm_rows"] if h["region_id"] == el["element_id"]]
                best_by_profile: dict[str, float] = {}
                for h in hmm_for_el:
                    pk = h["profile_key"]
                    best_by_profile[pk] = max(best_by_profile.get(pk, 0.0), float(h["score_bits"]))
                elements.append(
                    {
                        "element_id": el["element_id"],
                        "locus_id": lm["locus_id"],
                        "repName": el["repName"],
                        "repFamily": el["repFamily"],
                        "chrom": el["chrom"],
                        "start_1based": el["start_1based"],
                        "end_1based": el["end_1based"],
                        "strand": el["strand"],
                        "length_bp": el["length_bp"],
                        "n_fragments": len(ef),
                        "n_calibrated": len(ec),
                        "max_category": max([c["category"] for c in ec], default=0),
                        "n_statistically_supported": sum(1 for c in ec if c["category"] >= 3),
                        "best_profile_key": (max(best_by_profile, key=best_by_profile.get) if best_by_profile else ""),
                        "best_profile_bits": round(max(best_by_profile.values()), 2) if best_by_profile else 0.0,
                        "profiles_detected": ";".join(f"{k}:{v:.1f}" for k, v in sorted(best_by_profile.items(), key=lambda kv: -kv[1])[:4]),
                        "insertion_history_class": (el_history.get(el["element_id"], {}) or {}).get("insertion_history_class", "unresolved_no_ortholog"),
                        "cross_species_supporting_species": ";".join((el_history.get(el["element_id"], {}) or {}).get("supporting_species", [])),
                        "cross_species_species_tested": int((el_history.get(el["element_id"], {}) or {}).get("species_tested", 0) or 0),
                    }
                )

        # QC
        qc_regions = []
        for reg in regions:
            if reg.is_protein:
                qc_regions.append({"region_id": reg.region_id, "type": "protein", "length": len(reg.sequence)})
            else:
                v = validate_nucleotide(reg.sequence)
                qc_regions.append({"region_id": reg.region_id, "role": reg.role, "species": reg.species, "chrom": reg.chrom, "start_0based": reg.start, "length_bp": v["length"], "gc_content": round(v["gc_content"], 4), "n_fraction": round(v["n_fraction"], 4), "ambiguous_fraction": round(v["ambiguous_fraction"], 4), "valid": v["valid"]})
        qc = {"regions": qc_regions, "n_regions": len(regions), "n_fragments": len(scan["fragments"]), "n_profile_scanned": len(scan["hmm_rows"]), "n_pairwise_screened": len(scan["pairwise_rows"]), "engine": "ftpv_profile_viterbi", "pyhmmer": pyhmmer_available(), "optional_tools": __import__("fossiltrace.config", fromlist=["detect_optional_tools"]).detect_optional_tools()}

        # evolutionary comparison
        region_seqs = {r.region_id: r.sequence for r in regions if not r.is_protein}
        evolution = build_evolution_tables(window_rows, region_seqs, scan["hmm_rows"], min_aa=cfg.min_fragment_aa)

        # phylogeny per informative family
        if progress:
            progress(0.95, "Exploratory phylogenetic analysis")
        phylogeny: dict[str, Any] = {}
        fig_dir = out_dir / "figures"
        fig_dir.mkdir(parents=True, exist_ok=True)
        fragments_by_id = {f["fragment_id"]: f for f in scan["fragments"]}
        best_hmm = {h["query_id"]: h for h in scan["hmm_rows"]}
        for fam in ("RVT_1", "RVT_2", "rve"):
            pool = []
            for fid, h in best_hmm.items():
                if h.get("profile_key") == fam and float(h.get("score_bits", 0)) >= 30.0 and fragments_by_id[fid]["length_aa"] >= 60:
                    pool.append((float(h["score_bits"]), fid))
            pool.sort(reverse=True)
            per_species: dict[str, int] = {}
            seqs: dict[str, str] = {}
            for bits, fid in pool:
                frag = fragments_by_id[fid]
                sp = frag["species"] or "unknown"
                if per_species.get(sp, 0) >= 2:
                    continue
                per_species[sp] = per_species.get(sp, 0) + 1
                seqs[f"{sp}:{fid.split('__')[-1]}:{len(seqs) + 1}"] = frag["sequence"]
                if len(seqs) >= 12:
                    break
            phy = run_phylogeny(seqs, n_boot=100, seed=cfg.random_seed + len(fam))
            if phy.get("status") == "ok":
                phy["figure_png"] = f"figures/tree_{fam}.png"
                phy["figure_svg"] = f"figures/tree_{fam}.svg"
                draw_tree(phy["tree"], str(out_dir / phy["figure_png"]), str(out_dir / phy["figure_svg"]), title=f"{fam}: exploratory NJ tree (bootstrap {phy['bootstrap_replicates']})")
            phy["family"] = fam
            phy["n_used"] = len(seqs)
            phylogeny[fam] = phy

        # summary
        cats = {}
        for c in cands:
            cats[c["category_label"]] = cats.get(c["category_label"], 0) + 1
        focal_cands = [c for c in cands if c["role"] == "focal"]
        summary = {
            "experiment_id": eid,
            "dataset_id": dataset.get("dataset_id"),
            "mode": "builtin_biological",
            "created_utc": utc_now(),
            "elapsed_seconds": round(time.time() - start, 2),
            "counts": {
                "regions": len(regions),
                "focal_erv_elements": sum(1 for r in regions if r.role == "focal"),
                "fragments": len(scan["fragments"]),
                "hmm_scanned": len(scan["hmm_rows"]),
                "pairwise_screened": len(scan["pairwise_rows"]),
                "calibrated_candidates": len(cands),
                "focal_candidates": len(focal_cands),
                "categories": cats,
                "focal_categories": {lab: sum(1 for c in focal_cands if c["category_label"] == lab) for lab in {c["category_label"] for c in cands}},
                "statistically_supported_or_higher": sum(1 for c in cands if c["category"] >= 3),
                "focal_statistically_supported_or_higher": sum(1 for c in focal_cands if c["category"] >= 3),
                "inconclusive_resolution": sum(1 for c in cands if c.get("inconclusive_resolution")),
                "adaptive_extended": sum(1 for c in cands if c.get("adaptive_extended")),
                "cross_species_status_counts": {s: sum(1 for c in cands if c.get("cross_species_status") == s) for s in sorted({str(c.get("cross_species_status")) for c in cands})},
                "cross_species_supported": sum(1 for c in cands if c.get("cross_species_support")),
                "in_erv_context": sum(1 for c in cands if c.get("in_erv_context")),
                "insertion_history_classes": {s: sum(1 for e in elements if e.get("insertion_history_class") == s) for s in sorted({str(e.get("insertion_history_class")) for e in elements})},
                "global_fdr_claim": False,
            },
            "params": scan["params"],
            "testing_family": scan["testing_family"],
            "tail_diagnostics_summary": scan["tail_diagnostics_summary"],
            "cross_species_threshold_info": {k: v for k, v in cs_threshold_info.items() if k != "thresholds"},
            "cross_species_thresholds": cs_threshold_info.get("thresholds", {}),
            "engine": "ftpv_profile_viterbi (FOSSILTRACE profile-HMM engine; not HMMER)",
            "pyhmmer_status": pyhmmer_available(),
            "reference_library_validation": lib_val,
            "warnings": scan["warnings"] + (["Reference library validation reported issues."] if not lib_val.get("valid") else []),
            "phylogeny_status": {k: v.get("status") for k, v in phylogeny.items()},
            "optional_tools": qc["optional_tools"],
            "version": __version__,
        }
        statistics_meta = {
            "fossiltrace_version": __version__,
            "empirical_p_estimator": "p = (1 + #{null >= observed}) / (1 + n_replicates)",
            "resolution": "1/(n+1) per candidate; replicate counts and seeds recorded per candidate",
            "testing_family": scan["testing_family"],
            "adaptive_calibration": {k: v for k, v in scan["params"].items() if k.startswith("adaptive") or k.endswith("stage1")},
            "adaptive_log": scan["adaptive_log"],
            "tail_model": {
                "role": "optional diagnostic only; never affects p-values, q-values or category assignment",
                "module": "fossiltrace/tail_model.py",
                "validation_summary": scan["tail_diagnostics_summary"],
            },
            "null_models": scan["null_models"],
            "cross_species_null_model": {k: v for k, v in cs_threshold_info.items() if k != "thresholds"},
            "global_fdr_claim": False,
            "note": "q-values are conditional on the declared testing family (calibrated candidates) and on the prescreen selection; they are not a genome-wide FDR over all translated fragments.",
        }
        save_analysis_results(out_dir, scan, {"qc": qc, "summary": summary, "elements": elements, "evolution": evolution, "phylogeny": phylogeny, "cross_species": cross_species, "statistics": statistics_meta})
        if progress:
            progress(0.99, "Writing manifest")
        manifest = finalize_manifest(manifest, out_dir, status="completed", warnings=summary["warnings"])
        manifest["extra"]["summary"] = summary["counts"]
        manifest["extra"]["progress"] = {"stage": "completed"}
        store.save_manifest("builtin", eid, manifest)
        write_json(out_dir / "manifest.json", manifest)
        if mirror_to_results:
            cfg.results_dir.mkdir(parents=True, exist_ok=True)
            for p in out_dir.iterdir():
                if p.is_file():
                    shutil.copy2(p, cfg.results_dir / p.name)
            figs = out_dir / "figures"
            if figs.exists():
                (cfg.results_dir / "figures").mkdir(exist_ok=True)
                for p in figs.iterdir():
                    if p.is_file():
                        shutil.copy2(p, cfg.results_dir / "figures" / p.name)
        if progress:
            progress(1.0, "Built-in investigation completed")
        return {"experiment_id": eid, "experiment_dir": str(exp_dir), "outputs_dir": str(out_dir), "manifest": manifest, "summary": summary, "scan": scan, "elements": elements, "evolution": evolution, "phylogeny": phylogeny, "window_rows": window_rows}
    except Exception as exc:  # noqa: BLE001
        import traceback

        manifest = finalize_manifest(manifest, out_dir, status="failed", errors=[f"{type(exc).__name__}: {exc}"])
        manifest["extra"]["traceback"] = traceback.format_exc()
        store.save_manifest("builtin", eid, manifest)
        raise


# ---------------------------------------------------------------------------
# User-upload analysis (Pathway B)
# ---------------------------------------------------------------------------

def run_user_analysis(
    cfg: Config,
    experiment_id: str,
    exp_dir: Path,
    nucleotide_records: list[dict[str, Any]],
    protein_records: list[dict[str, Any]],
    annotations: list[dict[str, Any]] | None = None,
    extra_references: list[ReferenceProtein] | None = None,
    input_entries: list[dict[str, Any]] | None = None,
    options: dict[str, Any] | None = None,
    labels: dict[str, str] | None = None,
    description: str = "User-uploaded dataset analysis",
    progress: ProgressCb = None,
) -> dict[str, Any]:
    """Run the FOSSILTRACE engine on user-uploaded data. Files stay in exp_dir."""
    cfg = cfg or Config()
    options = options or {}
    store = ExperimentStore(cfg)
    out_dir = exp_dir / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    # Config overrides from user options
    run_cfg = Config()
    run_cfg.__dict__.update(cfg.__dict__)
    if options.get("min_fragment_aa"):
        run_cfg.min_fragment_aa = int(options["min_fragment_aa"])
        run_cfg.min_orf_aa = int(options["min_fragment_aa"])
    if options.get("calibration_replicates"):
        run_cfg.calibration_replicates = int(options["calibration_replicates"])
    if options.get("pairwise_replicates"):
        run_cfg.shuffle_replicates = int(options["pairwise_replicates"])
    if options.get("random_seed") is not None:
        run_cfg.random_seed = int(options["random_seed"])
    if options.get("fdr_threshold"):
        run_cfg.fdr_threshold = float(options["fdr_threshold"])
    if options.get("min_coverage"):
        run_cfg.min_coverage = float(options["min_coverage"])
    # Adaptive replicate extension defaults to on for standard runs; small explicitly
    # configured replicate counts (e.g. quick interactive runs) skip the extension
    # unless the caller explicitly enables it.
    if options.get("adaptive_calibration") is not None:
        run_cfg.adaptive_calibration = bool(options["adaptive_calibration"])
    elif options.get("calibration_replicates") or options.get("pairwise_replicates"):
        run_cfg.adaptive_calibration = False

    library = ReferenceLibrary.from_builtin(cfg.data_dir)
    lib_meta = read_json(cfg.data_dir / "references" / "reference_library.json", {})
    refs = list(library.proteins) + list(extra_references or [])
    use_profiles = bool(options.get("use_builtin_profiles", True))
    if not use_profiles:
        library.models = {}

    regions: list[Region] = []
    for rec in nucleotide_records:
        regions.append(
            Region(
                region_id=f"dna:{rec['id']}",
                sequence=rec["sequence"],
                species="user",
                chrom=rec["id"],
                start=0,
                strand="+",
                role="user",
                locus_id="",
                label=rec["id"],
                group="user_dna",
            )
        )
    for rec in protein_records:
        regions.append(
            Region(
                region_id=f"prot:{rec['id']}",
                sequence=rec["sequence"],
                species="user",
                chrom="",
                start=0,
                strand="+",
                role="user",
                label=rec["id"],
                group="user_protein",
                is_protein=True,
            )
        )
    if not regions:
        raise ValueError("No valid input sequences were provided.")

    steps = [
        "Validate uploaded sequences and annotations; compute checksums",
        "Translate DNA in six frames (stop-delimited fragments) or split uploaded proteins at stop codons",
        "Scan fragments with profile-HMM engine",
        "Screen fragments with pairwise Smith-Waterman against the selected reference library",
        "Calibrate prescreened candidates with composition-preserving shuffles; BH FDR",
        "Assign transparent evidence categories and save tables, alignments and manifest",
    ]
    manifest = create_manifest(
        experiment_id,
        "user",
        description,
        input_entries or [],
        {**run_cfg.as_dict(), "options": options},
        ["user upload (processed locally; no third-party transmission)", "built-in reference library"],
        database_versions(cfg, lib_meta),
        {
            "null_model": "composition-preserving monomer shuffle of the query fragment (selected per hypothesis)",
            "empirical_p_estimator": "p = (1 + #{null >= observed}) / (1 + n_replicates); never zero; resolution recorded per candidate",
            "extreme_value_policy": "No extrapolated tail probability replaces the empirical p-value; optional Gumbel diagnostic is never used for classification.",
            "multiple_testing": "Benjamini-Hochberg FDR across calibrated candidate fragments (BH; BY recorded for sensitivity), conditional on the declared testing family",
            "two_stage_design": "Only prescreened candidate fragments are calibrated; q-values are conditional on the calibrated candidate family, not genome-wide FDR.",
            "cross_species": "Ortholog-window cross-species evidence is not assessed for user uploads; category 4/5 cannot be reached without orthology and annotation evidence.",
        },
        steps,
        status="running",
        extra={"privacy": "Uploaded data were processed in the local application environment and stored only in this experiment directory."},
    )
    store.save_manifest("user", experiment_id, manifest)
    start = time.time()
    try:
        scan = scan_regions(
            regions,
            library,
            run_cfg,
            calibration_replicates=run_cfg.calibration_replicates,
            pairwise_replicates=run_cfg.shuffle_replicates,
            calibration_cap=int(options.get("calibration_cap", 150)),
            nonfocal_cap=int(options.get("nonfocal_cap", 80)),
            annotations=annotations or None,
            progress=progress,
            refs=refs,
        )
        cands = scan["candidates"]
        frags_by_id = {f["fragment_id"]: f for f in scan["fragments"]}
        _curated_matches(cands, frags_by_id, library)
        # User uploads carry no orthology-window table: cross-species evidence is
        # explicitly not assessed (missing, never positive).
        for c in cands:
            c["cross_species_status"] = "not_assessed"
            c["cross_species_support"] = False
            c["cross_species_species"] = ""
        _reevaluate_candidates(cands, run_cfg)
        if labels:
            for c in cands:
                c["user_label"] = labels.get(c["query_id"], labels.get(c["region_id"], labels.get(c["region_id"].replace("dna:", "").replace("prot:", ""), "")))
        # QC
        qc_regions = []
        for reg in regions:
            if reg.is_protein:
                qc_regions.append({"region_id": reg.region_id, "type": "protein", "length": len(reg.sequence)})
            else:
                v = validate_nucleotide(reg.sequence)
                qc_regions.append({"region_id": reg.region_id, "type": "dna", "length_bp": v["length"], "gc_content": round(v["gc_content"], 4), "n_fraction": round(v["n_fraction"], 4), "ambiguous_fraction": round(v["ambiguous_fraction"], 4), "valid": v["valid"]})
        qc = {"regions": qc_regions, "n_regions": len(regions), "n_fragments": len(scan["fragments"]), "n_annotations": len(annotations or []), "n_fragments_in_erv_context": sum(1 for f in scan["fragments"] if f.get("in_erv_context")), "engine": "ftpv_profile_viterbi", "optional_tools": __import__("fossiltrace.config", fromlist=["detect_optional_tools"]).detect_optional_tools()}
        labels_summary = {}
        if labels and cands:
            for c in cands:
                lab = c.get("user_label", "")
                if lab:
                    labels_summary[lab] = labels_summary.get(lab, 0) + 1
        summary = {
            "experiment_id": experiment_id,
            "mode": "user_upload",
            "created_utc": utc_now(),
            "elapsed_seconds": round(time.time() - start, 2),
            "counts": {
                "regions": len(regions),
                "fragments": len(scan["fragments"]),
                "hmm_scanned": len(scan["hmm_rows"]),
                "pairwise_screened": len(scan["pairwise_rows"]),
                "calibrated_candidates": len(cands),
                "categories": {lab: sum(1 for c in cands if c["category_label"] == lab) for lab in {c["category_label"] for c in cands}},
                "statistically_supported_or_higher": sum(1 for c in cands if c["category"] >= 3),
                "user_labels": labels_summary,
            },
            "params": scan["params"],
            "engine": "ftpv_profile_viterbi (FOSSILTRACE profile-HMM engine; not HMMER)",
            "pyhmmer_status": pyhmmer_available(),
            "reference_library": {"n_profiles": len(library.models), "n_reference_proteins": len(refs), "extra_references": len(extra_references or [])},
            "test_family": scan["testing_family"],
            "testing_family": scan["testing_family"],
            "tail_diagnostics_summary": scan["tail_diagnostics_summary"],
            "features": {
                "statistically_supported_or_higher": sum(1 for c in cands if c["category"] >= 3),
                "inconclusive_resolution": sum(1 for c in cands if c.get("inconclusive_resolution")),
                "adaptive_extended": sum(1 for c in cands if c.get("adaptive_extended")),
                "cross_species_status_counts": {s: sum(1 for c in cands if c.get("cross_species_status") == s) for s in sorted({str(c.get("cross_species_status")) for c in cands})},
                "cross_species_supported": 0,
                "global_fdr_claim": False,
            },
            "warnings": scan["warnings"],
            "privacy": "All processing was local to the application environment. No uploaded sequence was sent to a third-party service.",
        }
        save_analysis_results(out_dir, scan, {"qc": qc, "summary": summary, "elements": [], "evolution": None, "phylogeny": None})
        manifest = finalize_manifest(manifest, out_dir, status="completed", warnings=summary["warnings"])
        manifest["extra"]["summary"] = summary["counts"]
        store.save_manifest("user", experiment_id, manifest)
        write_json(out_dir / "manifest.json", manifest)
        if progress:
            progress(1.0, "User analysis completed")
        return {"experiment_id": experiment_id, "experiment_dir": str(exp_dir), "outputs_dir": str(out_dir), "manifest": manifest, "summary": summary, "scan": scan}
    except Exception as exc:  # noqa: BLE001
        import traceback

        manifest = finalize_manifest(manifest, out_dir, status="failed", errors=[f"{type(exc).__name__}: {exc}"])
        manifest["extra"]["traceback"] = traceback.format_exc()
        store.save_manifest("user", experiment_id, manifest)
        raise


# ---------------------------------------------------------------------------
# Loading saved results for the dashboard
# ---------------------------------------------------------------------------

def load_results(out_dir: str | Path) -> dict[str, Any]:
    out_dir = Path(out_dir)
    def _csv(name: str) -> pd.DataFrame:
        p = out_dir / name
        if p.exists() and p.stat().st_size > 1:
            try:
                return pd.read_csv(p)
            except Exception:
                return pd.DataFrame()
        return pd.DataFrame()
    return {
        "dir": out_dir,
        "candidates": _csv("candidates.csv"),
        "hmm_hits": _csv("hmm_hits.csv"),
        "pairwise_hits": _csv("pairwise_hits.csv"),
        "fragments": _csv("fragments.csv"),
        "elements": _csv("elements.csv"),
        "hmm_all": _csv("hmm_all_scores.csv"),
        "alignments": read_json(out_dir / "alignments.json", {}),
        "nulls": read_json(out_dir / "null_distributions.json", {}),
        "evolution": read_json(out_dir / "evolution.json", None),
        "phylogeny": read_json(out_dir / "phylogeny.json", None),
        "cross_species": read_json(out_dir / "cross_species.json", None),
        "statistics_metadata": read_json(out_dir / "statistics_metadata.json", None),
        "qc": read_json(out_dir / "qc.json", {}),
        "summary": read_json(out_dir / "summary.json", {}),
        "manifest": read_json(out_dir / "manifest.json", None),
    }


def builtin_results_available(cfg: Config | None = None) -> bool:
    cfg = cfg or Config()
    return (cfg.results_dir / "summary.json").exists() and (cfg.results_dir / "candidates.csv").exists()


# ---------------------------------------------------------------------------
# User experiment submission (upload validation -> isolated experiment)
# ---------------------------------------------------------------------------

UPLOAD_ROLES = {"genome": "genome", "protein": "protein", "annotation": "annotation", "reference": "reference", "metadata": "metadata", "labels": "labels"}


def submit_user_experiment(
    cfg: Config,
    uploads: list[dict[str, Any]],
    options: dict[str, Any] | None = None,
    description: str = "User-uploaded dataset analysis",
    experiment_id: str | None = None,
    progress: ProgressCb = None,
) -> dict[str, Any]:
    """Validate uploaded files, store them in a new user experiment directory and run the engine.

    uploads: list of dicts {name, bytes, role, kind?}. role is one of genome, protein,
    annotation, reference, metadata, labels. Nothing is overwritten and nothing is
    discarded silently: validation errors raise ValueError with all messages.
    """
    from .validation import detect_format, validate_metadata_rows, validate_uploaded_annotation, validate_uploaded_fasta

    cfg = cfg or Config()
    cfg.ensure_dirs()
    options = options or {}
    store = ExperimentStore(cfg)
    eid, exp_dir = store.create("user", prefix="user", experiment_id=experiment_id)
    in_dir = exp_dir / "inputs"
    in_dir.mkdir(parents=True, exist_ok=True)
    input_entries: list[dict[str, Any]] = []
    upload_meta: list[dict[str, Any]] = []
    errors: list[str] = []
    warnings: list[str] = []
    nucleotide_records: list[dict[str, Any]] = []
    protein_records: list[dict[str, Any]] = []
    annotations: list[dict[str, Any]] = []
    extra_refs: list[ReferenceProtein] = []
    labels: dict[str, str] = {}
    seen_names: set[str] = set()
    for idx, up in enumerate(uploads):
        name = Path(str(up.get("name", f"upload_{idx}"))).name
        role = str(up.get("role", "genome"))
        if role not in UPLOAD_ROLES:
            errors.append(f"Unknown upload role '{role}' for file {name}")
            continue
        base = name
        n = 1
        while name in seen_names:
            n += 1
            stem, suf = Path(base).stem, Path(base).suffix
            name = f"{stem}_{n}{suf}"
        seen_names.add(name)
        data = up.get("bytes", b"")
        if isinstance(data, str):
            data = data.encode("utf-8")
        dest = in_dir / name
        from .utils import atomic_write_bytes

        atomic_write_bytes(dest, data)
        sha = hashlib.sha256(data).hexdigest()
        fmt = detect_format(name, data)
        entry = {"name": name, "path": f"inputs/{name}", "sha256": sha, "bytes": len(data), "role": role, "format": fmt}
        input_entries.append(entry)
        upload_meta.append({"name": name, "role": role, "kind": up.get("kind", "auto"), "format": fmt})
        if role in ("genome", "protein", "reference"):
            kind = "protein" if role in ("protein", "reference") else str(up.get("kind", "dna") if up.get("kind", "auto") != "auto" else "dna")
            v = validate_uploaded_fasta(name, data, kind=kind, max_mb=cfg.max_upload_mb)
            errors.extend([f"{name}: {m}" for m in v["errors"]])
            warnings.extend([f"{name}: {m}" for m in v["warnings"]])
            if v["ok"]:
                if role == "genome":
                    nucleotide_records.extend(v["records"])
                elif role == "protein":
                    protein_records.extend(v["records"])
                else:
                    for ri, rec in enumerate(v["records"]):
                        extra_refs.append(
                            ReferenceProtein(
                                id=f"USER_REF_{idx}_{ri}_{rec['id']}",
                                family="user_reference",
                                accession=rec["id"],
                                description=rec.get("description", "user-uploaded reference protein"),
                                source=f"user upload: {name}",
                                version=utc_now()[:10],
                                sequence=rec["sequence"],
                                domain_start=1,
                                domain_end=len(rec["sequence"]),
                                organism="user",
                                license="user-provided; user is responsible for the licence",
                                provenance={"upload": name, "sha256": sha},
                            )
                        )
        elif role == "annotation":
            seq_lengths = {r["id"]: len(r["sequence"]) for r in nucleotide_records}
            v = validate_uploaded_annotation(name, data, fmt if fmt in ("gff3", "gtf", "genbank") else "gff3", seq_lengths=seq_lengths or None)
            errors.extend([f"{name}: {m}" for m in v["errors"]])
            warnings.extend([f"{name}: {m}" for m in v["warnings"]])
            if v.get("annotations"):
                annotations.extend(v["annotations"])
        else:  # metadata / labels
            v = validate_metadata_rows(name, data, "tsv" if fmt == "tsv" else "csv")
            errors.extend([f"{name}: {m}" for m in v["errors"]])
            warnings.extend([f"{name}: {m}" for m in v["warnings"]])
            if v["ok"]:
                cols = [c.lower() for c in v["columns"]]
                if "id" in cols and "label" in cols:
                    for row in v["rows"]:
                        rid = str(row.get(v["columns"][cols.index("id")], "")).strip()
                        lab = str(row.get(v["columns"][cols.index("label")], "")).strip()
                        if rid:
                            labels[rid] = lab
                else:
                    warnings.append(f"{name}: table has no id/label columns; rows stored as metadata only")
    if not nucleotide_records and not protein_records:
        errors.append("No valid DNA or protein sequences were uploaded. Upload at least one genome (DNA) or protein FASTA file.")
    if errors:
        raise ValueError("Upload validation failed:\n- " + "\n- ".join(errors[:25]))
    if warnings:
        options = {**options, "pre_run_warnings": warnings}
    result = run_user_analysis(
        cfg,
        eid,
        exp_dir,
        nucleotide_records,
        protein_records,
        annotations=annotations or None,
        extra_references=extra_refs or None,
        input_entries=input_entries,
        options=options,
        labels=labels or None,
        description=description,
        progress=progress,
    )
    # store upload metadata and warnings in the manifest for reruns
    manifest = result["manifest"]
    manifest.setdefault("extra", {})
    manifest["extra"]["upload_meta"] = upload_meta
    manifest["extra"]["labels"] = labels
    if warnings:
        manifest.setdefault("warnings", []).extend(warnings)
    store.save_manifest("user", eid, manifest)
    write_json(Path(result["outputs_dir"]) / "manifest.json", manifest)
    result["manifest"] = manifest
    return result


def rerun_experiment(cfg: Config, category: str, experiment_id: str, progress: ProgressCb = None) -> dict[str, Any]:
    """Re-execute an experiment from its saved manifest and inputs, as a NEW experiment."""
    store = ExperimentStore(cfg)
    src_dir = store.experiment_dir(category, experiment_id)
    manifest = read_json(src_dir / "manifest.json", None)
    if not manifest:
        raise FileNotFoundError(f"No manifest for experiment {experiment_id}")
    params = manifest.get("parameters", {}) or {}
    if category == "builtin":
        res = run_builtin_investigation(
            cfg,
            calibration_cap=int(params.get("calibration_cap", 200)),
            nonfocal_cap=int(params.get("nonfocal_cap", 50)),
            calibration_replicates=params.get("calibration_replicates"),
            pairwise_replicates=params.get("pairwise_replicates"),
            mirror_to_results=False,
            progress=progress,
        )
    elif category == "user":
        meta = (manifest.get("extra") or {}).get("upload_meta") or []
        uploads = []
        for m in meta:
            p = src_dir / "inputs" / m["name"]
            if not p.exists():
                raise FileNotFoundError(f"Saved input {m['name']} is missing; cannot rerun")
            raw = p.read_bytes()
            if hashlib.sha256(raw).hexdigest() != next((i.get("sha256") for i in manifest.get("inputs", []) if i.get("name") == m["name"]), hashlib.sha256(raw).hexdigest()):
                raise ValueError(f"Checksum mismatch for saved input {m['name']}; rerun refused")
            uploads.append({"name": m["name"], "bytes": raw, "role": m["role"], "kind": m.get("kind", "auto")})
        opts = params.get("options", {}) or {}
        res = submit_user_experiment(cfg, uploads, options=opts, description=(manifest.get("description", "") + " [rerun]"), progress=progress)
    elif category == "benchmark":
        from .benchmark import run_benchmark

        opts = {k: v for k, v in params.items() if k not in ("families", "seed_master")}
        res = run_benchmark(cfg, options=opts, mirror=False, progress=progress)
    elif category == "simulation":
        from .simulation import run_simulation_experiment

        opts = {k: v for k, v in params.items() if k not in ("threshold_hmm", "threshold_pairwise")}
        res = run_simulation_experiment(cfg, options=opts, mirror=False, progress=progress)
    else:
        raise ValueError(f"Unsupported category: {category}")
    new_id = res["experiment_id"]
    new_manifest = res.get("manifest")
    if new_manifest:
        new_manifest.setdefault("extra", {})
        new_manifest["extra"]["rerun_of"] = experiment_id
        store.save_manifest(category, new_id, new_manifest)
        out_dir = Path(res.get("outputs_dir", "")) / "manifest.json"
        if out_dir.parent.exists():
            write_json(out_dir, new_manifest)
        res["manifest"] = new_manifest
    return res
