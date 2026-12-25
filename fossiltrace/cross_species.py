"""Cross-species evidence and orthology framework (v1.1.0, corrected).

The v1.0.0 rule "any profile-HMM score >= 15 bits in another species" was passed
by every candidate and is removed. Cross-species evidence is rebuilt from
independent, inspectable components:

1. Orthology of the genomic region: status from the dataset window table
   (``ok`` / ``no_ortholog``), Ensembl Compara orthology type of the anchor gene
   (one2one, one2many, many2many), anchor gene identifiers, chromosome,
   coordinates and window length, assembly accession, N fraction.
2. Detection of the same protein-domain family in the ortholog window, using a
   null-calibrated family threshold: a window scans many translated fragments,
   so the null is the distribution of the per-window MAXIMUM family score.
   For every usable window up to 40 sampled fragments are monomer-shuffled
   (composition-preserving) and scored against the family profile; the maximum
   over the sampled fragments of one shuffle is one null value. The threshold
   is the 95th percentile of these window-maximum null values across usable
   windows and shuffles. This accounts for the number of fragments scanned per
   window (a per-fragment quantile does not). The threshold, null size and
   method are recorded.
3. Human genomic annotation context: RepeatMasker ERV internal region
   (only available for human in this dataset; annotation is reported as
   unavailable for other species, never as absence).
4. Sequence-level statistics (computed in the pipeline).

What this evidence DOES say: the orthologous gene-anchored window of another
species contains a copy of the same domain family above the calibrated
threshold, consistent with ancestral presence of the element family.

What it DOES NOT say: that the same base-pair insertion is orthologous.
Paralogous copies, independent insertions from the same family and host-gene
domains cannot be excluded without base-level alignment and repeat annotation
in the other species. Horizontal transfer is never inferred. No insertion age
is inferred from sequence divergence. Missing ortholog windows are recorded as
unresolved and never treated as absence.
"""
from __future__ import annotations

import json
from typing import Any

import numpy as np

from .hmm import ProfileModel, score_profile
from .statistics import NULL_MODELS, shuffle_sequence

VALID_ORTHOLOGY_TYPES = {"ortholog_one2one", "ortholog_one2many", "ortholog_many2many", "ortholog_many2one"}
MAX_N_FRACTION = 0.05
FAMILY_THRESHOLD_QUANTILE = 0.95


def compute_family_null_thresholds(
    hmm_all: list[dict[str, Any]],
    fragments_by_id: dict[str, dict[str, Any]],
    models: dict[str, ProfileModel],
    window_rows: list[dict[str, Any]],
    max_fragments_per_window: int = 40,
    n_shuffle: int = 2,
    seed: int = 20261224,
) -> dict[str, Any]:
    """Family-specific calibrated thresholds from a window-maximum shuffled null.

    A window is called positive when its BEST family score is high. The null must
    therefore be a null for the window maximum, not for a single fragment. For
    every usable window a deterministic random sample of up to
    ``max_fragments_per_window`` translated fragments is monomer-shuffled
    (composition-preserving) and scored against each family profile; the maximum
    score over the sampled fragments of one shuffle is one null value for that
    window. The threshold is the 95th percentile of these window-maximum null
    values across windows and shuffles.
    """
    by_region: dict[str, list[str]] = {}
    for row in hmm_all:
        fid = row.get("query_id", "")
        frag = fragments_by_id.get(fid)
        if frag is None:
            continue
        by_region.setdefault(str(frag.get("region_id", "")), []).append(fid)
    null_window_max: dict[str, list[float]] = {k: [] for k in models}
    n_windows_used = 0
    n_fragments_scored = 0
    for wi, w in enumerate(window_rows):
        if not str(w.get("status", "")).startswith("ok"):
            continue
        rid = w.get("region_id", "")
        fids = sorted(by_region.get(rid, []))
        if not fids:
            continue
        n_windows_used += 1
        # deterministic per-window RNG stream (independent of iteration order)
        wrng = np.random.default_rng([int(seed), 17, wi, 7919])
        if len(fids) > max_fragments_per_window:
            idx = np.sort(wrng.choice(len(fids), size=max_fragments_per_window, replace=False))
            sampled = [fids[i] for i in idx]
        else:
            sampled = fids
        for _ in range(n_shuffle):
            wmax: dict[str, float] = {k: -np.inf for k in models}
            for fid in sampled:
                sh = shuffle_sequence(fragments_by_id[fid]["sequence"], wrng)
                for key, model in models.items():
                    sc = float(score_profile(model, sh, traceback=False)["score_bits"])
                    if sc > wmax[key]:
                        wmax[key] = sc
                n_fragments_scored += 1
            for key in models:
                if np.isfinite(wmax[key]):
                    null_window_max[key].append(float(wmax[key]))
    thresholds: dict[str, dict[str, Any]] = {}
    for key, vals in null_window_max.items():
        arr = np.asarray(vals, dtype=float)
        if arr.size >= 20:
            thr = float(np.quantile(arr, FAMILY_THRESHOLD_QUANTILE))
            thresholds[key] = {
                "threshold_bits": round(thr, 4),
                "quantile": FAMILY_THRESHOLD_QUANTILE,
                "n_null": int(arr.size),
                "null_mean": round(float(arr.mean()), 3),
                "null_sd": round(float(arr.std(ddof=1)), 3),
                "null_max": round(float(arr.max()), 3),
                "status": "ok",
            }
        else:
            thresholds[key] = {
                "threshold_bits": None, "quantile": FAMILY_THRESHOLD_QUANTILE, "n_null": int(arr.size),
                "null_mean": (round(float(arr.mean()), 3) if arr.size else None),
                "null_sd": (round(float(arr.std(ddof=1)), 3) if arr.size > 1 else None),
                "null_max": (round(float(arr.max()), 3) if arr.size else None),
                "status": "insufficient_null",
            }
    return {
        "thresholds": thresholds,
        "null_model": NULL_MODELS["shuffle"]["name"],
        "null_hypothesis": "No family-specific signal above what the amino-acid composition of the fragments in the ortholog windows produces by chance (window-maximum statistic).",
        "assumptions": "Window-matched composition null for the per-window maximum family score; up to max_fragments_per_window fragments randomly sampled per usable window, each shuffled n_shuffle times.",
        "limitations": "Threshold is a quantile of a finite shuffled sample (windows x shuffles) and depends on the windows examined. It is a window-level screening threshold for ortholog-window family presence (about 5% false-positive rate per window under the null), not a genome-wide extreme-value calibration and not a significance test for a candidate.",
        "n_windows_used": n_windows_used,
        "max_fragments_per_window": max_fragments_per_window,
        "n_fragments_scored": n_fragments_scored,
        "n_shuffle": n_shuffle,
        "seed": int(seed),
    }


def _window_best_by_region_family(hmm_all: list[dict[str, Any]], fragments_by_id: dict[str, dict[str, Any]]) -> dict[tuple[str, str], dict[str, Any]]:
    best: dict[tuple[str, str], dict[str, Any]] = {}
    for row in hmm_all:
        fid = row.get("query_id", "")
        frag = fragments_by_id.get(fid)
        if frag is None:
            continue
        rid = frag["region_id"]
        for key, val in row.items():
            if key == "query_id" or not isinstance(val, (int, float)):
                continue
            cur = best.get((rid, key))
            if cur is None or float(val) > cur["score_bits"]:
                best[(rid, key)] = {"score_bits": round(float(val), 3), "fragment_id": fid, "region_id": rid}
    return best


def evaluate_cross_species(
    candidates: list[dict[str, Any]],
    hmm_all: list[dict[str, Any]],
    fragments_by_id: dict[str, dict[str, Any]],
    window_rows: list[dict[str, Any]],
    threshold_info: dict[str, Any],
    max_n_fraction: float = MAX_N_FRACTION,
) -> dict[str, Any]:
    """Attach cross-species evidence components to focal candidates.

    Mutates each candidate record in place with individual evidence components and
    returns the full evidence table (also written to results as cross_species.json).
    """
    thresholds = threshold_info.get("thresholds", {})
    best_map = _window_best_by_region_family(hmm_all, fragments_by_id)
    windows_by_locus: dict[str, list[dict[str, Any]]] = {}
    for w in window_rows:
        windows_by_locus.setdefault(w.get("locus_id", ""), []).append(w)

    detail_by_candidate: dict[str, dict[str, Any]] = {}
    for rec in candidates:
        locus = rec.get("locus_id", "")
        family = rec.get("hmm_profile", "")
        thr_info = thresholds.get(family, {})
        thr = thr_info.get("threshold_bits")
        species_rows: list[dict[str, Any]] = []
        tested = 0
        hit_species: list[str] = []
        hits_without_anchor: list[str] = []
        for w in windows_by_locus.get(locus, []):
            sp = w.get("species", "")
            if sp == "homo_sapiens":
                continue
            status = str(w.get("status", ""))
            anth = str(w.get("orthology_type", "") or "")
            n_frac = float(w.get("n_fraction", 0.0) or 0.0)
            rid = w.get("region_id", f"{locus}__{sp}")
            entry: dict[str, Any] = {
                "species": sp, "label": w.get("label", sp), "clade": w.get("clade", ""),
                "window_status": status, "orthology_type": anth or "not_available",
                "anchor_gene_target_id": w.get("anchor_gene_target_id", ""),
                "anchor_gene_human_symbol": w.get("anchor_gene_human_symbol", ""),
                "assembly_accession": w.get("assembly_accession", ""),
                "chrom": w.get("chrom", ""), "window_start_1based": w.get("window_start_1based"),
                "window_end_1based": w.get("window_end_1based"), "length_bp": w.get("length_bp"),
                "mapping_method": w.get("mapping_method", ""), "n_fraction": n_frac,
                "repeatmasker_annotation": "not_available_for_this_species",
                "family": family, "family_threshold_bits": thr,
                "best_family_score_bits": None, "best_fragment_id": "",
                "family_detected_above_threshold": False, "evaluated": False,
                "anchor_ortholog_confirmed": (anth in VALID_ORTHOLOGY_TYPES),
                "n_fraction_pass": bool(n_frac <= max_n_fraction),
                "interpretation": "",
            }
            if status.startswith("ok") and thr is not None:
                entry["evaluated"] = True
                tested += 1
                hit = best_map.get((rid, family))
                if hit is not None:
                    entry["best_family_score_bits"] = hit["score_bits"]
                    entry["best_fragment_id"] = hit["fragment_id"]
                    entry["family_detected_above_threshold"] = bool(hit["score_bits"] >= thr)
                if entry["family_detected_above_threshold"]:
                    if entry["anchor_ortholog_confirmed"] and entry["n_fraction_pass"]:
                        entry["interpretation"] = "same domain family present above calibrated family threshold in a gene-anchored ortholog window (domain-level presence, not base-pair orthology)"
                        hit_species.append(sp)
                    else:
                        entry["interpretation"] = "family hit present, but anchor-gene orthology or assembly quality criterion is not met; not counted as support"
                        hits_without_anchor.append(sp)
                else:
                    entry["interpretation"] = "family not detected above the calibrated threshold; absence, divergence below detection and assembly differences cannot be distinguished"
            elif status.startswith("no_ortholog"):
                entry["interpretation"] = "no ortholog window available (no_ortholog); missing evidence, not biological absence"
            else:
                entry["interpretation"] = "window not usable; missing evidence, not biological absence"
            species_rows.append(entry)

        if tested == 0:
            status = "no_ortholog_or_unavailable"
        elif hit_species:
            status = "supported_ancestral_consistent"
        elif hits_without_anchor:
            status = "hit_without_confirmed_anchor_ortholog"
        else:
            status = "not_detected_in_ortholog_windows"

        rec["cross_species_status"] = status
        rec["cross_species_support"] = bool(status == "supported_ancestral_consistent")
        rec["cross_species_species"] = ";".join(hit_species)
        rec["cross_species_n_species_tested"] = tested
        rec["cross_species_n_species_with_hit"] = len(hit_species)
        rec["cross_species_threshold_bits"] = thr
        rec["cross_species_null_method"] = "monomer shuffle of sampled ortholog-window fragments; 95th percentile of per-window maximum family score"
        rec["orthology_evidence"] = ";".join(sorted({r["orthology_type"] for r in species_rows if r["window_status"].startswith("ok")}))
        detail_by_candidate[rec.get("query_id", "")] = {
            "query_id": rec.get("query_id", ""), "locus_id": locus, "element_id": rec.get("element_id", ""),
            "family": family, "status": status, "species_tested": tested, "species_supporting": hit_species,
            "family_threshold": thr_info, "ortholog_windows": species_rows,
        }

    # element-level history classes
    element_history: dict[str, dict[str, Any]] = {}
    for rec in candidates:
        el = rec.get("element_id") or ""
        if not el:
            continue
        cur = element_history.setdefault(
            el,
            {
                "element_id": el, "locus_id": rec.get("locus_id", ""), "families": set(),
                "statuses": set(), "n_candidates": 0, "supporting_species": set(),
                "species_tested": 0,
            },
        )
        cur["families"].add(rec.get("hmm_profile", ""))
        cur["statuses"].add(rec.get("cross_species_status", ""))
        cur["n_candidates"] += 1
        cur["species_tested"] = max(cur["species_tested"], int(rec.get("cross_species_n_species_tested", 0) or 0))
        for sp in str(rec.get("cross_species_species", "") or "").split(";"):
            if sp:
                cur["supporting_species"].add(sp)
    for el, cur in element_history.items():
        statuses = set(cur["statuses"])
        if "supported_ancestral_consistent" in statuses:
            hist = "consistent_with_ancestral_presence"
        elif "hit_without_confirmed_anchor_ortholog" in statuses:
            hist = "unresolved_hit_without_anchor_orthology"
        elif statuses == {"no_ortholog_or_unavailable"}:
            hist = "unresolved_no_ortholog"
        else:
            hist = "human_only_or_unresolved"
        cur["families"] = sorted(x for x in cur["families"] if x)
        cur["statuses"] = sorted(x for x in cur["statuses"] if x)
        cur["supporting_species"] = sorted(cur["supporting_species"])
        cur["insertion_history_class"] = hist
        cur["interpretation"] = {
            "consistent_with_ancestral_presence": "Domain family detected above the calibrated threshold in at least one non-human gene-anchored ortholog window. Consistent with ancestral presence of the element family; does not prove the same base-pair insertion and does not exclude independent insertions or paralogy.",
            "human_only_or_unresolved": "No non-human ortholog window reached the calibrated family threshold. Cannot distinguish human-specific insertion, loss, divergence below detection, or independent insertions.",
            "unresolved_hit_without_anchor_orthology": "A family hit exists in another species window without confirmed anchor-gene orthology; cannot distinguish paralogy, independent insertion or orthology.",
            "unresolved_no_ortholog": "No usable non-human ortholog window exists for this locus; evidence is missing, not absent.",
        }[hist]

    return {
        "threshold_info": threshold_info,
        "candidate_evidence": detail_by_candidate,
        "element_history": element_history,
        "interpretation_notes": [
            "Cross-species support means: the same protein-domain family is present above a calibrated, window-matched threshold (95th percentile of the shuffled per-window maximum family score) in at least one gene-anchored ortholog window of another species.",
            "It is domain-level presence in an orthologous genomic region, not proof that the same insertion event is orthologous at base-pair resolution.",
            "Paralogous copies, independent insertions from the same mobile-element family, and host genes containing similar domains cannot be excluded without base-level alignment and repeat annotation in the other species.",
            "Missing ortholog windows (no_ortholog) are recorded as unresolved and are never interpreted as biological absence; RepeatMasker annotation is unavailable for non-human species and is not treated as absence.",
            "Horizontal transfer is never inferred from sequence similarity. Insertion ages are not inferred from sequence divergence.",
            "A profile-HMM hit and a pairwise alignment to the same family are correlated views of the same similarity and are not counted as independent evidence.",
        ],
    }
