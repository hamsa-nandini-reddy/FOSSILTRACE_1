"""Dashboard pages added for FOSSILTRACE v1.1.0: cross-species evidence and reproducibility."""
from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from .. import __version__
from ..config import Config
from ..utils import read_json
from .common import footer, get_cfg, load_builtin, page_header


def page_cross_species_evidence() -> None:
    page_header(
        "Cross-Species Evidence",
        "Ortholog-window family presence above a calibrated family threshold; component-wise evidence, not proven insertion orthology",
    )
    cfg = get_cfg()
    cs = read_json(cfg.results_dir / "cross_species.json", None)
    res = load_builtin()
    cands: pd.DataFrame = res.get("candidates", pd.DataFrame())
    if not cs:
        st.info("No cross-species evidence file is bundled yet. Run the corrected built-in investigation (`python scripts/run_builtin.py`).")
        footer()
        return
    thr_info = cs.get("threshold_info", {})
    thresholds = pd.DataFrame(
        [{"family": k, "threshold_bits": v.get("threshold_bits"), "n_null": v.get("n_null"), "null_mean": v.get("null_mean"), "null_sd": v.get("null_sd"), "status": v.get("status")} for k, v in (thr_info.get("thresholds") or {}).items()]
    )
    st.markdown("### Calibrated family thresholds")
    st.caption(
        f"Null model: {thr_info.get('null_model', '')}. "
        f"{thr_info.get('limitations', '')} Windows used: {thr_info.get('n_windows_used', 'NA')}; up to {thr_info.get('max_fragments_per_window', 'NA')} sampled fragments per window; {thr_info.get('n_shuffle', 'NA')} shuffles per fragment; fragments scored in total: {thr_info.get('n_fragments_scored', 'NA')}; seed: {thr_info.get('seed', 'NA')}."
    )
    st.dataframe(thresholds, use_container_width=True, hide_index=True)

    st.markdown("### Candidate-level cross-species status")
    if len(cands) and "cross_species_status" in cands.columns:
        counts = cands["cross_species_status"].value_counts().rename_axis("status").reset_index(name="candidates")
        st.dataframe(counts, use_container_width=True, hide_index=True)
        cols = [c for c in ["query_id", "locus_id", "hmm_profile", "cross_species_status", "cross_species_species", "cross_species_n_species_tested", "cross_species_n_species_with_hit", "cross_species_threshold_bits", "category"] if c in cands.columns]
        st.dataframe(cands[cols].head(80), use_container_width=True, hide_index=True, height=280)
        st.warning(
            "supported_ancestral_consistent means the same domain family is present above the calibrated family threshold in at least one gene-anchored ortholog window of another species. "
            "It is domain-level presence in an orthologous genomic region, not proof of the same base-pair insertion. Paralogy, independent insertions from the same family and host-gene domains cannot be excluded. "
            "no_ortholog windows are unresolved, not absence. RepeatMasker annotation is unavailable for non-human species and is not treated as absence."
        )
    else:
        st.caption("Candidate table has no cross-species fields (older result set).")

    st.markdown("### Element-level insertion history classes")
    hist = cs.get("element_history", {})
    if hist:
        rows = pd.DataFrame(
            [
                {
                    "element_id": k, "locus_id": v.get("locus_id"), "families": ";".join(v.get("families", [])),
                    "n_candidates": v.get("n_candidates"), "species_tested": v.get("species_tested"),
                    "supporting_species": ";".join(v.get("supporting_species", [])), "insertion_history_class": v.get("insertion_history_class"),
                    "interpretation": v.get("interpretation"),
                }
                for k, v in hist.items()
            ]
        )
        st.dataframe(rows.drop(columns=["interpretation"]), use_container_width=True, hide_index=True)
        st.caption("Interpretation of each class: " + " ".join(sorted({str(v.get("interpretation", "")) for v in hist.values()})))

    st.markdown("### Sensitivity to the family threshold")
    st.caption("Each ortholog window keeps its best family score. The table recomputes how many elements would be classed as consistent with ancestral presence at alternative multiples of the calibrated family threshold (no rescan needed).")
    ev = cs.get("candidate_evidence", {}) or {}
    by_el: dict[str, list[dict[str, Any]]] = {}
    for cid, det in ev.items():
        el = det.get("element_id") or ""
        if not el:
            continue
        windows = [w for w in det.get("ortholog_windows", []) if w.get("evaluated")]
        thr = (det.get("family_threshold") or {}).get("threshold_bits")
        if not windows or thr is None:
            continue
        best = max([float(w.get("best_family_score_bits") or 0.0) for w in windows if w.get("anchor_ortholog_confirmed") and w.get("n_fraction_pass")] or [0.0])
        by_el.setdefault(el, []).append({"best": best, "thr": float(thr)})
    if by_el:
        mults = [0.8, 0.9, 1.0, 1.1, 1.25, 1.5]
        srows = []
        for m in mults:
            supported = sum(1 for el, lst in by_el.items() if any(x["best"] >= m * x["thr"] and x["best"] > 0 for x in lst))
            srows.append({"threshold_multiplier": m, "elements_supported_ancestral_consistent": supported, "elements_assessed": len(by_el)})
        st.dataframe(pd.DataFrame(srows), use_container_width=True, hide_index=True)

    st.markdown("### Per-species window details")
    ids = sorted(ev)
    if ids:
        sel = st.selectbox("Candidate", ids, key="cs_cand")
        det = ev[sel]
        st.write(f"**Candidate** `{sel}` — family {det.get('family')} — threshold {det.get('family_threshold', {}).get('threshold_bits')} bits — status `{det.get('status')}`")
        wdf = pd.DataFrame(det.get("ortholog_windows", []))
        if len(wdf):
            cols = [c for c in ["species", "label", "clade", "window_status", "orthology_type", "anchor_gene_target_id", "assembly_accession", "chrom", "window_start_1based", "window_end_1based", "length_bp", "n_fraction", "family_threshold_bits", "best_family_score_bits", "family_detected_above_threshold", "repeatmasker_annotation", "interpretation"] if c in wdf.columns]
            st.dataframe(wdf[cols], use_container_width=True, hide_index=True, height=320)
    st.markdown("### Interpretation notes")
    for note in cs.get("interpretation_notes", []):
        st.markdown(f"- {note}")
    footer()


def page_reproducibility() -> None:
    page_header("Reproducibility", "Experiment manifests, seeds, checksums, version separation and rerun protocol")
    cfg = get_cfg()
    st.markdown(f"### FOSSILTRACE v{__version__} results and historical v1.0.0 results")
    hist = cfg.results_dir.parent / "historical_v1.0.0" / "builtin" / "summary.json"
    rows = []
    for label, p in [("Current bundled built-in results", cfg.results_dir / "summary.json"), ("Historical v1.0.0 built-in results", hist)]:
        d = read_json(p, None)
        if d:
            rows.append({"result_set": label, "experiment_id": d.get("experiment_id"), "created_utc": d.get("created_utc"), "version": d.get("version") or (d.get("params", {}) or {}).get("fossiltrace_version") or read_json(Path(p).parent / "manifest.json", {}).get("fossiltrace_version", ""), "calibrated_candidates": (d.get("counts") or {}).get("calibrated_candidates")})
    if rows:
        st.dataframe(pd.DataFrame(rows), use_container_width=True, hide_index=True)
    st.caption("Historical v1.0.0 results are kept separately and are never mixed with corrected results. The current bundled results are always the v1.1.0 outputs.")

    st.markdown("### Current built-in manifest")
    man = read_json(cfg.results_dir / "manifest.json", None)
    if man:
        cols = st.columns(4)
        cols[0].metric("Experiment", man.get("experiment_id", "NA"))
        cols[1].metric("Status", man.get("status", "NA"))
        cols[2].metric("Version", man.get("fossiltrace_version", "NA"))
        cols[3].metric("Output checksums", len(man.get("output_checksums", {})))
        st.json({k: man.get(k) for k in ["created_utc", "completed_utc", "random_seeds", "software_versions", "database_versions", "parameters", "statistical_assumptions", "warnings"]})
    else:
        st.info("No bundled manifest found.")

    st.markdown("### Experiment manifests in this workspace")
    rows = []
    store_root = cfg.experiments_dir
    for cat in ["builtin", "benchmark", "simulation", "user"]:
        d = store_root / cat
        if not d.exists():
            continue
        for mf in sorted(d.glob("*/manifest.json")):
            m = read_json(mf, {}) or {}
            rows.append({"category": cat, "experiment_id": m.get("experiment_id", mf.parent.name), "version": m.get("fossiltrace_version", ""), "status": m.get("status", ""), "created_utc": m.get("created_utc", ""), "outputs": len(m.get("output_checksums", {}))})
    if rows:
        st.dataframe(pd.DataFrame(rows), use_container_width=True, hide_index=True, height=240)
    else:
        st.caption("No manifest files found under experiments/.")

    st.markdown("### Rerun protocol")
    st.markdown(
        "1. `python scripts/run_builtin.py` — rerun the corrected built-in investigation (new experiment directory; never overwrites the original; mirrors outputs to `results/builtin/`).\n"
        "2. `python scripts/run_benchmark.py` — family-separated benchmark with leakage audit and training-only profiles.\n"
        "3. `python scripts/run_simulation.py` — synthetic simulation with a training-only profile.\n"
        "4. `python scripts/validate_tail_model.py` — calibration check of the optional Gumbel diagnostic (never used for classification).\n"
        "5. `python scripts/generate_report.py` — rebuild the 25-section Markdown + PDF report from saved outputs.\n"
        "6. `python scripts/package_release.py` — build the versioned ZIP and checksums.\n\n"
        "A rerun from a manifest creates a new experiment and never overwrites the source experiment. Per-candidate seeds: master seed + stable hash of fragment id (modulo 1,000,000); pairwise stage-1 seed = candidate seed + 7; adaptive stage-2 seeds = candidate seed + 100003 (profile-HMM) and + 200003 (pairwise)."
    )
    footer()
