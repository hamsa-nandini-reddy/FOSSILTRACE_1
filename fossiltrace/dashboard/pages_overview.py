"""Dashboard pages: Research Overview, Built-in Research Investigation, Data Acquisition."""
from __future__ import annotations

import json
import time
from pathlib import Path

import pandas as pd
import streamlit as st

from .. import __version__
from ..acquisition import validate_dataset
from ..config import Config, detect_optional_tools, get_logger
from ..references import ReferenceLibrary
from .common import (
    CATEGORY_COLORS,
    download_df,
    download_json,
    download_text,
    footer,
    get_benchmark_results,
    get_cfg,
    get_simulation_results,
    load_builtin,
    load_dataset,
    load_library_meta,
    load_provenance,
    metric_row,
    mpl_theme,
    page_header,
    show_fig,
)


def page_research_overview() -> None:
    page_header("Research Overview", "Reconstructing Ancient Mobile-Element Evolution from Degraded Genomic Protein Fossils")
    b = load_builtin()
    ds = load_dataset()
    bench = get_benchmark_results()
    s = b.get("summary", {}) or {}
    counts = s.get("counts", {}) if s else {}
    st.markdown(
        """
FOSSILTRACE is an independent computational genomics platform that tests whether **degraded protein-coding remnants of ancient mobile elements and viral integrations** can be detected in modern vertebrate genomes and distinguished from random sequence similarity using independent computational, statistical and evolutionary evidence.

The platform has two pathways that share one tested analysis engine:

- **Pathway A — Built-in real biological investigation**: real human GRCh38/hg38 ERV-containing loci, RepeatMasker annotations, gene-anchored orthologous windows from ten other vertebrates, and a curated Pfam/NCBI mobile-element protein reference library.
- **Pathway B — Analyze Your Own Dataset**: upload DNA genomes, proteins, annotations, reference proteins or metadata; the same engine runs in an isolated experiment directory.
"""
    )
    st.markdown("### Central research question")
    st.info("Can degraded protein-coding remnants of ancient mobile genetic elements and viral integrations be detected in modern vertebrate genomes and distinguished from random sequence similarity using independent computational, statistical and evolutionary evidence?")
    ca, cb = st.columns(2)
    with ca:
        st.markdown("### Research questions")
        st.markdown(
            "- **RQ1.** How does evolutionary sequence degradation affect detection of ancient mobile-element protein fossils?\n"
            "- **RQ2.** Which protein domains remain recognizable after substantial sequence divergence?\n"
            "- **RQ3.** How do pairwise alignment and profile-based homology methods perform on degraded protein fragments?\n"
            "- **RQ4.** Can insertions, deletions, frameshifts and interrupted reading frames be incorporated into candidate detection?\n"
            "- **RQ5.** How frequently do compositionally biased sequences produce misleading homology signals?\n"
            "- **RQ6.** Can comparative vertebrate genomic evidence support hypotheses about the evolutionary distribution of candidate fossils?\n"
            "- **RQ7.** Which candidate fragments survive independent statistical and biological validation?"
        )
        st.markdown("### Five evidence categories")
        for lab, col in CATEGORY_COLORS.items():
            st.markdown(f"- <span style='color:{col};font-weight:600'>{lab}</span>", unsafe_allow_html=True)
    with cb:
        st.markdown("### Original contribution")
        st.markdown(
            "An integrated evidence framework that keeps independent signals separate and combines them transparently: pairwise Smith-Waterman similarity, profile-HMM support, composition-adjusted empirical significance, alignment coverage, domain architecture, reading-frame disruption, genomic context, cross-species distribution, curated-reference match and method agreement. The framework is benchmarked against established individual methods (profile-HMM alone, pairwise alone) on held-out biological controls and synthetic degradation."
        )
        st.markdown("### What is computed here (no assumed positives)")
        if b.get("missing"):
            st.warning("Built-in results are not present yet. Run `python scripts/run_builtin.py` or open the Built-in Research Investigation page.")
        else:
            metric_row([("Fragments evaluated", counts.get("fragments", "NA")), ("Calibrated candidates", counts.get("calibrated_candidates", "NA")), ("Focal ERV elements", counts.get("focal_erv_elements", "NA")), ("Category ≥ 3", counts.get("statistically_supported_or_higher", "NA"))])
            st.caption(f"Built-in experiment `{s.get('experiment_id', 'n/a')}` — mode `{s.get('mode', 'n/a')}` — engine `{s.get('engine', 'n/a')}`")
    st.markdown("### Platform map")
    c1, c2, c3 = st.columns(3)
    c1.markdown("**Genomic analysis**\n- Genome Explorer\n- Six-Frame Translation\n- Protein Reference Library\n- Homology Search")
    c2.markdown("**Evidence and evolution**\n- Statistical Significance\n- Candidate Discovery\n- Candidate Evidence Viewer\n- Evolutionary Comparison\n- Phylogenetic Analysis")
    c3.markdown("**Validation and delivery**\n- Benchmark Laboratory\n- Simulation Laboratory\n- Analyze Your Own Dataset\n- Experiment Manager\n- Report Generator\n- Documentation and Reproducibility")
    st.markdown("### Status of key components")
    tools = detect_optional_tools()
    bench_status = "available" if bench.get("summary") else "not run"
    sim_status = "available" if get_simulation_results().get("summary") else "not run"
    st.markdown(
        f"- Built-in biological dataset: **{'present' if ds else 'missing'}** (`{ds.get('dataset_id', 'n/a')}`, {ds.get('counts', {}).get('windows_ok', '?')}/{ds.get('counts', {}).get('windows_total', '?')} ortholog windows ok)\n"
        f"- Curated reference library: **{len(load_library_meta().get('profiles', []))} profiles**, {len(load_library_meta().get('proteins', []))} reference proteins\n"
        f"- Benchmark results: **{bench_status}**; simulation results: **{sim_status}**\n"
        f"- Optional tools available on this host: {', '.join(k for k, v in tools.items() if v) or 'none'} (PyHMMER: {'available' if tools.get('pyhmmer') else 'not usable'}; the built-in ftpv profile engine is used)\n"
        f"- FOSSILTRACE version: **{__version__}**"
    )
    footer()


def page_builtin_investigation() -> None:
    page_header("Built-in Research Investigation", "Pathway A — real biological data: human ERV loci, orthologous windows and curated mobile-element references")
    b = load_builtin()
    cfg = get_cfg()
    s = b.get("summary", {}) or {}
    if b.get("missing"):
        st.warning("No built-in results found in results/builtin. Run the investigation below or `python scripts/run_builtin.py`.")
    else:
        counts = s.get("counts", {})
        metric_row(
            [
                ("Regions", counts.get("regions", "NA")),
                ("Fragments", counts.get("fragments", "NA")),
                ("Pairwise screened", counts.get("pairwise_screened", "NA")),
                ("Calibrated", counts.get("calibrated_candidates", "NA")),
                ("Focal candidates", counts.get("focal_candidates", "NA")),
                ("Category ≥ 3", counts.get("statistically_supported_or_higher", "NA")),
            ]
        )
        st.caption(f"Experiment `{s.get('experiment_id', '?')}` | dataset `{s.get('dataset_id', '?')}` | engine `{s.get('engine', '?')}` | elapsed {s.get('elapsed_seconds', '?')} s | created {s.get('created_utc', '?')}")
        cands: pd.DataFrame = b.get("candidates", pd.DataFrame())
        elements: pd.DataFrame = b.get("elements", pd.DataFrame())
        if not cands.empty:
            import matplotlib.pyplot as plt

            plt = mpl_theme()
            labels = list(CATEGORY_COLORS.keys())
            all_counts = [sum(1 for c in cands.get("category_label", []) if c == lab) for lab in labels]
            focal = cands[cands.get("role", "") == "focal"] if "role" in cands.columns else cands.iloc[0:0]
            focal_counts = [sum(1 for c in focal.get("category_label", []) if c == lab) for lab in labels]
            fig, ax = plt.subplots(figsize=(9, 3.4))
            x = range(len(labels))
            ax.bar([i - 0.18 for i in x], all_counts, width=0.36, label="All calibrated candidates", color="#4cc9f0")
            ax.bar([i + 0.18 for i in x], focal_counts, width=0.36, label="Focal ERV candidates", color="#f4a261")
            ax.set_xticks(list(x))
            ax.set_xticklabels([lab.replace(" candidate", "").replace(" similarity", "") for lab in labels], rotation=12)
            ax.set_ylabel("Candidates")
            ax.set_title("Evidence categories (computed from the executed built-in analysis)")
            ax.legend()
            for i, (a, f) in enumerate(zip(all_counts, focal_counts)):
                ax.text(i - 0.18, a + 0.3, str(a), ha="center", fontsize=7, color="#c9d1d9")
                ax.text(i + 0.18, f + 0.3, str(f), ha="center", fontsize=7, color="#c9d1d9")
            show_fig(fig, "builtin_categories", 9.2, 3.6)
        st.markdown("### Top focal candidates")
        if not cands.empty:
            focal = cands[cands["role"] == "focal"].copy() if "role" in cands.columns else cands.copy()
            cols = ["query_id", "element_id", "length_aa", "hmm_profile", "hmm_score_bits", "hmm_coverage", "hmm_q", "pair_ref", "pairwise_score", "pairwise_pct_identity", "pairwise_query_coverage", "pairwise_q", "in_erv_context", "cross_species_support", "category", "category_label"]
            cols = [c for c in cols if c in focal.columns]
            st.dataframe(focal[cols].head(25), use_container_width=True, hide_index=True)
            c1, c2, c3 = st.columns(3)
            with c1:
                download_df(focal, "Download focal candidates CSV", "builtin_focal_candidates.csv", "dl_focal_csv")
            with c2:
                p = cfg.results_dir / "candidates.fasta"
                if p.exists():
                    download_text(p.read_text(encoding="utf-8"), "Download candidates FASTA", "builtin_candidates.fasta", "dl_cand_fasta", "text/x-fasta")
            with c3:
                download_json(s, "Download summary JSON", "builtin_summary.json", "dl_builtin_summary")
        st.markdown("### ERV element summary")
        if not elements.empty:
            st.dataframe(elements, use_container_width=True, hide_index=True)
        st.markdown("### Processing steps recorded in the experiment manifest")
        man = b.get("manifest") or {}
        for i, step in enumerate(man.get("processing_steps", []), start=1):
            st.markdown(f"{i}. {step}")
        if man.get("statistical_assumptions"):
            with st.expander("Statistical assumptions recorded in the manifest"):
                st.json(man["statistical_assumptions"])
        if s.get("warnings"):
            st.warning("Warnings: " + "; ".join(s["warnings"]))
        st.caption(f"Raw outputs directory: `{b.get('dir')}`. The full scientific report is on the Report Generator page.")
    st.markdown("---")
    st.markdown("### Run the built-in investigation live")
    st.caption("The full run scans about 10,000 translated fragments and calibrates up to 200 candidates with composition-preserving shuffles. It takes several minutes on a laptop. A live run creates a NEW experiment and does not overwrite the bundled results.")
    with st.form("builtin_run_form"):
        c1, c2, c3, c4 = st.columns(4)
        cal_cap = c1.number_input("Calibration cap", min_value=10, max_value=400, value=200, step=10)
        nonfocal_cap = c2.number_input("Non-focal candidate cap", min_value=0, max_value=200, value=50, step=10)
        hmm_reps = c3.number_input("Profile-HMM shuffle replicates", min_value=19, max_value=499, value=199, step=20)
        pair_reps = c4.number_input("Pairwise shuffle replicates", min_value=9, max_value=249, value=49, step=10)
        submitted = st.form_submit_button("Run built-in investigation (live)")
    if submitted:
        from ..pipeline import run_builtin_investigation

        bar = st.progress(0.0, text="Starting the built-in investigation…")
        status = st.empty()

        def _progress(frac: float, msg: str) -> None:
            bar.progress(min(1.0, max(0.0, frac)), text=msg)

        t0 = time.time()
        try:
            res = run_builtin_investigation(Config(), calibration_cap=int(cal_cap), nonfocal_cap=int(nonfocal_cap), calibration_replicates=int(hmm_reps), pairwise_replicates=int(pair_reps), mirror_to_results=False, progress=_progress)
            status.success(f"Completed in {time.time() - t0:.0f} s. New experiment: {res['experiment_id']} (bundled results were not changed).")
            st.json(res["summary"]["counts"])
        except Exception as exc:  # noqa: BLE001
            status.error(f"Built-in run failed: {type(exc).__name__}: {exc}")
    footer()


def page_data_acquisition() -> None:
    page_header("Data Provenance", "Real public biological records, provenance register, database versions and integrity verification")
    cfg = get_cfg()
    ds = load_dataset()
    if not ds:
        st.error("Built-in dataset is missing. Run `python scripts/build_dataset.py`.")
        footer()
        return
    counts = ds.get("counts", {})
    metric_row(
        [
            ("Loci", counts.get("loci", "NA")),
            ("ERV internal regions", counts.get("erv_internal_regions", "NA")),
            ("Usable windows", f"{counts.get('windows_ok', '?')}/{counts.get('windows_total', '?')}"),
            ("Pfam profiles", counts.get("profiles", "NA")),
            ("Reference proteins", counts.get("reference_proteins", "NA")),
            ("Held-out positives", counts.get("heldout_positives", "NA")),
        ]
    )
    st.markdown("### Dataset manifest")
    st.write(f"**Dataset:** `{ds.get('dataset_id')}` — built {ds.get('built_utc')} — Ensembl release {ds.get('ensembl_release')} — UCSC genome {ds.get('ucsc_genome')}")
    st.write(ds.get("description", ""))
    tabs = st.tabs(["Provenance register", "Species panel", "Ortholog windows", "Integrity verification", "Sources & licences", "Rebuild / larger panels"])
    with tabs[0]:
        prov = load_provenance()
        if prov.empty:
            st.warning("provenance_register.csv not found.")
        else:
            src_counts = prov["source"].value_counts().rename_axis("source").reset_index(name="entries") if "source" in prov.columns else pd.DataFrame()
            st.dataframe(src_counts, use_container_width=True, hide_index=True)
            fcol = st.selectbox("Filter by source", ["All"] + sorted(prov["source"].dropna().unique().tolist()), key="prov_source")
            view = prov if fcol == "All" else prov[prov["source"] == fcol]
            show_cols = [c for c in ["entry_id", "local_file", "source", "database", "accession", "species", "release", "retrieved_utc", "bytes", "sha256", "license", "url"] if c in view.columns]
            st.dataframe(view[show_cols], use_container_width=True, hide_index=True, height=420)
            download_df(view[show_cols], "Download provenance register (filtered) CSV", "provenance_register_filtered.csv", "dl_prov")
            st.caption(f"{len(prov)} provenance entries with SHA-256 checksums of bundled files.")
    with tabs[1]:
        panel = pd.DataFrame(ds.get("panel", []))
        if not panel.empty:
            if "chrom_lengths" in panel.columns:
                panel = panel.drop(columns=["chrom_lengths"])
            st.dataframe(panel, use_container_width=True, hide_index=True)
            st.caption("Ensembl species metadata (taxon ID, assembly name and accession) were retrieved from the Ensembl REST API.")
    with tabs[2]:
        rows = pd.DataFrame(ds.get("windows", []))
        if not rows.empty:
            cols = [c for c in ["locus_id", "species", "label", "clade", "taxon_id", "assembly", "assembly_accession", "chrom", "window_start_1based", "window_end_1based", "length_bp", "n_fraction", "gc_content", "anchor_gene_human_id", "anchor_gene_human_symbol", "anchor_gene_target_id", "orthology_type", "mapping_method", "status", "notes"] if c in rows.columns]
            st.dataframe(rows[cols], use_container_width=True, hide_index=True, height=380)
            st.caption("Windows are mapped from human windows by linear gene-anchored synteny (capped at 100 kb). Status `no_ortholog` means Ensembl Compara returned no orthologue for the anchor gene; these windows are not imputed.")
            download_df(rows[cols], "Download window table CSV", "ortholog_windows.csv", "dl_windows")
        st.markdown("### ERV internal regions (RepeatMasker)")
        erv = []
        for lm in ds.get("loci", []):
            for el in lm.get("erv_internal_regions", []):
                erv.append({"locus_id": lm["locus_id"], **el})
        if erv:
            st.dataframe(pd.DataFrame(erv), use_container_width=True, hide_index=True)
    with tabs[3]:
        if st.button("Verify all bundled checksums and reference library", key="verify_btn"):
            with st.spinner("Checking SHA-256 checksums, provenance entries and reference library…"):
                val = validate_dataset(cfg.data_dir)
                rlib = ReferenceLibrary.from_builtin(cfg.data_dir)
                rval = rlib.validate(cfg.data_dir)
            if val["valid"] and rval["valid"]:
                st.success(f"Verified {val['checked']} files and {val['n_provenance_entries']} provenance entries. Reference library valid ({rval['n_profiles']} profiles, {rval['n_proteins']} proteins).")
            else:
                st.error("Integrity problems found:")
                st.write(val.get("errors", []) + rval.get("errors", []))
            if val.get("warnings") or rval.get("warnings"):
                st.info("Warnings: " + "; ".join((val.get("warnings") or []) + (rval.get("warnings") or [])))
        st.markdown("### How the dataset was acquired")
        st.markdown(
            "- **UCSC Genome Browser REST API**: hg38 (GRCh38) sequence and RepeatMasker (rmsk) track for four human windows containing ERV internal regions.\n"
            "- **Ensembl REST API**: gene lookup, Compara orthologues, sequence regions and assembly metadata for the vertebrate panel.\n"
            "- **InterPro/Pfam API**: profile HMMs, seed alignments; held-out family members via InterPro UniProt members + UniProt REST.\n"
            "- **NCBI E-utilities**: curated RefSeq mobile-element protein records.\n"
            "- Every response is cached under `build_cache/` (not bundled) and every bundled file is recorded in the provenance register with URL, accession/version, retrieval time and SHA-256.\n"
            "- `scripts/build_dataset.py` reproduces the acquisition; `scripts/verify_references.py` verifies the literature DOIs via Crossref."
        )
    with tabs[4]:
        lic = ds.get("licensing_summary", {})
        for k, v in lic.items():
            st.markdown(f"- **{k}**: {v}")
        st.markdown("### Reference library provenance")
        lib = load_library_meta()
        profs = pd.DataFrame(lib.get("profiles", []))
        if not profs.empty:
            st.dataframe(profs[[c for c in ["key", "family", "accession", "label", "length", "nseq", "ga", "hmm_sha256"] if c in profs.columns]], use_container_width=True, hide_index=True)
        st.caption(f"Reference library version {lib.get('library_version', '?')}; created {lib.get('created_utc', '?')}.")
    with tabs[5]:
        st.markdown(
            "The bundled panel is deliberately small so the built-in investigation runs immediately after launch and fits hosted resource limits. To analyse larger panels or whole genomes:\n\n"
            "1. Edit `fossiltrace/config.py` (`BUILTIN_LOCI`, `SPECIES_PANEL`) or build your own dataset directory with the same layout.\n"
            "2. Run `python scripts/build_dataset.py --refresh` (requires internet).\n"
            "3. Run `python scripts/run_builtin.py --calibration-cap 300`.\n"
            "4. Alternatively, upload your own genome windows, proteins, annotations and references on the **Analyze Your Own Dataset** page.\n\n"
            "The core engine never requires BLAST+, HMMER, MAFFT or other system executables; optional tools are detected only for reporting."
        )
        st.json(ds.get("http_stats", {}))
    footer()
