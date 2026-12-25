"""Dashboard pages: Analyze Your Own Dataset, Experiment Manager, Documentation and Reproducibility."""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from .. import __version__
from ..config import Config, PFAM_PANEL
from ..experiments import database_versions, software_versions, verify_manifest_outputs
from ..hmm import pyhmmer_available
from ..reporting import generate_report, load_verified_references
from ..utils import read_json, sha256_file
from .common import (
    alignment_text,
    download_df,
    download_json,
    download_text,
    footer,
    get_cfg,
    get_library,
    get_store,
    load_builtin,
    metric_row,
    mpl_theme,
    page_header,
    show_alignment_pair,
    show_fig,
)


def _show_user_result(res: dict) -> None:
    from ..pipeline import load_results

    out_dir = Path(res["outputs_dir"])
    data = load_results(out_dir)
    summary = data.get("summary", {}) or res.get("summary", {})
    counts = summary.get("counts", {})
    st.markdown(f"**Experiment `{res['experiment_id']}`** — outputs stored in `{out_dir}` (uploaded files are in `{Path(res['experiment_dir']) / 'inputs'}`, never overwritten).")
    metric_row([("Input regions", counts.get("regions", "NA")), ("Fragments", counts.get("fragments", "NA")), ("Pairwise screened", counts.get("pairwise_screened", "NA")), ("Calibrated candidates", counts.get("calibrated_candidates", "NA")), ("Category ≥ 3", counts.get("statistically_supported_or_higher", "NA"))])
    cands: pd.DataFrame = data.get("candidates", pd.DataFrame())
    tabs = st.tabs(["Candidates", "Alignments", "Statistics & nulls", "QC and inputs", "Downloads"])
    with tabs[0]:
        if cands.empty:
            st.info("No calibrated candidates. Try a lower minimum fragment length, more replicates, or check that your sequences are valid.")
        else:
            cats = counts.get("categories", {})
            st.write("Category counts: " + ", ".join(f"{k}: {v}" for k, v in cats.items()))
            cols = [c for c in ["query_id", "species", "length_aa", "hmm_profile", "hmm_score_bits", "hmm_coverage", "hmm_q", "pair_ref", "pairwise_score", "pairwise_pct_identity", "pairwise_query_coverage", "pairwise_q", "in_erv_context", "category", "category_label", "user_label"] if c in cands.columns]
            st.dataframe(cands[cols], use_container_width=True, hide_index=True, height=300)
    with tabs[1]:
        alns = data.get("alignments", {}) or {}
        if not alns:
            st.info("No alignments stored.")
        else:
            qid = st.selectbox("Candidate", list(alns.keys()), key=f"ur_aln_{res['experiment_id']}")
            entry = alns[qid]
            pair = entry.get("pairwise") or {}
            hmm = entry.get("hmm") or {}
            if pair:
                st.caption(f"Pairwise vs {pair.get('ref_id')} ({pair.get('family')}): score {pair.get('score')}, identity {pair.get('pct_identity')}%")
                show_alignment_pair(pair.get("q_aligned", ""), pair.get("r_aligned", ""), "query", str(pair.get("ref_id")))
            if hmm:
                st.caption(f"Profile-HMM {hmm.get('profile_key')} ({hmm.get('profile_accession')}): {hmm.get('score_bits')} bits")
                show_alignment_pair(hmm.get("q_aligned", ""), hmm.get("t_aligned", ""), "query", "profile consensus")
    with tabs[2]:
        if cands.empty:
            st.info("No calibrated candidates.")
        else:
            pcol = [c for c in ["query_id", "hmm_score_bits", "hmm_p", "hmm_p_empirical", "hmm_p_method", "hmm_q", "pairwise_score", "pairwise_p", "pairwise_p_empirical", "pairwise_p_method", "pairwise_q", "low_complexity_fraction", "entropy_bits"] if c in cands.columns]
            st.dataframe(cands[pcol].head(50), use_container_width=True, hide_index=True)
            nulls = data.get("nulls", {}) or {}
            ids = [q for q in cands["query_id"].tolist() if q in nulls]
            if ids:
                qid = st.selectbox("Null distribution for candidate", ids, key=f"ur_null_{res['experiment_id']}")
                row = cands[cands["query_id"] == qid].iloc[0]
                plt = mpl_theme()
                fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.0))
                for ax, key, obs, col in [("hmm", "hmm", float(row["hmm_score_bits"]), "#4cc9f0"), ("pairwise", "pairwise", float(row["pairwise_score"]), "#f4a261")]:
                    arr = np.array(nulls[qid].get(ax, []), dtype=float) if False else np.array(nulls[qid].get(key, []), dtype=float)
                    if arr.size:
                        ax.hist(arr, bins=min(25, max(8, arr.size // 4)), color=col, alpha=0.75, edgecolor="#0b1118")
                        ax.axvline(obs, color="#ef6f6c", lw=1.8, label=f"observed {obs:.1f}")
                        ax.legend()
                    ax.set_title(f"{key} null (n={arr.size})")
                show_fig(fig, f"user_nulls_{res['experiment_id']}", 10.2, 3.2)
    with tabs[3]:
        qc = data.get("qc", {}) or {}
        reg = pd.DataFrame(qc.get("regions", []))
        if not reg.empty:
            st.dataframe(reg, use_container_width=True, hide_index=True)
        st.caption(f"Fragments inside annotated ERV/repeat context: {qc.get('n_fragments_in_erv_context', 0)} | annotations parsed: {qc.get('n_annotations', 0)}")
        man = data.get("manifest") or res.get("manifest") or {}
        st.json({"inputs": man.get("inputs", []), "input_checksums": man.get("input_checksums", {}), "privacy": summary.get("privacy", "")})
        if summary.get("warnings"):
            st.warning("Warnings: " + "; ".join(summary["warnings"]))
    with tabs[4]:
        cols = st.columns(3)
        for col, name in zip(cols, ["candidates.csv", "candidates.fasta", "summary.json", "manifest.json", "pairwise_hits.csv", "hmm_hits.csv"]):
            p = out_dir / name
            if p.exists():
                mime = "application/json" if name.endswith(".json") else ("text/x-fasta" if name.endswith(".fasta") else "text/csv")
                col.download_button(f"Download {name}", p.read_bytes(), file_name=f"{res['experiment_id']}_{name}", mime=mime, key=f"dl_ur_{res['experiment_id']}_{name}")
        if st.button("Generate PDF + Markdown report for this experiment", key=f"ur_report_{res['experiment_id']}"):
            with st.spinner("Rendering report…"):
                rep = generate_report(data, out_dir / "report", references=load_verified_references(get_cfg()), title=f"FOSSILTRACE experiment report — {res['experiment_id']}")
            for k, lab, mime in [("markdown", "Download Markdown report", "text/markdown"), ("pdf", "Download PDF report", "application/pdf")]:
                p = Path(rep.get(k, ""))
                if p.exists():
                    st.download_button(lab, p.read_bytes(), file_name=p.name, mime=mime, key=f"dl_ur_rep_{k}_{res['experiment_id']}")
        st.caption("All uploads and outputs are local to this application environment and this experiment directory. Delete the experiment on the Experiment Manager page to remove them.")


def page_analyze_own() -> None:
    page_header("Analyze Your Own Dataset", "Pathway B — upload DNA genomes, proteins, annotations, references or metadata; the same FOSSILTRACE engine runs in an isolated experiment")
    st.markdown(
        "Supported: FASTA (`.fasta`, `.fa`, `.fna`, `.faa`), GFF3 (`.gff3`, `.gff`), GTF (`.gtf`), GenBank (`.gb`, `.gbk`), CSV/TSV metadata. "
        "DNA input is translated in all six frames; protein input is used directly. Uploaded files are validated and stored in `experiments/user/<experiment_id>/inputs/` with SHA-256 checksums. "
        "**Privacy:** processing happens inside the local application environment; uploaded sequences are never sent to third-party services."
    )
    with st.expander("How the analysis works and limits", expanded=False):
        st.markdown(
            "- Every valid DNA record is six-frame translated (stop-delimited fragments ≥ minimum length); protein records are split at stop codons.\n"
            "- Fragments are scanned with the 7 built-in Pfam profile HMMs (ftpv engine) and compared by Smith-Waterman against the built-in reference proteins plus any reference proteins you upload.\n"
            "- Prescreened candidates (all focal fragments + top non-focal fragments) are calibrated with composition-preserving shuffles; p-values use the empirical estimator with Gumbel tail calibration; Benjamini-Hochberg FDR is applied to the calibrated candidate family.\n"
            "- Optional annotations (GFF3/GTF) are used to flag fragments overlapping ERV/LTR/repeat features (`in_erv_context`).\n"
            "- Optional metadata/labels CSV with columns `id,label` attaches your labels to candidates.\n"
            "- Cross-species comparative evidence is not computed for a single upload unless you run the built-in investigation.\n"
            "- Resource guidance: keep uploads under about 60 MB per file; whole vertebrate chromosomes (hundreds of Mb) are not suitable for the interactive workflow. For large panels use `scripts/build_dataset.py` and `scripts/run_builtin.py`."
        )
    c1, c2 = st.columns(2)
    with c1:
        genome_files = st.file_uploader("Genome / DNA FASTA (optional)", type=["fasta", "fa", "fna", "fas", "txt"], accept_multiple_files=True, key="up_genome")
        protein_files = st.file_uploader("Protein FASTA (optional)", type=["fasta", "fa", "faa", "fas", "txt"], accept_multiple_files=True, key="up_protein")
        ann_files = st.file_uploader("Annotations (GFF3 / GTF / GenBank, optional)", type=["gff3", "gff", "gtf", "gb", "gbk", "genbank"], accept_multiple_files=True, key="up_ann")
    with c2:
        ref_files = st.file_uploader("Reference proteins FASTA (optional, added to the reference library)", type=["fasta", "fa", "faa", "txt"], accept_multiple_files=True, key="up_ref")
        meta_files = st.file_uploader("Metadata / labels (CSV or TSV, optional; columns id,label)", type=["csv", "tsv", "txt"], accept_multiple_files=True, key="up_meta")
        description = st.text_input("Experiment description", value="User-uploaded biological dataset analysis", key="up_desc")
    with st.form("user_options_form"):
        st.markdown("#### Analysis parameters")
        c1, c2, c3, c4 = st.columns(4)
        min_aa = c1.slider("Minimum fragment length (aa)", 20, 150, 50, 5, key="up_minaa")
        cal_cap = c2.number_input("Calibration cap", min_value=5, max_value=300, value=80, step=5, key="up_calcap")
        hmm_reps = c3.number_input("Profile-HMM shuffle replicates", min_value=19, max_value=499, value=99, step=10, key="up_hmmreps")
        pair_reps = c4.number_input("Pairwise shuffle replicates", min_value=9, max_value=249, value=29, step=5, key="up_pairreps")
        c5, c6, c7, c8 = st.columns(4)
        fdr = c5.selectbox("FDR threshold", [0.01, 0.05, 0.1, 0.2], index=1, key="up_fdr")
        min_cov = c6.slider("Minimum coverage", 0.05, 0.8, 0.2, 0.05, key="up_cov")
        seed = c7.number_input("Random seed", min_value=1, max_value=100_000_000, value=20261224, step=1, key="up_seed")
        use_profiles = c8.checkbox("Use built-in profile-HMMs", value=True, key="up_profiles")
        genome_kind = st.selectbox("Genome file type", ["DNA (six-frame translation)", "Auto-detect"], index=0, key="up_gkind")
        submitted = st.form_submit_button("Validate and run FOSSILTRACE analysis")
    if submitted:
        uploads: list[dict] = []
        kind = "dna" if genome_kind.startswith("DNA") else "auto"
        for f in genome_files or []:
            uploads.append({"name": f.name, "bytes": f.getvalue(), "role": "genome", "kind": kind})
        for f in protein_files or []:
            uploads.append({"name": f.name, "bytes": f.getvalue(), "role": "protein", "kind": "protein"})
        for f in ann_files or []:
            uploads.append({"name": f.name, "bytes": f.getvalue(), "role": "annotation"})
        for f in ref_files or []:
            uploads.append({"name": f.name, "bytes": f.getvalue(), "role": "reference", "kind": "protein"})
        for f in meta_files or []:
            uploads.append({"name": f.name, "bytes": f.getvalue(), "role": "metadata"})
        if not uploads:
            st.error("Upload at least one genome (DNA) or protein FASTA file. Note: uploaded files appear only after the uploader finishes receiving them.")
        else:
            from ..pipeline import submit_user_experiment

            opts = {"min_fragment_aa": int(min_aa), "calibration_cap": int(cal_cap), "calibration_replicates": int(hmm_reps), "pairwise_replicates": int(pair_reps), "fdr_threshold": float(fdr), "min_coverage": float(min_cov), "random_seed": int(seed), "use_builtin_profiles": bool(use_profiles), "nonfocal_cap": 40}
            bar = st.progress(0.0, text="Validating uploads…")

            def _prog(frac: float, msg: str) -> None:
                bar.progress(min(1.0, max(0.0, 0.02 + 0.98 * frac)), text=msg)

            t0 = time.time()
            try:
                res = submit_user_experiment(Config(), uploads, options=opts, description=description or "User-uploaded dataset analysis", progress=_prog)
                st.session_state["last_user_exp"] = res
                bar.progress(1.0, text=f"Completed in {time.time() - t0:.1f} s")
                st.success(f"Analysis completed: experiment `{res['experiment_id']}` in {time.time() - t0:.1f} s.")
            except ValueError as exc:
                bar.empty()
                st.error(str(exc))
            except Exception as exc:  # noqa: BLE001
                bar.empty()
                st.error(f"Analysis failed: {type(exc).__name__}: {exc}")
    last = st.session_state.get("last_user_exp")
    if last:
        st.markdown("---")
        _show_user_result(last)
    footer()


def page_experiment_manager() -> None:
    page_header("Experiment Manager", "Independent experiment storage, manifests, reruns and deletion")
    cfg = get_cfg()
    store = get_store()
    exps = store.list_experiments()
    if not exps:
        st.info("No experiments stored yet. Run the built-in investigation or upload your own dataset.")
        footer()
        return
    df = pd.DataFrame([{k: v for k, v in e.items() if k not in ("manifest",)} for e in exps])
    cats = ["All"] + sorted(df["category"].unique().tolist())
    cat = st.selectbox("Category filter", cats, key="em_cat")
    view = df if cat == "All" else df[df["category"] == cat]
    st.dataframe(view[["experiment_id", "category", "created_utc", "completed_utc", "status", "n_warnings", "n_errors", "description"]], use_container_width=True, hide_index=True, height=260)
    st.caption(f"Storage root: `{cfg.experiments_dir}` — categories: builtin (Pathway A), user (Pathway B), benchmark, simulation. Built-in, user and synthetic data are never mixed.")
    ids = view["experiment_id"].tolist()
    sel = st.selectbox("Select experiment", ids, key="em_sel")
    e = next(x for x in exps if x["experiment_id"] == sel)
    exp_dir = Path(e["path"])
    manifest = e.get("manifest") or {}
    tabs = st.tabs(["Manifest", "Verify outputs", "Rerun from manifest", "Delete experiment"])
    with tabs[0]:
        st.markdown(f"**Directory:** `{exp_dir}`")
        st.json({k: manifest.get(k) for k in ["experiment_id", "category", "description", "created_utc", "completed_utc", "status", "parameters", "random_seeds", "software_versions", "database_versions", "data_sources", "statistical_assumptions", "warnings", "errors", "input_checksums"]})
        with st.expander("Processing steps"):
            for i, s in enumerate(manifest.get("processing_steps", []), start=1):
                st.markdown(f"{i}. {s}")
        with st.expander("Full manifest JSON"):
            st.json(manifest)
        download_json(manifest, "Download manifest JSON", f"{sel}_manifest.json", f"dl_em_manifest_{sel}")
    with tabs[1]:
        if st.button("Verify output checksums", key="em_verify"):
            v = verify_manifest_outputs(exp_dir, manifest)
            if v["valid"]:
                st.success(f"All {v['checked']} recorded output files match their SHA-256 checksums.")
            else:
                st.error(f"Verification problems — missing: {v['missing']}; mismatch: {v['mismatch']}")
        st.caption("Manifests record input checksums, parameters, seeds, software/database versions, statistical assumptions and output checksums. Reruns create a new experiment and never overwrite existing results.")
    with tabs[2]:
        st.markdown("Re-execute this experiment from its saved manifest and inputs. A **new** experiment is created with `rerun_of` recorded in its manifest; the original is untouched.")
        if st.button("Rerun experiment", key="em_rerun"):
            from ..pipeline import rerun_experiment

            bar = st.progress(0.0, text="Rerunning…")

            def _prog(frac: float, msg: str) -> None:
                bar.progress(min(1.0, max(0.0, frac)), text=msg)

            try:
                res = rerun_experiment(cfg, e["category"], sel, progress=_prog)
                bar.progress(1.0, text="Rerun completed")
                st.success(f"Rerun completed as new experiment `{res['experiment_id']}`.")
                st.json((res.get("summary") or {}).get("counts", {}))
            except Exception as exc:  # noqa: BLE001
                st.error(f"Rerun failed: {type(exc).__name__}: {exc}")
    with tabs[3]:
        st.markdown("Delete this experiment, its uploaded inputs and its outputs. This action cannot be undone.")
        ok = st.checkbox(f"I understand that experiment {sel} and all its files will be deleted", key=f"em_del_ok_{sel}")
        if st.button("Delete experiment", disabled=not ok, key=f"em_del_{sel}"):
            try:
                store.delete(e["category"], sel)
                if st.session_state.get("last_user_exp", {}).get("experiment_id") == sel:
                    st.session_state.pop("last_user_exp", None)
                st.success(f"Deleted experiment {sel} and its files.")
                st.caption("Refresh the page to see the updated list.")
            except Exception as exc:  # noqa: BLE001
                st.error(f"Delete failed: {exc}")
    footer()


def page_documentation() -> None:
    page_header("Documentation and Limitations", "Project documentation, versions, engine information, manifests, limitations and the reproduction protocol")
    cfg = get_cfg()
    tabs = st.tabs(["README", "Documentation files", "Reproducibility", "Software & database versions", "Engine information", "Known limitations"])
    with tabs[0]:
        p = cfg.root / "README.md"
        if p.exists():
            md = p.read_text(encoding="utf-8")
            st.download_button("Download README.md", md.encode("utf-8"), file_name="README.md", mime="text/markdown", key="dl_doc_readme")
            st.markdown(md[:25000])
        else:
            st.info("README.md not found.")
    with tabs[1]:
        docs = sorted((cfg.root / "docs").glob("*")) if (cfg.root / "docs").exists() else []
        if docs:
            names = [f.name for f in docs if f.is_file()]
            sel = st.selectbox("Open documentation file", names, key="doc_file")
            fp = cfg.root / "docs" / sel
            if fp.suffix.lower() in (".md", ".txt", ".cff", ".yaml", ".yml", ".json", ".csv"):
                text = fp.read_text(encoding="utf-8", errors="replace")
                st.download_button(f"Download {sel}", fp.read_bytes(), file_name=sel, mime="text/plain", key=f"dl_doc_{sel}")
                st.markdown(text[:25000])
            else:
                st.caption(f"{sel} ({fp.stat().st_size / 1024:.0f} KB)")
        else:
            st.info("No docs directory found.")
    with tabs[2]:
        st.markdown(
            "**Reproduce the built-in investigation:**\n\n"
            "1. `python scripts/build_dataset.py` — re-acquires the bundled biological dataset from UCSC, Ensembl, InterPro/Pfam, UniProt and NCBI with checksums and provenance (internet required; cached).\n"
            "2. `python scripts/verify_references.py` — re-verifies every DOI against Crossref metadata.\n"
            "3. `python scripts/run_builtin.py` — runs the full built-in analysis (fresh experiment, mirrors outputs to `results/builtin/`).\n"
            "4. `python scripts/run_benchmark.py` and `python scripts/run_simulation.py` — biological benchmark and synthetic simulation.\n"
            "5. `python scripts/generate_report.py` — renders the Markdown + PDF scientific report.\n"
            "6. `python -m pytest tests -q` — runs the automated test suite (unit, integration, end-to-end, dashboard).\n\n"
            "**Rerun any experiment from its manifest:** Experiment Manager → select experiment → Rerun from manifest (creates a new experiment, never overwrites). Each manifest stores input checksums, parameters, random seeds, software/database versions, processing steps, statistical assumptions, warnings and output checksums.\n\n"
            "**Random seeds:** master seed in `fossiltrace/config.py` (overridable in the dashboard); per-candidate seeds = master seed + stable hash of the fragment ID modulo 1,000,000; pairwise null uses the candidate seed + 7; benchmark/simulation use their own recorded seeds.\n\n"
            "**Environment:** Python 3.12, pinned in `requirements.txt` (lockfile `requirements.lock.txt`). No external bioinformatics executables are required. Optional tools are detected and reported only."
        )
        st.markdown("**Quick commands**")
        st.markdown('<div class="ft-mono">pip install -r requirements.txt\npython scripts/run_builtin.py\nstreamlit run app.py</div>', unsafe_allow_html=True)
        st.markdown("**Deterministic settings recorded in the built-in manifest**")
        man = read_json(cfg.results_dir / "manifest.json", {}) or {}
        st.json({"parameters": man.get("parameters", {}), "random_seeds": man.get("random_seeds", {}), "input_checksums": man.get("input_checksums", {})})
    with tabs[3]:
        st.markdown("**Software versions**")
        st.json(software_versions())
        st.markdown("**Database versions (built-in dataset)**")
        st.json(database_versions(cfg, read_json(cfg.data_dir / "references" / "reference_library.json", {}) or {}))
        st.markdown("**Built-in dataset manifest**")
        ds = read_json(cfg.data_dir / "dataset.json", {}) or {}
        st.json({k: ds.get(k) for k in ["dataset_id", "built_utc", "ensembl_release", "ucsc_genome", "counts"]})
    with tabs[4]:
        st.markdown(
            "### Engine information\n\n"
            "**Profile-HMM engine — `ftpv_profile_viterbi` (FOSSILTRACE implementation, not HMMER)**\n\n"
            "- Algorithm: local free-start/free-end Viterbi on profile log-odds from Pfam HMMER3 text profiles (match emissions, insert emissions, seven transition log-probabilities per node, HMMER3 background frequencies).\n"
            "- Implementation: pure NumPy, `fossiltrace/hmm.py`. No HMMER E-values, bias correction or entropy weighting are computed.\n"
            "- Score units: bits (natural log-odds / ln 2). Significance comes only from empirical null distributions.\n"
            "- Dependencies: NumPy. PyHMMER is optional and only used for comparison/reporting when importable.\n"
            "- Validation: unit tests on parsing, hand-computable scoring cases, shuffled controls, ambiguity handling and coverage; optional comparison with PyHMMER when available on the host.\n\n"
            "**Pairwise aligner — affine-gap Smith-Waterman, BLOSUM62, gap open 11, gap extend 1 (FOSSILTRACE implementation, not BLAST)**\n\n"
            "- Implementation: pure NumPy, `fossiltrace/align.py`; returns score, coordinates, aligned strings, identity, similarity, gaps and coverages.\n"
            "- Validation: unit tests on identical, gapped, unrelated, empty and ambiguous sequences and score-only mode; comparison with an independent implementation where available.\n\n"
            "**Training-partition profile builder (benchmark only) — `fossiltrace/profile_build.py`**\n\n"
            "- Builds a profile from training sequences only (template local alignment + pseudocount emissions + fixed transitions). It is not HMMER hmmbuild.\n\n"
            f"Application version: {__version__}. PyHMMER status on this host: {pyhmmer_available()}."
        )
    with tabs[5]:
        p = cfg.root / "docs" / "KNOWN_LIMITATIONS.md"
        if p.exists():
            st.markdown(p.read_text(encoding="utf-8")[:20000])
        else:
            st.info("docs/KNOWN_LIMITATIONS.md not found.")
    footer()
