"""Dashboard pages: Benchmark Laboratory, Simulation Laboratory, Report Generator."""
from __future__ import annotations

import time
from pathlib import Path

import pandas as pd
import streamlit as st

from ..config import Config
from ..reporting import generate_report, load_verified_references
from ..utils import read_json
from .common import (
    download_df,
    download_json,
    download_text,
    footer,
    get_benchmark_results,
    get_cfg,
    get_simulation_results,
    get_store,
    load_builtin,
    metric_row,
    mpl_theme,
    page_header,
    show_fig,
)


def page_benchmark_lab() -> None:
    page_header("Benchmark Laboratory", "Held-out biological controls and synthetic degradation: profile-HMM vs pairwise vs integrated framework")
    bench = get_benchmark_results()
    s = bench.get("summary")
    with st.expander("Benchmark design and honest limitations", expanded=False):
        st.markdown(
            "- **Positive controls:** 70 held-out UniProt members of the seven Pfam families (10 per family), excluded from the seed reference proteins used for pairwise alignment.\n"
            "- **Negative controls:** 10 unrelated globin proteins, composition-preserving shuffled positives, reversed positives, synthetic low-complexity sequences and uniform random sequences.\n"
            "- **Thresholds:** per-family 95th percentile of negative-control scores (empirical).\n"
            "- **Metrics:** ROC-AUC, PR-AUC, sensitivity, specificity, precision, recall, F1, false-positive rate, accuracy with 400-resample bootstrap confidence intervals; calibration by leave-one-family-out logistic calibration.\n"
            "- **Leakage note:** Pfam profile HMMs were built from family members, so profile-HMM sensitivity on held-out members is optimistically biased. Pairwise references come only from seed representatives, so pairwise benchmarking is leakage-free with respect to held-out positives.\n"
            "- **Synthetic results are NOT biological validation.**"
        )
    if not s:
        st.info("No benchmark results found. Run the benchmark below (about 1-3 minutes on a laptop) or `python scripts/run_benchmark.py`.")
    else:
        pooled = pd.DataFrame(s.get("biological_metrics", []))
        pooled = pooled[pooled["family"] == "ALL_POOLED"] if not pooled.empty else pooled
        metric_row([("Biological sequences scored", s.get("counts", {}).get("biological_sequences_scored", "NA")), ("Degradation replicates", s.get("counts", {}).get("degradation_replicates", "NA")), ("DNA constructs", s.get("counts", {}).get("dna_constructs", "NA")), ("Calibration Brier score", s.get("calibration", {}).get("brier_score", "NA"))])
        tabs = st.tabs(["Biological controls", "Synthetic protein degradation", "Synthetic DNA / frameshifts", "Calibration & figures"])
        with tabs[0]:
            if not pooled.empty:
                cols = ["method", "roc_auc", "roc_auc_ci_low", "roc_auc_ci_high", "pr_auc", "pr_auc_ci_low", "pr_auc_ci_high", "sensitivity", "specificity", "precision", "recall", "f1", "false_positive_rate", "accuracy", "tp", "fp", "tn", "fn"]
                cols = [c for c in cols if c in pooled.columns]
                st.dataframe(pooled[cols].round(4), use_container_width=True, hide_index=True)
            per = bench.get("metrics", pd.DataFrame())
            per = per[per["family"] != "ALL_POOLED"] if not per.empty else per
            if not per.empty:
                st.markdown("**Per-family metrics**")
                st.dataframe(per[[c for c in ["family", "method", "roc_auc", "pr_auc", "sensitivity", "specificity", "precision", "f1", "false_positive_rate"] if c in per.columns]].round(4), use_container_width=True, hide_index=True, height=320)
                download_df(per, "Download per-family metrics CSV", "benchmark_metrics.csv", "dl_bench_metrics")
            sc = bench.get("scores", pd.DataFrame())
            if not sc.empty:
                st.markdown("**Score distributions by control set and family**")
                summary = sc.groupby(["family", "control_set"]).agg(n=("integrated_score", "size"), mean_hmm_bits=("hmm_bits", "mean"), mean_pairwise_score=("pairwise_score", "mean"), mean_integrated=("integrated_score", "mean")).reset_index()
                st.dataframe(summary.round(2), use_container_width=True, hide_index=True)
                download_df(sc, "Download all scored control sequences CSV", "benchmark_scores.csv", "dl_bench_scores")
        with tabs[1]:
            deg = bench.get("degradation", pd.DataFrame())
            if deg.empty:
                st.info("No synthetic protein degradation table.")
            else:
                fams = sorted(deg["family"].unique().tolist())
                c1, c2 = st.columns(2)
                fam = c1.selectbox("Family", ["All"] + fams, key="bl_deg_fam")
                cond = c2.selectbox("Degradation", ["All"] + sorted(deg["degradation"].unique().tolist()), key="bl_deg_cond")
                sub = deg.copy()
                if fam != "All":
                    sub = sub[sub["family"] == fam]
                if cond != "All":
                    sub = sub[sub["degradation"] == cond]
                if fam == "All" or cond == "All":
                    sub = sub.groupby(["degradation", "parameter"]).agg(n=("n", "sum"), hmm_sensitivity=("hmm_sensitivity", "mean"), pairwise_sensitivity=("pairwise_sensitivity", "mean"), integrated_sensitivity=("integrated_sensitivity", "mean"), mean_hmm_bits=("mean_hmm_bits", "mean"), mean_pairwise_score=("mean_pairwise_score", "mean")).reset_index()
                st.dataframe(sub.round(4), use_container_width=True, hide_index=True, height=320)
                download_df(deg, "Download degradation summary CSV", "benchmark_degradation_summary.csv", "dl_bench_deg")
                st.caption("Detection thresholds are per family: 95th percentile of negative-control scores. Substitutions, indels, truncation and fragmentation are synthetic; results describe algorithmic sensitivity only.")
        with tabs[2]:
            dna = bench.get("dna", pd.DataFrame())
            if dna.empty:
                st.info("No synthetic DNA table.")
            else:
                piv = dna.groupby("condition").agg(n=("n", "sum"), hmm_sensitivity=("hmm_sensitivity", "mean"), pairwise_sensitivity=("pairwise_sensitivity", "mean"), integrated_sensitivity=("integrated_sensitivity", "mean"), mean_fragments=("mean_fragments", "mean")).reset_index()
                st.dataframe(piv.round(4), use_container_width=True, hide_index=True)
                st.dataframe(dna.round(4), use_container_width=True, hide_index=True, height=280)
                download_df(dna, "Download DNA-level summary CSV", "benchmark_dna_summary.csv", "dl_bench_dna")
                st.caption("DNA constructs are synthetic encodings of held-out proteins. Conditions include substitutions, frameshift-causing indels, premature stop codons, truncation and fragmentation. Detection is declared when any stop-delimited fragment from six-frame translation passes the negative-control threshold.")
        with tabs[3]:
            calib = s.get("calibration", {})
            st.write(f"**Method:** {calib.get('method', 'n/a')} | **Brier score:** {calib.get('brier_score', 'n/a')} | n = {calib.get('n', 'n/a')}")
            cdf = bench.get("calibration", pd.DataFrame())
            if not cdf.empty:
                st.dataframe(cdf.round(4), use_container_width=True, hide_index=True)
            figs = sorted((bench.get("figures") or Path(".")).glob("*.png")) if isinstance(bench.get("figures"), Path) else []
            for fp in figs:
                st.image(str(fp), caption=fp.name)
                st.download_button(f"Download {fp.name}", fp.read_bytes(), file_name=fp.name, mime="image/png", key=f"dl_bench_fig_{fp.stem}")
        for lim in s.get("limitations", []):
            st.caption("• " + lim)
    st.markdown("---")
    st.markdown("### Run benchmark live")
    st.caption("Runs the complete benchmark in a new experiment directory (`experiments/benchmark/<id>`). It does not overwrite stored results. Takes about 1–3 minutes on a laptop.")
    if st.button("Run independent benchmark now", key="bl_run"):
        from ..benchmark import run_benchmark

        bar = st.progress(0.0, text="Starting benchmark…")

        def _prog(frac: float, msg: str) -> None:
            bar.progress(min(1.0, max(0.0, frac)), text=msg)

        t0 = time.time()
        try:
            res = run_benchmark(Config(), mirror=False, progress=_prog)
            st.success(f"Benchmark completed in {time.time() - t0:.0f} s. New experiment: {res['experiment_id']}.")
            st.json(res["summary"].get("pooled_metrics", {}))
        except Exception as exc:  # noqa: BLE001
            st.error(f"Benchmark failed: {type(exc).__name__}: {exc}")
    footer()


def page_simulation_lab() -> None:
    page_header("Simulation Laboratory", "Synthetic degradation experiments (algorithmic behaviour only — not biological validation)")
    sim = get_simulation_results()
    s = sim.get("summary")
    if s:
        st.caption(f"Latest bundled simulation: experiment `{s.get('experiment_id')}` | family {s.get('family')} | {s.get('n_replicates')} replicates | thresholds: HMM {s.get('thresholds', {}).get('hmm', 0):.1f} bits, pairwise {s.get('thresholds', {}).get('pairwise', 0):.1f} | created {s.get('created_utc')}")
        st.dataframe(sim.get("summary_table", pd.DataFrame()).round(4), use_container_width=True, hide_index=True, height=320)
        figs = sorted((sim.get("figures") or Path(".")).glob("*.png")) if isinstance(sim.get("figures"), Path) else []
        for fp in figs:
            st.image(str(fp), caption=fp.name)
            st.download_button(f"Download {fp.name}", fp.read_bytes(), file_name=fp.name, mime="image/png", key=f"dl_sim_fig_{fp.stem}")
        download_df(sim.get("results", pd.DataFrame()), "Download all simulation replicates CSV", "simulation_results.csv", "dl_sim_all")
    else:
        st.info("No bundled simulation results yet. Configure and run a simulation below.")
    st.markdown("### Configure a synthetic degradation experiment")
    with st.form("sim_form"):
        c1, c2, c3 = st.columns(3)
        fam = c1.selectbox("Protein family (held-out positives)", ["RVT_1", "RVT_2", "RNase_H", "rve", "zf-Integrase", "RVP", "Gag_p24"], key="sim_fam")
        n_seq = c2.slider("Positive sequences used", 2, 8, 4, key="sim_n")
        seeds_txt = c3.text_input("Random seeds (comma separated)", "11, 29, 47", key="sim_seeds")
        c4, c5, c6 = st.columns(3)
        rates_txt = c4.text_input("Protein substitution rates (comma separated)", "0.0, 0.2, 0.4, 0.6", key="sim_rates")
        fs_txt = c5.text_input("Frameshift-causing indels per DNA construct", "0, 2, 6", key="sim_fs")
        stop_rate = c6.number_input("Premature stop rate per codon (DNA)", min_value=0.0, max_value=0.2, value=0.02, step=0.01, key="sim_stop")
        c7, c8 = st.columns(2)
        min_aa = c7.slider("Minimum fragment length (aa)", 20, 80, 30, 5, key="sim_minaa")
        seed_master = c8.number_input("Master random seed", min_value=1, max_value=100_000_000, value=20261224, step=1, key="sim_seed")
        submitted = st.form_submit_button("Run synthetic simulation")
    if submitted:
        from ..simulation import run_simulation_experiment

        def _parse_floats(txt: str) -> list[float]:
            out = []
            for tok in txt.replace(";", ",").split(","):
                tok = tok.strip()
                if tok:
                    try:
                        out.append(float(tok))
                    except ValueError:
                        pass
            return out

        opts = {
            "family": fam,
            "n_sequences": int(n_seq),
            "seeds": [int(x) for x in _parse_floats(seeds_txt) if x == int(x)] or [11],
            "substitution_rates": _parse_floats(rates_txt) or [0.0, 0.2, 0.4],
            "frameshift_counts": [int(x) for x in _parse_floats(fs_txt)] or [0, 2],
            "stop_rate": float(stop_rate),
            "min_fragment_aa": int(min_aa),
            "random_seed": int(seed_master),
        }
        bar = st.progress(0.0, text="Starting simulation…")

        def _prog(frac: float, msg: str) -> None:
            bar.progress(min(1.0, max(0.0, frac)), text=msg)

        try:
            res = run_simulation_experiment(Config(), options=opts, mirror=False, progress=_prog)
            st.success(f"Simulation completed. New experiment: {res['experiment_id']}.")
            st.dataframe(res["summary_table"].round(4), use_container_width=True, hide_index=True)
            fig = Path(res["outputs_dir"]) / "figures" / "simulation_detection.png"
            if fig.exists():
                st.image(str(fig))
            st.download_button("Download simulation summary CSV", res["summary_table"].to_csv(index=False).encode("utf-8"), file_name="simulation_summary.csv", mime="text/csv", key="dl_sim_new")
        except Exception as exc:  # noqa: BLE001
            st.error(f"Simulation failed: {type(exc).__name__}: {exc}")
    st.markdown("### What the simulation shows")
    st.markdown(
        "- **Protein-level degradation:** synthetic substitutions, indels, truncation and fragmentation applied to held-out family members; detection is scored by profile-HMM, pairwise alignment and the integrated score against thresholds from negative controls.\n"
        "- **DNA-level degradation:** proteins are reverse-translated with random codons, then mutated with substitutions, frameshift-causing indels and premature stop codons, or truncated/fragmented. The six-frame engine keeps all stop-delimited fragments, and detection is declared if any fragment passes the threshold. This tests RQ4 directly.\n"
        "- **Synthetic only:** these results describe how the algorithm behaves under controlled degradation; they are never presented as biological validation."
    )
    footer()


def page_report_generator() -> None:
    page_header("Report Generator", "Scientific report (Markdown + PDF) and exports from actual analysis outputs")
    cfg = get_cfg()
    refs = load_verified_references(cfg)
    b = load_builtin()
    tabs = st.tabs(["Built-in scientific report", "Experiment report", "All output files"])
    with tabs[0]:
        if b.get("missing"):
            st.warning("Built-in results not found. Run `python scripts/run_builtin.py` first.")
        else:
            st.markdown(f"Report source: built-in experiment `{(b.get('summary') or {}).get('experiment_id', 'n/a')}` with {len(refs)} Crossref-verified references. The report is generated from saved outputs; every number comes from the executed analysis.")
            if st.button("Generate / refresh built-in scientific report", key="rg_builtin_btn"):
                with st.spinner("Rendering Markdown and PDF report…"):
                    fig_paths = sorted((cfg.results_dir / "figures").glob("*.png")) if (cfg.results_dir / "figures").exists() else []
                    out = generate_report(b, cfg.reports_dir / "builtin", references=refs, title="FOSSILTRACE Scientific Report — Built-in Biological Investigation", figure_paths=fig_paths)
                st.session_state["builtin_report"] = out
                st.success("Report generated.")
            out = st.session_state.get("builtin_report") or {"markdown": str(cfg.reports_dir / "builtin" / "FOSSILTRACE_scientific_report.md"), "pdf": str(cfg.reports_dir / "builtin" / "FOSSILTRACE_scientific_report.pdf")}
            md_path = Path(out.get("markdown", ""))
            pdf_path = Path(out.get("pdf", ""))
            if md_path.exists():
                md = md_path.read_text(encoding="utf-8")
                c1, c2, c3 = st.columns(3)
                c1.download_button("Download report Markdown", md.encode("utf-8"), file_name="FOSSILTRACE_scientific_report.md", mime="text/markdown", key="dl_rg_md")
                if pdf_path.exists():
                    c2.download_button("Download report PDF", pdf_path.read_bytes(), file_name="FOSSILTRACE_scientific_report.pdf", mime="application/pdf", key="dl_rg_pdf")
                c3.caption(f"PDF: {pdf_path.stat().st_size / 1024:.0f} KB" if pdf_path.exists() else "PDF not generated")
                with st.expander("Preview report (Markdown)", expanded=False):
                    st.markdown(md[:20000])
                st.caption(f"Files: `{md_path.parent}`")
            else:
                st.info("No report has been generated yet. Click the button above.")
    with tabs[1]:
        store = get_store()
        exps = [e for e in store.list_experiments() if e["category"] in ("user", "builtin", "benchmark", "simulation")]
        if not exps:
            st.info("No experiments available.")
        else:
            labels = [f"{e['category']} | {e['experiment_id']} | {e['status']} | {e['description'][:60]}" for e in exps]
            sel = st.selectbox("Select experiment", range(len(exps)), format_func=lambda i: labels[i], key="rg_exp")
            e = exps[sel]
            if st.button("Generate experiment report (Markdown + PDF)", key="rg_exp_btn"):
                from ..pipeline import load_results

                out_dir = Path(e["path"]) / "outputs"
                with st.spinner("Generating experiment report…"):
                    if e["category"] == "user":
                        res = load_results(out_dir)
                        rep_dir = Path(e["path"]) / "outputs" / "report"
                        fig_paths = []
                    elif e["category"] == "builtin":
                        res = load_results(out_dir)
                        rep_dir = Path(e["path"]) / "outputs" / "report"
                        fig_paths = sorted((out_dir / "figures").glob("*.png"))
                    else:
                        # benchmark/simulation: wrap summary into a simple report
                        man = e.get("manifest", {})
                        summary = read_json(out_dir / "summary.json", {}) or read_json(out_dir / "benchmark_summary.json", {}) or {}
                        res = {"summary": {"experiment_id": e["experiment_id"], "mode": e["category"], "counts": {}, "warnings": man.get("warnings", [])}, "manifest": man, "candidates": pd.DataFrame(), "elements": pd.DataFrame(), "qc": {}, "evolution": None, "phylogeny": None}
                        rep_dir = out_dir / "report"
                        fig_paths = sorted((out_dir / "figures").glob("*.png"))
                    out = generate_report(res, rep_dir, references=refs, title=f"FOSSILTRACE — {e['category'].upper()} experiment {e['experiment_id']}", figure_paths=fig_paths)
                st.success(f"Report written to {rep_dir}")
                md_path, pdf_path = Path(out["markdown"]), Path(out["pdf"])
                if md_path.exists():
                    st.download_button("Download Markdown", md_path.read_bytes(), file_name=md_path.name, mime="text/markdown", key="dl_rg_exp_md")
                if pdf_path.exists():
                    st.download_button("Download PDF", pdf_path.read_bytes(), file_name=pdf_path.name, mime="application/pdf", key="dl_rg_exp_pdf")
                st.caption("For benchmark/simulation experiments, detailed metrics are in the experiment's CSV tables under outputs/.")
    with tabs[2]:
        files = []
        if cfg.results_dir.exists():
            for p in sorted(cfg.results_dir.rglob("*")):
                if p.is_file():
                    files.append({"file": str(p.relative_to(cfg.results_dir)).replace("\\", "/"), "bytes": p.stat().st_size})
        if files:
            st.dataframe(pd.DataFrame(files), use_container_width=True, hide_index=True, height=260)
        picks = ["candidates.csv", "candidates.fasta", "pairwise_hits.csv", "hmm_hits.csv", "fragments.csv", "fragments.fasta", "elements.csv", "evolution.json", "phylogeny.json", "qc.json", "summary.json", "manifest.json", "FOSSILTRACE_scientific_report.pdf"]
        for name in picks:
            p = cfg.results_dir / name
            if p.exists():
                mime = "application/pdf" if name.endswith(".pdf") else ("application/json" if name.endswith(".json") else ("text/x-fasta" if name.endswith(".fasta") else "text/csv"))
                st.download_button(f"Download {name} ({p.stat().st_size / 1024:.0f} KB)", p.read_bytes(), file_name=f"builtin_{name}", mime=mime, key=f"dl_all_{name}")
    footer()
