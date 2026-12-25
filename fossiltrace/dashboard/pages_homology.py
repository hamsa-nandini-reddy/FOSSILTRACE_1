"""Dashboard pages: Homology Search, Statistical Significance, Candidate Discovery."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import streamlit as st

from ..candidates import CATEGORIES
from ..hmm import score_profile
from ..homology import pairwise_search, profile_scan
from ..statistics import empirical_p
from ..utils import clean_sequence
from .common import (
    CATEGORY_COLORS,
    alignment_text,
    download_df,
    download_json,
    download_text,
    footer,
    get_cfg,
    get_library,
    load_builtin,
    metric_row,
    mpl_theme,
    page_header,
    show_alignment_pair,
    show_fig,
)


def _missing_builtin() -> bool:
    b = load_builtin()
    if b.get("missing"):
        st.warning("Built-in results not found. Run `python scripts/run_builtin.py` first.")
        return True
    return False


def page_homology_search() -> None:
    page_header("Homology Search", "Pairwise Smith-Waterman and profile-HMM results for candidates; search your own protein sequence")
    b = load_builtin()
    tabs = st.tabs(["Candidate alignments (built-in)", "Search a protein sequence", "Pairwise screen table"])
    with tabs[0]:
        if b.get("missing"):
            st.warning("Built-in results not found.")
        else:
            alns = b.get("alignments", {}) or {}
            cands: pd.DataFrame = b.get("candidates", pd.DataFrame())
            if not alns:
                st.info("No stored alignments.")
            else:
                ids = list(alns.keys())
                qid = st.selectbox("Select a calibrated candidate fragment", ids, key="hs_cand")
                entry = alns[qid]
                row = cands[cands["query_id"] == qid].iloc[0] if (not cands.empty and (cands["query_id"] == qid).any()) else None
                if row is not None:
                    st.markdown(f"**{qid}** — {row.get('category_label', '')} | length {int(row.get('length_aa', 0))} aa | genomic {row.get('chrom')}:{int(row.get('genomic_start', 0)):,}-{int(row.get('genomic_end', 0)):,} ({row.get('strand')}) | profile {row.get('hmm_profile')} = {row.get('hmm_score_bits')} bits")
                hmm = entry.get("hmm") or {}
                pair = entry.get("pairwise") or {}
                c1, c2 = st.columns(2)
                with c1:
                    st.markdown("#### Profile-HMM alignment (ftpv Viterbi)")
                    if hmm:
                        st.caption(f"{hmm.get('profile_key')} ({hmm.get('profile_accession')}) | score {hmm.get('score_bits')} bits | profile positions {hmm.get('hmm_start')}–{hmm.get('hmm_end')} | query vs profile consensus")
                        show_alignment_pair(hmm.get("q_aligned", ""), hmm.get("t_aligned", ""), "query", f"profile consensus ({hmm.get('profile_key')})")
                    else:
                        st.info("No profile alignment.")
                with c2:
                    st.markdown("#### Pairwise alignment (Smith-Waterman, BLOSUM62, gap 11/1)")
                    if pair:
                        st.caption(f"reference {pair.get('ref_id')} ({pair.get('family')}) | score {pair.get('score')} | identity {pair.get('pct_identity')}% | query {pair.get('q_start')}–{pair.get('q_end')}, ref {pair.get('r_start')}–{pair.get('r_end')}")
                        show_alignment_pair(pair.get("q_aligned", ""), pair.get("r_aligned", ""), "query", pair.get("ref_id", "reference"))
                    else:
                        st.info("No pairwise alignment.")
                st.caption("Scores from the two methods are on different scales and are never compared directly. Each has its own empirical null distribution.")
                download_json(entry, "Download alignment record JSON", f"{qid}_alignment.json", "dl_hs_aln")
    with tabs[1]:
        st.caption("Enter a protein sequence (single-letter alphabet). It is scored against the built-in profiles and reference protein library with the same engines used by the pipeline. Nothing is sent to a third party.")
        subj = st.text_area("Protein sequence", height=110, key="hs_seq", placeholder="MGTFDLWTDYLGLAHLVRAL...")
        _lib = get_library()
        _fams = _lib.summary().get("families", {})
        _fam_names = list(_fams.keys()) if isinstance(_fams, dict) else list(_fams or [])
        fam_labels = ["All families"] + _fam_names
        fam = st.selectbox("Reference subset", list(fam_labels), key="hs_fam")
        if st.button("Run homology search", key="hs_run"):
            seq = clean_sequence(subj).replace("*", "")
            bad = sorted(set(seq) - set("ACDEFGHIKLMNPQRSTVWYXBZ"))
            if len(seq) < 20:
                st.error("Enter a protein sequence of at least 20 residues.")
            elif bad:
                st.error(f"Invalid protein characters: {''.join(bad[:15])}")
            else:
                lib = get_library()
                models = lib.models if fam == "All families" else {k: v for k, v in lib.models.items() if v.family == fam}
                refs = lib.proteins if fam == "All families" else [p for p in lib.proteins if p.family == fam]
                with st.spinner("Running profile-HMM and pairwise search…"):
                    hmm = profile_scan(models, seq, "user_query", traceback=True, build_strings=True)
                    pair = pairwise_search(seq, "user_query", refs, top_n=8, traceback=True)
                    model = models.get(hmm.get("profile_key", ""))
                    seed = 12345
                    null = []
                    if model is not None:
                        from ..statistics import null_distribution

                        null = null_distribution(seq, lambda s, m=model: score_profile(m, s, traceback=False)["score_bits"], 49, seed)
                    ep = empirical_p(float(hmm.get("score_bits", 0.0)), null) if null else {"p_value": 1.0}
                metric_row([("Length (aa)", len(seq)), ("Best profile", hmm.get("profile_key", "NA")), ("Profile bits", f"{hmm.get('score_bits', 0):.1f}"), ("Profile coverage", f"{hmm.get('hmm_coverage', 0):.2f}"), ("Empirical p (49 shuffles)", f"{ep.get('p_value', 1.0):.3g}"), ("Best pairwise score", pair.get("score", 0))])
                st.markdown(f"**Profile-HMM:** {hmm.get('profile_key')} ({hmm.get('profile_accession')}) — query positions {hmm.get('seq_start')}–{hmm.get('seq_end')}, profile {hmm.get('hmm_start')}–{hmm.get('hmm_end')}, {100 * hmm.get('hmm_coverage', 0):.0f}% of profile positions matched.")
                if hmm.get("q_aligned"):
                    show_alignment_pair(hmm.get("q_aligned", ""), hmm.get("t_aligned", ""), "query", f"profile consensus ({hmm.get('profile_key')})")
                st.markdown(f"**Pairwise:** {pair.get('ref_id')} ({pair.get('family')}) — score {pair.get('score')}, identity {pair.get('pct_identity', 0):.1f}%, query coverage {100 * pair.get('query_coverage', 0):.0f}%, reference coverage {100 * pair.get('ref_coverage', 0):.0f}%, algorithm `{pair.get('algorithm')}`.")
                if pair.get("aligned_query"):
                    show_alignment_pair(pair.get("aligned_query", ""), pair.get("aligned_ref", ""), "query", pair.get("ref_id", "reference"))
                if hmm.get("all_scores"):
                    plt = mpl_theme()
                    fig, ax = plt.subplots(figsize=(8.5, 2.6))
                    ks = list(hmm["all_scores"].keys())
                    vals = [hmm["all_scores"][k] for k in ks]
                    ax.bar(ks, vals, color=["#f4a261" if k == hmm.get("profile_key") else "#4cc9f0" for k in ks])
                    ax.set_ylabel("ftpv score (bits)")
                    ax.set_title("Profile-HMM scores against all built-in profiles")
                    show_fig(fig, "user_query_profiles", 8.5, 2.8)
                download_json({"sequence_length": len(seq), "hmm": hmm, "pairwise": pair, "empirical_p": ep}, "Download search JSON", "homology_search.json", "dl_hs_user")
    with tabs[2]:
        if b.get("missing"):
            st.warning("Built-in results not found.")
        else:
            pw: pd.DataFrame = b.get("pairwise_hits", pd.DataFrame())
            if pw.empty:
                st.info("No pairwise hits stored.")
            else:
                fcol = st.selectbox("Filter by family", ["All"] + sorted(pw["family"].dropna().unique().tolist()), key="hs_pw_fam")
                view = pw if fcol == "All" else pw[pw["family"] == fcol]
                cols = [c for c in ["query_id", "species", "role", "length_aa", "ref_id", "family", "score", "pct_identity", "pct_similarity", "alignment_length", "query_coverage", "ref_coverage", "q_start", "q_end", "r_start", "r_end", "algorithm", "software_version"] if c in view.columns]
                st.dataframe(view[cols].sort_values("score", ascending=False), use_container_width=True, hide_index=True, height=360)
                download_df(view[cols], "Download pairwise hits CSV", "pairwise_hits.csv", "dl_hs_pw")
    footer()


def page_statistical_significance() -> None:
    page_header("Statistical Significance", "Composition-preserving empirical null distributions, p-values, Benjamini-Hochberg FDR and threshold robustness")
    if _missing_builtin():
        return
    b = load_builtin()
    cands: pd.DataFrame = b.get("candidates", pd.DataFrame())
    nulls = b.get("nulls", {}) or {}
    summary = b.get("summary", {}) or {}
    if cands.empty:
        st.info("No calibrated candidates available.")
        return
    s = summary
    params = s.get("params", {})
    metric_row(
        [
            ("Calibrated candidates", len(cands)),
            ("HMM replicates (stage 1 → max)", f"{params.get('calibration_replicates_stage1', params.get('calibration_replicates', 'NA'))} → {params.get('adaptive_hmm_replicates_max', 'NA')}"),
            ("Pairwise replicates (stage 1 → max)", f"{params.get('pairwise_replicates_stage1', params.get('pairwise_replicates', 'NA'))} → {params.get('adaptive_pairwise_replicates_max', 'NA')}"),
            ("FDR threshold (declared family)", params.get("fdr_threshold", "NA")),
            ("Master seed", params.get("random_seed", "NA")),
            ("HMM q ≤ 0.05", int((cands["hmm_q"] <= 0.05).sum()) if "hmm_q" in cands.columns else "NA"),
        ]
    )
    st.markdown(
        "**Empirical p-value estimator (v1.1.0):** p = (1 + #{null ≥ observed}) / (1 + n_replicates); never zero. The null model is a composition-preserving monomer shuffle of the query fragment. "
        "The smallest attainable p-value at n replicates is 1/(n+1) and is recorded per candidate (`hmm_resolution`, `pairwise_resolution`). No extrapolated tail probability replaces the empirical p-value; an optional Gumbel diagnostic is reported separately only when its fit passes diagnostics and is never used for classification. "
        "Promising candidates at the stage-1 resolution floor get adaptive replicate extension with independent seeds. Benjamini-Hochberg FDR is applied across the declared testing family (calibrated candidates), separately for each method, conditional on the prescreen selection."
    )
    tabs = st.tabs(["Null distributions", "p-value and FDR table", "Threshold robustness", "Null-model diagnostics"])
    with tabs[0]:
        ids = [q for q in cands["query_id"].tolist() if q in nulls]
        if not ids:
            st.info("No stored null distributions.")
        else:
            qid = st.selectbox("Select candidate", ids, key="sig_cand")
            row = cands[cands["query_id"] == qid].iloc[0]
            st.markdown(f"**{qid}** — profile {row['hmm_profile']} ({row['hmm_score_bits']:.1f} bits, p = {row['hmm_p']:.3g} [{row.get('hmm_p_method', '')}], q = {row['hmm_q']:.3g}) | pairwise {row['pair_ref']} (score {int(row['pairwise_score'])}, p = {row['pairwise_p']:.3g} [{row.get('pairwise_p_method', '')}], q = {row['pairwise_q']:.3g})")
            plt = mpl_theme()
            nr = nulls[qid]
            fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.2))
            for ax, key, obs, col, lab in [
                (axes[0], "hmm", float(row["hmm_score_bits"]), "#4cc9f0", "Profile-HMM score (bits)"),
                (axes[1], "pairwise", float(row["pairwise_score"]), "#f4a261", "Pairwise alignment score"),
            ]:
                arr = np.array(nr.get(key, []), dtype=float)
                if arr.size:
                    ax.hist(arr, bins=min(30, max(8, arr.size // 4)), color=col, alpha=0.75, edgecolor="#0b1118")
                    ax.axvline(obs, color="#ef6f6c", lw=1.8, label=f"observed = {obs:.1f}")
                ax.set_xlabel(lab)
                ax.set_ylabel("Shuffle replicates")
                ax.set_title(f"{key.upper()}: composition-preserving null (n={arr.size})")
                ax.legend()
            show_fig(fig, "null_distributions", 10.5, 3.4)
            emp = empirical_p(float(row["hmm_score_bits"]), nr.get("hmm", []))
            st.caption(f"Null summary (profile-HMM): mean {emp['null_mean']:.2f}, sd {emp['null_sd']:.2f}, max {emp['null_max']:.2f}, z = {emp['z_score']:.1f}, p_empirical = {emp.get('p_empirical', 0):.4g}, resolution = {emp.get('resolution')}, method = {emp.get('p_method')}. Optional tail diagnostic: {row.get('hmm_tail_status', 'NA')} (never used for classification).")
    with tabs[1]:
        cols = [c for c in ["query_id", "role", "hmm_profile", "hmm_score_bits", "hmm_p", "hmm_resolution", "hmm_replicates", "hmm_at_resolution_floor", "hmm_q", "pair_ref", "pairwise_score", "pairwise_p", "pairwise_resolution", "pairwise_replicates", "pairwise_q", "inconclusive_resolution", "category_label"] if c in cands.columns]
        view = cands[cols].copy()
        view.insert(0, "rank", range(1, len(view) + 1))
        st.dataframe(view, use_container_width=True, hide_index=True, height=360)
        download_df(view, "Download p-value table CSV", "statistical_significance.csv", "dl_sig_csv")
        plt = mpl_theme()
        fig, ax = plt.subplots(figsize=(6.5, 3.4))
        pv = cands["hmm_p"].clip(lower=1e-12).to_numpy()
        order = np.argsort(pv)
        ranks = np.arange(1, len(pv) + 1)
        ax.loglog(ranks, pv[order], "o", ms=4, color="#4cc9f0", label="HMM p-values (sorted)")
        ax.loglog(ranks, np.minimum(1.0, 0.05 * ranks / len(pv)), "--", color="#ef6f6c", lw=1.2, label="BH line at FDR 0.05")
        ax.set_xlabel("Rank")
        ax.set_ylabel("p-value")
        ax.set_title("Benjamini-Hochberg FDR diagnostic (profile-HMM)")
        ax.legend()
        show_fig(fig, "bh_diagnostic", 6.8, 3.6)
    with tabs[2]:
        rows = []
        for thr in [0.01, 0.02, 0.05, 0.1, 0.15, 0.2]:
            rows.append({"FDR threshold": thr, "HMM significant": int((cands["hmm_q"] <= thr).sum()), "Pairwise significant": int((cands["pairwise_q"] <= thr).sum()), "Both significant": int(((cands["hmm_q"] <= thr) & (cands["pairwise_q"] <= thr)).sum()), "Focal both significant": int(((cands["hmm_q"] <= thr) & (cands["pairwise_q"] <= thr) & (cands["role"] == "focal")).sum()) if "role" in cands.columns else 0})
        rob = pd.DataFrame(rows)
        st.dataframe(rob, use_container_width=True, hide_index=True)
        st.caption("Threshold robustness: number of calibrated candidates that remain significant as the FDR cut-off changes. The category thresholds used by the pipeline (FDR 0.05, query/profile coverage ≥ 0.20) are recorded in the manifest.")
        plt = mpl_theme()
        fig, ax = plt.subplots(figsize=(7.0, 3.2))
        ax.plot(rob["FDR threshold"], rob["HMM significant"], marker="o", label="Profile-HMM", color="#4cc9f0")
        ax.plot(rob["FDR threshold"], rob["Pairwise significant"], marker="o", label="Pairwise", color="#f4a261")
        ax.plot(rob["FDR threshold"], rob["Both significant"], marker="o", label="Both (category ≥ 3 core)", color="#7fd1c1")
        ax.set_xlabel("FDR threshold")
        ax.set_ylabel("Significant candidates")
        ax.set_title("Threshold robustness")
        ax.legend()
        show_fig(fig, "threshold_robustness", 7.2, 3.4)
    with tabs[3]:
        cols = [c for c in ["query_id", "hmm_replicates", "hmm_resolution", "hmm_null_mean", "hmm_null_sd", "hmm_z", "hmm_tail_status", "hmm_tail_p_optional", "pairwise_replicates", "pairwise_resolution", "pairwise_null_mean", "pairwise_null_sd", "pairwise_z", "pairwise_tail_status", "adaptive_extended", "low_complexity_fraction", "entropy_bits"] if c in cands.columns]
        st.dataframe(cands[cols], use_container_width=True, hide_index=True, height=320)
        st.caption("Null diagnostics: the mean, standard deviation, z-score and replicate count of each candidate's own composition-preserving null distribution. Low-complexity fraction and Shannon entropy of the query are reported alongside the evidence table.")
    with st.expander("Sensitivity analyses: threshold and replicate choices"):
        st.markdown(
            "- **Replicates.** The smallest attainable empirical p-value is 1/(n+1): stage 1 uses 99 profile-HMM and 49 pairwise replicates, and promising candidates at the resolution floor are extended up to 499 profile-HMM and 99 pairwise replicates (resolution 0.002 and 0.01). Resolution is never promised beyond the reached replicate count, and resolution-limited candidates are labelled inconclusive.\n"
            "- **Extreme-value diagnostic.** An optional Gumbel fit is reported separately only when n ≥ 500, the KS goodness-of-fit test passes and the observation is close to the fitted support; it never changes q-values or categories.\n"
            "- **Composition constraints.** Shuffles preserve the exact amino-acid composition of the query, so biased fragments are compared with equally biased controls.\n"
            "- **Coverage thresholds.** Category 3 requires ≥ 20% query coverage for pairwise evidence and ≥ 20% profile coverage for profile-HMM evidence; the `domain_intact` flag uses ≥ 50% profile coverage.\n"
            "- **Labelled candidates.** Category assignment is rule-based (see `fossiltrace/candidates.py`); a numerical score alone never produces a validated call."
        )
    footer()


def page_candidate_discovery() -> None:
    page_header("Candidate Discovery", "Transparent evidence-based candidates from the executed analysis")
    if _missing_builtin():
        return
    b = load_builtin()
    cands: pd.DataFrame = b.get("candidates", pd.DataFrame()).copy()
    elements: pd.DataFrame = b.get("elements", pd.DataFrame())
    if cands.empty:
        st.info("No candidates available.")
        return
    metric_row([("Calibrated candidates", len(cands)), ("Focal candidates", int((cands["role"] == "focal").sum()) if "role" in cands.columns else len(cands)), ("Category ≥ 3", int((cands["category"] >= 3).sum())), ("Category 4", int((cands["category"] == 4).sum())), ("Category 5", int((cands["category"] == 5).sum()))])
    with st.expander("Category definitions (rule-based, see fossiltrace/candidates.py)", expanded=False):
        st.markdown(
            "1. **Uninformative similarity** — no significant evidence above thresholds.\n"
            "2. **Exploratory candidate** — suggestive signal only (not FDR-significant, or coverage below threshold, or composition-biased).\n"
            "3. **Statistically supported candidate** — FDR-significant pairwise AND profile-HMM evidence with coverage ≥ 0.20.\n"
            "4. **Independently supported candidate** — category 3 plus annotated ERV genomic context AND cross-species support in a gene-anchored orthologous window.\n"
            "5. **Biologically validated candidate** — category 4 plus a curated external protein match (≥ 80% identity, ≥ 70% reference coverage, alignment ≥ 80 aa) AND intact domain architecture (profile coverage ≥ 0.50). Category 5 still requires literature review."
        )
    with st.form("cd_filter_form"):
        c1, c2, c3, c4 = st.columns(4)
        role_opt = ["All"] + sorted(cands["role"].dropna().unique().tolist()) if "role" in cands.columns else ["All"]
        role = c1.selectbox("Role", role_opt, key="cd_role")
        cats = c2.multiselect("Categories", list(CATEGORIES.values()), default=list(CATEGORIES.values()), key="cd_cats")
        profs = c3.multiselect("Profile-HMM family", sorted(cands["hmm_profile"].dropna().unique().tolist()), default=sorted(cands["hmm_profile"].dropna().unique().tolist()), key="cd_prof")
        min_bits = c4.slider("Minimum profile-HMM bits", 0.0, float(max(10.0, cands["hmm_score_bits"].max())), 0.0, key="cd_bits")
        c5, c6, c7 = st.columns(3)
        min_pair = c5.slider("Minimum pairwise score", 0, int(cands["pairwise_score"].max()) if len(cands) else 100, 0, key="cd_pair")
        erv_only = c6.checkbox("ERV-annotated context only", value=False, key="cd_erv")
        xs_only = c7.checkbox("Cross-species support only", value=False, key="cd_xs")
        submitted = st.form_submit_button("Apply filters")
    view = cands.copy()
    if role != "All":
        view = view[view["role"] == role]
    if cats:
        view = view[view["category_label"].isin(cats)]
    if profs:
        view = view[view["hmm_profile"].isin(profs)]
    view = view[(view["hmm_score_bits"] >= min_bits) & (view["pairwise_score"] >= min_pair)]
    if erv_only:
        view = view[view["in_erv_context"].astype(bool)]
    if xs_only:
        view = view[view["cross_species_support"].astype(bool)]
    st.markdown(f"**{len(view)} candidates match the current filters.**")
    cols = [c for c in ["query_id", "role", "species", "element_id", "length_aa", "hmm_profile", "hmm_score_bits", "hmm_coverage", "hmm_q", "pair_ref", "pairwise_score", "pairwise_pct_identity", "pairwise_query_coverage", "pairwise_q", "low_complexity_fraction", "in_erv_context", "cross_species_support", "frame_intact", "category", "category_label", "category_reason"] if c in view.columns]
    st.dataframe(view[cols], use_container_width=True, hide_index=True, height=380)
    download_df(view, "Download filtered candidates CSV", "candidates_filtered.csv", "dl_cd_csv")
    if len(view) > 1:
        plt = mpl_theme()
        fig, ax = plt.subplots(figsize=(8.8, 4.0))
        x = view["hmm_score_bits"].to_numpy()
        y = np.maximum(view["pairwise_score"].to_numpy(), 1)
        for lab, col in CATEGORY_COLORS.items():
            sub = view[view["category_label"] == lab]
            if len(sub):
                ax.scatter(sub["hmm_score_bits"], np.maximum(sub["pairwise_score"], 1), s=26 + 40 * np.clip(sub["length_aa"].to_numpy() / 300.0, 0, 1), alpha=0.82, color=col, edgecolor="#0b1118", linewidth=0.4, label=f"{lab} ({len(sub)})")
        ax.set_yscale("log")
        ax.set_xlabel("Profile-HMM score (ftpv bits)")
        ax.set_ylabel("Pairwise Smith-Waterman score (log scale)")
        ax.set_title("Candidate evidence space (point size ∝ fragment length). Scales are method-specific.")
        ax.legend(loc="lower right", fontsize=6.8)
        show_fig(fig, "candidate_evidence_space", 9.0, 4.2)
    if not elements.empty:
        st.markdown("### Element-level summary")
        st.dataframe(elements, use_container_width=True, hide_index=True)
    footer()
