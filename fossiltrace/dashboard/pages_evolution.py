"""Dashboard pages: Evolutionary Comparison, Phylogenetic Analysis, Candidate Evidence Viewer."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from .. import __version__
from ..phylogeny import draw_tree
from ..utils import read_json
from .common import (
    CATEGORY_COLORS,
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


def _missing() -> bool:
    b = load_builtin()
    if b.get("missing"):
        st.warning("Built-in results not found. Run `python scripts/run_builtin.py` first.")
        return True
    return False


def page_evolutionary_comparison() -> None:
    page_header("Evolutionary Comparison", "Cross-species distribution, ORF erosion and domain retention in gene-anchored orthologous windows")
    if _missing():
        return
    b = load_builtin()
    evo = b.get("evolution") or {}
    if not evo:
        st.info("No comparative results available.")
        return
    windows = pd.DataFrame(evo.get("windows", []))
    presence = pd.DataFrame(evo.get("presence_absence", []))
    fams = evo.get("families", [])
    metric_row([("Profile families", len(fams)), ("Locus-species windows", len(windows)), ("Usable windows", int(windows["status"].astype(str).str.startswith("ok").sum()) if not windows.empty else 0), ("Threshold (bits)", evo.get("thresholds", {}).get("profile_positive_bits", "NA"))])
    st.markdown("### Presence / absence of profile signals across species")
    st.caption("A cell is 1 when any retained fragment in that gene-anchored orthologous window scored at or above the profile-positive threshold. This is a window-level signal, not proof that the same element copy is orthologous.")
    if not presence.empty and fams:
        fam_sel = st.multiselect("Profile families to show", fams, default=fams, key="evo_fams")
        pv = presence[["locus_id", "species", *fam_sel]] if fam_sel else presence[["locus_id", "species"]]
        st.dataframe(pv, use_container_width=True, hide_index=True, height=320)
        plt = mpl_theme()
        # matrix per locus/family averaged? show heatmap of 1/0 per (locus-species) x family
        mat = presence[[f for f in fams]].to_numpy(dtype=float)
        labels = [f"{r.locus_id.split('_')[0]} | {r.species}" for r in presence.itertuples()]
        fig, ax = plt.subplots(figsize=(max(4.5, 0.75 * len(fams) + 2.0), max(3.5, 0.24 * len(labels) + 1.0)))
        im = ax.imshow(mat, aspect="auto", cmap="YlGn", vmin=0, vmax=1)
        ax.set_xticks(range(len(fams)))
        ax.set_xticklabels(fams, rotation=25, ha="right")
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=6.5)
        ax.set_title("Profile-family presence in orthologous windows (1 = detected)")
        fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
        show_fig(fig, "presence_absence_heatmap", 8.5, max(4.0, 0.22 * len(labels) + 1.2))
        download_df(presence, "Download presence/absence CSV", "presence_absence.csv", "dl_evo_pa")
    st.markdown("### Family summary")
    fsum = pd.DataFrame(evo.get("family_summary", []))
    if not fsum.empty:
        fsum_view = fsum.copy()
        fsum_view["loci_with_hit"] = fsum_view["loci_with_hit"].apply(lambda x: ", ".join(x) if isinstance(x, list) else x)
        fsum_view["species_with_hit"] = fsum_view["species_with_hit"].apply(lambda x: ", ".join(x) if isinstance(x, list) else x)
        st.dataframe(fsum_view, use_container_width=True, hide_index=True)
    st.markdown("### ORF erosion across species")
    ok = windows[windows["status"].astype(str).str.startswith("ok")].copy() if not windows.empty else pd.DataFrame()
    if not ok.empty:
        loci = sorted(ok["locus_id"].unique().tolist())
        lsel = st.selectbox("Locus for erosion plots", loci, key="evo_locus")
        sub = ok[ok["locus_id"] == lsel].sort_values("erosion_stop_density_per_kb")
        plt = mpl_theme()
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.4))
        axes[0].barh(sub["label"] if "label" in sub.columns else sub["species"], sub["erosion_stop_density_per_kb"], color="#f4a261")
        axes[0].set_xlabel("Stop codons per kb (six frames)")
        axes[0].set_title(f"Stop density — {lsel}")
        axes[1].barh(sub["label"] if "label" in sub.columns else sub["species"], sub["erosion_max_fragment_aa"], color="#4cc9f0")
        axes[1].set_xlabel("Longest stop-delimited ORF (aa)")
        axes[1].set_title(f"Longest ORF — {lsel}")
        for ax in axes:
            ax.tick_params(axis="y", labelsize=7)
        show_fig(fig, "erosion_by_species", 10.5, 3.6)
        cols = [c for c in ["locus_id", "species", "label", "clade", "status", "length_bp", "gc_content", "n_fraction", "erosion_stop_density_per_kb", "erosion_max_fragment_aa", "erosion_n_fragments", "profiles_detected", "best_profile_bits"] if c in ok.columns]
        st.dataframe(ok[cols], use_container_width=True, hide_index=True, height=260)
        download_df(ok[cols], "Download evolutionary window table CSV", "evolution_windows.csv", "dl_evo_win")
    missing = windows[~windows["status"].astype(str).str.startswith("ok")] if not windows.empty else pd.DataFrame()
    if not missing.empty:
        with st.expander(f"Unavailable ortholog windows ({len(missing)}; no orthologue returned or mapping failed)"):
            st.dataframe(missing[[c for c in ["locus_id", "species", "label", "status", "notes"] if c in missing.columns]], use_container_width=True, hide_index=True)
    st.markdown("### Interpretation notes and limits")
    for note in evo.get("interpretation_notes", []):
        st.markdown(f"- {note}")
    st.caption("No insertion ages are inferred from sequence divergence; shared profile signals do not by themselves indicate horizontal transfer.")
    footer()


def page_phylogenetic_analysis() -> None:
    page_header("Phylogenetic Analysis", "Exploratory Neighbor-Joining trees from homologous candidate fragments (only when alignment quality supports it)")
    if _missing():
        return
    b = load_builtin()
    phy = b.get("phylogeny") or {}
    cfg = get_cfg()
    if not phy:
        st.info("No phylogenetic analysis available for this experiment.")
        return
    st.caption("Trees are exploratory: centre-star multiple alignment, p-distance, Neighbor-Joining, column-bootstrap support (100 replicates). They are not curated multilocus phylogenies and should not be over-interpreted.")
    fams = list(phy.keys())
    sel = st.selectbox("Profile family", fams, key="phy_fam")
    p = phy[sel]
    status = p.get("status")
    metric_row([("Status", status), ("Sequences used", p.get("n_used", len(p.get("msa", {})))), ("Mean pairwise identity", f"{p.get('mean_pairwise_identity', 0):.1f}%"), ("Alignment columns", p.get("alignment_columns", "NA")), ("Bootstrap replicates", p.get("bootstrap_replicates", 0))])
    if status != "ok":
        st.info(f"No tree was constructed: **{status}** — {p.get('message', '')}")
        st.caption("Constructing a tree from sequences without sufficient homologous signal would be misleading. The thresholds are ≥ 4 sequences of ≥ 40 aa, mean pairwise identity ≥ 25% and ≥ 60 alignment columns.")
    else:
        tabs = st.tabs(["Tree", "Newick", "Multiple alignment", "Distances and support"])
        with tabs[0]:
            fig_png = cfg.results_dir / p.get("figure_png", "")
            if fig_png.exists():
                st.image(str(fig_png), caption=f"{sel} exploratory NJ tree ({p.get('bootstrap_replicates')} bootstrap replicates). Numbers at internal branches are bootstrap percentages.")
            else:
                try:
                    tree = p.get("tree")
                    if tree:
                        out_png = Path(cfg.results_dir) / "figures" / f"tree_{sel}.png"
                        out_png.parent.mkdir(parents=True, exist_ok=True)
                        draw_tree(tree, str(out_png), str(out_png.with_suffix(".svg")), title=f"{sel}: exploratory NJ tree")
                        st.image(str(out_png))
                except Exception as exc:  # noqa: BLE001
                    st.warning(f"Tree drawing failed: {exc}")
            st.caption(p.get("warning", ""))
        with tabs[1]:
            st.markdown(f'<div class="ft-mono">{p.get("newick", "")}</div>', unsafe_allow_html=True)
            download_text(p.get("newick", ""), "Download Newick", f"{sel}_exploratory.nwk", "dl_phy_newick")
        with tabs[2]:
            msa = p.get("msa", {})
            if msa:
                width = 120
                text = ""
                for name, seq in msa.items():
                    text += f">{name}\n"
                    for i in range(0, len(seq), 70):
                        text += seq[i : i + 70] + "\n"
                st.caption(f"Multiple alignment ({len(msa)} sequences, {p.get('alignment_columns')} columns). First 120 columns shown as FASTA blocks for download.")
                st.markdown(f'<div class="ft-mono">{text[:6000]}</div>', unsafe_allow_html=True)
                download_text(text, "Download MSA FASTA", f"{sel}_exploratory_msa.fasta", "dl_phy_msa", "text/x-fasta")
        with tabs[3]:
            dm = p.get("distance_matrix", {})
            if dm.get("names"):
                st.dataframe(pd.DataFrame(np.round(np.array(dm["values"]), 4), index=dm["names"], columns=dm["names"]), use_container_width=True)
            dfb = pd.DataFrame([{"distance_method": p.get("distance_method"), "bootstrap_replicates": p.get("bootstrap_replicates"), "mean_pairwise_identity": p.get("mean_pairwise_identity"), "alignment_columns": p.get("alignment_columns")}])
            st.dataframe(dfb, use_container_width=True, hide_index=True)
    with st.expander("Re-run an exploratory tree interactively (from stored built-in fragments)"):
        st.caption("Select a different profile family and run the same phylogeny builder on the strongest stored fragments for that family (profile bits ≥ 30, length ≥ 60 aa, max 2 per species, max 12 sequences).")
        fam_all = ["RVT_1", "RVT_2", "rve", "RNase_H", "RVP", "Gag_p24", "zf-Integrase"]
        fam2 = st.selectbox("Family for re-analysis", fam_all, index=fam_all.index(sel) if sel in fam_all else 0, key="phy_rerun_fam")
        n_boot = st.slider("Bootstrap replicates", 20, 200, 100, 10, key="phy_boot")
        if st.button("Re-run exploratory phylogeny", key="phy_rerun_btn"):
            from ..phylogeny import run_phylogeny

            hmm = b.get("hmm_hits", pd.DataFrame())
            frags = b.get("fragments", pd.DataFrame())
            if hmm.empty or frags.empty:
                st.error("Stored fragments/HMM hits are not available.")
            else:
                m = hmm[(hmm["profile_key"] == fam2) & (hmm["score_bits"] >= 30.0)].sort_values("score_bits", ascending=False)
                m = m.merge(frags[["fragment_id", "species", "length_aa", "sequence"]] if "sequence" in frags.columns else frags[["fragment_id", "species", "length_aa"]], left_on="query_id", right_on="fragment_id", how="inner")
                # fragments.csv has no sequence column; read from fragments.fasta
                if "sequence" not in m.columns:
                    from ..genome import parse_fasta

                    fpath = cfg.results_dir / "fragments.fasta"
                    if fpath.exists():
                        seqs = {r.id: r.sequence for r in parse_fasta(fpath)}
                        m["sequence"] = m["query_id"].map(seqs)
                    else:
                        m["sequence"] = ""
                m = m[m["length_aa"] >= 60]
                per_sp: dict[str, int] = {}
                seqs: dict[str, str] = {}
                for _, r in m.iterrows():
                    sp = str(r.get("species", "unknown"))
                    if per_sp.get(sp, 0) >= 2:
                        continue
                    per_sp[sp] = per_sp.get(sp, 0) + 1
                    seqs[f"{sp}:{r['query_id'].split('__')[-1]}:{len(seqs) + 1}"] = str(r.get("sequence", ""))
                    if len(seqs) >= 12:
                        break
                with st.spinner("Building exploratory alignment and tree…"):
                    res = run_phylogeny({k: v for k, v in seqs.items() if v}, n_boot=int(n_boot), seed=cfg.random_seed)
                st.write(f"Status: **{res.get('status')}** — {res.get('message', '')}")
                if res.get("status") == "ok":
                    st.markdown(f'<div class="ft-mono">{res.get("newick")}</div>', unsafe_allow_html=True)
                    out = Path(cfg.experiments_dir) / "rerun_trees"
                    out.mkdir(parents=True, exist_ok=True)
                    png = out / f"tree_{fam2}_interactive.png"
                    draw_tree(res["tree"], str(png), str(png.with_suffix(".svg")), title=f"{fam2}: interactive exploratory NJ tree")
                    st.image(str(png))
                    download_text(res["newick"], "Download re-run Newick", f"{fam2}_rerun.nwk", "dl_phy_rerun")
    footer()


def page_candidate_evidence_viewer() -> None:
    page_header("Candidate Evidence Viewer", "All independent evidence layers for one candidate fragment")
    if _missing():
        return
    b = load_builtin()
    cands: pd.DataFrame = b.get("candidates", pd.DataFrame())
    alns = b.get("alignments", {}) or {}
    nulls = b.get("nulls", {}) or {}
    if cands.empty:
        st.info("No candidates available.")
        return
    role = st.radio("Candidate set", ["Focal ERV candidates", "All calibrated candidates"], horizontal=True, key="cev_role")
    view = cands[cands["role"] == "focal"] if (role.startswith("Focal") and "role" in cands.columns) else cands
    if view.empty:
        view = cands
    qid = st.selectbox("Select candidate", view["query_id"].tolist(), key="cev_qid")
    r = cands[cands["query_id"] == qid].iloc[0]
    lab = str(r.get("category_label", ""))
    color = CATEGORY_COLORS.get(lab, "#9aa7b4")
    st.markdown(f"<div class='ft-card'><div class='k'>Evidence category</div><div class='v' style='color:{color}'>{r.get('category', '?')} — {lab}</div><div class='ft-note' style='margin-top:0.35rem'>{r.get('category_reason', '')}</div></div>", unsafe_allow_html=True)
    metric_row([("Length (aa)", int(r.get("length_aa", 0))), ("HMM profile", r.get("hmm_profile", "NA")), ("HMM bits", f"{r.get('hmm_score_bits', 0):.1f}"), ("HMM q", f"{r.get('hmm_q', 1):.3g}"), ("Pairwise score", int(r.get("pairwise_score", 0))), ("Pairwise identity", f"{r.get('pairwise_pct_identity', 0):.1f}%"), ("Pairwise q", f"{r.get('pairwise_q', 1):.3g}")])
    tabs = st.tabs(["Evidence layers", "Alignments", "Statistics & nulls", "Genomic context", "Raw record"])
    with tabs[0]:
        layers = [
            ("Pairwise similarity", f"Smith-Waterman (BLOSUM62, gap open 11 / extend 1) vs {r.get('pair_ref', 'NA')} ({r.get('pair_family', 'NA')}): score {int(r.get('pairwise_score', 0))}, {r.get('pairwise_pct_identity', 0):.1f}% identity over {int(r.get('pairwise_alignment_length', 0))} alignment columns, query coverage {100 * float(r.get('pairwise_query_coverage', 0)):.1f}%, reference coverage {100 * float(r.get('pairwise_ref_coverage', 0)):.1f}%.", bool(r.get("pairwise_significant", False))),
            ("Profile-HMM evidence", f"Profile {r.get('hmm_profile')}: {r.get('hmm_score_bits', 0):.1f} ftpv bits, profile coverage {100 * float(r.get('hmm_coverage', 0)):.1f}%, HMM alignment identity {100 * float(r.get('hmm_identity', 0)):.1f}%.", bool(r.get("hmm_significant", False))),
            ("Statistically significant (FDR)", f"Pairwise q = {r.get('pairwise_q', 1):.3g} [{r.get('pairwise_p_method', '')}], profile-HMM q = {r.get('hmm_q', 1):.3g} [{r.get('hmm_p_method', '')}].", bool(r.get("pairwise_significant", False) and r.get("hmm_significant", False))),
            ("Composition bias / low complexity", f"Low-complexity fraction {float(r.get('low_complexity_fraction', 0)):.3f}, Shannon entropy {float(r.get('entropy_bits', 0)):.2f} bits; flagged composition bias: {bool(r.get('composition_biased', False))}.", not bool(r.get("composition_biased", False))),
            ("Alignment coverage", f"Query coverage {100 * float(r.get('pairwise_query_coverage', 0)):.1f}%, profile coverage {100 * float(r.get('hmm_coverage', 0)):.1f}% (category thresholds: 20%; domain-intact flag: 50%).", float(r.get("pairwise_query_coverage", 0)) >= 0.2 and float(r.get("hmm_coverage", 0)) >= 0.2),
            ("Domain architecture", f"Best profile {r.get('hmm_profile')} spans {int(r.get('hmm_coverage', 0) * 100)}% of the profile; domain_intact = {bool(r.get('domain_intact', False))}. Element-level profile architecture is on the Candidate Discovery page.", bool(r.get("domain_intact", False))),
            ("Reading-frame integrity", f"Frame {r.get('frame_name')}, strand {r.get('strand')}; 5' boundary is a stop codon: {not bool(r.get('partial_5prime', True))}; 3' boundary is a stop codon: {not bool(r.get('partial_3prime', True))}; stop-bounded intact ORF: {bool(r.get('frame_intact', False))}.", bool(r.get("frame_intact", False))),
            ("Genomic context", f"{r.get('chrom', 'NA')}:{int(r.get('genomic_start', 0)):,}-{int(r.get('genomic_end', 0)):,} (0-based half-open, plus strand); inside RepeatMasker-annotated ERV internal region: {bool(r.get('in_erv_context', False))} {r.get('erv_feature', '')}.", bool(r.get("in_erv_context", False))),
            ("Cross-species distribution", f"Same profile family detected in orthologous windows of: {r.get('cross_species_species', '') or 'none of the examined species'}.", bool(r.get("cross_species_support", False))),
            ("Curated external match", f"Best curated RefSeq match {r.get('curated_ref', 'none')}: {float(r.get('curated_pct_identity', 0)):.1f}% identity, reference coverage {100 * float(r.get('curated_ref_coverage', 0)):.1f}%, query coverage {100 * float(r.get('curated_query_coverage', 0)):.1f}%; meets curation rule (≥80% id, ≥70% ref coverage, ≥80 aa): {bool(r.get('curated_external_match', False))}.", bool(r.get("curated_external_match", False))),
        ]
        for name, text, ok in layers:
            icon = "✅" if ok else "▫️"
            st.markdown(f"**{icon} {name}** — {text}")
        st.markdown(f"**Independent lines of evidence recorded:** {r.get('independent_lines_of_evidence', 'NA')}")
        st.markdown("### Alternative explanations")
        for alt in str(r.get("alternative_explanations", "")).split(" | "):
            if alt:
                st.markdown(f"- {alt}")
    with tabs[1]:
        entry = alns.get(qid)
        if not entry:
            st.info("Alignment strings are stored for the top 60 calibrated candidates only.")
        else:
            hmm = entry.get("hmm") or {}
            pair = entry.get("pairwise") or {}
            st.markdown("#### Pairwise alignment")
            if pair:
                st.caption(f"Reference {pair.get('ref_id')} ({pair.get('family')}) | score {pair.get('score')} | identity {pair.get('pct_identity')}% | query {pair.get('q_start')}–{pair.get('q_end')} | ref {pair.get('r_start')}–{pair.get('r_end')}")
                show_alignment_pair(pair.get("q_aligned", ""), pair.get("r_aligned", ""), "query", str(pair.get("ref_id")))
            st.markdown("#### Profile-HMM alignment")
            if hmm:
                st.caption(f"Profile {hmm.get('profile_key')} ({hmm.get('profile_accession')}) | score {hmm.get('score_bits')} bits | profile positions {hmm.get('hmm_start')}–{hmm.get('hmm_end')} | query vs profile consensus")
                show_alignment_pair(hmm.get("q_aligned", ""), hmm.get("t_aligned", ""), "query", "profile consensus")
    with tabs[2]:
        nr = nulls.get(qid)
        if not nr:
            st.info("Null distributions are stored for calibrated candidates only.")
        else:
            cols = ["hmm_replicates", "hmm_null_mean", "hmm_null_sd", "hmm_z", "hmm_p", "hmm_p_empirical", "hmm_p_method", "hmm_q", "pairwise_replicates", "pairwise_null_mean", "pairwise_null_sd", "pairwise_z", "pairwise_p", "pairwise_p_empirical", "pairwise_p_method", "pairwise_q"]
            st.dataframe(pd.DataFrame([{c: r.get(c) for c in cols if c in r.index}]), use_container_width=True, hide_index=True)
            plt = mpl_theme()
            fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.0))
            for ax, key, obs, col in [(axes[0], "hmm", float(r.get("hmm_score_bits", 0)), "#4cc9f0"), (axes[1], "pairwise", float(r.get("pairwise_score", 0)), "#f4a261")]:
                arr = np.array(nr.get(key, []), dtype=float)
                if arr.size:
                    ax.hist(arr, bins=min(30, max(8, arr.size // 4)), color=col, alpha=0.75, edgecolor="#0b1118")
                    ax.axvline(obs, color="#ef6f6c", lw=1.8, label=f"observed {obs:.1f}")
                    ax.legend()
                ax.set_title(f"{key} null distribution (n={arr.size})")
            show_fig(fig, "candidate_nulls", 10.2, 3.2)
            download_json(nr, "Download null distribution JSON", f"{qid}_nulls.json", "dl_cev_nulls")
    with tabs[3]:
        st.markdown(
            f"- **Reference genome coordinates (0-based half-open, plus strand):** `{r.get('chrom')}` {int(r.get('genomic_start', 0)):,}–{int(r.get('genomic_end', 0)):,} ({int(r.get('genomic_end', 0)) - int(r.get('genomic_start', 0))} bp; {int(r.get('genomic_end', 0)) - int(r.get('genomic_start', 0)) // 3} codons approx.)\n"
            f"- **Fragment frame:** `{r.get('frame_name')}` on the `{r.get('strand')}` strand of the region, amino acids {int(r.get('aa_start', 0))}–{int(r.get('aa_end', 0))} of that reading frame.\n"
            f"- **Region / element:** `{r.get('region_id')}` — element `{r.get('element_id') or 'n/a'}`, locus `{r.get('locus_id') or 'n/a'}`, species `{r.get('species')}`.\n"
            f"- **ERV context:** {bool(r.get('in_erv_context', False))} {r.get('erv_feature', '')}"
        )
        st.caption("Coordinates of minus-strand fragments are reported as the plus-strand interval occupied by the codons, while the fragment sequence itself follows the minus-strand reading frame.")
    with tabs[4]:
        st.json({k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in r.to_dict().items()})
        download_json(r.to_dict(), "Download candidate JSON", f"{qid}_evidence.json", "dl_cev_json")
    footer()
