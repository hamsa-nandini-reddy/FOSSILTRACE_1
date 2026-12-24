"""Dashboard pages: Genome Explorer, Six-Frame Translation, Protein Reference Library."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from ..config import PFAM_PANEL
from ..genome import ParseReport, parse_fasta, parse_gff, validate_nucleotide
from ..references import ReferenceLibrary
from ..translate import translate_region
from .common import download_df, download_json, download_text, footer, get_cfg, get_library, load_dataset, load_library_meta, metric_row, mpl_theme, page_header, show_fig


def _window_options(dataset: dict) -> list[dict]:
    options = []
    for lm in dataset.get("loci", []):
        options.append({"label": f"Human window — {lm['label']} ({lm['chrom']}:{lm['start']:,}-{lm['end']:,})", "region_id": f"{lm['locus_id']}__human_window", "locus_id": lm["locus_id"], "species": "homo_sapiens", "seq_file": lm["sequence_file"], "chrom": lm["chrom"], "start": lm["start"], "end": lm["end"], "role": "context"})
        for el in lm.get("erv_internal_regions", []):
            options.append({"label": f"ERV element — {el['repName']} ({el['repFamily']}, {el['element_id']})", "region_id": el["element_id"], "locus_id": lm["locus_id"], "species": "homo_sapiens", "seq_file": lm["sequence_file"], "chrom": lm["chrom"], "start": el["start_1based"] - 1, "end": el["end_1based"], "role": "focal", "element": el})
    for row in dataset.get("windows", []):
        if row.get("species") == "homo_sapiens" or not str(row.get("status", "")).startswith("ok"):
            continue
        options.append({"label": f"Ortholog window — {row.get('label', row['species'])} / {row['locus_id']} ({row['chrom']}:{row['window_start_1based']:,}-{row['window_end_1based']:,})", "region_id": f"{row['locus_id']}__{row['species']}", "locus_id": row["locus_id"], "species": row["species"], "seq_file": row["sequence_file"], "chrom": row["chrom"], "start": int(row["window_start_1based"]) - 1, "end": int(row["window_end_1based"]), "role": "ortholog"})
    return options


def _sequence_for_option(cfg, opt: dict) -> str:
    recs = parse_fasta(cfg.data_dir / opt["seq_file"])
    seq = recs[0].sequence if recs else ""
    if opt.get("element"):
        off = int(opt["start"]) - (int(opt["start"]) + 0)
        # element extraction: sequence file is the full human window; offset = element start - window start
        return seq
    return seq


def page_genome_explorer() -> None:
    page_header("Genome Explorer", "Real genomic windows, RepeatMasker annotations and GFF3 parsing")
    cfg = get_cfg()
    ds = load_dataset()
    if not ds:
        st.error("Dataset missing.")
        return
    options = _window_options(ds)
    labels = [o["label"] for o in options]
    idx = st.selectbox("Select a region (human loci, ERV elements, ortholog windows)", range(len(options)), format_func=lambda i: labels[i], key="ge_region")
    opt = options[idx]
    recs = parse_fasta(cfg.data_dir / opt["seq_file"])
    full_seq = recs[0].sequence if recs else ""
    # locate the genomic window start from the locus definition for human files
    loci = {l["locus_id"]: l for l in ds.get("loci", [])}
    if opt["species"] == "homo_sapiens":
        wstart0 = int(loci[opt["locus_id"]]["start"]) - 1
    else:
        wstart0 = opt["start"]
    if opt.get("element"):
        el = opt["element"]
        s0 = int(el["start_1based"]) - 1 - wstart0
        e0 = int(el["end_1based"]) - wstart0
        seq = full_seq[s0:e0]
        gstart = int(el["start_1based"]) - 1
    else:
        seq = full_seq
        gstart = wstart0
    v = validate_nucleotide(seq)
    metric_row([("Length (bp)", f"{v['length']:,}"), ("GC content", f"{v['gc_content']:.3f}"), ("N fraction", f"{v['n_fraction']:.4f}"), ("Ambiguous bases", v["ambiguous_bases"]), ("Valid DNA", "yes" if v["valid"] else "no")])
    st.caption(f"Region `{opt['region_id']}` | {opt['chrom']}:{opt['start'] + 1:,}-{opt['end']:,} (1-based) | header: {recs[0].description if recs else ''}")

    # GC sliding window
    plt = mpl_theme()
    if len(seq) > 200:
        win = max(200, len(seq) // 200)
        gc = []
        xs = []
        arr = np.array([1 if b in "GC" else (0 if b in "AT" else np.nan) for b in seq], dtype=float)
        for i in range(0, len(seq) - win + 1, win):
            chunk = arr[i : i + win]
            valid = chunk[~np.isnan(chunk)]
            if len(valid):
                gc.append(float(valid.mean()))
                xs.append(gstart + i)
        fig, ax = plt.subplots(figsize=(9.5, 2.4))
        ax.plot(np.array(xs) / 1000.0, gc, color="#7fd1c1", lw=1.0)
        ax.set_xlabel("Genomic position (kb)")
        ax.set_ylabel("GC fraction")
        ax.set_title(f"GC content along {opt['region_id']} (window {win} bp)")
        ax.set_ylim(0, 1)
        show_fig(fig, "gc_profile", 9.5, 2.6)

    tabs = st.tabs(["Sequence", "Annotations (human)", "Ortholog windows", "Downloads"])
    with tabs[0]:
        st.markdown("**Six-frame stop summary (first 20 kb shown in viewer below)**")
        stats = []
        if len(seq) >= 120:
            res = translate_region(seq[:60000], opt["region_id"], opt["chrom"], gstart, min_aa=50)
            for fname, cnt in res["stop_counts"].items():
                stats.append({"frame": fname, "stop_codons": cnt, "codons": len(res["frames"][fname]["protein"])})
            st.dataframe(pd.DataFrame(stats), use_container_width=True, hide_index=True)
            st.caption(f"Stop-delimited fragments ≥ 50 aa in first {min(60000, len(seq)):,} bp: {res['n_fragments']}. Open the **Six-Frame Translation** page for the full ORF map.")
        seq_show = seq[:20000]
        st.markdown(f'<div class="ft-mono">{seq_show}</div>', unsafe_allow_html=True)
        st.caption("Sequence preview truncated to 20,000 bp in the browser; downloads contain the full region.")
    with tabs[1]:
        if opt["species"] == "homo_sapiens":
            tsv = cfg.data_dir / "annotations" / f"human_{opt['locus_id']}_rmsk.tsv"
            if tsv.exists():
                ann = pd.read_csv(tsv, sep="\t")
                st.markdown(f"**RepeatMasker features in {opt['locus_id']}** ({len(ann)} features; class filter below)")
                cls = st.multiselect("Repeat class", sorted(ann["repClass"].dropna().unique().tolist()), default=["LTR", "LINE", "SINE", "DNA", "Low_complexity"] if set(["LTR", "LINE"]).issubset(set(ann["repClass"])) else sorted(ann["repClass"].dropna().unique().tolist())[:4], key="ge_cls")
                view = ann[ann["repClass"].isin(cls)] if cls else ann
                st.dataframe(view, use_container_width=True, hide_index=True, height=280)
                # element map
                plt = mpl_theme()
                fig, ax = plt.subplots(figsize=(9.5, 2.8))
                colors = {"LTR": "#f4a261", "LINE": "#4cc9f0", "SINE": "#7fd1c1", "DNA": "#c77dff", "Low_complexity": "#8d99ae", "Simple_repeat": "#8d99ae", "Other": "#5b6773", "Retroposon": "#ffd166", "Satellite": "#ef6f6c", "RNA": "#69d18b"}
                classes = sorted(ann["repClass"].dropna().unique().tolist())
                for ci, c in enumerate(classes):
                    sub = ann[ann["repClass"] == c]
                    ax.broken_barh([(int(r.genoStart) / 1000.0, max(0.15, (int(r.genoEnd) - int(r.genoStart)) / 1000.0)) for _, r in sub.iterrows()], (ci - 0.32, 0.64), facecolors=colors.get(c, "#5b6773"))
                ax.set_yticks(range(len(classes)))
                ax.set_yticklabels(classes)
                ax.set_xlabel("Genomic position (kb)")
                ax.set_title(f"Repeat landscape: {opt['locus_id']} (RepeatMasker / UCSC hg38)")
                show_fig(fig, "rmsk_landscape", 9.5, 3.0)
                # GFF3 engine check
                gff_path = cfg.data_dir / "annotations" / "human_repeats.gff3"
                if gff_path.exists():
                    rep = ParseReport()
                    anns = parse_gff(gff_path, report=rep, seq_lengths=None)
                    in_locus = [a for a in anns if a.seqid == opt["chrom"] and a.start >= opt["start"] and a.end <= opt["end"]]
                    st.caption(f"GFF3 engine: parsed {len(anns)} features from human_repeats.gff3 ({len(in_locus)} in this window), {len(rep.errors)} parse errors. ERV internal features: {sum(1 for a in in_locus if a.get('Name', '').endswith('-int'))}.")
        else:
            st.info("Repeat annotations are bundled for human loci only. Non-human windows have no repeat annotation; comparative profile evidence is shown on the Evolutionary Comparison page.")
    with tabs[2]:
        rows = pd.DataFrame([r for r in ds.get("windows", []) if r.get("locus_id") == opt["locus_id"]])
        if not rows.empty:
            cols = [c for c in ["species", "label", "clade", "assembly", "chrom", "window_start_1based", "window_end_1based", "length_bp", "n_fraction", "gc_content", "anchor_gene_target_id", "orthology_type", "status", "notes"] if c in rows.columns]
            st.dataframe(rows[cols], use_container_width=True, hide_index=True)
        else:
            st.info("No ortholog rows for this selection.")
    with tabs[3]:
        c1, c2 = st.columns(2)
        with c1:
            download_text(f">{opt['region_id']} {opt['chrom']}:{opt['start'] + 1}-{opt['end']}\n" + "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70)) + "\n", "Download region FASTA", f"{opt['region_id']}.fasta", "dl_ge_fasta", "text/x-fasta")
        with c2:
            tsv = cfg.data_dir / "annotations" / f"human_{opt['locus_id']}_rmsk.tsv"
            if opt["species"] == "homo_sapiens" and tsv.exists():
                download_text(tsv.read_text(encoding="utf-8"), "Download RepeatMasker TSV", f"human_{opt['locus_id']}_rmsk.tsv", "dl_ge_tsv", "text/tab-separated-values")
    footer()


def page_six_frame() -> None:
    page_header("Six-Frame Translation", "Both strands, three reading frames each; stop-delimited fragments retained with genomic coordinates")
    cfg = get_cfg()
    ds = load_dataset()
    if not ds:
        st.error("Dataset missing.")
        return
    options = _window_options(ds)
    labels = [o["label"] for o in options]
    idx = st.selectbox("Select a region to translate", range(len(options)), format_func=lambda i: labels[i], key="sf_region")
    opt = options[idx]
    min_aa = st.slider("Minimum fragment length (aa)", 20, 150, 50, 10, key="sf_min_aa")
    recs = parse_fasta(cfg.data_dir / opt["seq_file"])
    full_seq = recs[0].sequence if recs else ""
    loci = {l["locus_id"]: l for l in ds.get("loci", [])}
    wstart0 = int(loci[opt["locus_id"]]["start"]) - 1 if opt["species"] == "homo_sapiens" else opt["start"]
    if opt.get("element"):
        el = opt["element"]
        seq = full_seq[int(el["start_1based"]) - 1 - wstart0 : int(el["end_1based"]) - wstart0]
        gstart = int(el["start_1based"]) - 1
    else:
        seq = full_seq
        gstart = wstart0
    res = translate_region(seq, opt["region_id"], opt["chrom"], gstart, min_aa=min_aa)
    frags = res["fragments"]
    metric_row([("Region length (bp)", f"{len(seq):,}"), ("Stop-delimited fragments", len(frags)), ("Total stops (6 frames)", sum(res["stop_counts"].values())), ("Longest fragment (aa)", max([f.length_aa for f in frags], default=0))])
    plt = mpl_theme()
    fig, ax = plt.subplots(figsize=(9.8, 3.2))
    frame_order = ["f1", "f2", "f3", "r1", "r2", "r3"]
    colors = {"f1": "#7fd1c1", "f2": "#4cc9f0", "f3": "#69d18b", "r1": "#f4a261", "r2": "#ffd166", "r3": "#ef6f6c"}
    for yi, fn in enumerate(frame_order):
        sub = [f for f in frags if f.frame_name == fn]
        if sub:
            ax.broken_barh([((f.genomic_start - gstart) / 1000.0, max(0.02, (f.genomic_end - f.genomic_start) / 1000.0)) for f in sub], (yi - 0.32, 0.64), facecolors=colors[fn])
    ax.set_yticks(range(6))
    ax.set_yticklabels(["+" + f for f in ["1", "2", "3"]] + ["-" + f for f in ["1", "2", "3"]])
    ax.set_xlabel(f"Position relative to region start ({opt['chrom']}:{gstart + 1:,}) in kb")
    ax.set_title(f"Six-frame ORF map ({min_aa}+ aa stop-delimited fragments) — {opt['region_id']}")
    show_fig(fig, "sixframe_map", 9.8, 3.4)
    df = pd.DataFrame([{k: getattr(f, k) for k in ["frame_name", "strand", "frame", "aa_start", "aa_end", "length_aa", "genomic_start", "genomic_end", "partial_5prime", "partial_3prime"]} for f in frags])
    if not df.empty:
        st.dataframe(df, use_container_width=True, hide_index=True, height=240)
        sel = st.selectbox("Inspect fragment", range(len(frags)), format_func=lambda i: f"{frags[i].frame_name} | {frags[i].length_aa} aa | genomic {frags[i].genomic_start:,}-{frags[i].genomic_end:,} | partial={'5' if frags[i].partial_5prime else ''}{'3' if frags[i].partial_3prime else ''}", key="sf_frag")
        f = frags[sel]
        st.markdown(f"**{f.frame_name} ({f.strand} strand, frame {f.frame})** — aa {f.aa_start}–{f.aa_end}, genomic 0-based half-open [{f.genomic_start}, {f.genomic_end}) on plus strand, length {f.length_aa} aa. 5' boundary is a stop codon: {not f.partial_5prime}; 3' boundary is a stop codon: {not f.partial_3prime}.")
        st.markdown(f'<div class="ft-mono">{f.sequence}</div>', unsafe_allow_html=True)
        st.caption("Interrupted reading frames are preserved: each stop-delimited segment is kept as a separate fragment. Partial fragments at region boundaries are flagged, not discarded. Ambiguous codons translate to X.")
        c1, c2 = st.columns(2)
        with c1:
            download_df(df, "Download fragment table CSV", f"{opt['region_id']}_fragments.csv", "dl_sf_csv")
        with c2:
            fasta = "".join(f">{opt['region_id']}__{fr.frame_name}_{fr.genomic_start}_{fr.genomic_end} {fr.strand} strand frame {fr.frame}\n" + "\n".join(fr.sequence[i : i + 70] for i in range(0, len(fr.sequence), 70)) + "\n" for fr in frags)
            download_text(fasta, "Download fragments FASTA", f"{opt['region_id']}_fragments.fasta", "dl_sf_fasta", "text/x-fasta")
    else:
        st.info("No stop-delimited fragments passed the length threshold in this region.")
    with st.expander("Stop codons per frame"):
        st.dataframe(pd.DataFrame([{"frame": k, "stop_codons": v} for k, v in res["stop_counts"].items()]), use_container_width=True, hide_index=True)
    footer()


def page_reference_library() -> None:
    page_header("Protein Reference Library", "Curated Pfam profile HMMs, seed representatives and NCBI mobile-element protein records")
    cfg = get_cfg()
    meta = load_library_meta()
    lib: ReferenceLibrary | None = get_library()
    if not meta or lib is None:
        st.error("Reference library not available.")
        return
    profs = pd.DataFrame(meta.get("profiles", []))
    prots = pd.DataFrame(meta.get("proteins", []))
    metric_row([("Profiles", len(profs)), ("Reference proteins", len(prots)), ("Families", prots["family"].nunique() if not prots.empty else 0), ("Library version", meta.get("library_version", "?"))])
    tabs = st.tabs(["Profile HMMs", "Reference proteins", "Validation & provenance"])
    with tabs[0]:
        st.dataframe(profs[[c for c in ["key", "family", "accession", "label", "name", "length", "nseq", "ga", "hmm_sha256"] if c in profs.columns]], use_container_width=True, hide_index=True)
        if not profs.empty:
            key = st.selectbox("Inspect profile", profs["key"].tolist(), key="lib_prof")
            model = lib.models.get(key)
            if model is not None:
                st.markdown(f"**{model.name} ({model.accession})** — {model.description}")
                st.write(f"Length: {model.length} match states | seed sequences: {model.nseq} | effective sequences: {model.effn} | Pfam gathering threshold: {model.ga} (HMMER bit scale; not directly comparable to the ftpv engine's bits)")
                st.write(f"Source file: `{profiles_for(profs, key)}` | SHA-256 checked during validation.")
                st.markdown(f"**Profile consensus** (argmax match emission per position):\n")
                st.markdown(f'<div class="ft-mono">{model.consensus}</div>', unsafe_allow_html=True)
    with tabs[1]:
        fams = ["All"] + sorted(prots["family"].unique().tolist())
        fam = st.selectbox("Filter by family", fams, key="lib_fam")
        view = prots if fam == "All" else prots[prots["family"] == fam]
        cols = [c for c in ["id", "family", "accession", "description", "source", "version", "organism", "length", "domain_start", "domain_end", "license"] if c in view.columns]
        st.dataframe(view[cols], use_container_width=True, hide_index=True, height=300)
        if not view.empty:
            pid = st.selectbox("Inspect reference protein", view["id"].tolist(), key="lib_prot")
            row = view[view["id"] == pid].iloc[0]
            seq = str(row["sequence"])
            st.markdown(f"**{pid}** — {row.get('description', '')}")
            st.write(f"Accession: {row.get('accession')} | source: {row.get('source')} | family: {row.get('family')} | length: {len(seq)} aa | domain {row.get('domain_start')}–{row.get('domain_end')}")
            st.markdown(f'<div class="ft-mono">{seq}</div>', unsafe_allow_html=True)
            download_text(f">{pid} {row.get('description', '')}\n" + "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70)) + "\n", "Download protein FASTA", f"{pid}.fasta", "dl_lib_fasta", "text/x-fasta")
    with tabs[2]:
        if st.button("Validate reference library (checksums, duplicates, alphabet)", key="lib_validate"):
            val = lib.validate(cfg.data_dir)
            if val["valid"]:
                st.success(f"Valid: {val['checked']} entries checked, {val['n_profiles']} profiles, {val['n_proteins']} proteins.")
            else:
                st.error("Validation errors: " + "; ".join(val["errors"]))
            if val["warnings"]:
                st.info("Warnings: " + "; ".join(val["warnings"]))
        st.markdown("**Bibliographic source.** Pfam/InterPro entries: " + ", ".join(f"{p['accession']} ({p['key']})" for _, p in profs.iterrows()) + ". Pfam profiles and seed alignments were downloaded from the InterPro/Pfam API; NCBI records from NCBI E-utilities (RefSeq); held-out UniProt members are stored separately under `data/builtin/benchmark/`.")
        st.caption("Profiles are HMMER3 text files built by Pfam; the FOSSILTRACE ftpv engine parses them and applies its own local Viterbi scoring with empirical calibration.")
    footer()


def profiles_for(profs: pd.DataFrame, key: str) -> str:
    sub = profs[profs["key"] == key]
    return str(sub.iloc[0].get("hmm_file", "")) if not sub.empty else ""
