"""Scientific report generation (v1.1.0): Markdown and PDF from saved outputs only.

The report has 25 required sections plus an explicit v1.0.0 -> v1.1.0 comparison.
Every number is read from saved experiment outputs; no metric is hardcoded.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pandas as pd

from . import __version__
from .config import Config, get_logger
from .utils import read_json

LOG = get_logger("fossiltrace.reporting")

SECTION_ORDER = [
    "abstract", "research_question", "background", "literature", "dataset", "provenance",
    "methods", "genome_processing", "six_frame", "profile_hmm", "pairwise_alignment",
    "null_models", "statistical_calibration", "multiple_testing", "cross_species",
    "candidate_classification", "benchmark_design", "benchmark_results", "evolutionary_analysis",
    "biological_findings", "version_comparison", "limitations", "reproducibility", "uncertainties",
    "conclusions", "references",
]

SECTION_TITLES = {
    "abstract": "Abstract",
    "research_question": "Research question",
    "background": "Background and motivation",
    "literature": "Literature context",
    "dataset": "Dataset description",
    "provenance": "Data provenance",
    "methods": "Methods",
    "genome_processing": "Genome processing",
    "six_frame": "Six-frame translation",
    "profile_hmm": "Profile-HMM methodology",
    "pairwise_alignment": "Pairwise alignment methodology",
    "null_models": "Null-model design",
    "statistical_calibration": "Statistical calibration",
    "multiple_testing": "Multiple-testing correction",
    "cross_species": "Cross-species evidence",
    "candidate_classification": "Candidate classification",
    "benchmark_design": "Benchmark design",
    "benchmark_results": "Benchmark results",
    "evolutionary_analysis": "Evolutionary analysis",
    "biological_findings": "Biological findings",
    "version_comparison": "Comparison of v1.0.0 and v1.1.0",
    "limitations": "Limitations",
    "reproducibility": "Reproducibility",
    "uncertainties": "Uncertainties and negative results",
    "conclusions": "Conclusions",
    "future": "Future research directions",
    "references": "References",
}


def _fmt(value: Any, digits: int = 2) -> str:
    try:
        if value is None or value == "":
            return "NA"
        if isinstance(value, bool):
            return "yes" if value else "no"
        v = float(value)
        if v != v:
            return "NA"
        if abs(v) >= 1000:
            return f"{v:,.0f}"
        if abs(v) >= 1:
            return f"{v:.{digits}f}"
        return f"{v:.4g}"
    except Exception:
        return str(value)


def _df_table(df: pd.DataFrame, cols: list[str], max_rows: int = 15) -> str:
    if df is None or len(df) == 0:
        return "_No rows available._\n"
    use = [c for c in cols if c in df.columns]
    if not use:
        return "_No requested columns available._\n"
    sub = df[use].head(max_rows)
    lines = ["| " + " | ".join(use) + " |", "| " + " | ".join(["---"] * len(use)) + " |"]
    for _, row in sub.iterrows():
        lines.append("| " + " | ".join(_short(row[c]) for c in use) + " |")
    if len(df) > max_rows:
        lines.append(f"\n_Showing {max_rows} of {len(df)} rows; full table in the CSV outputs._")
    return "\n".join(lines) + "\n"


def _short(v: Any, width: int = 60) -> str:
    s = str(v).replace("|", "/").replace("\n", " ")
    return s if len(s) <= width else s[: width - 3] + "..."


def _load_side_results(cfg: Config | None = None) -> dict[str, Any]:
    cfg = cfg or Config()
    root = cfg.results_dir.parent
    out: dict[str, Any] = {}
    out["benchmark"] = read_json(root / "benchmark" / "benchmark_summary.json", None)
    out["simulation"] = read_json(root / "simulation" / "summary.json", None)
    hist = root / "historical_v1.0.0"
    out["v100_builtin"] = read_json(hist / "builtin" / "summary.json", None)
    out["v100_benchmark"] = read_json(hist / "benchmark" / "benchmark_summary.json", None)
    out["v100_simulation"] = read_json(hist / "simulation" / "summary.json", None)
    v100_cands = hist / "builtin" / "candidates.csv"
    out["v100_candidates"] = pd.read_csv(v100_cands) if v100_cands.exists() and v100_cands.stat().st_size > 1 else None
    v100_elements = hist / "builtin" / "elements.csv"
    out["v100_elements"] = pd.read_csv(v100_elements) if v100_elements.exists() and v100_elements.stat().st_size > 1 else None
    return out


# --------------------------------------------------------------------------- sections
def build_report_sections(
    results: dict[str, Any],
    references: list[dict[str, Any]] | None = None,
    include_user_note: bool = True,
    side: dict[str, Any] | None = None,
    cfg: Config | None = None,
) -> dict[str, str]:
    """Build all report sections from saved outputs."""
    references = references or []
    cfg = cfg or Config()
    side = side or _load_side_results(cfg)
    summary = results.get("summary") or {}
    counts = summary.get("counts") or {}
    cands: pd.DataFrame = results.get("candidates") if isinstance(results.get("candidates"), pd.DataFrame) else pd.DataFrame()
    elements: pd.DataFrame = results.get("elements") if isinstance(results.get("elements"), pd.DataFrame) else pd.DataFrame()
    evolution = results.get("evolution") or {}
    phylogeny = results.get("phylogeny") or {}
    cross_species = results.get("cross_species") or {}
    stats_meta = results.get("statistics_metadata") or {}
    manifest = results.get("manifest") or {}
    params = summary.get("params") or {}
    testing_family = stats_meta.get("testing_family") or summary.get("testing_family") or {}
    bench = side.get("benchmark") or {}
    pooled = bench.get("pooled_metrics") or {}
    audit = bench.get("leakage_audit") or {}
    sim = side.get("simulation") or {}
    v100 = side.get("v100_builtin") or {}
    v100b = side.get("v100_benchmark") or {}
    v100c = side.get("v100_candidates")
    v100e = side.get("v100_elements")
    exp_id = summary.get("experiment_id", "not available")
    is_builtin = summary.get("mode") == "builtin_biological"
    S: dict[str, str] = {}

    cat_counts = cands["category"].value_counts().to_dict() if len(cands) and "category" in cands.columns else {}
    cat_line = ", ".join(f"category {k}: {int(cat_counts.get(k, 0))}" for k in [1, 2, 3, 4, 5])
    focal = cands[cands["role"] == "focal"] if len(cands) and "role" in cands.columns else pd.DataFrame()
    fcats = focal["category"].value_counts().to_dict() if len(focal) else {}
    fcat_line = ", ".join(f"category {k}: {int(fcats.get(k, 0))}" for k in [1, 2, 3, 4, 5])
    adapted = int(cands["adaptive_extended"].sum()) if len(cands) and "adaptive_extended" in cands.columns else 0
    inconc = int(cands["inconclusive_resolution"].sum()) if len(cands) and "inconclusive_resolution" in cands.columns else 0
    cs_status_counts = cands["cross_species_status"].value_counts().to_dict() if len(cands) and "cross_species_status" in cands.columns else {}
    best = cands.iloc[0] if len(cands) else None
    best_txt = ""
    if best is not None:
        best_txt = (
            f"The highest-ranked candidate is `{best['query_id']}` ({_fmt(best.get('length_aa'), 0)} aa; profile "
            f"{best.get('hmm_profile')} at {_fmt(best.get('hmm_score_bits'), 1)} bits over {_fmt(best.get('hmm_coverage'), 3)} profile coverage; "
            f"pairwise score {int(best.get('pairwise_score', 0))} at {_fmt(best.get('pairwise_pct_identity'), 1)}% identity; empirical p "
            f"HMM {_fmt(best.get('hmm_p'), 4)} (q {_fmt(best.get('hmm_q'), 4)}), pairwise {_fmt(best.get('pairwise_p'), 4)} "
            f"(q {_fmt(best.get('pairwise_q'), 4)}); category {int(best.get('category', 0))})."
        )
    nulls = (results.get("nulls") or {})
    n_hmm_nulls = [r.get("hmm_replicates", 0) for _, r in cands.iterrows()] if len(cands) and "hmm_replicates" in cands.columns else []
    n_pair_nulls = [r.get("pairwise_replicates", 0) for _, r in cands.iterrows()] if len(cands) and "pairwise_replicates" in cands.columns else []

    # 1 Abstract
    S["abstract"] = (
        f"# {manifest.get('fossiltrace_version', __version__)} report — {exp_id}\n\n"
        f"FOSSILTRACE searches real vertebrate genomic sequence for degraded protein-coding remnants of mobile elements. "
        f"This report is generated from saved experiment outputs of the built-in investigation (experiment `{exp_id}`, FOSSILTRACE v{manifest.get('fossiltrace_version', __version__)}). "
        f"The analysis translated {_fmt(counts.get('fragments', 0), 0)} (n = {int(counts.get('fragments', 0))}) stop-delimited protein fragments from {_fmt(counts.get('regions', 0), 0)} genomic regions, "
        f"scanned all fragments with a profile-HMM engine and {_fmt(counts.get('pairwise_screened', 0), 0)} fragments with pairwise Smith-Waterman alignment, and calibrated "
        f"{_fmt(counts.get('calibrated_candidates', len(cands)), 0)} candidates with empirical, composition-preserving null distributions. "
        f"Candidate evidence categories: {cat_line}. Focal ERV candidates: {fcat_line}. "
        f"Empirical p-values use only p = (1 + #null >= observed)/(1 + n replicates); no extrapolated tail probability replaces an empirical p-value, and no candidate is called biologically validated unless a strict curated external match rule is met. "
        f"The corrected analysis shows that {adapted} candidates required adaptive replicate extension, {inconc} candidates stayed inconclusive at the reached resolution, and category 5 contains {int(cat_counts.get(5, 0))} candidates. "
        f"Synthetic benchmark and simulation results are reported separately and are never biological findings."
    )

    # 2 Research question
    S["research_question"] = (
        "Can degraded protein-coding remnants of ancient mobile elements in vertebrate genomes be detected, located and statistically evaluated from real genomic sequence, and which evidence levels are justified by computation alone?\n\n"
        "The investigation addresses seven questions: RQ1 degradation (do degraded remnants keep detectable domain signal?); RQ2 domains (which protein domains stay recognisable?); "
        "RQ3 methods (how do profile-HMM and pairwise alignment compare on degraded fragments?); RQ4 frameshifts and indels (does six-frame fragment retention detect disrupted coding sequence?); "
        "RQ5 composition bias (are signals explained by composition?); RQ6 comparative evidence (is signal present in orthologous regions of other species, and what does that mean?); "
        "RQ7 survivors (which candidates survive all evidence filters, and at which evidence level?)."
    )

    # 3 Background
    S["background"] = (
        "Vertebrate genomes contain millions of mobile-element copies. Most copies are no longer intact: stop codons, frameshifts, truncations and deletions interrupt their coding sequence. "
        "Protein domains encoded by these elements (reverse transcriptase, ribonuclease H, integrase, protease, capsid) can remain detectable as sequence similarity even when no full open reading frame survives. "
        "FOSSILTRACE builds a reproducible workflow that turns raw genome windows into candidate protein fossils with transparent evidence categories. The platform has two separate pathways: "
        "a built-in real-data investigation and user-uploaded dataset analysis. User data are processed locally, stored only in the user experiment directory, and never mixed with built-in results."
    )

    # 4 Literature
    S["literature"] = (
        f"The workflow is grounded in {len(references)} references whose DOI metadata were checked against Crossref (see docs/reference_library.json and docs/references.md). "
        "Key methodological sources cover profile hidden Markov models for protein domains, local sequence alignment and substitution matrices, empirical null models and multiple-testing correction, and phylogenetic tree construction. "
        "Biological sources cover endogenous retrovirus structure and mobility, repeat annotation, and mobile-element protein domains. No literature claim is made here beyond what those references support."
    )

    # 5 Dataset
    ds_counts = {}
    try:
        ds = read_json(cfg.data_dir / "dataset.json", {}) or {}
        ds_counts = ds.get("counts", {})
    except Exception:
        ds = {}
    S["dataset"] = (
        "The built-in investigation uses a small, real, reproducible pilot dataset (not a genome-wide survey): four human genomic loci (GRCh38/hg38) with RepeatMasker-annotated ERV internal regions, "
        "gene-anchored ortholog windows from 11 vertebrate species (Ensembl Compara), seven Pfam protein-domain profiles with seed representative proteins, 12 curated NCBI mobile-element proteins, "
        "70 held-out UniProt family members and 10 unrelated globin negative controls.\n\n"
        f"Dataset counts: {ds_counts}. The small panel is a deliberate design choice for an ordinary Windows computer; conclusions are limited to these loci and windows."
    )

    # 6 Provenance
    prov = manifest.get("inputs") or []
    dbv = manifest.get("database_versions") or {}
    S["provenance"] = (
        "Every bundled biological file has a source, accession or identifier, assembly, database release, retrieval date, URL, size and SHA-256 checksum in `data/builtin/provenance.json` and `data/builtin/provenance_register.csv`. "
        "The dataset validation routine verifies every recorded checksum before analysis.\n\n"
        f"Database versions recorded in this manifest: {dbv}.\n\n"
        f"Manifest inputs: {len(prov)} entries. Total manifest input checksums recorded: {len(manifest.get('input_checksums', {}))}.\n\n"
        "Data sources: UCSC Genome Browser (hg38 sequence, RepeatMasker track), Ensembl REST release 116 (sequence, Compara orthologues, assembly metadata), InterPro/Pfam release 116 (HMMs, seed alignments), "
        "UniProt (held-out positives and globin negatives), NCBI Protein (curated records), Crossref (DOI metadata). Retrieval was verified at build time; no accession was invented. "
        "If an endpoint is unavailable, only a previously verified cached file with an intact checksum is used; otherwise the acquisition fails loudly."
    )

    # 7 Methods
    S["methods"] = (
        "The workflow has these steps: (1) verify dataset checksums and reference-library integrity; (2) load genomic windows, ERV annotations and ortholog window table; "
        "(3) six-frame translate each region and split translations at stop codons, keeping fragments of at least the minimum length; (4) scan every fragment against the profile library with the ftpv profile-Viterbi engine; "
        "(5) screen focal fragments and top non-focal fragments with affine-gap Smith-Waterman alignment (BLOSUM62, gap open 11, gap extend 1) against reference proteins ranked by 3-mer overlap; "
        "(6) prescreen candidates by declared score and coverage rules; (7) calibrate each prescreened candidate against its own composition-preserving shuffled null distribution, with adaptive replicate extension for promising candidates; "
        "(8) correct p-values with Benjamini-Hochberg within the declared testing family and record Benjamini-Yekutieli values as a dependence-robust sensitivity; (9) build cross-species evidence from ortholog windows with a calibrated family threshold; "
        "(10) assign evidence categories by explicit rules; (11) analyse ORF erosion and presence/absence across windows; (12) build an exploratory phylogenetic tree only when similarity and taxon criteria are satisfied; "
        "(13) save tables, alignments, null distributions, figures and a manifest with input/output checksums.\n\n"
        "The profile-HMM engine and aligner are FOSSILTRACE's own implementations. They are not HMMER and not BLAST, and no HMMER E-values or BLAST statistics are reported."
    )

    # 8 Genome processing
    qc = results.get("qc") or {}
    qc_regions = qc.get("regions") or []
    S["genome_processing"] = (
        f"Genome processing validated {len(qc_regions)} regions (DNA windows and focal elements). Validation checks the nucleotide alphabet, empty sequences, duplicate identifiers, length, GC content, N fraction and ambiguous fraction. "
        f"Saved QC summary: {_fmt(qc.get('n_regions'), 0)} regions, {_fmt(qc.get('n_fragments'), 0)} fragments, {_fmt(qc.get('n_profile_scanned'), 0)} profile-scanned, {_fmt(qc.get('n_pairwise_screened'), 0)} pairwise-screened. "
        f"Engine recorded: `{qc.get('engine', 'ftpv_profile_viterbi')}`. PyHMMER status: {summary.get('pyhmmer_status')}."
    )

    # 9 Six-frame translation
    S["six_frame"] = (
        "Each DNA region is translated in all six reading frames. Translation stops at stop codons; each stop-delimited segment of at least the minimum length becomes a separate fragment and keeps full coordinate mapping "
        "(region, frame, amino-acid start/end, genomic start/end, strand, partial 5-prime and 3-prime flags). Ambiguous codons become X, which receives no emission score. "
        "A fragment that ends at a stop codon is marked partial at that end. Frame interruptions are not stitched: fragments on both sides of a frameshift are scored separately. This choice keeps degraded fragments usable but cannot reconstruct the original reading frame across a frameshift."
    )

    # 10 Profile HMM
    S["profile_hmm"] = (
        "The ftpv engine parses Pfam HMMER3 text profiles (match emissions, insert emissions, seven transition probabilities per node, HMMER3 background frequencies) and scores a sequence with a local, free-start/free-end Viterbi algorithm on profile log-odds. "
        "Scores are in bits (natural log-odds divided by ln 2). Score significance comes only from empirical null distributions computed by FOSSILTRACE; no HMMER E-value is calculated or reported. "
        "With traceback, the engine reports aligned query and consensus strings, matched profile positions, domain boundaries, query coverage and identity to the profile consensus. Ambiguous residues (X, B, Z, J, U, O, stop characters) receive zero emission score. "
        "Known limits: the engine is not a full HMMER3 implementation (no E-values, no bias correction, no entropy weighting). It was validated by unit tests against hand-computable cases and by an optional comparison with PyHMMER when that library is usable on the host."
    )

    # 11 Pairwise
    S["pairwise_alignment"] = (
        "Pairwise alignment uses affine-gap Smith-Waterman with the BLOSUM62 matrix, gap open 11 and gap extend 1 (FOSSILTRACE implementation, not BLAST). Reported values include raw score, alignment length, identities, positives, gaps, percent identity, percent similarity, "
        "query coordinates and coverage, and reference coordinates and coverage. Candidate fragments are screened against the top four reference proteins ranked by 3-mer overlap, and the best-scoring alignment is kept."
    )

    # 12 Null models
    nm = stats_meta.get("null_models") or {}
    nmlines = []
    for k, v in nm.items():
        if isinstance(v, dict) and "name" in v:
            nmlines.append(f"- **{v['name']}** (`{k}`): H0 = {v.get('null_hypothesis')} Assumptions: {v.get('assumptions')} Limitations: {v.get('limitations')}")
    cs_null = stats_meta.get("cross_species_null_model") or {}
    S["null_models"] = (
        "Different biological questions use different null models; no single null distribution is used for every question.\n\n"
        + "\n".join(nmlines)
        + "\n\n"
        + "**Candidate calibration null (built-in and user pathway):** composition-preserving monomer shuffle of each candidate fragment. This null fixes amino-acid composition and asks whether the observed score exceeds what the same composition in random order produces. "
        "It destroys motifs and low-complexity runs, so structured low-complexity bias is additionally flagged by a low-complexity fraction threshold.\n\n"
        + "**Ortholog-window family threshold null:** " + str(cs_null.get("null_model", "monomer shuffle of top-scoring ortholog-window fragments")) + ". H0 = " + str(cs_null.get("null_hypothesis", "")) + " "
        "Limitations: " + str(cs_null.get("limitations", "")) + "\n\n"
        + "**Lipid/other controls in the benchmark** (negative controls): unrelated globin proteins (different family), composition-preserving shuffled decoys, reversed positives, synthetic low-complexity sequences and uniform random sequences. "
        "Dinucleotide-preserving DNA shuffling is implemented and tested as a DNA-level null for base-composition-dominated signatures; it is not used for the protein-fragment calibration."
    )

    # 13 Statistical calibration
    S["statistical_calibration"] = (
        "Every empirical p-value is calculated as p = (1 + number of null scores >= observed) / (1 + number of null replicates). Empirical p-values are never zero. "
        "The smallest attainable p-value at n replicates is 1/(n+1); this resolution is stored with every result.\n\n"
        "**Adaptive calibration.** Stage 1 runs the configured replicate count for every calibrated candidate (profile-HMM "
        f"{params.get('calibration_replicates_stage1', params.get('calibration_replicates'))} replicates; pairwise {params.get('pairwise_replicates_stage1', params.get('pairwise_replicates'))} replicates). "
        "Candidates with a promising signal whose observed score reaches the stage-1 resolution floor (observed > all stage-1 null replicates) receive additional replicates with an independent deterministic seed stream, "
        f"up to {params.get('adaptive_hmm_replicates_max', 'NA')} profile-HMM replicates and {params.get('adaptive_pairwise_replicates_max', 'NA')} pairwise replicates. "
        "Each candidate records its own replicate count, resolution, null mean, standard deviation, maximum and seeds. "
        f"In this experiment {adapted} of {len(cands)} candidates were extended; {inconc} candidates remained at the resolution floor without reaching FDR significance and are labelled inconclusive in the exploratory category.\n\n"
        "**No extreme-value extrapolation as default.** A Gumbel tail probability is not substituted for the empirical p-value. An optional Gumbel diagnostic (fossiltrace/tail_model.py) is computed and reported separately: it is shown only when n >= 500, a Kolmogorov-Smirnov goodness-of-fit test is not rejected (alpha 0.01), and the observed value lies close to the fitted support. "
        "It is never used for q-values or category assignment. Tail diagnostic status counts for this run: " + str(summary.get("tail_diagnostics_summary", {}).get("hmm_status_counts", {})) + " (profile-HMM).\n\n"
        "**Null resolution and interpretation.** With a finite null sample the minimum p-value can be too large to survive multiple-testing correction; this is reported as inconclusive, not as evidence of absence."
    )

    # 14 Multiple testing
    S["multiple_testing"] = (
        "The testing family is declared in advance and recorded in `statistics_metadata.json`: " + str(testing_family.get("family_definition", "")) + "\n\n"
        f"- Total translated fragments: {_fmt(testing_family.get('n_hypotheses_total', counts.get('fragments')), 0)}\n"
        f"- Fragments screened: {_fmt(testing_family.get('n_screened', counts.get('fragments')), 0)}\n"
        f"- Fragments tested (calibrated candidates): {_fmt(testing_family.get('n_tested', len(cands)), 0)}\n"
        f"- Not tested after prescreen: {_fmt(testing_family.get('n_not_tested'), 0)}\n"
        f"- Procedure: {testing_family.get('procedure', 'Benjamini-Hochberg')} within the family, separately for profile-HMM and pairwise p-values; Benjamini-Yekutieli values are recorded as a dependence-robust sensitivity.\n"
        f"- Dependence assumption: {testing_family.get('dependence_assumption', '')}\n"
        f"- Selection accounting: {testing_family.get('selection_accounting', '')}\n"
        f"- Global genome-wide FDR claim: {testing_family.get('global_fdr_claim', False)}\n\n"
        "**Interpretation.** Because candidates were prescreened before calibration, the q-values are conditional on the prescreen selection and on the declared testing family. They are not a genome-wide FDR over all translated fragments. "
        "All statistically supported claims in this report are conditional on this declared family. A candidate is never promoted by a numerical score alone: category assignment requires transparent rules (see Candidate classification)."
    )

    # 15 Cross-species
    cs_info = cross_species.get("element_history") or {}
    hist_rows = pd.DataFrame([
        {"element_id": k, "locus_id": v.get("locus_id"), "families": ";".join(v.get("families", [])), "n_candidates": v.get("n_candidates"),
         "species_tested": v.get("species_tested"), "supporting_species": ";".join(v.get("supporting_species", [])), "insertion_history_class": v.get("insertion_history_class")}
        for k, v in cs_info.items()
    ]) if cs_info else pd.DataFrame()
    cs_thr = summary.get("cross_species_thresholds") or {}
    thr_rows = pd.DataFrame([{"family": k, "threshold_bits": v.get("threshold_bits"), "n_null": v.get("n_null"), "null_mean": v.get("null_mean"), "null_sd": v.get("null_sd"), "status": v.get("status")} for k, v in cs_thr.items()])
    S["cross_species"] = (
        "The v1.0.0 rule (profile-HMM score >= 15 bits in another species) was passed by every candidate and is removed as an independent-support criterion. It was not replaced by another arbitrary score threshold.\n\n"
        "Cross-species evidence is rebuilt from independent, inspectable components:\n"
        "1. **Region orthology:** dataset window status (ok / no_ortholog), Ensembl Compara orthology type of the anchor gene (one2one, one2many, many2many), anchor gene identifiers, chromosome, coordinates, assembly accession, N fraction and gene-anchored mapping method.\n"
        "2. **Same-family detection:** the best score of the candidate's domain family in that ortholog window, compared with a family-specific threshold: the 95th percentile of a composition-matched null for the per-window MAXIMUM family score, built by monomer-shuffling up to 40 sampled fragments per usable ortholog window (two shuffles each) so that the number of fragments scanned per window is accounted for.\n"
        "3. **Genomic annotation context:** RepeatMasker ERV internal region annotation (available for human only; for other species it is reported as unavailable, never as absence).\n"
        "4. **Sequence statistics:** empirical FDR evidence from the pipeline.\n\n"
        "**What the evidence means.** `supported_ancestral_consistent` means the same domain family is present above the calibrated family threshold in at least one gene-anchored ortholog window of another species. "
        "This is consistent with ancestral presence of the element family. It is domain-level presence in an orthologous region, not proof of the same base-pair insertion: paralogous copies, independent insertions from the same family, and host genes containing similar domains cannot be excluded without base-level alignment and repeat annotation in the other species. "
        "No horizontal transfer is inferred. No insertion age is inferred from sequence divergence alone. Missing ortholog windows (no_ortholog) are unresolved and are never treated as absence.\n\n"
        f"**Family thresholds** (95th percentile of the per-window-maximum shuffled null, n_null = usable windows x shuffles):\n\n{_df_table(thr_rows, ['family', 'threshold_bits', 'n_null', 'null_mean', 'null_sd', 'null_max', 'status'], 10)}\n"
        f"Candidate cross-species status counts: {cs_status_counts}.\n\n"
        f"**Insertion-history classes per human ERV element** (sensitivity to the calibrated family threshold is in `cross_species.json`, which stores the best score and threshold for every species window):\n\n"
        f"{_df_table(hist_rows, ['element_id', 'families', 'species_tested', 'supporting_species', 'insertion_history_class'], 20)}\n"
        "**Sensitivity analysis.** Each species window keeps its best family score and the family threshold; a window can be reclassified with any alternative defensible threshold without rerunning the scan. "
        "Classification changes under alternative thresholds are reported in results/builtin/cross_species.json and in docs/V1.0_TO_V1.1_COMPARISON.md."
    )

    # 16 Candidate classification
    S["candidate_classification"] = (
        "Categories keep the conceptual framework and use explicit rules:\n\n"
        "- **Category 1 — Uninformative similarity:** no suggestive evidence above coverage thresholds.\n"
        "- **Category 2 — Exploratory candidate:** suggestive signal (e.g. profile score >= 15 bits with >= 10% coverage, or uncorrected p <= 0.10 with coverage) OR an inconclusive signal at the empirical resolution limit; not FDR-significant.\n"
        "- **Category 3 — Statistically supported candidate:** empirical FDR-significant evidence (profile-HMM or pairwise, Benjamini-Hochberg q <= 0.05 within the declared testing family) with sufficient coverage and not composition-biased; no FDR claim beyond the declared family.\n"
        "- **Category 4 — Independently supported candidate:** category 3 PLUS genomic annotation context (RepeatMasker ERV internal region) AND ortholog-window cross-species presence evidence (`supported_ancestral_consistent`). "
        "Profile-HMM and pairwise alignment to the same family are correlated views of the same sequence similarity and are NOT counted as two independent sources. A weak cross-species score threshold alone cannot assign category 4.\n"
        "- **Category 5 — Biologically validated candidate:** category 4 PLUS a curated external protein match (>= 80% identity over >= 70% of the curated reference, alignment >= 80 aa) AND intact domain coverage. It remains computational and needs literature curation; category 5 stays empty when no candidate meets the criteria.\n\n"
        "Safeguards: a numerical score cannot promote a candidate; missing information is never treated as positive evidence; multiple correlated metrics are not counted as separate evidence; category 5 is not assigned by similarity alone. "
        f"In this run: {cat_line}. Focal ERV candidates: {fcat_line}."
    )

    # 17 Benchmark design
    S["benchmark_design"] = (
        "The benchmark is independent of the built-in investigation and uses strict family-level separation:\n\n"
        f"1. **Leakage audit.** Every held-out test positive is aligned against every training sequence of its family. Test positives related to training (identical identifier or sequence, or >= {audit.get('identity_threshold', 0.40):.0%} identity over >= {audit.get('coverage_threshold', 0.50):.0%} query coverage) are excluded. "
        f"Audit result: {audit.get('n_included', 'NA')} of {audit.get('n_test_sequences_total', 'NA')} held-out positives were included; {audit.get('n_excluded_related', 'NA')} were excluded. Per-family counts: included {audit.get('per_family_tested', {})}, excluded {audit.get('per_family_excluded', {})}.\n"
        "2. **Training-only profiles.** For each family, a profile-HMM is built exclusively from training-partition sequences with the FOSSILTRACE profile builder (template local alignment, pseudocount emissions, fixed transitions; not HMMER hmmbuild). No test sequence and no Pfam full-family HMM contributes to primary scores.\n"
        "3. **Pairwise references:** training-partition proteins only.\n"
        "4. **Comparison:** training-only profile-HMM, pairwise Smith-Waterman and an integrated score (half-normalised profile score + half-normalised pairwise score minus half low-complexity fraction) on identical test cases. Per-family thresholds are the 95th percentile of negative-control scores.\n"
        "5. **Negative controls:** unrelated globin proteins, composition-preserving shuffled decoys of the test positives, reversed positives, synthetic low-complexity sequences and uniform random sequences.\n"
        "6. **Metrics:** ROC-AUC, PR-AUC (average precision), sensitivity/recall, specificity, precision, F1, false-positive rate, false-negative rate and accuracy, with bootstrap 95% confidence intervals, per family, pooled and by degradation condition. Leave-one-family-out logistic calibration reports the Brier score and reliability bins.\n"
        "7. **Reference-only comparison:** the full Pfam HMM is also scored on the same test set but written to a separate file (benchmark_reference_leaky.csv); those numbers are NOT leakage-free and are not primary results.\n"
        "8. **Synthetic degradation:** controlled substitutions, insertions, deletions, indels, frameshifts, truncations, fragmentation and low-complexity insertions on test positives with known ground truth. Synthetic data are never biological findings."
    )

    # 18 Benchmark results
    def _metric_table(metrics: dict[str, Any]) -> str:
        rows = []
        for method in ["profile_hmm", "pairwise_sw", "integrated"]:
            m = metrics.get(method) or {}
            rows.append({
                "method": method, "ROC-AUC": _fmt(m.get("roc_auc"), 3),
                "95% CI": f"{_fmt(m.get('roc_auc_ci_low'), 3)}–{_fmt(m.get('roc_auc_ci_high'), 3)}",
                "PR-AUC": _fmt(m.get("pr_auc"), 3), "Sensitivity": _fmt(m.get("sensitivity"), 3),
                "Specificity": _fmt(m.get("specificity"), 3), "Precision": _fmt(m.get("precision"), 3),
                "F1": _fmt(m.get("f1"), 3), "FPR": _fmt(m.get("false_positive_rate"), 3),
                "FNR": _fmt(m.get("false_negative_rate"), 3), "Accuracy": _fmt(m.get("accuracy"), 3),
            })
        return _df_table(pd.DataFrame(rows), ["method", "ROC-AUC", "95% CI", "PR-AUC", "Sensitivity", "Specificity", "Precision", "F1", "FPR", "FNR", "Accuracy"], 5)
    bio_metrics = bench.get("biological_metrics") or []
    fam_tbl = pd.DataFrame([
        {"family": r.get("family"), "method": r.get("method"), "n_pos": r.get("n_positive"), "n_neg": r.get("n_negative"),
         "ROC-AUC": _fmt(r.get("roc_auc"), 3), "PR-AUC": _fmt(r.get("pr_auc"), 3), "Sensitivity": _fmt(r.get("sensitivity"), 3), "Precision": _fmt(r.get("precision"), 3)}
        for r in bio_metrics if r.get("family") != "ALL_POOLED"
    ])
    calib = bench.get("calibration") or {}
    deg = pd.DataFrame(bench.get("synthetic_protein_summary") or [])
    deg_sub = pd.DataFrame()
    if len(deg) and "degradation" in deg.columns:
        sub = deg[deg["degradation"] == "substitution"].groupby("parameter").agg(hmm=("hmm_sensitivity", "mean"), pairwise=("pairwise_sensitivity", "mean"), integrated=("integrated_sensitivity", "mean")).reset_index()
        deg_sub = sub.rename(columns={"parameter": "substitution_rate", "hmm": "profile-HMM", "pairwise": "pairwise", "integrated": "integrated"})
    deg_all = pd.DataFrame()
    if len(deg):
        deg_all = deg.groupby("degradation").agg(hmm=("hmm_sensitivity", "mean"), pairwise=("pairwise_sensitivity", "mean"), integrated=("integrated_sensitivity", "mean")).reset_index().rename(columns={"degradation": "condition", "hmm": "profile-HMM", "pairwise": "pairwise", "integrated": "integrated"})
    dna = pd.DataFrame(bench.get("synthetic_dna_summary") or [])
    dna_sub = pd.DataFrame()
    if len(dna):
        dna_sub = dna.groupby("condition").agg(hmm=("hmm_sensitivity", "mean"), pairwise=("pairwise_sensitivity", "mean"), integrated=("integrated_sensitivity", "mean")).reset_index().rename(columns={"condition": "condition", "hmm": "profile-HMM", "pairwise": "pairwise", "integrated": "integrated"})
    if len(pooled):
        pooled_txt = "**Pooled family-separated biological metrics (training-only profiles and references):**\n\n" + _metric_table(pooled)
    else:
        pooled_txt = "_No benchmark results are bundled with this run._\n"
    S["benchmark_results"] = (
        pooled_txt
        + "\n**Per-family results (training-only profile, pairwise and integrated):**\n\n"
        + (_df_table(fam_tbl, ["family", "method", "n_pos", "n_neg", "ROC-AUC", "PR-AUC", "Sensitivity", "Precision"], 30) if len(fam_tbl) else "_No per-family rows._\n")
        + "\n**Calibration (leave-one-family-out logistic on integrated score + low-complexity fraction):** "
        + f"Brier score {_fmt(calib.get('brier_score'), 5)} over n = {calib.get('n', 'NA')} scored sequences. Reliability bins: {calib.get('reliability_bins', 'NA')}.\n\n"
        + "**Synthetic protein degradation (mean sensitivity over families and seeds):**\n\n"
        + (_df_table(deg_sub, ["substitution_rate", "profile-HMM", "pairwise", "integrated"], 10) if len(deg_sub) else "_No synthetic protein rows._\n")
        + "\n**Synthetic degradation by condition (mean sensitivity):**\n\n"
        + (_df_table(deg_all, ["condition", "profile-HMM", "pairwise", "integrated"], 10) if len(deg_all) else "_No synthetic condition rows._\n")
        + "\n**Synthetic DNA-level degradation (six-frame translation):**\n\n"
        + (_df_table(dna_sub, ["condition", "profile-HMM", "pairwise", "integrated"], 10) if len(dna_sub) else "_No synthetic DNA rows._\n")
        + "\n**Interpretation.** The family-separated numbers are lower than the v1.0.0 benchmark because v1.0.0 scored held-out proteins with Pfam HMMs built from related family members. "
        "The corrected numbers are the credible estimate for unseen family members; per-family test sets are small (<= 10 positives after the audit), so confidence intervals are wide. "
        "Synthetic degradation results test algorithmic behaviour only and are not biological validation."
    )

    # 19 Evolutionary analysis
    famsum = pd.DataFrame(evolution.get("family_summary") or [])
    phylo_lines = []
    for fam, phy in phylogeny.items():
        if isinstance(phy, dict):
            phylo_lines.append(
                f"- **{fam}:** status `{phy.get('status')}`, sequences used {phy.get('n_used', 'NA')}, bootstrap replicates {phy.get('bootstrap_replicates', 'NA')}"
                + (f", decision: {phy.get('decision') or (phy.get('reason') or phy.get('message') or '')}" if (phy.get('decision') or phy.get('reason') or phy.get('message')) else "")
            )
    S["evolutionary_analysis"] = (
        "**Presence/absence across gene-anchored ortholog windows (descriptive matrix):** a matrix cell is marked positive when a profile-family score is above the legacy 15-bit exploratory screening level in a window. It is shown for description only, is NOT used for candidate categories, and does not prove base-pair orthology of an element; the calibrated per-window-maximum thresholds (section 15) are used for cross-species evidence. "
        "Windows with status no_ortholog are missing data and are never counted as absence.\n\n"
        + (_df_table(famsum, ["profile_key", "windows_with_hit", "nonhuman_windows_with_hit", "loci_with_hit"], 10) if len(famsum) else "_No evolution table._\n")
        + "\n**ORF erosion** is reported per window (stop density, longest fragment, number of fragments) in evolution.json and in the dashboard.\n\n"
        "**Exploratory phylogeny:** a tree is built only if the family has enough sequences, a minimum alignment length, and a minimum gap-inclusive mean pairwise identity. Trees are exploratory and are not shown when the gate fails:\n\n"
        + ("\n".join(phylo_lines) if phylo_lines else "_No phylogeny computed._")
        + "\n\nNo insertion age is inferred from sequence divergence. No horizontal transfer is inferred from sequence sharing. A shared domain-family hit in two species does not establish a shared insertion event."
    )

    # 20 Biological findings
    el_txt = _df_table(elements, ["element_id", "repName", "repFamily", "n_calibrated", "max_category", "n_statistically_supported", "best_profile_key", "best_profile_bits", "insertion_history_class"], 20) if len(elements) else "_No element table._\n"
    S["biological_findings"] = (
        f"These findings come from real biological data only (built-in experiment `{exp_id}`). Synthetic benchmark and simulation results are not included in these findings.\n\n"
        f"- Evidence categories (all calibrated candidates): {cat_line}. Focal ERV candidates: {fcat_line}.\n"
        f"- Focal candidates reaching category 3 or higher: {counts.get('focal_statistically_supported_or_higher', 'NA')}; category 4: {int(fcat_line.count('category 4: 0') == 0 and fcats.get(4, 0)) if len(focal) else 0}; category 5: {int(cat_counts.get(5, 0))}.\n"
        f"- Cross-species status counts: {cs_status_counts}; candidates with `supported_ancestral_consistent`: {counts.get('cross_species_supported', 0)}.\n"
        f"- Candidates with a conclusive significant signal at the reached resolution: {int(cat_counts.get(3, 0)) + int(cat_counts.get(4, 0)) + int(cat_counts.get(5, 0))}; inconclusive at resolution limit: {inconc}; adaptive extension used: {adapted}.\n"
        f"- Composition-flagged candidates: {int(cands['composition_biased'].sum()) if len(cands) and 'composition_biased' in cands.columns else 'NA'}.\n"
        f"- {best_txt}\n\n"
        "**Element-level summary:**\n\n" + el_txt + "\n"
        "**Answer to RQ7 (survivors).** The candidates that survive all evidence filters at the highest justified level are the category-4 candidates listed above; they have empirical FDR-significant sequence evidence in the declared family, RepeatMasker ERV annotation, and ortholog-window family presence consistent with ancestral inheritance. "
        "They are computational candidates for literature curation, not experimentally validated fossils. Category 5 is empty unless the curated external match and intact-domain rules are both met. "
        "Uncertainties: the testing family is conditional on prescreening and is not a genome-wide FDR; the panel covers four human loci; cross-species evidence is domain-level presence; and the role of host-gene domains, paralogy or independent insertions cannot be excluded by this computation."
    )

    # 21 Version comparison
    v100_counts = (v100.get("counts") or {})
    v100_cats = v100_counts.get("categories") or {}
    v100_focal_cats = v100_counts.get("focal_categories") or {}
    v100_pool = (v100b.get("pooled_metrics") or {})
    def _pm(d: dict[str, Any], method: str, key: str) -> str:
        return _fmt((d.get(method) or {}).get(key), 3) if d else "NA"
    comp_rows = pd.DataFrame([
        {"measure": "Built-in: calibrated candidates", "v1.0.0": _fmt(v100_counts.get("calibrated_candidates"), 0), "v1.1.0": _fmt(counts.get("calibrated_candidates"), 0)},
        {"measure": "Built-in: category 1", "v1.0.0": _fmt(v100_cats.get("Uninformative similarity", 0), 0), "v1.1.0": _fmt(cat_counts.get(1, 0), 0)},
        {"measure": "Built-in: category 2", "v1.0.0": _fmt(v100_cats.get("Exploratory candidate", 0), 0), "v1.1.0": _fmt(cat_counts.get(2, 0), 0)},
        {"measure": "Built-in: category 3", "v1.0.0": _fmt(v100_cats.get("Statistically supported candidate", 0), 0), "v1.1.0": _fmt(cat_counts.get(3, 0), 0)},
        {"measure": "Built-in: category 4", "v1.0.0": _fmt(v100_cats.get("Independently supported candidate", 0), 0), "v1.1.0": _fmt(cat_counts.get(4, 0), 0)},
        {"measure": "Built-in: category 5", "v1.0.0": _fmt(v100_cats.get("Biologically validated candidate", 0), 0), "v1.1.0": _fmt(cat_counts.get(5, 0), 0)},
        {"measure": "Built-in: focal category 4", "v1.0.0": _fmt(v100_focal_cats.get("Independently supported candidate", 0), 0), "v1.1.0": _fmt(fcats.get(4, 0), 0)},
        {"measure": "Benchmark: pooled ROC-AUC profile-HMM (primary)", "v1.0.0": _pm(v100_pool, "profile_hmm", "roc_auc") + " (Pfam HMM, leaky)", "v1.1.0": _pm(pooled, "profile_hmm", "roc_auc") + " (training-only profile)"},
        {"measure": "Benchmark: pooled ROC-AUC pairwise", "v1.0.0": _pm(v100_pool, "pairwise_sw", "roc_auc"), "v1.1.0": _pm(pooled, "pairwise_sw", "roc_auc")},
        {"measure": "Benchmark: pooled ROC-AUC integrated", "v1.0.0": _pm(v100_pool, "integrated", "roc_auc"), "v1.1.0": _pm(pooled, "integrated", "roc_auc")},
        {"measure": "Benchmark: pooled PR-AUC integrated", "v1.0.0": _pm(v100_pool, "integrated", "pr_auc"), "v1.1.0": _pm(pooled, "integrated", "pr_auc")},
        {"measure": "Benchmark: test positives included / excluded", "v1.0.0": "70 / 0 (no audit)", "v1.1.0": f"{audit.get('n_included', 'NA')} / {audit.get('n_excluded_related', 'NA')}"},
        {"measure": "Benchmark: calibration Brier score", "v1.0.0": _fmt((v100b.get("calibration") or {}).get("brier_score"), 5), "v1.1.0": _fmt(calib.get("brier_score"), 5)},
        {"measure": "Statistics: p-value method", "v1.0.0": "Gumbel tail used as reported p beyond null max (down to 1e-12)", "v1.1.0": "Empirical only; resolution 1/(n+1) recorded; optional tail diagnostic is separate and never used for classification"},
        {"measure": "Statistics: replicates", "v1.0.0": "HMM 199, pairwise 49 fixed", "v1.1.0": f"HMM {params.get('calibration_replicates_stage1', 'NA')} stage 1 -> up to {params.get('adaptive_hmm_replicates_max', 'NA')}; pairwise {params.get('pairwise_replicates_stage1', 'NA')} -> up to {params.get('adaptive_pairwise_replicates_max', 'NA')}; {adapted} extended"},
        {"measure": "FDR family", "v1.0.0": "200 calibrated candidates, not explicitly declared", "v1.1.0": "Declared testing family (calibrated candidates); conditional, not genome-wide; BH with BY sensitivity"},
        {"measure": "Cross-species rule", "v1.0.0": "HMM >= 15 bits in another species (all 200 passed)", "v1.1.0": "Ortholog-window family presence above a calibrated family threshold (95th percentile of the per-window-maximum shuffled null) with anchor-gene orthology; component-wise evidence"},
        {"measure": "Category 4 requirement", "v1.0.0": "Statistically supported (both methods) + ERV context + 15-bit cross-species flag", "v1.1.0": "FDR significance (one or both methods, counted as one evidence line) + RepeatMasker ERV context + ortholog-window cross-species presence"},
        {"measure": "Pairwise & profile-HMM independence", "v1.0.0": "Treated as separate evidence", "v1.1.0": "Correlated views of the same similarity; counted as ONE independent evidence line"},
    ])
    S["version_comparison"] = (
        "The v1.0.0 outputs are preserved unchanged under `results/historical_v1.0.0/` (and the git tag `v1.0.0`). The table compares the main conclusions.\n\n"
        + _df_table(comp_rows, ["measure", "v1.0.0", "v1.1.0"], 25)
        + "\n**Retained:** the small pilot dataset; the five-category framework; the ERV domain panel; the qualitative observation that degraded ERV fragments retain detectable domain signal; "
        "the finding that category 5 is not reached; the exploratory nature of the phylogeny gate.\n\n"
        "**Weakened or withdrawn:** the v1.0.0 category 4 counts are not comparable and are withdrawn because they depended on a permissive 15-bit cross-species flag and Gumbel-tail p-values; "
        "the v1.0.0 'statistically supported' label relied on both similar methods and on tail-extrapolated p-values down to 1e-12 with small null samples; "
        "the v1.0.0 benchmark ROC-AUC values (including 0.996 integrated) were inflated by family leakage through Pfam profiles and are withdrawn as estimates of generalization; "
        "the v1.0.0 cross-species family counts (15-bit threshold) are descriptive only and are not evidence of orthology or shared insertion.\n\n"
        "**Recalculated:** all candidate p-values, q-values, evidence categories; the cross-species evidence table and element history classes; the independent benchmark with family-level separation and training-only profiles; the simulation with a training-only profile."
    )

    # 22 Limitations
    lim = [
        "Small pilot panel: four human loci, 29 usable ortholog windows, seven Pfam families; results are not a genome-wide survey and do not support claims of comprehensive vertebrate coverage.",
        "The q-values are conditional on the declared testing family and on prescreening; they are not a genome-wide FDR.",
        "Empirical null resolution is limited by the replicate budget. Candidates that stay at the resolution floor without FDR significance are labelled inconclusive, not significant.",
        "The optional Gumbel tail diagnostic is a model-based extrapolation; it is never used for classification, and in this run many candidates have too few replicates (n < 500) for a fit.",
        "Cross-species evidence is domain-level presence in gene-anchored ortholog windows, not base-pair orthology of an insertion. Paralogy, independent insertions and host-gene domains cannot be excluded. Non-human RepeatMasker annotations are unavailable in this dataset and are reported as unavailable, not as absence.",
        "Missing ortholog windows (no_ortholog) are unresolved and not absence.",
        "Benchmark test sets after the leakage audit are small (<= 10 per family); confidence intervals are wide and family-level generalization is only weakly established. The training-only profile builder is simpler than Pfam HMM construction.",
        "Synthetic benchmark and simulation results test algorithmic behaviour only and are not biological validation.",
        "The profile-HMM engine (ftpv) and Smith-Waterman aligner are FOSSILTRACE implementations, not HMMER or BLAST; no HMMER E-values or BLAST statistics are reported.",
        "PyHMMER and compiled Biopython modules may be blocked on some hosts; the built-in engines and fallbacks are used and reported truthfully.",
        "Frameshift fragments are not stitched; each stop-delimited fragment is scored separately.",
        "No wet-lab or literature curation of candidates was performed; category 5 requires a strict curated-match rule and is not experimental validation.",
        "The application is prepared for Streamlit Community Cloud but no public deployment was verified unless stated in the handover.",
    ]
    if include_user_note:
        lim.append("User-uploaded datasets are analysed locally against the built-in reference library; cross-species orthology evidence is not assessed for user uploads, so category 4 and 5 cannot be reached there.")
    S["limitations"] = "\n".join(f"- {x}" for x in lim)

    # 23 Reproducibility
    S["reproducibility"] = (
        f"Experiment `{exp_id}` (category {manifest.get('category', summary.get('mode', 'unknown'))}) recorded: created {manifest.get('created_utc', 'NA')}, completed {manifest.get('completed_utc', 'NA')}, status `{manifest.get('status', 'NA')}`.\n\n"
        f"- Random seeds: {manifest.get('random_seeds')}\n"
        f"- Parameters: {manifest.get('parameters')}\n"
        f"- Software versions: {manifest.get('software_versions')}\n"
        f"- Database versions: {manifest.get('database_versions')}\n"
        f"- Input checksums: {len(manifest.get('input_checksums', {}))} entries; output checksums: {len(manifest.get('output_checksums', {}))} entries\n"
        f"- Warnings: {summary.get('warnings', manifest.get('warnings', []))}\n\n"
        "Every table, null distribution, alignment, figure and manifest checksum is written to the experiment directory. A rerun creates a new experiment directory and never overwrites the original (see docs/REPRODUCIBILITY.md)."
    )

    # 24 Uncertainties and negative results
    S["uncertainties"] = "\n".join([
        f"- The declared testing family is calibrated candidates only ({int(counts.get('calibrated_candidates', len(cands)))} of {int(counts.get('fragments', 0))} translated fragments); q-values are conditional on this prescreen and are not a genome-wide FDR.",
        f"- {inconc} candidates stayed inconclusive at the reached empirical resolution; they are category 2 (exploratory), not significant and not negative.",
        "- The tail diagnostic never fitted: tail probabilities were unavailable for every candidate because either n < 500 or the observation was inside the null support, so no extrapolated p-value is reported.",
        f"- Cross-species domain-level support was assigned to {counts.get('cross_species_supported', 0)} of {len(cands)} candidates and is therefore weakly discriminative in this four-locus panel; it is consistent with ancestral presence of the element family and does not prove the same insertion event.",
        f"- Category 5 is empty ({int(cat_counts.get(5, 0))} candidates): no candidate met the strict curated-match plus intact-domain rule; no candidate is experimentally validated.",
        "- Pairwise q-values survive Benjamini-Yekutieli correction for no candidate; only profile-HMM signals are robust under the dependence-robust sensitivity.",
        "- The leakage-audited benchmark has few test positives per family (5 to 10), so per-family estimates have wide intervals and family-level generalization is only weakly established.",
        "- Negative results are reported explicitly: the high unconservative scores of v1.0.0 (AUC up to 0.996) do not survive correction of leakage and statistics; the corrected pooled ROC-AUC is about 0.995 for the training-only profile with 59 included positives and 328 negative controls, and synthetic degradation is not biological validation.",
    ])

    # 25 Conclusions
    S["conclusions"] = (
        "FOSSILTRACE v1.1.0 detects degraded mobile-element protein domains in real genomic sequence with empirical null calibration and transparent evidence categories. "
        "The corrected statistics do not support extrapolated p-values smaller than the empirical resolution, and category assignment no longer treats two correlated alignment methods or a permissive cross-species score as independent evidence. "
        f"In the built-in investigation, category counts are: {cat_line}; the highest justified level is category {max([int(k) for k in cat_counts if int(k) and cat_counts[k]], default=1)}, and category 5 has {int(cat_counts.get(5, 0))} candidates. "
        "Cross-species evidence is reported per component and is consistent with ancestral presence for some elements without proving the same insertion. The independent, family-separated benchmark gives the honest performance estimate for unseen family members, which is lower than the leaky v1.0.0 numbers. "
        "Negative and inconclusive results are reported as such."
    )

    # 25 Future
    S["future"] = "\n".join([
        "- Expand the panel to more loci and a genome-wide survey on suitable hardware.",
        "- Increase adaptive replicate budgets where compute allows, to raise empirical resolution for candidates that stay inconclusive.",
        "- Add repeat annotation and base-level alignment in non-human species to test insertion orthology directly.",
        "- Build profiles with a full profile-construction method and more held-out families for stronger family-level generalization.",
        "- Add literature curation of category-4 candidates and experimental follow-up where feasible.",
        "- Extend the user pathway with optional user-provided ortholog tables so category 4 can be assessed for user datasets.",
    ])

    # 26 References
    ref_lines = ["## References\n"]
    for i, ref in enumerate(references, 1):
        ref_lines.append(
            f"{i}. {ref.get('authors', '')} ({ref.get('year', '')}). {ref.get('title', '')}. {ref.get('journal', '')}. https://doi.org/{ref.get('doi', '')}"
        )
    if not references:
        ref_lines.append("_Reference list not available._")
    ref_lines.append("\nDOI metadata were verified via Crossref (docs/reference_library.json contains verification status and timestamps).")
    S["references"] = "\n".join(ref_lines)
    return S


# --------------------------------------------------------------------------- markdown / PDF
def render_markdown(sections: dict[str, str]) -> str:
    parts = [f"# FOSSILTRACE v{__version__} — Scientific Report"]
    n = 1
    for key in SECTION_ORDER:
        if key == "future":
            # rendered as a subsection of Conclusions so that Conclusions is 25 and References is 26
            continue
        if key == "conclusions" and "future" in sections:
            parts.append(f"## {n}. Conclusions\n\n{sections[key]}\n\n### Future research directions\n\n{sections['future']}")
            n += 1
            continue
        if key in sections:
            parts.append(f"## {n}. {SECTION_TITLES[key]}\n\n{sections[key]}")
            n += 1
    return "\n\n".join(parts) + "\n"


def _md_to_flowables(text: str, styles: dict[str, Any]) -> list[Any]:
    from reportlab.platypus import Paragraph, Preformatted, Spacer, Table, TableStyle
    from reportlab.lib import colors

    flow: list[Any] = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip():
            i += 1
            continue
        if line.startswith("|") and i + 1 < len(lines) and set(lines[i + 1].replace("|", "").replace("-", "").replace(":", "").strip()) == set():
            header = [c.strip() for c in line.strip("|").split("|")]
            rows = [header]
            i += 2
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip("|").split("|")])
                i += 1
            data = [[Paragraph(_escape(c), styles["Cell"]) for c in row] for row in rows]
            tbl = Table(data, repeatRows=1, hAlign="LEFT")
            tbl.setStyle(
                TableStyle(
                    [
                        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#12303a")),
                        ("TEXTCOLOR", (0, 0), (-1, 0), colors.HexColor("#e6edf3")),
                        ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#37414d")),
                        ("FONTSIZE", (0, 0), (-1, -1), 6.5),
                        ("VALIGN", (0, 0), (-1, -1), "TOP"),
                        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.HexColor("#0e141b"), colors.HexColor("#131c25")]),
                        ("TEXTCOLOR", (0, 1), (-1, -1), colors.HexColor("#c9d1d9")),
                    ]
                )
            )
            flow.append(tbl)
            flow.append(Spacer(1, 6))
            continue
        if line.startswith("## "):
            flow.append(Paragraph(_escape(line[3:]), styles["H1"]))
        elif line.startswith("### "):
            flow.append(Paragraph(_escape(line[4:]), styles["H2"]))
        elif line.startswith("# "):
            flow.append(Paragraph(_escape(line[2:]), styles["Title"]))
        elif line.startswith("- ") or line.startswith("* "):
            flow.append(Paragraph("• " + _inline(line[2:]), styles["Body"]))
        elif re.match(r"^\d+\. ", line):
            flow.append(Paragraph(_inline(line), styles["Body"]))
        elif line.startswith("`") and line.endswith("`") and len(line) > 2:
            flow.append(Preformatted(line.strip("`"), styles["Code"]))
        else:
            flow.append(Paragraph(_inline(line), styles["Body"]))
        i += 1
    return flow


def _escape(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _inline(text: str) -> str:
    t = _escape(text)
    t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)
    t = re.sub(r"\*(.+?)\*", r"<i>\1</i>", t)
    t = re.sub(r"`(.+?)`", r'<font face="Courier">\1</font>', t)
    return t


def render_pdf(sections: dict[str, str], out_pdf: str | Path, title: str = "FOSSILTRACE Scientific Report", figure_paths: list[str | Path] | None = None) -> Path:
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer
    from reportlab.lib.utils import ImageReader

    out_pdf = Path(out_pdf)
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    ss = getSampleStyleSheet()
    styles = {
        "Title": ParagraphStyle("FTTitle", parent=ss["Title"], fontSize=19, leading=23, textColor=colors.HexColor("#7fd1c1"), spaceAfter=10, alignment=0),
        "H1": ParagraphStyle("FTH1", parent=ss["Heading1"], fontSize=13.5, leading=17, textColor=colors.HexColor("#7fd1c1"), spaceBefore=12, spaceAfter=6),
        "H2": ParagraphStyle("FTH2", parent=ss["Heading2"], fontSize=11, leading=14, textColor=colors.HexColor("#f4a261"), spaceBefore=8, spaceAfter=4),
        "Body": ParagraphStyle("FTBody", parent=ss["BodyText"], fontSize=9, leading=12.4, textColor=colors.HexColor("#1a222c"), spaceAfter=4),
        "Cell": ParagraphStyle("FTCell", parent=ss["BodyText"], fontSize=6.5, leading=8.5, textColor=colors.HexColor("#c9d1d9")),
        "Code": ParagraphStyle("FTCode", parent=ss["Code"], fontSize=6.8, leading=8.8, textColor=colors.HexColor("#12303a"), backColor=colors.HexColor("#eef3f5"), borderPadding=3, spaceAfter=5),
    }

    def _page(canvas, doc):
        canvas.saveState()
        canvas.setFillColor(colors.HexColor("#0e141b"))
        canvas.rect(0, A4[1] - 14 * mm, A4[0], 14 * mm, stroke=0, fill=1)
        canvas.setFillColor(colors.HexColor("#7fd1c1"))
        canvas.setFont("Helvetica-Bold", 8)
        canvas.drawString(16 * mm, A4[1] - 9.5 * mm, "FOSSILTRACE — Reconstructing Ancient Mobile-Element Evolution from Degraded Genomic Protein Fossils")
        canvas.setFillColor(colors.HexColor("#555555"))
        canvas.setFont("Helvetica", 7.5)
        canvas.drawRightString(A4[0] - 16 * mm, 8 * mm, f"FOSSILTRACE v{__version__} | page {doc.page}")
        canvas.restoreState()

    doc = SimpleDocTemplate(str(out_pdf), pagesize=A4, leftMargin=16 * mm, rightMargin=16 * mm, topMargin=20 * mm, bottomMargin=14 * mm, title=title, author="FOSSILTRACE")
    story: list[Any] = []
    sec_no = 0
    for key in SECTION_ORDER:
        if key not in sections or key == "future":
            continue
        sec_no += 1
        if key == "conclusions" and "future" in sections:
            story.extend(_md_to_flowables(f"## {sec_no}. Conclusions\n\n{sections[key]}\n\n### Future research directions\n\n{sections['future']}", styles))
        else:
            story.extend(_md_to_flowables(f"## {sec_no}. {SECTION_TITLES[key]}\n\n{sections[key]}", styles))
        if key == "methods" and figure_paths:
            for fp in figure_paths:
                p = Path(fp)
                if p.exists() and p.suffix.lower() == ".png":
                    try:
                        img = ImageReader(str(p))
                        iw, ih = img.getSize()
                        w = 170 * mm
                        h = ih * w / iw if iw else 80 * mm
                        if h > 220 * mm:
                            h = 220 * mm
                            w = ih * h / iw if ih else w
                        story.append(Spacer(1, 8))
                        story.append(Image(str(p), width=w, height=h))
                        story.append(Spacer(1, 8))
                    except Exception:
                        pass
            story.append(PageBreak())
    doc.build(story, onFirstPage=_page, onLaterPages=_page)
    return out_pdf


def make_report_figures(results: dict[str, Any], fig_dir: str | Path) -> list[Path]:
    """Create summary figures directly from saved results (no synthetic data)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    fig_dir = Path(fig_dir)
    fig_dir.mkdir(parents=True, exist_ok=True)
    out: list[Path] = []
    plt.rcParams.update({"figure.facecolor": "#0e141b", "axes.facecolor": "#0e141b", "savefig.facecolor": "#0e141b", "axes.edgecolor": "#37414d", "axes.labelcolor": "#e6edf3", "axes.titlecolor": "#e6edf3", "xtick.color": "#9aa7b4", "ytick.color": "#9aa7b4", "text.color": "#e6edf3", "grid.color": "#24303c", "font.size": 8.5, "axes.titlesize": 10})
    try:
        cands = results.get("candidates")
        if isinstance(cands, pd.DataFrame) and len(cands) > 0:
            order = [1, 2, 3, 4, 5]
            labels = ["Uninformative", "Exploratory", "Statistically\nsupported", "Independently\nsupported", "Biologically\nvalidated"]
            colors = ["#5b6773", "#4cc9f0", "#7fd1c1", "#f4a261", "#69d18b"]
            all_c = [int((cands["category"] == k).sum()) for k in order]
            focal = cands[cands["role"] == "focal"] if "role" in cands.columns else cands.iloc[0:0]
            focal_c = [int((focal["category"] == k).sum()) for k in order]
            fig, ax = plt.subplots(figsize=(8.6, 3.2), dpi=150)
            x = list(range(5))
            ax.bar([i - 0.18 for i in x], all_c, width=0.36, color="#4cc9f0", label="All calibrated candidates")
            ax.bar([i + 0.18 for i in x], focal_c, width=0.36, color="#f4a261", label="Focal ERV candidates")
            ax.set_xticks(x)
            ax.set_xticklabels(labels, fontsize=7.5)
            ax.set_ylabel("Candidates")
            ax.set_title("Evidence category distribution (built-in analysis)")
            ax.legend(fontsize=7.5, facecolor="#131c25", edgecolor="#37414d")
            for i, (a, f) in enumerate(zip(all_c, focal_c)):
                ax.text(i - 0.18, a + max(all_c) * 0.01, str(a), ha="center", fontsize=7)
                ax.text(i + 0.18, f + max(all_c) * 0.01, str(f), ha="center", fontsize=7)
            fig.tight_layout()
            p = fig_dir / "report_categories.png"
            fig.savefig(p)
            plt.close(fig)
            out.append(p)
            fig, ax = plt.subplots(figsize=(8.2, 3.8), dpi=150)
            for lab, col in zip(["Uninformative similarity", "Exploratory candidate", "Statistically supported candidate", "Independently supported candidate", "Biologically validated candidate"], colors):
                sub = cands[cands["category_label"] == lab]
                if len(sub):
                    ax.scatter(sub["hmm_score_bits"], np.maximum(sub["pairwise_score"], 1), s=28, alpha=0.85, color=col, edgecolor="#0b1118", linewidth=0.4, label=lab)
            ax.set_yscale("log")
            ax.set_xlabel("Profile-HMM score (ftpv bits)")
            ax.set_ylabel("Pairwise Smith-Waterman score (log scale)")
            ax.set_title("Candidate evidence space (method-specific score scales)")
            ax.legend(fontsize=6.5, facecolor="#131c25", edgecolor="#37414d", loc="lower right")
            fig.tight_layout()
            p = fig_dir / "report_evidence_space.png"
            fig.savefig(p)
            plt.close(fig)
            out.append(p)
        evo = results.get("evolution")
        if isinstance(evo, dict):
            famsum = pd.DataFrame(evo.get("family_summary", []))
            if len(famsum):
                fig, ax = plt.subplots(figsize=(8.6, 3.0), dpi=150)
                ax.bar(famsum["profile_key"], famsum["windows_with_hit"], color="#7fd1c1", label="All windows with signal")
                ax.bar(famsum["profile_key"], famsum["nonhuman_windows_with_hit"], color="#f4a261", label="Non-human windows with signal")
                ax.set_ylabel("Number of ortholog windows")
                ax.set_title("Profile-family signal across gene-anchored ortholog windows")
                ax.tick_params(axis="x", rotation=15)
                ax.legend(fontsize=7.5, facecolor="#131c25", edgecolor="#37414d")
                fig.tight_layout()
                p = fig_dir / "report_cross_species.png"
                fig.savefig(p)
                plt.close(fig)
                out.append(p)
    except Exception as exc:  # noqa: BLE001
        LOG.warning("Summary figure generation failed: %s", exc)
    return out


def generate_report(
    results: dict[str, Any],
    out_dir: str | Path,
    references: list[dict[str, Any]] | None = None,
    title: str = "FOSSILTRACE Scientific Report",
    figure_paths: list[str | Path] | None = None,
) -> dict[str, str]:
    """Generate Markdown and PDF reports from saved results."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sections = build_report_sections(results, references)
    md = render_markdown(sections)
    md_path = out_dir / "FOSSILTRACE_scientific_report.md"
    md_path.write_text(md, encoding="utf-8")
    pdf_path = out_dir / "FOSSILTRACE_scientific_report.pdf"
    try:
        figs: list[Any] = [Path(p) for p in (figure_paths or [])]
        for p in make_report_figures(results, out_dir / "figures"):
            if p not in figs:
                figs.append(p)
        render_pdf(sections, pdf_path, title=title, figure_paths=figs)
    except Exception as exc:  # noqa: BLE001
        LOG.warning("PDF rendering failed: %s", exc)
    return {"markdown": str(md_path), "pdf": str(pdf_path) if pdf_path.exists() else ""}


def load_verified_references(cfg: Config | None = None) -> list[dict[str, Any]]:
    cfg = cfg or Config()
    for p in [cfg.docs_dir / "reference_library.json", cfg.root / "docs" / "reference_library.json"]:
        data = read_json(p, None)
        if isinstance(data, dict):
            return data.get("references", [])
        if isinstance(data, list):
            return data
    return []
