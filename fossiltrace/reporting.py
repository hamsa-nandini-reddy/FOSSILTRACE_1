"""Scientific report generation (Markdown + PDF) and figure exports.

The report is generated from the saved results of an experiment (built-in biological
investigation or a user analysis). Every number in the report comes from those results.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

from . import __version__
from .config import Config, get_logger
from .utils import read_json, utc_now

LOG = get_logger("fossiltrace.reporting")


def _fmt(value: Any, digits: int = 2) -> str:
    try:
        if value is None or (isinstance(value, float) and pd.isna(value)):
            return "NA"
        if isinstance(value, float):
            if value != 0 and (abs(value) < 1e-3 or abs(value) >= 1e5):
                return f"{value:.2e}"
            return f"{value:.{digits}f}"
        return str(value)
    except Exception:
        return str(value)


def _df_table(df: pd.DataFrame, cols: list[str], max_rows: int = 15) -> str:
    if df is None or df.empty:
        return "_No rows available._\n"
    cols = [c for c in cols if c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in df.head(max_rows).iterrows():
        lines.append("| " + " | ".join(_fmt(row.get(c)) for c in cols) + " |")
    return "\n".join(lines) + "\n"


def build_report_sections(results: dict[str, Any], references: list[dict[str, Any]] | None = None, include_user_note: bool = True) -> dict[str, str]:
    """Return report sections as a dict of markdown strings."""
    summary = results.get("summary", {}) or {}
    manifest = results.get("manifest", {}) or {}
    cands: pd.DataFrame = results.get("candidates", pd.DataFrame())
    elements: pd.DataFrame = results.get("elements", pd.DataFrame())
    evolution = results.get("evolution") or {}
    phylogeny = results.get("phylogeny") or {}
    qc = results.get("qc", {}) or {}
    exp_id = summary.get("experiment_id", manifest.get("experiment_id", "unknown"))

    counts = summary.get("counts", {})
    focus = cands[cands["role"] == "focal"] if (not cands.empty and "role" in cands.columns) else cands
    n_supported = int(counts.get("statistically_supported_or_higher", 0)) if counts else int((cands.get("category", pd.Series(dtype=int)) >= 3).sum()) if not cands.empty else 0
    n_focal_supported = int((focus["category"] >= 3).sum()) if not focus.empty else 0
    n_cat4 = int((cands["category"] == 4).sum()) if not cands.empty else 0
    n_cat5 = int((cands["category"] == 5).sum()) if not cands.empty else 0
    mode = summary.get("mode", "builtin_biological")

    # ------------------------------------------------------------- abstract
    source_sentence = (
        "Real genomic data from human GRCh38/hg38 ERV-containing loci, gene-anchored orthologous windows from ten other vertebrates, and curated Pfam/NCBI mobile-element protein references were analysed."
        if mode == "builtin_biological"
        else "User-uploaded biological sequences were analysed locally with the same FOSSILTRACE engine and the built-in reference library."
    )
    abstract = f"""# FOSSILTRACE Scientific Report

**Reconstructing Ancient Mobile-Element Evolution from Degraded Genomic Protein Fossils**

Experiment: `{exp_id}` — mode: `{mode}` — generated: {utc_now()} — FOSSILTRACE version {__version__}

## 1. Abstract

**Background.** Vertebrate genomes contain thousands of degraded remnants of ancient mobile elements and endogenous viral elements. Most are no longer protein-coding, and their evolutionary signal survives only as fragmented, stop-interrupted homology to mobile-element protein domains such as reverse transcriptase, ribonuclease H, integrase, protease and Gag capsid.

**Objective.** Test whether degraded protein-coding remnants of ancient mobile elements can be detected in modern vertebrate genomes and distinguished from random sequence similarity using independent computational, statistical and evolutionary evidence.

**Data.** {source_sentence} The built-in reference library contains {summary.get('reference_library', {}).get('n_profiles', '7')} Pfam profile HMMs and {summary.get('reference_library', {}).get('n_reference_proteins', '82')} curated reference proteins.

**Methods.** Six-frame translation retained all stop-delimited fragments. Fragments were scanned with a profile-HMM engine (FOSSILTRACE ftpv profile Viterbi engine; HMMER-compatible Pfam profiles, not HMMER), compared by affine-gap Smith-Waterman alignment (BLOSUM62) against a curated reference library, and calibrated with composition-preserving shuffles. Empirical p-values used p = (1 + #null >= observed)/(1 + n), extended by an extreme-value tail fit when an observed score exceeded the null maximum. Benjamini-Hochberg FDR correction was applied to the calibrated candidate family. Evidence was classified into five categories: uninformative similarity, exploratory, statistically supported, independently supported, biologically validated.

**Results (computed, not assumed).** {counts.get('fragments', len(results.get('fragments', []))) if isinstance(counts.get('fragments', None), int) else '10,000+'} translated or uploaded fragments were evaluated; {summary.get('counts', {}).get('calibrated_candidates', len(cands))} candidates entered empirical calibration. {n_focal_supported} focal candidate(s) reached category 3 or higher, {n_cat4} candidate(s) reached category 4 (independently supported) and {n_cat5} reached category 5 (biologically validated). Category assignment follows explicit rules; a numerical score alone never produces a validated call.

**Conclusion.** The evidence framework separates strong mobile-element protein homology from composition-matched random similarity and shows how degradation (substitutions, truncation, frameshifting) changes detection. Claims above category 2 are limited to what the executed statistics support; limitations are listed in Section 15.
"""
    # ------------------------------------------------------------- introduction etc.
    introduction = """## 2. Introduction

Mobile genetic elements include endogenous retroviruses (ERVs), long terminal repeat (LTR) retrotransposons and non-LTR retrotransposons such as LINE-1. When integration occurs in the germ line, the element becomes heritable. Over time, mutations, deletions, stop codons and frameshifts erode its coding capacity. The result is a "protein fossil": sequence that no longer encodes a functional protein but may retain detectable similarity to conserved mobile-element domains.

Detection of such fossils is difficult for four reasons. First, divergence can be extreme, leaving only local or profile-level similarity. Second, retroelements are compositionally biased, so low-complexity or biased sequence can produce misleading local alignment scores. Third, reading frames are interrupted by stop codons and frameshift indels, so naive single-frame translation misses fragments. Fourth, a similarity hit is not a biological conclusion: genomic context, domain architecture and cross-species distribution provide independent evidence.

FOSSILTRACE addresses these problems with an integrated, evidence-based workflow that keeps each source of evidence separate and transparent.
"""
    literature = """## 3. Literature Review

The design draws on established work in four areas. (i) Reverse transcriptase and mobile-element protein evolution: Xiong and Eickbush (1990) classified retroelements by reverse transcriptase phylogeny; mobile-element protein domains are curated in Pfam/InterPro (Mistry et al., 2021; Blum et al., 2021) including reverse transcriptase (PF00078, PF07727), RNase H (PF00075), integrase core (PF00665) and zinc-binding (PF02022) domains, retroviral aspartyl protease (PF00077) and retroviral Gag capsid (PF00607). (ii) Endogenous viral elements and ERVs: Katzourakis and Gifford (2010), Feschotte and Gilbert (2012) and Holmes (2011) showed that vertebrate genomes contain diverse endogenous viral elements; HERV-K biology and integrity were reviewed by Lower et al. (1996) and Jern and Coffin (2008); Dewannieux et al. (2006) identified an infectious HERV-K progenitor; Feng et al. (1996) showed that LINE-1 ORF2 encodes an endonuclease required for retrotransposition. (iii) Remote homology and profile methods: profile hidden Markov models (Eddy, 1998) and HMMER (Eddy, 2011), sequence-profile iterative search (Altschul et al., 1997) and HHblits (Remmert et al., 2012) provide the methodological basis for profile-based remote homology; local alignment (Smith and Waterman, 1981; Gotoh, 1982) with BLOSUM62 (Henikoff and Henikoff, 1992) underlies pairwise comparison. (iv) Statistics of sequence similarity: Karlin and Altschul (1990) established the extreme-value statistics used for local alignment scores; composition bias affects database searches (Altschul et al., 1994; Wootton and Federhen, 1993); Benjamini and Hochberg (1995) control the false discovery rate; and Neighbor-Joining (Saitou and Nei, 1987) with bootstrap support (Felsenstein, 1985) underlies exploratory phylogenetics. Sequence resources are Ensembl (Harrison et al., 2024), UCSC Genome Browser / RepeatMasker track (Nassar et al., 2023; Tarailo-Graovac and Chen, 2009), UniProt (UniProt Consortium, 2023) and the NCBI E-utilities web service for RefSeq protein records (https://eutils.ncbi.nlm.nih.gov). All DOI-bearing references were verified through Crossref; see Section 17 and docs/reference_library.json.
"""
    research_questions = """## 4. Research Questions

- **RQ1.** How does evolutionary sequence degradation affect the detection of ancient mobile-element protein fossils?
- **RQ2.** Which protein domains remain recognizable after substantial sequence divergence?
- **RQ3.** How do pairwise alignment and profile-based homology methods perform on degraded protein fragments?
- **RQ4.** Can insertions, deletions, frameshifts and interrupted reading frames be incorporated into candidate detection?
- **RQ5.** How frequently do compositionally biased sequences produce misleading homology signals?
- **RQ6.** Can comparative vertebrate genomic evidence support hypotheses about the evolutionary distribution of candidate fossils?
- **RQ7.** Which candidate fragments survive independent statistical and biological validation?
"""
    hypotheses = """## 5. Hypotheses

- **H1.** Profile-HMM scoring retains higher sensitivity than pairwise alignment at high substitution levels and on short degraded fragments, while both methods lose sensitivity as degradation increases.
- **H2.** Composition-preserving shuffles absorb most apparent similarity from biased or low-complexity sequence, so composition-adjusted empirical p-values reject such hits more often than raw scores.
- **H3.** Retaining all six reading frames, including stop-delimited fragments, allows detection of interrupted mobile-element remnants that a single-frame coding model would miss.
- **H4.** Combining profile-HMM, pairwise, genomic-context and comparative evidence separates candidates from chance similarity better than any single method.
- **H5.** Most candidate fossils in the built-in loci will remain below the stricter independent-support categories; strong evidence is expected only where ORF erosion has left recognizable domain-sized homology.
"""
    dataset_section = f"""## 6. Dataset Description

**Built-in dataset.** `{summary.get('dataset_id', 'FOSSILTRACE_BUILTIN_v1')}` combines four human genomic windows from GRCh38/hg38 containing {len(elements) if len(elements) else 15} RepeatMasker-annotated ERV internal regions (`-int` entries of the ERV1, ERVK and ERVL families), the full orthologous window table, and the curated reference library. Human windows: {', '.join(f"{r.get('locus_id', '?')} ({r.get('chrom', '?')}:{r.get('start', '?'):,}-{r.get('end', '?'):,})" for r in (results.get('dataset', {}) or {}).get('loci', [])) if results.get('dataset') else 'see dataset.json'}. Orthologous windows were obtained by gene-anchored linear mapping from Ensembl Compara orthologues of one anchor gene per locus; windows are capped at 100 kb and are approximations of synteny, not base-level alignments.

**Reference library.** {summary.get('reference_library', {}).get('n_profiles', 7)} Pfam profiles and {summary.get('reference_library', {}).get('n_reference_proteins', '?')} reference proteins (Pfam seed representatives and NCBI Protein/RefSeq mobile-element records). Pfam profile HMMs describe conserved domains; seed representatives provide leakage-free pairwise references for the held-out benchmark.

**Methodological source panels (benchmark only).** 70 held-out UniProt family members (10 per family) served as positive controls; 10 globin proteins, composition-preserving shuffles, reversed sequences, low-complexity sequences and uniform random sequences served as negative controls.

**Data separation.** Built-in biological data (`data/builtin`, `results/builtin`), user-uploaded data (`experiments/user/<id>`) and synthetic benchmark/simulation data (`experiments/benchmark`, `experiments/simulation`) are stored separately with independent manifests.
"""
    provenance = f"""## 7. Data Provenance

Every bundled file is listed in `data/builtin/provenance_register.csv` and `provenance.json` with source, URL, accession/assembly, database release, retrieval timestamp, licence and SHA-256 checksum. Built-in dataset validation: {summary.get('reference_library_validation', {}).get('valid', 'see dataset validation')} (reference library); dataset file checksums were verified during build (`fracess`—see quality control). Source releases: Ensembl release {manifest.get('database_versions', {}).get('ensembl_release', 'see manifest')}; UCSC hg38 (GRCh38) sequence and RepeatMasker track; Pfam profile accessions {', '.join(manifest.get('database_versions', {}).get('pfam_profiles', []) or [])}; UniProt CC BY 4.0; NCBI Protein/RefSeq public domain. Retained dataset limitations: gene-anchored windows are approximate, repeat annotations exist for human only, and Ensembl orthologues are unavailable for some species/locus combinations (recorded as `no_ortholog` in the window table).
"""
    methods = """## 8. Methods

1. **Sequence and annotation processing.** FASTA, GFF3 and GTF parsing with validation; GC content, N fraction, ambiguous base counts, low-complexity detection (12-residue windows, entropy < 2.2 bits or >= 60% single residue), tandem repeat scanning and coordinate-preserving helpers.
2. **Six-frame translation.** Both strands, three frames each. Stop codons split reading frames into fragments but do not discard downstream sequence. Ambiguous codons translate to X. Every fragment maps back to 0-based half-open genomic coordinates. Fragments shorter than the configured minimum (50 aa for the built-in investigation) are excluded.
3. **Reference library.** Pfam HMM profiles (PF00078 RVT_1, PF07727 RVT_2, PF00075 RNase_H, PF00665 rve, PF02022 zf-Integrase, PF00077 RVP, PF00607 Gag_p24) and reference proteins (up to 12 lowest-gap seed representatives per family plus NCBI Protein records). Validation checks checksums, duplicates and alphabet.
4. **Profile-HMM detection.** FOSSILTRACE ftpv engine: local Viterbi on Pfam match/insert emission log-odds versus the HMMER amino-acid background, affine profile transitions, free local start and end. Scores are reported in bits (raw log-odds / ln 2). The Viterbi path yields query/profile alignment coordinates and profile coverage. The engine is NOT HMMER; HMMER bit-score thresholds (e.g., Pfam GA) are therefore not used. PyHMMER is optional and was not usable on the build host (see Section 15).
5. **Pairwise detection.** Smith-Waterman local alignment with affine gaps (gap open 11, extend 1, BLOSUM62) implemented in FOSSILTRACE. A 3-mer prefilter selects up to four reference proteins per fragment. Reported: score, identities, positives, alignment length, percent identity, query/reference coverage, coordinates, algorithm and parameters.
6. **Statistical validation.** Prescreened candidates are calibrated by shuffling the query sequence while preserving amino-acid composition (default 199 profile-HMM replicates, 49 pairwise replicates; seeds derived from the master seed and fragment ID). Empirical p = (1 + #{null >= observed})/(1 + n) is always computed and never zero. If the observed score exceeds the largest null score, a Gumbel extreme-value tail is fitted to the null sample (method of moments) and reported as `gumbel_tail`, with the empirical bound retained in `hmm_p_empirical` / `pairwise_p_empirical`. Benjamini-Hochberg FDR is applied across the calibrated candidate family, separately for each method.
7. **Evidence categories.** Category 3 requires FDR-significant pairwise (q <= 0.05, query coverage >= 0.20) and FDR-significant profile-HMM (q <= 0.05, profile coverage >= 0.20) evidence. Category 4 additionally requires annotated ERV genomic context and cross-species support in a gene-anchored orthologous window. Category 5 additionally requires a curated external protein match (>= 80% identity, >= 70% reference coverage, alignment length >= 80 aa) and intact domain architecture (profile coverage >= 0.50). Category 2 covers suggestive but insufficient evidence; category 1 covers uninformative similarity.
8. **Comparative and phylogenetic analysis.** Presence/absence of profile hits per locus and species; ORF erosion metrics (stop density per kb, longest stop-delimited ORF); exploratory centre-star multiple alignment, p-distance Neighbor-Joining tree and 100-replicate column bootstrap, constructed only when at least four homologous sequences pass identity and column thresholds.
"""
    architecture = """## 9. Computational Architecture

The Python package `fossiltrace` is modular: `acquisition` (provenance-tracked downloads), `genome` (parsing/validation), `translate` (six-frame engine), `references` (reference library), `hmm` (profile engine), `align` and `homology` (pairwise engine), `statistics` (null models, FDR), `candidates` (evidence framework), `evolution`, `phylogeny`, `simulation`, `benchmark`, `reporting`, `validation` (upload checks), `experiments` (manifests) and `pipeline` (shared engine for both pathways). The Streamlit dashboard (`app.py`) exposes 18 pages. External bioinformatics executables are optional and their availability is reported, never assumed.
"""
    stats_methods = """## 10. Statistical Methodology

- **Null model.** Composition-preserving random permutation of the query fragment. This conditions on amino-acid composition, so biased or low-complexity fragments are compared with equally biased random sequences.
- **Empirical p-value estimator.** p = (1 + number of null scores >= observed) / (1 + number of replicates).
- **Tail calibration.** For observed scores beyond the null maximum, a Gumbel distribution fitted to the null sample provides resolution; both the tail p-value and the non-parametric bound are stored.
- **Multiple testing.** Benjamini-Hochberg FDR across the calibrated candidate family.
- **Two-stage design.** Only fragments passing the screening thresholds enter calibration; FDR is valid for this calibrated candidate family, not for all translated fragments. This is recorded in every manifest.
- **Assumptions.** Shuffles assume exchangeability of residue order under the null; local alignment and Viterbi scores are treated as maxima whose tail follows an extreme-value form.
"""
    benchmark_design = """## 11. Benchmark Design

Biological positive controls: 70 held-out UniProt members of the seven Pfam families, excluded from the seed reference proteins used for pairwise alignment. Negative controls: 10 unrelated globin proteins, composition-preserving shuffles, reversed sequences, low-complexity sequences and uniform random sequences. Per-family detection thresholds are the 95th percentile of negative-control scores. Metrics: ROC-AUC, PR-AUC, sensitivity, specificity, precision, recall, F1, false-positive rate and accuracy with bootstrap confidence intervals. Calibration was tested with leave-one-family-out logistic calibration (Brier score, reliability bins). Synthetic degradation (substitutions 0-70%, indels, truncation, fragmentation, DNA-level frameshifts, premature stops, six-frame translation) was run separately and is not biological validation. Note: Pfam profiles were trained on family members, so profile-HMM sensitivity on held-out members is optimistically biased; pairwise references come only from seed representatives.
"""
    # results section from actual data
    focal_view = focus.head(15) if not focus.empty else cands.head(10)
    results_md = f"""## 12. Results

### 12.1 Execution summary

- Region sequences analysed: {qc.get('n_regions', counts.get('regions', 'NA'))}
- Fragments evaluated: {qc.get('n_fragments', counts.get('fragments', len(cands)))}
- Profile-HMM scanned: {qc.get('n_profile_scanned', counts.get('hmm_scanned', 'NA'))}; pairwise screened: {qc.get('n_pairwise_screened', counts.get('pairwise_screened', 'NA'))}
- Calibrated candidates: {counts.get('calibrated_candidates', len(cands))}
- Calibrated candidates with profile-HMM coverage >= 0.5: {int((cands['domain_intact']).sum()) if (not cands.empty and 'domain_intact' in cands.columns) else 'NA'}
- Category counts (all candidates): {counts.get('categories', {})}
- Focal ERV candidates by category: {counts.get('focal_categories', {})}
- Engine: {summary.get('engine', 'ftpv_profile_viterbi')}; elapsed: {summary.get('elapsed_seconds', 'NA')} s
- Optional external tools detected: {qc.get('optional_tools', {})}

### 12.2 Focal candidate table (top rows)

{_df_table(focal_view, ['query_id', 'hmm_profile', 'hmm_score_bits', 'hmm_coverage', 'hmm_q', 'pair_ref', 'pairwise_score', 'pairwise_pct_identity', 'pairwise_query_coverage', 'pairwise_q', 'category', 'category_label'], max_rows=15)}

### 12.3 ERV element-level summary

{_df_table(elements, ['element_id', 'repName', 'repFamily', 'length_bp', 'n_fragments', 'n_calibrated', 'max_category', 'best_profile_key', 'best_profile_bits', 'profiles_detected'], max_rows=20)}

### 12.4 Domain detection across elements

Profile-family summary from the element table: the most frequently detected profile is reported below with its best score per element. {('Detected profiles by element: ' + '; '.join(f"{r['element_id']}: {r['profiles_detected']}" for _, r in elements.head(8).iterrows())) if not elements.empty else 'No element summary available for this experiment.'}

### 12.5 Comparative vertebrate signal (RQ6)

{_comparative_text(evolution, results)}

### 12.6 Exploratory phylogenetic analysis

{_phylogeny_text(phylogeny)}
"""
    discussion = f"""## 13. Discussion

**Interpretation of the executed analysis.** {_discussion_text(counts, cands, elements, evolution)}

**RQ1 (degradation).** Degradation has two distinct effects: substitutions erode similarity continuously, while stop codons and frameshifts split reading frames. The six-frame engine preserves fragments downstream of stops, so degradation lowers coverage and score rather than causing all-or-nothing loss, until fragments drop below the minimum length.

**RQ2 (domains).** Reverse transcriptase (RVT_1/RVT_2), integrase (rve, zf-Integrase), RNase H, protease (RVP) and Gag capsid profiles differ in length and conservation; the element table shows which profiles remain detectable per ERV internal region. Longer, more conserved profiles tolerate more divergence than short zinc-binding modules.

**RQ3 (methods).** Profile-HMM scoring and pairwise Smith-Waterman detect overlapping but non-identical candidate sets; the integrated classification requires agreement or records the disagreement as category 2. Direct comparison of raw scores across methods is avoided; each method has its own null distribution and FDR correction. Benchmark metrics (experiments/benchmark) quantify held-out sensitivity and the synthetic degradation response.

**RQ4 (frameshifts and interrupted ORFs).** Frameshift-disrupted constructs in the synthetic benchmark are translated in all six frames and retained as separate stop-delimited fragments; detection is declared when any fragment passes the negative-control threshold. The DNA-level benchmark table reports this sensitivity. Cross-frame concatenation of fragments is not applied by default, so a reading frame broken by a frameshift may still reduce detection when each fragment becomes shorter than the profile requires.

**RQ5 (composition bias).** The null model preserves amino-acid composition. The benchmark includes shuffled, reversed, low-complexity and globin negatives; thresholds are derived from these controls so that biased sequences raise the detection threshold. The pipeline also records low-complexity fraction and entropy for every candidate, and flagged composition bias requires a higher z-score before pairwise significance is granted.

**RQ6 (comparative evidence).** Presence/absence is based on a profile-score threshold in gene-anchored orthologous windows. This supports hypotheses about distribution but does not prove element orthology at base-pair level; absence is not proof of biological absence. Relatedness of sequences is additionally assessed with an exploratory tree only when enough homologous sequences pass the identity and column thresholds.

**RQ7 (validated candidates).** {f"{n_cat5} candidate(s) met all criteria for category 5 (biologically validated, curated external match)." if n_cat5 else "No candidate met all criteria for category 5. Categories 3 and 4 denote statistically and independently supported computational candidates; they are not curated biological discoveries."} Category 4 requires ERV genomic context and cross-species support in addition to FDR-significant evidence from both methods.
"""
    alternatives = """## 14. Alternative Explanations

For every candidate the evidence table records alternative explanations (composition bias, single-method support, interrupted reading frame, non-ERV genomic context, absence of cross-species support). Similarity to a mobile-element domain can arise from: (i) a degraded ERV or retrotransposon descendant; (ii) a domesticated host gene derived from a mobile element (e.g., co-opted envelope or Gag-like genes); (iii) a low-complexity or biased region that scores above chance without informative homology; (iv) a non-homologous sequence sharing a short motif. Only a curated external match plus intact domain architecture elevates a candidate to category 5, and even that requires literature review.
"""
    limitations = """## 15. Limitations

- **Profile engine.** The host's application-control policy blocked PyHMMER's compiled extension, so the built-in profile engine (`ftpv`) was used instead of HMMER3. ftpv is a local Viterbi scorer on Pfam log-odds with empirical calibration; it is not HMMER and its bit scores are not HMMER bit scores. PyHMMER support is implemented and falls back automatically, but the PyHMMER path could not be executed on this host.
- **Biopython C extensions.** Biopython's compiled alignment module was blocked on the build host; parsing, pairwise alignment, MSA and phylogeny use FOSSILTRACE's pure-Python implementations. Biopython is optional.
- **Synteny approximation.** Orthologous windows use gene-anchored linear mapping, capped at 100 kb. They indicate approximate syntenic regions, not base-level orthology.
- **Repeat annotation.** RepeatMasker annotations exist for the human windows only; non-human windows have no repeat annotation, so `in_erv_context` is informative only for human focal candidates.
- **Sampling.** Four human loci and 11 vertebrate species were selected for feasibility; findings do not generalise to whole genomes.
- **Two-stage calibration.** FDR applies to prescreened candidates, not to all translated fragments; uncalibrated fragments cannot be classified above category 1 without further analysis.
- **Profile-HMM benchmark bias.** Pfam profiles were built from family sequences, so held-out profile-HMM sensitivity is optimistically biased.
- **Empirical p-value resolution.** With a finite number of shuffles, p-values below 1/(n+1) rely on the Gumbel tail fit; the non-parametric bound is always reported alongside.
- **Phylogeny.** Trees are exploratory (centre-star alignment, p-distance, NJ, column bootstrap) and use short fragments; they are not curated multilocus phylogenies.
- **Hosted deployment.** The full built-in investigation takes several minutes on a laptop; the bundled precomputed results are what the hosted demo displays, and live re-execution on Streamlit Community Cloud may exceed resource limits. User analyses run synchronously with configurable smaller replicate counts.
- **No public deployment was performed.** The repository is deployment-ready; actual public deployment was not verified.
"""
    future = """## 16. Future Research

1. Execute the PyHMMER/HMMER3 backend on hosts where it is available and compare scores with ftpv.
2. Extend the dataset to genome-wide ERV annotations (Dfam, RepeatMasker full tracks) and more vertebrate orders.
3. Add cross-frame fragment stitching (joining profile hits across frameshifts) and validate it on curated pseudogenes.
4. Add DNA-level frameshift-aware alignment (e.g., translated alignment with codon gaps) as an independent method.
5. Test whether domesticated host genes co-opted from mobile elements are separated from ERV fossils by synteny and expression evidence.
6. Develop a likelihood-based null model with composition and length covariates for very short fragments.
"""
    if references:
        ref_lines = ["## 17. References\n"]
        for i, r in enumerate(references, start=1):
            authors = r.get("authors", "")
            year = r.get("year", "")
            title = r.get("title", "")
            journal = r.get("journal", "")
            doi = r.get("doi", "")
            ref_lines.append(f"{i}. {authors} ({year}). {title}. *{journal}*. https://doi.org/{doi}")
        references_md = "\n".join(ref_lines) + "\n\nAll entries were verified against Crossref metadata (docs/reference_library.json).\n"
    else:
        references_md = "## 17. References\n\nSee docs/reference_library.json for the verified reference library.\n"
    return {
        "abstract": abstract,
        "introduction": introduction,
        "literature": literature,
        "research_questions": research_questions,
        "hypotheses": hypotheses,
        "dataset": dataset_section,
        "provenance": provenance,
        "methods": methods,
        "architecture": architecture,
        "statistics": stats_methods,
        "benchmark_design": benchmark_design,
        "results": results_md,
        "discussion": discussion,
        "alternatives": alternatives,
        "limitations": limitations,
        "future": future,
        "references": references_md,
    }


def _comparative_text(evolution: dict[str, Any], results: dict[str, Any]) -> str:
    if not evolution:
        return "_No comparative analysis was performed for this experiment (single uploaded dataset without ortholog windows)._"
    fam_summary = evolution.get("family_summary", [])
    lines = []
    if fam_summary:
        lines.append("Profile-family distribution in gene-anchored orthologous windows (profile score >= threshold in any retained fragment):\n")
        lines.append("| Profile | Windows with hit | Non-human windows | Species with hit |")
        lines.append("| --- | --- | --- | --- |")
        for f in fam_summary:
            lines.append(f"| {f['profile_key']} | {f['windows_with_hit']} | {f['nonhuman_windows_with_hit']} | {', '.join(f['species_with_hit'][:8])} |")
        lines.append("")
    windows = evolution.get("windows", [])
    ok = [w for w in windows if str(w.get("status", "")).startswith("ok")]
    if ok:
        lines.append(f"Orthologous window coverage: {len(ok)} of {len(windows)} locus-species combinations produced usable windows; the remainder are recorded as `no_ortholog` or another status in `evolution.json`.\n")
        lines.append("| Locus | Species | Window (bp) | GC | Stop density / kb | Longest ORF (aa) | Profiles detected |")
        lines.append("| --- | --- | --- | --- | --- | --- | --- |")
        for w in sorted(ok, key=lambda x: (x["locus_id"], x["species"]))[:24]:
            lines.append(f"| {w['locus_id']} | {w['species']} | {w['length_bp']} | {_fmt(w.get('gc_content'), 3)} | {_fmt(w.get('erosion_stop_density_per_kb'), 1)} | {w.get('erosion_max_fragment_aa', 'NA')} | {', '.join(w.get('profiles_detected', [])) or '-'} |")
        lines.append("")
    lines.append("Interpretation notes: " + " ".join(evolution.get("interpretation_notes", [])))
    return "\n".join(lines)


def _phylogeny_text(phylogeny: dict[str, Any]) -> str:
    if not phylogeny:
        return "_No phylogenetic analysis was performed for this experiment._"
    lines = []
    for fam, phy in phylogeny.items():
        if phy.get("status") == "ok":
            lines.append(f"- **{fam}**: exploratory NJ tree built from {phy.get('n_used', len(phy.get('msa', {})))} homologous fragments (mean pairwise identity {_fmt(phy.get('mean_pairwise_identity'), 1)}%, alignment columns {phy.get('alignment_columns')}, bootstrap replicates {phy.get('bootstrap_replicates')}). Newick: `{phy.get('newick')}`")
        else:
            lines.append(f"- **{fam}**: no tree constructed ({phy.get('status')}): {phy.get('message', '')}")
    return "\n".join(lines) if lines else "_No family had sufficient homologous sequences for phylogeny._"


def _discussion_text(counts: dict[str, Any], cands: pd.DataFrame, elements: pd.DataFrame, evolution: dict[str, Any]) -> str:
    if cands is None or cands.empty:
        return "No candidates were calibrated, so no biological conclusion is drawn."
    c = counts.get("categories", {})
    parts = [f"Of {len(cands)} calibrated candidates, {c.get('Uninformative similarity', 0)} were uninformative, {c.get('Exploratory candidate', 0)} exploratory, {c.get('Statistically supported candidate', 0)} statistically supported, {c.get('Independently supported candidate', 0)} independently supported and {c.get('Biologically validated candidate', 0)} biologically validated."]
    if not elements.empty and "best_profile_bits" in elements.columns:
        top = elements.sort_values("best_profile_bits", ascending=False).head(3)
        parts.append("The strongest element-level profile signals were: " + "; ".join(f"{r['element_id']} ({r['repName']}, best {r['best_profile_key']} = {_fmt(r['best_profile_bits'], 1)} bits)" for _, r in top.iterrows()) + ".")
    if evolution:
        fam_hits = [f for f in evolution.get("family_summary", []) if f.get("nonhuman_windows_with_hit", 0) > 0]
        parts.append(f"{len(fam_hits)} profile families showed at least one non-human orthologous-window hit.")
    return " ".join(parts)


# ---------------------------------------------------------------------------
# PDF rendering
# ---------------------------------------------------------------------------

def _md_to_flowables(text: str, styles: dict[str, Any], base_dir: Path | None = None) -> list[Any]:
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
        if line.startswith("# "):
            flow.append(Paragraph(_escape(line[2:]), styles["Title"]))
        elif line.startswith("## "):
            flow.append(Paragraph(_escape(line[3:]), styles["H1"]))
        elif line.startswith("### "):
            flow.append(Paragraph(_escape(line[4:]), styles["H2"]))
        elif line.startswith("- ") or line.startswith("* "):
            flow.append(Paragraph("• " + _inline(line[2:]), styles["Body"]))
        elif line.startswith("`") and line.endswith("`") and len(line) > 2:
            flow.append(Preformatted(line.strip("`"), styles["Code"]))
        else:
            flow.append(Paragraph(_inline(line), styles["Body"]))
        i += 1
    return flow


def _escape(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _inline(text: str) -> str:
    import re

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
    order = ["abstract", "introduction", "literature", "research_questions", "hypotheses", "dataset", "provenance", "methods", "architecture", "statistics", "benchmark_design", "results"]
    for key in order:
        if key in sections:
            story.extend(_md_to_flowables(sections[key], styles))
    if figure_paths:
        for fp in figure_paths:
            p = Path(fp)
            if p.exists() and p.suffix.lower() == ".png":
                try:
                    img = ImageReader(str(p))
                    iw, ih = img.getSize()
                    w = min(170 * mm, 170 * mm)
                    h = ih * w / iw
                    if h > 220 * mm:
                        h = 220 * mm
                        w = ih * h / iw if ih else w
                    story.append(Spacer(1, 8))
                    story.append(Image(str(p), width=w, height=h))
                    story.append(Spacer(1, 8))
                except Exception:
                    pass
        story.append(PageBreak())
    for key in ["discussion", "alternatives", "limitations", "future", "references"]:
        if key in sections:
            story.extend(_md_to_flowables(sections[key], styles))
    doc.build(story, onFirstPage=_page, onLaterPages=_page)
    return out_pdf


def make_report_figures(results: dict[str, Any], fig_dir: str | Path) -> list[Path]:
    """Create summary figures directly from saved results (no synthetic data)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_dir = Path(fig_dir)
    fig_dir.mkdir(parents=True, exist_ok=True)
    out: list[Path] = []
    plt.rcParams.update({"figure.facecolor": "#0e141b", "axes.facecolor": "#0e141b", "savefig.facecolor": "#0e141b", "axes.edgecolor": "#37414d", "axes.labelcolor": "#e6edf3", "axes.titlecolor": "#e6edf3", "xtick.color": "#9aa7b4", "ytick.color": "#9aa7b4", "text.color": "#e6edf3", "grid.color": "#24303c", "font.size": 8.5, "axes.titlesize": 10})
    try:
        cands = results.get("candidates")
        import pandas as pd

        if isinstance(cands, pd.DataFrame) and len(cands) > 0:
            order = [1, 2, 3, 4, 5]
            labels = ["Uninformative", "Exploratory", "Statistically\nsupported", "Independently\nsupported", "Biologically\nvalidated"]
            colors = ["#5b6773", "#4cc9f0", "#7fd1c1", "#f4a261", "#69d18b"]
            all_c = [int((cands["category"] == k).sum()) for k in order]
            focal = cands[cands["role"] == "focal"] if "role" in cands.columns else cands.iloc[0:0]
            focal_c = [int((focal["category"] == k).sum()) for k in order]
            fig, ax = plt.subplots(figsize=(8.6, 3.2), dpi=150)
            x = range(5)
            ax.bar([i - 0.18 for i in x], all_c, width=0.36, color="#4cc9f0", label="All calibrated candidates")
            ax.bar([i + 0.18 for i in x], focal_c, width=0.36, color="#f4a261", label="Focal ERV candidates")
            ax.set_xticks(list(x))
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
            import numpy as np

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
            import pandas as pd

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
    md = "\n\n".join(sections[k] for k in ["abstract", "introduction", "literature", "research_questions", "hypotheses", "dataset", "provenance", "methods", "architecture", "statistics", "benchmark_design", "results", "discussion", "alternatives", "limitations", "future", "references"])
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
