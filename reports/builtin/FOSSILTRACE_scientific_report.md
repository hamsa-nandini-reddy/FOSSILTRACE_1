# FOSSILTRACE Scientific Report

**Reconstructing Ancient Mobile-Element Evolution from Degraded Genomic Protein Fossils**

Experiment: `FT-BUILTIN-20261224-074547-3f37` — mode: `builtin_biological` — generated: 2026-12-24T08:05:01Z — FOSSILTRACE version 1.0.0

## 1. Abstract

**Background.** Vertebrate genomes contain thousands of degraded remnants of ancient mobile elements and endogenous viral elements. Most are no longer protein-coding, and their evolutionary signal survives only as fragmented, stop-interrupted homology to mobile-element protein domains such as reverse transcriptase, ribonuclease H, integrase, protease and Gag capsid.

**Objective.** Test whether degraded protein-coding remnants of ancient mobile elements can be detected in modern vertebrate genomes and distinguished from random sequence similarity using independent computational, statistical and evolutionary evidence.

**Data.** Real genomic data from human GRCh38/hg38 ERV-containing loci, gene-anchored orthologous windows from ten other vertebrates, and curated Pfam/NCBI mobile-element protein references were analysed. The built-in reference library contains 7 Pfam profile HMMs and 82 curated reference proteins.

**Methods.** Six-frame translation retained all stop-delimited fragments. Fragments were scanned with a profile-HMM engine (FOSSILTRACE ftpv profile Viterbi engine; HMMER-compatible Pfam profiles, not HMMER), compared by affine-gap Smith-Waterman alignment (BLOSUM62) against a curated reference library, and calibrated with composition-preserving shuffles. Empirical p-values used p = (1 + #null >= observed)/(1 + n), extended by an extreme-value tail fit when an observed score exceeded the null maximum. Benjamini-Hochberg FDR correction was applied to the calibrated candidate family. Evidence was classified into five categories: uninformative similarity, exploratory, statistically supported, independently supported, biologically validated.

**Results (computed, not assumed).** 10550 translated or uploaded fragments were evaluated; 200 candidates entered empirical calibration. 18 focal candidate(s) reached category 3 or higher, 18 candidate(s) reached category 4 (independently supported) and 0 reached category 5 (biologically validated). Category assignment follows explicit rules; a numerical score alone never produces a validated call.

**Conclusion.** The evidence framework separates strong mobile-element protein homology from composition-matched random similarity and shows how degradation (substitutions, truncation, frameshifting) changes detection. Claims above category 2 are limited to what the executed statistics support; limitations are listed in Section 15.


## 2. Introduction

Mobile genetic elements include endogenous retroviruses (ERVs), long terminal repeat (LTR) retrotransposons and non-LTR retrotransposons such as LINE-1. When integration occurs in the germ line, the element becomes heritable. Over time, mutations, deletions, stop codons and frameshifts erode its coding capacity. The result is a "protein fossil": sequence that no longer encodes a functional protein but may retain detectable similarity to conserved mobile-element domains.

Detection of such fossils is difficult for four reasons. First, divergence can be extreme, leaving only local or profile-level similarity. Second, retroelements are compositionally biased, so low-complexity or biased sequence can produce misleading local alignment scores. Third, reading frames are interrupted by stop codons and frameshift indels, so naive single-frame translation misses fragments. Fourth, a similarity hit is not a biological conclusion: genomic context, domain architecture and cross-species distribution provide independent evidence.

FOSSILTRACE addresses these problems with an integrated, evidence-based workflow that keeps each source of evidence separate and transparent.


## 3. Literature Review

The design draws on established work in four areas. (i) Reverse transcriptase and mobile-element protein evolution: Xiong and Eickbush (1990) classified retroelements by reverse transcriptase phylogeny; mobile-element protein domains are curated in Pfam/InterPro (Mistry et al., 2021; Blum et al., 2021) including reverse transcriptase (PF00078, PF07727), RNase H (PF00075), integrase core (PF00665) and zinc-binding (PF02022) domains, retroviral aspartyl protease (PF00077) and retroviral Gag capsid (PF00607). (ii) Endogenous viral elements and ERVs: Katzourakis and Gifford (2010), Feschotte and Gilbert (2012) and Holmes (2011) showed that vertebrate genomes contain diverse endogenous viral elements; HERV-K biology and integrity were reviewed by Lower et al. (1996) and Jern and Coffin (2008); Dewannieux et al. (2006) identified an infectious HERV-K progenitor; Feng et al. (1996) showed that LINE-1 ORF2 encodes an endonuclease required for retrotransposition. (iii) Remote homology and profile methods: profile hidden Markov models (Eddy, 1998) and HMMER (Eddy, 2011), sequence-profile iterative search (Altschul et al., 1997) and HHblits (Remmert et al., 2012) provide the methodological basis for profile-based remote homology; local alignment (Smith and Waterman, 1981; Gotoh, 1982) with BLOSUM62 (Henikoff and Henikoff, 1992) underlies pairwise comparison. (iv) Statistics of sequence similarity: Karlin and Altschul (1990) established the extreme-value statistics used for local alignment scores; composition bias affects database searches (Altschul et al., 1994; Wootton and Federhen, 1993); Benjamini and Hochberg (1995) control the false discovery rate; and Neighbor-Joining (Saitou and Nei, 1987) with bootstrap support (Felsenstein, 1985) underlies exploratory phylogenetics. Sequence resources are Ensembl (Harrison et al., 2024), UCSC Genome Browser / RepeatMasker track (Nassar et al., 2023; Tarailo-Graovac and Chen, 2009), UniProt (UniProt Consortium, 2023) and the NCBI E-utilities web service for RefSeq protein records (https://eutils.ncbi.nlm.nih.gov). All DOI-bearing references were verified through Crossref; see Section 17 and docs/reference_library.json.


## 4. Research Questions

- **RQ1.** How does evolutionary sequence degradation affect the detection of ancient mobile-element protein fossils?
- **RQ2.** Which protein domains remain recognizable after substantial sequence divergence?
- **RQ3.** How do pairwise alignment and profile-based homology methods perform on degraded protein fragments?
- **RQ4.** Can insertions, deletions, frameshifts and interrupted reading frames be incorporated into candidate detection?
- **RQ5.** How frequently do compositionally biased sequences produce misleading homology signals?
- **RQ6.** Can comparative vertebrate genomic evidence support hypotheses about the evolutionary distribution of candidate fossils?
- **RQ7.** Which candidate fragments survive independent statistical and biological validation?


## 5. Hypotheses

- **H1.** Profile-HMM scoring retains higher sensitivity than pairwise alignment at high substitution levels and on short degraded fragments, while both methods lose sensitivity as degradation increases.
- **H2.** Composition-preserving shuffles absorb most apparent similarity from biased or low-complexity sequence, so composition-adjusted empirical p-values reject such hits more often than raw scores.
- **H3.** Retaining all six reading frames, including stop-delimited fragments, allows detection of interrupted mobile-element remnants that a single-frame coding model would miss.
- **H4.** Combining profile-HMM, pairwise, genomic-context and comparative evidence separates candidates from chance similarity better than any single method.
- **H5.** Most candidate fossils in the built-in loci will remain below the stricter independent-support categories; strong evidence is expected only where ORF erosion has left recognizable domain-sized homology.


## 6. Dataset Description

**Built-in dataset.** `FOSSILTRACE_BUILTIN_v1` combines four human genomic windows from GRCh38/hg38 containing 15 RepeatMasker-annotated ERV internal regions (`-int` entries of the ERV1, ERVK and ERVL families), the full orthologous window table, and the curated reference library. Human windows: see dataset.json. Orthologous windows were obtained by gene-anchored linear mapping from Ensembl Compara orthologues of one anchor gene per locus; windows are capped at 100 kb and are approximations of synteny, not base-level alignments.

**Reference library.** 7 Pfam profiles and ? reference proteins (Pfam seed representatives and NCBI Protein/RefSeq mobile-element records). Pfam profile HMMs describe conserved domains; seed representatives provide leakage-free pairwise references for the held-out benchmark.

**Methodological source panels (benchmark only).** 70 held-out UniProt family members (10 per family) served as positive controls; 10 globin proteins, composition-preserving shuffles, reversed sequences, low-complexity sequences and uniform random sequences served as negative controls.

**Data separation.** Built-in biological data (`data/builtin`, `results/builtin`), user-uploaded data (`experiments/user/<id>`) and synthetic benchmark/simulation data (`experiments/benchmark`, `experiments/simulation`) are stored separately with independent manifests.


## 7. Data Provenance

Every bundled file is listed in `data/builtin/provenance_register.csv` and `provenance.json` with source, URL, accession/assembly, database release, retrieval timestamp, licence and SHA-256 checksum. Built-in dataset validation: True (reference library); dataset file checksums were verified during build (`fracess`—see quality control). Source releases: Ensembl release 116; UCSC hg38 (GRCh38) sequence and RepeatMasker track; Pfam profile accessions PF00078, PF07727, PF00075, PF00665, PF02022, PF00077, PF00607; UniProt CC BY 4.0; NCBI Protein/RefSeq public domain. Retained dataset limitations: gene-anchored windows are approximate, repeat annotations exist for human only, and Ensembl orthologues are unavailable for some species/locus combinations (recorded as `no_ortholog` in the window table).


## 8. Methods

1. **Sequence and annotation processing.** FASTA, GFF3 and GTF parsing with validation; GC content, N fraction, ambiguous base counts, low-complexity detection (12-residue windows, entropy < 2.2 bits or >= 60% single residue), tandem repeat scanning and coordinate-preserving helpers.
2. **Six-frame translation.** Both strands, three frames each. Stop codons split reading frames into fragments but do not discard downstream sequence. Ambiguous codons translate to X. Every fragment maps back to 0-based half-open genomic coordinates. Fragments shorter than the configured minimum (50 aa for the built-in investigation) are excluded.
3. **Reference library.** Pfam HMM profiles (PF00078 RVT_1, PF07727 RVT_2, PF00075 RNase_H, PF00665 rve, PF02022 zf-Integrase, PF00077 RVP, PF00607 Gag_p24) and reference proteins (up to 12 lowest-gap seed representatives per family plus NCBI Protein records). Validation checks checksums, duplicates and alphabet.
4. **Profile-HMM detection.** FOSSILTRACE ftpv engine: local Viterbi on Pfam match/insert emission log-odds versus the HMMER amino-acid background, affine profile transitions, free local start and end. Scores are reported in bits (raw log-odds / ln 2). The Viterbi path yields query/profile alignment coordinates and profile coverage. The engine is NOT HMMER; HMMER bit-score thresholds (e.g., Pfam GA) are therefore not used. PyHMMER is optional and was not usable on the build host (see Section 15).
5. **Pairwise detection.** Smith-Waterman local alignment with affine gaps (gap open 11, extend 1, BLOSUM62) implemented in FOSSILTRACE. A 3-mer prefilter selects up to four reference proteins per fragment. Reported: score, identities, positives, alignment length, percent identity, query/reference coverage, coordinates, algorithm and parameters.
6. **Statistical validation.** Prescreened candidates are calibrated by shuffling the query sequence while preserving amino-acid composition (default 199 profile-HMM replicates, 49 pairwise replicates; seeds derived from the master seed and fragment ID). Empirical p = (1 + #{null >= observed})/(1 + n) is always computed and never zero. If the observed score exceeds the largest null score, a Gumbel extreme-value tail is fitted to the null sample (method of moments) and reported as `gumbel_tail`, with the empirical bound retained in `hmm_p_empirical` / `pairwise_p_empirical`. Benjamini-Hochberg FDR is applied across the calibrated candidate family, separately for each method.
7. **Evidence categories.** Category 3 requires FDR-significant pairwise (q <= 0.05, query coverage >= 0.20) and FDR-significant profile-HMM (q <= 0.05, profile coverage >= 0.20) evidence. Category 4 additionally requires annotated ERV genomic context and cross-species support in a gene-anchored orthologous window. Category 5 additionally requires a curated external protein match (>= 80% identity, >= 70% reference coverage, alignment length >= 80 aa) and intact domain architecture (profile coverage >= 0.50). Category 2 covers suggestive but insufficient evidence; category 1 covers uninformative similarity.
8. **Comparative and phylogenetic analysis.** Presence/absence of profile hits per locus and species; ORF erosion metrics (stop density per kb, longest stop-delimited ORF); exploratory centre-star multiple alignment, p-distance Neighbor-Joining tree and 100-replicate column bootstrap, constructed only when at least four homologous sequences pass identity and column thresholds.


## 9. Computational Architecture

The Python package `fossiltrace` is modular: `acquisition` (provenance-tracked downloads), `genome` (parsing/validation), `translate` (six-frame engine), `references` (reference library), `hmm` (profile engine), `align` and `homology` (pairwise engine), `statistics` (null models, FDR), `candidates` (evidence framework), `evolution`, `phylogeny`, `simulation`, `benchmark`, `reporting`, `validation` (upload checks), `experiments` (manifests) and `pipeline` (shared engine for both pathways). The Streamlit dashboard (`app.py`) exposes 18 pages. External bioinformatics executables are optional and their availability is reported, never assumed.


## 10. Statistical Methodology

- **Null model.** Composition-preserving random permutation of the query fragment. This conditions on amino-acid composition, so biased or low-complexity fragments are compared with equally biased random sequences.
- **Empirical p-value estimator.** p = (1 + number of null scores >= observed) / (1 + number of replicates).
- **Tail calibration.** For observed scores beyond the null maximum, a Gumbel distribution fitted to the null sample provides resolution; both the tail p-value and the non-parametric bound are stored.
- **Multiple testing.** Benjamini-Hochberg FDR across the calibrated candidate family.
- **Two-stage design.** Only fragments passing the screening thresholds enter calibration; FDR is valid for this calibrated candidate family, not for all translated fragments. This is recorded in every manifest.
- **Assumptions.** Shuffles assume exchangeability of residue order under the null; local alignment and Viterbi scores are treated as maxima whose tail follows an extreme-value form.


## 11. Benchmark Design

Biological positive controls: 70 held-out UniProt members of the seven Pfam families, excluded from the seed reference proteins used for pairwise alignment. Negative controls: 10 unrelated globin proteins, composition-preserving shuffles, reversed sequences, low-complexity sequences and uniform random sequences. Per-family detection thresholds are the 95th percentile of negative-control scores. Metrics: ROC-AUC, PR-AUC, sensitivity, specificity, precision, recall, F1, false-positive rate and accuracy with bootstrap confidence intervals. Calibration was tested with leave-one-family-out logistic calibration (Brier score, reliability bins). Synthetic degradation (substitutions 0-70%, indels, truncation, fragmentation, DNA-level frameshifts, premature stops, six-frame translation) was run separately and is not biological validation. Note: Pfam profiles were trained on family members, so profile-HMM sensitivity on held-out members is optimistically biased; pairwise references come only from seed representatives.


## 12. Results

### 12.1 Execution summary

- Region sequences analysed: 44
- Fragments evaluated: 10550
- Profile-HMM scanned: 10550; pairwise screened: 679
- Calibrated candidates: 200
- Calibrated candidates with profile-HMM coverage >= 0.5: 28
- Category counts (all candidates): {'Independently supported candidate': 18, 'Statistically supported candidate': 44, 'Exploratory candidate': 114, 'Uninformative similarity': 24}
- Focal ERV candidates by category: {'Uninformative similarity': 24, 'Independently supported candidate': 18, 'Statistically supported candidate': 0, 'Exploratory candidate': 108}
- Engine: ftpv_profile_viterbi (FOSSILTRACE profile-HMM engine; not HMMER); elapsed: 711.36 s
- Optional external tools detected: {'blastp': False, 'blastx': False, 'tblastn': False, 'hmmsearch': False, 'mafft': False, 'pyhmmer': False}

### 12.2 Focal candidate table (top rows)

| query_id | hmm_profile | hmm_score_bits | hmm_coverage | hmm_q | pair_ref | pairwise_score | pairwise_pct_identity | pairwise_query_coverage | pairwise_q | category | category_label |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| L1_chr1_ERVK_erv3__r1_155629345_155631967 | RVT_1 | 180.55 | 0.84 | 4.65e-12 | NCBI_XP_088387518.1 | 1667 | 42.56 | 0.96 | 3.33e-12 | 4 | Independently supported candidate |
| L2_chr19_ERV1_ERVK_erv2__r2_21884163_21885894 | RVT_1 | 164.56 | 0.84 | 4.65e-12 | NCBI_XP_089185451.1 | 971 | 45.29 | 0.76 | 3.33e-12 | 4 | Independently supported candidate |
| L1_chr1_ERVK_erv3__r3_155632736_155634197 | Gag_p24 | 157.93 | 0.98 | 4.65e-12 | NCBI_XP_088387518.1 | 157 | 19.41 | 0.58 | 3.33e-12 | 4 | Independently supported candidate |
| L2_chr19_ERV1_ERVK_erv2__r1_21886669_21888355 | Gag_p24 | 144.36 | 0.98 | 4.65e-12 | NCBI_XP_088387518.1 | 166 | 21.38 | 0.45 | 3.33e-12 | 4 | Independently supported candidate |
| L1_chr1_ERVK_erv3__r2_155631930_155632905 | RVP | 140.34 | 0.99 | 4.65e-12 | RVP_VPK19_HUMAN | 531 | 100.00 | 0.31 | 3.33e-12 | 4 | Independently supported candidate |
| L2_chr19_ERV1_ERVK_erv2__r3_21883244_21884303 | rve | 112.83 | 0.93 | 4.65e-12 | NCBI_XP_088376071.1 | 592 | 39.38 | 0.95 | 3.33e-12 | 4 | Independently supported candidate |
| L2_chr19_ERV1_ERVK_erv2__r3_21886058_21886898 | RVP | 89.74 | 0.85 | 4.65e-12 | NCBI_XP_088376071.1 | 159 | 36.76 | 0.44 | 3.33e-12 | 4 | Independently supported candidate |
| L4_chrX_ERV1_erv4__r1_73261786_73262146 | RVT_1 | 72.28 | 0.57 | 4.65e-12 | NCBI_XP_031756329.1 | 117 | 29.91 | 0.97 | 2.71e-10 | 4 | Independently supported candidate |
| L3_chr4_ERV1_erv2__f2_69059903_69060146 | RVT_1 | 69.25 | 0.40 | 4.65e-12 | NCBI_XP_031756329.1 | 151 | 42.11 | 0.94 | 3.33e-12 | 4 | Independently supported candidate |
| L3_chr4_ERV1_erv2__f2_69061946_69062294 | rve | 53.62 | 0.47 | 4.65e-12 | NCBI_XP_031756329.1 | 121 | 33.75 | 0.68 | 3.33e-12 | 4 | Independently supported candidate |
| L2_chr19_ERV1_ERVK_erv1__f3_21860267_21861089 | RVP | 43.12 | 0.84 | 4.65e-12 | NCBI_XP_088376071.1 | 143 | 32.35 | 0.36 | 3.91e-12 | 4 | Independently supported candidate |
| L1_chr1_ERVK_erv6__r2_155654145_155654307 | rve | 42.50 | 0.23 | 1.62e-11 | NCBI_XP_088387518.1 | 87 | 50.00 | 0.67 | 2.79e-07 | 4 | Independently supported candidate |
| L4_chrX_ERV1_erv4__r1_73262149_73262815 | RVT_1 | 40.35 | 0.27 | 4.70e-10 | NCBI_XP_031756329.1 | 169 | 31.58 | 0.77 | 3.33e-12 | 4 | Independently supported candidate |
| L1_chr1_ERVK_erv1__r2_155624767_155625193 | RVP | 39.49 | 0.91 | 1.94e-10 | NCBI_XP_031756329.1 | 56 | 26.09 | 0.63 | 0.00 | 4 | Independently supported candidate |
| L3_chr4_ERV1_erv2__f2_69061772_69061943 | rve | 34.27 | 0.31 | 9.61e-09 | NCBI_XP_088387518.1 | 88 | 35.71 | 0.98 | 3.70e-10 | 4 | Independently supported candidate |


### 12.3 ERV element-level summary

| element_id | repName | repFamily | length_bp | n_fragments | n_calibrated | max_category | best_profile_key | best_profile_bits | profiles_detected |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| L1_chr1_ERVK_erv1 | HERV17-int | ERV1 | 2198 | 17 | 10 | 4 | RVP | 39.49 | RVP:39.5;zf-Integrase:16.7;rve:13.3;RVT_1:12.9 |
| L1_chr1_ERVK_erv2 | HERVK-int | ERVK | 1616 | 5 | 3 | 2 | zf-Integrase | 15.67 | zf-Integrase:15.7;RNase_H:14.9;rve:11.3;RVT_1:10.7 |
| L1_chr1_ERVK_erv3 | HERVK-int | ERVK | 5534 | 22 | 14 | 4 | RVT_1 | 180.55 | RVT_1:180.5;Gag_p24:157.9;RVP:140.3;RVT_2:15.8 |
| L1_chr1_ERVK_erv4 | LTR25-int | ERV1 | 1562 | 10 | 3 | 2 | rve | 15.83 | rve:15.8;Gag_p24:15.0;RVT_2:14.5;RVT_1:13.7 |
| L1_chr1_ERVK_erv5 | LTR25-int | ERV1 | 1149 | 10 | 5 | 2 | zf-Integrase | 15.55 | zf-Integrase:15.6;rve:13.3;Gag_p24:12.9;RVT_1:12.5 |
| L1_chr1_ERVK_erv6 | HERV4_I-int | ERV1 | 2213 | 18 | 9 | 4 | rve | 42.50 | rve:42.5;RNase_H:34.8;Gag_p24:19.6;RVT_1:15.1 |
| L1_chr1_ERVK_erv7 | HERV4_I-int | ERV1 | 2027 | 18 | 9 | 2 | RVP | 35.41 | RVP:35.4;zf-Integrase:18.4;RVT_1:17.4;Gag_p24:14.9 |
| L2_chr19_ERV1_ERVK_erv1 | HERVH-int | ERV1 | 4295 | 32 | 17 | 4 | RVP | 43.12 | RVP:43.1;RNase_H:31.2;RVT_1:21.4;zf-Integrase:16.7 |
| L2_chr19_ERV1_ERVK_erv2 | HERVK13-int | ERVK | 7083 | 48 | 20 | 4 | RVT_1 | 164.56 | RVT_1:164.6;Gag_p24:144.4;rve:112.8;RVP:89.7 |
| L3_chr4_ERV1_erv1 | Harlequin-int | ERV1 | 3533 | 23 | 8 | 2 | RVT_2 | 18.30 | RVT_2:18.3;rve:13.6;Gag_p24:13.4;RNase_H:12.8 |
| L3_chr4_ERV1_erv2 | HERV3-int | ERV1 | 4616 | 43 | 17 | 4 | RNase_H | 72.30 | RNase_H:72.3;RVT_1:69.3;rve:53.6;RVP:37.1 |
| L4_chrX_ERV1_erv1 | THE1A-int | ERVL-MaLR | 1575 | 13 | 6 | 2 | RVT_2 | 14.29 | RVT_2:14.3;rve:13.5;RVT_1:13.3;RVP:10.8 |
| L4_chrX_ERV1_erv2 | THE1B-int | ERVL-MaLR | 1576 | 13 | 5 | 2 | rve | 14.40 | rve:14.4;RVT_1:14.2;RVP:13.6;RVT_2:12.6 |
| L4_chrX_ERV1_erv3 | MER61-int | ERV1 | 2661 | 15 | 3 | 2 | zf-Integrase | 15.90 | zf-Integrase:15.9;RNase_H:13.9;rve:13.8;RVP:13.7 |
| L4_chrX_ERV1_erv4 | HERVI-int | ERV1 | 6593 | 44 | 21 | 4 | RVT_1 | 72.27 | RVT_1:72.3;RNase_H:58.9;rve:30.1;RVP:29.4 |


### 12.4 Domain detection across elements

Profile-family summary from the element table: the most frequently detected profile is reported below with its best score per element. Detected profiles by element: L1_chr1_ERVK_erv1: RVP:39.5;zf-Integrase:16.7;rve:13.3;RVT_1:12.9; L1_chr1_ERVK_erv2: zf-Integrase:15.7;RNase_H:14.9;rve:11.3;RVT_1:10.7; L1_chr1_ERVK_erv3: RVT_1:180.5;Gag_p24:157.9;RVP:140.3;RVT_2:15.8; L1_chr1_ERVK_erv4: rve:15.8;Gag_p24:15.0;RVT_2:14.5;RVT_1:13.7; L1_chr1_ERVK_erv5: zf-Integrase:15.6;rve:13.3;Gag_p24:12.9;RVT_1:12.5; L1_chr1_ERVK_erv6: rve:42.5;RNase_H:34.8;Gag_p24:19.6;RVT_1:15.1; L1_chr1_ERVK_erv7: RVP:35.4;zf-Integrase:18.4;RVT_1:17.4;Gag_p24:14.9; L2_chr19_ERV1_ERVK_erv1: RVP:43.1;RNase_H:31.2;RVT_1:21.4;zf-Integrase:16.7

### 12.5 Comparative vertebrate signal (RQ6)

Profile-family distribution in gene-anchored orthologous windows (profile score >= threshold in any retained fragment):

| Profile | Windows with hit | Non-human windows | Species with hit |
| --- | --- | --- | --- |
| Gag_p24 | 23 | 19 | bos_taurus, danio_rerio, gallus_gallus, gorilla_gorilla, homo_sapiens, latimeria_chalumnae, macaca_mulatta, mus_musculus |
| RNase_H | 20 | 16 | danio_rerio, gorilla_gorilla, homo_sapiens, latimeria_chalumnae, macaca_mulatta, mus_musculus, pan_troglodytes, pongo_abelii |
| RVP | 20 | 16 | bos_taurus, danio_rerio, gorilla_gorilla, homo_sapiens, latimeria_chalumnae, macaca_mulatta, mus_musculus, pan_troglodytes |
| RVT_1 | 24 | 20 | bos_taurus, danio_rerio, gallus_gallus, gorilla_gorilla, homo_sapiens, latimeria_chalumnae, macaca_mulatta, mus_musculus |
| RVT_2 | 20 | 16 | bos_taurus, danio_rerio, gorilla_gorilla, homo_sapiens, latimeria_chalumnae, macaca_mulatta, mus_musculus, pan_troglodytes |
| rve | 27 | 23 | bos_taurus, canis_lupus_familiaris, danio_rerio, gallus_gallus, gorilla_gorilla, homo_sapiens, latimeria_chalumnae, macaca_mulatta |
| zf-Integrase | 28 | 24 | bos_taurus, canis_lupus_familiaris, danio_rerio, gallus_gallus, gorilla_gorilla, homo_sapiens, latimeria_chalumnae, macaca_mulatta |

Orthologous window coverage: 29 of 44 locus-species combinations produced usable windows; the remainder are recorded as `no_ortholog` or another status in `evolution.json`.

| Locus | Species | Window (bp) | GC | Stop density / kb | Longest ORF (aa) | Profiles detected |
| --- | --- | --- | --- | --- | --- | --- |
| L1_chr1_ERVK | bos_taurus | 11439 | 0.458 | 90.6 | 211 | Gag_p24, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L1_chr1_ERVK | canis_lupus_familiaris | 5660 | 0.544 | 64.1 | 227 | rve, zf-Integrase |
| L1_chr1_ERVK | danio_rerio | 22182 | 0.378 | 121.5 | 216 | Gag_p24, RNase_H, RVT_1, RVT_2, rve, zf-Integrase |
| L1_chr1_ERVK | gallus_gallus | 5279 | 0.469 | 76.7 | 296 | Gag_p24, RVT_1, rve, zf-Integrase |
| L1_chr1_ERVK | gorilla_gorilla | 11764 | 0.460 | 88.1 | 193 | Gag_p24, RNase_H, RVP, RVT_1, rve, zf-Integrase |
| L1_chr1_ERVK | homo_sapiens | 80001 | 0.454 | 93.6 | 1459 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L1_chr1_ERVK | latimeria_chalumnae | 63519 | 0.452 | 72.6 | 2533 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L1_chr1_ERVK | macaca_mulatta | 3265 | 0.503 | 72.3 | 149 | rve, zf-Integrase |
| L1_chr1_ERVK | mus_musculus | 13750 | 0.465 | 89.6 | 624 | Gag_p24, RVT_1, rve, zf-Integrase |
| L1_chr1_ERVK | pan_troglodytes | 6030 | 0.493 | 76.3 | 211 | RVP, RVT_2, zf-Integrase |
| L1_chr1_ERVK | pongo_abelii | 100001 | 0.439 | 98.7 | 608 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L2_chr19_ERV1_ERVK | gorilla_gorilla | 60765 | 0.447 | 92.6 | 799 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L2_chr19_ERV1_ERVK | homo_sapiens | 60001 | 0.449 | 97.2 | 938 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L2_chr19_ERV1_ERVK | macaca_mulatta | 100001 | 0.404 | 109.0 | 820 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L2_chr19_ERV1_ERVK | pan_troglodytes | 100001 | 0.407 | 107.7 | 299 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L2_chr19_ERV1_ERVK | pongo_abelii | 100001 | 0.399 | 108.8 | 347 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L3_chr4_ERV1 | danio_rerio | 5881 | 0.341 | 118.9 | 350 | rve, zf-Integrase |
| L3_chr4_ERV1 | gorilla_gorilla | 10470 | 0.344 | 131.4 | 264 | Gag_p24, RNase_H, rve, zf-Integrase |
| L3_chr4_ERV1 | homo_sapiens | 60001 | 0.361 | 120.1 | 175 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L3_chr4_ERV1 | latimeria_chalumnae | 2979 | 0.387 | 116.1 | 243 | RVT_1 |
| L3_chr4_ERV1 | macaca_mulatta | 100001 | 0.359 | 120.0 | 280 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L3_chr4_ERV1 | pan_troglodytes | 100001 | 0.344 | 124.7 | 264 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |
| L3_chr4_ERV1 | pongo_abelii | 20496 | 0.351 | 124.1 | 267 | RVP, RVT_1, rve, zf-Integrase |
| L4_chrX_ERV1 | danio_rerio | 100001 | 0.385 | 113.0 | 437 | Gag_p24, RNase_H, RVP, RVT_1, RVT_2, rve, zf-Integrase |

Interpretation notes: Presence/absence is based on a profile-HMM score threshold in gene-anchored orthologous windows; it is not proof of element orthology at base-pair level. Failure to detect a profile is not proof of biological absence; divergence below the detection limit and incomplete assemblies can both cause absence. A shared hit in two species does not by itself indicate horizontal transfer or a shared integration event; phylogenetic and synteny evidence would be needed. No insertion ages are inferred from sequence divergence.

### 12.6 Exploratory phylogenetic analysis

- **RVT_1**: no tree constructed (insufficient_similarity): Mean pairwise identity 2.1% over 1480 columns is below the threshold for reliable tree construction (>= 25.0% and >= 60 columns). No tree was constructed.
- **RVT_2**: no tree constructed (insufficient_taxa): Only 0 homologous sequences of length >= 40 aa were available (minimum 4). No tree was constructed.
- **rve**: exploratory NJ tree built from 5 homologous fragments (mean pairwise identity 26.6%, alignment columns 353, bootstrap replicates 100). Newick: `((gorilla_gorilla:r3_21731705_21732593:1:0.17280,(mus_musculus:f3_102251006_102251447:4:0.45609,mus_musculus:f3_102240389_102240599:5:0.52125)100:0.28329)97:0.08640,(homo_sapiens:r3_21883244_21884303:2:0.00000,homo_sapiens:r2_21883244_21884303:3:0.00000)100:0.08640)100:0.00000;`


## 13. Discussion

**Interpretation of the executed analysis.** Of 200 calibrated candidates, 24 were uninformative, 114 exploratory, 44 statistically supported, 18 independently supported and 0 biologically validated. The strongest element-level profile signals were: L1_chr1_ERVK_erv3 (HERVK-int, best RVT_1 = 180.6 bits); L2_chr19_ERV1_ERVK_erv2 (HERVK13-int, best RVT_1 = 164.6 bits); L3_chr4_ERV1_erv2 (HERV3-int, best RNase_H = 72.3 bits). 7 profile families showed at least one non-human orthologous-window hit.

**RQ1 (degradation).** Degradation has two distinct effects: substitutions erode similarity continuously, while stop codons and frameshifts split reading frames. The six-frame engine preserves fragments downstream of stops, so degradation lowers coverage and score rather than causing all-or-nothing loss, until fragments drop below the minimum length.

**RQ2 (domains).** Reverse transcriptase (RVT_1/RVT_2), integrase (rve, zf-Integrase), RNase H, protease (RVP) and Gag capsid profiles differ in length and conservation; the element table shows which profiles remain detectable per ERV internal region. Longer, more conserved profiles tolerate more divergence than short zinc-binding modules.

**RQ3 (methods).** Profile-HMM scoring and pairwise Smith-Waterman detect overlapping but non-identical candidate sets; the integrated classification requires agreement or records the disagreement as category 2. Direct comparison of raw scores across methods is avoided; each method has its own null distribution and FDR correction. Benchmark metrics (experiments/benchmark) quantify held-out sensitivity and the synthetic degradation response.

**RQ4 (frameshifts and interrupted ORFs).** Frameshift-disrupted constructs in the synthetic benchmark are translated in all six frames and retained as separate stop-delimited fragments; detection is declared when any fragment passes the negative-control threshold. The DNA-level benchmark table reports this sensitivity. Cross-frame concatenation of fragments is not applied by default, so a reading frame broken by a frameshift may still reduce detection when each fragment becomes shorter than the profile requires.

**RQ5 (composition bias).** The null model preserves amino-acid composition. The benchmark includes shuffled, reversed, low-complexity and globin negatives; thresholds are derived from these controls so that biased sequences raise the detection threshold. The pipeline also records low-complexity fraction and entropy for every candidate, and flagged composition bias requires a higher z-score before pairwise significance is granted.

**RQ6 (comparative evidence).** Presence/absence is based on a profile-score threshold in gene-anchored orthologous windows. This supports hypotheses about distribution but does not prove element orthology at base-pair level; absence is not proof of biological absence. Relatedness of sequences is additionally assessed with an exploratory tree only when enough homologous sequences pass the identity and column thresholds.

**RQ7 (validated candidates).** No candidate met all criteria for category 5. Categories 3 and 4 denote statistically and independently supported computational candidates; they are not curated biological discoveries. Category 4 requires ERV genomic context and cross-species support in addition to FDR-significant evidence from both methods.


## 14. Alternative Explanations

For every candidate the evidence table records alternative explanations (composition bias, single-method support, interrupted reading frame, non-ERV genomic context, absence of cross-species support). Similarity to a mobile-element domain can arise from: (i) a degraded ERV or retrotransposon descendant; (ii) a domesticated host gene derived from a mobile element (e.g., co-opted envelope or Gag-like genes); (iii) a low-complexity or biased region that scores above chance without informative homology; (iv) a non-homologous sequence sharing a short motif. Only a curated external match plus intact domain architecture elevates a candidate to category 5, and even that requires literature review.


## 15. Limitations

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


## 16. Future Research

1. Execute the PyHMMER/HMMER3 backend on hosts where it is available and compare scores with ftpv.
2. Extend the dataset to genome-wide ERV annotations (Dfam, RepeatMasker full tracks) and more vertebrate orders.
3. Add cross-frame fragment stitching (joining profile hits across frameshifts) and validate it on curated pseudogenes.
4. Add DNA-level frameshift-aware alignment (e.g., translated alignment with codon gaps) as an independent method.
5. Test whether domesticated host genes co-opted from mobile elements are separated from ERV fossils by synteny and expression evidence.
6. Develop a likelihood-based null model with composition and length covariates for very short fragments.


## 17. References

1. Altschul, S. (1997). Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. *Nucleic Acids Research*. https://doi.org/10.1093/nar/25.17.3389
2. Altschul, Stephen F.; Gish, Warren; Miller, Webb; Myers, Eugene W.; Lipman, David J. (1990). Basic local alignment search tool. *Journal of Molecular Biology*. https://doi.org/10.1016/S0022-2836(05)80360-2
3. Altschul, Stephen F.; Boguski, Mark S.; Gish, Warren; Wootton, John C. (1994). Issues in searching molecular sequence databases. *Nature Genetics*. https://doi.org/10.1038/ng0294-119
4. Bateman, Alex; Martin, Maria-Jesus; Orchard, Sandra; Magrane, Michele; Ahmad, Shadab; Alpi, Emanuele; Bowler-Barnett, Emily H; Britto, Ramona; Bye-A-Jee, Hema; Cukura, Austra; Denny, Paul; Dogan, Tunca; Ebenezer, ThankGod; Fan, Jun; Garmiri, Penelope; da Costa Gonzales, Leonardo Jose; Hatton-Ellis, Emma; Hussein, Abdulrahman; Ignatchenko, Alexandr; Insana, Giuseppe; Ishtiaq, Rizwan; Joshi, Vishal; Jyothi, Dushyanth; Kandasaamy, Swaathi; Lock, Antonia; Luciani, Aurelien; Lugaric, Marija; Luo, Jie; Lussi, Yvonne; MacDougall, Alistair; Madeira, Fabio; Mahmoudy, Mahdi; Mishra, Alok; Moulang, Katie; Nightingale, Andrew; Pundir, Sangya; Qi, Guoying; Raj, Shriya; Raposo, Pedro; Rice, Daniel L; Saidi, Rabie; Santos, Rafael; Speretta, Elena; Stephenson, James; Totoo, Prabhat; Turner, Edward; Tyagi, Nidhi; Vasudev, Preethi; Warner, Kate; Watkins, Xavier; Zaru, Rossana; Zellner, Hermann; Bridge, Alan J; Aimo, Lucila; Argoud-Puy, Ghislaine; Auchincloss, Andrea H; Axelsen, Kristian B; Bansal, Parit; Baratin, Delphine; Batista Neto, Teresa M; Blatter, Marie-Claude; Bolleman, Jerven T; Boutet, Emmanuel; Breuza, Lionel; Gil, Blanca Cabrera; Casals-Casas, Cristina; Echioukh, Kamal Chikh; Coudert, Elisabeth; Cuche, Beatrice; de Castro, Edouard; Estreicher, Anne; Famiglietti, Maria L; Feuermann, Marc; Gasteiger, Elisabeth; Gaudet, Pascale; Gehant, Sebastien; Gerritsen, Vivienne; Gos, Arnaud; Gruaz, Nadine; Hulo, Chantal; Hyka-Nouspikel, Nevila; Jungo, Florence; Kerhornou, Arnaud; Le Mercier, Philippe; Lieberherr, Damien; Masson, Patrick; Morgat, Anne; Muthukrishnan, Venkatesh; Paesano, Salvo; Pedruzzi, Ivo; Pilbout, Sandrine; Pourcel, Lucille; Poux, Sylvain; Pozzato, Monica; Pruess, Manuela; Redaschi, Nicole; Rivoire, Catherine; Sigrist, Christian J A; Sonesson, Karin; Sundaram, Shyamala; Wu, Cathy H; Arighi, Cecilia N; Arminski, Leslie; Chen, Chuming; Chen, Yongxing; Huang, Hongzhan; Laiho, Kati; McGarvey, Peter; Natale, Darren A; Ross, Karen; Vinayaka, C R; Wang, Qinghua; Wang, Yuqi; Zhang, Jian (2023). UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkac1052
5. Benjamini, Yoav; Hochberg, Yosef (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society Series B: Statistical Methodology*. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
6. Birney, Ewan; Clamp, Michele; Durbin, Richard (2004). GeneWise and Genomewise. *Genome Research*. https://doi.org/10.1101/gr.1865504
7. Blum, Matthias; Chang, Hsin-Yu; Chuguransky, Sara; Grego, Tiago; Kandasaamy, Swaathi; Mitchell, Alex; Nuka, Gift; Paysan-Lafosse, Typhaine; Qureshi, Matloob; Raj, Shriya; Richardson, Lorna; Salazar, Gustavo A; Williams, Lowri; Bork, Peer; Bridge, Alan; Gough, Julian; Haft, Daniel H; Letunic, Ivica; Marchler-Bauer, Aron; Mi, Huaiyu; Natale, Darren A; Necci, Marco; Orengo, Christine A; Pandurangan, Arun P; Rivoire, Catherine; Sigrist, Christian J A; Sillitoe, Ian; Thanki, Narmada; Thomas, Paul D; Tosatto, Silvio C E; Wu, Cathy H; Bateman, Alex; Finn, Robert D (2021). The InterPro protein families and domains database: 20 years on. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkaa977
8. Crisp, Alastair; Boschetti, Chiara; Perry, Malcolm; Tunnacliffe, Alan; Micklem, Gos (2015). Expression of multiple horizontally acquired genes is a hallmark of both vertebrate and invertebrate genomes. *Genome Biology*. https://doi.org/10.1186/s13059-015-0607-3
9. Dewannieux, Marie; Harper, Francis; Richaud, Aurélien; Letzelter, Claire; Ribet, David; Pierron, Gérard; Heidmann, Thierry (2006). Identification of an infectious progenitor for the multiple-copy HERV-K human endogenous retroelements. *Genome Research*. https://doi.org/10.1101/gr.5565706
10. Eddy, S R (1998). Profile hidden Markov models.. *Bioinformatics*. https://doi.org/10.1093/bioinformatics/14.9.755
11. Eddy, Sean R. (2011). Accelerated Profile HMM Searches. *PLoS Computational Biology*. https://doi.org/10.1371/journal.pcbi.1002195
12. Edgar, R. C. (2004). MUSCLE: multiple sequence alignment with high accuracy and high throughput. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkh340
13. Felsenstein, Joseph (1985). CONFIDENCE LIMITS ON PHYLOGENIES: AN APPROACH USING THE BOOTSTRAP. *Evolution*. https://doi.org/10.1111/j.1558-5646.1985.tb00420.x
14. Feng, Qinghua; Moran, John V; Kazazian, Haig H; Boeke, Jef D (1996). Human L1 Retrotransposon Encodes a Conserved Endonuclease Required for Retrotransposition. *Cell*. https://doi.org/10.1016/S0092-8674(00)81997-2
15. Feschotte, Cédric; Gilbert, Clément (2012). Endogenous viruses: insights into viral evolution and impact on host biology. *Nature Reviews Genetics*. https://doi.org/10.1038/nrg3199
16. Gotoh, Osamu (1982). An improved algorithm for matching biological sequences. *Journal of Molecular Biology*. https://doi.org/10.1016/0022-2836(82)90398-9
17. Harrison, Peter W; Amode, M Ridwan; Austine-Orimoloye, Olanrewaju; Azov, Andrey G; Barba, Matthieu; Barnes, If; Becker, Arne; Bennett, Ruth; Berry, Andrew; Bhai, Jyothish; Bhurji, Simarpreet Kaur; Boddu, Sanjay; Branco Lins, Paulo R; Brooks, Lucy; Ramaraju, Shashank Budhanuru; Campbell, Lahcen I; Martinez, Manuel Carbajo; Charkhchi, Mehrnaz; Chougule, Kapeel; Cockburn, Alexander; Davidson, Claire; De Silva, Nishadi H; Dodiya, Kamalkumar; Donaldson, Sarah; El Houdaigui, Bilal; Naboulsi, Tamara El; Fatima, Reham; Giron, Carlos Garcia; Genez, Thiago; Grigoriadis, Dionysios; Ghattaoraya, Gurpreet S; Martinez, Jose Gonzalez; Gurbich, Tatiana A; Hardy, Matthew; Hollis, Zoe; Hourlier, Thibaut; Hunt, Toby; Kay, Mike; Kaykala, Vinay; Le, Tuan; Lemos, Diana; Lodha, Disha; Marques-Coelho, Diego; Maslen, Gareth; Merino, Gabriela Alejandra; Mirabueno, Louisse Paola; Mushtaq, Aleena; Hossain, Syed Nakib; Ogeh, Denye N; Sakthivel, Manoj Pandian; Parker, Anne; Perry, Malcolm; Piližota, Ivana; Poppleton, Daniel; Prosovetskaia, Irina; Raj, Shriya; Pérez-Silva, José G; Salam, Ahamed Imran Abdul; Saraf, Shradha; Saraiva-Agostinho, Nuno; Sheppard, Dan; Sinha, Swati; Sipos, Botond; Sitnik, Vasily; Stark, William; Steed, Emily; Suner, Marie-Marthe; Surapaneni, Likhitha; Sutinen, Kyösti; Tricomi, Francesca Floriana; Urbina-Gómez, David; Veidenberg, Andres; Walsh, Thomas A; Ware, Doreen; Wass, Elizabeth; Willhoft, Natalie L; Allen, Jamie; Alvarez-Jarreta, Jorge; Chakiachvili, Marc; Flint, Bethany; Giorgetti, Stefano; Haggerty, Leanne; Ilsley, Garth R; Keatley, Jon; Loveland, Jane E; Moore, Benjamin; Mudge, Jonathan M; Naamati, Guy; Tate, John; Trevanion, Stephen J; Winterbottom, Andrea; Frankish, Adam; Hunt, Sarah E; Cunningham, Fiona; Dyer, Sarah; Finn, Robert D; Martin, Fergal J; Yates, Andrew D (2024). Ensembl 2024. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkad1049
18. Hayward, Alexander (2017). Origin of the retroviruses: when, where, and how?. *Current Opinion in Virology*. https://doi.org/10.1016/j.coviro.2017.06.006
19. Henikoff, S; Henikoff, J G (1992). Amino acid substitution matrices from protein blocks.. *Proceedings of the National Academy of Sciences*. https://doi.org/10.1073/pnas.89.22.10915
20. Holmes, Edward C. (2011). The Evolution of Endogenous Viral Elements. *Cell Host &amp; Microbe*. https://doi.org/10.1016/j.chom.2011.09.002
21. Jern, Patric; Coffin, John M. (2008). Effects of Retroviruses on Host Genome Function. *Annual Review of Genetics*. https://doi.org/10.1146/annurev.genet.42.110807.091501
22. Karlin, S; Altschul, S F (1990). Methods for assessing the statistical significance of molecular sequence features by using general scoring schemes.. *Proceedings of the National Academy of Sciences*. https://doi.org/10.1073/pnas.87.6.2264
23. Katoh, K.; Standley, D. M. (2013). MAFFT Multiple Sequence Alignment Software Version 7: Improvements in Performance and Usability. *Molecular Biology and Evolution*. https://doi.org/10.1093/molbev/mst010
24. Katzourakis, Aris; Gifford, Robert J. (2010). Endogenous Viral Elements in Animal Genomes. *PLoS Genetics*. https://doi.org/10.1371/journal.pgen.1001191
25. Kidwell, Margaret G.; Lisch, Damon (1997). Transposable elements as sources of variation in animals and plants. *Proceedings of the National Academy of Sciences*. https://doi.org/10.1073/pnas.94.15.7704
26. Löwer, R; Löwer, J; Kurth, R (1996). The viruses in all of us: characteristics and biological significance of human endogenous retrovirus sequences.. *Proceedings of the National Academy of Sciences*. https://doi.org/10.1073/pnas.93.11.5177
27. Mistry, Jaina; Chuguransky, Sara; Williams, Lowri; Qureshi, Matloob; Salazar, Gustavo A; Sonnhammer, Erik L L; Tosatto, Silvio C E; Paladin, Lisanna; Raj, Shriya; Richardson, Lorna J; Finn, Robert D; Bateman, Alex (2021). Pfam: The protein families database in 2021. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkaa913
28. Nassar, Luis R; Barber, Galt P; Benet-Pagès, Anna; Casper, Jonathan; Clawson, Hiram; Diekhans, Mark; Fischer, Clay; Gonzalez, Jairo Navarro; Hinrichs, Angie S; Lee, Brian T; Lee, Christopher M; Muthuraman, Pranav; Nguy, Beagan; Pereira, Tiana; Nejad, Parisa; Perez, Gerardo; Raney, Brian J; Schmelter, Daniel; Speir, Matthew L; Wick, Brittney D; Zweig, Ann S; Haussler, David; Kuhn, Robert M; Haeussler, Maximilian; Kent, W James (2023). The UCSC Genome Browser database: 2023 update. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkac1072
29. Oxford University Press (OUP) (1987). The neighbor-joining method: a new method for reconstructing phylogenetic trees.. *Molecular Biology and Evolution*. https://doi.org/10.1093/oxfordjournals.molbev.a040454
30. Remmert, Michael; Biegert, Andreas; Hauser, Andreas; Söding, Johannes (2012). HHblits: lightning-fast iterative protein sequence searching by HMM-HMM alignment. *Nature Methods*. https://doi.org/10.1038/nmeth.1818
31. Smit, Arian FA (1999). Interspersed repeats and other mementos of transposable elements in mammalian genomes. *Current Opinion in Genetics &amp; Development*. https://doi.org/10.1016/S0959-437X(99)00031-3
32. Smith, T.F.; Waterman, M.S. (1981). Identification of common molecular subsequences. *Journal of Molecular Biology*. https://doi.org/10.1016/0022-2836(81)90087-5
33. Tarailo‐Graovac, Maja; Chen, Nansheng (2009). Using RepeatMasker to Identify Repetitive Elements in Genomic Sequences. *Current Protocols in Bioinformatics*. https://doi.org/10.1002/0471250953.bi0410s25
34. Wootton, John C.; Federhen, Scott (1993). Statistics of local complexity in amino acid sequences and sequence databases. *Computers &amp; Chemistry*. https://doi.org/10.1016/0097-8485(93)85006-X
35. Xiong, Y.; Eickbush, T. H. (1990). Origin and evolution of retroelements based upon their reverse transcriptase sequences.. *The EMBO Journal*. https://doi.org/10.1002/j.1460-2075.1990.tb07536.x

All entries were verified against Crossref metadata (docs/reference_library.json).
