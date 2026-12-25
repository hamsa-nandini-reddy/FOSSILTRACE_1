# FOSSILTRACE v1.1.0 — Scientific Report

## 1. Abstract

# 1.1.0 report — FT-BUILTIN-20261225-070429-64f7

FOSSILTRACE searches real vertebrate genomic sequence for degraded protein-coding remnants of mobile elements. This report is generated from saved experiment outputs of the built-in investigation (experiment `FT-BUILTIN-20261225-070429-64f7`, FOSSILTRACE v1.1.0). The analysis translated 10,550 (n = 10550) stop-delimited protein fragments from 44 genomic regions, scanned all fragments with a profile-HMM engine and 679 fragments with pairwise Smith-Waterman alignment, and calibrated 200 candidates with empirical, composition-preserving null distributions. Candidate evidence categories: category 1: 21, category 2: 73, category 3: 52, category 4: 54, category 5: 0. Focal ERV candidates: category 1: 21, category 2: 73, category 3: 2, category 4: 54, category 5: 0. Empirical p-values use only p = (1 + #null >= observed)/(1 + n replicates); no extrapolated tail probability replaces an empirical p-value, and no candidate is called biologically validated unless a strict curated external match rule is met. The corrected analysis shows that 112 candidates required adaptive replicate extension, 5 candidates stayed inconclusive at the reached resolution, and category 5 contains 0 candidates. Synthetic benchmark and simulation results are reported separately and are never biological findings.

## 2. Research question

Can degraded protein-coding remnants of ancient mobile elements in vertebrate genomes be detected, located and statistically evaluated from real genomic sequence, and which evidence levels are justified by computation alone?

The investigation addresses seven questions: RQ1 degradation (do degraded remnants keep detectable domain signal?); RQ2 domains (which protein domains stay recognisable?); RQ3 methods (how do profile-HMM and pairwise alignment compare on degraded fragments?); RQ4 frameshifts and indels (does six-frame fragment retention detect disrupted coding sequence?); RQ5 composition bias (are signals explained by composition?); RQ6 comparative evidence (is signal present in orthologous regions of other species, and what does that mean?); RQ7 survivors (which candidates survive all evidence filters, and at which evidence level?).

## 3. Background and motivation

Vertebrate genomes contain millions of mobile-element copies. Most copies are no longer intact: stop codons, frameshifts, truncations and deletions interrupt their coding sequence. Protein domains encoded by these elements (reverse transcriptase, ribonuclease H, integrase, protease, capsid) can remain detectable as sequence similarity even when no full open reading frame survives. FOSSILTRACE builds a reproducible workflow that turns raw genome windows into candidate protein fossils with transparent evidence categories. The platform has two separate pathways: a built-in real-data investigation and user-uploaded dataset analysis. User data are processed locally, stored only in the user experiment directory, and never mixed with built-in results.

## 4. Literature context

The workflow is grounded in 35 references whose DOI metadata were checked against Crossref (see docs/reference_library.json and docs/references.md). Key methodological sources cover profile hidden Markov models for protein domains, local sequence alignment and substitution matrices, empirical null models and multiple-testing correction, and phylogenetic tree construction. Biological sources cover endogenous retrovirus structure and mobility, repeat annotation, and mobile-element protein domains. No literature claim is made here beyond what those references support.

## 5. Dataset description

The built-in investigation uses a small, real, reproducible pilot dataset (not a genome-wide survey): four human genomic loci (GRCh38/hg38) with RepeatMasker-annotated ERV internal regions, gene-anchored ortholog windows from 11 vertebrate species (Ensembl Compara), seven Pfam protein-domain profiles with seed representative proteins, 12 curated NCBI mobile-element proteins, 70 held-out UniProt family members and 10 unrelated globin negative controls.

Dataset counts: {'loci': 4, 'erv_internal_regions': 15, 'windows_ok': 29, 'windows_total': 44, 'profiles': 7, 'reference_proteins': 70, 'heldout_positives': 70, 'ncbi_curated': 12, 'negatives_globin': 10}. The small panel is a deliberate design choice for an ordinary Windows computer; conclusions are limited to these loci and windows.

## 6. Data provenance

Every bundled biological file has a source, accession or identifier, assembly, database release, retrieval date, URL, size and SHA-256 checksum in `data/builtin/provenance.json` and `data/builtin/provenance_register.csv`. The dataset validation routine verifies every recorded checksum before analysis.

Database versions recorded in this manifest: {'builtin_dataset_id': 'FOSSILTRACE_BUILTIN_v1', 'ensembl_release': '116', 'ucsc_genome': 'hg38 (GRCh38)', 'reference_library_version': '1.0.0', 'pfam_profiles': ['PF00078', 'PF07727', 'PF00075', 'PF00665', 'PF02022', 'PF00077', 'PF00607']}.

Manifest inputs: 2 entries. Total manifest input checksums recorded: 2.

Data sources: UCSC Genome Browser (hg38 sequence, RepeatMasker track), Ensembl REST release 116 (sequence, Compara orthologues, assembly metadata), InterPro/Pfam release 116 (HMMs, seed alignments), UniProt (held-out positives and globin negatives), NCBI Protein (curated records), Crossref (DOI metadata). Retrieval was verified at build time; no accession was invented. If an endpoint is unavailable, only a previously verified cached file with an intact checksum is used; otherwise the acquisition fails loudly.

## 7. Methods

The workflow has these steps: (1) verify dataset checksums and reference-library integrity; (2) load genomic windows, ERV annotations and ortholog window table; (3) six-frame translate each region and split translations at stop codons, keeping fragments of at least the minimum length; (4) scan every fragment against the profile library with the ftpv profile-Viterbi engine; (5) screen focal fragments and top non-focal fragments with affine-gap Smith-Waterman alignment (BLOSUM62, gap open 11, gap extend 1) against reference proteins ranked by 3-mer overlap; (6) prescreen candidates by declared score and coverage rules; (7) calibrate each prescreened candidate against its own composition-preserving shuffled null distribution, with adaptive replicate extension for promising candidates; (8) correct p-values with Benjamini-Hochberg within the declared testing family and record Benjamini-Yekutieli values as a dependence-robust sensitivity; (9) build cross-species evidence from ortholog windows with a calibrated family threshold; (10) assign evidence categories by explicit rules; (11) analyse ORF erosion and presence/absence across windows; (12) build an exploratory phylogenetic tree only when similarity and taxon criteria are satisfied; (13) save tables, alignments, null distributions, figures and a manifest with input/output checksums.

The profile-HMM engine and aligner are FOSSILTRACE's own implementations. They are not HMMER and not BLAST, and no HMMER E-values or BLAST statistics are reported.

## 8. Genome processing

Genome processing validated 44 regions (DNA windows and focal elements). Validation checks the nucleotide alphabet, empty sequences, duplicate identifiers, length, GC content, N fraction and ambiguous fraction. Saved QC summary: 44 regions, 10,550 fragments, 10,550 profile-scanned, 679 pairwise-screened. Engine recorded: `ftpv_profile_viterbi`. PyHMMER status: [True, 'PyHMMER 0.12.1 available'].

## 9. Six-frame translation

Each DNA region is translated in all six reading frames. Translation stops at stop codons; each stop-delimited segment of at least the minimum length becomes a separate fragment and keeps full coordinate mapping (region, frame, amino-acid start/end, genomic start/end, strand, partial 5-prime and 3-prime flags). Ambiguous codons become X, which receives no emission score. A fragment that ends at a stop codon is marked partial at that end. Frame interruptions are not stitched: fragments on both sides of a frameshift are scored separately. This choice keeps degraded fragments usable but cannot reconstruct the original reading frame across a frameshift.

## 10. Profile-HMM methodology

The ftpv engine parses Pfam HMMER3 text profiles (match emissions, insert emissions, seven transition probabilities per node, HMMER3 background frequencies) and scores a sequence with a local, free-start/free-end Viterbi algorithm on profile log-odds. Scores are in bits (natural log-odds divided by ln 2). Score significance comes only from empirical null distributions computed by FOSSILTRACE; no HMMER E-value is calculated or reported. With traceback, the engine reports aligned query and consensus strings, matched profile positions, domain boundaries, query coverage and identity to the profile consensus. Ambiguous residues (X, B, Z, J, U, O, stop characters) receive zero emission score. Known limits: the engine is not a full HMMER3 implementation (no E-values, no bias correction, no entropy weighting). It was validated by unit tests against hand-computable cases and by an optional comparison with PyHMMER when that library is usable on the host.

## 11. Pairwise alignment methodology

Pairwise alignment uses affine-gap Smith-Waterman with the BLOSUM62 matrix, gap open 11 and gap extend 1 (FOSSILTRACE implementation, not BLAST). Reported values include raw score, alignment length, identities, positives, gaps, percent identity, percent similarity, query coordinates and coverage, and reference coordinates and coverage. Candidate fragments are screened against the top four reference proteins ranked by 3-mer overlap, and the best-scoring alignment is kept.

## 12. Null-model design

Different biological questions use different null models; no single null distribution is used for every question.

- **composition-preserving monomer shuffle** (`candidate_calibration`): H0 = The score is explained by amino-acid composition alone. Assumptions: Residue frequencies are fixed; sequence order is exchangeable. Limitations: Destroys local motifs and low-complexity runs; may be too easy for structured composition bias.

**Candidate calibration null (built-in and user pathway):** composition-preserving monomer shuffle of each candidate fragment. This null fixes amino-acid composition and asks whether the observed score exceeds what the same composition in random order produces. It destroys motifs and low-complexity runs, so structured low-complexity bias is additionally flagged by a low-complexity fraction threshold.

**Ortholog-window family threshold null:** composition-preserving monomer shuffle. H0 = No family-specific signal above what the amino-acid composition of the fragments in the ortholog windows produces by chance (window-maximum statistic). Limitations: Threshold is a quantile of a finite shuffled sample (windows x shuffles) and depends on the windows examined. It is a window-level screening threshold for ortholog-window family presence (about 5% false-positive rate per window under the null), not a genome-wide extreme-value calibration and not a significance test for a candidate.

**Lipid/other controls in the benchmark** (negative controls): unrelated globin proteins (different family), composition-preserving shuffled decoys, reversed positives, synthetic low-complexity sequences and uniform random sequences. Dinucleotide-preserving DNA shuffling is implemented and tested as a DNA-level null for base-composition-dominated signatures; it is not used for the protein-fragment calibration.

## 13. Statistical calibration

Every empirical p-value is calculated as p = (1 + number of null scores >= observed) / (1 + number of null replicates). Empirical p-values are never zero. The smallest attainable p-value at n replicates is 1/(n+1); this resolution is stored with every result.

**Adaptive calibration.** Stage 1 runs the configured replicate count for every calibrated candidate (profile-HMM 99 replicates; pairwise 49 replicates). Candidates with a promising signal whose observed score reaches the stage-1 resolution floor (observed > all stage-1 null replicates) receive additional replicates with an independent deterministic seed stream, up to 499 profile-HMM replicates and 99 pairwise replicates. Each candidate records its own replicate count, resolution, null mean, standard deviation, maximum and seeds. In this experiment 112 of 200 candidates were extended; 5 candidates remained at the resolution floor without reaching FDR significance and are labelled inconclusive in the exploratory category.

**No extreme-value extrapolation as default.** A Gumbel tail probability is not substituted for the empirical p-value. An optional Gumbel diagnostic (fossiltrace/tail_model.py) is computed and reported separately: it is shown only when n >= 500, a Kolmogorov-Smirnov goodness-of-fit test is not rejected (alpha 0.01), and the observed value lies close to the fitted support. It is never used for q-values or category assignment. Tail diagnostic status counts for this run: {'insufficient_n': 77, 'observed_within_null': 123} (profile-HMM).

**Null resolution and interpretation.** With a finite null sample the minimum p-value can be too large to survive multiple-testing correction; this is reported as inconclusive, not as evidence of absence.

## 14. Multiple-testing correction

The testing family is declared in advance and recorded in `statistics_metadata.json`: Calibrated candidate fragments: every focal fragment and the top non-focal fragments that pass the declared prescreen rules (profile score/coverage), each tested with its single best profile-HMM hit and its single best pairwise reference hit.

- Total translated fragments: 10,550
- Fragments screened: 10,550
- Fragments tested (calibrated candidates): 200
- Not tested after prescreen: 10,350
- Procedure: Benjamini-Hochberg within the family, separately for profile-HMM and pairwise p-values; Benjamini-Yekutieli values are recorded as a dependence-robust sensitivity.
- Dependence assumption: BH assumes independence or positive regression dependence (PRDS). Benjamini-Yekutieli q-values are recorded alongside as a dependence-robust sensitivity analysis.
- Selection accounting: Fragments excluded by the prescreen were not tested and are not counted. q-values are conditional on the prescreen selection and are NOT a genome-wide FDR over all translated fragments.
- Global genome-wide FDR claim: False

**Interpretation.** Because candidates were prescreened before calibration, the q-values are conditional on the prescreen selection and on the declared testing family. They are not a genome-wide FDR over all translated fragments. All statistically supported claims in this report are conditional on this declared family. A candidate is never promoted by a numerical score alone: category assignment requires transparent rules (see Candidate classification).

## 15. Cross-species evidence

The v1.0.0 rule (profile-HMM score >= 15 bits in another species) was passed by every candidate and is removed as an independent-support criterion. It was not replaced by another arbitrary score threshold.

Cross-species evidence is rebuilt from independent, inspectable components:
1. **Region orthology:** dataset window status (ok / no_ortholog), Ensembl Compara orthology type of the anchor gene (one2one, one2many, many2many), anchor gene identifiers, chromosome, coordinates, assembly accession, N fraction and gene-anchored mapping method.
2. **Same-family detection:** the best score of the candidate's domain family in that ortholog window, compared with a family-specific threshold: the 95th percentile of a composition-matched null for the per-window MAXIMUM family score, built by monomer-shuffling up to 40 sampled fragments per usable ortholog window (two shuffles each) so that the number of fragments scanned per window is accounted for.
3. **Genomic annotation context:** RepeatMasker ERV internal region annotation (available for human only; for other species it is reported as unavailable, never as absence).
4. **Sequence statistics:** empirical FDR evidence from the pipeline.

**What the evidence means.** `supported_ancestral_consistent` means the same domain family is present above the calibrated family threshold in at least one gene-anchored ortholog window of another species. This is consistent with ancestral presence of the element family. It is domain-level presence in an orthologous region, not proof of the same base-pair insertion: paralogous copies, independent insertions from the same family, and host genes containing similar domains cannot be excluded without base-level alignment and repeat annotation in the other species. No horizontal transfer is inferred. No insertion age is inferred from sequence divergence alone. Missing ortholog windows (no_ortholog) are unresolved and are never treated as absence.

**Family thresholds** (95th percentile of the per-window-maximum shuffled null, n_null = usable windows x shuffles):

| family | threshold_bits | n_null | null_mean | null_sd | status |
| --- | --- | --- | --- | --- | --- |
| RVT_1 | 18.1361 | 58 | 15.439 | 1.647 | ok |
| RVT_2 | 18.4109 | 58 | 15.732 | 1.647 | ok |
| RNase_H | 17.0851 | 58 | 14.142 | 1.788 | ok |
| rve | 17.9583 | 58 | 15.373 | 1.253 | ok |
| zf-Integrase | 20.4916 | 58 | 15.885 | 2.374 | ok |
| RVP | 17.2424 | 58 | 14.035 | 1.457 | ok |
| Gag_p24 | 17.5296 | 58 | 15.026 | 1.708 | ok |

Candidate cross-species status counts: {'supported_ancestral_consistent': 198, 'not_detected_in_ortholog_windows': 2}.

**Insertion-history classes per human ERV element** (sensitivity to the calibrated family threshold is in `cross_species.json`, which stores the best score and threshold for every species window):

| element_id | families | species_tested | supporting_species | insertion_history_class |
| --- | --- | --- | --- | --- |
| L1_chr1_ERVK_erv3 | Gag_p24;RNase_H;RVP;RVT_1;RVT_2;zf-Integrase | 10 | bos_taurus;danio_rerio;gorilla_gorilla;mus_musculus;pongo... | consistent_with_ancestral_presence |
| L2_chr19_ERV1_ERVK_erv2 | Gag_p24;RVP;RVT_1;RVT_2;rve;zf-Integrase | 4 | gorilla_gorilla;macaca_mulatta;pan_troglodytes;pongo_abelii | consistent_with_ancestral_presence |
| L3_chr4_ERV1_erv2 | Gag_p24;RNase_H;RVP;RVT_1;RVT_2;rve;zf-Integrase | 6 | danio_rerio;macaca_mulatta;pan_troglodytes;pongo_abelii | consistent_with_ancestral_presence |
| L4_chrX_ERV1_erv4 | Gag_p24;RNase_H;RVP;RVT_1;RVT_2;rve | 5 | danio_rerio;gorilla_gorilla;macaca_mulatta;mus_musculus;p... | consistent_with_ancestral_presence |
| L2_chr19_ERV1_ERVK_erv1 | Gag_p24;RNase_H;RVP;RVT_1;RVT_2;rve;zf-Integrase | 4 | gorilla_gorilla;macaca_mulatta;pan_troglodytes;pongo_abelii | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv6 | Gag_p24;RNase_H;RVP;RVT_1;rve | 10 | bos_taurus;danio_rerio;gorilla_gorilla;mus_musculus;pongo... | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv1 | Gag_p24;RVP;RVT_1;RVT_2;rve;zf-Integrase | 10 | bos_taurus;danio_rerio;mus_musculus;pongo_abelii | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv7 | RVP;RVT_1;RVT_2;rve;zf-Integrase | 10 | bos_taurus;danio_rerio;pongo_abelii | consistent_with_ancestral_presence |
| L4_chrX_ERV1_erv1 | RVT_1;RVT_2;rve | 5 | danio_rerio;gorilla_gorilla;macaca_mulatta;mus_musculus;p... | consistent_with_ancestral_presence |
| L4_chrX_ERV1_erv3 | Gag_p24;RNase_H;rve | 5 | danio_rerio;gorilla_gorilla;macaca_mulatta;mus_musculus | consistent_with_ancestral_presence |
| L3_chr4_ERV1_erv1 | Gag_p24;RNase_H;RVP;RVT_1;rve | 6 | danio_rerio;macaca_mulatta;pan_troglodytes;pongo_abelii | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv2 | RNase_H;zf-Integrase | 10 | danio_rerio;gorilla_gorilla;pongo_abelii | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv5 | Gag_p24;rve;zf-Integrase | 10 | bos_taurus;danio_rerio;mus_musculus | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv4 | RVT_2;rve | 10 | bos_taurus;danio_rerio;pongo_abelii | consistent_with_ancestral_presence |
| L4_chrX_ERV1_erv2 | Gag_p24;RVT_1;RVT_2;rve | 5 | danio_rerio;gorilla_gorilla;macaca_mulatta;mus_musculus;p... | consistent_with_ancestral_presence |

**Sensitivity analysis.** Each species window keeps its best family score and the family threshold; a window can be reclassified with any alternative defensible threshold without rerunning the scan. Classification changes under alternative thresholds are reported in results/builtin/cross_species.json and in docs/V1.0_TO_V1.1_COMPARISON.md.

## 16. Candidate classification

Categories keep the conceptual framework and use explicit rules:

- **Category 1 — Uninformative similarity:** no suggestive evidence above coverage thresholds.
- **Category 2 — Exploratory candidate:** suggestive signal (e.g. profile score >= 15 bits with >= 10% coverage, or uncorrected p <= 0.10 with coverage) OR an inconclusive signal at the empirical resolution limit; not FDR-significant.
- **Category 3 — Statistically supported candidate:** empirical FDR-significant evidence (profile-HMM or pairwise, Benjamini-Hochberg q <= 0.05 within the declared testing family) with sufficient coverage and not composition-biased; no FDR claim beyond the declared family.
- **Category 4 — Independently supported candidate:** category 3 PLUS genomic annotation context (RepeatMasker ERV internal region) AND ortholog-window cross-species presence evidence (`supported_ancestral_consistent`). Profile-HMM and pairwise alignment to the same family are correlated views of the same sequence similarity and are NOT counted as two independent sources. A weak cross-species score threshold alone cannot assign category 4.
- **Category 5 — Biologically validated candidate:** category 4 PLUS a curated external protein match (>= 80% identity over >= 70% of the curated reference, alignment >= 80 aa) AND intact domain coverage. It remains computational and needs literature curation; category 5 stays empty when no candidate meets the criteria.

Safeguards: a numerical score cannot promote a candidate; missing information is never treated as positive evidence; multiple correlated metrics are not counted as separate evidence; category 5 is not assigned by similarity alone. In this run: category 1: 21, category 2: 73, category 3: 52, category 4: 54, category 5: 0. Focal ERV candidates: category 1: 21, category 2: 73, category 3: 2, category 4: 54, category 5: 0.

## 17. Benchmark design

The benchmark is independent of the built-in investigation and uses strict family-level separation:

1. **Leakage audit.** Every held-out test positive is aligned against every training sequence of its family. Test positives related to training (identical identifier or sequence, or >= 40% identity over >= 50% query coverage) are excluded. Audit result: 59 of 70 held-out positives were included; 11 were excluded. Per-family counts: included {'Gag_p24': 10, 'RNase_H': 6, 'RVP': 9, 'RVT_1': 9, 'RVT_2': 10, 'rve': 5, 'zf-Integrase': 10}, excluded {'Gag_p24': 0, 'RNase_H': 4, 'RVP': 1, 'RVT_1': 1, 'RVT_2': 0, 'rve': 5, 'zf-Integrase': 0}.
2. **Training-only profiles.** For each family, a profile-HMM is built exclusively from training-partition sequences with the FOSSILTRACE profile builder (template local alignment, pseudocount emissions, fixed transitions; not HMMER hmmbuild). No test sequence and no Pfam full-family HMM contributes to primary scores.
3. **Pairwise references:** training-partition proteins only.
4. **Comparison:** training-only profile-HMM, pairwise Smith-Waterman and an integrated score (half-normalised profile score + half-normalised pairwise score minus half low-complexity fraction) on identical test cases. Per-family thresholds are the 95th percentile of negative-control scores.
5. **Negative controls:** unrelated globin proteins, composition-preserving shuffled decoys of the test positives, reversed positives, synthetic low-complexity sequences and uniform random sequences.
6. **Metrics:** ROC-AUC, PR-AUC (average precision), sensitivity/recall, specificity, precision, F1, false-positive rate, false-negative rate and accuracy, with bootstrap 95% confidence intervals, per family, pooled and by degradation condition. Leave-one-family-out logistic calibration reports the Brier score and reliability bins.
7. **Reference-only comparison:** the full Pfam HMM is also scored on the same test set but written to a separate file (benchmark_reference_leaky.csv); those numbers are NOT leakage-free and are not primary results.
8. **Synthetic degradation:** controlled substitutions, insertions, deletions, indels, frameshifts, truncations, fragmentation and low-complexity insertions on test positives with known ground truth. Synthetic data are never biological findings.

## 18. Benchmark results

**Pooled family-separated biological metrics (training-only profiles and references):**

| method | ROC-AUC | 95% CI | PR-AUC | Sensitivity | Specificity | Precision | F1 | FPR | FNR | Accuracy |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| profile_hmm | 0.9952 | 0.9909–0.9984 | 0.9751 | 1.000 | 0.9329 | 0.7284 | 0.8429 | 0.06707 | 0 | 0.9432 |
| pairwise_sw | 0.9938 | 0.9791–1.000 | 0.9865 | 0.9831 | 0.9299 | 0.716 | 0.8286 | 0.07012 | 0.01695 | 0.938 |
| integrated | 1.000 | 1.000–1.000 | 1.000 | 1.000 | 0.9756 | 0.8806 | 0.9365 | 0.02439 | 0 | 0.9793 |

**Per-family results (training-only profile, pairwise and integrated):**

| family | method | n_pos | n_neg | ROC-AUC | PR-AUC | Sensitivity | Precision |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Gag_p24 | profile_hmm | 10 | 50 | 0.96 | 0.7738 | 1.000 | 0.7692 |
| Gag_p24 | pairwise_sw | 10 | 50 | 1.000 | 1.000 | 1.000 | 0.7143 |
| Gag_p24 | integrated | 10 | 50 | 1.000 | 1.000 | 1.000 | 0.9091 |
| RNase_H | profile_hmm | 6 | 42 | 1.000 | 1.000 | 1.000 | 0.6 |
| RNase_H | pairwise_sw | 6 | 42 | 1.000 | 1.000 | 1.000 | 0.6 |
| RNase_H | integrated | 6 | 42 | 1.000 | 1.000 | 1.000 | 0.8571 |
| RVP | profile_hmm | 9 | 48 | 1.000 | 1.000 | 1.000 | 0.75 |
| RVP | pairwise_sw | 9 | 48 | 0.9838 | 0.9514 | 0.8889 | 0.7273 |
| RVP | integrated | 9 | 48 | 1.000 | 1.000 | 1.000 | 0.8182 |
| RVT_1 | profile_hmm | 9 | 48 | 1.000 | 1.000 | 1.000 | 0.75 |
| RVT_1 | pairwise_sw | 9 | 48 | 0.9988 | 0.9889 | 1.000 | 0.75 |
| RVT_1 | integrated | 9 | 48 | 1.000 | 1.000 | 1.000 | 0.9 |
| RVT_2 | profile_hmm | 10 | 50 | 1.000 | 1 | 1.000 | 0.7692 |
| RVT_2 | pairwise_sw | 10 | 50 | 1.000 | 1 | 1.000 | 0.7692 |
| RVT_2 | integrated | 10 | 50 | 1.000 | 1 | 1.000 | 0.9091 |
| rve | profile_hmm | 5 | 40 | 0.99 | 0.9267 | 1.000 | 0.7143 |
| rve | pairwise_sw | 5 | 40 | 1.000 | 1.000 | 1.000 | 0.7143 |
| rve | integrated | 5 | 40 | 1.000 | 1.000 | 1.000 | 0.7143 |
| zf-Integrase | profile_hmm | 10 | 50 | 1.000 | 1.000 | 1.000 | 0.7143 |
| zf-Integrase | pairwise_sw | 10 | 50 | 1.000 | 1.000 | 1.000 | 0.7143 |
| zf-Integrase | integrated | 10 | 50 | 1.000 | 1.000 | 1.000 | 1.000 |

**Calibration (leave-one-family-out logistic on integrated score + low-complexity fraction):** Brier score 0.00277 over n = 387 scored sequences. Reliability bins: [{'bin': 1, 'n': 97, 'mean_predicted': 4.319328793381389e-06, 'observed_frequency': 0.0, 'brier_score_overall': 0.0027710049572902875}, {'bin': 2, 'n': 97, 'mean_predicted': 0.00010751145756262393, 'observed_frequency': 0.0, 'brier_score_overall': 0.0027710049572902875}, {'bin': 3, 'n': 96, 'mean_predicted': 0.0010937472257769696, 'observed_frequency': 0.0, 'brier_score_overall': 0.0027710049572902875}, {'bin': 4, 'n': 97, 'mean_predicted': 0.6110259498925578, 'observed_frequency': 0.6082474226804123, 'brier_score_overall': 0.0027710049572902875}].

**Synthetic protein degradation (mean sensitivity over families and seeds):**

| substitution_rate | profile-HMM | pairwise | integrated |
| --- | --- | --- | --- |
| 0.0 | 1.0 | 0.9821428571428571 | 1.0 |
| 0.1 | 0.9273809523809523 | 0.9464285714285714 | 0.9642857142857143 |
| 0.2 | 0.8535714285714285 | 0.8994047619047619 | 0.9261904761904762 |
| 0.3 | 0.6857142857142857 | 0.8851190476190477 | 0.8940476190476191 |
| 0.4 | 0.5410714285714285 | 0.7845238095238095 | 0.7880952380952381 |
| 0.5 | 0.431547619047619 | 0.6845238095238095 | 0.6380952380952382 |
| 0.6 | 0.1869047619047619 | 0.4958333333333333 | 0.47797619047619044 |
| 0.7 | 0.125 | 0.3083333333333333 | 0.18035714285714285 |

**Synthetic degradation by condition (mean sensitivity):**

| condition | profile-HMM | pairwise | integrated |
| --- | --- | --- | --- |
| deletion | 0.9535714285714285 | 0.9642857142857143 | 0.9767857142857144 |
| fragmentation | 0.8095238095238095 | 0.8895833333333333 | 0.9047619047619048 |
| indel | 0.5991071428571428 | 0.8485119047619047 | 0.8511904761904762 |
| insertion | 0.9083333333333333 | 0.9464285714285714 | 0.9910714285714286 |
| low_complexity_insertion | 0.9821428571428571 | 0.9642857142857143 | 0.9535714285714285 |
| substitution | 0.5938988095238095 | 0.7482886904761905 | 0.7336309523809524 |
| truncation | 0.4305555555555555 | 0.5621031746031746 | 0.575 |

**Synthetic DNA-level degradation (six-frame translation):**

| condition | profile-HMM | pairwise | integrated |
| --- | --- | --- | --- |
| control | 1.0 | 0.9642857142857143 | 1.0 |
| fragmented_2 | 0.9642857142857143 | 0.9285714285714286 | 0.9642857142857143 |
| frameshift_2 | 0.9642857142857143 | 0.9464285714285714 | 0.9821428571428571 |
| frameshift_6 | 0.9821428571428571 | 0.9285714285714286 | 0.9642857142857143 |
| premature_stops | 0.9821428571428571 | 0.9285714285714286 | 0.9821428571428571 |
| substitutions_2pct | 1.0 | 0.9285714285714286 | 0.9821428571428571 |
| truncation_60pct | 0.7142857142857143 | 0.6964285714285714 | 0.6785714285714286 |

**Interpretation.** The family-separated numbers are lower than the v1.0.0 benchmark because v1.0.0 scored held-out proteins with Pfam HMMs built from related family members. The corrected numbers are the credible estimate for unseen family members; per-family test sets are small (<= 10 positives after the audit), so confidence intervals are wide. Synthetic degradation results test algorithmic behaviour only and are not biological validation.

## 19. Evolutionary analysis

**Presence/absence across gene-anchored ortholog windows (descriptive matrix):** a matrix cell is marked positive when a profile-family score is above the legacy 15-bit exploratory screening level in a window. It is shown for description only, is NOT used for candidate categories, and does not prove base-pair orthology of an element; the calibrated per-window-maximum thresholds (section 15) are used for cross-species evidence. Windows with status no_ortholog are missing data and are never counted as absence.

| profile_key | windows_with_hit | nonhuman_windows_with_hit | loci_with_hit |
| --- | --- | --- | --- |
| Gag_p24 | 23 | 19 | ['L1_chr1_ERVK', 'L2_chr19_ERV1_ERVK', 'L3_chr4_ERV1', 'L... |
| RNase_H | 20 | 16 | ['L1_chr1_ERVK', 'L2_chr19_ERV1_ERVK', 'L3_chr4_ERV1', 'L... |
| RVP | 20 | 16 | ['L1_chr1_ERVK', 'L2_chr19_ERV1_ERVK', 'L3_chr4_ERV1', 'L... |
| RVT_1 | 24 | 20 | ['L1_chr1_ERVK', 'L2_chr19_ERV1_ERVK', 'L3_chr4_ERV1', 'L... |
| RVT_2 | 20 | 16 | ['L1_chr1_ERVK', 'L2_chr19_ERV1_ERVK', 'L3_chr4_ERV1', 'L... |
| rve | 27 | 23 | ['L1_chr1_ERVK', 'L2_chr19_ERV1_ERVK', 'L3_chr4_ERV1', 'L... |
| zf-Integrase | 28 | 24 | ['L1_chr1_ERVK', 'L2_chr19_ERV1_ERVK', 'L3_chr4_ERV1', 'L... |

**ORF erosion** is reported per window (stop density, longest fragment, number of fragments) in evolution.json and in the dashboard.

**Exploratory phylogeny:** a tree is built only if the family has enough sequences, a minimum alignment length, and a minimum gap-inclusive mean pairwise identity. Trees are exploratory and are not shown when the gate fails:

- **RVT_1:** status `insufficient_similarity`, sequences used 12, bootstrap replicates NA, decision: Mean pairwise identity 2.1% over 1480 columns is below the threshold for reliable tree construction (>= 25.0% and >= 60 columns). No tree was constructed.
- **RVT_2:** status `insufficient_taxa`, sequences used 0, bootstrap replicates NA, decision: Only 0 homologous sequences of length >= 40 aa were available (minimum 4). No tree was constructed.
- **rve:** status `ok`, sequences used 5, bootstrap replicates 100

No insertion age is inferred from sequence divergence. No horizontal transfer is inferred from sequence sharing. A shared domain-family hit in two species does not establish a shared insertion event.

## 20. Biological findings

These findings come from real biological data only (built-in experiment `FT-BUILTIN-20261225-070429-64f7`). Synthetic benchmark and simulation results are not included in these findings.

- Evidence categories (all calibrated candidates): category 1: 21, category 2: 73, category 3: 52, category 4: 54, category 5: 0. Focal ERV candidates: category 1: 21, category 2: 73, category 3: 2, category 4: 54, category 5: 0.
- Focal candidates reaching category 3 or higher: 56; category 4: 54; category 5: 0.
- Cross-species status counts: {'supported_ancestral_consistent': 198, 'not_detected_in_ortholog_windows': 2}; candidates with `supported_ancestral_consistent`: 198.
- Candidates with a conclusive significant signal at the reached resolution: 106; inconclusive at resolution limit: 5; adaptive extension used: 112.
- Composition-flagged candidates: 0.
- The highest-ranked candidate is `L1_chr1_ERVK_erv3__r1_155629345_155631967` (874 aa; profile RVT_1 at 180.5 bits over 0.845 profile coverage; pairwise score 1667 at 42.6% identity; empirical p HMM 0.002 (q 0.005333), pairwise 0.01 (q 0.02353); category 4).

**Element-level summary:**

| element_id | repName | repFamily | n_calibrated | max_category | n_statistically_supported | best_profile_key | best_profile_bits | insertion_history_class |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| L1_chr1_ERVK_erv1 | HERV17-int | ERV1 | 10 | 4 | 5 | RVP | 39.49 | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv2 | HERVK-int | ERVK | 3 | 2 | 0 | zf-Integrase | 15.67 | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv3 | HERVK-int | ERVK | 14 | 4 | 4 | RVT_1 | 180.55 | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv4 | LTR25-int | ERV1 | 3 | 2 | 0 | rve | 15.83 | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv5 | LTR25-int | ERV1 | 5 | 2 | 0 | zf-Integrase | 15.55 | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv6 | HERV4_I-int | ERV1 | 9 | 4 | 6 | rve | 42.5 | consistent_with_ancestral_presence |
| L1_chr1_ERVK_erv7 | HERV4_I-int | ERV1 | 9 | 4 | 4 | RVP | 35.41 | consistent_with_ancestral_presence |
| L2_chr19_ERV1_ERVK_erv1 | HERVH-int | ERV1 | 17 | 4 | 5 | RVP | 43.12 | consistent_with_ancestral_presence |
| L2_chr19_ERV1_ERVK_erv2 | HERVK13-int | ERVK | 20 | 4 | 7 | RVT_1 | 164.56 | consistent_with_ancestral_presence |
| L3_chr4_ERV1_erv1 | Harlequin-int | ERV1 | 8 | 4 | 2 | RVT_2 | 18.3 | consistent_with_ancestral_presence |
| L3_chr4_ERV1_erv2 | HERV3-int | ERV1 | 17 | 4 | 11 | RNase_H | 72.3 | consistent_with_ancestral_presence |
| L4_chrX_ERV1_erv1 | THE1A-int | ERVL-MaLR | 6 | 4 | 1 | RVT_2 | 14.29 | consistent_with_ancestral_presence |
| L4_chrX_ERV1_erv2 | THE1B-int | ERVL-MaLR | 5 | 2 | 0 | rve | 14.4 | consistent_with_ancestral_presence |
| L4_chrX_ERV1_erv3 | MER61-int | ERV1 | 3 | 4 | 1 | zf-Integrase | 15.9 | consistent_with_ancestral_presence |
| L4_chrX_ERV1_erv4 | HERVI-int | ERV1 | 21 | 4 | 10 | RVT_1 | 72.27 | consistent_with_ancestral_presence |

**Answer to RQ7 (survivors).** The candidates that survive all evidence filters at the highest justified level are the category-4 candidates listed above; they have empirical FDR-significant sequence evidence in the declared family, RepeatMasker ERV annotation, and ortholog-window family presence consistent with ancestral inheritance. They are computational candidates for literature curation, not experimentally validated fossils. Category 5 is empty unless the curated external match and intact-domain rules are both met. Uncertainties: the testing family is conditional on prescreening and is not a genome-wide FDR; the panel covers four human loci; cross-species evidence is domain-level presence; and the role of host-gene domains, paralogy or independent insertions cannot be excluded by this computation.

## 21. Comparison of v1.0.0 and v1.1.0

The v1.0.0 outputs are preserved unchanged under `results/historical_v1.0.0/` (and the git tag `v1.0.0`). The table compares the main conclusions.

| measure | v1.0.0 | v1.1.0 |
| --- | --- | --- |
| Built-in: calibrated candidates | 200 | 200 |
| Built-in: category 1 | 24 | 21 |
| Built-in: category 2 | 114 | 73 |
| Built-in: category 3 | 44 | 52 |
| Built-in: category 4 | 18 | 54 |
| Built-in: category 5 | 0 | 0 |
| Built-in: focal category 4 | 18 | 54 |
| Benchmark: pooled ROC-AUC profile-HMM (primary) | 0.9578 (Pfam HMM, leaky) | 0.9952 (training-only profile) |
| Benchmark: pooled ROC-AUC pairwise | 0.8602 | 0.9938 |
| Benchmark: pooled ROC-AUC integrated | 0.9955 | 1.000 |
| Benchmark: pooled PR-AUC integrated | 0.9881 | 1.000 |
| Benchmark: test positives included / excluded | 70 / 0 (no audit) | 59 / 11 |
| Benchmark: calibration Brier score | 0.01224 | 0.00277 |
| Statistics: p-value method | Gumbel tail used as reported p beyond null max (down to 1... | Empirical only; resolution 1/(n+1) recorded; optional tai... |
| Statistics: replicates | HMM 199, pairwise 49 fixed | HMM 99 stage 1 -> up to 499; pairwise 49 -> up to 99; 112... |
| FDR family | 200 calibrated candidates, not explicitly declared | Declared testing family (calibrated candidates); conditio... |
| Cross-species rule | HMM >= 15 bits in another species (all 200 passed) | Ortholog-window family presence above a calibrated family... |
| Category 4 requirement | Statistically supported (both methods) + ERV context + 15... | FDR significance (one or both methods, counted as one evi... |
| Pairwise & profile-HMM independence | Treated as separate evidence | Correlated views of the same similarity; counted as ONE i... |

**Retained:** the small pilot dataset; the five-category framework; the ERV domain panel; the qualitative observation that degraded ERV fragments retain detectable domain signal; the finding that category 5 is not reached; the exploratory nature of the phylogeny gate.

**Weakened or withdrawn:** the v1.0.0 category 4 counts are not comparable and are withdrawn because they depended on a permissive 15-bit cross-species flag and Gumbel-tail p-values; the v1.0.0 'statistically supported' label relied on both similar methods and on tail-extrapolated p-values down to 1e-12 with small null samples; the v1.0.0 benchmark ROC-AUC values (including 0.996 integrated) were inflated by family leakage through Pfam profiles and are withdrawn as estimates of generalization; the v1.0.0 cross-species family counts (15-bit threshold) are descriptive only and are not evidence of orthology or shared insertion.

**Recalculated:** all candidate p-values, q-values, evidence categories; the cross-species evidence table and element history classes; the independent benchmark with family-level separation and training-only profiles; the simulation with a training-only profile.

## 22. Limitations

- Small pilot panel: four human loci, 29 usable ortholog windows, seven Pfam families; results are not a genome-wide survey and do not support claims of comprehensive vertebrate coverage.
- The q-values are conditional on the declared testing family and on prescreening; they are not a genome-wide FDR.
- Empirical null resolution is limited by the replicate budget. Candidates that stay at the resolution floor without FDR significance are labelled inconclusive, not significant.
- The optional Gumbel tail diagnostic is a model-based extrapolation; it is never used for classification, and in this run many candidates have too few replicates (n < 500) for a fit.
- Cross-species evidence is domain-level presence in gene-anchored ortholog windows, not base-pair orthology of an insertion. Paralogy, independent insertions and host-gene domains cannot be excluded. Non-human RepeatMasker annotations are unavailable in this dataset and are reported as unavailable, not as absence.
- Missing ortholog windows (no_ortholog) are unresolved and not absence.
- Benchmark test sets after the leakage audit are small (<= 10 per family); confidence intervals are wide and family-level generalization is only weakly established. The training-only profile builder is simpler than Pfam HMM construction.
- Synthetic benchmark and simulation results test algorithmic behaviour only and are not biological validation.
- The profile-HMM engine (ftpv) and Smith-Waterman aligner are FOSSILTRACE implementations, not HMMER or BLAST; no HMMER E-values or BLAST statistics are reported.
- PyHMMER and compiled Biopython modules may be blocked on some hosts; the built-in engines and fallbacks are used and reported truthfully.
- Frameshift fragments are not stitched; each stop-delimited fragment is scored separately.
- No wet-lab or literature curation of candidates was performed; category 5 requires a strict curated-match rule and is not experimental validation.
- The application is prepared for Streamlit Community Cloud but no public deployment was verified unless stated in the handover.
- User-uploaded datasets are analysed locally against the built-in reference library; cross-species orthology evidence is not assessed for user uploads, so category 4 and 5 cannot be reached there.

## 23. Reproducibility

Experiment `FT-BUILTIN-20261225-070429-64f7` (category builtin) recorded: created 2026-12-25T07:04:29Z, completed 2026-12-25T07:21:13Z, status `completed`.

- Random seeds: {'master_seed': 20261224, 'per_candidate': 'master_seed + stable hash of fragment id (modulo 1e6)'}
- Parameters: {'calibration_cap': 200, 'nonfocal_cap': 50, 'calibration_replicates': 99, 'pairwise_replicates': 49, 'root': 'C:\\Users\\nimma\\.config\\freebuff-desktop\\local-projects\\dbdb5735-6674-4979-ba48-264eec98de4c', 'data_dir': 'C:\\Users\\nimma\\.config\\freebuff-desktop\\local-projects\\dbdb5735-6674-4979-ba48-264eec98de4c\\data\\builtin', 'results_dir': 'C:\\Users\\nimma\\.config\\freebuff-desktop\\local-projects\\dbdb5735-6674-4979-ba48-264eec98de4c\\results\\builtin', 'experiments_dir': 'C:\\Users\\nimma\\.config\\freebuff-desktop\\local-projects\\dbdb5735-6674-4979-ba48-264eec98de4c\\experiments', 'reports_dir': 'C:\\Users\\nimma\\.config\\freebuff-desktop\\local-projects\\dbdb5735-6674-4979-ba48-264eec98de4c\\reports', 'min_fragment_aa': 50, 'min_orf_aa': 50, 'shuffle_replicates': 49, 'adaptive_calibration': True, 'adaptive_hmm_replicates': 499, 'adaptive_pairwise_replicates': 99, 'random_seed': 20261224, 'pairwise_min_score': 25.0, 'hmm_prescreen_bits': 5.0, 'fdr_threshold': 0.05, 'min_coverage': 0.2}
- Software versions: {'fossiltrace': '1.1.0', 'python': '3.12.10', 'platform': 'Windows-11-10.0.26300-SP0', 'numpy': '2.5.5', 'pandas': '3.1.2', 'scipy': '1.18.1', 'matplotlib': '3.11.2', 'reportlab': '5.2.0', 'biopython': '1.89', 'pyhmmer': '0.12.1', 'streamlit': '1.69.0'}
- Database versions: {'builtin_dataset_id': 'FOSSILTRACE_BUILTIN_v1', 'ensembl_release': '116', 'ucsc_genome': 'hg38 (GRCh38)', 'reference_library_version': '1.0.0', 'pfam_profiles': ['PF00078', 'PF07727', 'PF00075', 'PF00665', 'PF02022', 'PF00077', 'PF00607']}
- Input checksums: 2 entries; output checksums: 18 entries
- Warnings: ['Calibration capped at 200 candidates (381 passed prescreen); lower-ranked candidates were not calibrated.']

Every table, null distribution, alignment, figure and manifest checksum is written to the experiment directory. A rerun creates a new experiment directory and never overwrites the original (see docs/REPRODUCIBILITY.md).

## 24. Uncertainties and negative results

- The declared testing family is calibrated candidates only (200 of 10550 translated fragments); q-values are conditional on this prescreen and are not a genome-wide FDR.
- 5 candidates stayed inconclusive at the reached empirical resolution; they are category 2 (exploratory), not significant and not negative.
- The tail diagnostic never fitted: tail probabilities were unavailable for every candidate because either n < 500 or the observation was inside the null support, so no extrapolated p-value is reported.
- Cross-species domain-level support was assigned to 198 of 200 candidates and is therefore weakly discriminative in this four-locus panel; it is consistent with ancestral presence of the element family and does not prove the same insertion event.
- Category 5 is empty (0 candidates): no candidate met the strict curated-match plus intact-domain rule; no candidate is experimentally validated.
- Pairwise q-values survive Benjamini-Yekutieli correction for no candidate; only profile-HMM signals are robust under the dependence-robust sensitivity.
- The leakage-audited benchmark has few test positives per family (5 to 10), so per-family estimates have wide intervals and family-level generalization is only weakly established.
- Negative results are reported explicitly: the high unconservative scores of v1.0.0 (AUC up to 0.996) do not survive correction of leakage and statistics; the corrected pooled ROC-AUC is about 0.995 for the training-only profile with 59 included positives and 328 negative controls, and synthetic degradation is not biological validation.

## 25. Conclusions

FOSSILTRACE v1.1.0 detects degraded mobile-element protein domains in real genomic sequence with empirical null calibration and transparent evidence categories. The corrected statistics do not support extrapolated p-values smaller than the empirical resolution, and category assignment no longer treats two correlated alignment methods or a permissive cross-species score as independent evidence. In the built-in investigation, category counts are: category 1: 21, category 2: 73, category 3: 52, category 4: 54, category 5: 0; the highest justified level is category 4, and category 5 has 0 candidates. Cross-species evidence is reported per component and is consistent with ancestral presence for some elements without proving the same insertion. The independent, family-separated benchmark gives the honest performance estimate for unseen family members, which is lower than the leaky v1.0.0 numbers. Negative and inconclusive results are reported as such.

### Future research directions

- Expand the panel to more loci and a genome-wide survey on suitable hardware.
- Increase adaptive replicate budgets where compute allows, to raise empirical resolution for candidates that stay inconclusive.
- Add repeat annotation and base-level alignment in non-human species to test insertion orthology directly.
- Build profiles with a full profile-construction method and more held-out families for stronger family-level generalization.
- Add literature curation of category-4 candidates and experimental follow-up where feasible.
- Extend the user pathway with optional user-provided ortholog tables so category 4 can be assessed for user datasets.

## 26. References

## References

1. Altschul, S. (1997). Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. Nucleic Acids Research. https://doi.org/10.1093/nar/25.17.3389
2. Altschul, Stephen F.; Gish, Warren; Miller, Webb; Myers, Eugene W.; Lipman, David J. (1990). Basic local alignment search tool. Journal of Molecular Biology. https://doi.org/10.1016/S0022-2836(05)80360-2
3. Altschul, Stephen F.; Boguski, Mark S.; Gish, Warren; Wootton, John C. (1994). Issues in searching molecular sequence databases. Nature Genetics. https://doi.org/10.1038/ng0294-119
4. Bateman, Alex; Martin, Maria-Jesus; Orchard, Sandra; Magrane, Michele; Ahmad, Shadab; Alpi, Emanuele; Bowler-Barnett, Emily H; Britto, Ramona; Bye-A-Jee, Hema; Cukura, Austra; Denny, Paul; Dogan, Tunca; Ebenezer, ThankGod; Fan, Jun; Garmiri, Penelope; da Costa Gonzales, Leonardo Jose; Hatton-Ellis, Emma; Hussein, Abdulrahman; Ignatchenko, Alexandr; Insana, Giuseppe; Ishtiaq, Rizwan; Joshi, Vishal; Jyothi, Dushyanth; Kandasaamy, Swaathi; Lock, Antonia; Luciani, Aurelien; Lugaric, Marija; Luo, Jie; Lussi, Yvonne; MacDougall, Alistair; Madeira, Fabio; Mahmoudy, Mahdi; Mishra, Alok; Moulang, Katie; Nightingale, Andrew; Pundir, Sangya; Qi, Guoying; Raj, Shriya; Raposo, Pedro; Rice, Daniel L; Saidi, Rabie; Santos, Rafael; Speretta, Elena; Stephenson, James; Totoo, Prabhat; Turner, Edward; Tyagi, Nidhi; Vasudev, Preethi; Warner, Kate; Watkins, Xavier; Zaru, Rossana; Zellner, Hermann; Bridge, Alan J; Aimo, Lucila; Argoud-Puy, Ghislaine; Auchincloss, Andrea H; Axelsen, Kristian B; Bansal, Parit; Baratin, Delphine; Batista Neto, Teresa M; Blatter, Marie-Claude; Bolleman, Jerven T; Boutet, Emmanuel; Breuza, Lionel; Gil, Blanca Cabrera; Casals-Casas, Cristina; Echioukh, Kamal Chikh; Coudert, Elisabeth; Cuche, Beatrice; de Castro, Edouard; Estreicher, Anne; Famiglietti, Maria L; Feuermann, Marc; Gasteiger, Elisabeth; Gaudet, Pascale; Gehant, Sebastien; Gerritsen, Vivienne; Gos, Arnaud; Gruaz, Nadine; Hulo, Chantal; Hyka-Nouspikel, Nevila; Jungo, Florence; Kerhornou, Arnaud; Le Mercier, Philippe; Lieberherr, Damien; Masson, Patrick; Morgat, Anne; Muthukrishnan, Venkatesh; Paesano, Salvo; Pedruzzi, Ivo; Pilbout, Sandrine; Pourcel, Lucille; Poux, Sylvain; Pozzato, Monica; Pruess, Manuela; Redaschi, Nicole; Rivoire, Catherine; Sigrist, Christian J A; Sonesson, Karin; Sundaram, Shyamala; Wu, Cathy H; Arighi, Cecilia N; Arminski, Leslie; Chen, Chuming; Chen, Yongxing; Huang, Hongzhan; Laiho, Kati; McGarvey, Peter; Natale, Darren A; Ross, Karen; Vinayaka, C R; Wang, Qinghua; Wang, Yuqi; Zhang, Jian (2023). UniProt: the Universal Protein Knowledgebase in 2023. Nucleic Acids Research. https://doi.org/10.1093/nar/gkac1052
5. Benjamini, Yoav; Hochberg, Yosef (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. Journal of the Royal Statistical Society Series B: Statistical Methodology. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
6. Birney, Ewan; Clamp, Michele; Durbin, Richard (2004). GeneWise and Genomewise. Genome Research. https://doi.org/10.1101/gr.1865504
7. Blum, Matthias; Chang, Hsin-Yu; Chuguransky, Sara; Grego, Tiago; Kandasaamy, Swaathi; Mitchell, Alex; Nuka, Gift; Paysan-Lafosse, Typhaine; Qureshi, Matloob; Raj, Shriya; Richardson, Lorna; Salazar, Gustavo A; Williams, Lowri; Bork, Peer; Bridge, Alan; Gough, Julian; Haft, Daniel H; Letunic, Ivica; Marchler-Bauer, Aron; Mi, Huaiyu; Natale, Darren A; Necci, Marco; Orengo, Christine A; Pandurangan, Arun P; Rivoire, Catherine; Sigrist, Christian J A; Sillitoe, Ian; Thanki, Narmada; Thomas, Paul D; Tosatto, Silvio C E; Wu, Cathy H; Bateman, Alex; Finn, Robert D (2021). The InterPro protein families and domains database: 20 years on. Nucleic Acids Research. https://doi.org/10.1093/nar/gkaa977
8. Crisp, Alastair; Boschetti, Chiara; Perry, Malcolm; Tunnacliffe, Alan; Micklem, Gos (2015). Expression of multiple horizontally acquired genes is a hallmark of both vertebrate and invertebrate genomes. Genome Biology. https://doi.org/10.1186/s13059-015-0607-3
9. Dewannieux, Marie; Harper, Francis; Richaud, Aurélien; Letzelter, Claire; Ribet, David; Pierron, Gérard; Heidmann, Thierry (2006). Identification of an infectious progenitor for the multiple-copy HERV-K human endogenous retroelements. Genome Research. https://doi.org/10.1101/gr.5565706
10. Eddy, S R (1998). Profile hidden Markov models.. Bioinformatics. https://doi.org/10.1093/bioinformatics/14.9.755
11. Eddy, Sean R. (2011). Accelerated Profile HMM Searches. PLoS Computational Biology. https://doi.org/10.1371/journal.pcbi.1002195
12. Edgar, R. C. (2004). MUSCLE: multiple sequence alignment with high accuracy and high throughput. Nucleic Acids Research. https://doi.org/10.1093/nar/gkh340
13. Felsenstein, Joseph (1985). CONFIDENCE LIMITS ON PHYLOGENIES: AN APPROACH USING THE BOOTSTRAP. Evolution. https://doi.org/10.1111/j.1558-5646.1985.tb00420.x
14. Feng, Qinghua; Moran, John V; Kazazian, Haig H; Boeke, Jef D (1996). Human L1 Retrotransposon Encodes a Conserved Endonuclease Required for Retrotransposition. Cell. https://doi.org/10.1016/S0092-8674(00)81997-2
15. Feschotte, Cédric; Gilbert, Clément (2012). Endogenous viruses: insights into viral evolution and impact on host biology. Nature Reviews Genetics. https://doi.org/10.1038/nrg3199
16. Gotoh, Osamu (1982). An improved algorithm for matching biological sequences. Journal of Molecular Biology. https://doi.org/10.1016/0022-2836(82)90398-9
17. Harrison, Peter W; Amode, M Ridwan; Austine-Orimoloye, Olanrewaju; Azov, Andrey G; Barba, Matthieu; Barnes, If; Becker, Arne; Bennett, Ruth; Berry, Andrew; Bhai, Jyothish; Bhurji, Simarpreet Kaur; Boddu, Sanjay; Branco Lins, Paulo R; Brooks, Lucy; Ramaraju, Shashank Budhanuru; Campbell, Lahcen I; Martinez, Manuel Carbajo; Charkhchi, Mehrnaz; Chougule, Kapeel; Cockburn, Alexander; Davidson, Claire; De Silva, Nishadi H; Dodiya, Kamalkumar; Donaldson, Sarah; El Houdaigui, Bilal; Naboulsi, Tamara El; Fatima, Reham; Giron, Carlos Garcia; Genez, Thiago; Grigoriadis, Dionysios; Ghattaoraya, Gurpreet S; Martinez, Jose Gonzalez; Gurbich, Tatiana A; Hardy, Matthew; Hollis, Zoe; Hourlier, Thibaut; Hunt, Toby; Kay, Mike; Kaykala, Vinay; Le, Tuan; Lemos, Diana; Lodha, Disha; Marques-Coelho, Diego; Maslen, Gareth; Merino, Gabriela Alejandra; Mirabueno, Louisse Paola; Mushtaq, Aleena; Hossain, Syed Nakib; Ogeh, Denye N; Sakthivel, Manoj Pandian; Parker, Anne; Perry, Malcolm; Piližota, Ivana; Poppleton, Daniel; Prosovetskaia, Irina; Raj, Shriya; Pérez-Silva, José G; Salam, Ahamed Imran Abdul; Saraf, Shradha; Saraiva-Agostinho, Nuno; Sheppard, Dan; Sinha, Swati; Sipos, Botond; Sitnik, Vasily; Stark, William; Steed, Emily; Suner, Marie-Marthe; Surapaneni, Likhitha; Sutinen, Kyösti; Tricomi, Francesca Floriana; Urbina-Gómez, David; Veidenberg, Andres; Walsh, Thomas A; Ware, Doreen; Wass, Elizabeth; Willhoft, Natalie L; Allen, Jamie; Alvarez-Jarreta, Jorge; Chakiachvili, Marc; Flint, Bethany; Giorgetti, Stefano; Haggerty, Leanne; Ilsley, Garth R; Keatley, Jon; Loveland, Jane E; Moore, Benjamin; Mudge, Jonathan M; Naamati, Guy; Tate, John; Trevanion, Stephen J; Winterbottom, Andrea; Frankish, Adam; Hunt, Sarah E; Cunningham, Fiona; Dyer, Sarah; Finn, Robert D; Martin, Fergal J; Yates, Andrew D (2024). Ensembl 2024. Nucleic Acids Research. https://doi.org/10.1093/nar/gkad1049
18. Hayward, Alexander (2017). Origin of the retroviruses: when, where, and how?. Current Opinion in Virology. https://doi.org/10.1016/j.coviro.2017.06.006
19. Henikoff, S; Henikoff, J G (1992). Amino acid substitution matrices from protein blocks.. Proceedings of the National Academy of Sciences. https://doi.org/10.1073/pnas.89.22.10915
20. Holmes, Edward C. (2011). The Evolution of Endogenous Viral Elements. Cell Host &amp; Microbe. https://doi.org/10.1016/j.chom.2011.09.002
21. Jern, Patric; Coffin, John M. (2008). Effects of Retroviruses on Host Genome Function. Annual Review of Genetics. https://doi.org/10.1146/annurev.genet.42.110807.091501
22. Karlin, S; Altschul, S F (1990). Methods for assessing the statistical significance of molecular sequence features by using general scoring schemes.. Proceedings of the National Academy of Sciences. https://doi.org/10.1073/pnas.87.6.2264
23. Katoh, K.; Standley, D. M. (2013). MAFFT Multiple Sequence Alignment Software Version 7: Improvements in Performance and Usability. Molecular Biology and Evolution. https://doi.org/10.1093/molbev/mst010
24. Katzourakis, Aris; Gifford, Robert J. (2010). Endogenous Viral Elements in Animal Genomes. PLoS Genetics. https://doi.org/10.1371/journal.pgen.1001191
25. Kidwell, Margaret G.; Lisch, Damon (1997). Transposable elements as sources of variation in animals and plants. Proceedings of the National Academy of Sciences. https://doi.org/10.1073/pnas.94.15.7704
26. Löwer, R; Löwer, J; Kurth, R (1996). The viruses in all of us: characteristics and biological significance of human endogenous retrovirus sequences.. Proceedings of the National Academy of Sciences. https://doi.org/10.1073/pnas.93.11.5177
27. Mistry, Jaina; Chuguransky, Sara; Williams, Lowri; Qureshi, Matloob; Salazar, Gustavo A; Sonnhammer, Erik L L; Tosatto, Silvio C E; Paladin, Lisanna; Raj, Shriya; Richardson, Lorna J; Finn, Robert D; Bateman, Alex (2021). Pfam: The protein families database in 2021. Nucleic Acids Research. https://doi.org/10.1093/nar/gkaa913
28. Nassar, Luis R; Barber, Galt P; Benet-Pagès, Anna; Casper, Jonathan; Clawson, Hiram; Diekhans, Mark; Fischer, Clay; Gonzalez, Jairo Navarro; Hinrichs, Angie S; Lee, Brian T; Lee, Christopher M; Muthuraman, Pranav; Nguy, Beagan; Pereira, Tiana; Nejad, Parisa; Perez, Gerardo; Raney, Brian J; Schmelter, Daniel; Speir, Matthew L; Wick, Brittney D; Zweig, Ann S; Haussler, David; Kuhn, Robert M; Haeussler, Maximilian; Kent, W James (2023). The UCSC Genome Browser database: 2023 update. Nucleic Acids Research. https://doi.org/10.1093/nar/gkac1072
29. Oxford University Press (OUP) (1987). The neighbor-joining method: a new method for reconstructing phylogenetic trees.. Molecular Biology and Evolution. https://doi.org/10.1093/oxfordjournals.molbev.a040454
30. Remmert, Michael; Biegert, Andreas; Hauser, Andreas; Söding, Johannes (2012). HHblits: lightning-fast iterative protein sequence searching by HMM-HMM alignment. Nature Methods. https://doi.org/10.1038/nmeth.1818
31. Smit, Arian FA (1999). Interspersed repeats and other mementos of transposable elements in mammalian genomes. Current Opinion in Genetics &amp; Development. https://doi.org/10.1016/S0959-437X(99)00031-3
32. Smith, T.F.; Waterman, M.S. (1981). Identification of common molecular subsequences. Journal of Molecular Biology. https://doi.org/10.1016/0022-2836(81)90087-5
33. Tarailo‐Graovac, Maja; Chen, Nansheng (2009). Using RepeatMasker to Identify Repetitive Elements in Genomic Sequences. Current Protocols in Bioinformatics. https://doi.org/10.1002/0471250953.bi0410s25
34. Wootton, John C.; Federhen, Scott (1993). Statistics of local complexity in amino acid sequences and sequence databases. Computers &amp; Chemistry. https://doi.org/10.1016/0097-8485(93)85006-X
35. Xiong, Y.; Eickbush, T. H. (1990). Origin and evolution of retroelements based upon their reverse transcriptase sequences.. The EMBO Journal. https://doi.org/10.1002/j.1460-2075.1990.tb07536.x

DOI metadata were verified via Crossref (docs/reference_library.json contains verification status and timestamps).
