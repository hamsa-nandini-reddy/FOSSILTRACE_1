# FOSSILTRACE v1.1.0 — Methods

This file describes the corrected methods implemented in the code. It matches the v1.1.0 pipeline; the v1.0.0 methods are preserved in git tag `v1.0.0` and in `docs/V1.0_TO_V1.1_COMPARISON.md`.

## 1. Data

- Built-in pilot dataset `FOSSILTRACE_BUILTIN_v1`: four human GRCh38/hg38 80 kb windows with RepeatMasker-annotated ERV internal regions; 11-species panel with gene-anchored ortholog windows from Ensembl Compara release 116; 7 Pfam release 116 profile HMMs and seed representative proteins; 12 curated NCBI mobile-element proteins; 70 held-out UniProt family positives; 10 globin negatives. 141 provenance entries, 168 files checksum-verified.
- User-uploaded datasets: FASTA (DNA or protein), GFF3/GTF/GenBank annotations, CSV/TSV metadata or labels, optional user reference proteins. Files are validated, checksummed, stored unchanged under `experiments/user/<experiment_id>/inputs/`, analysed locally, and never mixed with built-in results.

## 2. Genome processing and six-frame translation

- Nucleotide validation: alphabet (ACGTN and IUPAC ambiguity), empty sequence, duplicate IDs, length, GC, N fraction and ambiguous fraction.
- Each DNA region is translated in six frames. Translations are split at stop codons into stop-delimited fragments of at least `min_fragment_aa` (default 50). Each fragment keeps frame, amino-acid start/end, genomic start/end, strand, and partial 5-prime / 3-prime flags.
- Frameshift handling: fragments on both sides of a frameshift are scored separately. Fragments are not stitched.
- Uploaded proteins are split at stop characters (`*` accepted as a stop marker); ambiguous residues become X and receive zero emission score.

## 3. Homology detection

### 3.1 ftpv profile-HMM engine (FOSSILTRACE implementation, not HMMER)

- Parses Pfam HMMER3 text profiles: match emissions, insert emissions, 7 transition log-probabilities per node, HMMER3 background frequencies.
- Local free-start/free-end Viterbi on profile log-odds; scores in bits (natural log-odds / ln 2).
- No HMMER E-values, bias correction or entropy weighting are computed. Significance comes only from empirical null distributions.
- Traceback reports aligned query/consensus strings, matched positions, domain boundaries, query coverage and consensus identity.

### 3.2 Pairwise alignment (FOSSILTRACE implementation, not BLAST)

- Affine-gap Smith-Waterman, BLOSUM62, gap open 11, gap extend 1.
- Candidate fragments are screened against the top 4 reference proteins ranked by 3-mer overlap; the best-scoring hit is kept.
- Verified against Biopython `PairwiseAligner` (same matrix and gap parameters) on test cases.

### 3.3 Training-partition profile builder (benchmark only)

- `fossiltrace/profile_build.py` builds a profile from training sequences only: template = longest training sequence; other training sequences are locally aligned to it; per-position residue counts produce pseudocount log-odds emissions (alpha = 2.0, HMMER3 background); fixed transition log-probabilities; neutral insert emissions. Not HMMER hmmbuild.

## 4. Null models (matched to the question)

| Null model | Implemented in | Question | Limitations |
|---|---|---|---|
| Composition-preserving monomer shuffle | `statistics.shuffle_sequence` | Is the candidate score explained by amino-acid composition? | Destroys motifs and low-complexity runs; structured bias needs the low-complexity flag too |
| Dinucleotide-preserving DNA shuffle (randomised Eulerian trail) | `statistics.shuffle_dinucleotide` | Is a DNA-level signal explained by local base composition and dinucleotide usage? | Preserves dinucleotides, not codons |
| Reversed sequence | null_distribution mode `reversed` | Non-compositional direction control | One draw, not a distribution |
| Uniform random sequence | `statistics.random_sequence` | Length-only control | Ignores composition |
| Window-matched shuffled fragments, window maximum (family threshold) | `cross_species.compute_family_null_thresholds` | Is the best same-family signal in an ortholog window above what window composition produces when many fragments are scanned? | Quantile of a finite shuffled sample (windows x shuffles); up to 40 sampled fragments per window; about 5% false-positive rate per window under the null; screening threshold, not a candidate significance test |
| Benchmark negative controls | `benchmark.py` | Globin (different family), shuffled decoys, reversed, synthetic low complexity, random | Composition-aware but not a genome-wide null |

## 5. Empirical p-values and adaptive calibration

- p = (1 + #{null >= observed}) / (1 + n_replicates); never zero; resolution = 1/(n+1) recorded per candidate.
- Stage 1: profile-HMM 99 replicates, pairwise 49 replicates.
- Adaptive extension: a candidate with a promising signal (HMM >= 15 bits and coverage >= 0.2, or pairwise >= 25 and coverage >= 0.2) whose observed score reaches the stage-1 resolution floor (observed > all stage-1 null replicates) gets additional replicates with an independent deterministic seed stream: up to 499 profile-HMM replicates (resolution 0.002) and up to 99 pairwise replicates (resolution 0.01).
- Per-candidate seeds: master seed + stable hash of fragment id (modulo 1,000,000); pairwise stage-1 seed = candidate seed + 7; stage-2 seeds = candidate seed + 100003 (HMM) and + 200003 (pairwise).
- The seed, replicate counts, resolution, null mean/sd/max, z-score and floor flag are stored for every candidate.
- A candidate whose null resolution cannot establish significance after correction is labelled inconclusive (exploratory category), not significant.

## 6. Extreme-value model (diagnostic only)

- `fossiltrace/tail_model.py` fits a Gumbel distribution by method of moments to the null sample and computes the survival function beyond the null maximum.
- A fitted value is reported ONLY when n >= 500, a Kolmogorov-Smirnov goodness-of-fit test is not rejected (alpha 0.01), and the observation is within the credibility limit (not more than the configured extrapolation beyond the fitted 99.5% quantile). Otherwise the tail status is `insufficient_n`, `observed_within_null` or `rejected`, and the tail probability is unavailable.
- Parameter uncertainty is available by bootstrap. Calibration was checked on simulated Gumbel and exponential nulls with `scripts/validate_tail_model.py` (see `reports/tail_model_validation.json`).
- Tail probabilities are stored in separate columns (`hmm_tail_p_optional`, `hmm_tail_status`, ...) and NEVER replace empirical p-values and NEVER affect q-values or categories.

## 7. Multiple-testing correction

- Testing family declared in advance: calibrated candidate fragments (all focal fragments plus top non-focal fragments that pass the prescreen rules), each tested with its single best profile hit and single best pairwise reference hit.
- Benjamini-Hochberg within the declared family, separately for profile-HMM and pairwise p-values; Benjamini-Yekutieli q-values recorded as a dependence-robust sensitivity.
- q-values are conditional on the prescreen selection and the declared family. They are not a genome-wide FDR over all translated fragments; the pipeline records `global_fdr_claim = false`.
- Every run records total hypotheses, screened, tested, not tested, family definition, dependence assumption, selection accounting and the procedure.

## 8. Cross-species evidence and orthology

The v1.0.0 15-bit rule is removed. Evidence has components, each stored per species window:

1. Region orthology: window status (ok / no_ortholog), Ensembl Compara anchor-gene orthology type (one2one, one2many, many2many), anchor gene identifiers, chromosome, coordinates, assembly accession, mapping method, N fraction.
2. Same-family detection: best score of the candidate's domain family in the ortholog window versus the family-specific threshold. A window is called positive by its MAXIMUM family score, so the null is a null for the window maximum: per usable ortholog window, up to 40 translated fragments are sampled deterministically, each is monomer-shuffled (composition-preserving) and scored against the family profile, and the maximum over the sampled fragments of one shuffle is one null value. The threshold is the 95th percentile of these window-maximum null values across usable windows and shuffles (two shuffles per window; reproducible seed recorded). This accounts for the number of fragments scanned per window; a per-fragment quantile does not and gives a near-universal false-positive rate. Thresholds are flagged `insufficient_null` if fewer than 20 window-maximum null values exist.
3. Genomic annotation context: RepeatMasker ERV internal region (human only; unavailable for other species, never treated as absence).
4. Sequence statistics from the pipeline.

Cross-species support (`supported_ancestral_consistent`) requires at least one non-human ortholog window with status ok, a confirmed anchor-gene orthology type, N fraction <= 0.05, and family score >= calibrated family threshold. It is domain-level presence in a gene-anchored ortholog window, NOT base-pair proof of the same insertion. Paralogy, independent insertions and host-gene domains cannot be excluded. `no_ortholog` is unresolved, not absence. Horizontal transfer is never inferred. No insertion age is inferred from sequence divergence.

Element-level classes: `consistent_with_ancestral_presence`, `human_only_or_unresolved`, `unresolved_hit_without_anchor_orthology`, `unresolved_no_ortholog`. A sensitivity analysis recomputes classes at alternative multiples of the family threshold (0.8-1.5) from the stored best scores.

## 9. Candidate evidence categories

1. **Uninformative similarity:** no suggestive evidence above coverage thresholds.
2. **Exploratory candidate:** suggestive signal OR inconclusive resolution-limited signal; not FDR-significant.
3. **Statistically supported candidate:** empirical FDR-significant evidence (profile-HMM or pairwise, BH q <= 0.05 in the declared family) with coverage >= 0.20 and not composition-biased (low-complexity fraction >= 0.5 needs null z >= 3).
4. **Independently supported candidate:** category 3 + RepeatMasker ERV context + ortholog-window cross-species support (`supported_ancestral_consistent`). Profile-HMM and pairwise similarity are correlated views of the same similarity and count as ONE evidence line.
5. **Biologically validated candidate:** category 4 + curated external protein match (>= 80% identity over >= 70% of the curated reference, alignment >= 80 aa, score >= 100) + intact domain coverage (>= 50%). Similarity alone never assigns category 5. Category 5 is empty when no candidate meets the criteria and still requires literature curation.

## 10. Benchmark

- Family-level separation: leakage audit aligns every held-out test positive to every training sequence of its family; test positives identical to training (ID or sequence) or >= 40% identity over >= 50% query coverage are excluded and reported (`benchmark_leakage_audit.csv`).
- Primary scores use a training-only profile (profile builder above) and training-only pairwise references.
- Controls: globin, shuffled decoys, reversed, low-complexity, random. Per-family thresholds = 95th percentile of negative-control scores.
- Metrics: ROC-AUC, PR-AUC, sensitivity/recall, specificity, precision, F1, FPR, FNR, accuracy, bootstrap 95% CIs; per family, pooled, by degradation condition; leave-one-family-out logistic calibration (Brier score, reliability bins).
- Full Pfam HMM on the same test set is reported separately (`benchmark_reference_leaky.csv`); those values are not leakage-free.
- Synthetic protein degradation: substitutions, indels, insertions, deletions, low-complexity insertion, truncation, fragmentation. DNA-level: substitutions, frameshifts, premature stops, truncation, fragmentation. Synthetic results are separate and are not biological findings.

## 11. Phylogeny

- Exploratory Neighbor-Joining on a center-star alignment; gap-inclusive identity and p-distance; bootstrap replicates recorded. A tree is built only when taxon count, sequence length and gap-inclusive mean pairwise identity pass the gate; otherwise no tree is produced and the reason is reported. Trees are exploratory and do not establish insertion history.

## 12. Statistics validation

`scripts/validate_tail_model.py` checks the optional Gumbel diagnostic on simulated nulls (acceptance on Gumbel, rejection on exponential). Unit tests cover empirical p resolution, adaptive extension reproducibility, BH/BY edge cases and ties, tail-model rejection, cross-species evidence rules, leakage audit, engine validation against Biopython, dataset tampering and acquisition failure.
