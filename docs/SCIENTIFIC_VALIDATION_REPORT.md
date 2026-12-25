# FOSSILTRACE v1.1.0 — Scientific Validation Report

Date 2026-12-25. This report describes what was corrected relative to v1.0.0, what evidence supports the corrected methods, and what remains uncertain. All quantitative statements come from saved outputs under `results/` and `reports/`.

## 1. Defects found in v1.0.0 and their correction

| Defect | v1.0.0 behaviour | v1.1.0 correction |
|---|---|---|
| Extrapolated p-values used as evidence | Gumbel-tail p-values could be smaller than the calibration resolution and were used for classification | Empirical p only: p = (1 + #{null >= observed})/(1 + n); resolution 1/(n+1) recorded; Gumbel model moved to `tail_model.py` as diagnostic only, gated by n >= 500, KS test and bounded extrapolation |
| Resolution not reported | Minimum p fixed by n = 199; no resolution flag | Resolution and at-floor flag recorded per candidate; promising floor candidates extended (profile HMM 99 -> 499, pairwise 49 -> 99); 5 candidates remain inconclusive and are category 2 |
| Undeclared multiple-testing family | BH over a fixed candidate table; no declared family or dependence statement | Family declared as calibrated candidates; BH primary, BY recorded; conditional FDR explicit (`global_fdr_claim = false`); every run writes `statistics_metadata.json` |
| Weak null design | One shuffle null without adaptive extension or alternative modes | Monomer shuffle, dinucleotide shuffle, reversed, random, window-matched family null, benchmark controls; mode and seed recorded |
| Arbitrary cross-species rule | Any profile-HMM score >= 15 bits in another species; all 200 candidates passed | Family-specific threshold from the per-window-maximum shuffled null; anchor-gene orthology and N fraction required; component-wise evidence; `no_ortholog` unresolved, never absence |
| Double-counted similarity | Profile-HMM and pairwise alignment could act as two independent lines | Counted as ONE evidence line; category 4 requires annotation context + cross-species support |
| Leaky benchmark | Full Pfam profiles (containing family members related to test positives) used as primary; no training/test audit | Leakage audit with explicit 40%/50% rule (11 of 70 excluded); training-only profiles; full Pfam HMM reported separately only |
| Data integrity not rechecked at run time | Checksums recorded at build time | `validate_dataset` re-hashes files; mismatch is a hard error; acquisition failure raises `DownloadError` |
| Histrorical and new results mixed | Not separated | v1.0.0 outputs archived in `results/historical_v1.0.0/` and tag `v1.0.0`; test asserts separation |

## 2. Evidence that the corrections are implemented and validated

### 2.1 Statistics (`tests/test_statistics_candidates.py`, `reports/tail_model_validation.json`)

- Empirical p formula, resolution, at-floor flags, and invariance when null values are shuffled: tested.
- Adaptive extension reproducibility: same seeds produce identical replicate counts and p-values.
- BH tie handling (ties use the largest rank position) and BY: tested; resolution-limited p-values cannot be promoted to significance in a large family.
- Gumbel diagnostic: on 120 simulated Gumbel nulls (n = 1000) the KS gate accepted 120/120; on 120 exponential nulls it rejected 120/120. Ratio of fitted to true survival at null maximum + 0.5 beta: median 1.03 (5th percentile 0.68, 95th percentile 1.59). The diagnostic is never used for classification.

### 2.2 Engines (`tests/test_v11_scientific.py`, `reports/engine_validation.json`)

- Smith-Waterman: identical scores to Biopython `PairwiseAligner` (BLOSUM62, local, gap open 11, extend 1) on all probe pairs; identity and coordinate behaviour on known alignments; empty/ambiguous input handling.
- Profile HMM: training sequences score above shuffled controls (RVT_1 142 bits min vs 18.6 bits max; rve 47.2 vs 14.5; RNase_H 115.6 vs 14.6); all-X sequence scores approximately zero; empty input handled; parameters are log-probabilities.
- Cross-engine check against PyHMMER 0.12.1 on the same sequences: Spearman rho of reported scores 1.0 for RVT_1 and rve, 0.6 for RNase_H; PyHMMER reported no shuffled sequence. Absolute bits differ because PyHMMER applies its own null model and bias correction. Production results all use `ftpv_profile_viterbi`.
- Training-only profile builder: separates training from shuffled controls; refuses empty input; profiles are not Pfam HMMs and not built by hmmbuild.

### 2.3 Benchmark (`results/benchmark/`, `tests/test_benchmark_sim.py`)

- Experiment `FT-BENCH-20261225-074006-fd97`: 11 of 70 held-out positives excluded by the family-level leakage audit (RNase_H 4, rve 5, RVP 1, RVT_1 1); 59 included.
- Training-only profile, training-only pairwise references, per-family 95th-percentile negative thresholds, 50 negatives per family (globin, shuffled, reversed, low complexity, random).
- Pooled (59 positives, 328 negatives): profile-HMM ROC-AUC 0.995 (95% CI 0.991–0.998), PR-AUC 0.975, sensitivity 1.000, specificity 0.933; pairwise ROC-AUC 0.994 (0.979–1.000), PR-AUC 0.986, sensitivity 0.983, specificity 0.930; integrated ROC-AUC 1.000, PR-AUC 1.000, sensitivity 1.000, specificity 0.976. Leave-one-family-out calibration Brier 0.00277.
- Per-family positives are few (5–10), so per-family intervals are wide (e.g. rve profile-HMM ROC-AUC 0.990, CI 0.952–1.000; RNase_H 1.000, CI 1.000–1.000 with 6 positives). The integrated score is calibrated on the same negative controls; its perfect pooled separation is not a generalizable accuracy estimate.
- Full Pfam HMM comparison on the same test set: `benchmark_reference_leaky.csv` (not leakage-free; e.g. RVT_1 sensitivity 0.333, rve 0.400 with the Pfam GA threshold).
- Synthetic protein degradation: 1,836 replicates; detection declines with substitution rate and truncation, as expected (e.g. protein substitution integrated detection 1.000 / 0.750 / 0.750 / 0.333 at rates 0.0 / 0.2 / 0.4 / 0.6; truncation retain 0.75 / 0.50 / 0.35 integrated 0.833 / 0.500 / 0.000). Synthetic DNA constructs: 392.
- These synthetic results test algorithmic behaviour only; they are not biological validation.

### 2.4 Cross-species evidence (`results/builtin/cross_species.json`, `tests/test_v11_scientific.py`)

- Family thresholds (95th percentile of per-window-maximum shuffled null; 29 usable windows, 2 shuffles, up to 40 sampled fragments per window; n_null = 58 per family): RVT_1 18.14, RVT_2 18.41, RNase_H 17.09, rve 17.96, zf-Integrase 20.49, RVP 17.24, Gag_p24 17.53 bits. Null means 14.0–15.9 bits; null maxima 18.1–24.7 bits.
- Built-in result: 198 of 200 candidates `supported_ancestral_consistent`, 2 `not_detected_in_ortholog_windows`; all 15 elements `consistent_with_ancestral_presence` with 3–5 supporting species each.
- Honest reading: the evidence is weakly discriminative in this four-locus ERV-rich panel because the same domain families occur in ortholog windows. It shows domain-level presence in a gene-anchored ortholog window, not base-pair orthology of an insertion. Paralogy, independent insertions and host-gene domains cannot be excluded. No horizontal transfer or insertion age is inferred. `no_ortholog` windows (15 of 44) are unresolved, never absence.
- Tests confirm: support requires calibrated threshold + confirmed anchor orthology + N fraction <= 0.05; legacy boolean support flags alone cannot grant category 4; missing ortholog evidence gives unresolved classes; thresholds are reproducible and flagged `insufficient_null` below 20 window maxima.

### 2.5 Candidate categories and results (`results/builtin/`)

- Experiment `FT-BUILTIN-20261225-070429-64f7` (1,003 s): 44 regions, 10,550 fragments, 679 pairwise-screened, 200 calibrated candidates, 150 focal.
- Categories (all / focal): category 1 = 21 / 21; category 2 = 73 / 73; category 3 = 52 / 2; category 4 = 54 / 54; category 5 = 0 / 0. Statistically supported or higher: 106 (56 focal); 5 candidates inconclusive at resolution limit; 112 candidates adaptively extended.
- Profile-HMM significant (BH q <= 0.05 with coverage/composition rule): 71 candidates; pairwise significant: 97 candidates; union with coverage/composition rules: 106. Benjamini-Yekutieli at q <= 0.05: 75 profile-HMM, 0 pairwise.
- Category 4 candidates span all seven families (RVT_1 14, RVP 11, rve 8, RNase_H 6, RVT_2 6, Gag_p24 5, zf-Integrase 4). Category 5 is empty; no candidate is experimentally validated or literature-curated.
- Data integrity: `validate_dataset('data/builtin')` valid, 168 files checked, 141 provenance entries. Tampering is detected in a test; download failure raises.

## 3. What could not be validated here

- No public URL or hosted deployment exists; the app was started locally and checked by tests.
- No experimental or literature validation of candidates.
- Genomes were not surveyed genome-wide; the panel is four 80 kb human loci with 10 other vertebrates.
- No base-level alignment in non-human species and no non-human repeat annotation; insertion orthology is untested.
- PyHMMER cross-check depends on the host; results were produced with the FOSSILTRACE ftpv engine regardless.
