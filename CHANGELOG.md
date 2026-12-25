# Changelog

All notable changes to FOSSILTRACE are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and
the project uses semantic versioning.

## [1.1.0] — 2026-12-25

Scientific correction, revalidation and release-readiness release. v1.0.0
results remain archived in `results/historical_v1.0.0/` and git tag `v1.0.0`.

### Changed — statistics
- Empirical p-values only: `p = (1 + #{null >= observed}) / (1 + n)`, with
  resolution `1/(n+1)` and an `at_resolution_floor` flag recorded per
  candidate. Gumbel-tail p-values removed from classification; the extreme
  value model now lives in `fossiltrace/tail_model.py` as an optional
  diagnostic gated by `n >= 500`, a Kolmogorov-Smirnov fit test and a bounded
  extrapolation limit. Diagnostic values are stored in separate columns and
  never affect q-values or categories.
- Adaptive calibration: stage 1 uses 99 profile-HMM and 49 pairwise replicates;
  promising candidates sitting at the resolution floor are extended to 499
  profile-HMM (resolution 0.002) and 99 pairwise (resolution 0.01) with
  independent deterministic seeds. Candidates whose resolution cannot survive
  correction are labelled inconclusive (category 2), not significant.
- Multiple testing: Benjamini-Hochberg primary, Benjamini-Yekutieli recorded as
  a sensitivity. The testing family is declared explicitly as calibrated
  candidates; every run writes `statistics_metadata.json` with
  `global_fdr_claim = false` and conditional-FDR accounting.
- Null models: amino-acid shuffle, dinucleotide-preserving DNA shuffle
  (randomised Eulerian trail), reversed sequence, uniform random sequence,
  window-matched shuffled family nulls, benchmark negative controls.

### Changed — cross-species evidence
- Removed the v1.0.0 15-bit rule. New `fossiltrace/cross_species.py` computes
  family-specific screening thresholds as the 95th percentile of
  monomer-shuffled top fragments from ortholog windows (reproducible seed,
  `insufficient_null` below 20 values) and records full per-window evidence:
  region orthology status, orthology type, anchor gene, assembly, N fraction,
  family score, threshold and annotation context.
- Candidate statuses: `supported_ancestral_consistent`,
  `not_detected_in_ortholog_windows`, `no_ortholog_or_unavailable`,
  `hit_without_confirmed_anchor_ortholog`, `not_assessed`.
- Element-history classes: `consistent_with_ancestral_presence`,
  `human_only_or_unresolved`, `unresolved_hit_without_anchor_orthology`,
  `unresolved_no_ortholog`. `no_ortholog` is never treated as absence; no
  horizontal transfer or insertion age is inferred.
- Cross-species support requires a confirmed anchor-gene orthology window and
  a family score above the calibrated threshold. Legacy boolean flags alone can
  never grant category 4.

### Changed — candidate categories
- Category 4 requires category 3 + ERV annotation context + ortholog-window
  cross-species support (`supported_ancestral_consistent`); profile-HMM and
  pairwise similarity are correlated views and count as ONE evidence line.
- Category 5 requires category 4 + strict curated external protein match +
  intact domain coverage.
- Category 2 now includes resolution-limited inconclusive candidates.
- User uploads have no orthology table, so cross-species evidence is
  `not_assessed` and categories 4/5 cannot be reached.

### Changed — benchmark and simulation
- Family-level leakage audit: test positives identical to training sequences
  or with >= 40% identity over >= 50% query coverage are excluded and
  reported (`benchmark_leakage_audit.csv`).
- Training-only profiles from the new `fossiltrace/profile_build.py`
  (template local alignment + pseudocount emissions; not hmmbuild); training-
  only pairwise references.
- Full Pfam HMM results on the same test set written separately to
  `benchmark_reference_leaky.csv` and excluded from primary metrics.
- Primary metrics per family, pooled, by degradation condition, with bootstrap
  confidence intervals; independent hold-out calibration check; simulation
  uses the training-only profile and stays a separate synthetic category.

### Changed — reporting and dashboard
- Scientific report rebuilt with 25 sections plus a reference list
  (`reports/builtin/FOSSILTRACE_scientific_report.md` and `.pdf`): provenance,
  engines, null models, p-value resolution, declared testing family, FDR
  assumptions, category rules, benchmark audit, cross-species evidence,
  uncertainties, limitations, reproducibility and version comparison.
- Dashboard expanded to 20 pages, including new "Cross-species Evidence" and
  "Reproducibility" pages; v1.0.0 Gumbel wording removed from homology pages.
- Data provenance page distinguishes biological, benchmark, simulation,
  historical and user-upload results.

### Added — validation and tests
- `scripts/validate_tail_model.py` -> `reports/tail_model_validation.json`
  (Gumbel nulls accepted, exponential nulls rejected, ratio fitted/true
  recorded).
- `tests/test_v11_scientific.py`: engine validation (Smith-Waterman against
  Biopython `PairwiseAligner`, profile scores against shuffled controls),
  training-only profile separation, leakage audit, cross-species
  classification rules, legacy-rule rejection, historical/current separation,
  synthetic/biological separation, user-upload isolation, dataset tamper
  detection, acquisition failure.
- Updated statistics, dashboard, reporting and benchmark test modules.

### Added — documentation and release
- `README.md`, `CHANGELOG.md`, `CITATION.cff` updated to 1.1.0.
- `docs/METHODS.md`, `docs/KNOWN_LIMITATIONS.md`, `docs/DATA_PROVENANCE.md`
  (renamed from DATASET_PROVENANCE.md), `docs/REPRODUCIBILITY.md`,
  `docs/DEPLOYMENT_GUIDE.md`, `docs/DEPENDENCY_AUDIT.md`,
  `docs/SOFTWARE_VERSION_REGISTER.md`, `docs/SCIENTIFIC_VALIDATION_REPORT.md`,
  `docs/TEST_REPORT.md`, `docs/V1.0_TO_V1.1_COMPARISON.md`.
- `scripts/package_release.py` reads the version from the package and excludes
  the unrelated local `temporal/` folder, coverage HTML, logs and caches.
- Release package `dist/FOSSILTRACE-v1.1.0.zip` with SHA-256 checksums.

### Notes
- Public deployment was not performed (no GitHub remote or cloud credentials
  in this environment); the package and deployment guide are ready.
- `temporal/` and the `temporalio` entry in `requirements.txt` are pre-existing
  local changes not authored for this release and not used by the app.
  `temporal/` is excluded from the release ZIP; the `temporalio` line remains
  in `requirements.txt` unchanged.

## [1.0.0] — 2026-12-24

First complete release.

### Added — scientific engine
- Profile-HMM engine `ftpv` (HMMER3 text parser, local Viterbi log-odds scoring,
  traceback alignment, profile coverage; bits = raw/ln 2). PyHMMER is detected
  and used only if it imports; it is reported as unavailable on hosts with
  policy restrictions.
- Affine-gap Smith-Waterman aligner (BLOSUM62, gap open 11, gap extend 1) with
  a 3-mer prefilter for reference screening; never labelled as BLAST.
- Six-frame translation engine (both strands, all frames, stop-delimited
  fragments, partial fragments kept, ambiguous codons as X, genomic coordinate
  mapping for both strands).
- Transparent five-category candidate evidence framework with rule-based
  assignments; category 5 requires a curated external protein match and an
  intact domain plus ERV context and cross-species support.
- Composition-preserving shuffle null model with empirical estimator
  p = (1 + #{null >= observed}) / (1 + n), Gumbel tail calibration beyond the
  null maximum (`p_method = gumbel_tail`, non-parametric `p_empirical` kept),
  Benjamini-Hochberg FDR across the calibrated candidate family.
- Comparative analysis: gene-anchored ortholog windows, presence/absence
  matrices, ORF erosion metrics, domain retention; exploratory Neighbor-Joining
  phylogeny (centre-star MSA, p-distance, 100 bootstrap replicates) built only
  when quality gates pass.
- Real built-in dataset `FOSSILTRACE_BUILTIN_v1` (4 human ERV loci, 11-species
  ortholog windows, Pfam/InterPro 116 profiles, curated NCBI proteins,
  checksums and provenance for every file) and a separate user-upload pathway.
- Leakage-controlled benchmark and synthetic degradation simulation engines
  (categories kept separate from biological findings).
- 37 literature references verified through Crossref; `docs/references.md`.

### Added — application and release
- Streamlit dashboard, 18 pages, built-in and user upload workflows, QC,
  comparative, evolution, benchmark and reporting views.
- 25+ scientific-report sections, PDF via reportlab, figures, run manifests
  with software versions, seeds, parameters and data provenance.
- Windows launchers, dataset rebuild script, pytest suite, documentation set,
  release packaging script and `dist/FOSSILTRACE-v1.0.0.zip`.
