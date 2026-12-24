# Changelog

All notable changes to FOSSILTRACE are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and
the project uses semantic versioning.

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
  when homologous signal is sufficient.
- Independent benchmark (held-out UniProt positives, globin negatives,
  shuffled/reversed/low-complexity/random controls, ROC-AUC/PR-AUC with
  bootstrap CIs, calibration, synthetic protein and DNA degradation) and
  configurable synthetic simulation with six-frame frameshift handling.

### Added — data
- Bundled real biological dataset: 4 human GRCh38/hg38 windows containing 15
  RepeatMasker ERV internal regions, 11-species vertebrate panel, 44
  gene-anchored ortholog window records (29 usable, 15 disclosed without
  orthologue), 7 Pfam profile HMMs, 70 reference proteins (58 Pfam seed
  representatives + 12 NCBI RefSeq curated records), 70 held-out UniProt
  positives, 10 globin negatives, provenance register and checksums.
- Dataset builder `scripts/build_dataset.py` with resumable, cached downloads
  from UCSC, Ensembl REST, InterPro/Pfam, UniProt and NCBI E-utilities.
- Crossref-verified literature library (35 references) in
  `docs/reference_library.json` and `docs/references.md`.

### Added — application
- 18-page Streamlit dashboard (`app.py`, `fossiltrace/dashboard/`): Research
  Overview, Built-in Research Investigation, Data Acquisition, Genome Explorer,
  Six-Frame Translation, Protein Reference Library, Homology Search, Statistical
  Significance, Candidate Discovery, Evolutionary Comparison, Phylogenetic
  Analysis, Benchmark Laboratory, Simulation Laboratory, Candidate Evidence
  Viewer, Analyze Your Own Dataset, Experiment Manager, Report Generator,
  Documentation and Reproducibility.
- Two independent pathways: built-in biological investigation and user uploads
  with validation, local-only processing, isolated experiment storage,
  checksums, manifests, reruns and deletion.
- Markdown + PDF scientific report generator from saved outputs.
- Windows launchers (`setup_fossiltrace.bat`, `run_fossiltrace.bat`),
  requirements files, Streamlit Cloud configuration and deployment guide.
- Automated test suite (unit, integration, data integrity, dashboard
  navigation), JUnit XML, coverage reports and test report.

### Known limitations
See `docs/KNOWN_LIMITATIONS.md` (PyHMMER/Biopython C extensions not testable on
the build host; small bundled panel; profile-HMM benchmark optimism; synthetic
experiments are not biological validation).
