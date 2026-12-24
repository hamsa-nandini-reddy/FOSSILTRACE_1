# FOSSILTRACE — Automated Test Report

Run date: 2026-12-24 (log timestamp 13:47 local). Command:

```
.venv\Scripts\python.exe -m pytest tests -q --junitxml=reports/test_results.xml \
    --cov=fossiltrace --cov-report=term --cov-report=xml:reports/coverage.xml \
    --cov-report=html:reports/coverage_html
```

## Summary

| Metric | Value |
|---|---|
| Tests collected / run | **87** |
| Passed | **87** |
| Failed | 0 |
| Errors | 0 |
| Skipped | 0 |
| Duration | 38.4 s |
| Overall line coverage (`fossiltrace`) | **65%** (4034 statements, 2116 missed) |

Machine-readable artefacts: `reports/test_results.xml` (JUnit XML),
`reports/coverage.xml` (Cobertura), `reports/coverage_html/index.html`,
`reports/test_log.txt` (full console log).

## Tests by module

| File | Tests | What is covered |
|---|---|---|
| `test_genome_translate.py` | 16 | FASTA multi-line/empty/malformed/invalid/duplicate handling; nucleotide and protein validation; GC, entropy, low complexity; reverse complement; `slice_region`/`map_coordinates` plus and minus strand; codon and six-frame translation; stop-delimited segments; plus-strand and minus-strand fragment genomic coordinates cross-checked against the sequence; ambiguous codons; multiple fragments; protein→genomic mapping; GFF3/GTF parsing, invalid lines, out-of-bounds errors, attribute round-trip; GenBank minimal parser (Biopython/fallback) |
| `test_hmm_align.py` | 11 | ftpv HMM parse structure and garbage rejection; true-protein score vs composition-preserving shuffle; determinism; edge cases (empty, short, X-rich); `scan_profiles`/`profile_scan` agreement and string-free mode; PyHMMER availability triple; BLOSUM62 load; identical-sequence alignment (100% identity/coverage, coordinates); gapped homologue; unrelated and empty alignments; score-only mode; pairwise hit/search metadata; 3-mer prefilter |
| `test_statistics_candidates.py` | 13 | Composition-preserving shuffle; empirical p formula; never zero; tail calibration method switches only above null max; degenerate constant null; empty null; BH monotonicity, bounds and known value; null distribution reproducibility and seed sensitivity; null diagnostics percentile/tail p; bootstrap CI; five evidence categories with threshold edge cases; composition-bias penalty; alternative explanations |
| `test_validation_experiments.py` | 10 | Format detection; valid uploads; empty, header-less, invalid-character, duplicate-ID, oversized, mixed-type FASTA; GFF3/GTF/GenBank annotation validation and out-of-bounds error; metadata validation; experiment store categories, overwrite refusal, traversal guard, delete; manifest output verification (mismatch/missing); dataset checksum validation; reference library validity, family counts, deduplication, tampered-HMM detection; Stockholm parsing; verified-reference file integrity (35 references) |
| `test_integration_user.py` | 9 | Real protein upload end to end (engine, outputs, checksum, manifest verification, isolation from built-in mirror); real DNA upload with GFF3 annotation and labels CSV; rerun creates a new experiment without touching the original and reproduces counts; tamper detection and refusal to rerun tampered inputs; experiment deletion; phylogeny gates (insufficient taxa, insufficient similarity, valid tree + bootstrap); simulation determinism; protein detection on real RVT_1 vs scrambled control; ORF erosion and evolution table logic |
| `test_benchmark_sim.py` | 6 | ROC-AUC/PR-AUC/confusion metrics on perfect and partial separation, single-class edge case; bootstrap CI bounds; bundled benchmark outputs (3 methods, pooled metrics, 420 scores, control sets, synthetic protein and DNA summaries, calibration, figure, manifest, limitation text); bundled simulation outputs (levels, conditions, detection rates in [0,1], figure, manifest); dashboard text helpers |
| `test_reporting.py` | 3 | Built-in results completeness (10,550 fragments, categories, p>0, manifest completed, evolution/phylogeny/figures); all 17 report sections present, real numbers and verified references rendered; PDF starts with `%PDF-` and is > 20 KB; minimal-results report still renders |
| `test_dashboard.py` | 19 | `app.py` loads with exactly 18 sidebar pages in the required order; every page renders through `streamlit.testing.v1.AppTest` without exception or error banner against real bundled data |

## Coverage by module (from the run)

100%: `align.py`, `dashboard/__init__.py`. ≥90%: `candidates.py` (97), `evolution.py` (97), `config.py` (95), `reporting.py` (95), `hmm.py` (91), `homology.py` (91), `experiments.py` (90).
80–89%: `translate.py` (89), `pages_genome.py` (87), `dashboard/common.py` (86), `pages_overview.py` (86), `validation.py` (79), `genome.py` (78), `pages_homology.py` (78), `phylogeny.py` (78), `references.py` (76).
Below 70%: `statistics.py` (68), `utils.py` (68), `pages_bench.py` (67), `pages_evolution.py` (66), `pipeline.py` (65), `pages_user.py` (46), `simulation.py` (28), `benchmark.py` (25), `acquisition.py` (16).

Interpretation: the low coverage of `acquisition.py` and parts of `benchmark.py`/`simulation.py` reflects that dataset download and full benchmark/simulation runs are executed by scripts (real runs performed; results bundled and checked by tests) rather than inside unit tests, to keep the test suite fast. The untested parts are download/HTTP retry paths and the long benchmark loops, which were exercised by the actual script runs on the build machine (`builtin_run.log`, `bench_run.log`, `sim_run.log`).

## Tests of malformed inputs that are covered

Empty FASTA (error), data before header (error), duplicate identifiers (error),
missing identifier, invalid nucleotide/protein characters (error in validation,
warning in parser), empty sequence record (error), oversized upload (error),
GFF3 bad column count / non-integer coordinates / end<start / out-of-bounds
(errors), empty annotation, empty metadata table, metadata header without rows,
unknown experiment category, path traversal experiment id, tampered manifest
outputs (checksum mismatch/missing), tampered HMM file, tampered uploaded
input on rerun, invalid configuration category, insufficient sequence data for
a tree, single-class benchmark metrics, degenerate null distribution.

## Not covered by automated tests (and why)

- Live HTTP downloads in `acquisition.py` (network-dependent; exercised by the
  actual dataset build, checksums verified by tests).
- PyHMMER and Biopython compiled back-ends (blocked by host application-control
  policy; the fallback paths are tested).
- Live Streamlit browser clicks (verified by AppTest rendering of all 18 pages
  and by starting the real server; not by a headless browser).
- A clean-machine run of the `.bat` launchers (the PowerShell scripts were run
  with `-CheckOnly`; the server was started directly).
