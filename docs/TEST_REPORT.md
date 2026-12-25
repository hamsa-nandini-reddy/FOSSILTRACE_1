# FOSSILTRACE v1.1.0 — Test Report

Date 2026-12-25. Final full-suite run on the delivered working tree.

## Summary

| Result | Value |
|---|---|
| Command | `.venv/Scripts/python.exe -m pytest tests -q --junitxml=reports/test_results.xml --cov=fossiltrace --cov-report=term --cov-report=xml:reports/coverage.xml --cov-report=html:reports/coverage_html` |
| Exit status | 0 |
| Tests | 122 collected: **121 passed, 1 skipped, 0 failed** |
| Duration | 74.14 s |
| Coverage (statement) | 68% (6,922 statements, 2,216 missed) |
| Artifacts | `reports/test_log.txt`, `reports/test_results.xml`, `reports/coverage.xml`, `reports/coverage_html/index.html` |

The one skipped test is `tests/test_v11_scientific.py::test_user_upload_candidates_cannot_reach_category_4_without_cross_species_evidence`: it asserts on saved user-upload experiment outputs and skips because no user experiment outputs are present in the delivered workspace (user uploads are not shipped in the release). The user pathway itself is covered by `tests/test_integration_user.py`, which passed.

## Test modules and what they cover

| Module | Focus |
|---|---|
| `tests/test_v11_scientific.py` (new) | Smith-Waterman vs Biopython PairwiseAligner; profile scoring vs shuffled controls; profile parameters; training-only profile builder separation; leakage audit (identical, near-duplicate excluded, remote kept); training/test disjointness; cross-species support rules (calibrated threshold + anchor orthology + N fraction; hit without anchor; not detected; legacy 15-bit flag rejection); window-max family null reproducibility and `insufficient_null`; historical v1.0.0 results separate from current; synthetic results separate from biological; user-upload isolation; dataset tampering detected; acquisition failure raises `DownloadError` |
| `tests/test_statistics_candidates.py` | Empirical p resolution; adaptive calibration reproducibility; monomer/dinucleotide/reversed/random nulls; BH ties and edge cases; BY; resolution-limited candidates not promoted; tail-model gating on Gumbel vs exponential samples; category rules 1-5; composition-bias guard; legacy cross-species flag rejection |
| `tests/test_dashboard.py` | 20 pages exactly; every page renders under Streamlit AppTest without exception against real bundled results; labels and navigation |
| `tests/test_reporting.py` | 26 section keys including version comparison; all required sections present and non-trivial; Markdown has 25. Conclusions and 26. References; PDF starts with `%PDF-` and is > 20 KB; references present; benchmark metrics appear |
| `tests/test_benchmark_sim.py` | Leakage audit counts equal labelled scores; per-family score counts; audit and training-profile files written; degradation conditions; simulation uses training-only profile; synthetic separation |
| `tests/test_integration_user.py` | User upload pathway end to end (explicit replicate options disable adaptive extension; cross-species status `not_assessed`; category <= 3) |
| Engine, genome, alignment, reference, validation, experiment and utility test modules | Parsing, six-frame translation, coordinate mapping, HMM traceback, pairwise alignment, empirical helper functions, manifests and checksums |

## Independent checks run outside pytest

| Check | Result |
|---|---|
| `scripts/validate_tail_model.py` | 120 Gumbel nulls accepted 120/120; 120 exponential nulls rejected 120/120; fitted/true ratio at null max + 0.5 beta: median 1.03 (q05 0.68, q95 1.59); written to `reports/tail_model_validation.json` |
| `scripts/validate_engine_vs_pyhmmer.py` | Compared on 3 families: RVT_1 train min 142.2 bits vs shuffled max 18.6; rve 47.2 vs 14.5; RNase_H 115.6 vs 14.6; Spearman rho 1.0 / 1.0 / 0.6; PyHMMER reported 0 shuffled sequences; written to `reports/engine_validation.json` |
| `validate_dataset('data/builtin')` | valid, 168 files checked, 141 provenance entries |
| `pip check` | No broken requirements found |
| `launchers/setup.ps1 -CheckOnly` | exit 0 (environment diagnostics OK) |
| `launchers/run.ps1 -CheckOnly` | exit 0 (after replacing removed `sklearn` import with `fossiltrace` version check) |
| Streamlit local start | `127.0.0.1:8501` index HTTP 200 (2,943 bytes), `/_stcore/health` HTTP 200 body `ok`; server stopped after check |
| Data pipeline runs | Built-in v1.1.0 (`FT-BUILTIN-20261225-070429-64f7`, 1,003 s), benchmark (`FT-BENCH-20261225-074006-fd97`), simulation (`FT-SIM-20261225-074555-8b40`), report generation (Markdown + PDF) all exited 0 |

## Notes

- The host allows `Bio.Align` and `pyhmmer` imports at test time; if a host blocks them the related tests skip or the fallback paths are used, and the pipeline remains on the FOSSILTRACE ftpv engine.
- One Biopython `GenBank` parser warning appears from a minimal test fixture; it does not affect results.
- Tests were not run on Linux or macOS.
