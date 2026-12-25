# FOSSILTRACE v1.1.0 — Reproducibility

## 1. Environment

- Python 3.12 (`.venv`), Windows 11. All code is pure Python; no compiled extension is required.
- Pinned dependencies in `requirements.txt` (numpy, pandas, scipy, streamlit, matplotlib, reportlab, etc.).
- Optional packages (biopython, pyhmmer) are listed as commented extras. The built-in ftpv profile-HMM engine and Smith-Waterman aligner always work without them. Availability is shown truthfully in the app (Documentation page, engine status tab).

## 2. Determinism

- One master seed (default `random_seed = 20261224`) controls the random generator for null models, subset selection, bootstrap and simulation.
- Deterministic per-fragment seeds: candidate seed = master seed + `sha256(fragment_id)[:8] % 1_000_000`; pairwise stage-1 = candidate seed + 7; adaptive profile-HMM extension = candidate seed + 100003; adaptive pairwise extension = candidate seed + 200003. Re-running on the same inputs and seed reproduces the same null draws, p-values, q-values and categories.
- Requesting adaptive calibration explicitly (non-None replicate options) disables the automatic extension so callers can run fixed, fast budgets.
- Every run records a manifest with: FOSSILTRACE version, dataset ID and checksum, parameters, software/engine versions, started/finished UTC, wall time, input checksums, statistical assumptions (empirical p only, adaptive calibration, multiple-testing family definition, conditional FDR flag, null models, permutation count), random seed, platform and warnings.
- `results/<category>/manifest.json` lets an independent reviewer re-run with identical parameters.

## 3. Reproducing the bundled results

From the project root (Git Bash on Windows or any POSIX shell):

```bash
.venv/Scripts/python.exe scripts/run_builtin.py            # built-in real investigation -> results/builtin/
.venv/Scripts/python.exe scripts/run_benchmark.py          # leakage-free benchmark        -> results/benchmark/
.venv/Scripts/python.exe scripts/run_simulation.py         # synthetic degradation study   -> results/simulation/
.venv/Scripts/python.exe scripts/validate_tail_model.py   # Gumbel diagnostic calibration -> reports/tail_model_validation.json
.venv/Scripts/python.exe scripts/generate_report.py       # 25-section report (MD + PDF)  -> reports/builtin/
```

The built-in run can take several minutes to tens of minutes because each candidate is calibrated by null replicates; the calibration stage prints progress every 10 candidates (HMM) / 5 candidates (pairwise).

## 4. Rebuilding the dataset (needs network)

```bash
.venv/Scripts/python.exe scripts/build_dataset.py --refresh
```

Rebuilding fetches current releases (Entrez/Ensembl/Pfam/InterPro/UCSC) and writes new checksums. The bundled snapshot corresponds to the releases in `docs/DATA_PROVENANCE.md`; a refresh will change hashes and may change quantitative results. The built-in run never downloads data.

## 5. Tests and coverage

```bash
.venv/Scripts/python.exe -m pytest tests -q --junitxml=reports/test_results.xml \
  --cov=fossiltrace --cov-report=term --cov-report=xml:reports/coverage.xml \
  --cov-report=html:reports/coverage_html | tee reports/test_log.txt
```

Reports: `reports/test_log.txt`, `reports/test_results.xml`, `reports/coverage.xml`, `reports/coverage_html/index.html`. Latest status is in `docs/TEST_REPORT.md`.

## 6. Verification commands

| Check | Command |
|---|---|
| Dataset integrity | `python -c "from fossiltrace.acquisition import validate_dataset; print(validate_dataset('data/builtin'))"` |
| SW vs Biopython | in `tests/test_v11_scientific.py` |
| Profile separation | `tests/test_v11_scientific.py` (training vs shuffled controls; profile parameters; identity controls) |
| Tail diagnostics | `python scripts/validate_tail_model.py` -> `reports/tail_model_validation.json` |
| Dependency consistency | `.venv/Scripts/python.exe -m pip check` |
| Launcher dry run | `powershell -NoProfile -ExecutionPolicy Bypass -File launchers/setup.ps1 -CheckOnly` and `launchers/run.ps1 -CheckOnly` |
| App health | start Streamlit on 127.0.0.1:8501, check HTTP 200 and `/_stcore/health` |

## 7. What must never be reproduced or mixed

- v1.0.0 outputs (`results/historical_v1.0.0/`, git tag `v1.0.0`) are archived only. Do not copy Gumbel p-values or v1.0.0 categories into v1.1.0 result files.
- Simulation and benchmark outputs are not biological findings; keep them in their own directories and labels.
- The host has Application Control; compiled PyHMMER may be blocked. This is recorded in the manifest and does not change results because the ftpv engine is the primary engine.
