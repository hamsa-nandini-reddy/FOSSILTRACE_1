# FOSSILTRACE Deployment Guide

This guide covers three ways to run FOSSILTRACE:

1. Windows laptop (double-click launchers, recommended for local use).
2. Any operating system with Python 3.11+ (manual commands).
3. Streamlit Community Cloud (public read-only demonstration).

FOSSILTRACE has no mandatory system executables (no BLAST+, HMMER, MAFFT) and
no mandatory external services or credentials. The built-in demonstration
dataset (`data/builtin/`, about 4 MB) and the built-in results
(`results/builtin/`, about 2 MB) are bundled so the dashboard works immediately
after launch.

---

## 1. Windows local launch

Requirements: Windows 10 or 11, Python 3.11 or newer (64-bit) from
https://www.python.org/downloads/windows/ with **"Add python.exe to PATH"**
ticked, and internet access for the first dependency installation.

1. Extract the release ZIP to a normal folder (for example `Documents\FOSSILTRACE`).
2. Double-click **`setup_fossiltrace.bat`**. It creates `.venv`, installs the
   pinned packages from `requirements.txt`, and prints environment diagnostics.
3. Double-click **`run_fossiltrace.bat`**. It starts Streamlit on
   `http://127.0.0.1:8501` and opens your browser. Keep the console window
   open while you work.
4. Safe shutdown: press **Ctrl+C** in the console window (or close it). All
   experiments are already saved on disk under `experiments\`.

Optional switches (run from a terminal in the project folder):

```
powershell -ExecutionPolicy Bypass -File launchers\setup.ps1 -CheckOnly
powershell -ExecutionPolicy Bypass -File launchers\run.ps1 -CheckOnly
powershell -ExecutionPolicy Bypass -File launchers\run.ps1 -Port 8502 -NoBrowser
```

Diagnostics and fixes:

| Message | Meaning | Fix |
|---|---|---|
| "Python 3.11 or newer was not found" | Python missing from PATH | Reinstall Python with "Add python.exe to PATH", reopen the terminal |
| pip install fails | No network / proxy / PyPI blocked | Check internet; retry `setup_fossiltrace.bat` |
| "a required Python package is missing or blocked" | Application-control policy blocked a compiled wheel | The core packages used by FOSSILTRACE (numpy, scipy, pandas, matplotlib, streamlit, reportlab, pillow) must be allowed; optional Bio/pyhmmer are not required |
| Port already in use | Another Streamlit is running | Use `-Port 8502` |

**What was tested on the build machine:** the PowerShell environment checks were
executed (`setup.ps1 -CheckOnly`, `run.ps1 -CheckOnly`, exit code 0), the
dependency installation was performed inside the project `.venv`
(`pip install -r requirements.txt` compatible with the pinned versions), and the
Streamlit server was started on `127.0.0.1` with the full dashboard rendered
through Streamlit's AppTest. A clean-machine run of the `.bat` files was not
performed because this build machine already had the environment; the `.bat`
files are thin wrappers around the tested PowerShell scripts.

---

## 2. Any operating system (manual)

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate     Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt       # pinned runtime dependencies
streamlit run app.py                  # opens http://127.0.0.1:8501
```

Optional: `pip install -r requirements.lock.txt` reproduces the exact build
environment (includes test tools and optional Bio/pyhmmer entries).

Reproduce the science from scratch (internet required, cached under
`build_cache/`):

```bash
python scripts/build_dataset.py        # re-acquire bundled biological data + checksums
python scripts/verify_references.py    # re-verify every DOI via Crossref
python scripts/run_builtin.py          # ~4-8 min: built-in investigation -> results/builtin/
python scripts/run_benchmark.py        # ~2-4 min: biological + synthetic benchmark -> results/benchmark/
python scripts/run_simulation.py       # ~1-2 min: synthetic simulation -> results/simulation/
python scripts/generate_report.py      # reports/builtin/FOSSILTRACE_scientific_report.{md,pdf}
python -m pytest tests -q              # unit, integration, integrity, dashboard tests
```

Writable locations can be redirected with environment variables
`FOSSILTRACE_DATA_DIR`, `FOSSILTRACE_RESULTS_DIR`, `FOSSILTRACE_EXPERIMENTS_DIR`,
`FOSSILTRACE_REPORTS_DIR`; all defaults are relative to the repository root, so
no absolute paths are required.

---

## 3. Streamlit Community Cloud

The repository is prepared for deployment from its root:

- Entry point: **`app.py`** (repository root).
- Dependencies: **`requirements.txt`** at the root, pinned to versions tested on
  Python 3.12. No compiled optional packages are listed (they are commented out),
  so installation does not depend on PyHMMER/Biopython wheels.
- No secrets, credentials, absolute paths or system executables are required.
- Bundled data: `data/builtin/` (~4 MB) and results (`results/`, ~5 MB) are part
  of the repository, so the built-in demonstration works immediately.

Steps:

1. Push this folder to a GitHub repository (the `.gitignore` excludes `.venv/`,
   `build_cache/`, caches, logs, `dist/` and user uploads).
2. On https://share.streamlit.io choose **New app** → repository → branch →
   main file `app.py` → Python 3.12 → Deploy.
3. Streamlit Cloud installs `requirements.txt` and runs `streamlit run app.py`.

Hosted resource notes:

| Feature | Hosted suitability |
|---|---|
| Read-only dashboard pages on bundled results (Overview, Investigation, Genome Explorer, Six-Frame Translation, Reference Library, Homology Search, Statistics, Candidate Discovery, Evolutionary, Phylogenetic, Evidence Viewer, Benchmark, Simulation, Report Generator, Docs) | Works within 1 GB RAM |
| Homology Search (single protein query) | Works (seconds) |
| Analyze Your Own Dataset (small uploads) | Works for small DNA/protein files; the default calibration cap in the UI is 80 candidates |
| Full built-in investigation live run (~10,550 fragments, 200 calibrations) | Needs several minutes and ~0.5–1 GB; on the free tier it may hit CPU/time limits. Results are already bundled, so this run is optional. |
| Full benchmark live run | Needs 2–4 minutes; bundled results are already shown |
| Writes to `experiments/` | Streamlit Cloud filesystems are ephemeral: experiments created in the hosted session disappear when the app restarts. Locally they persist. |

**Deployment was NOT performed from the build environment**: no public URL was
created or verified. The repository configuration was prepared and the app was
verified to start and render locally on `127.0.0.1`. Deploying to Streamlit
Cloud requires the user's GitHub account and is the only deployment step left
to the user.
