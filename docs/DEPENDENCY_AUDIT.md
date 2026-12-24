# Dependency Audit

Date: 2026-12-24 · environment: `.venv` (Python 3.12.10, Windows 11)

## `pip check`

```
No broken requirements found.
```

## Runtime dependency set (`requirements.txt`)

| Package | Pinned | Import tested | Notes |
|---|---|---|---|
| numpy | 2.5.5 | yes | core arrays, alignment DP, HMM Viterbi |
| pandas | 3.1.2 | yes | tables, CSV, calibration bins |
| scipy | 1.18.1 | yes | distributions, genpareto import kept for helper; Gumbel method of moments implemented directly |
| matplotlib | 3.11.2 | yes | figures |
| streamlit | 1.69.0 | yes | dashboard; AppTest used in tests |
| reportlab | 5.2.0 | yes | PDF report |
| pillow | 13.0.0 | yes | image handling (Streamlit dependency) |
| requests | 2.34.2 | yes | HTTP client for `scripts/build_dataset.py` and `scripts/verify_references.py` only; the app makes no network calls at runtime |

Removed during validation: **scikit-learn** — the host Application Control
policy blocks `sklearn.metrics` compiled modules. Benchmark metrics and
logistic calibration were reimplemented in numpy and covered by unit tests
(identical results on test cases; benchmark and simulation re-executed without
sklearn). No shipped code imports sklearn.

Optional (not in `requirements.txt`):

| Package | Pinned in lock | State on build host | Fallback |
|---|---|---|---|
| biopython | 1.89 | imports; compiled alignment/parser components may be blocked by host policy | built-in Smith-Waterman, built-in minimal GenBank parser |
| pyhmmer | 0.12.1 | import blocked by host policy ("not usable on this host") | built-in ftpv profile-HMM engine |

## System executables

None required. `detect_optional_tools()` reports whether `blastp`, `blastx`,
`hmmsearch`, `hmmbuild`, `mafft`, `muscle`, `iqtree` happen to exist on the
host; they are never invoked by the core pipeline.

## Supply-chain and safety observations

- All dependencies are tagged PyPI releases pinned to exact versions; the
  exact resolved environment is in `requirements.lock.txt` (55 pinned lines at
  the final freeze, including Streamlit transitives such as altair, pyarrow,
  protobuf, tornado, pillow).
- No dependency is installed from a git URL or local path.
- No credentials, API keys or tokens are required by the application.
- Uploaded data never leaves the machine except through the user's browser to
  the locally running Streamlit server.
- The only outbound network calls are in `scripts/build_dataset.py` and
  `scripts/verify_references.py` (public UCSC, Ensembl, InterPro/Pfam, UniProt,
  NCBI E-utilities, Crossref endpoints) and they are not called at app runtime.

## Reproduce the audit

```
.venv\Scripts\python -m pip check
.venv\Scripts\python -m pip install --dry-run -r requirements.txt
.venv\Scripts\python -m pip freeze > requirements.lock.txt   (only to regenerate)
```
