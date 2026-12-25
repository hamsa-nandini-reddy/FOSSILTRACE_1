# Software Version Register

FOSSILTRACE version 1.1.0 · register date 2026-12-25

## Application

| Component | Version | Location |
|---|---|---|
| FOSSILTRACE | 1.1.0 | `fossiltrace/__init__.py` |
| Streamlit entry point | `app.py` | repository root |
| Dashboard modules | 20 pages | `fossiltrace/dashboard/` |
| Profile-HMM engine | `ftpv_profile_viterbi` (FOSSILTRACE 1.1.0; not HMMER) | `fossiltrace/hmm.py` |
| Pairwise aligner | affine-gap Smith-Waterman, BLOSUM62, gap 11/1 (FOSSILTRACE 1.1.0; matches Biopython PairwiseAligner on tests) | `fossiltrace/align.py` (`SOFTWARE_VERSION = "1.1.0"`) |
| Training-only profile builder | FOSSILTRACE 1.1.0 (not hmmbuild) | `fossiltrace/profile_build.py` |
| Statistics | empirical p only, adaptive calibration, BH + BY, multiple-testing records | `fossiltrace/statistics.py` |
| Extreme-value diagnostic | Gumbel moments + KS gate, diagnostic only | `fossiltrace/tail_model.py` |
| Cross-species module | v1.1 thresholds and orthology evidence | `fossiltrace/cross_species.py` |
| Candidate categories | v1.1 rules | `fossiltrace/candidates.py` |
| Reference library | 1.0.0 | `data/builtin/references/reference_library.json` |
| Built-in dataset | `FOSSILTRACE_BUILTIN_v1` | `data/builtin/dataset.json` |
| Scientific report | 25 sections + references; Markdown and PDF | `reports/builtin/` |
| Archived v1.0.0 results | 1.0.0 | `results/historical_v1.0.0/`, git tag `v1.0.0` |

## Build and test environment (verified 2026-12-25)

| Package | Version | Role | State |
|---|---|---|---|
| Python | 3.12.10 | runtime | required |
| numpy | 2.5.5 | numerical core | required |
| pandas | 3.1.2 | tables | required |
| scipy | 1.18.1 | distributions | required |
| matplotlib | 3.11.2 | figures | required |
| streamlit | 1.69.0 | dashboard | required |
| reportlab | 5.2.0 | PDF | required |
| pillow | 13.0.0 | images | required |
| requests | 2.34.2 | dataset rebuild scripts only | not used at runtime |
| pytest | 9.2.0 | tests | development |
| pytest-cov | 7.1.0 | coverage | development |
| biopython | 1.89 | optional parser and test reference | optional; `Bio.Align` imports on this host |
| pyhmmer | 0.12.1 | optional HMM comparison | optional; imports on this host at audit time (earlier blocked by Application Control); pipeline engine remains `ftpv_profile_viterbi` |

`pip check`: No broken requirements found. Transitive packages are in `requirements.lock.txt`.

## What changed relative to v1.0.0

- Version strings: package `1.1.0`, aligner `1.1.0`, report and manifest `fossiltrace_version = 1.1.0`.
- New modules: `tail_model.py`, `cross_species.py`, `profile_build.py`, `dashboard/pages_v11.py`, `scripts/validate_tail_model.py`.
- Removed: Gumbel p-values as a classification basis; the 15-bit cross-species rule; the uncorrected FDR family; the leaky benchmark as a headline result.
- Archived: v1.0.0 results under `results/historical_v1.0.0/`; old outputs are never loaded as current.

## Platform

Windows 11 (10.0.26300), x86-64, Git Bash, Python 3.12.10. No Linux/macOS run was performed; code is pure Python with platform-independent paths.
