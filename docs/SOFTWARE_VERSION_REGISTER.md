# Software Version Register

FOSSILTRACE version 1.0.0 · register date 2026-12-24

## Application

| Component | Version | Location |
|---|---|---|
| FOSSILTRACE | 1.0.0 | `fossiltrace/__init__.py` |
| Streamlit entry point | `app.py` | repository root |
| Dashboard modules | 18 pages | `fossiltrace/dashboard/` |
| Profile-HMM engine | `ftpv_profile_viterbi` (FOSSILTRACE 1.0.0) | `fossiltrace/hmm.py` |
| Pairwise aligner | affine-gap Smith-Waterman, BLOSUM62, gap 11/1 (FOSSILTRACE 1.0.0) | `fossiltrace/align.py` |
| Reference library | 1.0.0 | `data/builtin/references/reference_library.json` |
| Built-in dataset | `FOSSILTRACE_BUILTIN_v1` | `data/builtin/dataset.json` |

## Build and test environment (verified)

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
| requests | 2.34.2 | dataset acquisition | pinned in `requirements.txt`; used only by `scripts/build_dataset.py` and `scripts/verify_references.py` (not needed at app runtime) |
| pytest | 9.2.0 | tests | development |
| pytest-cov | 7.1.0 | coverage | development |
| coverage | 7.18.0 | coverage | development |
| biopython | 1.89 | optional GenBank/SeqIO back-end | optional; imported opportunistically, built-in fallback exists |
| pyhmmer | 0.12.1 | optional HMMER back-end | installed but **not usable** on the build host (Application Control policy blocks compiled extension); reported truthfully |

Web framework and transitive packages pinned in `requirements.lock.txt`
(Streamlit dependencies: altair 6.4.0, pyarrow 26.0.1, etc.). `pip check`
reported "No broken requirements found".

Notes:

- `scikit-learn` was uninstalled during validation after the benchmark metrics
  were rewritten in numpy. The built-in manifest generated before that change
  still lists `scikit-learn 1.10.0` in its captured `software_versions`; it is
  a historical record of the environment at run time. Benchmark and simulation
  manifests list the environment after removal. No shipped code imports
  scikit-learn (`grep -r sklearn fossiltrace scripts tests` returns nothing).
- `requirements.txt` contains only the required runtime packages plus
  commented-out optional entries (`biopython`, `pyhmmer`).
- No external bioinformatics executables are used or required (BLAST+, HMMER,
  MAFFT are absent by design; the optional-tool detector reports what is
  available on the host).

## Platform used for validation

Windows 11 (10.0.26300), x86-64, Git Bash. No Linux/macOS run was performed;
the code is pure Python with platform-independent paths and should behave the
same, but this was not verified.
