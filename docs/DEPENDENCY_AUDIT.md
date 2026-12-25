# FOSSILTRACE v1.1.0 — Dependency Audit

Audit date 2026-12-25 (environment: `.venv`, Python 3.12.10, Windows 11 x86-64).

## 1. `pip check`

`python -m pip check` -> `No broken requirements found.`

## 2. Runtime packages (required, pinned in `requirements.txt`)

| Package | Version | Role |
|---|---|---|
| numpy | 2.5.5 | numerical core |
| pandas | 3.1.2 | tables |
| scipy | 1.18.1 | statistical distributions |
| matplotlib | 3.11.2 | report figures, dashboard plots |
| streamlit | 1.69.0 | dashboard (20 pages) |
| reportlab | 5.2.0 | scientific report PDF |
| pillow | 13.0.0 | images |
| requests | 2.34.2 | dataset/reference rebuild scripts only; not used at app runtime |

Transitive Streamlit dependencies are pinned in `requirements.lock.txt`.

## 3. Optional packages (commented out in `requirements.txt`)

| Package | State in build `.venv` | Use in v1.1.0 |
|---|---|---|
| biopython | 1.89 installed; `Bio.Align` imports successfully on this host | Optional GenBank/SeqIO parsing and independent reference in tests (`PairwiseAligner` vs `fossiltrace.align.local_align`). Not required at run time. |
| pyhmmer | 0.12.1 installed; imports successfully on this host at audit time (an earlier check on the same host was blocked by Application Control, so availability is not guaranteed on other machines) | Optional `pyhmmer_search` comparison helper only. The pipeline always records `engine = ftpv_profile_viterbi`; results in this release were produced by the FOSSILTRACE ftpv engine. Reported truthfully in the app. |

## 4. Development packages

pytest 9.2.0, pytest-cov 7.1.0, coverage 7.18.0. No test imports scikit-learn (removed in v1.0.0 validation).

## 5. External executables

None required. BLAST+, HMMER, MAFFT are not used by design. The optional-tool detector reports only what is present on the host.

## 6. Unrelated local addition

`requirements.txt` contains `temporalio==1.37.0; python_version >= "3.11"` and the project tree has a `temporal/` folder. These are pre-existing local changes not authored for, and not imported by, FOSSILTRACE v1.1.0. The `temporal/` folder is excluded from the release ZIP (see `docs/DEPLOYMENT_GUIDE.md`); the `temporalio` line remains in `requirements.txt` unchanged. The dependency resolves without conflict (`pip check` clean) and does not affect the application. Removing it from the release requirements is a user decision; it was left unchanged to preserve the user's files.

## 7. Security notes

- No secrets, API keys or tokens are stored in the repository; no `.env` file is packaged.
- The app makes no outbound network calls at run time; all data are bundled and checksum-verified.
- Uploaded files are written to an isolated experiment folder with sanitised names and size limits (`maxUploadSize = 60`).
- `requests` is used only by offline rebuild scripts (`scripts/build_dataset.py`, `scripts/verify_references.py`).
