# FOSSILTRACE v1.1.0 — Deployment Guide and Status

## 1. Current deployment status

- **Local:** verified launch in this session: the Streamlit app was started on `http://127.0.0.1:8501` and returned HTTP 200 for the index page (2,943 bytes) and for `/_stcore/health` (body `ok`); the server was then stopped. Windows launchers `launchers/setup.ps1` and `launchers/run.ps1` passed `-CheckOnly` dry runs (exit 0). All 20 pages rendered without exception under Streamlit AppTest in the test suite.
- **Public hosting:** NOT performed in this environment. No GitHub remote is configured, the `gh` CLI is not installed, and no GitHub or Streamlit Community Cloud credentials are available. No public URL exists for v1.1.0 and none is claimed.
- **Release package:** `dist/FOSSILTRACE-v1.1.0.zip` is complete and ready to upload.

## 2. What the user must authorize or do for public deployment

1. Create an empty GitHub repository (public or private) under the user's account.
2. Authorize pushing branch `release/v1.1.0` (or `main`) and tag `v1.1.0` to that repository, or run the push manually:
   ```bash
   git remote add origin https://github.com/<account>/<repo>.git
   git push -u origin release/v1.1.0
   git push origin v1.1.0
   ```
3. Optionally sign in at https://share.streamlit.io, choose "New app", select the repository, branch `release/v1.1.0` (or `main`), main file `app.py`, Python 3.12, and deploy.
4. No secrets are required: the app reads only bundled local data and user uploads; no network calls are made at run time.
5. Hosted resources: Streamlit Community Cloud gives limited CPU/RAM. The built-in investigation run (`Run investigation` on the overview page) takes minutes; for a fast hosted demo use `Run simulation` or upload a small FASTA. The app itself starts instantly because the bundled results are precomputed and loaded from `results/`.

## 3. Local installation

- Windows: double-click `launchers/setup.ps1` (creates `.venv`, installs pinned requirements, validates the bundled dataset) then `launchers/run.ps1` (starts Streamlit on 127.0.0.1:8501 and opens the browser). Both accept `-CheckOnly`.
- Any platform:
  ```bash
  python -m venv .venv
  .venv/Scripts/python.exe -m pip install -r requirements.txt   # POSIX: .venv/bin/python
  .venv/Scripts/python.exe -m streamlit run app.py --server.address 127.0.0.1 --server.port 8501
  ```
- Python 3.11+ (validated on 3.12). No compiled extension is needed: `pyhmmer` and `biopython` are optional and commented out in `requirements.txt`.

## 4. Streamlit configuration

`.streamlit/config.toml`: dark theme, headless server on 127.0.0.1:8501, `maxUploadSize = 60`, XSRF protection and CORS enabled, usage statistics disabled. These settings are compatible with Streamlit Community Cloud (address/port are overridden by the platform).

## 5. Files excluded from the release ZIP

`.venv`, git metadata, caches, logs, `dist/`, `experiments/user/*` uploads (only the empty placeholder is kept), build cache, coverage HTML reports, and the `temporal/` folder. `temporal/` and the `temporalio` line in `requirements.txt` are pre-existing local changes not authored for this scientific release; the app does not import them. The release ZIP leaves `temporal/` out so that the package contains only the reviewed application, data, results, tests and reports. The `temporalio==1.37.0; python_version >= "3.11"` line stays in the packaged `requirements.txt` unchanged (it resolves cleanly with `pip check` and is harmless, but it is not needed by the app); removing it is the user's decision. If the user wants `temporal/` shipped, it remains in the working tree and can be added later.

## 6. Deployment verification checklist (to run after hosting)

1. Open the public URL; wait for the Overview page.
2. Check the sidebar shows 20 pages and the footer shows an experiment ID and FOSSILTRACE v1.1.0.
3. Open "Documentation and Limitations" and confirm engine availability is shown truthfully.
4. Open "Cross-species Evidence" and "Reproducibility" pages; confirm data load without error.
5. Confirm no secrets appear in the repository (no `.env`, keys or tokens).

## 7. Rollback

- Local: restore the v1.0.0 zip `dist/FOSSILTRACE-v1.0.0.zip` or check out tag `v1.0.0`.
- Hosted: redeploy a previous commit from the Streamlit Cloud dashboard.
