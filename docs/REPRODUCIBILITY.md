# Reproducibility Guide

## One-command reproduction from scratch

```bash
# 1. Environment (Python 3.11+; tested with 3.12.10)
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt      # Windows
# source .venv/bin/activate && pip install -r requirements.txt   # Linux/macOS

# 2. Data acquisition from public databases (internet + cache build_cache/)
python scripts/build_dataset.py --refresh
python scripts/verify_references.py

# 3. Analyses (each creates a NEW experiment; never overwrites)
python scripts/run_builtin.py            # Pathway A, ~12 min on the build laptop
python scripts/run_benchmark.py          # biological + synthetic benchmark, ~5-10 min
python scripts/run_simulation.py         # synthetic degradation simulation, ~1-3 min

# 4. Report
python scripts/generate_report.py        # reports/builtin/FOSSILTRACE_scientific_report.{md,pdf}

# 5. Tests
python -m pytest tests -q
```

`python scripts/recompute_phylogeny.py` re-derives the exploratory phylogeny
from saved built-in fragments (used once to refresh the bundled tree after the
identity and p-distance definitions were made gap-inclusive).

## Determinism and recorded state

- **Master seed:** `random_seed = 20261224` in `fossiltrace/config.py`
  (overridable in the dashboard forms).
- **Per-candidate null seeds:** `master_seed + int(sha256(fragment_id)[:8], 16) % 1_000_000`
  for profile-HMM shuffles; pairwise seed = candidate seed + 7. The same seeds
  are stored in the manifests (`random_seeds`) and shown on Statistical
  Significance / Evidence Viewer pages.
- **Benchmark seeds:** fixed sequence (substitution/indel/truncation replication
  seeds 101/202, DNA seeds 7/13, bootstrap seed 7).
- **Simulation seeds:** seeds given in options (default 11/29/47) plus fixed
  offsets per condition; master seed for thresholds.
- **Phylogeny:** bootstrap seed = master seed + len(family).
- **Data versions:** `dataset.json` stores Ensembl release, UCSC genome
  (hg38/GRCh38), Pfam/InterPro release (116), retrieval timestamps, accessions,
  checksums. Software versions are captured in every manifest and on the
  Documentation page.

With identical inputs, pinned package versions and seeds, the pipeline is
deterministic. Floating-point results can differ in the last digits across CPU
architectures/BLAS builds.

## Experiment manifests

Every experiment directory (`experiments/<category>/<id>/`) contains
`manifest.json` with: experiment ID, category, description, timestamps, status,
inputs + SHA-256 checksums, parameters, random seeds, software versions,
database versions, data sources, processing steps, statistical assumptions,
warnings, errors, output file list and output SHA-256 checksums, plus `extra`
(privacy note, upload metadata, labels, `rerun_of`, summary counts).

- **Verify outputs:** Experiment Manager → *Verify outputs* (recomputes checksums).
- **Rerun:** Experiment Manager → *Rerun from manifest* → creates a new
  experiment; for user experiments the saved input files are re-hashed and the
  rerun is refused if an input changed.
- **Delete:** Experiment Manager → *Delete experiment* removes inputs, outputs
  and manifest (explicit confirmation required).

## Bundled results vs rerun results

`results/builtin/` mirrors the outputs of the bundled built-in experiment
(`FT-BUILTIN-20261224-074547-3f37`). `results/benchmark/` and
`results/simulation/` mirror the bundled benchmark and simulation experiments.
Live runs from the dashboard write to new experiment directories and
(optionally) refresh `results/`, which is expected: the dashboard shows the
latest mirrored run, and every run remains available under `experiments/`.

The built-in manifest records the inputs, parameters and seeds of the run whose
mirror is bundled. The phylogeny files were refreshed once with
`scripts/recompute_phylogeny.py` after the gap-inclusive identity/p-distance
definition was corrected (this is noted in the scientific validation report and
the known limitations); all other built-in outputs are from the run itself.

## Writable directory overrides

`FOSSILTRACE_DATA_DIR`, `FOSSILTRACE_RESULTS_DIR`, `FOSSILTRACE_EXPERIMENTS_DIR`,
`FOSSILTRACE_REPORTS_DIR` redirect all writes (used by the test suite to keep
test experiments out of the delivery tree). Defaults are relative to the
repository root; there are no absolute paths in the code.
