# FOSSILTRACE v1.1.0

**Reconstructing Ancient Mobile-Element Evolution from Degraded Genomic Protein Fossils**

FOSSILTRACE is an independent computational genomics and evolutionary biology research platform. It tests whether degraded protein-coding remnants of ancient mobile genetic elements and viral integrations can be detected in modern vertebrate genomes, and whether they can be distinguished from random sequence similarity using independent computational, statistical and evolutionary evidence.

This is the **v1.1.0 scientific correction and revalidation release**. The v1.0.0 results are archived in `results/historical_v1.0.0/` and git tag `v1.0.0`; see `docs/V1.0_TO_V1.1_COMPARISON.md` and `CHANGELOG.md` for what changed and why.

It is a complete, locally launchable application with two working pathways that share one tested analysis engine:

- **Pathway A — Built-in real biological investigation.** Four real human GRCh38/hg38 80 kb ERV loci, RepeatMasker annotations, gene-anchored ortholog windows from ten other vertebrates (Ensembl release 116), curated Pfam release 116 profiles and protein references, executed end to end with results bundled.
- **Pathway B — Analyze Your Own Dataset.** Upload DNA or protein sequences, annotations, reference proteins or metadata; the same engine runs in an isolated, checksummed experiment directory. Uploads have no ortholog table, so cross-species evidence is `not_assessed` and category 4/5 cannot be reached there.

The **20-page Streamlit dashboard** gives access to every component. Built-in biological, benchmark, synthetic-simulation, historical and user-uploaded results are kept strictly separate and labelled.

---

## Quick start (Windows)

1. Install Python 3.11+ (64-bit) from python.org and tick *Add python.exe to PATH*.
2. Double-click **`setup_fossiltrace.bat`** (creates `.venv`, installs pinned packages, runs environment diagnostics).
3. Double-click **`run_fossiltrace.bat`** (starts the app at http://127.0.0.1:8501 and opens the browser).
4. Press **Ctrl+C** in the console to stop safely. Results are saved under `experiments/`.

PowerShell users can run `launchers/setup.ps1` and `launchers/run.ps1` (both accept `-CheckOnly` for a dry run).

Any OS with Python 3.11+:

```bash
python -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt     # Windows
# POSIX: .venv/bin/python -m pip install -r requirements.txt
.venv/Scripts/python.exe -m streamlit run app.py --server.address 127.0.0.1 --server.port 8501
```

No external bioinformatics executables (BLAST+, HMMER, MAFFT) are needed and no network access is needed at run time. Internet is needed only to rebuild the dataset or re-verify DOIs. Optional packages `biopython` and `pyhmmer` are commented out in `requirements.txt`; when available they are used only for optional comparisons and reported truthfully.

See **`docs/DEPLOYMENT_GUIDE.md`** for Windows troubleshooting and Streamlit Community Cloud steps.

---

## The research question

> Can degraded protein-coding remnants of ancient mobile genetic elements and viral integrations be detected in modern vertebrate genomes and distinguished from random sequence similarity using independent computational, statistical and evolutionary evidence?

The investigation addresses seven questions: RQ1 degradation (do degraded remnants keep detectable domain signal?); RQ2 domains (which protein domains stay recognisable?); RQ3 statistical significance (how much evidence survives empirical calibration and multiple-testing correction?); RQ4 compositional bias (does composition explain the signal?); RQ5 comparative evidence (is the family present in gene-anchored ortholog windows of other vertebrates?); RQ6 ambiguity (which candidates stay unresolved?); RQ7 survivors (which candidates survive all justified evidence levels?).

---

## What v1.1.0 corrects

1. **No Gumbel-tail p-values as evidence.** Only empirical p = (1 + #{null >= observed}) / (1 + n) is used, with resolution 1/(n+1) recorded per candidate. The optional Gumbel model lives in `fossiltrace/tail_model.py`, is gated by n >= 500, a Kolmogorov-Smirnov fit test and a bounded extrapolation limit, and never affects q-values or categories.
2. **Adaptive calibration.** Stage 1 uses 99 profile-HMM and 49 pairwise null replicates; promising candidates at the resolution floor are extended to 499 profile-HMM (resolution 0.002) and 99 pairwise (resolution 0.01) with deterministic seeds. Candidates whose resolution cannot survive correction are labelled inconclusive (category 2).
3. **Declared testing family and FDR assumptions.** Benjamini-Hochberg is primary within the declared family (calibrated candidates), Benjamini-Yekutieli is recorded as a sensitivity, and `global_fdr_claim = false` is explicit: q-values are conditional on the prescreen and are not a genome-wide FDR.
4. **Multiple null models matched to the question.** Amino-acid shuffle, dinucleotide-preserving DNA shuffle, reversed sequence, random sequence, window-matched shuffled family nulls, benchmark negative controls.
5. **Cross-species evidence redesigned.** The v1.0.0 "15 bits in another species" rule is removed. Family thresholds are the 95th percentile of a composition-matched null for the per-window MAXIMUM family score (up to 40 sampled fragments per usable ortholog window, two shuffles each, 29 windows). Support requires a confirmed anchor-gene orthology window, N fraction <= 0.05 and a family score above the threshold. `no_ortholog` is unresolved, never absence. Horizontal transfer is never inferred.
6. **Evidence lines counted correctly.** Profile-HMM and pairwise similarity to the same family are correlated views and count as ONE line. Category 4 requires category 3 + RepeatMasker ERV context + ortholog-window support. Category 5 requires category 4 + strict curated external match + intact domain.
7. **Leakage-free benchmark.** A family-level audit excludes test positives identical to training records or with >= 40% identity over >= 50% query coverage (11 of 70 excluded; list in `results/benchmark/benchmark_leakage_audit.csv`). Primary scores use training-only profiles (`fossiltrace/profile_build.py`, not hmmbuild) on the Pfam seed alignment; full Pfam HMM numbers are reported separately as not leakage-free.
8. **Provenance and integrity enforced.** 141 provenance entries and 168 files are re-hashed at load; tampering is a hard failure. Historical, benchmark, simulation and user results are separate domains.

---

## Built-in results at a glance (v1.1.0, experiment `FT-BUILTIN-20261225-070429-64f7`)

- 44 genomic windows, 10,550 translated fragments, 679 pairwise-screened, 200 calibrated candidates (150 focal ERV fragments).
- 112 candidates received adaptive replicate extension; 5 candidates stayed inconclusive at the reached resolution and are exploratory (category 2), not significant.
- Empirical significance (BH q <= 0.05 in the declared family with coverage and composition rules): 71 profile-HMM candidates, 97 pairwise candidates, 106 candidates in the union. Under the conservative Benjamini-Yekutieli sensitivity, only profile-HMM signals survive (75 candidates; 0 pairwise).
- Gumbel diagnostic: never fitted for this run (77 `insufficient_n`, 123 `observed_within_null`), so no extrapolated p-value is reported.
- Cross-species evidence: 198 candidates `supported_ancestral_consistent`, 2 `not_detected_in_ortholog_windows`; all 15 ERV elements `consistent_with_ancestral_presence` (3–5 supporting species each). This is domain-level presence in gene-anchored ortholog windows, not proof of the same insertion; in this ERV-rich four-locus panel the criterion is weakly discriminative.

| Category | All candidates | Focal ERV candidates | v1.0.0 (all / focal) |
|---|---|---|---|
| 1 Uninformative similarity | 21 | 21 | 24 / 24 |
| 2 Exploratory candidate (incl. inconclusive) | 73 | 73 | 114 / 108 |
| 3 Statistically supported candidate | 52 | 2 | 44 / 0 |
| 4 Independently supported candidate | 54 | 54 | 18 / 18 |
| 5 Biologically validated candidate | 0 | 0 | 0 / 0 |

Category 4 candidates come from all seven families: RVT_1 14, RVP 11, rve 8, RNase_H 6, RVT_2 6, Gag_p24 5, zf-Integrase 4. **Category 5 is empty**: no candidate met the strict curated-match plus intact-domain rule; candidates are computational candidates for literature curation, not experimentally validated fossils.

### Benchmark (leakage-free, experiment `FT-BENCH-20261225-074006-fd97`)

70 held-out UniProt positives, 10 globin negatives; 11 positives excluded by the family-level leakage audit; 59 positives and 328 negative controls scored (387 sequences).

| Method | Pooled ROC-AUC (95% CI) | PR-AUC | Sensitivity | Specificity | F1 |
|---|---|---|---|---|---|
| Training-only profile HMM | 0.995 (0.991–0.998) | 0.975 | 1.000 | 0.933 | 0.843 |
| Training-only pairwise | 0.994 (0.979–1.000) | 0.986 | 0.983 | 0.930 | 0.829 |
| Integrated score | 1.000 (1.000–1.000) | 1.000 | 1.000 | 0.976 | 0.937 |

Leave-one-family-out logistic calibration Brier score 0.00277. Per-family positives are few (5–10), so per-family intervals are wide; the integrated score uses fixed weights calibrated on the same negative controls and its pooled separation is not a generalizable accuracy estimate. Full Pfam HMM on the same test set is in `results/benchmark/benchmark_reference_leaky.csv` (not leakage-free). Synthetic degradation results (1,836 protein replicates, 392 DNA constructs) test algorithmic behaviour only and are not biological validation.

---

## What FOSSILTRACE does not claim

- No extrapolated p-values smaller than the calibration resolution are used as evidence.
- q-values are conditional on the declared testing family and prescreen; there is no genome-wide FDR claim.
- Cross-species support is domain-level presence in a gene-anchored ortholog window; it does not prove the same insertion. Paralogy, independent insertions and host-gene domains cannot be excluded. `no_ortholog` is unresolved, not absence.
- No horizontal transfer or insertion age is inferred from sequence similarity alone.
- No candidate is experimentally validated or literature-curated; category 5 is empty.
- Synthetic benchmark and simulation results are never biological findings.
- The full list is in `docs/KNOWN_LIMITATIONS.md` and in the report (section 22).

---

## The 20 dashboard pages

Research Overview · Built-in Research Investigation · Data Provenance · Genome Explorer · Six-Frame Translation ·
Protein Reference Library · Homology Search · Statistical Significance · Candidate Discovery · Cross-Species Evidence ·
Evolutionary Comparison · Phylogenetic Analysis · Benchmark Laboratory · Simulation Laboratory · Candidate Evidence Viewer ·
Analyze Your Own Dataset · Experiment Manager · Report Generator · Reproducibility · Documentation and Limitations.
(Defined in `app.py`; the sidebar shows all 20 pages.)

---

## Repository layout

```
app.py                     Streamlit entry point (20 pages)
fossiltrace/
  pipeline.py              shared engine for built-in and user pathways
  genome.py                FASTA/annotation parsing, six-frame translation
  hmm.py                   ftpv profile-HMM Viterbi engine (not HMMER)
  align.py                 affine-gap Smith-Waterman BLOSUM62 11/1 (not BLAST)
  statistics.py            empirical p, adaptive calibration, nulls, BH/BY, testing records
  tail_model.py            optional Gumbel diagnostic (never used for classification)
  cross_species.py         v1.1 cross-species evidence and orthology framework
  candidates.py            v1.1 candidate evidence rules
  profile_build.py         training-only profile builder for the benchmark (not hmmbuild)
  benchmark.py             leakage audit, training-only benchmark, synthetic degradation
  simulation.py            synthetic reading-frame disruption study
  reporting.py             25-section scientific report (Markdown + PDF)
  dashboard/               Streamlit pages
data/builtin/              frozen dataset FOSSILTRACE_BUILTIN_v1 (checksums, provenance)
results/
  builtin/                 current v1.1.0 built-in results
  benchmark/               current v1.1.0 benchmark
  simulation/              current v1.1.0 simulation
  historical_v1.0.0/       archived v1.0.0 outputs (seven-fold larger family, Gumbel p-values)
  figures/                 report figures
docs/                      methods, provenance, limitations, reproducibility, validation, test and version docs
reports/                   scientific report (MD + PDF), test log, JUnit XML, coverage, validation JSON
scripts/                   run_builtin, run_benchmark, run_simulation, generate_report,
                           validate_tail_model, validate_engine_vs_pyhmmer, build_dataset,
                           verify_references, package_release
tests/                     pytest suite
launchers/                 Windows PowerShell setup/run launchers
dist/                      release ZIPs + SHA-256 checksums
```

---

## Verification and tests

- Full pytest suite with coverage: `reports/test_log.txt`, `reports/test_results.xml`, `reports/coverage.xml`, `reports/coverage_html/index.html`; summary in `docs/TEST_REPORT.md`.
- Validation reports: `docs/SCIENTIFIC_VALIDATION_REPORT.md`, `reports/tail_model_validation.json`, `reports/engine_validation.json`.
- Engine checks: Smith-Waterman equals Biopython `PairwiseAligner` on probes; ftpv profile scores agree with PyHMMER on reported sequences (Spearman rho 1.0 for RVT_1 and rve, 0.6 for RNase_H) and separate training from shuffled controls.
- Dashboard: all pages rendered through Streamlit AppTest against the real bundled results; the app was started locally on 127.0.0.1:8501 and health-checked (see handover).
- Dataset: `fossiltrace.acquisition.validate_dataset('data/builtin')` -> valid, 168 files checked.

---

## Documentation index

- `docs/METHODS.md` — corrected methods (data, engines, null models, p-values, adaptive calibration, FDR, cross-species evidence, categories, benchmark, validation).
- `docs/KNOWN_LIMITATIONS.md` — limitations and honest uncertainties.
- `docs/DATA_PROVENANCE.md` — sources, releases, checksums, data-domain separation.
- `docs/REPRODUCIBILITY.md` — seeds, determinism, commands, verification.
- `docs/DEPLOYMENT_GUIDE.md` — deployment status and steps.
- `docs/DEPENDENCY_AUDIT.md` — dependency audit and security notes.
- `docs/SOFTWARE_VERSION_REGISTER.md`, `docs/DATABASE_VERSION_REGISTER.md` — version registers.
- `docs/SCIENTIFIC_VALIDATION_REPORT.md` — corrections and evidence of validation.
- `docs/TEST_REPORT.md` — test results and coverage.
- `docs/V1.0_TO_V1.1_COMPARISON.md` — side-by-side comparison of versions.
- `docs/references.md` — 35 literature references verified via Crossref.
- `reports/builtin/FOSSILTRACE_scientific_report.md` and `.pdf` — full 25-section report.

---

## License and citation

Code: MIT (`LICENSE`). Data: source-database terms recorded per file in `data/builtin/provenance_register.csv`. Cite via `CITATION.cff` (v1.1.0). Release package: `dist/FOSSILTRACE-v1.1.0.zip` with SHA-256 checksums (`dist/SHA256SUMS.txt`).

Public hosting was not performed in this environment (no repository remote or cloud credentials); the package and deployment guide are ready. The `temporal/` folder and the `temporalio` line in `requirements.txt` are pre-existing local additions not used by the application: `temporal/` is excluded from the release ZIP and the `temporalio` line remains in `requirements.txt` unchanged.
