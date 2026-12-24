# FOSSILTRACE

**Reconstructing Ancient Mobile-Element Evolution from Degraded Genomic Protein Fossils**

FOSSILTRACE is an independent computational genomics and evolutionary biology
research platform. It tests whether degraded protein-coding remnants of ancient
mobile genetic elements and viral integrations can be detected in modern
vertebrate genomes, and whether they can be distinguished from random sequence
similarity using independent computational, statistical and evolutionary
evidence.

It is a complete, locally launchable application with two fully working
pathways that share one tested analysis engine:

- **Pathway A — Built-in real biological investigation.** Real human
  GRCh38/hg38 ERV loci, RepeatMasker annotations, gene-anchored orthologous
  windows from ten other vertebrates, curated Pfam profile HMMs and protein
  references, executed end to end with actual results bundled.
- **Pathway B — Analyze Your Own Dataset.** Upload DNA genomes, proteins,
  annotations, reference proteins or metadata; the same engine runs in an
  isolated experiment directory with validation, checksums and manifests.

The **18-page Streamlit dashboard** gives working access to every component.
All built-in, user-uploaded and synthetic data are kept separate.

---

## Quick start (Windows)

1. Install Python 3.11+ (64-bit) from python.org and tick *Add python.exe to PATH*.
2. Double-click **`setup_fossiltrace.bat`** (creates `.venv`, installs pinned packages, runs diagnostics).
3. Double-click **`run_fossiltrace.bat`** (starts the app at http://127.0.0.1:8501 and opens the browser).
4. Press **Ctrl+C** in the console to stop safely. Results are saved under `experiments/`.

Any OS with Python 3.11+:

```bash
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt     # Windows
# source .venv/bin/activate && pip install -r requirements.txt   # Linux/macOS
streamlit run app.py
```

No external bioinformatics executables (BLAST+, HMMER, MAFFT) are needed. No
credentials or network access are needed to run the bundled investigation and
dashboard. Internet is needed only to rebuild the dataset or re-verify DOIs.

See **`docs/DEPLOYMENT_GUIDE.md`** for Windows troubleshooting and Streamlit
Community Cloud preparation.

---

## The research question

> Can degraded protein-coding remnants of ancient mobile genetic elements and
> viral integrations be detected in modern vertebrate genomes and
> distinguished from random sequence similarity using independent
> computational, statistical and evolutionary evidence?

Research questions investigated with the real dataset:

- **RQ1** How does evolutionary sequence degradation affect detection of ancient mobile-element protein fossils?
- **RQ2** Which protein domains remain recognizable after substantial sequence divergence?
- **RQ3** How do pairwise alignment and profile-based homology methods perform on degraded protein fragments?
- **RQ4** Can insertions, deletions, frameshifts and interrupted reading frames be incorporated into candidate detection?
- **RQ5** How frequently do compositionally biased sequences produce misleading homology signals?
- **RQ6** Can comparative vertebrate genomic evidence support hypotheses about the evolutionary distribution of candidate fossils?
- **RQ7** Which candidate fragments survive independent statistical and biological validation?

## What was actually found (built-in real-data investigation)

Experiment `FT-BUILTIN-20261224-074547-3f37`; full report in
`reports/builtin/FOSSILTRACE_scientific_report.pdf` (also `.md`).

**Scope executed.** 44 genomic regions (15 RepeatMasker ERV internal regions
from four human 80 kb loci, the four human windows, 29 usable gene-anchored
ortholog windows; 15 of 44 locus–species windows had no orthologue and are
disclosed, not imputed) → **10,550 stop-delimited fragments** from six-frame
translation → 10,550 profile-HMM scans → **679 pairwise-screened fragments** →
**200 calibrated candidates** (150 focal ERV fragments + 50 non-focal; 381
fragments passed the prescreen and the cap is recorded as a warning).

**Evidence categories (rule-based, never from a single score):**

| Category | All calibrated | Focal ERV |
|---|---|---|
| 1 Uninformative similarity | 24 | 24 |
| 2 Exploratory candidate | 114 | 108 |
| 3 Statistically supported candidate | 44 | 0 |
| 4 Independently supported candidate | 18 | 18 |
| 5 Biologically validated candidate | **0** | **0** |

- **62 candidates** (44 category 3 + 18 category 4) passed dual FDR
  significance (Benjamini-Hochberg q ≤ 0.05) with coverage ≥ 0.20 for both
  profile-HMM and pairwise evidence. 101 were significant by profile-HMM alone,
  100 by pairwise alone, **79 by both**; 30 focal fragments were significant by
  both methods before coverage filtering.
- **No candidate reached category 5.** The category is deliberately strict
  (curated external match ≥ 80% identity with ≥ 70% reference coverage and ≥ 80
  aa, plus intact domain). The best curated match was 42.6% identity over 69.3%
  of an NCBI ERVK Pol record (`XP_088387518.1`). A 325-aa fragment matched the
  Pfam RVP seed representative `RVP_VPK19_HUMAN` at 100% identity over a 100-aa
  aligned region (query coverage 31%), which is a Pfam seed, not the curated
  NCBI set. These are strong but not "validated" results under the project's
  own rules.
- **Strongest focal candidate:** `L1_chr1_ERVK_erv3__r1_155629345_155631967`
  (chr1 HERVK-int element inside locus L1), 874 aa, **RVT_1 180.5 bits**
  (profile coverage 84.5%), pairwise **1667** vs `XP_088387518.1` (42.6%
  identity, 95.9% query coverage), both q ≈ 10⁻¹², category 4; its reading
  frame is interrupted by stop codons (`frame_intact = False`), i.e. a degraded
  reverse-transcriptase remnant. Second: `L2_chr19_ERV1_ERVK_erv2__r2_21884163_21885894`
  (HERVK13-int, chr19), 577 aa, RVT_1 164.6 bits, intact frame.
- **Domains recovered:** 7 of 15 ERV elements reach category 4 — HERVK-int,
  HERVK13-int, HERVI-int, HERV4_I-int, HERV17-int, HERVH-int and HERV3-int —
  with RVT_1, RNase_H, rve, RVP and Gag_p24 as best profiles. Eight elements
  (LTR25-int, HERVK-int copies, HERV4_I-int copy, Harlequin-int, THE1A-int,
  THE1B-int, MER61-int) reach only category 2 (suggestive; typically RVT_2,
  zf-Integrase or rve scores of 14–18 bits).
- **Composition bias:** 0 of 200 calibrated candidates were flagged as
  composition-biased (low-complexity fraction threshold 0.5; mean 0.042), so
  biased composition did not drive the built-in calls.
- **Cross-species signal:** all 200 calibrated candidates carry the
  cross-species flag because the profile-positive threshold (15 bits) is met
  widely in orthologous windows — family hits occur in 20–28 of the 44 windows
  (16–24 non-human windows) per profile family. This flag is therefore weak on
  its own; category 4 is driven mainly by dual FDR significance inside
  annotated ERV context. This is stated as a limitation.
- **Phylogeny (exploratory):** a tree was built only for `rve` (5 fragments,
  mean gap-inclusive identity 26.6%); `RVT_1` fragments (12 sequences) failed
  the similarity gate (2.1% gap-inclusive identity over 1480 columns — they are
  divergent remnants from different ERV copies, not orthologues) and `RVT_2`
  had insufficient taxa. No unreliable tree was drawn.

**Benchmark (held-out biological controls + synthetic degradation),
experiment `FT-BENCH-20261224-080330-314a`; separate from biological results:**

| Method | ROC-AUC [95% CI] | PR-AUC [95% CI] | Sensitivity | Specificity | F1 | FPR |
|---|---|---|---|---|---|---|
| Profile-HMM (ftpv) | 0.958 [0.928–0.985] | 0.912 [0.861–0.962] | 0.900 | 0.931 | 0.803 | 0.069 |
| Pairwise SW | 0.860 [0.770–0.925] | 0.860 [0.772–0.928] | 0.814 | 0.943 | 0.776 | 0.057 |
| Integrated score | **0.996 [0.987–1.000]** | **0.988 [0.970–1.000]** | **0.986** | **0.991** | **0.972** | **0.009** |

420 sequences scored (7 families × 10 held-out UniProt positives + 50 negative
controls: globin, composition-preserving shuffled, reversed, low-complexity,
random); calibration Brier score 0.012 (leave-one-family-out logistic
calibration). Synthetic protein degradation: integrated sensitivity 0.98 at 0%
substitutions, 0.88 at 20%, 0.68 at 40%, 0.44 at 60%, 0.17 at 70%; profile-HMM
falls faster (0.22 at 60%) than pairwise (0.48 at 60%). Synthetic DNA with 2 or
6 frameshift-causing indels and premature stops: integrated detection 0.964
(control 0.964; truncation to 60% 0.643). **Profile-HMM sensitivity on held-out
Pfam members is optimistically biased** because Pfam HMMs were built from
family members; pairwise references use only seed representatives. Benchmarks
are synthetic/held-out controls and are never presented as biological
validation. Full tables: `results/benchmark/`, `results/simulation/`.

---

## Dataset (bundled, real, provenance-tracked)

`data/builtin/` (2.8 MB), dataset ID `FOSSILTRACE_BUILTIN_v1`, built
2026-12-24, Ensembl release 116, UCSC hg38/GRCh38.

- **4 human loci** (80 kb each): L1 chr1:155,600,000–155,680,000 (anchor MSTO1),
  L2 chr19:21,840,000–21,900,000 (ZNF43), L3 chr4:69,035,000–69,095,000
  (UGT2B7), L4 chrX:73,200,000–73,280,000 (NAP1L2); RepeatMasker (rmsk)
  annotations; **15 ERV internal (`-int`) regions**.
- **11-species panel:** human, chimpanzee, gorilla, orangutan, macaque, mouse,
  cattle, dog, chicken, zebrafish, coelacanth (assemblies/accessions recorded).
- **44 gene-anchored ortholog windows** (±50 kb around the Ensembl Compara
  orthologue, capped at 100 kb): 29 usable, 15 `no_ortholog`.
- **7 Pfam profile HMMs:** PF00078 RVT_1, PF07727 RVT_2, PF00075 RNase_H,
  PF00665 rve, PF02022 zf-Integrase, PF00077 RVP, PF00607 Gag_p24.
- **70 reference proteins:** 58 Pfam seed representatives + 12 curated NCBI
  RefSeq records (7 ERVK_Pol, 5 ORF2_like); held-out positive set (70 UniProt
  members, 10 per family) stored separately under `data/builtin/benchmark/`;
  10 globin negative controls.
- **Provenance:** `data/builtin/provenance_register.csv` and `provenance.json`
  (source, URL, accession, release, retrieval time, licence, SHA-256 for every
  file); validated by `fossiltrace.acquisition.validate_dataset`.
- **Literature:** 35 references, every DOI verified via Crossref
  (`docs/reference_library.json`, `docs/references.md`).

Licensing: code MIT; data under source-database terms — see `LICENSE` and
`docs/DATASET_PROVENANCE.md`.

---

## The 18 dashboard pages

Research Overview · Built-in Research Investigation · Data Acquisition ·
Genome Explorer · Six-Frame Translation · Protein Reference Library · Homology
Search · Statistical Significance · Candidate Discovery · Evolutionary
Comparison · Phylogenetic Analysis · Benchmark Laboratory · Simulation
Laboratory · Candidate Evidence Viewer · Analyze Your Own Dataset · Experiment
Manager · Report Generator · Documentation and Reproducibility.

Every page reads real backend data or runs the real engine. Highlights:
interactive candidate tables with CSV/FASTA/JSON downloads; sequence and
alignment viewers; ORF maps and six-frame fragment browser; profile-HMM vs
pairwise evidence plots; null-distribution histograms; presence/absence
heatmap and ORF-erosion bars; tree and Newick viewer; live homology search of
your own protein; calibrated live built-in/benchmark/simulation runs; user
upload with validation and progress; manifest verification, rerun and delete;
Markdown + PDF report generator.

## Two pathways, separate storage

| Category | Inputs | Outputs |
|---|---|---|
| `builtin` | `data/builtin/` (real data) | `results/builtin/` mirror + `experiments/builtin/<id>/` |
| `user` | uploaded files → `experiments/user/<id>/inputs/` (never overwritten; SHA-256) | `experiments/user/<id>/outputs/` |
| `benchmark` | held-out/Benchmark controls + synthetic degradation | `results/benchmark/` + `experiments/benchmark/<id>/` |
| `simulation` | synthetic degradation only | `results/simulation/` + `experiments/simulation/<id>/` |

Uploads are validated (format, alphabet, duplicates, empty sequences, ambiguous
characters, annotation coordinate bounds, metadata rows); invalid uploads are
rejected with clear messages, never silently discarded. Processing happens
locally in the application environment; uploaded sequences are not sent to
third-party services. Every experiment has a manifest (input/output SHA-256,
parameters, seeds, software/database versions, steps, statistical assumptions,
warnings, errors); reruns create a new experiment and refuse tampered inputs;
experiments can be deleted from Experiment Manager.

## Repository layout

```
app.py                     Streamlit entry point (18 pages)
fossiltrace/               core package
  config.py  utils.py  genome.py  translate.py  references.py  hmm.py  align.py
  homology.py  statistics.py  candidates.py  evolution.py  phylogeny.py
  pipeline.py  validation.py  experiments.py  reporting.py
  acquisition.py  benchmark.py  simulation.py
  dashboard/               page modules + shared helpers
scripts/                   build_dataset, verify_references, run_builtin,
                           run_benchmark, run_simulation, generate_report,
                           recompute_phylogeny, package_release
data/builtin/              bundled real dataset + provenance + checksums
results/                   bundled outputs (builtin, benchmark, simulation)
experiments/               per-experiment inputs/outputs/manifests
reports/                   scientific report (md + pdf + figures), test XML/log,
                           coverage (XML + HTML)
docs/                      references, methods, provenance, validation report,
                           limitations, deployment guide, test report,
                           version registers, reproducibility guide
tests/                     87 automated tests (unit, integration, integrity, dashboard)
launchers/                 PowerShell setup/run scripts
setup_fossiltrace.bat      Windows setup launcher
run_fossiltrace.bat        Windows run launcher
requirements.txt           pinned runtime dependencies
requirements.lock.txt      exact build environment
```

## Reproduce

```bash
python scripts/build_dataset.py --refresh   # re-acquire data (internet, cached)
python scripts/verify_references.py        # Crossref DOI verification
python scripts/run_builtin.py              # built-in investigation (~12 min)
python scripts/run_benchmark.py            # benchmark (~7 min)
python scripts/run_simulation.py           # simulation (~2 min)
python scripts/generate_report.py          # PDF + Markdown report
python -m pytest tests -q                  # 87 tests
```

Details: `docs/REPRODUCIBILITY.md`, `docs/METHODS.md`.

## Testing and current status

- **87 tests passed, 0 failed, 0 skipped** (`reports/test_log.txt`,
  `reports/test_results.xml`, HTML coverage in `reports/coverage_html/`,
  total line coverage 65%).
- Dashboard: all 18 pages rendered through Streamlit AppTest against real
  bundled results; server started on 127.0.0.1:8501 (HTTP 200, health `ok`).
- Windows launchers: `launchers/setup.ps1 -CheckOnly` and
  `launchers/run.ps1 -CheckOnly` ran successfully; a clean-machine
  double-click test was not possible on the build machine.
- **Not verified:** public Streamlit Community Cloud deployment (prepared, not
  deployed), PyHMMER/Biopython compiled back-ends (blocked by host policy;
  fallbacks are used), wet-lab validation (none attempted).

## Known limitations (summary)

See `docs/KNOWN_LIMITATIONS.md` for all 27 items, including: `ftpv` is a custom
profile-HMM engine and not HMMER; Smith-Waterman is custom and not BLAST;
frameshifts are handled by fragment retention, not codon-aware stitching;
phylogeny is exploratory; small demonstration-scale panel; 15 missing
ortholog windows; cross-species flag weak at 15 bits; two-stage FDR family;
Gumbel tail is an extrapolation; profile-HMM benchmark optimism; synthetic
results are not biological validation; category 5 not reached.

## Citation and licence

`CITATION.cff` (v1.0.0). Code: MIT (`LICENSE`). Data: source-database terms
(`docs/DATASET_PROVENANCE.md`). Changelog: `CHANGELOG.md`.

FOSSILTRACE is an independent scientific software project. It has no
institutional affiliation and no institutional branding.
