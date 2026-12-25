# FOSSILTRACE v1.1.0 — Data Provenance

The built-in dataset `FOSSILTRACE_BUILTIN_v1` is a frozen, checksummed real biological snapshot. The pipeline and the application never fetch data at run time; all files are local.

## 1. Contents

| Component | Content |
|---|---|
| Human genomic windows | 4 windows x 80 kb in GRCh38/hg38: `L1_chr1_ERVK`, `L2_chr19_ERV1_ERVK`, `L3_chr4_ERV1`, `L4_chrX_ERV1` (ERV internal regions annotated by RepeatMasker) |
| Comparative panel | 11 species (human plus 10 vertebrates); 11 windows per locus = 44 windows: 29 status `ok`, 15 `no_ortholog` |
| Orthology types among ok windows | one2one 20, one2many 3, many2many 2 (rest without an assigned type are reported as such, not treated as confirmed) |
| Reference protein library | version 1.0.0: 70 reference proteins (Pfam seed representatives, curated NCBI mobile-element proteins) and 7 Pfam profile HMMs (including RVT_1, rve, RNase_H families used by the built-in run) |
| Benchmark set | 70 held-out UniProt positives across families + 10 globin negatives (leakage-audited at run time) |
| References | 35 literature references; each checked against Crossref (`docs/references.md`, `docs/reference_library.json`) |
| Licensing summary | recorded per source in `data/builtin/provenance_register.csv` |

## 2. Sources and releases

- Genome sequence and RepeatMasker track: UCSC Genome Browser API, hg38 (GRCh38), RepeatMasker track at retrieval.
- Ortholog windows: Ensembl REST API, Ensembl release 116, assembly per species recorded in `data/builtin/dataset.json`.
- Protein families and profiles: InterPro/Pfam API, Pfam release 116, UniProt member sequences via UniProt REST.
- Curated mobile-element protein references: NCBI Protein (E-utilities) at retrieval.
- Literature metadata: Crossref API at verification time.

Exact URLs, accessions, release strings, retrieval times and SHA-256 hashes are stored in `data/builtin/provenance_register.csv` (141 entries) and `data/builtin/dataset.json`.

## 3. Integrity

- Every data file has a SHA-256 checksum in the provenance register and dataset manifest.
- `fossiltrace.acquisition.validate_dataset(data_dir)` re-hashes all registered local files. In v1.1.0 a check validates 168 files and reports any mismatch or missing file. A checksum mismatch sets `valid = false`; the pipeline and app refuse to use a dataset whose validation fails and show the reason.
- Acquisition failures raise `DownloadError`; no silent empty file is cached.
- Dataset identifier `FOSSILTRACE_BUILTIN_v1`; dataset manifest records `fossiltrace_version` and `built_utc`. The frozen snapshot is unchanged from v1.0.0; the version that wrote `dataset.json` is recorded as such.

## 4. Separation of data domains

- **Biological (built-in):** `results/builtin/` and `experiments/builtin/` — only real genome windows and real reference proteins.
- **Benchmark:** `results/benchmark/` — held-out real proteins and synthetic degradation/control sequences; labels are explicit.
- **Simulation:** `results/simulation/` — fully synthetic DNA constructs used to test detection behaviour; never presented as biological findings.
- **User uploads:** `experiments/user/<experiment_id>/` — isolated per experiment, checksummed inputs, never mixed with built-in or other user results.
- **Historical v1.0.0:** `results/historical_v1.0.0/` and git tag `v1.0.0` — archived v1.0.0 outputs (seven-fold larger testing family, Gumbel p-values, original benchmark without leakage audit). They are never loaded as current results and are labelled as superseded.

## 5. User data

User-uploaded files are validated (encoding, alphabet, empty or duplicate IDs, length limits) and stored unchanged. The app processes them locally in the user's session; there is no telemetry. Uploaded datasets do not include ortholog tables, so cross-species evidence is recorded as `not_assessed` for user uploads.
