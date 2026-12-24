# Dataset and Provenance Register (Built-in Biological Data)

The bundled dataset lives in `data/builtin/` and is described by
`data/builtin/dataset.json`. Every bundled file is listed in
`data/builtin/provenance.json` and `data/builtin/provenance_register.csv` with
source database, URL, accession/version, retrieval timestamp, licence and
SHA-256 checksum. `fossiltrace.acquisition.validate_dataset()` re-verifies all
checksums (and is covered by the test suite).

## Summary of contents

| Item | Count | Source |
|---|---|---|
| Human loci (80 kb hg38 windows) | 4 | UCSC Genome Browser REST (hg38/GRCh38) |
| RepeatMasker (rmsk) annotation rows | thousands | UCSC hg38 rmsk track |
| ERV internal regions (`-int`) | 15 | RepeatMasker annotations inside the four windows |
| Species in panel | 11 (human + 10 vertebrates) | Ensembl REST species/assembly metadata |
| Ortholog window records | 44 (29 usable, 15 `no_ortholog`) | Ensembl REST sequence + Compara orthologues, gene-anchored mapping ±50 kb, capped at 100 kb |
| Pfam profile HMMs | 7 | InterPro/Pfam API (PF00078, PF07727, PF00075, PF00665, PF02022, PF00077, PF00607) |
| Reference proteins | 70 | 58 Pfam seed-alignment representatives + 12 NCBI RefSeq curated (ERVK_Pol, ORF2_like) |
| Held-out positive controls | 70 (10 per family) | InterPro UniProt members + UniProt REST; excluded from pairwise references |
| Negative controls | 10 globin proteins | UniProt (PF00042 family members) |
| Literature references | 35 | Crossref-verified DOIs (`docs/reference_library.json`) |

Dataset ID: `fossiltrace-builtin-20261224` (see `dataset.json` for the exact
ID, Ensembl release and build time).

## Human loci

| Locus | Coordinates (hg38) | Anchor gene | ERV internal regions |
|---|---|---|---|
| L1 | chr1:155,600,000–155,680,000 | MSTO1 | see `dataset.json` |
| L2 | chr19:21,840,000–21,900,000 | ZNF43 | see `dataset.json` |
| L3 | chr4:69,035,000–69,095,000 | UGT2B7 | see `dataset.json` |
| L4 | chrX:73,200,000–73,280,000 | NAP1L2 | see `dataset.json` |

Windows were chosen around ERV internal regions annotated by RepeatMasker,
anchored to a nearby protein-coding gene so that orthologous windows could be
retrieved for other vertebrates. The complete per-window table (coordinates,
GC, N fraction, assembly accessions, mapping method, status, notes) is in
`dataset.json` under `windows` and is shown on the **Data Acquisition** page.

## Ortholog window procedure

1. The human anchor gene of each locus is looked up by symbol (Ensembl REST).
2. Ensembl Compara orthologues are retrieved for the 11-species panel.
3. The orthologue's genomic coordinates define a ±50 kb window around the
   orthologous gene (window is shifted, not scaled, and capped at 100 kb).
4. Sequence is downloaded from Ensembl REST; GC, N fraction and checksum are
   stored.
5. Failures are explicit: `no_ortholog` (no orthologue returned for that
   species/locus) or other descriptive statuses. No sequence is imputed.

## Species panel

The panel spans primates, rodents, other mammals, a bird and a reptile/fish
outgroup; the exact species list, taxonomy IDs, assembly names/accessions and
clade labels are in `dataset.json` (`panel`) and on the Data Acquisition page.
Ensembl release metadata is stored with the dataset.

## Acquisition integrity

- All downloads go through `fossiltrace/acquisition.py` with retries, caching in
  `build_cache/` (not distributed), response-status checks and SHA-256 checksums.
- `python scripts/build_dataset.py` rebuilds the dataset from the same endpoints
  (`--refresh` ignores the cache).
- `python scripts/verify_references.py` re-verifies all DOI metadata via
  Crossref (35/35 verified at build time; results in
  `docs/reference_library.json`, human-readable in `docs/references.md`).
- `python -m pytest tests/test_validation_experiments.py` checks dataset
  checksums, the reference library and the reference metadata file.

## Licensing

See `LICENSE` (code: MIT; data: source-specific terms) and
`dataset.json → licensing_summary`. Public database terms of use apply; the
dataset is redistributed for non-commercial research and demonstration.

## Separation of data categories

- **Built-in biological data**: `data/builtin/`, results in `results/builtin/`
  and `experiments/builtin/`.
- **User-uploaded data**: only under `experiments/user/<experiment_id>/inputs/`
  with checksums; never copied into `data/builtin/` or `results/builtin/`.
- **Synthetic data**: only under `results/benchmark/`,
  `results/simulation/` and the corresponding `experiments/` categories.
