# Database Version Register

Register date 2026-12-24 · dataset `FOSSILTRACE_BUILTIN_v1` (built 2026-12-24T07:18:00Z)

| Database / resource | Release / version | Used for | Retrieval | Recorded in |
|---|---|---|---|---|
| UCSC Genome Browser — hg38 (GRCh38) | hg38 | 4 human 80 kb loci sequences; RepeatMasker track | 2026-12-24 (REST API) | `dataset.json` (`ucsc_genome`), provenance register |
| UCSC RepeatMasker (rmsk) track | track release served with hg38 at retrieval | repeat annotations and ERV internal regions | 2026-12-24 | `annotations/human_*_rmsk.tsv`, `annotations/human_repeats.gff3`, provenance |
| Ensembl REST | release **116** | species/assembly metadata, orthologues (Compara), ortholog window sequences | 2026-12-24 | `dataset.json` (`ensembl_release`), provenance |
| InterPro / Pfam | release **116** (PF00078.34, PF07727, PF00075, PF00665, PF02022, PF00077, PF00607 HMMs and seed alignments) | profile HMMs and seed reference sequences | 2026-12-24 | `references/reference_library.json`, `references/library_sources.json`, provenance |
| UniProt (via InterPro members API and UniProt REST) | release served at retrieval 2026-12-24 | 70 held-out positive controls (10 per Pfam family) and 10 globin negative controls | 2026-12-24 | `benchmark/positives_*.fasta`, `benchmark/negatives_globin.fasta`, `positives_metadata.json`, provenance |
| NCBI Protein / RefSeq | release served at retrieval 2026-12-24 (E-utilities) | 12 curated mobile-element proteins (7 ERVK_Pol, 5 ORF2_like) | 2026-12-24 | `references/reference_library.json` (`provenance`), provenance register |
| Crossref REST API | live service accessed 2026-12-24 | DOI metadata verification for 35 references | 2026-12-24 | `docs/reference_library.json` (`verified_utc` per entry; 35 verified, 0 failed) |

## Species panel and assemblies (Ensembl 116 metadata)

| Species | Common name | Assembly accession | Clade |
|---|---|---|---|
| Homo sapiens | human | GCA_000001405.29 | Primates |
| Pan troglodytes | chimpanzee | GCA_000001515.5 | Primates |
| Gorilla gorilla | western lowland gorilla | GCA_000151905.3 | Primates |
| Pongo abelii | Sumatran orangutan | GCA_002880775.3 | Primates |
| Macaca mulatta | macaque | GCA_003339765.3 | Primates |
| Mus musculus | mouse | GCA_000001635.9 | Rodentia |
| Bos taurus | cattle | GCA_002263795.4 | Artiodactyla |
| Canis lupus familiaris | dog | GCA_014441545.1 | Carnivora |
| Gallus gallus | chicken | GCA_016699485.1 | Aves |
| Danio rerio | zebrafish | GCA_000002035.4 | Actinopterygii |
| Latimeria chalumnae | coelacanth | GCA_000225785.1 | Sarcopterygii |

## Provenance and integrity

- 141 provenance entries; 168 files verified by `validate_dataset` at build
  time; every bundled file has a SHA-256 checksum in
  `data/builtin/provenance.json` and `provenance_register.csv`.
- Database releases are captured in every experiment manifest
  (`database_versions`): built-in dataset ID, Ensembl release, UCSC genome,
  reference library version, Pfam accessions.
- Database contents change over time. `python scripts/build_dataset.py --refresh`
  re-acquires the data and writes new release numbers and checksums. The bundled
  snapshot and manifests remain valid for the delivered version.
- No downloaded genome exceeds the small bundled window design (80 kb human
  windows, ≤ 100 kb ortholog windows). Full genomes were not downloaded.
