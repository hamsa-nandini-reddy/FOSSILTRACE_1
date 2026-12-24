# FOSSILTRACE Methods

This document describes the computational and statistical methods implemented
in `fossiltrace/`. All parameters are recorded in every experiment manifest.

## 1. Data model and separation

- `data/builtin/` holds the real biological dataset (see `docs/DATASET_PROVENANCE.md`).
- `results/builtin/` is a mirror of the latest built-in outputs for the dashboard.
- Every run creates a new directory under `experiments/<category>/<experiment_id>/`
  with `inputs/`, `outputs/` and `manifest.json`. Categories: `builtin`
  (Pathway A), `user` (Pathway B), `benchmark`, `simulation`.
- Existing experiments are never overwritten: `ExperimentStore.create` refuses
  an existing ID; reruns create a new experiment and record `extra.rerun_of`.

## 2. Genome processing (`genome.py`)

- FASTA parser (`parse_fasta_text`) reports errors for data before a header,
  missing identifiers, empty sequences and duplicate identifiers; it warns on
  unexpected characters and malformed lines. It never silently drops records;
  validation decides whether a problem blocks an upload.
- GFF3 and GTF parser (`parse_gff_text`): nine-column validation, coordinate
  checks (`1 <= start <= end`), sequence-length bounds check when lengths are
  known, strand validation, attribute parsing (`key=value;...` for GFF3,
  `key "value";` for GTF). GenBank parsing uses Biopython when its compiled
  modules load, otherwise a built-in minimal parser for LOCUS/DEFINITION/
  ORIGIN/FEATURES (`parse_genbank`).
- `validate_nucleotide`: alphabet check (IUPAC ambiguity allowed, `N` and other
  ambiguous bases counted separately), GC content over A+C+G+T only, N fraction.
- `validate_protein`: standard and ambiguous residues, `*` accepted as a stop
  marker and counted separately.
- `shannon_entropy`, `low_complexity_fraction` (fraction of residues in
  homopolymer runs and tandem repeats up to period 3), `find_tandem_repeats`.
- Coordinate helpers: `slice_region` (1-based inclusive, strand-aware) and
  `map_coordinates` (sub-interval in region-relative coordinates to genomic).

## 3. Six-frame translation (`translate.py`)

- Both strands, three frames each (`f1..f3`, `r1..r3`), standard genetic code,
  ambiguous codons → `X`.
- Fragments are **stop-delimited segments** of each frame with length ≥
  `min_fragment_aa` (default 50). A stop codon terminates a fragment but is not
  part of it. Partial fragments at region ends are kept and flagged
  (`partial_5prime`, `partial_3prime`).
- Genomic coordinates: 0-based half-open on the plus strand. Plus strand:
  `g = region_start + frame_offset + 3·aa_index`. Minus strand: codons are
  indexed in the reverse-complement frame; interval `[aa_start, aa_end)` maps to
  `[region_start + L − (offset + 3·aa_end), region_start + L − (offset + 3·aa_start))`.
- Frameshift handling: an insertion/deletion shifts the downstream reading
  frame, producing a stop or a separate stop-delimited fragment in another
  frame. Every fragment is scored independently, so coding regions interrupted
  by frameshifts or internal stops are retained as separate degraded fossils.
- `orf_erosion_metrics`: stop density per kb (six frames), longest
  stop-delimited ORF, number of fragments ≥ min length.

## 4. Reference library (`references.py`)

- Profiles: seven Pfam HMMs (RVT_1 PF00078, RVT_2 PF07727, RNase_H PF00075,
  rve PF00665, zf-Integrase PF02022, RVP PF00077, Gag_p24 PF00607) downloaded
  from InterPro/Pfam; seed representatives parsed from Stockholm seed
  alignments (gap-only columns removed).
- 12 curated NCBI RefSeq proteins: 7 ERVK_Pol and 5 ORF2_like records, used as
  the curated external reference set for category 5.
- Validation: HMM-file SHA-256 check, non-empty protein sequences, duplicate ID
  and duplicate sequence detection, alphabet check; `python -m pytest` covers
  tamper detection.

## 5. Profile-HMM engine `ftpv` (`hmm.py`)

- Parses HMMER3 text (`HMMER3/f`): match/insert emissions (log probabilities
  relative to the HMMER background), transitions (MM, MI, MD, IM, II, DM, DD),
  COMPO block skipped, CONSENSUS line used for display.
- Local Viterbi (Smith-Waterman-like in profile space): free start with zero
  prior (negative-scoring prefixes avoided), free end at the best cell; match,
  insertion and deletion states with plan7-style transitions; no ΔE.
- Score = raw log-odds / ln 2 (bits). `traceback=True` reconstructs the Viterbi
  path and returns aligned query/consensus strings, aligned query coordinates,
  profile positions and `hmm_coverage` (matched profile positions / profile
  length). **The engine is not HMMER**; no E-values or bias corrections are
  produced and Pfam gathering thresholds are not applied. All cut-offs used by
  the pipeline come from empirical null calibration.
- PyHMMER: `pyhmmer_search` is used only if PyHMMER imports; on the build host
  the compiled extension is blocked by application-control policy and the
  built-in engine is used. Availability is reported truthfully.

## 6. Pairwise alignment (`align.py`, `homology.py`)

- Affine-gap local Smith-Waterman with BLOSUM62 (gap open 11, gap extend 1),
  pure Python implementation with traceback. Output: score, aligned strings,
  coordinates, alignment length, identities, positives, gaps, percent identity
  (identities / alignment columns), percent similarity, query and reference
  coverage (aligned residues / sequence length), algorithm name and version.
- 3-mer prefilter (`prefilter_references`) ranks reference proteins for the
  pairwise screen (top references per fragment).
- The aligner is **not BLAST**; no Karlin-Altschul E-values are claimed.

## 7. Built-in investigation pipeline (`pipeline.scan_regions`)

Defaults (`fossiltrace/config.py`, recorded in every manifest): minimum
fragment 50 aa; profile-HMM prescreen ≥ 5 bits; pairwise prescreen; pairwise
screen on focal fragments plus top 12 non-focal fragments per region (capped at
700 total), top 4 references per fragment; empirical calibration cap 200
candidates (all focal 150 + 50 non-focal by score); profile-HMM replicates 199;
pairwise replicate count 49; FDR 0.05; minimum coverage 0.20; master seed
20261224.

1. Load the dataset manifest, reference library, human ERV internal regions
   (focal) and 80 kb human windows plus gene-anchored ortholog windows
   (context/ortholog).
2. Six-frame translate every DNA region; keep stop-delimited fragments ≥ 50 aa.
3. Score every fragment against all seven profiles (`profile_scan`, traceback,
   no strings for speed; keep best profile per fragment).
4. Pairwise screen of selected fragments against the reference library.
5. Choose calibrated candidates: all focal fragments (capped) plus highest
   pairwise-score non-focal fragments up to the non-focal cap, and up to the
   calibration cap.
6. For each calibrated fragment build composition-preserving monomer-shuffle
   null distributions: 199 shuffles for the profile-HMM score of its best
   profile, 49 shuffles for the pairwise score of its best reference. Seeds:
   master seed + stable hash of the fragment ID (mod 1,000,000); pairwise seed
   = candidate seed + 7. Recorded per candidate.
7. Compute p-values (Section 8) and Benjamini-Hochberg q-values across the
   calibrated candidate family, separately for profile-HMM and pairwise.
8. Enrich focal candidates: ERV context (RepeatMasker `-int` overlap), curated
   RefSeq protein match (Smith-Waterman against the 12 curated records),
   cross-species support (same profile family reaching ≥ 15 bits in another
   species' orthologous window of the same locus), reading-frame integrity
   (stop-bounded at both ends), domain-intact flag (profile coverage ≥ 0.5).
9. Assign evidence categories (`candidates.evaluate_evidence`) and alternative
   explanations.
10. Element-level summary; comparative tables (`evolution.build_evolution_tables`);
    exploratory phylogeny; save tables, alignments (top 60 calibrated), null
    distributions, figures (`results/`), manifest with checksums.
    Handled in the pipeline: 44 regions (15 ERV elements + 4 human 80 kb windows +
    25 usable ortholog windows), 10,550 fragments, 679 pairwise-screened
    fragments, 200 calibrated candidates. 381 fragments passed the prescreen;
    the cap of 200 is recorded as a warning.

## 8. Statistical methods (`statistics.py`)

- **Null model:** composition-preserving monomer shuffle of the query
  sequence (amino-acid composition fixed, order randomised).
- **Empirical p-value:** p_emp = (1 + #{null ≥ observed}) / (1 + n), never zero.
- **Tail calibration:** when observed > max(null), n ≥ 20 and null sd > 0, a
  Gumbel distribution fitted by method of moments (β = sd·√6/π,
  μ = mean − 0.5772β) gives p_tail = 1 − exp(−exp(−(x−μ)/β)) (≥ 1e-12); it is
  reported as `p_value` with `p_method = "gumbel_tail"`. The empirical value is
  retained as `p_empirical`. Tail calibration is used for 82/200 profile-HMM
  and 101/200 pairwise p-values in the built-in run.
- **Multiple testing:** Benjamini-Hochberg FDR (q-values, monotone,
  clipped to [0,1]) across calibrated candidates, per method.
- **Null diagnostics:** mean, sd, min/max, quantiles, skew, percentile and
  empirical tail p per candidate; threshold-robustness table for FDR cut-offs
  0.01–0.20 on the Statistical Significance page.
- **Composition bias:** low-complexity fraction ≥ 0.5 flags composition bias
  and requires z ≥ 3 for pairwise significance.

## 9. Evidence categories (`candidates.py`)

| Category | Rule |
|---|---|
| 1 Uninformative similarity | neither method significant and no suggestive signal |
| 2 Exploratory candidate | suggestive (p_pair ≤ 0.10 or HMM bits ≥ 15, coverage ≥ 0.10) or only one method significant |
| 3 Statistically supported candidate | pairwise q ≤ 0.05 with query coverage ≥ 0.20 **and** profile-HMM q ≤ 0.05 with profile coverage ≥ 0.20 and bits > 0 |
| 4 Independently supported candidate | category 3 **and** ERV-annotated context **and** cross-species support |
| 5 Biologically validated candidate | category 4 **and** curated external match (≥ 80% identity, ≥ 70% reference coverage, alignment ≥ 80 aa, score ≥ 100) **and** domain intact (profile coverage ≥ 0.5) |

No category is assigned from a single numerical score. Alternative
explanations are generated per candidate (low complexity, one-method-only
support, interrupted frame, non-ERV context, no cross-species support).

## 10. Comparative and phylogenetic analysis

- `build_evolution_tables`: per-window ORF erosion metrics, presence/absence
  matrix (locus × species rows, profile-family columns; 1 if any fragment ≥ 15
  bits), per-family summary (windows, non-human windows, loci, species),
  per-locus erosion tables. Interpretation notes explicitly state that
  presence/absence is window-level, that non-detection is not absence, and that
  no age or horizontal-transfer inference is made.
- `run_phylogeny`: centre-star MSA from pairwise local alignments;
  gap-inclusive p-distance (differing or gapped columns / all columns);
  Neighbor-Joining; non-parametric bootstrap over alignment columns (100
  replicates); support = % bootstrap trees containing the clade. Sequences are
  selected as top-scoring fragments per family (≥ 30 bits, ≥ 60 aa, max 2 per
  species, max 12). A tree is built only if ≥ 4 sequences of ≥ 40 aa pass the
  gates mean gap-inclusive pairwise identity ≥ 25% and alignment ≥ 60 columns;
  otherwise the status and reason are reported and no tree is drawn.
  Exploratory only — not a curated multilocus phylogeny.

## 11. Benchmark and simulation (`benchmark.py`, `simulation.py`)

- **Biological benchmark:** per family 10 held-out UniProt positives (excluded
  from the pairwise reference set) vs 10 globin negatives + 10 shuffled
  (composition-preserving) + 10 reversed + 10 low-complexity + 10 random
  sequences. Per-family thresholds = 95th percentile of negative-control scores
  (HMM and pairwise, floored at 1); integrated score =
  0.5·(bits/thr_hmm) + 0.5·(score/thr_pair) − 0.5·low_complexity_fraction,
  decision ≥ 1. Metrics: ROC-AUC (rank-based), PR-AUC (average precision),
  sensitivity, specificity, precision, recall, F1, FPR, accuracy with 400-resample
  bootstrap 95% CIs (numpy implementation; no scikit-learn dependency).
- **Calibration:** leave-one-family-out logistic regression (ridge-stabilised
  Newton-IRLS) on integrated score + low-complexity fraction; Brier score and
  quartile reliability table.
- **Synthetic protein degradation:** substitutions 0–70%, indels 2%/5%,
  truncation to 70/50/35%, fragmentation into 2–3 pieces; 2 seeds; first 8
  positives per family; detection = score ≥ negative-control threshold.
- **Synthetic DNA degradation:** synthetic reverse-translation of positives
  (random synonymous codons + stop), then substitutions, frameshift-causing
  indels (2 or 6), premature stops, truncation, fragmentation; six-frame
  translation with min fragment 30 aa; detection = any retained fragment ≥
  threshold. Tests RQ4 directly.
- **Simulation lab:** configurable synthetic degradation (protein and DNA
  levels) for one family, default options: RVT_1, 4 sequences, seeds 11/29/47,
  substitution rates 0–0.6, frameshift counts 0/2/6, stop rate 0.02, min
  fragment 30 aa. Results are kept in `results/simulation/` and a separate
  experiment; never reported as biological validation.

## 12. Validation of uploads (`validation.py`)

Format detection by extension/content; FASTA validation (size limit, empty,
malformed, invalid characters, duplicate IDs, sequence type detection);
annotation validation (GFF3/GTF/GenBank with coordinate and bounds checks);
metadata validation (CSV/TSV, header/rows). Errors block the run and are shown
with the file name; warnings are recorded in the manifest. Uploaded sequences
are processed only in the local application environment.

## 13. Reporting and reproducibility (`reporting.py`, `experiments.py`)

- Report sections (17): abstract, introduction, literature review, research
  questions, hypotheses, dataset description, data provenance, methods,
  computational architecture, statistical methodology, benchmark design,
  results, discussion, alternative explanations, limitations, future research,
  references. Generated from saved results only; summary figures are rendered
  from the saved candidate and comparative tables; the exploratory tree figure
  is included when a tree was constructed.
- Manifests record experiment ID, timestamps, input checksums, parameters,
  random seeds, software versions, database versions, data sources, processing
  steps, statistical assumptions, warnings, errors and output checksums;
  `ExperimentStore` lists and deletes experiments; `verify_manifest_outputs`
  recomputes output checksums; `rerun_experiment` re-executes from a manifest
  as a NEW experiment and refuses tampered user inputs (checksum check).
