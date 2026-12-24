# FOSSILTRACE — Scientific Validation Report

Version 1.0.0 · 2026-12-24

This report states what was validated, how, what the results show, and what
remains unverified. It is intentionally conservative: a computational result
is never upgraded to a biological fact.

---

## 1. What was validated

| Area | Evidence | Status |
|---|---|---|
| Literature grounding | 35 primary/method references; every DOI resolved via Crossref at build time (35 verified, 0 failed); `docs/reference_library.json`, `docs/references.md` | Verified metadata (content attribution reviewed manually) |
| Data authenticity | Real records retrieved from UCSC (hg38 + RepeatMasker), Ensembl REST 116, InterPro/Pfam 116, UniProt, NCBI RefSeq; 141 provenance entries with URL, accession, release, timestamp, SHA-256; dataset validation passes | Verified by checksum + tests |
| Genome processing | FASTA/GFF3/GTF/GenBank parsing; nucleotide/protein validation; coordinate tests on both strands | Unit-tested |
| Six-frame translation | All 6 frames; stop-delimited fragments; partial fragments kept; ambiguous codons → X; minus-strand coordinate mapping cross-checked against translated genomic slices | Unit-tested |
| Homology detection | ftpv profile Viterbi and affine-gap Smith-Waterman BLOSUM62 both executed on real data; controls: true protein ≫ composition-preserving shuffle; documented as not HMMER/BLAST | Unit-tested + real run |
| Statistical framework | Composition-preserving shuffle nulls; empirical p = (1 + #{null ≥ obs})/(1 + n); Gumbel tail beyond null max with `p_method` flag; BH FDR per method; null diagnostics; threshold robustness | Unit-tested + real run |
| Candidate evidence | Five categories by explicit rules; no single-score validation; category 5 requires curated external match + intact domain + ERV context + cross-species + dual FDR | Unit-tested with boundary cases |
| Built-in investigation | Complete real-data run (10,550 fragments; 200 calibrated) with bundled outputs and manifest | Executed |
| Comparative analysis | 29 usable / 15 missing ortholog windows disclosed; presence/absence, ORF erosion, domain retention; interpretation notes; no age or HGT claims | Executed |
| Phylogeny | Gate refuses trees without sufficient similarity; one tree built (`rve`); gap-inclusive identity/distance; 100 bootstrap replicates | Executed + unit-tested |
| Benchmark | Held-out positives vs 5 negative-control types; ROC-AUC, PR-AUC, threshold metrics with bootstrap CIs; calibration; synthetic protein/DNA degradation | Executed |
| Simulation | Separate synthetic degradation experiment (RVT_1, 3 seeds); protein and DNA-level framing | Executed |
| User-upload pathway | Real protein upload and real DNA+GFF3+labels upload executed end to end into isolated experiment dirs; manifests verified; reruns reproduce and never overwrite; tampered inputs refused | Integration-tested |
| Reports | Markdown + PDF (17 sections, real tables, summary figures, tree figure, 35 references, 235 KB PDF) from saved outputs | Generated + tested |
| Reproducibility | Manifests with seeds, parameters, checksums; rerun from manifest; deterministic simulation functions | Tested |
| Dashboard | 18 pages render with real data (AppTest); server starts on 127.0.0.1 (HTTP 200, health ok) | Tested locally |
| Dataset integrity | SHA-256 verification of all bundled files; tamper detection tested | Tested |

## 2. Built-in biological results (actual numbers)

Experiment `FT-BUILTIN-20261224-074547-3f37` (711 s).

- Inputs: 4 human 80 kb loci with 15 ERV internal regions, 11 species, 44
  window records (29 usable, 15 `no_ortholog`), 7 profiles, 70 reference
  proteins (58 Pfam seeds + 12 NCBI curated), 12 curated external records.
- 10,550 stop-delimited fragments; 679 pairwise-screened; 381 passed prescreen;
  200 calibrated (150 focal + 50 non-focal; cap recorded as warning).
- Categories: 1 → 24 (24 focal), 2 → 114 (108 focal), 3 → 44 (0 focal), 4 → 18
  (18 focal), 5 → 0.
- Both methods FDR-significant (q ≤ 0.05): 79 candidates (30 focal); after
  coverage filtering 62 (all 18 category 4 plus 44 non-focal category 3).
- Tail calibration used for 82/200 HMM and 101/200 pairwise p-values; all
  p-values > 0 (smallest 10⁻¹² floor in the Gumbel tail).
- Composition-biased candidates: 0/200.
- Best candidate: chr1 HERVK-int fragment `L1_chr1_ERVK_erv3__r1_155629345_155631967`,
  874 aa, RVT_1 180.5 bits, profile coverage 84.5%, pairwise 1667 (42.6%
  identity, 95.9% query coverage) vs NCBI `XP_088387518.1`, q ≈ 10⁻¹² both
  methods, category 4, interrupted reading frame.
- Second: chr19 HERVK13-int fragment (577 aa, RVT_1 164.6 bits, pairwise 971,
  45.3% identity, 75.6% query coverage), intact frame.
- Category 5 was not reached: the curated external match rule (≥ 80% identity,
  ≥ 70% reference coverage, ≥ 80 aa) was not met. Best curated coverage was
  69.3% at 42.6% identity; an 80.0% identity match covered only 1% of the
  curated reference. A 100%-identity 100-aa segment matched the Pfam RVP seed
  representative `RVP_VPK19_HUMAN` (query coverage 31%).
- Elements with category-4 candidates: HERV17-int, HERVK-int (L1), HERV4_I-int,
  HERVH-int, HERVK13-int, HERV3-int, HERVI-int (7 of 15).

### RQ-by-RQ answers from the real run

- **RQ1 (degradation):** Degraded ERV remnants retain detectable domain signal
  despite stop interruptions. 18 focal fragments reach category 4; 7 of 15 ERV
  elements contain strong (category-4) evidence; the strongest fragment (RVT_1,
  180.5 bits over 84.5% of the profile) is stop-interrupted. Many weaker
  elements remain only exploratory (108 focal category 2, 24 focal category 1),
  showing that degradation erodes signal unevenly across elements and domains.
- **RQ2 (domains):** RVT_1, RNase_H, rve, RVP and Gag_p24 achieve significant
  hits; RVT_2 and zf-Integrase appear mostly in weak/exploratory hits (best
  bits 14–18). `RVP_VPK19_HUMAN` (325-aa fragment, 100% identity over the
  aligned 100 aa) and RVT_1 (164–181 bits) are the most recognizable.
- **RQ3 (methods):** On degraded fragments, 101/200 candidates are
  FDR-significant by profile-HMM alone and 100/200 by pairwise alone, but only
  79 by both. In the held-out benchmark, profile-HMM has higher ROC-AUC (0.958)
  than pairwise (0.860), but loses sensitivity faster under heavy substitution
  (0.22 vs 0.48 at 60% substitutions introduced). Neither method alone is
  sufficient; the integrated score has ROC-AUC 0.996.
- **RQ4 (frameshifts/indels):** Six-frame fragment retention detects synthetic
  DNA constructs with 2 or 6 frameshift-causing indels and 2% premature stops
  at an integrated rate of 0.964 (same as control 0.964; truncation to 60%
  drops to 0.643). Among focal candidates, both intact and stop-interrupted
  fragments reach category 4. However, fragments across a frameshift are scored
  separately; no codon-aware stitching is implemented.
- **RQ5 (composition bias):** 0/200 calibrated candidates exceeded the
  low-complexity threshold, and composition-preserving shuffles are the basis
  of every null. The benchmark's low-complexity and shuffled controls never
  produced false calls above the family thresholds at rates above the expected
  5% threshold FPR (pooled integrated FPR 0.9%).
- **RQ6 (comparative evidence):** Profile-family signals occur in 20–28 of 44
  gene-anchored ortholog windows per family (16–24 non-human). Because the
  15-bit threshold is permissive, every calibrated candidate has a
  cross-species flag; the flag alone does not discriminate candidates. No
  whole-genome presence/absence, no synteny blocks, no insertion ages and no
  horizontal-transfer claims are made. `rve` fragments (5 sequences) support an
  exploratory tree; `RVT_1` fragments do not pass the similarity gate.
- **RQ7 (survivors):** 18 focal candidates (category 4) survive dual FDR
  significance, coverage thresholds, ERV context and comparative support. None
  reached category 5. These 18 are the candidates that merit literature
  curation; they are not called "validated".

## 3. Benchmark validation (separate from biological results)

Experiment `FT-BENCH-20261224-080330-314a`.

| Method | ROC-AUC [95% CI] | PR-AUC [95% CI] | Sens. | Spec. | Prec. | F1 | FPR | Acc. |
|---|---|---|---|---|---|---|---|---|
| Profile-HMM | 0.958 [0.928–0.985] | 0.912 [0.861–0.962] | 0.900 | 0.931 | 0.724 | 0.803 | 0.069 | 0.926 |
| Pairwise SW | 0.860 [0.770–0.925] | 0.860 [0.772–0.928] | 0.814 | 0.943 | 0.740 | 0.776 | 0.057 | 0.921 |
| Integrated | 0.996 [0.987–1.000] | 0.988 [0.970–1.000] | 0.986 | 0.991 | 0.958 | 0.972 | 0.009 | 0.990 |

- Integrating independent signals improves discrimination over either method
  alone on these held-out and negative controls.
- Calibration (leave-one-family-out logistic on integrated score +
  low-complexity fraction): Brier 0.0122; reliability quartiles:
  predicted/observed 0.000/0.000, 0.0003/0.0095, 0.008/0.000, 0.679/0.657 —
  good at the extremes, coarse in the middle two quartiles.
- **Leakage caveat:** Pfam HMMs are built from family members, so profile-HMM
  scores on held-out UniProt members are optimistically biased. The pairwise
  reference set contains only seed representatives, so the pairwise benchmark
  is free of this leakage. The integrated score inherits part of the optimism.
- Synthetic protein degradation sensitivity (integrated): 0.982 (0%), 0.946
  (10%), 0.875 (20%), 0.857 (30%), 0.679 (40%), 0.554 (50%), 0.438 (60%),
  0.170 (70%). Profile-HMM: 0.893 → 0.036; pairwise: 0.839 → 0.232.
- Synthetic DNA (six-frame): integrated 0.964 (control, frameshift 2,
  frameshift 6, fragmented), 0.946 (premature stops), 0.643 (truncation 60%).
- Synthetic results test algorithmic behaviour only and are never biological
  validation.

## 4. Simulation validation (synthetic only)

Experiment `FT-SIM-20261224-081230-e4f0` (RVT_1; 4 sequences; seeds 11/29/47;
14 conditions; 228 replicates). Protein substitution integrated detection:
1.00 at 0%, 1.00 at 20%, 0.917 at 40%, 0.333 at 60%. Truncation to 75/50/35%:
integrated 0.917 / 0.667 / 0.000. DNA constructs with 0, 2 or 6 frameshifts:
1.000 integrated detection in all three settings (18 replicates each; with
random synonymous codons, up to 5% substitutions and 2% premature stops).
These results are consistent with the benchmark and confirm that the six-frame
fragment strategy keeps enough signal even with several frameshifts, while
severe truncation (65% lost) or high substitution destroys detection.

## 5. Corrections made during validation

- `phylogeny.mean_pairwise_identity` and `p_distance_matrix` previously counted
  only columns where both sequences had a residue (gap-excluded). On divergent
  fragments this inflated identity (random sequences ≈ 34%). Both were changed
  to gap-inclusive definitions (gaps count as differences). Consequence: the
  previously drawn `RVT_1` tree (12 fragments, 2.1% gap-inclusive identity over
  1480 columns) no longer passes the ≥ 25% similarity gate and was removed;
  `rve` (26.6%, 5 sequences) still passes and its tree was rebuilt with
  `scripts/recompute_phylogeny.py`. All other built-in outputs are unchanged.
- Tail calibration docstring previously said the reported p-value was the
  "conservative maximum" of the empirical and tail values; the code has always
  reported the Gumbel tail estimate beyond the null maximum with the empirical
  value kept as `p_empirical`. The docstring and documentation now match the
  code.
- `validate_protein` now accepts `*` as a stop marker (counted separately)
  instead of rejecting it; non-protein characters remain errors.
- The benchmark was rewritten without scikit-learn (rank-based ROC-AUC,
  average-precision PR-AUC, confusion counts, Newton-IRLS logistic regression
  in numpy) because the host application-control policy blocked
  `sklearn.metrics` compiled modules. Metrics were re-validated by unit tests.
- Scientific report gained summary figures generated from the saved results
  (evidence categories, evidence space, cross-species family counts).

## 6. Explicitly NOT validated

- No public Streamlit Cloud deployment was performed or verified.
- No wet-lab or literature-curation validation of any category-4 candidate.
- PyHMMER and compiled Biopython back-ends: untested on this host (blocked).
- No genome-wide survey (small demonstration panel, 4 loci).
- No clean-machine `.bat` execution test.
- No browser automation of interactive widgets (AppTest renders all pages; the
  server was started and answered HTTP 200; individual button clicks in a real
  browser were not scripted, but all button callbacks were exercised
  programmatically in tests or via the same functions in scripts).
