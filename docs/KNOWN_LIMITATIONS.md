# FOSSILTRACE v1.1.0 — Known Limitations

These limitations apply to the delivered release and are stated wherever the results are presented.

## 1. Statistical inference

1. **Conditional FDR.** q-values are Benjamini-Hochberg within the declared testing family (calibrated candidates) and are conditional on the prescreen selection. They are not a genome-wide FDR over all translated fragments; `global_fdr_claim = false` is recorded.
2. **Empirical resolution.** With finite null replicates the smallest attainable p-value is 1/(n+1): 0.01 at the stage-1 profile-HMM count (99), 0.002 after adaptive extension (499), 0.02 / 0.01 for pairwise (49 -> 99). Candidates whose resolution cannot survive correction are labelled inconclusive, not significant.
3. **Adaptive extension is selective.** Only promising candidates at the stage-1 resolution floor receive extra replicates. Non-extended candidates keep lower resolution; their non-significance must not be read as evidence of absence.
4. **No extrapolated p-values as default.** Gumbel tail probabilities are diagnostic only. They are shown only when n >= 500, the Kolmogorov-Smirnov fit test passes (alpha 0.01) and the observation is close to the fitted support; otherwise unavailable. Calibration on simulated Gumbel nulls is good (median fitted/true ratio near 1) and exponential nulls are rejected, but real null distributions are not guaranteed to follow a Gumbel law.
5. **BH dependence assumption.** BH assumes independence or positive regression dependence; Benjamini-Yekutieli values are recorded as a conservative sensitivity but are not used for classification.
6. **Conditional q-values with ties.** When many candidates sit at the resolution floor, BH q-values depend on the number of tied tests; this is handled conservatively (ties use the largest rank position).

## 2. Cross-species evidence and orthology

7. Cross-species support is domain-level presence of a protein family in a gene-anchored ortholog window, not base-pair orthology of an insertion. Paralogous copies, independent insertions from the same mobile-element family and host genes containing similar domains cannot be excluded without base-level alignment and repeat annotation in the other species.
8. Family thresholds are the 95th percentile of a finite composition-matched window-maximum null: up to 40 fragments are sampled per usable ortholog window and shuffled twice, and the maximum over the sampled fragments of each shuffle gives one null value. The threshold is a window-level screening threshold (about 5% false-positive rate per window under the null for the sampled fragments), depends on the windows examined, and is not a genome-wide significance threshold or a candidate-level test.
9. Non-human RepeatMasker annotations are not in the dataset; annotation is reported as unavailable, never as absence.
10. Missing ortholog windows (`no_ortholog`) are unresolved and never treated as biological absence. The bundled dataset has 15 no_ortholog windows out of 44.
11. Only 29 ortholog windows are usable; the panel covers 4 human loci. Results do not support claims of comprehensive vertebrate coverage.
12. Horizontal transfer is never inferred from sequence similarity. Insertion ages are never inferred from sequence divergence alone.

## 3. Benchmark

13. After the leakage audit, the number of included test positives per family is small (<= 10); confidence intervals are wide and family-level generalization is only weakly established.
14. The training-only profile builder is simpler than Pfam HMMER profile construction (no sequence weighting, no Dirichlet mixture, fixed transitions) and may give lower sensitivity than a curated Pfam profile.
15. The leakage exclusion rule (>= 40% identity over >= 50% query coverage) is a documented choice, not the only defensible one; exclusions and their identities are reported so the rule can be varied.
16. Full Pfam HMM results on the same test set (`benchmark_reference_leaky.csv`) are not leakage-free and are not primary results.
17. Synthetic protein and DNA degradation test algorithmic behaviour only; they are not biological validation and are kept in separate benchmark and simulation tables.

## 4. Engines

18. The profile-HMM engine (`ftpv_profile_viterbi`) is a FOSSILTRACE implementation, not HMMER: no HMMER E-values, bias correction or entropy weighting. Significance comes only from empirical null distributions.
19. The pairwise aligner is FOSSILTRACE's affine-gap Smith-Waterman (BLOSUM62, 11/1), not BLAST; it matches the Biopython PairwiseAligner on test cases with the same parameters.
20. PyHMMER and compiled Biopython modules may be blocked by host application-control policy. The built-in engines are used and the availability status is reported truthfully; an optional PyHMMER comparison is not guaranteed to run.
21. Training-only profiles in the benchmark are built with the FOSSILTRACE profile builder, not with HMMER hmmbuild.

## 5. Genome and candidate analysis

22. Frameshift fragments are scored separately and are not stitched; the original reading frame across a frameshift is not reconstructed.
23. Candidate prescreen caps (200 calibrated candidates; 700 pairwise-screened fragments) limit the analysis on large inputs; caps are recorded as warnings when reached.
24. Composition bias is handled by composition-preserving nulls plus a low-complexity fraction flag; structured low-complexity runs destroyed by shuffling may still inflate scores and need the flag for defence.
25. Phylogenetic trees are exploratory, built by Neighbor-Joining on a center-star alignment; they are not produced when similarity/taxon gates fail and do not establish insertion history.
26. No candidate is experimentally validated or literature-curated; category 5 requires a strict curated-match rule and is empty in the built-in run.

## 6. Application, data and deployment

27. User uploads are analysed locally against the built-in reference library. Ortholog tables are not part of the upload interface, so cross-species evidence is not assessed for user datasets and category 4/5 cannot be reached there.
28. The app is prepared for Streamlit Community Cloud but public deployment is not performed by the package itself; no public URL is claimed unless verified in the handover. Hosted resource limits (CPU, memory, upload size 60 MB) apply to long built-in runs.
29. The bundled dataset snapshot is frozen at the recorded releases (UCSC hg38, RepeatMasker at retrieval, Ensembl 116, Pfam/InterPro 116, UniProt at retrieval, NCBI at retrieval, Crossref at verification time). Rebuilding with `--refresh` yields new releases and checksums.
30. Only Windows 11 with Python 3.12 was used for validation; Linux/macOS were not run, although the code is pure Python.
