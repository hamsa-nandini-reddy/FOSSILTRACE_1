# FOSSILTRACE — Known Limitations

This file lists every limitation that was identified during the build. It is
deliberately explicit: negative and inconclusive findings are expected in this
research area and must not be hidden.

## A. Computational and engine limitations

1. **Custom profile-HMM engine (`ftpv`).** The build host blocks PyHMMER
   (compiled extension, "Application Control policy has blocked this file"), so
   the pipeline uses its own local Viterbi log-odds scorer against Pfam HMM
   files (`fossiltrace/hmm.py`). It is **not HMMER**: scores are on a related
   but not identical bit scale (raw log-odds / ln2, HMMER background, no
   entropy weighting, no E-value calculation, no bias correction). Pfam
   gathering thresholds are therefore not used as cut-offs; all significance
   comes from the empirical null calibration. The engine was checked against
   real Pfam domains and recovered high-scoring fragments with full coverage,
   but it is not validated as equivalent to HMMER3.
2. **Custom Smith-Waterman instead of Biopython PairwiseAligner.** Biopython's
   compiled alignment core was blocked by host policy. `fossiltrace/align.py`
   implements affine-gap local alignment (BLOSUM62, gap open 11, extend 1) in
   pure Python. It is not called BLAST; there are no E-values, only scores and
   empirical p-values. Runtime is dominated by pure-Python alignment, which
   limits interactive use to modest datasets.
3. **PyHMMER and Biopython integration is written but untested on this host.**
   Both back-ends exist with automatic fallback and truthful availability
   reporting, but only the fallback path was executed. On machines where the
   compiled modules load, their behaviour has not been verified here.
4. **Frameshift handling** is realised by keeping every stop-delimited fragment
   from six-frame translation (so a frameshift splits a coding region into
   separate fragments) and by evaluating each fragment on its own. There is no
   codon-aware frameshift alignment that joins fragments across a frameshift.
5. **Phylogenetic analysis is exploratory.** Centre-star alignment + p-distance
   + Neighbor-Joining + column bootstrap (100 replicates) is not a substitute
   for curated multi-locus phylogenetics with model selection. Trees are built
   only when ≥ 4 sequences of ≥ 40 aa pass mean-identity (≥ 25%) and
   alignment-length (≥ 60 columns) thresholds; otherwise no tree is drawn.
   Non-parametric bootstrap over a centre-star alignment is optimistic for
   divergent sequences.
6. **No horizontal transfer or insertion-age inference.** Shared profile
   signals do not establish horizontal transfer, and no molecular clock is
   applied to estimate insertion ages.

## B. Data and scope limitations

7. **Small, deliberately bounded built-in panel.** Four human windows
   (80 kb each; 3 anchored at MSTO1, ZNF43, UGT2B7 on chr1/chr19/chr4 and one at
   NAP1L2 on chrX), 15 RepeatMasker ERV internal regions, and 11 vertebrate
   species. This is a demonstration-scale panel, not a genome-wide survey.
8. **Missing orthologues are not imputed.** Of 44 locus–species window records,
   29 are usable; 15 are marked `no_ortholog` (Ensembl Compara returned no
   orthologue for the anchor gene, or the chromosome could not be mapped).
   Presence/absence results therefore cover fewer species for some loci, and
   absence of a window is not evidence of biological absence.
9. **Gene-anchored ortholog windows ±50 kb (capped at 100 kb).** Cross-species
   signals are window-level, not base-pair-level orthology of the element copy.
   Reference assembly differences and indels shift coordinates.
10. **Human-only repeat annotation.** Only the four human windows have
    RepeatMasker annotations; non-human windows have none, so ERV-context flags
    apply only to human fragments.
11. **Human ERV reference library is not exhaustive.** Seven Pfam domains
    (RVT_1, RVT_2, RNase_H, rve, zf-Integrase, RVP, Gag_p24) and 70 reference
    proteins (58 Pfam seed representatives + 12 curated NCBI RefSeq
    ERVK_Pol/ORF2_like records). Families outside this panel are invisible.
12. **Reference library license notes.** Data are redistributed under the
    source-database terms recorded in `LICENSE`, `provenance_register.csv` and
    `dataset.json`; users are responsible for checking terms for their own use.
13. **User-uploaded data** are limited to 60 MB per file and 20 million
    residues per sequence in the interactive workflow. Whole vertebrate
    chromosomes exceed this and must be analysed with the scripted pipeline on
    a larger configuration. Cross-species comparison is not computed for a
    single upload.
14. **No annotation upload for non-human user data is pre-labelled.** Uploaded
    GFF3/GTF/GenBank features are used only for the ERV-context flag based on
    keyword matching of feature names/types.

## C. Statistical limitations

15. **Two-stage design.** Only prescreened fragments (all focal ERV fragments
    plus a capped number of non-focal fragments) enter empirical calibration,
    and FDR applies to that calibrated family. The genome-wide false-discovery
    burden for uncalibrated fragments is not controlled.
16. **Gumbel tail calibration is an extrapolation.** When the observed score
    exceeds the largest null score, the reported p-value is a Gumbel
    method-of-moments tail estimate (`p_method = gumbel_tail`, ≥ 1e-12); the
    non-parametric value 1/(n+1) remains available as `p_empirical`. The
    estimator is not exact and depends on the fitted null moments.
17. **Null model assumes exchangeability of residues.** Composition-preserving
    monomer shuffles preserve amino-acid composition but not local secondary
    structure or repeats; composition bias is additionally checked via
    low-complexity fraction and entropy.
18. **No multiple-testing correction across methods jointly.** BH FDR is applied
    separately to profile-HMM and pairwise p-values.
19. **Benchmark thresholds** are the 95th percentile of negative-control scores
    per family; test sets are small (10 positives per family, 10 globin + 10
    shuffled + 10 reversed + 10 low-complexity + 10 random negatives per
    family), so confidence intervals are wide and metrics are coarse.
20. **Profile-HMM benchmark optimism (data leakage inherent to Pfam).** Pfam
    HMMs are built from family members, so sensitivity on held-out UniProt
    members is optimistically biased. Pairwise references come only from seed
    representatives, so the pairwise benchmark is leakage-free with respect to
    held-out positives. This is stated in the benchmark tables and report.
21. **Synthetic experiments are not biological validation.** They measure
    algorithmic behaviour under controlled substitutions, indels, truncation,
    fragmentation, frameshifts and stop codons only.

## D. Evidence categories

22. **Category 5 is rule-based, not wet-lab validation.** It requires FDR
    significance for both methods, ERV context, cross-species support, a
    curated external match (≥ 80% identity, ≥ 70% reference coverage, ≥ 80 aa),
    and intact domain architecture (profile coverage ≥ 0.5). It remains
    computational evidence requiring literature/curation review.
23. **Category assignment can be sensitive to thresholds** (FDR 0.05, coverage
    0.20, low-complexity fraction 0.5). Threshold robustness is shown on the
    Statistical Significance page for the FDR cut-off only.

## E. Delivery and environment

24. **Streamlit Community Cloud deployment was not performed or verified.**
    Repository configuration is prepared; deployment needs the user's GitHub
    account.
25. **Windows `.bat` launchers** were verified through the PowerShell scripts'
    diagnostics and through starting the server manually; a clean-machine
    double-click test was not possible on the build machine.
26. **Crossref verification** confirmed bibliographic metadata for 35
    references at build time; it cannot confirm that each paper supports the
    exact statement attributed to it.
27. **Data were retrieved in December 2026** and database releases change;
    `scripts/build_dataset.py --refresh` re-acquires the dataset and records new
    release numbers and checksums.
