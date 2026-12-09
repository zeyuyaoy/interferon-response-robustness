# GSE181897 audit specification v2 (locked 2026-11-26, before scripts 10–11 were run)

The v1 specification (reports/stimulated_state.md §7) and `gse181897.R` outputs stay unchanged as the continuity analysis. This file defines the new analyses. Changes after lock are listed at the end with reasons.

## Inputs
- `cache/stimulated_state/gse181897_all_conditions.rds` from `gse181897_build.R`. It holds classical monocytes (`ct2 == "cM"`) and NK (`ct2 == "NK"`), with conditions A, B, C, G, P and R. The stray code `0` is dropped. Cells within each donor × lineage × condition are randomly split into halves (seed 20261127).
- Normalisation is the v1 rule: per-lineage TMM with prior count 2, on full profiles (half 1 + half 2). Every condition used in an analysis is normalised together with the control condition C.
- A programme score is the mean logCPM over the programme's genes.

## Gene programmes (fixed before outcomes)
- Primary: the ten-gene panel (`analysis/inputs/core_isgs.tsv`).
- IFN: Hallmark IFN-α minus panel; Hallmark IFN-γ; IFN-γ-only (IFN-γ minus IFN-α minus panel).
- Non-IFN (msigdbr, MSigDB 2026.1.Hs H): `HALLMARK_TNFA_SIGNALING_VIA_NFKB`, `HALLMARK_INFLAMMATORY_RESPONSE`, `HALLMARK_IL6_JAK_STAT3_SIGNALING`, each with IFN-α, IFN-γ and panel genes removed.
- Non-panel programmes keep only genes that pass `filterByExpr` in both lineages.
- Cognate pairs: B ↔ IFN-α-minus-panel and panel; G ↔ IFN-γ-only; A ↔ TNF–NF-κB; R ↔ TNF–NF-κB and inflammatory; P ↔ TNF–NF-κB, NK only (PMA/I monocytes are not annotated as cM).

## Eligibility
- Primary: v1 rule, ≥ 10 cells per lineage × condition and control viability ≥ 50%.
- Threshold grid: 10, 20, 30 and 50 cells, each on its own eligible set and also on the common subset eligible at ≥ 20.
- For each ligand, donors need ≥ 10 cells in both lineages in C and in that ligand. P is the exception and needs NK only.

## Statistics
- C = log₂(Var_d B / Var_d S), on the programme score within a lineage. It is reported with variances, n and a donor bootstrap 95% interval (4,000 draws), and is not computed if either variance is < 1e-6.
- Measurement-corrected C_signal uses the cross-half covariance Cov(half1, half2) across donors as the between-donor signal variance, separately for B and S. It is not computed if either covariance is ≤ 0.
- Split-half reliability = Cov(h1, h2) / Var(full), with a Spearman–Brown step-up.
- Robust dispersion uses log₂ of the MAD ratio.
- Pitman–Morgan p, plus a Shapiro test of (B + S) and (B − S) as a diagnostic.
- Pool-aware analysis. Each donor × condition sample sits in exactly one pool, and donors are crossed with pools. Two methods:
  - (i) OLS with sum-to-zero fixed effects for the pool of the C sample and the pool of the stimulated sample.
  - (ii) Two-way cluster-robust (CGM) SE of the mean contrast, clustered on pool(C) and pool(S), with t on 11 df.
  - For variance, programme levels are residualised on their own pool fixed effects, with df correction.
- Leave-one-pool-out drops any donor whose C or stimulated sample was in that pool.
- Thinning: binomial thinning of each stimulated profile, so that its programme-gene count total equals that of the same donor's control profile. This equalises gene-specific information, not library size. A library-size thinning variant is also run. 50 replicates.
- Simulation: NB counts from latent expression. Dispersion comes from edgeR `estimateDisp` on the control profiles of each lineage; library sizes are the observed ones. Scenarios:
  - S1: latent between-donor variance unchanged (additive log shift).
  - S2: latent variance reduced to the observed C_signal.
  - S3: S1 with stimulated libraries thinned 50%.
  - S4: S1 with 20% random global composition change per stimulated sample.
  - 200 replicates each.
- Controls are ten-gene panels with 2,000 draws, from genes outside all IFN sets that pass the filter. Each panel gene gets a lineage-specific caliper partner:
  - K1: |Δ control mean logCPM| ≤ 0.25.
  - K2: K1, plus |log₂ ratio of control between-donor variance| ≤ 0.5. The caliper widens to 0.5 / 1.0 if fewer than 5 candidates qualify.
  - K3: IFN-β induction within ±25% of the panel gene's, drawn from non-IFN genes. This one is response-conditioned and is reported as mechanistic, not as a negative control.
  - Gene correlation structure is not matched. Panels are scored with the same donor-level pipeline, so donor dependence is preserved.
  - The percentile of the observed C is reported against each.
- Prediction: leave-one-donor-out comparison of a constant endpoint (mean S), a constant induction (B + mean R) and OLS S ~ B, by RMSE on S, with paired donor squared-error differences and a t interval. Run for each ligand × lineage × programme with cognate induction ≥ 0.5.

## Decision rules
- Treatment labels count as authoritative only if a non-expression source maps each code. Otherwise the convergence claim stays "conditionally supported".
- Convergence counts as surviving measurement noise if C_signal > 1 (a 2× variance reduction) and its donor bootstrap lower bound > 0, in both lineages, and the thinned C keeps ≥ 50% of the observed C.
- Programme specificity is accepted only if the observed panel C exceeds the 95th percentile of K1 and of K2.

## Deviations after lock
1. **Thinning transformation (2026-11-26).** In the panel-matched thinning, stimulated libraries shrink about 30-fold. edgeR's prior count is scaled by library size, so the thinned profiles got an effective pseudocount of about 0.06 counts per gene, against about 2 for controls. That makes the comparison of transformations unequal, and the thinned C_signal collapsed to about 0. A diagnostic on one replicate localised the cause. We added a second readout that applies the same count-unit pseudocount (0.5 per gene; library size without TMM) to both conditions. Both readouts are reported. The edgeR-pipeline thinning result is kept and labelled as transformation-confounded.
2. **K3 for monocytes cannot be built.** No non-IFN gene reaches ±25% of the induction of at least one panel gene. It is reported as not constructible; the caliper was not widened.
3. **CITE-seq gating (not prespecified in detail).** The first rule, k-means thresholds on CD14, CD56 and CD3, put 55% of RNA-annotated monocytes in "other". Surface CD14 CLR falls under R848 (median −0.12) and IFN-γ (0.54), against 1.16 in controls. We added a multi-marker rule as a second readout: myeloid when CD33 + CD11c > CD56 + CD335 + CD94 − 1. Both rules are reported. Neither rule enters any expression estimate.
