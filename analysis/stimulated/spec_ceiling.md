### Spec v7: shared-plateau (ceiling) test of IFN-β convergence (locked 2026-12-07 22:10 +08, before `ceiling_test.R` was written or run)

Exploratory. It responds to the 2026-12-07 adversarial review, which argued that the reduction in between-donor variance after IFN-β (C) is what a stimulated ceiling predicts.

**Already seen before the lock (disclosed):**
- The panel_10 rows of `results/stimulated-state/cross-cytokine/convergence_matrix.csv`: C, slope, mean_R, var_B and var_S per ligand and lineage.
- The GSE181897 IFN-γ convergence summary.

**Not computed before the lock:** fixed points, predicted slopes, and plateau-agreement statistics.

**Model.** For lineage ℓ and ligand L, the shared-plateau model says S_d = K_ℓ + (1 − f_L)(B_d − K_ℓ) + e_d.
- K_ℓ is one plateau common to all donors.
- f_L ∈ [0, 1] is the fraction of the distance to the plateau that the ligand covers.
- Strong agonists have f ≈ 1, so they reach K. Weak agonists stop part-way, so S regresses on B with slope b = 1 − f.

**Data.** Read-only, from existing result tables, using panel_10 levels only:
- **HCD:** `results/stimulated-state/cross-cytokine/levels.csv`, 12 donors.
  - Reference plateau: K̂ = mean S under IFN-β.
  - Partial agonists: IFN-α1 and IFN-γ.
  - Second full agonist: IFN-ω.
- **GSE181897:** `results/stimulated-state/gse181897/levels_by_donor.csv`.
  - Reference plateau: K̂ = mean S under IFN-β, 39 donors.
  - Partial agonist: IFN-γ, 37 donors.
  - Each statistic uses the donors shared by the two conditions it compares.

**Inference.** Donor bootstrap with 4,000 draws and seed 20261207. In each draw, the same donors are resampled for every condition within a cohort. Percentile intervals are reported, with the 90% interval used for equivalence and the 95% interval otherwise.

**Prespecified predictions and rules.** Each is evaluated per cohort × lineage × partial agonist.

- **P1, fixed point.** Fit S_L = a + b·B by OLS. The fixed point is x* = a / (1 − b). The model predicts x* = K̂. Let Δ1 = x* − K̂.
  - *supported:* the 90% CI of Δ1 lies inside ±0.5 log2.
  - *consistent:* the 95% CI contains 0 but the equivalence check fails.
  - *contradicted:* the 95% CI excludes 0.
  - A bootstrap draw where b ≥ 0.95 is counted as undefined. If more than 10% of draws are undefined, P1 is *not estimable*.
- **P2, slope from mean induction.** The model predicts b_pred = 1 − mean(S_L − B) / mean(K̂ − B). Let Δ2 = b_obs − b_pred. The rules are those of P1, with a margin of ±0.15.
- **P3, two full agonists share the plateau (HCD only, IFN-ω against IFN-β).**
  - *supported:* the 90% CI of the paired mean S_ω − S_β lies inside ±0.25, and the slope of S_ω on B has a 95% CI containing 0.
  - *contradicted:* otherwise.
- **P4, no untreated level above the plateau.** Count donors with B_d > K̂ + 0.25. The model predicts 0 to 1 such donors per cohort × lineage. The count is reported descriptively with no rule.

**Overall decision.**
- **"Convergence is quantitatively explained by approach to a shared plateau":** P1 is not contradicted in any cell, and P2 is supported or consistent in at least 75% of cells.
- **"Convergence exceeds the plateau prediction":** P1 or P2 is contradicted in at least half of the cells.
- **Inconclusive:** anything else.

IFN-γ uses a different receptor. A contradiction confined to IFN-γ is therefore reported as receptor-specific and does not count against the type I result.

**What this test cannot do.** It cannot separate a biological maximum of transcription from a technical one. It also cannot separate a common plateau from donor-specific plateaus whose spread is at or below the noise in S_β. Either result therefore narrows the reading of C. Neither establishes a mechanism.

**Outputs.** `analysis/stimulated-state/ceiling_test.R` writes `results/stimulated-state/ceiling/ceiling_tests.csv` and `results/stimulated-state/ceiling/decision.csv`.
