### Spec v6: post-review extensions (locked 2026-11-28 08:40 +08, before any v6 code was run)

These are exploratory extensions of v1.8.0, and all three workstreams are classified as exploratory.

- **Untouched records.** None of them alters the prespecified v5 results. These stand as recorded:
  - the fixed-weight synthetic-bulk rule (not met);
  - the GSE85176 replication (not met);
  - the Phase 9 cross-lineage acceptance (not met).
- **Priority.** Workstream 1 has priority. Workstreams 2 and 3 run only if each can be completed and independently checked by 2026-12-02. The SBS results freeze on 2026-12-04.
- **Scope limits.** No foundation models, no predictive benchmarks and no cytokine screening.

**Shared rules**
- **Data.** Only existing caches are used:
  - `cache/stimulated_state/gse181897_all_conditions.rds` (through `utils_gse181897.R`);
  - `cache/stimulated_state/pseudobulks.rds`;
  - `cache/gse181897/GSE181897_concat.4.raw.h5ad`.
- **Donor sets.**
  - D10 (≥ 10 cells in both untreated and IFN-β, mono and NK) for IFN-β.
  - DR (C+B+R common) for R848.
  - Labels are author-attested: C untreated, B IFN-β, R R848.
- **Unit of inference.** The donor. All intervals are paired donor-bootstrap percentile intervals: 2000 replicates, the same resampled donors in both conditions, seed 20261127, `RNGkind("L'Ecuyer-CMRG")`. Genes and cells are never treated as replicates.
- **Programmes.**
  - The 10-gene panel (`core_isgs.tsv`).
  - Comparators are the 36 coherent non-IFN Hallmark programmes used in v5: `hallmark_all.tsv`, excluding the IFN-α and IFN-γ sets and IFNALL genes, with ≥ 10 expressed genes. For each, 200 random 10-gene subsets are drawn and the median is taken, as in v5 Phase 8.
  - Hallmark IFN-α minus the panel is a second, independent ISG programme.

#### Workstream 1 (priority): covariance architecture, Σ = D R D

**Question.** Is the IFN-β-associated fall in resting ISG programme variance due to smaller gene-wise variances (D), weaker inter-gene correlation (R), or a reorganisation of correlation structure beyond uniform weakening?

**Estimands.** These are computed per lineage (mono, NK) and stimulus (B on D10; R on DR).
- **Programme variance.** For donor-level panel logCPM (`norm_set`, as in v5 Phase 8), V(D, R) = 1ᵀ D R D 1 / m².
- **Counterfactuals.** V_CC = V(D_C, R_C), V_SS = V(D_S, R_S), V_SC = V(D_S, R_C) and V_CS = V(D_C, R_S).
- **Total.** Δ = log₂(V_CC / V_SS).
- **Two-factor Shapley split** (exact, Δ = Δ_D + Δ_R):
  - Δ_D = ½[log₂(V_CC/V_SC) + log₂(V_CS/V_SS)];
  - Δ_R = ½[log₂(V_CC/V_CS) + log₂(V_SC/V_SS)].
- **Reorganisation.**
  - R_U(λ) = I + λ(R_C − I), with λ set so that its mean off-diagonal equals R_S's.
  - ρ_reorg = log₂(V(D_S, R_U) / V(D_S, R_S)). This is the part of Δ_R not explained by uniform weakening of R_C.
  - Also reported: the correlation between the off-diagonal entries of R_C and R_S (structure similarity), with a bootstrap interval. This is descriptive only, because entries are not independent.
- **Noise sensitivity (required).** Partition noise lowers the observed correlation more when signal variance is small, which is the stimulated case. All estimands are therefore recomputed on split-cell signal covariance: Σ_sig = ½(Cov(X₁, X₂) + Cov(X₂, X₁)), with X_h the half-sample logCPM (`H1`, `H2` from `norm_set`). D and R are derived from Σ_sig. If any diagonal of Σ_sig is ≤ 0, or R_sig is not positive semi-definite, the nearest-PSD repair is not used: the bootstrap replicate is recorded as undefined.
- **Comparators.** The same estimands for each coherent non-IFN programme (median over subsets) and for Hallmark IFN-α minus panel. The panel's percentile among programmes is reported for Δ_R / Δ.
- **Cross-cohort.** Total-covariance estimands in GSE96583 (8 donors), HIRISA (5) and HCD (12) for IFN-β vs untreated. Point estimates only when n < 8; otherwise donor-bootstrap intervals. Generalisability is judged by the sign and the Δ_R share, not by pooling genes.

**Acceptance (per lineage and stimulus, primary = total covariance).**
- **Correlation-dominated:** Δ_R / Δ > 0.5, the bootstrap lower bound of Δ_R > 0, and Δ_R > Δ_D in ≥ 95% of replicates.
- **Marginal-dominated:** the symmetric conditions with Δ_D.
- **Otherwise:** mixed.
- **Selective reorganisation:** the ρ_reorg interval excludes 0. Otherwise it is "consistent with uniform weakening".
- **Robustness:** a classification is reported as robust only if the noise-corrected analysis gives the same class. If not, it is reported as noise-sensitive.

**Stopping rule.** If Δ's own interval includes 0 for a lineage × stimulus (no reduction to decompose), the decomposition is reported as not identified for that case. If more than 20% of noise-corrected replicates are undefined, the noise-corrected analysis is reported as not identified.

#### Workstream 2 (conditional): cellular origin of resting ISG heterogeneity

**Question.** Among untreated cM and NK cells, is donor-to-donor variation in the panel score due to differing prevalence of an ISG-high cell state, or to differing expression within comparable states?

**Data and eligibility.**
- Untreated (C) and IFN-β (B) cells of ct2 cM and NK, from D10 donors.
- Cells are thinned binomially to a common depth of 2000 UMIs. Cells below that depth are dropped.
- Donors need ≥ 20 retained cells per lineage.

**State definition (independent of the panel).**
- The classifier score is the mean log1p count of Hallmark IFN-α-minus-panel genes after thinning.
- "ISG-high" means a classifier score ≥ the 5th percentile of the same lineage's IFN-β cells, pooled across donors. This is an empirically anchored IFN-responsive state.
- Sensitivity thresholds are the pooled untreated q90 and q95.

**Estimands.** For each donor d:
- the prevalence p_d;
- the mean panel score of ISG-high cells (h_d) and of the other cells (l_d);
- m_d = p_d h_d + (1 − p_d) l_d.

From these:
- **Prevalence component:** Var_d of m_d with h_d and l_d fixed at their donor means.
- **Within-state component:** Var_d of m_d with p_d fixed at its mean.
- **Shares:** each component's share of Var_d(m_d).
- **Discriminating quantity:** the between-donor variance of l_d after subtracting its within-donor sampling variance (mean of s²/n). A non-zero value means donor differences exist within the comparable (non-high) state.

**Sensitivities.**
- the two other thresholds;
- no thinning (log-normalised by total UMIs);
- each donor subsampled to 20 cells;
- monocytes including ncM.

**Identifiability check (stopping rule).** The prevalence analysis is terminated, with the limitation documented, if either:
- < 1% of untreated cells are ISG-high under the primary threshold; or
- fewer than half of donors have ≥ 1 ISG-high cell.

The within-state result is still reported. If the within-state and prevalence shares change rank across thresholds, the result is reported as threshold-dependent and not interpreted.

**Acceptance.**
- **"Within-state variation present":** the lower bound of the l_d between-donor variance > 0 under the primary threshold and in all sensitivities.
- **"Prevalence-dominated":** prevalence share > 0.5, with lower bound > 0.3, under the primary threshold and in both other thresholds.

#### Workstream 3 (conditional): synthetic-bulk composition audit

**Question.** In v5 synthetic bulk, is the attenuation under observed composition due to (a) composition variability as such, or (b) dependence between a donor's composition and its lineage-specific expression, including the C–S pairing of composition?

**Aggregates.** GSE181897, D10, panel and GSE85176 programmes; v5 `agg` conventions, transcript-weight mode.
1. **Fixed:** the v5 primary.
2. **Observed composition:** each donor's own transcript shares in each arm.
3. **Permuted-paired:** each donor's C and S expression profiles are mixed with the C and S transcript shares of donor π(d), using one permutation π for both arms. This keeps composition variability and the within-donor C–S pairing of composition, and breaks the expression–composition dependence.
4. **Permuted-independent:** independent permutations in C and S. This also breaks the C–S pairing.

Permutations: 200, seed 20261127. Each yields C; the median and the 2.5–97.5% range over permutations are reported, and the donor bootstrap is applied for aggregate 2.

**Estimands.**
- **Attenuations** relative to fixed: A_obs, A_perm_paired, A_perm_indep.
- **Dependence component:** A_obs − A_perm_paired.
- **Pairing component:** A_perm_paired − A_perm_indep.
- **Empirically defensible mixture check.** Composition variability is restricted to the observed between-donor SD of each lineage's transcript share, scaled by 0.5, 1 and 2, and sampled from a Dirichlet matched to the observed mean shares (200 draws). This shows how attenuation scales with composition variability.

**Acceptance.**
- **"Attenuation persists without dependence":** the median A_perm_paired > 1 log₂ for the panel, with the permutation range excluding 0.
- **"Dependence-driven":** A_obs − A_perm_paired > 1 log₂ and A_perm_paired < 0.5.

**Stopping rule.** If the observed-composition aggregate's bootstrap interval for C_obs includes C_fixed, there is nothing to decompose, and the workstream ends.

#### Records

- **Outputs.** Workstream 1 writes to `results/stimulated-state/extensions/ws1_*`, workstream 2 to `ws2_*` and workstream 3 to `ws3_*`.
- **Scripts.** `covariance_architecture.R`, `cellular_origin.R` and `bulk_composition_audit.R`.
- **Changes after locking.** Any deviation is recorded below with its time and reason, and no acceptance rule is changed after outputs are seen.

#### Deviations (recorded after execution)
- **Post-lock code changes (2026-11-28, from the software review, before the clean-checkout run).**
  - R848 comparator gene pools in scripts 18 and 19 now use the C+B+R expression filter (`keepR`) instead of `keepB`. This affects only R848 comparator rows.
  - Fit lookups in scripts 13, 16 and 18 now fail on a missing key.
  - The script 13 PPC and E2-retention outputs gain a `case` column.
  - No acceptance rule changed.
- **Workstream 1.**
  - The noise-corrected analysis is **not identified** in every case. The symmetrised cross-half covariance gives correlation matrices with |r| > 1 and negative eigenvalues even in untreated cells (mono C: minimum eigenvalue −0.52, max |r| 1.15). Under the stopping rule, no repair was attempted.
  - The primary classifications are therefore reported as "not confirmed by the noise-corrected analysis".
  - R848 cases are "not identified" because Δ's interval includes 0.
- **Workstream 2.**
  - **Depth.** Thinning is binomial to an expected depth of 2000 UMIs. Every selected cell had ≥ 2000 UMIs (7,827 of 7,827), so the depth filter removed none.
  - **Imputation.** If a donor had no ISG-high cell, h_d was imputed with the donor-mean h. The spec did not specify this.
  - **Primary threshold.** Under the IFN-β q05 threshold, the prevalence analysis is **terminated by the identifiability rule**: fewer than half of donors have an ISG-high cell (mono 47%, NK 46%). Only the untreated q90 and q95 thresholds identify prevalence.
  - **Acceptance.** "Within-state variation present" is met in NK under every analysis. In monocytes it is **not met**, because the 20-cell subsample's lower bound is −2e-5, against > 0 required in all sensitivities. "Prevalence-dominated" is met nowhere.
- **Workstream 3.** Run as specified. The stopping rule was not triggered.
