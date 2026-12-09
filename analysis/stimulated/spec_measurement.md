### GSE181897 measurement-validation specification v3 (drafted 2026-11-27T12:44Z, before scripts 13–15 were run)

This specification is new. It does not edit `spec_gse181897.md`. The v2 thinning test, its failure and its outputs (`results/stimulated-state/gse181897-audit/thinning.csv`) stay as the record of an inconclusive prespecified test. v3 neither redefines its success criterion nor replaces its output. All new outputs go to `results/stimulated-state/measurement/`. Changes made after the independent review and before execution are listed in "Review changes". Changes made after execution are listed in "Deviations".

#### Locked conventions (inherited from v2, not changed)
- Input: `cache/stimulated_state/gse181897_all_conditions.rds`, which holds random cell halves (seed 20261127).
- Primary panel: the ten genes in `analysis/inputs/core_isgs.tsv`.
- Broader programme: Hallmark IFN-α minus the panel.
- Primary donors: D10, the 39 donors with at least 10 cells per lineage in C and B and control viability of at least 50%.
- R848 comparison donors: those eligible for both C+B and C+R.
- Treatment codes are taken from `analysis/inputs/gse181897_treatment_codes.tsv` and remain conditional.
- Seed: 20261127. Donor bootstrap: 4,000 draws for moment statistics and 200 for likelihood fits.

#### Diagnosis of the v2 thinning failure (recorded before redesign)
- The v2 `panel` thinning used a donor-specific retention probability, p_d = (control panel count of donor d) / (stimulated panel count of donor d). It is a function of that donor's own outcome. It ties each stimulated library's depth to its own resting ISG level.
- p_d was applied to the whole stimulated library. The readout then re-estimated TMM factors on libraries thinned up to ~40-fold, and the two halves shared the re-estimated factor.
- The readout was the prespecified edgeR logCPM with prior count 2. The fixed-pseudocount column in the same output did not collapse (C 3.99 / 2.59). The failure is therefore a property of the readout and of the design. It is not evidence about latent variance. v3 treats both as design faults to avoid. It does not treat them as a reason to reinterpret v2.

#### Estimands
For donor d, lineage ℓ, programme G and condition t, the observed score is Y = X + U + ε. X is latent expression, U is the shared donor-condition sample effect (processing, pool, composition, normalisation factor) and ε is partition-specific sampling noise.
- **Level 1 (observed).** C_obs = log₂(Var_d Y_ctrl / Var_d Y_stim).
- **Level 2 (shared signal).** C_shared = log₂(K_ctrl / K_stim), where K_t = Cov_d(Y⁽¹⁾, Y⁽²⁾) across disjoint cell partitions. It estimates Var(X + U), not Var(X).
- **Level 3 (latent, model-based).** C_count = log₂(σ²_b,ctrl / σ²_b,stim) from the count model E3. σ²_b is the donor-level log-rate variance shared by partitions. Like Level 2, it contains Var(U).
- **Level 4 (mechanism).** Not estimable from these data.

#### E1 — whole-library depth matching (sequencing-depth control)
- Within each lineage, the common target T_ℓ is the 10th percentile of full-profile library sizes over all C and B profiles of the D10 donors.
- Each profile with a library above T_ℓ is thinned with retention T_ℓ / lib, by binomial thinning of every gene in each half, applied separately to each half. Profiles at or below T_ℓ are left unchanged.
- The retention depends only on library size. It never depends on ISG counts.
- Readouts:
  - (a) the v2 pipeline (TMM re-estimated, prior count 2);
  - (b) the exposure-aware readout: log₂((z + c) / (q · lib · nf) · 10⁶), with the original unthinned nf and c ∈ {0.5, 1, 2}.
- Statistics: C_obs and C_shared. Ten seeds; the median and range are reported.

#### E2 — gene-specific expected-information matching (principal thinning readout)
- **Retention.** For gene g and lineage ℓ, q_gℓ = min(1, median_d(y_dgℓ,C / E_dℓ,C) · Ē_ℓ,C ÷ median_d(y_dgℓ,B)). This is the ratio of the typical control expected count to the typical stimulated count, so that the stimulated count of gene g matches the control's expected count at control depth.
- **Cross-fitting.** q is estimated by two-fold donor-disjoint cross-fitting with a fixed fold assignment from the seed. The fold-A q is applied to fold-B donors and the reverse. Within a fold, q is common to all donors. No donor's own response sets its own q.
- **Thinning.** The stimulated counts of gene g in each half are thinned with Z ~ Binomial(y, q_gℓ). Control counts and other genes are untouched.
- **Readout (exposure-aware).** log₂((Z + c) / (q_gℓ · E_dh) · 10⁶), where E_dh is the half library × the original full-profile nf. This keeps the expected relative expression of every donor, since E[Z / q] = y. The added binomial variance is common across donors in expectation. c ∈ {0.5, 1, 2}; c = 0.5 is primary, and the full range is always shown.
- **Information criterion.** A gene enters E2 only if the median matched stimulated count per half is at least 2 in that lineage. Otherwise the gene is reported as "not information-matchable" and dropped from the E2 panel. If fewer than 6 of the 10 genes qualify, the lineage is reported as not estimable.
- **Expected behaviour.**
  - Under unchanged latent variance, C_obs(E2) ≈ 0.
  - Under complete stimulated convergence, C_obs(E2) has a ceiling of log₂(Var Y_ctrl / noise_ctrl). This ceiling is computed and reported alongside.
- **Replicates.** 20 seeds; the median and the 2.5–97.5% range over seeds are reported, together with a donor bootstrap on seed 1.

#### E3 — count-likelihood variance components (principal measurement-sensitive endpoint, subject to E4)
- **Model.** For each gene g, lineage ℓ and condition t separately, a Poisson–lognormal model is fitted to half-level counts y_dh:
  - y_dh | λ ~ Poisson(E_dh · λ_dh);
  - log λ_dh = α + b_d + e_dh;
  - b_d ~ N(0, σ²_b), e_dh ~ N(0, τ²).
  - E_dh = half library × full-profile nf. The thinning exposure log q enters the offset when E3 is applied to E2 data.
- **Fitting.** Maximum likelihood by nested Gauss–Hermite quadrature (25 × 25 nodes), with optim (L-BFGS-B) on (α, log σ_b, log τ), using a base-R implementation. lme4 and glmmTMB are not installed, and no package is added.
- **Identifiability.** σ²_b and τ² are separated by the two partitions per donor. τ² and the Poisson variance are separated by the known Poisson variance. σ²_b cannot be separated from shared sample-level technical variance (U), and this is stated wherever E3 is reported.
- **Boundary.** σ_b < 0.01 is reported as a boundary estimate. No constant is added, and the ratio is reported as "boundary".
- **Programme aggregation (prespecified).**
  - C_count,sum = log₂(Σ_g σ²_b,g,C / Σ_g σ²_b,g,S), the gene-wise latent variance sum.
  - The median over genes of the gene-level log₂ ratios.
  - Donor bootstrap (200 draws) resamples donors jointly across all genes and both conditions, which keeps the gene correlation and the pairing.
  - The genes are never treated as replicates.
- **Sensitivity.**
  - (i) E = half library only (nf = 1);
  - (ii) pool fixed effects in α, using the pool of the sample;
  - (iii) applied to E2-thinned data with the log q offset.
- **Diagnostics.** Boundary fraction, convergence code, and a comparison of the observed with the model-implied half-difference variance.

#### E4 — simulation calibration (gate for E2 and E3)
- **Generator.** The generator is the fitted E3 model:
  - control α_g, σ_b,g and τ_g per lineage;
  - stimulated α_g and τ_g from the stimulated fits;
  - observed half libraries and nf;
  - donor effects drawn from a multivariate normal with the empirical between-gene correlation of the control cross-half covariance, shrunk 50% toward the identity.
- **Scenarios.**
  - N0: stimulated latent σ_b = control σ_b.
  - R4: stimulated latent variance = control / 16, a true C of 4.
  - R1: control / 2, a true C of 1.
  - I1: control × 2, a true C of −1.
  - NL: N0 with stimulated libraries halved and cell numbers unchanged.
  - NU: N0 plus a shared sample-level multiplicative effect, sd 0.2 on log, added to both halves of the stimulated samples only. This is the known blind spot of covariance and E3.
  - NS: N0 with sparse NK controls, control libraries scaled by 0.5.
- **Replicates.** 100 per scenario per lineage (50 for the E3 fits).
- **Procedures applied.** v2 C_obs (prior count 2 on simulated counts), C_shared, E2 (C_obs after matching) and E3 (C_count,sum).
- **Reported.** Bias relative to the true C, the 95% coverage of the E3 bootstrap (on 20 replicates of N0 and R4 only, for compute), the false-positive rate (fraction of N0 replicates with an estimate > 1) and the failure rate.
- **Acceptance gate.**
  - E2 is accepted as a valid null test if its median under N0 is |C| < 0.5 and its median under R4 is > 1.
  - E3 is accepted if its median bias under N0, R1 and R4 is within ±0.5 and the N0 false-positive rate is ≤ 10%.
  - A procedure that fails is reported as such, and its empirical estimate is not interpreted.

#### Interpretation (prespecified)
- **Substantial reduction persists.** If E3 passes E4 and its empirical C_count,sum has a 95% interval excluding 1 (a two-fold reduction), and E2 passes E4 and its empirical C_obs(E2) is > 1 in both lineages, conclude: "abundance-dependent sampling precision does not explain the reduction under the tested Poisson–lognormal noise models". Shared sample-level effects (U) are not excluded by this.
- **Material measurement contribution.** If E3 or E2 is less than half of C_shared, conclude that measurement contributes materially.
- **Inconclusive.** If either procedure fails E4, or its estimate is unstable (bootstrap undefined > 20%), the result is "not established independently of measurement". No further thinning designs are run in this phase.

#### Phase 4 — partition audit (script 14)
- **Re-partitioning.** Re-read the h5ad and split each donor × lineage × condition sample into disjoint partitions, for seeds {1, 2, 3} × allocation fractions {0.5, 0.3}, giving 6 partitionings. The original split is kept as the reference.
- **Eligibility.** Fixed before partitioning (D10). A sample whose smaller partition has fewer than 3 cells is reported as lost coverage. Donors are not re-selected.
- **Normalisation variants.**
  - (a) full-profile nf shared by both partitions (as in v2);
  - (b) TMM estimated separately on each partition set;
  - (c) library size only.
- **Statistics.** K_ctrl, K_stim, C_shared, and the shared fraction K / Var(Y) for each partition, with a donor bootstrap (2,000) on seed 1.
- **Pool-aware bootstrap.** Resamples pools of the stimulated sample with all their donors. This is reported as a sensitivity analysis only, given 12 clusters.
- **Other lineages.** The same pass builds full pseudobulks for all ct2 classes in C, B and R, for Phase 6.

#### Phase 5 — IFN-β versus R848 (script 13)
- **Donors and normalisation.** Common donors eligible for C+B and C+R. A single joint normalisation on C+B+R, so that L = C_B − C_R holds exactly with shared controls. The v2 pairwise-normalised value (2.78) is kept as the continuity value, and the difference is reported.
- **L.** L = log₂(Var S_R / Var S_B), with a paired donor bootstrap (4,000) that keeps both stimulated samples of a donor and the shared control.
- **Mean difference.** S_R − S_B: the mean, a t 95% CI, the donor distribution and the gene-level differences.
- **Equivalence.** The margin is prespecified as ±0.5 log₂ (√2-fold) on the programme mean, with a TOST at α 0.05. This is reported, and a "similar" wording is used if TOST fails.
- **Measurement-aware versions.**
  - C_shared and E3 C_count for R vs B;
  - E2 applied to both R and B with retention matched to the control;
  - gene-wise per-gene L;
  - the Hallmark IFN-α-minus-panel programme.
- **Pool adjustment.** Variances are residualised on the pool of each stimulated sample.

#### Phase 6–7 — resting heterogeneity and covariance structure (script 15)
- **Decomposition.** Var(P) = (1/m²)[Σ Var(X_g) + 2 Σ_{g<h} Cov]. It is computed for C, B and R in mono and NK on the D10 / common donors. It is also computed on cross-partition covariances (Cov(X_g⁽¹⁾, X_h⁽²⁾), symmetrised) to remove partition noise.
- **Comparator.** The same decomposition for 2,000 K1 abundance-matched random panels (v2 caliper 0.25 on mean_B). Percentiles of the gene-wise term and of the covariance term are reported, along with the mean pairwise correlation.
- **Biological comparators.** Hallmark TNF–NF-κB, inflammatory and IL-6 programmes (non-IFN, prespecified).
- **Cross-lineage.** Correlations of the untreated panel score across ct2 classes, including cM, ncM, NK, cDC, pDC, B_Naive, B_Mem, T4_Naive, T4_Mem, T8_Naive and T_Tox, wherever at least 25 donors have at least 10 cells. Also the first eigenvalue share of the donor × lineage correlation matrix, untreated vs IFN-β.
- **Influence.** Leave-one-donor-out C_obs and var_B; the maximum change; donors with |dfbeta| > 2/√n are listed by ID only.
- **Covariates.** Spearman correlations of untreated monocyte panel score with control viability, n_cells, library size and pool (Kruskal–Wallis), with BH correction across this prespecified family. No inference about health status.
- **Phase 7 axis.**
  - Loadings: PC1 of the untreated Hallmark IFN-α ∪ panel genes, fitted on fold-A donors, and the reverse.
  - Held-out donors are projected for C, B and R using the control centring and loadings.
  - Reported: the variance along PC1 and the variance of the residual (all other dimensions) per condition, on held-out donors only.
  - No separate PCA per condition.

#### Phase 9 and 12
- **Phase 9.** The interpretable-induction criterion is fixed at a mean programme induction ≥ 1 log₂ in the lineage. Only combinations meeting it enter a C ~ induction comparison. This is a descriptive Spearman correlation across combinations, with no pooled p-value.
- **Phase 12.** Power by simulation for a paired variance comparison (Pitman–Morgan), with n ∈ {12, 16, 20, 24, 32}, true variance ratios of 2, 3 and 4 (well below the observed 7–20), correlation between conditions of 0, and 0.3 for R848 vs IFN-β, α = 0.05, and 5,000 replicates.

#### Review changes (independent pre-execution review, 2026-11-27, adopted before any v3 output existed)
The reviewer was a separate model instance of the same model, not a human expert. It read the code and outputs and ran its own checks.

- **R1 Diagnosis, quantified.**
  - In one v2 panel-thinning draw, var(log₂ re-estimated nf) for mono B was 0.10, against 0.017 unthinned. That is about 3× var_S. Its correlation with log p_d was −0.81, and the factor was shared by both halves.
  - filterByExpr kept 1,594 genes, against 5,180.
  - The fixed-pseudocount column stayed at C 3.99/2.59 (C_signal 4.15/2.81).
  - A donor-specific p_d does not bias E[Z/(p·lib)] on its own. The failure comes from the re-estimated, shared normalisation on heavily thinned libraries combined with the prior-2 readout.
- **R2 Quadrature.** The E3 likelihood uses Laplace-centred adaptive Gauss–Hermite (15 nodes) over b_d, with an NB kernel for partition noise. The earlier fixed 25×25 grid draft is dropped. It is validated against `integrate()` in the tests.
- **R3 What E2 tests.** Matching expected counts equalises only the Poisson share of partition noise. Extra-Poisson partition noise (cell sampling; φ_C ≈ 0.12 in mono) cannot be added by thinning. E2 therefore tests whether Poisson precision explains the reduction, and nothing more.
- **R4 Ceiling.** ceiling = log₂(Var Y_ctrl / noise of the thinned stimulated scores).
- **R5 E2 gene eligibility.** Set from control counts before thinning: control expected count per half ≥ 2. C_obs and C_shared without thinning are also computed on the same reduced panel.
- **R6 Retention.** q_gℓ is a single full-sample value per gene and lineage (median-based) that applies to all donors. Two-fold cross-fitting is dropped, because the fold step adds between-donor variance. q depends on medians over all 39 donors, not on any donor's own response.
- **R7 Comparable estimands.**
  - C_count,sum, a gene-wise latent variance sum, is compared with C_shared,genewise = log₂(Σ_g Cov_C,g / Σ_g Cov_S,g), using cross-half covariances of single-gene log-rates at c = 0.5.
  - It is not compared with the programme C_shared, which includes between-gene covariances.
- **R8 Primary choices.**
  - Primary E3 aggregator: C_count,sum. Primary c = 0.5. Primary E3 sensitivity: pool fixed effects.
  - If the primary and the pool sensitivity differ in sign, or by more than 1, E3 is reported as unstable.
- **R9 Boundary.** A boundary estimate in either condition makes that gene's ratio undefined in the bootstrap. A bootstrap draw that contains any boundary gene counts toward the 20% instability rule.
- **R10 E4 generators.** These are added beyond the self-generated model:
  - G1 gamma-distributed donor effects;
  - G2 partition noise proportional to 1/n_cells per half;
  - G3 nonparametric: observed control halves resampled with stimulated means imposed, and stimulated counts generated by rescaling each donor's own control rates (latent variance unchanged by construction);
  - NU control-only shared sample effect.
- **R11 Gates.**
  - E2 is valid if |median C| ≤ 0.5 under N0, G1, G2 and G3 in each lineage, and the median is > 1 under R4.
  - E3 is valid if |median bias| ≤ 0.5 in each lineage under N0, R1, R4, G1, G2 and G3, the sign under I1 is negative, and the N0 rate of estimates > 1 is ≤ 10%.
  - Coverage is reported descriptively and is not a gate.
- **R12 Bootstrap.** 1,000 draws for E3.
- **R13 Equivalence.**
  - Margin: ±0.5 log₂. Anchors: about 13% of the IFN-β NK panel induction (3.7 log₂) and about 10% of mono (5.2). This is below the √2-fold that expression studies usually treat as negligible.
  - If TOST fails, no "equivalent" or "similar" wording is used; the result is reported as "means differ by X (CI)" or "not shown equivalent".
- **R14 Exposure sensitivity.** An E3 variant uses an exposure from library counts that exclude all IFN-programme genes.
- **R16 Pool clustering.** Mean differences use the existing two-way CGM interval. Variance pool adjustment stays as residualisation.
- **R17 L reporting.** L is reported under the joint normalisation and under the v2 pairwise normalisation. L does not involve controls, so the two can differ only through nf.
- **R18 K1 comparator.** The gene-wise and covariance terms are reported separately.
- **R19 Phase 7.** Genes are scaled by the control SDs of the training fold.
- **R20 E1.** Descriptive only.

Not adopted: R15 (τ² ∝ 1/n_cells inside the E3 model). Instead, this misspecification is tested by the E4 generator G2.

#### Deviations (recorded after execution, 2026-11-27)
- **Script 13 failure.** Script 13 stopped with a syntax error (an extra closing parenthesis in the Phase 5 block) after E1–E3 had completed and `e3_fits.rds` had been saved. The parenthesis was fixed. The remaining sections (posterior predictive check, Phase 5, 9 and 12) were run from the saved fits by a resume script identical to lines 1–20, 151 and 189–256 of the fixed script. E3 was not refitted.
- **Influence rule.** The rule flags donors whose share of the resting variance exceeds 4/n, not by dfbeta. The leave-one-out change in C is also reported.
- **E3 bootstrap failures.** For R848 monocytes, 47% of bootstrap refits failed, meaning a zero or undefined stimulated variance sum. That interval is computed from the successful draws and is labelled unreliable. All other cases had failure rates of 1% or less.
- **E3 posterior predictive check.** The check found misfit in IFN-β monocytes: observed half-to-half variance is 2–8× smaller than simulated. This is reported as model inadequacy. The primary estimand was not changed.
  - **Correction (2026-11-28).** This finding was an artefact of a bug. `E3FITS` was keyed by programme and lineage only, so the R848 case overwrote the IFN-β case. The check therefore compared IFN-β data with the R848 fits, and E4 also took its parameters from the R848 case.
  - After the key fix and a full rerun of scripts 13 and 16, the check passes in every lineage × condition on both the partition-noise and the donor-variance statistics (`results/stimulated-state/context/phase1_ppc_adequacy.csv`).
  - Point estimates were unaffected, and the E4 gates still pass. See spec v5 and `reports/context_dependence.md` §1.
- **Figures 14–16.**
  - Captions were re-wrapped.
  - In fig15, the stimulus colours were changed from the lineage colours to green and purple.
  - fig16 was changed from bars on a log axis to points.
  - These are presentation changes only.
- **E4 v2-readout bug.** In the first run of script 16, the simulated v2 readout (`pr2`) divided a gene × donor matrix by a per-donor vector without transposing, so exposures were recycled down rows. The simulated C_obs(v2) and C_shared were therefore wrong. E2 and E3 used correctly transposed exposures, so the gates were unaffected. The readout was fixed and script 16 rerun; only the rerun outputs are kept.
- **E4 G3 gate.** The script tested the G3 E2 median one-sidedly (≤ 0.5). It was changed to |median| ≤ 0.5 to match R11. The verdict did not change (−0.03 / −0.07 in the first run).
- **E4 coverage.** E3 bootstrap coverage on 20 replicates was not computed. R11 makes coverage descriptive only and not a gate, and the compute went to the E3 fits.
- **E4 NU.** NU follows R10 (a control-only shared sample effect, variance = mean control σ²_b), not the original sd-0.2 stimulated-only wording. It is reported as a known blind spot, not a gate.
- **E4 G3 truth.** The G3 latent truth is −0.70 / −1.31, not 0 as R10's "unchanged by construction" stated, because truth is computed from the observed control-rate variances. The E2 gate treats G3 as a null, and E2 tracks that null: its bias against the computed truth is +0.67 / +1.24. The E3 gate uses bias against the computed truth.
- **R8/R9 applied after execution (found by the post-execution review).** NK E3 meets both instability rules:
  - R8: primary 3.43 vs pool FE 2.29, Δ 1.14.
  - R9: 76% of bootstrap draws contain a boundary gene.

  NK E3 is therefore reported as inconclusive. For monocytes, the R9 boundary-draw fraction was not recorded (NA).
- **E4 gates.** See `e4_gates.csv` and report §5.
