### Context-dependence specification v5 (locked 2026-11-28, before execution of script 18)

This spec covers the analyses run after v1.7.0. It changes no earlier spec. Spec v3 (E1–E4, R8/R9 stability rules) and spec v4 (GSE85176, acceptance C lower bound > 1) keep their criteria and their outcomes. Everything here is exploratory and post hoc relative to the GSE181897 results, which have all been seen.

#### Bug found before this spec was locked
- **Finding.** `measurement_validation.R` stored E3 fits as `E3FITS[[paste(lab, L)]]`. The IFN-β case and the R848 case are both labelled `panel_10`, so the R848 fit overwrote the IFN-β fit. The posterior predictive check (PPC) then matched IFN-β monocyte and NK data against the R848 fits. Script 16 read the same key, so E4 took its stimulated-state parameters from the R848 fits. Point estimates (`e3_summary.csv`, `e3_gene_level.csv`) were computed inside the loop and are unaffected; `phase5_count_model_L.csv` asked for the R848 fit and got it.
- **Evidence.** `e3_fits.rds` "panel_10 mono" S-fit φ equals the R848 rows of `e3_gene_level.csv` exactly (max difference 1e-16) and differs from the IFN-β rows (0.09).
- **Fix.** Keys become `paste(lab, stim, lineage)`; script 16 reads `"panel_10 B <lineage>"`. Scripts 13 and 16 are rerun in full. The pre-fix outputs are kept in the scratchpad for comparison and the change is recorded in the v1.8.0 notes. The reported "2–8× overprediction" and the E4 results are superseded by the rerun.

#### Phase 1 — E3 adequacy (decided by the corrected PPC)
- **Adequate** if, for panel_10 in each lineage × condition (C, B, R), at least 8 of 10 genes have observed half-to-half variance inside the simulated 95% band and the median ratio sim/obs lies in [0.67, 1.5].
- **If adequate:** no replacement model is fitted (stopping rule). E3 is then described as passing its PPC; NK keeps its R8/R9 failure, which the PPC does not affect.
- **If not adequate:** at most two candidates, each fitted once: (a) NB with donor-specific dispersion φ_d = φ₀ / n_cells,d; (b) a Poisson–lognormal with a partition-level lognormal term. A candidate is accepted only if it meets the PPC rule above, passes R8/R9 and has bias ≤ 0.3 in the N0 and R4 scenarios of the Phase 3 simulation. Agreement with E2 is not a criterion.
- **Diagnostics reported either way.** Per gene × condition: observed vs predicted half-to-half variance, by mean abundance; per donor: standardised partition residuals against n_cells.

#### Phase 2 — Moment estimator (split-cell CV²)
- **Estimand.** For gene g, condition t and donor d, r_h = y_h / E_h is the exposure-scaled count in partition h. If partitions are conditionally independent given the donor's relative abundance λ, then Cov_d(r₁, r₂) = Var_d(λ) with no Poisson or NB term. CV²_gt = Cov(r₁, r₂) / (mean r₁ · mean r₂). For a lognormal λ, σ²_gt = log(1 + CV²_gt), which is directly comparable with E3's σ_b².
- **Statistic.** C_mom = log₂(Σ_g σ²_gC / Σ_g σ²_gS) over the panel. Genes with CV² ≤ 0 in either condition are reported. If any occur, C_mom is undefined and no constant is added.
- **Uncertainty.** Donor bootstrap, 4,000 draws, reporting the share of undefined draws. It is reported for mono and NK, IFN-β (D10) and R848 (common donors).
- **Shared effects.** C_mom does not remove effects common to both partitions of a sample; this is the same limitation as C_shared.

#### Phase 3 — Simulation check of C_mom
- **Generator.** The corrected E3 fits (α, σ_b, φ per gene) and the observed exposures, with 10-gene correlation taken from the untreated cross-partition correlation (as in E4).
- **Scenarios.** N0 (σ_S = σ_C despite induction), R4 (σ²_S = σ²_C / 4) and R16 (σ²_S = σ²_C / 16), each in mono and NK. 200 replicates per scenario.
- **Reported.** Median bias, the share of undefined replicates and the coverage of the 95% bootstrap interval (computed on 50 replicates per scenario with 500 draws each).
- **Gate.** |median bias| ≤ 0.3 in N0 and R4 for C_mom to be used as a supporting estimator. NK is reported as unresolved if it fails.

#### Phase 4 — NK information audit
- **Reported per lineage × condition:** cells, UMIs, panel counts (median and 10th percentile across donors), observed score variance, cross-partition covariance, partition noise var(s₁ − s₂)/4, reliability K / var, and the E2 ceiling log₂(var_B / noise_S).
- **Required information.** This assumes partition noise scales as 1/cells. For target reductions of 1, 2 and 3 log₂, it reports the cell multiplier needed for the ceiling to exceed the target by 1 log₂.

#### Phase 6 — Synthetic bulk
- **Input.** The `all_lineages` pseudobulk from `gse181897_partitions.rds` (11 annotated lineages, donor × condition).
- **Donors.** D10 for C vs B; common C+B+R donors for R.
- **Aggregates.** All are expressed as pseudo-counts by scaling relative abundance to the observed summed library size, then passed through the same edgeR TMM logCPM (prior 2) readout:
  - **(i) observed:** counts summed over lineages;
  - **(ii) fixed cell proportions:** Σ_ℓ f_ℓ · (counts_dℓ / cells_dℓ), with f_ℓ the mean untreated cell fraction across donors. For a lineage with < 3 cells in a sample, the per-cell profile is replaced by that lineage × condition's mean per-cell profile, and the number of replacements is reported;
  - **(iii) fixed transcript weights:** Σ_ℓ w_ℓ · CPM_dℓ, with w_ℓ the mean untreated transcript share;
  - **(iv) counterfactual:** (iii) with the cM weight set to 0.05, 0.1, 0.2, 0.3, 0.5 or 0.7 and the other weights rescaled proportionally;
  - **(v)** cM only, and (iii) without cM.
- **Programmes.** panel_10; the GSE85176 primary programme (its 22 genes intersected with GSE181897); hallmark IFN-α minus panel.
- **Statistics.** C_obs with a donor bootstrap of 2,000 draws.
- **Composition.** Per-lineage cell fraction and transcript share by condition, with the paired B − C change (Wilcoxon).
- **Linear decomposition.** For aggregate (iii), the between-donor variance of the panel CPM sum is split into Σ w²Var and 2ΣwwCov, per condition.
- **Interpretation rule.** Composition is a plausible explanation for GSE85176 only if aggregate (i), or (iv) at a cM weight within the observed range, gives C_obs with a 95% interval that includes 0.27 and a point estimate below half of the cM-only estimate. This would show sufficiency in principle, not cause. Granulocytes are absent from PBMC, so whole blood cannot be emulated.

#### Phase 7 — Temporal
No new computation. The existing GSE226572 outputs (`dose-time/gse226572_trajectory_summary.csv`, 3 donors) are reported descriptively, with individual donors shown. No variance inference is made with 3 donors.

#### Phase 8 — Absolute resting covariance
- **Reported for GSE181897 mono and NK, C/B/R:** the genewise term (1/m²)ΣVar and the coordination term (2/m²)ΣCov in absolute units, each with a donor-bootstrap 95% CI, and the mean pairwise correlation.
- **Comparators:**
  - (a) 2,000 expression-matched random non-IFN panels (as in script 15);
  - (b) coherent Hallmark non-IFN programmes with ≥ 10 kept genes, 200 random 10-gene subsets each.
- **Comparator summaries.** Percentile, absolute difference from the comparator median, and (panel − median) / comparator SD. Fold ratios are not used as a headline.
- **Rescaling test.** Correlation-matrix change B vs C (mean pairwise r with bootstrap CI), first-eigenvalue share, and the share of stimulated panel variance along the untreated first eigenvector.
- **Other cohorts.** GSE96583 (8 donors), HIRISA (5) and HCD (12), mono and NK untreated, with the same decomposition and comparator (a) using 500 draws; GSE85176 is taken from its existing output.
- **Acceptance.** "Unusually coordinated" requires the coordination term to exceed the 95th percentile of both comparators in GSE181897. Cross-cohort consistency is descriptive given n ≤ 12.

#### Phase 9 — Cross-lineage donor state
- **Programmes.** Untreated programme scores per lineage (≥ 25 donors with ≥ 10 cells) for panel_10 and for each Hallmark non-IFN programme with ≥ 10 kept genes.
- **Specificity.** The panel's median cross-lineage correlation is compared with the distribution over the non-IFN programmes.
- **Donor factor.** F_d is the mean of the donor's standardised lineage scores. Its associations with pool (Kruskal–Wallis), control viability, total cells and total UMIs are tested by Spearman, with BH correction across these four tests.
- **Stimulation.** The same summaries are computed under R848 on the common donors.
- **Acceptance.** A "shared donor-associated ISG state" is a statistical finding if the panel's median cross-lineage r exceeds the 90th percentile of the non-IFN programmes and F_d has no BH-significant association with a technical covariate. It is not called systemic activation.

#### Phase 13 — R848 vs IFN-β
No new estimator. The report gives the Hallmark-minus-panel L already in `phase5_r848_vs_ifnb.csv`, and the count of panel genes with |R848 − IFN-β| < 0.5 from `phase5_gene_level.csv`.

#### Phase 14 — Power
- **Check.** The existing simulation (`phase12_power.csv`) is reproduced.
- **Extension:** n = 12, 16, 24, 32 and 48; ratios 2, 3 and 4; ρ = 0, 0.3 and 0.5; untreated reliability 1, 0.8 or 0.6, with the same absolute noise added to both conditions. Each cell uses 4,000 replicates and the Pitman–Morgan test at α = 0.05.
- **Effect inflation.** The GSE181897 effect is a discovery estimate, so the design uses ratios of 2–4 rather than the observed ~16–20.

#### Common rules
- **Fixed settings.** Seed 20261127, RNGkind L'Ecuyer-CMRG, 10 cores, results in `results/stimulated-state/context/`.
- **Code.** Scripts have no comments. Shared utilities are not edited except for the bug fix above.
- **Deviations.** Any deviation is recorded below after execution.

#### Review changes (2026-11-28, after review `reports/review_spec_context.md`, before the first run of script 18)
The review was done by a separate instance of the same model, not a human expert. Each change below overrides the corresponding text above.
- **A1 (bug scope).** The overwritten entry held both fits from the R848 case: its control fit (on the common C+B+R donors) and its stimulated fit. E4 took both from that case. No PPC had ever been run on the R848 condition.
- **B1 (two PPC statistics).** The half-difference variance cancels the donor effect. It tests partition noise (φ and exposure), not σ_b. A second statistic is therefore added: the cross-half covariance of log exposure-scaled counts across donors, which does depend on σ_b. A lineage × condition is adequate only if both pass: at least 8 of 10 genes inside the band on each statistic, plus the median ratio rule on the half-difference statistic.
- **B2 (predictability and decision unit).** The outcome is partly predictable: in the old output the correctly matched case `panel_10_beta_on_R848_donors` passed 10/10 genes. Each case uses its own control fit. The decision is made per lineage × condition. A lineage that fails keeps E3 as "not adequate" for that lineage only. Repair candidates (Phase 1) are fitted only for failing cells, and each candidate is judged in simulation by its own refit under V1 and V4.
- **B4 (scenario names).** Phase 3 scenarios are renamed V1, V4 and V16, meaning the variance is divided by 1, 4 or 16. They are unrelated to the v3 names R4 and R1.
- **C1 and C2 (linear primary).** The primary C_mom becomes log₂(Σ_g CV²_gC / Σ_g CV²_gS), using sums of covariance-based CV². A sum ≤ 0 is coded as +∞ or −∞; only both ≤ 0 is undefined. Bootstrap quantiles use all draws, and the share of infinite draws is reported. The truth in simulation is the linear CV² ratio. The log-scale per-gene version is secondary. A sensitivity uses exposure from non-IFN library counts without TMM.
- **C3 (G and NU generators).** Not done: there was not enough time before the freeze. The C_mom gate covers only the shared-correlation lognormal generator.
- **D2 (synthetic-bulk definitions).**
  - Lineages with a median untreated cell count < 5 are excluded from aggregates (ii)–(v), and the remaining weights are renormalised. Aggregate (i) keeps all lineages.
  - CPM in (iii)–(v) is library-size CPM within each lineage, with no TMM.
  - Any remaining sample-lineage with < 3 cells takes the pooled lineage × condition profile; the count of such replacements is reported.
- **D3 (one primary aggregate).** The primary aggregate is (iii), fixed transcript weights at the observed mean untreated weights. Attenuation is A = C(cM only) − C(iii), with a paired donor bootstrap. "Composition sufficient in principle" requires both that A's lower bound be > 0 and that C(iii)'s 95% interval overlap GSE85176's (−1.00, 1.39). The counterfactual weights are descriptive only. Platform and duration (9 h vs 22 h) stay confounded.
- **E1 (correlation also required).** "Unusually coordinated" also requires the mean pairwise r to exceed the 95th percentile of both comparators.
- **E2 (no duplicate genes).** Random panels are drawn without replacement, so every panel has 10 distinct genes.
- **F1 (technical residuals).** The shared-state acceptance additionally requires the panel's cross-lineage median r, computed after regressing each lineage score on pool, viability, log total cells and log total UMIs, to stay above the 90th percentile of the non-IFN programmes treated the same way.
- **F2 (reliability).** Disattenuated cross-lineage correlations are reported, using a binomial (p = 0.5) split-half reliability with Spearman–Brown correction. This captures Poisson noise only, not cell sampling, which is a stated limitation. The acceptance also requires the disattenuated percentile to be ≥ 90.
- **F3 (complete cases).** F_d is computed on donors with all eligible lineages present. Ambient-RNA and doublet covariates are not available and are a stated limitation.
- **G1 (size check).** Ratio 1 is added to the power grid. A non-normal scenario is not added.
- **Comparator programmes (from the test run).** A test run on stand-in fits, with output to the scratchpad only, showed that `hallmark_nonifn.tsv` holds only 3 programmes, too few for percentile rules.
  - The comparator pool for Phases 8b and 9 becomes all 48 non-IFN Hallmark sets from msigdbr 26.1.1 (`analysis/inputs/hallmark_all.tsv`), minus genes in IFN-α, IFN-γ or the panel.
  - Phase 9 lineage scores use genes with non-zero counts, as script 15 does, rather than those passing the expression filter.
  - The test run did show Phase 1, Phase 2 and Phase 6 values. These choices concern only the Phase 8 and 9 comparators and were fixed without reference to those values.
- **H1 (hash).** The SHA-256 of `context_dependence.R` at its first run was 2626905f199ec308106e4aa41779eeb96733f9cef2eb12e1d63166b35528fb87.

#### Deviations (recorded after execution)
- **Script 18 was run twice.**
  - The first run (SHA-256 2626905f…) had a reporting bug: the Phase 6 composition table printed untreated cell fractions and transcript shares after the sparse lineages had been zeroed.
  - The fix reports the raw values. It also adds one aggregate, labelled post hoc: observed composition with the sparse lineages (cDC, ncM, pDC) removed. Its purpose is to test whether those lineages, whose annotation shifts with condition, drive the attenuation. They do not: C is 2.26 vs 2.32 for the panel and 0.28 vs 0.21 for the GSE85176 programme.
  - The kept run has SHA-256 f0bc50771d5b9210a9b55a3eab94e08c855fdf718cd9241c796c3fc493cd3c66. All other outputs of the two runs are byte-identical.
- **Phase 1.** Every lineage × condition is adequate on both statistics, so under the stopping rule no repair candidate was fitted.
- **Phase 6.**
  - **Primary rule not met.** Attenuation of the fixed-transcript-weight bulk relative to cM only is 0.16 (−0.48, 0.90) for the panel and −0.20 for the GSE85176 programme.
  - **Observed-composition aggregate (i).** This aggregate is prespecified but descriptive. It attenuates by 2.23 (1.03, 3.29) and 1.72 (0.78, 2.61) respectively, and the GSE85176-programme value 0.21 (−0.66, 1.08) overlaps the GSE85176 interval.
  - **Interpretation.** This is reported as sufficiency in principle under donor-variable composition, not as an explanation of the non-replication.
- **Phase 9.** The panel's percentiles among 36 non-IFN Hallmark programmes are 94 (raw), 86 (disattenuated) and 100 (technical covariates removed). The acceptance requires ≥ 90 on all three, so the shared-state claim is not accepted.
- **Disattenuation.** For some programmes the binomial split-half reliability was ≤ 0 in a lineage, which left NaN disattenuated pairs. Those pairs are dropped from that programme's median, as the code's `na.rm` does.
- **F_d sample size.** F_d used 26 complete-case donors, not 38, because several lineages lack ≥ 10 cells in some donors.
- **Phase 3 coverage.** Coverage is 0.84–0.90 on 50 replicates, below the nominal 0.95. It is reported but was not a gate.
