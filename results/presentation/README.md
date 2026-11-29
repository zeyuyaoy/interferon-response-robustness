### Publication figures

We generated 47 individual figures and eight collections from saved result tables. The [manifest](figure_manifest.csv) records assets, dimensions, source tables and evidential status. Each asset is available as SVG, PDF and 600 dpi PNG. The graphics use Arial.

#### Generation

Run from the repository root after generating the upstream tables and cached GSE181897 pseudobulks:

```bash
Rscript analysis/presentation/fig_publication.R
Rscript analysis/presentation/test_publication.R
```

[Figure code](../../analysis/presentation/fig_publication.R) · [Shared style](../../analysis/presentation/utils_publication.R) · [Reproducibility](../../reports/synthesis_reproducibility.md)

#### Conventions

Blue and vermilion identify classical monocytes and NK cells, respectively. Where colour denotes the sign of a contrast, blue indicates greater monocyte induction and vermilion greater NK induction. IFN-β is green, IFN-γ purple, R848 amber, untreated grey and IFN-λ light blue. In forests, points represent donors and diamonds give means with 95% donor $t$-intervals. Lines connect paired measurements. Dashed reference lines indicate zero or the identity.

#### Main collections

| Collection | Legend |
| --- | --- |
| [Context dependence](collections/main/context_dependence.svg) | **a.** Donor monocyte-minus-NK contrasts for the ten-gene panel in five cohorts. GSE226572 contributes two rows with shared donors and untreated controls. Row labels give the mean and positive donor count. **b.** Untreated ($D_B$), stimulated ($D_S$) and induction ($D_S-D_B$) differences. Assay scales lack cross-platform calibration. |
| [Stimulated-state dispersion](collections/main/stimulated_state_convergence.svg) | **a.** Untreated and IFN-β scores in 39 GSE181897 donors. **b.** Log₂ variance reduction across seven estimators. Solid bars give 95% paired donor bootstrap intervals, dotted bars the central 95% of original thinning draws, and dashed bars the depth-matching seed range. Crosses mark information ceilings and the open NK count-model point failed stability. The original thinning test failed its rule. Estimators target different variance quantities and retain sample-shared effects. |
| [IFN-β and R848](collections/main/ifnb_r848_comparison.svg) | **a.** Paired NK scores after the two stimuli in 37 GSE181897 donors under joint three-arm normalisation. The ten-gene panel and disjoint Hallmark IFN-α set use the same donors. **b.** $L=\log_2[\operatorname{Var}(S_{\mathrm{R848}})/\operatorname{Var}(S_{\mathrm{IFN}\text{-}\beta})]$ with 95% paired donor bootstrap intervals. |

#### Supplementary collections

| Collection | Legend |
| --- | --- |
| [Resting covariance](collections/supplementary/resting_covariance.svg) | **a.** Between-gene covariance contribution to ISG-score variance. Grey bars span the median to the 95th percentile of 36 coherent non-IFN Hallmark comparators. Coloured intervals are paired donor bootstrap intervals. **b.** Shapley contributions of gene-wise variance and inter-gene correlation to the observed $\log_2$ variance reduction. |
| [Whole blood and synthetic PBMCs](collections/supplementary/measurement_boundary.svg) | **a.** Whole-blood NanoString scores (GSE85176, 25 donors, 22 h in GEO). The IFN-β dose remains unverified. **b.** Observed whole-blood variance reduction and exploratory PBMC mixtures with fixed, donor-specific or permuted cell shares. Solid bars give donor bootstrap intervals and dotted bars the central 95% of 200 permutations. |
| [Contrast sensitivity](collections/supplementary/contrast_sensitivity.svg) | **a.** Cytokine Dictionary contrasts by gene set, transformation and control well. Black marks the primary specification. **b.** Alternative lineage subtype definitions under two transformations. HIRISA subtype contrasts include two eligible donors. |
| [Ligand specificity](collections/supplementary/ligand_specificity.svg) | **a.** Monocyte-minus-NK contrast by cytokine in 12 Cytokine Dictionary donors (prior count 2, 95% $t$-intervals). Colour marks cytokine family. Open points denote comparisons between two panel non-responses. **b.** Ten-gene induction by ligand and lineage. Exposures differ across cytokines. |

#### HIC 2026 poster mapping

The [poster collection](collections/poster/hic2026.svg) shows **a** the induction estimand, **b** the cohort contrasts, **c** GSE96583 under prior count 2 and the fixed 1 CPM offset, and **d** paired GSE226572 4 h and 24 h contrasts. Panels c and d use a shared sign key. The GSE96583 mean retained its sign, with one donor changing sign. The exploratory time-course contrast rose in all three donors.

#### SBS 2026 poster mapping

| Figure | Asset |
| --- | --- |
| 1 | [Lineage contrast](individual/cross-cohort/monocyte_nk_contrast.svg) |
| 2 | [Stimulated-state dispersion](collections/main/stimulated_state_convergence.svg) |
| 3 | [IFN-β and R848](collections/main/ifnb_r848_comparison.svg) |
| 4 | [Resting covariance](collections/supplementary/resting_covariance.svg) |
| 5 | [Observed whole-blood scores](individual/convergence/whole_blood_scores.svg) |
| 6 | [Signalling schematic](individual/signalling/ifn_route_schematic.svg). Solid arrows show established IFNAR and TLR7/8 steps. The dashed arrow denotes a hypothesised relay to NK cells. |
| 9 | [Lineage difference decomposition](individual/baseline/lineage_difference_decomposition.svg) |

[Poster text and talk](../../reports/sbs2026_presentation.md)

#### Additional individual figures

All collection panels are also exported individually. These additional figures cover the supporting analyses.

| Figure | Legend |
| --- | --- |
| `stimulus/ligand_gene_heatmap` | Donor-resolved $\log_2$ fold change by panel gene, ligand and lineage. |
| `baseline/hcd_baseline_groups` | Untreated and IFN-β scores in the four Cytokine Dictionary donors in the authors' elevated baseline ISG group and the other eight donors. |
| `signalling/phospho_signalling` | Published phospho-STAT responses in classical monocytes and two NK subsets by IFN-β dose and duration. The stimulated-minus-untreated arcsinh median is descriptive, with one donor per condition. |
| `measurement/count_model_triangulation` | Gene-level negative-binomial interaction against the log-CPM contrast in five settings, with count-model intervals and the identity line. |
| `baseline/cohort_donor_levels` | Untreated and IFN-β ten-gene scores ($\log_2$ CPM, prior count 2) per donor, coloured by lineage, in five cohort settings. Assay scales lack cross-platform calibration. |
| `baseline/stimulated_vs_untreated_difference` | IFN-β lineage difference D_S against the untreated difference D_B per donor and cohort. The dashed line is the identity and the grey line is the ordinary least-squares fit. |
| `convergence/cohort_variance_ratios` | $\log_2[\operatorname{Var}(S)/\operatorname{Var}(B)]$ across donors for the monocyte score, NK score and their contrast, by cohort. Diamonds show estimates with donor bootstrap intervals. Grey points show gene-wise ratios. |
| `convergence/endpoint_slope_simulation` | Simulated OLS slopes (box plots, six wells) across latent endpoint dependence β, with the observed Cytokine Dictionary slope as a solid reference line. Simulated. |
| `convergence/hcd_control_wells` | Cytokine Dictionary ten-gene scores in the PBS control wells and the IFN-β well per donor, by lineage. Donors are ordered by untreated monocyte score. |
| `convergence/gse181897_endpoint_slopes` | GSE181897 IFN-β score S against untreated score B per donor and lineage, with OLS fit and 95% band. The dashed line is the identity. Strips give the measurement-aware slope and 95% interval read from the result table. |
| `convergence/cross_cohort_convergence` | Ten-gene variance reduction C per lineage in six cohort settings, with donor bootstrap intervals. Open symbols mark settings with five or fewer donors. |
| `cross-cohort/normalisation_sensitivity` | Monocyte − NK contrast under four normalisations per cohort with 95% intervals; the primary method (TMM within lineage) is black. |
| `cross-cohort/time_course_levels` | GSE226572 ten-gene scores per donor and lineage at 0, 4, 8, 12, 24 and 36 h of IFN-β (3 donors). Descriptive. |
| `cross-cohort/time_course_trajectory` | GSE226572 donor contrasts at 0, 4, 8, 12, 24 and 36 h. Point colour denotes sign. Descriptive. |
| `stimulus/ligand_programme_induction` | Cytokine Dictionary mean induction R with 95% intervals for IFN-β, IFN-α1, IFN-ω and IFN-γ, by programme and lineage. |
| `stimulus/ifng_ifnb_paired_contrast` | Cytokine Dictionary paired IFN-γ − IFN-β contrast Q by programme. Grey points are donors; diamonds are means with 95% t intervals. |
| `stimulus/ifng_ifnb_gse181897` | Within-lineage mean induction R after IFN-β and IFN-γ by programme in GSE181897 (9 h) and the Cytokine Dictionary (24 h). Doses and times differ between cohorts. |
| `stimulus/ifng_ifnb_contrast_gse181897` | GSE181897 paired IFN-γ − IFN-β contrast Q by programme with 95% intervals. Right-hand labels give positive donors out of n. |
| `stimulus/convergence_vs_induction` | GSE181897 variance reduction C against mean induction R for each stimulus and lineage. Filled points use the ten-gene ISG panel; open points use the stimulus's cognate programme. |
| `stimulus/monocyte_ifnb_r848_scores` | Classical monocyte scores after IFN-β and R848, paired by donor. |
| `stimulus/monocyte_ifnb_r848_variance_ratio` | Classical monocyte R848-to-IFN-β $\log_2$ variance ratio. The endpoint means differ. |
| `measurement/normalisation_simulation` | Bias of the estimated contrast under four normalisations in five simulated scenarios, against three target estimands (absolute per cell, relative to transcriptome, relative to unchanged genes). Simulated. |
| `measurement/gse181897_design` | GSE181897 layout: each tile is a donor × sequencing pool well, coloured by condition. |
| `measurement/count_model_ppc` | Count-model posterior predictive check: observed against simulated half-split variance (top) and cross-half covariance (bottom) for each lineage and condition, with simulated 95% ranges. The dashed line is the identity. |
| `measurement/composition_dirichlet` | Variance reduction in measured whole blood (black) and in synthetic PBMC mixtures with fixed shares or Dirichlet shares at 0.5×, 1× and 2× the observed share SD (grey, simulated). Solid bars are donor bootstrap intervals. Dotted bars are the central 95% of draws. Exploratory. |
| `covariance/panel_vs_random_decomposition` | Gene-wise and between-gene covariance terms of score variance for the ISG panel (black) and the median of matched random panels (grey), untreated and after IFN-β, by lineage. |
| `covariance/cross_cohort_coordination` | Mean pairwise gene correlation of the ISG panel, untreated and after IFN-β, per cohort and lineage (whole blood in grey). |
| `covariance/cross_lineage_state` | Median cross-lineage correlation of untreated scores for the ISG panel (blue) and 36 non-IFN Hallmark programmes (grey), raw, disattenuated and after removing technical covariates. The prespecified criterion failed. |
| `covariance/cross_cohort_decomposition` | Shapley split of the variance reduction into gene-wise variance and inter-gene correlation, per cohort and lineage. |
