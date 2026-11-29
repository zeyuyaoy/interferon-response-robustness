### Analytical robustness and context dependence of cell-type-specific interferon-β responses

#### Research questions

Interferon-β (IFN-β) induces a shared set of interferon-stimulated genes (ISGs) across the peripheral blood mononuclear cell (PBMC) types evaluated by Rigby et al. The size of the measured response depends on the untreated expression level and the scale used to quantify induction. We asked whether classical monocytes show greater induction than natural killer (NK) cells across analytical specifications and experimental contexts, and whether IFN-β changes the spread of ISG expression across donors. [Kang et al. (2018)](https://doi.org/10.1038/nbt.4042) · [Rigby et al. (2026)](https://doi.org/10.1038/s44319-026-00750-3)

#### Study design and measurement

The core analysis used five single-cell datasets and one whole-blood NanoString dataset. We summed single-cell counts within donor, lineage and condition and treated donors as the units of replication. For each single-cell lineage, we averaged normalised $\log_2$ counts per million (CPM) over the ten ISGs *IFI44L*, *ISG15*, *IFIT3*, *XAF1*, *MX1*, *IFI6*, *IFIT1*, *TRIM22*, *MX2* and *RSAD2*. The primary induction analysis used edgeR with trimmed mean of M-values (TMM) factors fitted by lineage and prior count 2. The whole-blood analysis used a 22-gene NanoString score. [Analysis inputs](analysis/inputs/core_isgs.tsv) · [Normalisation method](https://doi.org/10.1186/gb-2010-11-3-r25) · [Dataset catalogue](reports/dataset_catalogue.md)

For donor $d$ and lineage $\ell$, $B_{d\ell}$ and $S_{d\ell}$ denote the untreated and stimulated scores. We calculated induction $R_{d\ell}$, the monocyte-minus-NK induction contrast $\delta_d$, and its mean $\theta$ across $n$ donors.

$$
\begin{aligned}
R_{d\ell} &= S_{d\ell}-B_{d\ell}, \\
\delta_d &= R_{d,\mathrm{mono}}-R_{d,\mathrm{NK}}=D_{S,d}-D_{B,d}, \\
\theta &= \frac{1}{n}\sum_{d=1}^{n}\delta_d.
\end{aligned}
$$

Here $D_{S,d}$ and $D_{B,d}$ are the stimulated and untreated monocyte-minus-NK score differences. Within each lineage, we used $C$ to compare variance before and after IFN-β and $L$ to compare the R848 and IFN-β endpoints. Let $S_\beta$ and $S_{\mathrm{R848}}$ denote the scores under IFN-β and R848, respectively.

$$
\begin{aligned}
C &= \log_2\!\left(\frac{\operatorname{Var}(B)}{\operatorname{Var}(S_\beta)}\right), \\
L &= \log_2\!\left(\frac{\operatorname{Var}(S_{\mathrm{R848}})}{\operatorname{Var}(S_\beta)}\right).
\end{aligned}
$$

Positive $C$ denotes lower variance after IFN-β. Positive $L$ denotes higher variance after R848. We report 95% donor $t$-intervals for means and paired donor bootstrap intervals for variance ratios. [Estimands and specifications](reports/research_synthesis.md)

#### Principal findings

##### The lineage contrast depended on the experimental setting

| Dataset                                                                           | Preparation                                     | IFN-β exposure  | Donors | Mean contrast (95% $t$-interval) | Positive |
|-----------------------------------------------------------------------------------|-------------------------------------------------|-----------------|-------:|---------------------------------:|---------:|
| [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583)           | Mixed PBMCs, systemic lupus erythematosus (SLE) | 100 U/mL, 6 h   |      8 |          +1.834 (1.163 to 2.506) |      8/8 |
| [GSE181897](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181897)         | Mixed PBMCs                                     | 500 IU/mL, 9 h  |     39 |          +1.537 (1.304 to 1.770) |    39/39 |
| [Human Cytokine Dictionary](https://doi.org/10.64898/2025.12.12.693897)           | Mixed PBMCs                                     | 100 ng/mL, 24 h |     12 |         +0.097 (−0.083 to 0.278) |    10/12 |
| [HIRISA, GSE306664](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE306664) | Separately enriched and cultured cells          | 100 U/mL, 21 h  |      5 |        −4.609 (−7.158 to −2.060) |      0/5 |

Contrasts are in $\log_2$ units on the relative RNA scale. In GSE181897, 39 of 64 healthy donors met the paired cell-count and untreated viability criteria. The treatment labels are author-documented and design-verified. The pool-clustered interval was 1.266 to 1.808. [Cohort estimates](reports/key_results.tsv) · [Contrast figure](results/presentation/collections/main/context_dependence.svg) · [Treatment provenance](reports/gse181897_treatment_provenance.md)

In GSE96583, a fixed 1 CPM offset reduced the mean contrast to +1.233 (0.692 to 1.773) and changed one donor's sign. All 100 subsamples of 18 cells per group retained a positive mean at both evaluated prior counts. At prior count 2, the effective offsets were 2.52 CPM in monocytes and 17.01 CPM in NK cells. The larger NK offset attenuated induction at low baseline counts. [Primary sensitivity results](results/primary-contrast/robustness-criteria/robustness_summary.csv) · [Fixed-offset results](results/primary-contrast/fixed-offset-measurement/fixed_offset_summary.csv)

Untreated lineage differences varied more across the studied settings than stimulated differences on their respective assay scales. In four paired HIRISA donors, the untreated monocyte-minus-NK contrast was 4.950 $\log_2$ units higher in separated cells than in fresh PBMCs (4.485 to 5.415, fixed 1 CPM offset). The largest increase was in the monocyte ISG panel. Preparation and Flex batch were confounded. A broader Hallmark IFN-α set gave an uncertain HIRISA mean of −0.990 (−2.354 to 0.374). In the three-donor [GSE226572 time course](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226572), the mean contrast rose from −0.173 at 4 h to +0.382 at 24 h. The change was positive in all three donors and the prespecified decrease was unsupported (two-sided exact sign-flip $p=0.25$). [Preparation comparison](results/hirisa/preparation/paired_summary.csv) · [Gene-set sensitivity](results/hallmark/estimates.csv) · [Time-course results](results/time-course/g3_summary.csv)

##### IFN-β reduced observed donor dispersion in two PBMC cohorts

In GSE181897, $C$ was 4.36 (3.49 to 5.32) in classical monocytes and 3.87 (3.08 to 4.72) in NK cells. Split-cell and redesigned measurement checks supported a reduction in monocytes. The original thinning analysis failed its acceptance rule. In NK cells, information matching approached its readout ceiling and the count model failed its stability rules. The Human Cytokine Dictionary independently showed lower observed dispersion in both lineages, with $C=5.63$ (4.18 to 7.15) in monocytes and $C=6.61$ (4.87 to 8.70) in NK cells. Measurement-aware validation was confined to GSE181897. [Measurement validation](reports/measurement_validation.md) · [Cytokine Dictionary estimates](results/stimulated-state/cross-cytokine/convergence_matrix.csv)

##### Equivalent NK means accompanied different variances after IFN-β and R848

Among 37 GSE181897 donors with all three conditions, the R848-minus-IFN-β mean NK score difference was −0.071 (−0.205 to 0.063), within the prespecified equivalence margin of $\pm 0.5$ $\log_2$ units. The observed R848 variance was 7.45-fold higher ($L=2.90$, 1.56 to 4.04). A disjoint Hallmark IFN-α gene set gave a similar result in the same donors. The locked transfer criteria were unmet in [GSE85176](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85176), which measured a 22-gene NanoString programme in whole blood from 25 donors. There, $C=0.27$ (−1.00 to 1.39) and $L=-0.10$ (−1.16 to 1.09). We used the 22 h incubation recorded in GEO. The IFN-β dose remains unverified. [PBMC stimulus comparison](results/stimulated-state/measurement/phase5_r848_vs_ifnb.csv) · [Whole-blood specification](analysis/stimulated-state/spec_gse85176.md)

#### Biological interpretation and limitations

The untreated transcriptional state contributed to the size and direction of measured lineage differences. The GSE181897 stimulus comparison also shows that two stimuli can yield equivalent group mean ISG scores and different between-donor variances. The RNA endpoints cannot distinguish heterogeneity in upstream cytokine exposure from heterogeneity in cellular sensitivity. Matched signalling and functional measurements are absent, and sample effects can contribute to both halves of a cell split.

This is an exploratory secondary analysis. GSE96583 pooled samples by condition, confounding stimulation with processing. Its smallest pseudobulk had 18 cells, the supplied mitochondrial features had zero counts, and the discrepancy between supplied and published singlet totals remains unresolved. Across cohorts, health status, preparation, exposure and assay differed together. The whole-blood transfer test also changed the measured gene programme and lacked lineage resolution. [Evidence and limitations](reports/research_synthesis.md) · [Context analyses](reports/context_dependence.md)

#### Reproducibility

Use R 4.6.2 and the [package lockfile](release/renv.lock). The [reproducibility record](reports/synthesis_reproducibility.md) gives setup and execution order, input requirements, the scope of recorded reruns and the status of the checksum manifests.

- [Claims registry](reports/claims_synthesis.tsv) and [numerical results](reports/key_results.tsv) link the claims to specifications, scripts and output tables.
- [Figure index and legends](results/presentation/README.md) link the publication figures to their source tables.
- [Stimulated-state analysis](reports/stimulated_state.md) and [SBS 2026 extension](reports/sbs2026_extension.md) document secondary analyses and negative findings.

#### Citation and licence

Cite the repository at the commit used and cite the original data and methods papers. The code is distributed under the MIT licence. Source datasets retain their original terms. [Bibliography](references/references.bib) · [Licence](LICENSE)
