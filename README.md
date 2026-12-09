### Analytical and experimental sensitivity of type I interferon response comparisons

[![DOI](https://zenodo.org/badge/github/1448319068.svg)](https://doi.org/10.5281/zenodo.24545861)

#### Summary

We reanalysed seven public human blood transcriptomic datasets to determine how untreated expression, count offsets, gene-set composition, sample preparation, sequencing depth, stimulation duration, ligand dosing and plate layout affect comparisons of type I interferon responses.

- **Lineage-specific induction:** The classical monocyte-minus-natural killer (NK) cell induction contrast ranged from +1.83 to −4.61 $\log_2$ units across four cohorts. Within cohorts, variation in the contrast predominantly reflected untreated lineage differences. Replacing library-size-scaled prior counts with a fixed 1 CPM offset reduced one estimate from +1.83 to +1.23. Augur, scDist, edgeR and count-based modelling showed no ranking reversals under offset or depth perturbations in three datasets.
- **Inter-donor variance:** Observed interferon-stimulated gene (ISG) expression variance was lower after interferon-β (IFN-β) stimulation in two single-cell peripheral blood mononuclear cell (PBMC) cohorts and one bulk PBMC cohort. Measurement-aware validation was partial, and the PBMC variance findings did not transfer to whole blood under the prespecified criteria.
- **Ligand comparisons:** A plate-position model could account for the entire IFN-ω–IFN-β expression difference in a mass-dosed cytokine atlas, where ligand and well position were confounded. In an independent interferon-stimulated response element (ISRE) reporter-activity-matched cohort, all six IFN-α subtypes elicited lower ISG expression than IFN-β at 18 h. Across 790 genes, subtype differences were largely consistent with quantitative modulation of a shared transcriptional response; strict rank-1 structure remained inconclusive under the prespecified criterion.

The findings distinguish relative induction, stimulated expression and transcriptome-wide responsiveness as separate estimands, and identify analytical and experimental constraints on biological attribution.

#### Research questions

IFN-β induces a shared ISG programme across PBMC populations ([Kang et al., 2018](https://doi.org/10.1038/nbt.4042); [Rigby et al., 2026](https://doi.org/10.1038/s44319-026-00750-3)). Measured induction nevertheless depends on untreated expression and the measurement scale. We investigated:

1. Whether classical monocytes exhibit greater ISG induction than NK cells across analytical specifications and experimental contexts.
2. Whether IFN-β reduces inter-donor variance in ISG expression.
3. Whether analytical and experimental design choices alter lineage and interferon ligand comparisons.

#### Study design and measurement

The analysis comprised five single-cell RNA-sequencing (scRNA-seq) datasets, one whole-blood NanoString dataset and one bulk PBMC RNA-sequencing dataset. Single-cell counts were aggregated by donor, lineage and condition into pseudobulk profiles, with donors as the biological replicates.

ISG scores were calculated as the arithmetic mean of normalised $\log_2$ counts per million (CPM) across a [ten-gene panel](analysis/inputs/core_isgs.tsv): *IFI44L*, *ISG15*, *IFIT3*, *XAF1*, *MX1*, *IFI6*, *IFIT1*, *TRIM22*, *MX2* and *RSAD2*.

- **Single-cell datasets:** edgeR with [trimmed mean of M-values (TMM) normalisation](https://doi.org/10.1186/gb-2010-11-3-r25) estimated separately by lineage and a prior count of 2 for log-CPM transformation.
- **Bulk PBMCs ([GSE191317](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191317)):** The same ten-gene panel, with TMM factors estimated jointly across libraries.
- **Whole blood:** A 22-gene NanoString ISG score.

For donor $d$ and lineage $\ell$, $B_{d\ell}$ and $S_{d\ell}$ denote untreated and stimulated scores. Induction ($R$), the paired monocyte-minus-NK induction contrast ($\delta$) and its donor mean ($\theta$) are defined as

$$
\begin{aligned}
R_{d\ell} &= S_{d\ell}-B_{d\ell}, \\
\delta_d &= R_{d,\mathrm{mono}}-R_{d,\mathrm{NK}}=D_{S,d}-D_{B,d}, \\
\theta &= \frac{1}{n}\sum_{d=1}^{n}\delta_d,
\end{aligned}
$$

where $D_{S,d}$ and $D_{B,d}$ are the stimulated and untreated monocyte-minus-NK score differences, respectively. Within each cell population, the log variance ratios $C$ and $L$ compare inter-donor dispersion before and after IFN-β and between R848 and IFN-β:

$$
\begin{aligned}
C &= \log_2\frac{\mathrm{Var}(B)}{\mathrm{Var}(S_\beta)}, \\
L &= \log_2\frac{\mathrm{Var}(S_{\mathrm{R848}})}{\mathrm{Var}(S_\beta)}.
\end{aligned}
$$

Positive $C$ indicates lower variance after IFN-β; positive $L$ indicates higher variance after R848. Means use 95% donor $t$-intervals; variance ratios use paired donor bootstrap intervals unless otherwise specified.

#### Results

##### 1. Lineage-specific induction varies across experimental contexts

| Dataset                                                                           | Preparation                            | IFN-β exposure  | Donors | $\theta$ (95% $t$-interval) | Positive contrasts |
|-----------------------------------------------------------------------------------|----------------------------------------|-----------------|-------:|----------------------------:|-------------------:|
| [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583)           | Mixed PBMCs, SLE                       | 100 U/mL, 6 h   |      8 |     +1.834 (1.163 to 2.506) |                8/8 |
| [GSE181897](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181897)         | Mixed PBMCs                            | 500 IU/mL, 9 h  |     39 |     +1.537 (1.304 to 1.770) |              39/39 |
| [Human Cytokine Dictionary](https://doi.org/10.64898/2025.12.12.693897)           | Mixed PBMCs                            | 100 ng/mL, 24 h |     12 |    +0.097 (−0.083 to 0.278) |              10/12 |
| [HIRISA, GSE306664](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE306664) | Separately enriched and cultured cells | 100 U/mL, 21 h  |      5 |   −4.609 (−7.158 to −2.060) |                0/5 |

Contrasts are in $\log_2$ units on the relative RNA scale. SLE denotes systemic lupus erythematosus. In GSE181897, 39 of 64 healthy donors met paired cell-count and untreated viability criteria; the pool-clustered interval was 1.266 to 1.808. Disease status, preparation, dose, duration and assay varied concurrently, preventing attribution of between-cohort differences to individual factors. See the [contrast figure](results/figures/main/context_dependence.svg).

- **Untreated expression:** Within-cohort regression slopes of $\delta_d$ on $D_{B,d}$ were −1.00 (−1.23 to −0.78) in GSE96583 and −0.91 (−1.25 to −0.58) in the Human Cytokine Dictionary. Because $\delta_d=D_{S,d}-D_{B,d}$, slopes near −1 are consistent with limited variation in stimulated lineage differences relative to untreated differences. This decomposition is not independent evidence of biological baseline dependence ([decomposition slopes](results/stimulated/endpoints/slopes.csv)).
- **Sample preparation:** In four paired HIRISA donors, separated cells exhibited an untreated monocyte-minus-NK difference 4.950 $\log_2$ units higher than fresh PBMCs (4.485 to 5.415; fixed 1 CPM offset), predominantly reflecting higher monocyte ISG scores. Preparation and Flex batch were confounded ([paired preparation analysis](results/hirisa/preparation/paired_summary.csv)).
- **Gene-set composition:** The broader Hallmark IFN-α response gene set attenuated the HIRISA induction contrast to −0.990 (−2.354 to 0.374), leaving its direction uncertain ([gene-set sensitivity](results/synthesis/hallmark/estimates.csv)).
- **Stimulation duration:** In the three-donor [GSE226572 time course](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226572), the mean contrast increased from −0.173 at 4 h to +0.382 at 24 h. All three donors increased; the prespecified decrease was unsupported (two-sided exact sign-flip $p=0.25$; [time-course results](results/timecourse/g3_summary.csv)).

##### 2. Count offsets and sequencing depth alter response magnitudes without reversing within-method rankings

In GSE96583, a fixed 1 CPM offset reduced $\theta$ from +1.834 to +1.233 (0.692 to 1.773) and reversed one donor's contrast. All 100 subsamples of 18 cells per group retained a positive mean at both evaluated prior counts ([subsampling](results/primary/robustness_summary.csv); [fixed-offset results](results/primary/fixed_offset_summary.csv)).

The edgeR prior count of 2 corresponded to effective offsets of 2.52 CPM in monocytes and 17.01 CPM in NK cells. The larger NK offset attenuated induction at low untreated counts, increasing $\theta$. An offset-free count model yielded $\Gamma=1.41$ (bootstrap interval 0.80 to 1.95). Fixed offsets can introduce bias in the opposite direction under unequal depth. The count model avoids log-offset dependence but estimates a distinct contrast using joint normalisation and an unpaired stimulation term ([count-model results](results/synthesis/counts/summary.csv)).

We compared Augur, scDist, edgeR ($\theta$) and count-based modelling ($\Gamma$) in GSE96583, HIRISA and GSE181897 under default settings, a 100-fold lower log offset and binomial thinning to common per-cell sequencing depth ([prespecified protocol](analysis/stimulated/spec_gate.md)).

- **Rankings:** No method reversed its ranking in any dataset; the continuation criterion of reversals in at least two datasets was unmet.
- **Magnitude:** Thinning reduced GSE96583 $\Gamma$ from 1.41 (0.83 to 1.96) to 0.98 (0.30 to 1.49), and the Augur monocyte advantage from 0.18 to 0.13 AUC units.
- **Estimand dependence:** In HIRISA, $\theta=-4.6$ and $\Gamma=-4.9$ indicated greater NK induction, whereas Augur and scDist found no decisive lineage difference at default settings. Stimulated expression remained higher in monocytes ($D_S=+0.37$). The negative induction contrast reflected elevated untreated monocyte expression, not lower stimulated expression. Signs of $\Gamma$ and $D_S$ agreed in the other two datasets.

The methods quantify different response properties: panel-based induction ($\theta$, $\Gamma$), classification-based separability (Augur) and transcriptome-wide perturbation distance (scDist). Their rankings need not agree ([estimates](results/stimulated/ceiling/gate_estimates.csv); [decision](results/stimulated/ceiling/gate_decision.csv)).

##### 3. IFN-β reduces observed inter-donor ISG dispersion in PBMCs

| Cohort                    | Cell population     |        $C$ (95% CI) |
|---------------------------|---------------------|--------------------:|
| GSE181897                 | Classical monocytes | 4.36 (3.49 to 5.32) |
| GSE181897                 | NK cells            | 3.87 (3.08 to 4.72) |
| Human Cytokine Dictionary | Classical monocytes | 5.63 (4.18 to 7.15) |
| Human Cytokine Dictionary | NK cells            | 6.61 (4.87 to 8.70) |
| GSE191317                 | Bulk PBMCs          | 3.36 (2.28 to 5.97) |

Measurement-aware validation was confined to GSE181897. Split-cell and redesigned measurement checks supported reduced dispersion in monocytes, but the original thinning analysis failed its acceptance criterion. In NK cells, information matching approached the readout ceiling and the count model failed stability criteria.

The Human Cytokine Dictionary independently showed lower observed dispersion in both lineages ([cross-cytokine estimates](results/stimulated/ligands/convergence_matrix.csv)). In GSE191317 (seven donors, 18 h), six IFN-α subtypes yielded $C=2.99$–$3.71$, with overlapping intervals ([bulk variance analysis](results/stimulated/ceiling/gse191317_tests.csv)).

These results support reduced observed variance at the sampled doses and times, not necessarily reduced latent biological variance or convergence to a regulatory set point.

##### 4. Stimulated expression remains dependent on untreated expression in some contexts

In the Human Cytokine Dictionary, regression slopes of IFN-β-stimulated scores on untreated scores were −0.035 in monocytes and 0.007 in NK cells. Two observations qualify this near-zero linear association:

- In GSE191317, the IFN-β slope was 0.25 (0.03 to 0.47); IFN-α subtype slopes ranged from 0.22 to 0.30 ([donor scores](results/stimulated/ceiling/gse191317_donor_scores.csv)).
- In the Human Cytokine Dictionary, the four monocyte donors with the highest untreated scores (9.65–10.48) attained a lower mean IFN-β score than the remaining eight (10.23 versus 10.50). One donor's score fell below its untreated level ([expression levels](results/stimulated/ligands/levels.csv)).

The latter pattern is compatible with interferon refractoriness associated with elevated tonic signalling ([Sarasin-Filipowicz et al., 2008](https://doi.org/10.1073/pnas.0707882105)), but neither prior exposure nor its mechanism was measured.

##### 5. Ligand comparisons are constrained by dose units and plate-position confounding

**Mass-based dosing.** In the Human Cytokine Dictionary, 100 ng/mL corresponds to approximately 5 nM for the evaluated interferons, roughly 40-fold below the reported IFNAR2 dissociation constant of IFN-α1 ([Lavoie et al., 2011](https://doi.org/10.1016/j.cyto.2011.07.019)). IFN-α1-stimulated scores tracked untreated scores (slopes 0.36 in monocytes and 0.33 in NK cells). IFN-ω scores showed little baseline association but were lower than IFN-β scores by 0.19 (90% CI 0.13 to 0.27) and 0.31 (0.26 to 0.35) $\log_2$ units, respectively. A [prespecified shared-plateau model](analysis/stimulated/spec_ceiling.md) was rejected ([tests](results/stimulated/ceiling/ceiling_tests.csv)); equal plateaus are not implied by receptor affinity, signalling efficacy or ligand-selective USP18 desensitisation ([François-Newton et al., 2011](https://doi.org/10.1371/journal.pone.0022200)).

**Fixed well allocation.** Ligand and position were confounded across donor plates: IFN-β occupied H3, IFN-ω C12, IFN-α1 C7 and IFN-γ G6 ([well assignments](results/stimulated/ceiling/ligand_wells.csv)). All six PBS replicates occupied row H (H7–H12).

- Mean PBS well differences spanned 0.34 and 0.32 $\log_2$ units in monocytes and NK cells. Well-effect tests ($p=0.61$ and $0.63$) had a minimum detectable difference of approximately 0.65 units.
- Donor-by-well residual SDs in untreated wells (0.58 and 0.48) were approximately threefold the corresponding inter-donor SDs of stimulated scores, limiting transfer of untreated noise estimates to stimulated wells ([PBS analysis](results/stimulated/ceiling/pbs_well_summary.csv)).

A [prespecified robust row-plus-column model](analysis/stimulated/spec_hcd_plate.md) fitted to 85 non-interferon wells predicted that C12 was lower than H3 by 0.38 (95% CI 0.08 to 0.59) and 0.40 (0.08 to 0.70) $\log_2$ units in monocytes and NK cells, respectively. These differences could account for the entire observed IFN-ω deficit.

| Ligand minus IFN-β | Adjusted monocyte contrast (95% CI) | Adjusted NK contrast (95% CI) |
|--------------------|------------------------------------:|------------------------------:|
| IFN-ω              |               +0.19 (−0.13 to 0.44) |         +0.11 (−0.23 to 0.42) |
| IFN-α1             |              −0.57 (−1.10 to −0.13) |         −0.50 (−1.02 to 0.01) |

The positional structure was not distinguishable from random cytokine arrangements (permutation $p=0.14$ and $0.10$). IL-27 and IL-35 contributed to the column-3 effect, and cytokine families clustered by row, so fitted positional terms may also reflect cytokine biology ([plate-model estimates](results/stimulated/ceiling/plate_gaps.csv)).

The IFN-ω–IFN-β difference cannot be attributed uniquely to ligand identity or plate position. The monocyte IFN-α1 deficit exceeded the predicted positional effect and remains compatible with unequal effective stimulation under mass-based dosing.

##### 6. Reporter-activity-matched interferon responses predominantly differ in magnitude

In [GSE191317](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191317), seven donors' PBMCs were stimulated for 18 h with six IFN-α subtypes and IFN-β at doses matched for interferon-stimulated response element (ISRE) reporter activity.

All IFN-α subtypes yielded lower ISG scores than IFN-β, with paired differences from −0.18 (−0.29 to −0.06) for IFN-α1 to −0.62 (−0.75 to −0.50) for IFN-α14. Differences varied little across donors (IFN-α8 SD ≈ 0.05) and were not detectably associated with untreated scores. The lowest-affinity subtype, IFN-α1, was closest to IFN-β; this ordering is compatible with reporter-cell potency calibration failing to transfer fully to primary PBMCs ([paired response analysis](results/stimulated/ceiling/gse191317_tests.csv)).

The original investigators reported broader IFN-β responses in these data ([Guo et al., 2026](https://doi.org/10.1128/jvi.01089-26)) and in intestinal CD4 T cells under matched signalling ([Guo et al., 2020](https://doi.org/10.1371/journal.ppat.1008986)). Our analysis adds paired donor-level effect sizes and a test of quantitative versus gene-specific subtype differences.

Under a single-signal model, the gene-by-subtype matrix of expression differences relative to IFN-β is rank 1. We evaluated this prediction across 790 IFN-β-induced genes ([prespecified rank-1 test](analysis/stimulated/spec_gse191317_rank1.md)).

- Rank 1 explained 83.5% of variation, below the 91.9% expected under the donor-noise-calibrated null ($p=0.028$). The prespecified decision was inconclusive: the deviation was detectable but small.
- Subtype orderings were consistent across genes with model expectations. Gene-level departures (3.4% of gene-by-subtype comparisons) did not exceed the expected false-positive rate.
- Post hoc residual analysis identified predominantly low-count pseudogenes and non-coding transcripts rather than a coherent IFN-β-specific programme ([rank-1 results](results/stimulated/ceiling/gse191317_rank1_tests.csv)).

The dominant transcriptional structure was compatible with a shared response of subtype-specific magnitude: IFN-α1 > IFN-α2 ≈ IFN-α4 ≈ IFN-α5 > IFN-α8 > IFN-α14. The analysis neither establishes strict rank-1 structure nor excludes qualitative differences at other times or in individual lineages. Bulk PBMC measurements at 18 h cannot distinguish potency from maximal efficacy ([analysis specification](analysis/stimulated/spec_gse191317.md)).

##### 7. Comparable mean NK responses to IFN-β and R848 have different observed variances

Among 37 GSE181897 donors with all three conditions, the mean R848-minus-IFN-β NK score difference was −0.071 $\log_2$ units (−0.205 to 0.063), within the prespecified equivalence margin of ±0.5 (approximately 3.5 times the inter-donor SD of the IFN-β score). R848 variance was 7.45-fold higher ($L=2.90$, 1.56 to 4.04). A disjoint Hallmark IFN-α gene set reproduced the result in the same donors ([paired stimulus analysis](results/stimulated/measurement/phase5_r848_vs_ifnb.csv)).

R848 can induce NK cell interferon responses through cytokine production by plasmacytoid dendritic cells and monocytes. Variation in upstream cytokine production could contribute to the observed dispersion, but its contribution was not measured.

The prespecified transfer criteria were unmet in [GSE85176](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85176), a whole-blood NanoString cohort of 25 donors: $C=0.27$ (−1.00 to 1.39) and $L=-0.10$ (−1.16 to 1.09). The analysis used the GEO-reported 22 h incubation; the IFN-β dose remains unverified ([transfer specification](analysis/stimulated/spec_gse85176.md)).

#### Relation to prior work

- **Untreated immune state:** Baseline immune profiles predict subsequent responses ([Tsang et al., 2014](https://doi.org/10.1016/j.cell.2014.03.031); [Kotliarov et al., 2020](https://doi.org/10.1038/s41591-020-0769-8)). Tonic interferon signalling is associated with coordinated resting ISG variation ([Mostafavi et al., 2016](https://doi.org/10.1016/j.cell.2015.12.032)).
- **Interferon biology:** Type I interferons differ in receptor affinity and transcriptional output ([Thomas et al., 2011](https://doi.org/10.1016/j.cell.2011.06.048)). Robust ISGs can saturate at low interferon exposure ([Levin et al., 2014](https://doi.org/10.1126/scisignal.2004998)); USP18 preferentially desensitises IFN-α responses relative to IFN-β ([François-Newton et al., 2011](https://doi.org/10.1371/journal.pone.0022200)).
- **Statistical measurement:** Regressing change on baseline introduces mathematical coupling; analysis of covariance provides an alternative for baseline-adjusted treatment effects ([Vickers & Altman, 2001](https://doi.org/10.1136/bmj.323.7321.1123)). Augur ([Skinnider et al., 2021](https://doi.org/10.1038/s41587-020-0605-1)), scDist ([Nicol et al., 2024](https://doi.org/10.1038/s41467-024-51649-3)) and replicate-aware pseudobulk analysis ([Squair et al., 2021](https://doi.org/10.1038/s41467-021-25960-2)) address complementary aspects of single-cell perturbation analysis. Our sensitivity analysis is not a comprehensive benchmark.
- **Experimental design:** Fixed treatment allocation confounds treatment with systematic technical variation ([Leek et al., 2010](https://doi.org/10.1038/nrg2825)).

The contribution is empirical, not methodological: we quantify how established biological, measurement and design factors affect specific lineage and ligand comparisons and inter-donor dispersion in public data. No new computational method is proposed.

#### Limitations

This exploratory secondary analysis has no new experimental, signalling or functional measurements.

- **Biological interpretation:** RNA endpoints cannot distinguish upstream cytokine exposure from cell-intrinsic sensitivity. No dataset combines multiple type I interferons, doses and time points within the same donors; potency, efficacy and temporal dynamics cannot be jointly resolved.
- **Measurement:** Split-cell partitions retain shared sample effects. Ambient RNA was not explicitly corrected in any single-cell cohort. Measurement-aware variance validation was confined to GSE181897.
- **GSE96583:** Condition-specific pooling confounds stimulation with processing. The smallest pseudobulk contained 18 cells; supplied mitochondrial features contained zero counts; supplied and published singlet totals remain unreconciled.
- **Cross-cohort inference:** Health status, preparation, exposure and assay differed concurrently. Whole-blood transfer additionally changed the gene programme and lacked lineage resolution.

Mechanistic validation requires donor-matched, balanced experimental designs with multiple ligand concentrations, time points and orthogonal signalling measurements.

#### Reproducibility

The workflow uses R 4.6.2 and the [package lockfile](release/renv.lock). The [runner](release/reproduce.sh) defines execution order; the [run comparison](release/reproduction_comparison.csv), generated by [compare_runs.R](release/compare_runs.R), documents reproduction checks.

The runner includes [ceiling_test.R](analysis/stimulated/ceiling_test.R), [hcd_well_positions.R](analysis/stimulated/hcd_well_positions.R) and [gse191317_potency.R](analysis/stimulated/gse191317_potency.R). The GSE191317 script downloads its input and verifies its SHA-256 checksum. The [figure index and legends](results/figures/README.md) link publication figures to source tables.

#### Citation and licence

Cite the repository at the commit used, together with the original data and methods papers ([BibTeX bibliography](references/references.bib)). Code is distributed under the [MIT licence](LICENSE); source datasets retain their original terms.
