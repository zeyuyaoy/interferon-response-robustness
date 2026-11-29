### GSE85176 independent replication specification v4 (locked 2026-11-27T13:06Z, before download)

When this file was written, no GSE85176 expression value had been read by anyone working on this project. The gene sets below come from the GPL18649 platform table and from MSigDB Hallmark lists that are already in `analysis/inputs/`.

#### Data and provenance
- **Source.** GEO GSE85176 (Urrutia et al. 2016 Cell Rep, PMID 27568558; Milieu Intérieur TruCulture). The file is `GSE85176_RAW.tar` (raw NanoString RCC, about 2.1 MB), together with the series matrix for the sample labels.
- **Labels.** Stimulus labels come from each GSM's `stimulus` characteristic. The labels are explicit; none is inferred from expression.
- **Conditions.**
  - Null (control);
  - IFN-β (primary);
  - R848 (upstream TLR7/8 comparator);
  - IFN-γ (secondary).
- **Donors.** All donors that have all four conditions.
- **Scope.** Bulk whole blood, 22 h. There is no lineage contrast, and composition is part of the readout. Results bear on endpoint convergence in a mixed-cell context. They cannot test lineage-intrinsic convergence.

#### Normalisation (fixed)
- **Positive-control scaling.** Each sample is scaled by its positive-control geometric mean, relative to the mean over samples.
- **Housekeeping scaling.** Each sample is then scaled by the geometric mean of the four housekeeping genes the authors used (RPL19, TBP, POLR2A, HPRT1), relative to the mean over samples.
- **Expression.** log₂(normalised count + 1).
- **Sensitivity.** Housekeeping scaling only.

#### Programmes (fixed from the platform table, before data)
- **Primary.** Hallmark IFN-α genes present on the codeset (expected about 27).
- **S1.** Primary minus IRF1, CXCL10 and CXCL11, which are shared with GAS/IFN-γ.
- **S2.** Primary restricted to genes with a Hallmark IFN-α annotation that are also not in Hallmark IFN-γ (type-I-specific).
- **S3.** MX1 alone, the only gene from the ten-gene panel on the codeset.
- **Score.** The mean log₂ expression across the programme's genes.
- **Gene filter.** Genes with a median normalised count below 20 in Null are dropped from every programme. The dropped genes are reported.

#### Statistics
- **Convergence.** C = log₂(Var_d Null / Var_d stim) for IFN-β, R848 and IFN-γ.
  - Donor bootstrap 95% CI, 4,000 draws.
  - Pitman–Morgan test.
  - Mean induction.
- **Stimulus contrast.** L = log₂(Var IFN-β-R848 contrast).
  - Defined as L = log₂(Var_d S_R848 / Var_d S_IFN-β).
  - Paired donor bootstrap, 4,000 draws.
  - Identity check: L = C_IFN-β − C_R848.
- **Mean difference.** S_R848 − S_IFN-β, with a t 95% CI and TOST at ±0.5 log₂ (as in spec v3 R13). If TOST fails, no "similar" or "equivalent" wording is used.
- **Programme specificity.**
  - 2,000 random panels of the same size from non-IFN codeset genes (not in Hallmark IFN-α or IFN-γ), each matched per gene on the Null mean (caliper 0.25 log₂, widened to 0.5 if fewer than 3 candidates).
  - Reported: the fold of the observed Null and stimulated variance over the random median, and percentiles.
- **Decomposition.** Gene-wise variance term vs between-gene covariance term, for Null, IFN-β and R848, alongside the random-panel comparators.
- **Information-matched sensitivity (E2 analogue).**
  - Stimulated raw counts of each gene are thinned binomially with a common q_g = min(1, median Null count / median stimulated count).
  - Readout: log₂((z + 0.5) / (q_g · s_d)), where s_d is the sample's scaling factor. 20 seeds.
  - Ceiling: log₂(Var Null / technical noise). This cannot be computed without replicates, so it is not reported.
  - This tests only the Poisson-precision share.
- **Secondary signalling (descriptive, hypothesis-generating).**
  - In the R848 wells, Spearman correlations of the programme score with log₂ IFNA2, IFNB1, IFNG and IL12B.
  - The same correlations in the IFN-β wells.
  - BH correction across these eight tests.
  - Transcripts are not proteins; this is reported as association only.

#### Acceptance
- **Replicated.** Independent replication of stimulated-endpoint convergence under IFN-β is accepted if the primary-programme C has a lower 95% bound above 1 (a two-fold reduction).
- **Supported.** The stimulus-context difference is supported if the L lower bound is above 0 for the primary programme.
- **Concordant.** Agreement with GSE181897 is judged by sign and approximate magnitude only. The assays, cell contexts and durations differ, so no pooled estimate is formed.

#### Deviations (recorded after execution)
- **Random-panel caliper.** Very abundant genes such as B2M had fewer than 3 candidates even within 0.5 log₂. For these genes the 3 nearest non-IFN genes by Null mean were used instead. This touches the comparator only.
- **Post-hoc gene-level table.** A gene-level table was added after the primary result was seen (`gene_level_post_hoc.csv`). It flags genes with IFN-β induction ≥ 2 log₂ and is labelled post hoc. It does not replace the prespecified primary programme.
- **Dropped genes.** Four Hallmark genes were dropped as low in Null: C1S, CXCL10, CXCL11 and IL7. S1 therefore differs from primary only by IRF1.
