### Spec v9: gated test of whether standard responsiveness rankings depend on offset and depth (locked 2026-12-08 07:21 +0800, before any ranking was computed)

This analysis is exploratory. Its purpose is to decide whether the project should continue as a methods note. A panel review (2026-12-07) classed the work as a collection of known caveats. It recommended continuing only if established cell-type prioritisation tools give monocyte-versus-NK answers that depend on choices the note addresses.

**Seen before the lock:**
- All existing project results, including the edgeR log-CPM contrast θ and the count-model interaction Γ in GSE96583 and HIRISA.
- No Augur or scDist output, and no output from depth-thinned data.

**Datasets.** Three datasets with cell-level counts for CD14 monocytes and NK cells, untreated and after type I interferon:

| Dataset | Donors | Untreated | Interferon | Note |
|---|---|---|---|---|
| GSE96583 | 8, analysis set | ctrl | IFN-β 6 h | |
| HIRISA | 5 | ctrl | stim | Lineages are in separate libraries |
| GSE181897 | Up to 64 | ctrl | IFN-β | Donors as in the existing GSE181897 analysis set; up to 100 cells per donor, lineage and condition, drawn with seed 20261208 |

Cell filters are those of the existing pipelines. The pseudobulk estimators (θ, Γ, D_S) use all retained cells. Augur and scDist use at most 200 cells per donor, lineage and condition, drawn with seed 20261208, and genes detected in at least 1% of those cells; this bounds dense-matrix memory. In GSE181897 the 100-cell subsample is used for all tools, so θ and Γ there differ from the published full-cell values. The Human Cytokine Dictionary is excluded because only pseudobulks are cached.

**Tools and estimands.** Each tool yields a directed monocyte-minus-NK contrast Δ.

| Tool | Estimand | Δ | Decisive when |
|---|---|---|---|
| **Augur** (1.0.3) | Cross-validated AUC for separating untreated from stimulated cells within each lineage. Run with default settings and seed 20261208. | Δ_A = AUC_mono − AUC_NK | \|Δ_A\| ≥ 0.05 |
| **scDist** (1.2.0) | Donor-aware distance between condition means. Fixed effect = condition, random effect = donor, cluster = lineage, default settings. | Δ_D = log2(Dist_mono / Dist_NK) | \|Δ_D\| ≥ 0.32 (a 1.25-fold ratio) |
| **edgeR θ** | Paired pseudobulk log-CPM change over the 10-gene panel. TMM within lineage. | θ | 95% donor-bootstrap interval excludes 0, and \|θ\| ≥ 0.25 |
| **Count GLM Γ** | Offset-free lineage × stimulation interaction (`fit_cm`, joint TMM). This is the reference. | Γ | 95% donor-bootstrap interval excludes 0 |

Augur and scDist use the whole transcriptome and θ and Γ use the panel, so the tools target different estimands. Disagreement between tools at default settings is reported descriptively and does not enter the gate.

**Variants.**
- **V0, default:**
  - Augur and scDist take log1p(counts per 10,000) per cell.
  - edgeR θ uses prior count 2, scaled to library size.
  - Γ uses raw counts.
- **V1, offset:**
  - Augur and scDist take log1p(counts per million) per cell, which lowers the effective pseudocount 100-fold.
  - edgeR θ uses a fixed 1 CPM offset.
  - Γ is unchanged because it has no offset.
- **V2, depth:**
  - Every cell is binomially thinned to T UMIs, where T is the 25th percentile of total UMIs per cell in the lower-depth lineage of that dataset. Cells below T are dropped.
  - All four tools are then rerun with their V0 settings.
  - Thinning uses seed 20261208.

**Flip.** A tool flips in a dataset when its V0 estimate is decisive in one direction and its V1 or V2 estimate is decisive in the opposite direction. A change from decisive to non-decisive is reported as a loss, not a flip.

**Gate.**
- **Proceed** with the methods note only if both hold:
  - Augur, scDist or edgeR θ flips in at least 2 of the 3 datasets.
  - In each of those datasets, Γ has the same sign under V0 and V2 and is decisive under V0.
- **Stop** otherwise. The documented note then reduces to recommending a count model, and the project should be closed or redirected.
- **Secondary, descriptive.** Do Γ and the stimulated lineage difference D_S (panel, prior 2) agree in sign in all three datasets? If so, the statistics reviewer's stop condition also holds.

**Interpretive limits, fixed before results.**
- HIRISA lineages were sequenced in separate libraries, so depth is confounded with pool there.
- GSE181897 cells are subsampled.
- Augur's AUC depends on the number of cells. Its default subsampling equalises this but does not remove it.
- Margins were chosen before outcomes, informed by the effect sizes already published in this repository.
- The lock is self-attested.

**Amendment (2026-12-08 09:31 +0800, before any estimate or gate output was viewed).** The first run was stopped after about two hours, with GSE181897 unfinished. No estimates had been printed or written. With 64 donors, re-estimating edgeR dispersions over all genes in every Γ bootstrap replicate was computationally infeasible.
- **New Γ interval method:**
  - Dispersions are estimated once on the full data.
  - Each donor-bootstrap replicate recomputes TMM and refits only the 10 panel genes with those fixed trended dispersions. The number of replicates is unchanged.
  - The point estimate is still `fit_cm`. The refit reproduces it within 0.01 log2.
- **Applies to:** all three datasets.
- **Consequence:** the interval ignores dispersion uncertainty, so it is slightly narrower than a full re-estimation.
- **Checkpoints:** per-dataset results are now saved to `cache/stimulated_state/gate/` and deleted after a complete run.
- **Unchanged:** estimands, variants, margins and the gate rule.

**Outputs.** `analysis/stimulated-state/gate_rankings.R` writes `results/stimulated-state/gate/{estimates,flips,decision}.csv`.

**Post-run note (2026-12-08, added after results; the rules above are unchanged).**
- **Decision: stop.** No tool reversed direction in any dataset.
- **Γ check.** The default Γ reproduced the published values. In GSE96583 it was 1.4125, with bootstrap interval 0.83 to 1.96 under the amended method and 0.80 to 1.95 under full re-estimation.
- **Secondary check.** Γ and D_S disagreed in sign in HIRISA (Γ −4.86, D_S +0.37).
- **HIRISA.** Augur became decisive under the offset and depth variants. These are recorded as gains, not flips.
