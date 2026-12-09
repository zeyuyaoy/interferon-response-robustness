### Spec v10: single-signal (rank-1) test of IFN-α subtype gaps in GSE191317 (locked 2026-12-08 10:21 +0800, before any gene-level gap was computed)

This analysis is exploratory. It tests a claim made by the depositors (Guo et al. 2026). They report that IFN-α subtypes and IFN-β differ qualitatively at doses matched for reporter activity. The alternative is that the subtypes differ only in the effective strength of one shared signal.

**Seen before the lock:**
- The panel-score results of spec v8: every subtype lies 0.18 to 0.62 log2 below IFN-β, and the gaps are ordered by receptor affinity.
- A panel-level check by a reviewer: per-donor gaps vary little between donors and do not depend on the untreated level.
- No gene-level gap between a subtype and IFN-β has been computed or viewed.

**Data and measurement.**
- **Data:** GSE191317, the same raw counts and sha256 as spec v8. 7 donors; mock, IFN-α1, α2, α4, α5, α8, α14 and IFN-β; 18 h.
- **Normalisation:** TMM over all 56 libraries.
- **Scale:** log2 CPM with prior count 2.
- **Rows:** counted at row level. Rows whose symbol occurs more than once are removed.

**Gene set R.** These are the genes responsive to IFN-β, chosen without reference to any subtype:
- Fit edgeR QL on the 14 mock and IFN-β libraries, with design ~ donor + treatment, after `filterByExpr`.
- Keep genes with FDR < 0.05 and log2 fold change ≥ 1.
- The test is not run if R has fewer than 30 genes.

**Gap matrix.**
- For each donor d, gene g in R and subtype L: G_d[g, L] = Y[g, d, L] − Y[g, d, β].
- The mean gap matrix Ḡ (|R| × 6) is the mean of G_d over donors.

**Single-signal model.**
- If every subtype delivers one shared signal at a subtype-specific strength, then to first order Ḡ = a sᵀ. Here a_g is the gene's local sensitivity and s_L is the subtype's signal deficit relative to IFN-β.
- The model is fitted by the leading component of the uncentred SVD of Ḡ.
- R1 = σ₁² / Σσ² is the fraction of gap variation the rank-1 fit explains.

**Primary test, calibrated against noise.**
- Donor noise lowers R1 even when the truth is rank 1. A null distribution is therefore generated under the fitted rank-1 model:
  - Compute residuals E_d = G_d − Ḡ.
  - Each null replicate draws 7 donors with replacement and forms the mean of (â ŝᵀ + E_d*).
  - Its R1* is recorded. There are 4,000 replicates, seed 20261208.
- p = P(1 − R1* ≥ 1 − R1_obs).
- The 95% interval for R1 comes from a separate donor bootstrap of Ḡ (4,000 replicates, same seed).

**Decision.**
- **"single_signal_supported":** p ≥ 0.05 and R1 ≥ 0.80.
- **"departure_from_single_signal":** p < 0.05 and R1 < 0.80.
- **"inconclusive":** anything else, including p < 0.05 with R1 ≥ 0.80. That case is a detectable but small departure, reported as such.

**Secondary, descriptive.**
1. **Order consistency.** This is a nonlinear version of the single-signal model: any monotone shared signal implies the same ordering of subtypes for every gene.
   - The statistic is Kendall's W of the subtype rankings across genes in R.
   - It is compared with the same rank-1 null.
2. **Gene-level departures.** Count the (gene, subtype) cells whose 95% t-interval for Ḡ − â ŝᵀ excludes 0. The interval is taken over the per-donor deviations G_d − â ŝᵀ, with 6 df. Compare that count with the nominal 5%. Before the lock, a synthetic rank-1 check showed that percentile-bootstrap intervals were anticonservative with 7 donors (14% of cells), so t-intervals are used instead.
3. **Subtype loadings.** Report ŝ, scaled so that the subtype with the largest |ŝ| equals −1. Also report the Spearman correlation of ŝ with the panel gaps from spec v8.
4. **Sensitivity check.** Repeat the primary test on a fixed 1 CPM offset scale. This is reported only.

**Interpretive limits, fixed before results.**
- **Rank 1 does not separate potency from efficacy.** A lower effective dose and a uniformly lower maximal response both scale gene responses proportionally to first order. A dose series is needed to tell them apart.
- **Curvature can mimic departure.** Large gaps on saturating dose–response curves produce higher-rank structure, so a departure from rank 1 is not by itself evidence of qualitative signalling differences. Order consistency guards partly against this.
- **Composition.** Bulk PBMC mixes lineage composition into every gene's sensitivity.
- **One time point.** Kinetic differences between subtypes are not addressed.
- **Small n.** With 7 donors, power against small departures is limited.
- **The lock is self-attested.**

**Outputs.** `analysis/stimulated-state/gse191317_rank1.R` writes `results/stimulated-state/gse191317/rank1_{genes,loadings,tests,decision}.csv`.

**Post-run note (2026-12-08, added after results; the rules above are unchanged).**
- **Primary decision: "inconclusive".** In 790 IFN-β-responsive genes, the rank-1 fit explained R1 = 0.835 of gap variation. The calibrated null had median 0.919 (2.5% quantile 0.833), giving p = 0.028. This is a detectable departure of small size; on the CPM + 1 scale, R1 = 0.854 and p = 0.015.
- **Secondary results:**
  - Subtype orderings were as concordant as the single-signal null predicts (Kendall W = 0.33, null median 0.43, p = 0.21).
  - 160 of 4,740 gene–subtype cells departed from the rank-1 fit (3.4%). The nominal rate is 5%, and 3.6% was seen under a synthetic rank-1 truth.
  - Subtype strengths ŝ ordered α1 > α2 ≈ α5 ≈ α4 > α8 > α14. Their Spearman correlation with the v8 panel gaps was 0.83.
- **Post hoc, not prespecified:**
  - The second component's subtype weights correlated 0.994 with ŝ, so the residual takes an affine form c_g + a_g s_L rather than curvature in s. That form explained 0.919.
  - The gene offsets c_g had median 0.11, 39% were negative, and they were unrelated to IFN-β induction (Spearman 0.08).
  - The largest offsets were in low-count pseudogenes and non-coding transcripts.
  - No coherent IFN-β-specific gene programme was identified.
