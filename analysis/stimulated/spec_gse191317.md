### Spec v8: potency-matched type I IFN subtype test in GSE191317 (locked 2026-12-07 23:05 +08, before any counts were summarised)

This analysis is exploratory. It follows the panel-2 review of spec v7 (`spec_ceiling.md`). In the HCD, every ligand is given at the same mass (100 ng/mL), so differences in potency, receptor affinity and well position are all mixed into the IFN-α1 and IFN-ω "endpoints". The ligand-to-well confounding (each ligand sits in one fixed well on every donor's plate) was found by the panel-2 single-cell reviewer.

**Data.** GEO GSE191317, "Type-I interferome in human PBMC".
- **Files:**

  | File | sha256 |
  |---|---|
  | `GSE191317_Raw_gene_counts_matrix.txt.gz` | c95af2ea0bd2338828ba1ecb946fd293ff99fd9d1afb32cc6efb8cdca0893960 |
  | `GSE191317_series_matrix.txt.gz` | b4caf61041d39f75e89996cfe284a505d4c513398f1735414c858bfb42510bc6 |

- **Design:**
  - 7 donors (D3, D10, D15, D20, D21, D35, D72) of commercial PBMC.
  - Each donor was mock-treated or given IFN-α1, α2, α4, α5, α8, α14 or IFN-β.
  - Doses were normalised by the depositors to equal ISRE reporter activity.
  - Exposure was 18 h, read out by bulk Lexogen QuantSeq 3′ sequencing.
  - Lineages are not resolved.

**Seen before the lock:** the GEO summary, the sample titles and descriptions, the column header, and the first two gene rows (TSPAN6, TNMD). No ISG counts were inspected.

**Measurement.**
- **Normalisation:** edgeR TMM over all 56 libraries.
- **Expression scale:** log2 CPM with prior count 2.
- **Score:** S (and B for mock) is the mean over the 10 panel ISGs in `analysis/inputs/core_isgs.tsv`, matched by symbol. Every panel gene must be present.
- **Sensitivity check (one only):** a fixed 1 CPM offset, log2(CPM + 1).
- **Unit of analysis:** the donor.

**Estimands and rules.** For each subtype L in {α1, α2, α4, α5, α8, α14}:
- **T1, gap to IFN-β.** g_L = mean over donors of (S_L − S_β), with a paired t-interval on 6 df.
  - *equivalent:* the 90% CI lies within ±0.25 log2.
  - *different:* the 95% CI excludes 0.
  - *inconclusive:* anything else.
- **T2, baseline dependence.** The OLS slope of S_L on B, for every ligand including β, with a 95% t-interval on 5 df.
- **T3, dispersion.** C_L = log2(Var B / Var S_L), with a donor bootstrap (4,000 draws, seed 20261207). This is descriptive only.

**Primary question.** Is the partial behaviour of IFN-α1 in the HCD (slope ≈ 0.33, endpoint 0.3–0.45 below β) an artefact of mass dosing? The decision for α1 is one of three:
- **"potency artefact":** T1(α1) is *equivalent*, and the upper 95% bound of the α1 slope in T2 is below 0.33.
- **"persists at matched potency":** T1(α1) is *different* with |g| > 0.25, or the lower 95% bound of the α1 slope is above 0.
- **"inconclusive":** anything else.

**Secondary question, across subtypes.** Does any subtype reach a level different from IFN-β at matched ISRE potency? Count the subtypes that are *different* with |g| > 0.25. If that count is 0, ligand-specific endpoints at matched potency are not supported in this dataset.

**Interpretive limits, fixed before results.**
- Doses were matched on ISRE reporter activity, and the panel ISGs are ISRE-driven. Equal panel levels are therefore partly built into the design. An unequal level, despite matched ISRE potency, would be the informative outcome.
- Bulk PBMC mixes lineage composition into B and S.
- With n = 7, slopes and C are imprecise.
- There is one time point and one dose per ligand.
- None of these results can address the HCD ligand-to-well confound directly.

**Post-run note (2026-12-07, added after results; the rules above are unchanged).** The primary rule returned "persists_at_matched_potency". That verdict came from the slope clause (α1 slope lower 95% bound 0.107 > 0), not from the gap clause: g(α1) = −0.175, 95% CI −0.29 to −0.06. The slope clause assumed that the IFN-β slope is about 0, as in the HCD. That assumption failed here: the IFN-β slope is 0.248 (0.03 to 0.47), the same as α1's 0.248. Read the α1 verdict together with that fact.

**Outputs.** `analysis/stimulated-state/gse191317_potency.R` writes `results/stimulated-state/gse191317/` containing `donor_scores.csv`, `tests.csv` and `decision.csv`.
