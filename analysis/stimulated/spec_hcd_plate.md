### Spec v11: plate-position model for HCD between-interferon gaps (locked 2026-12-08 11:45 +0800, before any non-interferon well was scored)

This analysis is exploratory. In the Human Cytokine Dictionary, every ligand sits in one fixed bc1 well, and that well is the same on every donor's plate. Ligand and position are therefore fully confounded. IFN-β is in H3, IFN-ω in C12 and IFN-α1 in C7. The six PBS wells, H7 to H12, all lie in row H. The question is whether plate position could account for the lower IFN-ω and IFN-α1 panel levels relative to IFN-β.

**Seen before the lock:**
- Panel scores of the 12 cached conditions (PBS and 11 ligands), including IFN-ω − IFN-β gaps of about −0.18 (monocytes) and −0.29 (NK).
- PBS well offsets: range 0.34 and 0.32, well F-test p = 0.61 and 0.63.
- The full plate map.
- No score from the 76 newly downloaded wells.

**Data.**
- HCD pseudobulks for CD14 monocytes and for NK cells (NK_CD56hi + NK_CD56low, summed). There are 88 conditions per cell type (87 cytokines and PBS), retrieved with CRC checks (`hcd_plate_downloads.tsv`).
- **Plate map.** Each cytokine occupies one well, the same for every cell type and all 12 donors. With six PBS wells, 93 of the 96 positions are occupied; A3, E4 and H2 are empty.
- **Families cluster by row.** Row A is mostly IL-1 family, row C is IL-17 family plus six interferons, and row D is mostly TNF superfamily.
- 12 donors. PBS wells come from the per-well PBS files.
- **Score:** per donor and well, the mean log2 CPM (prior count 2) over the 10 panel ISGs.
- **Response:** y[d, w] = score − donor d's mean over the PBS wells.
- **Unit:** the donor-mean matrix Ȳ over all occupied positions of the 8 × 12 plate.

**Position model.**
- Tukey median polish of Ȳ, giving row effects r_i and column effects c_j.
- The eight interferon wells (IFN-β, -α1, -ω, -ε, -γ, -λ1, -λ2 and -λ3) are set to missing.
- Median polish tolerates a minority of active cytokines in each row and column.
- Pos(w) = r_i + c_j.

**Estimands, for each lineage.**
- Δ_ω = Pos(C12) − Pos(H3) and Δ_α1 = Pos(C7) − Pos(H3): the positional difference between each ligand's well and IFN-β's.
- g_L = mean over donors of (S_L − S_β): the observed gap.
- The position-adjusted gap is g_L − Δ_L.
- Intervals come from a donor bootstrap: 4,000 replicates, seed 20261208, refitting median polish in each.

**Positional structure, test.**
- Statistic: the SD of Pos(w) across non-interferon wells.
- Null: 4,000 permutations of non-interferon well values across their positions, with median polish refitted each time; seed 20261208.

**Decision, separately for IFN-ω and IFN-α1 in each lineage.**
- **"position_sufficient":** the 95% interval of Δ_L excludes 0 with the sign of g_L, and the 95% interval of g_L − Δ_L includes 0.
- **"position_insufficient":** the 95% interval of g_L − Δ_L excludes 0 with the sign of g_L.
- **"inconclusive":** anything else.
- The IFN-ω result is primary, because the spec v7 conclusion rested on it. IFN-α1 is secondary, because mass dosing already confounds it.

**Interpretive limits, fixed before results.**
- **Position is confounded with cytokine identity.** The same layout is used for every donor, so row and column effects can absorb biology wherever cytokine families cluster in a row or column. Row C holds several interferons, which are excluded, but other families may cluster too.
- **Transfer to stimulated wells is not established.** Positional effects estimated from mostly unstimulated or weakly active wells may not transfer to wells at the interferon plateau, and positional noise has already been shown to depend on stimulation state.
- **Additivity is assumed.** The model assumes position effects are additive on the log scale.
- **Precision is limited.** A single plate layout and 12 donors limit it.
- **The lock is self-attested.**

**Outputs.** `analysis/stimulated-state/hcd_plate_model.R` writes `results/stimulated-state/wells/plate_{scores,effects,gaps,decision}.csv`.

**Post-run note (2026-12-08, added after results; the rules above are unchanged).**
- **Decisions.**
  - IFN-ω: "position_sufficient" in both lineages. Δ_ω = −0.38 in monocytes and −0.40 in NK; the adjusted gaps were +0.19 and +0.11, with intervals including 0.
  - IFN-α1: "position_insufficient" in monocytes (adjusted −0.57, −1.10 to −0.13) and "position_sufficient" in NK, where the adjusted interval of −1.02 to 0.01 just includes 0.
- **Positional structure.** It was not distinguishable from a random arrangement of cytokines (p = 0.14 and 0.10). The donor bootstrap captures donor sampling, not uncertainty about whether position or cytokine identity drives the estimates.
- **Post hoc.** The positive column-3 effect comes partly from IL-27 (B3) and IL-35 (G3), both STAT1-activating IL-12-family cytokines. The negative column-12 effect includes the PBS well H12 (−0.18 in monocytes), which is direct positional evidence.
- **Conclusion.** The IFN-ω − IFN-β gap is not identified.
- **Determinism.** A second run gave identical outputs.
