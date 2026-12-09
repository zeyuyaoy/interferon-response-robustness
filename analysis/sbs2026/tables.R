source("analysis/shared/utils_estimation.R")
OUT <- "results/sbs2026/baseline"
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
rd <- function(f) utils::read.csv(file.path(OUT, f), stringsAsFactors = FALSE)
chk <- list()
add <- function(check, pass, value = NA) chk[[length(chk) + 1]] <<- data.frame(check = check, pass = isTRUE(pass), value = as.character(value))
summ_t <- function(x) { ci <- ci_t(x); data.frame(n = length(x), mean = mean(x), sd = stats::sd(x), ci_lower = ci[1], ci_upper = ci[2], min = min(x), max = max(x)) }

DEC <- rd("decomposition_by_donor.csv")
HIGH <- c("Donor1", "Donor3", "Donor4", "Donor10")
h <- DEC[DEC$cohort == "HCD", ]; h$group <- ifelse(h$donor %in% HIGH, "high_baseline_ISG_authors", "other_authors")
Q <- c("B_mono", "B_nk", "S_mono", "S_nk", "R_mono", "R_nk", "D_B", "D_S", "delta")
perm_p <- function(x, g) {
  obs <- mean(x[g]) - mean(x[!g]); cmb <- utils::combn(length(x), sum(g))
  pd <- apply(cmb, 2, function(i) mean(x[i]) - mean(x[-i]))
  c(diff = obs, p_exact_two_sided = mean(abs(pd) >= abs(obs) - 1e-12), n_assignments = ncol(cmb))
}
STRAT <- do.call(rbind, lapply(split(h, list(h$gene_set, h$transformation), drop = TRUE), function(x) do.call(rbind, lapply(Q, function(q) {
  g <- x$group == "high_baseline_ISG_authors"; pp <- perm_p(x[[q]], g)
  data.frame(gene_set = x$gene_set[1], transformation = x$transformation[1], quantity = q,
             mean_high = mean(x[[q]][g]), sd_high = stats::sd(x[[q]][g]), n_high = sum(g),
             mean_other = mean(x[[q]][!g]), sd_other = stats::sd(x[[q]][!g]), n_other = sum(!g),
             diff_high_minus_other = pp[["diff"]], p_exact_permutation_two_sided = pp[["p_exact_two_sided"]], n_assignments = pp[["n_assignments"]],
             grouping = "externally defined (Oesinghaus et al. Fig. S9b), exploratory")
}))))
rownames(STRAT) <- NULL
wr(h[, c("gene_set", "transformation", "donor", "group", Q)], "hcd_stratified_by_donor"); wr(STRAT, "hcd_stratified_summary")

DS <- rd("decomposition_summary.csv")
pv <- function(x, q, v) x[x$quantity == q, v]
CC <- do.call(rbind, lapply(split(DS, list(DS$cohort, DS$gene_set, DS$transformation), drop = TRUE), function(x) data.frame(
  cohort = x$cohort[1], gene_set = x$gene_set[1], transformation = x$transformation[1], n_donors = pv(x, "delta", "n_donors"),
  D_B = pv(x, "D_B", "mean"), D_B_lo = pv(x, "D_B", "ci_lower"), D_B_hi = pv(x, "D_B", "ci_upper"),
  D_S = pv(x, "D_S", "mean"), D_S_lo = pv(x, "D_S", "ci_lower"), D_S_hi = pv(x, "D_S", "ci_upper"),
  delta = pv(x, "delta", "mean"), delta_lo = pv(x, "delta", "ci_lower"), delta_hi = pv(x, "delta", "ci_upper"),
  share_of_delta_from_minus_D_B = -pv(x, "D_B", "mean") / pv(x, "delta", "mean"),
  sd_donor_D_B = pv(x, "D_B", "sd"), sd_donor_D_S = pv(x, "D_S", "sd"),
  sd_donor_B_mono = pv(x, "B_mono", "sd"), sd_donor_S_mono = pv(x, "S_mono", "sd"), sd_donor_B_nk = pv(x, "B_nk", "sd"), sd_donor_S_nk = pv(x, "S_nk", "sd"))))
rownames(CC) <- NULL
CC$abs_D_S_lt_abs_D_B <- abs(CC$D_S) < abs(CC$D_B)
pr <- rd("hirisa_preparation_levels.csv")
fr <- do.call(rbind, lapply(split(pr[pr$cond %in% c("fresh_pbmc", "cultured_pbmc"), ], list(pr$gene_set[pr$cond %in% c("fresh_pbmc", "cultured_pbmc")], pr$transformation[pr$cond %in% c("fresh_pbmc", "cultured_pbmc")], pr$cond[pr$cond %in% c("fresh_pbmc", "cultured_pbmc")]), drop = TRUE), function(x) {
  s <- summ_t(x$D); data.frame(cohort = paste0("HIRISA_", x$cond[1], "_jointTMM_B_only"), gene_set = x$gene_set[1], transformation = x$transformation[1], n_donors = s$n,
                               D_B = s$mean, D_B_lo = s$ci_lower, D_B_hi = s$ci_upper)
}))
CC2 <- merge(CC, fr, all = TRUE)
xs <- do.call(rbind, lapply(split(CC[!grepl("4h", CC$cohort), ], list(CC$gene_set[!grepl("4h", CC$cohort)], CC$transformation[!grepl("4h", CC$cohort)]), drop = TRUE), function(x)
  data.frame(gene_set = x$gene_set[1], transformation = x$transformation[1], cohorts = paste(x$cohort, collapse = ";"),
             sd_across_cohorts_D_B = stats::sd(x$D_B), sd_across_cohorts_D_S = stats::sd(x$D_S), range_D_B = diff(range(x$D_B)), range_D_S = diff(range(x$D_S)))))
CAV <- data.frame(caveat = c("algebraic identity: delta = D_S - D_B holds exactly by construction (R = S - B); a description of where the contrast sits, not a mechanism",
                             "coupling: B appears in both R and D_B, so a baseline shift moves R and delta mechanically; no B-versus-R correlation is interpreted",
                             "symmetric baseline elevation (both lineages) lowers R but leaves D_B and delta unchanged; only lineage-asymmetric elevation shifts delta",
                             "a convergent stimulated endpoint may reflect saturation or a ceiling of the inducible transcript level, not regulated equality",
                             "shared measurement error in B enters D_B and delta with opposite sign, inducing spurious negative association",
                             "cross-platform levels (10x 3', 10x Flex, Parse) are not calibrated; compare differences within cohort, not absolute levels",
                             "HIRISA PBMC preparations have no IFN-beta wells in the cache, so D_S and delta are unavailable for fresh/cultured PBMC",
                             "post hoc, exploratory; not prespecified"))
wr(CC2, "cross_cohort_decomposition"); wr(xs, "cross_cohort_dispersion"); wr(CAV, "cross_cohort_caveats")

mv <- utils::read.delim("results/synthesis/signalling/mono_vs_nk_comparison.tsv", stringsAsFactors = FALSE)
sv <- utils::read.csv("results/synthesis/signalling/signalling_values.csv", stringsAsFactors = FALSE)
P1 <- mv[mv$protein == "pSTAT1", ]
P1$D_B <- P1$mono_baseline - P1$nk_baseline; P1$D_S <- P1$mono_stim - P1$nk_stim; P1$delta <- P1$D_S - P1$D_B
add("CyTOF delta = D_S - D_B equals tabulated mono_minus_nk_delta (4 dp rounding)", max(abs(P1$delta - P1$mono_minus_nk_delta)) < 5e-4, max(abs(P1$delta - P1$mono_minus_nk_delta)))
g <- function(d, l, c, k) sv$value[sv$protein == "pSTAT1" & sv$duration == d & sv$lineage == l & sv$condition == c & sv$concentration_U_per_ml == k]
add("15 min mono pSTAT1 delta = +2.71", abs(g("15 min", "classical_monocyte", "stimulated", 2500) - g("15 min", "classical_monocyte", "unstimulated", 0) - 2.71) < 0.005,
    g("15 min", "classical_monocyte", "stimulated", 2500) - g("15 min", "classical_monocyte", "unstimulated", 0))
add("15 min CD56lo NK pSTAT1 delta = +2.49", abs(g("15 min", "NK_CD56lo", "stimulated", 2500) - g("15 min", "NK_CD56lo", "unstimulated", 0) - 2.49) < 0.005,
    g("15 min", "NK_CD56lo", "stimulated", 2500) - g("15 min", "NK_CD56lo", "unstimulated", 0))
late <- P1[P1$duration != "15 min" & P1$nk_lineage %in% c("NK_CD56lo", "NK_CD56hi"), ]
add("90 min and 24 h: mono-minus-NK pSTAT1 delta < 0 in 11 of 12 CD56lo/hi comparisons; exception 24 h 25 U/mL CD56lo +0.006", sum(late$delta < 0) == 11 && abs(late$delta[late$delta >= 0] - 0.0058) < 1e-3, paste(signif(range(late$delta), 3), collapse = " to "))
mb <- unique(P1[, c("duration", "mono_baseline")])
add("mono pSTAT1 baseline 2.3-2.7 at 90 min and 24 h", all(mb$mono_baseline[mb$duration != "15 min"] >= 2.25 & mb$mono_baseline[mb$duration != "15 min"] <= 2.75), paste(mb$duration, mb$mono_baseline, collapse = "; "))
PSUM <- do.call(rbind, lapply(split(P1, list(P1$duration, P1$nk_lineage), drop = TRUE), function(x) data.frame(
  duration = x$duration[1], nk_lineage = x$nk_lineage[1], n_doses = nrow(x), doses = paste(x$concentration_U_per_ml, collapse = ";"),
  mono_baseline = x$mono_baseline[1], nk_baseline = x$nk_baseline[1], D_B = x$D_B[1], D_S_min = min(x$D_S), D_S_max = max(x$D_S),
  delta_min = min(x$delta), delta_max = max(x$delta), mono_delta_range = paste(range(x$mono_delta), collapse = " to "), nk_delta_range = paste(range(x$nk_delta), collapse = " to "))))
rownames(PSUM) <- NULL
md <- utils::read.delim("results/synthesis/signalling/signalling_metadata.tsv", stringsAsFactors = FALSE)
UNIT <- data.frame(item = c("units", "transformation", "statistic", "replicates", "donor_link_across_time_points", "n_unique_unit_strings"),
                   value = c(unique(md$units), unique(md$transformation), unique(md$statistic), unique(md$replicate_structure),
                             "not stated; each time course is one experiment with one unnamed donor; 15 min, 90 min and 24 h may be different donors", length(unique(md$units))))
wr(P1[, c("duration", "concentration_U_per_ml", "nk_lineage", "mono_baseline", "nk_baseline", "mono_stim", "nk_stim", "mono_delta", "nk_delta", "D_B", "D_S", "delta", "source_dataset")], "cytof_pstat1_decomposition")
wr(PSUM, "cytof_pstat1_summary"); wr(UNIT, "cytof_units")

st <- utils::read.csv("results/synthesis/subtypes/standardized.csv", stringsAsFactors = FALSE)
SD <- do.call(rbind, lapply(split(st, list(st$cohort, st$contrast, st$offset), drop = TRUE), function(x) {
  a <- x$theta[x$weights == "aggregate"]; o <- x[x$weights != "aggregate", ]
  data.frame(cohort = x$cohort[1], contrast = x$contrast[1], offset = x$offset[1], n_donors = x$n_donors[1], theta_aggregate_rawlib = a,
             max_abs_change = max(abs(o$theta - a)), scheme_at_max = o$weights[which.max(abs(o$theta - a))])
}))
rownames(SD) <- NULL
sdc <- utils::read.csv("results/synthesis/subtypes/subtype_donor_contrasts.csv", stringsAsFactors = FALSE)
sub_R <- function(coh, ctr, col, lab, tr) { x <- sdc[sdc$cohort == coh & sdc$contrast == ctr & sdc$transformation == tr, ]; data.frame(cohort = coh, transformation = tr, subtype = lab, donor = x$donor, R = x[[col]]) }
SR <- do.call(rbind, lapply(c("prior2", "log2_cpm1"), function(tr) rbind(
  sub_R("HCD", "CD14_vs_NK_dim", "R_mono", "CD14_Mono", tr), sub_R("HCD", "CD16_vs_NK", "R_mono", "CD16_Mono", tr),
  sub_R("HCD", "CD14_vs_NK_bright", "R_nk", "NK_CD56hi", tr), sub_R("HCD", "CD14_vs_NK_dim", "R_nk", "NK_CD56low", tr),
  sub_R("HIRISA", "CD14_vs_NK_dim", "R_mono", "CD14_Mono", tr), sub_R("HIRISA", "CD16_vs_NK", "R_mono", "CD16_Mono", tr),
  sub_R("HIRISA", "CD14_vs_NK_bright", "R_nk", "NK_CD56bright", tr), sub_R("HIRISA", "CD14_vs_NK_dim", "R_nk", "NK_CD56dim", tr))))
SRS <- do.call(rbind, lapply(split(SR, list(SR$cohort, SR$transformation, SR$subtype), drop = TRUE), function(x) data.frame(cohort = x$cohort[1], transformation = x$transformation[1], subtype = x$subtype[1], summ_t(x$R))))
pair <- function(coh, a, b, tr) {
  x <- SR[SR$cohort == coh & SR$transformation == tr & SR$subtype == a, ]; y <- SR[SR$cohort == coh & SR$transformation == tr & SR$subtype == b, ]
  dn <- intersect(x$donor, y$donor); d <- x$R[match(dn, x$donor)] - y$R[match(dn, y$donor)]
  data.frame(cohort = coh, transformation = tr, comparison = paste(a, "minus", b), summ_t(d), n_positive = sum(d > 0))
}
SP <- do.call(rbind, lapply(c("prior2", "log2_cpm1"), function(tr) rbind(pair("HCD", "NK_CD56hi", "NK_CD56low", tr), pair("HCD", "CD14_Mono", "CD16_Mono", tr),
                                                                       pair("HIRISA", "NK_CD56bright", "NK_CD56dim", tr), pair("HIRISA", "CD14_Mono", "CD16_Mono", tr))))
rownames(SRS) <- NULL; rownames(SP) <- NULL
wr(SD, "subtype_standardisation_change"); wr(SRS, "subtype_induction_summary"); wr(SP, "subtype_induction_paired")

cc <- do.call(rbind, chk); wr(cc, "checks_tables")
print(cc); print(STRAT[STRAT$transformation == "log2_cpm1", ], digits = 3); print(CC2, digits = 3); print(xs, digits = 3)
print(PSUM, digits = 3); print(UNIT); print(SD, digits = 3); print(SRS, digits = 3); print(SP, digits = 3)
if (!all(cc$pass)) stop("checks failed", call. = FALSE)
