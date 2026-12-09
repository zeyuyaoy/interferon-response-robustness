source("analysis/shared/utils_estimation.R"); source("analysis/shared/utils_pipeline.R")
OUT <- "results/sbs2026/stats"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) utils::read.csv(f, stringsAsFactors = FALSE)
L <- list()
add <- function(claim, reported, src, recomputed, tol, note = "", bound = FALSE) {
  ok <- if (bound) all(as.numeric(recomputed) <= as.numeric(reported) + tol + 1e-12) else all(abs(as.numeric(reported) - as.numeric(recomputed)) <= tol + 1e-12)
  st <- if (all(is.na(recomputed))) "not_recomputable" else if (ok) "match" else "mismatch"
  L[[length(L) + 1]] <<- data.frame(claim = claim, reported = paste(reported, collapse = " / "), source_file = src,
                                    recomputed = paste(signif(recomputed, 5), collapse = " / "), tolerance = paste(unique(tol), collapse = " / "), status = st, note = note)
}
C <- "results/hcd/"
dc <- rd(paste0(C, "donor_contrasts.csv"))
pick <- function(gs, tr = "prior2", ctl = "pooled_PBS") { x <- dc[dc$gene_set == gs & dc$transformation == tr & dc$control == ctl, ]; x[order(x$donor), ] }
p <- pick("panel_10"); d <- p$delta; n <- length(d)
add("HCD theta, panel, prior 2", 0.097, paste0(C, "donor_contrasts.csv"), mean(d), 5e-4)
add("HCD theta 95% t-interval", c(-0.083, 0.278), paste0(C, "donor_contrasts.csv"), ci_t(d), 5e-4)
set.seed(20261126); bt <- replicate(10000, mean(d[sample.int(n, n, TRUE)]))
add("HCD theta donor bootstrap 95% (10,000, seed 20261126)", c(-0.074, 0.235), paste0(C, "donor_contrasts.csv"), c(qtl(bt, .025), qtl(bt, .975)), 5e-4, "exact re-run of the resampling with the specified seed and donor order")
add("HCD donors positive (of 12)", 10, paste0(C, "donor_contrasts.csv"), sum(d > 0), 0)
add("HCD exact two-sided sign test p", 0.039, paste0(C, "donor_contrasts.csv"), stats::binom.test(sum(d > 0), n)$p.value, 5e-4)
S <- as.matrix(expand.grid(rep(list(c(-1, 1)), n)))
add("HCD exact two-sided sign-flip p", 0.25, paste0(C, "donor_contrasts.csv"), mean(abs(S %*% d / n) >= abs(mean(d)) - 1e-12), 5e-3, "reported 0.25 rounds 0.2534")
lo <- (sum(d) - d) / (n - 1)
add("HCD LODO theta range", c(0.066, 0.165), paste0(C, "donor_contrasts.csv"), range(lo), 5e-4)
add("HCD donor 9 contrast (prior 2)", -0.63, paste0(C, "donor_contrasts.csv"), d[p$donor == "Donor9"], 5e-3, "reported -0.63 does not match prior 2 (-0.650); check log2(CPM+1) row below")
add("HCD donor 9 contrast (log2(CPM+1))", -0.63, paste0(C, "donor_contrasts.csv"), pick("panel_10", "log2_cpm1")$delta[pick("panel_10", "log2_cpm1")$donor == "Donor9"], 5e-3)
add("HCD other 11 donors range '+0.04 to +0.44'", c(0.04, 0.44), paste0(C, "donor_contrasts.csv"), range(d[p$donor != "Donor9"]), 5e-3, "Donor3 is -0.062 and Donor2 +0.017: the others are not all >= +0.04 (report section 1)")
for (gs in c("hallmark_93", "hallmark_minus_panel_88")) {
  h <- pick(gs)$delta
  rep_v <- if (gs == "hallmark_93") c(0.169, 0.081, 0.256, 12) else c(0.168, 0.084, 0.253, 11)
  add(paste("HCD", gs, "theta, t-interval, n positive"), rep_v, paste0(C, "donor_contrasts.csv"), c(mean(h), ci_t(h), sum(h > 0)), 5e-4,
      if (gs == "hallmark_93") "brief to auditor said 11/12 for Hallmark-93; report table says 12/12, which is what the data give" else "")
}
e <- rd(paste0(C, "estimates.csv")); ep <- e[e$control == "pooled_PBS", ]
for (gs in unique(ep$gene_set)) add(paste("HCD all four transformations agree within 0.01:", gs), 0.01, paste0(C, "estimates.csv"), diff(range(ep$theta[ep$gene_set == gs])), 0, "upper bound claim", bound = TRUE)
add("HCD prior 2 vs log2(CPM+1) panel difference", 0.002, paste0(C, "estimates.csv"), abs(diff(ep$theta[ep$gene_set == "panel_10" & ep$transformation %in% c("prior2", "log2_cpm1")])), 5e-4)
g <- function(tr, col) ep[ep$gene_set == "panel_10" & ep$transformation == tr, col]
add("HCD prior 0.5 theta", 0.094, paste0(C, "estimates.csv"), g("prior0.5", "theta"), 5e-4)
add("HCD log2(CPM+1) theta and t-interval", c(0.099, -0.078, 0.276), paste0(C, "estimates.csv"), c(g("log2_cpm1", "theta"), g("log2_cpm1", "ci_lower"), g("log2_cpm1", "ci_upper")), 5e-4)
add("HCD TMM excluding IFN genes theta", 0.101, paste0(C, "estimates.csv"), g("tmm_ifn_excluded", "theta"), 5e-4)
sw <- e[e$gene_set == "panel_10" & e$transformation == "prior2" & grepl("^PBS_well", e$control), ]
m6 <- e[e$control == "mean_of_6_single_PBS_wells" & e$transformation == "prior2", ]
add("HCD single-well mean theta, t-interval, n positive, sign-flip p", c(0.173, 0.044, 0.302, 9, 0.017), paste0(C, "estimates.csv"), c(m6$theta, m6$ci_lower, m6$ci_upper, m6$n_positive, m6$signflip_p_two_sided), 5e-4)
add("HCD single-well theta range across 6", c(0.120, 0.317), paste0(C, "estimates.csv"), range(sw$theta), 5e-4)
add("HCD single-well intervals excluding 0 (of 6)", 1, paste0(C, "estimates.csv"), sum(sw$ci_lower > 0 | sw$ci_upper < 0), 0)
add("HCD single-well donors positive range", c(8, 10), paste0(C, "estimates.csv"), range(sw$n_positive), 0)
bd <- rd(paste0(C, "baseline_decomposition.csv"))
add("HCD Delta_ctrl mean and donor range", c(0.20, -0.09, 0.87), paste0(C, "baseline_decomposition.csv"), c(mean(bd$delta_ctrl), range(bd$delta_ctrl)), 5e-3, "mean 0.1947 rounds to 0.19, not 0.20 (rounding only)")
add("HCD Delta_stim mean", 0.29, paste0(C, "baseline_decomposition.csv"), mean(bd$delta_stim), 5e-3)
add("HCD B/S/R mono and NK (log2(CPM+1))", c(8.25, 10.41, 2.17, 8.05, 10.12, 2.07), paste0(C, "baseline_decomposition.csv"),
    c(mean(bd$B.mono), mean(bd$S.mono), mean(bd$R.mono), mean(bd$B.nk), mean(bd$S.nk), mean(bd$R.nk)), 5e-3, "the mono row sums 8.25 + 2.17 = 10.42 vs 10.41 by rounding")
ls_ <- rd(paste0(C, "ligand_summary.csv")); lp <- ls_[ls_$transformation == "prior2", ]
lv <- function(cy, cols) unlist(lp[lp$cytokine == cy, cols])
add("Ligand IFN-beta mean R mono/NK (prior 2)", c(2.18, 2.08), paste0(C, "ligand_summary.csv"), lv("IFN-beta", c("mean_R_mono", "mean_R_nk")), 5e-3, "section 2 quotes 2.17/2.07 (log2(CPM+1)); section 4 quotes 2.18/2.08 (prior 2): both correct for their transformation")
add("Ligand IFN-alpha1 theta, CI, diff, Holm p", c(0.075, -0.164, 0.314, -0.022, 1.00), paste0(C, "ligand_summary.csv"), lv("IFN-alpha1", c("theta", "ci_lower", "ci_upper", "diff_vs_ifnb", "diff_p_holm")), 5e-3)
add("Ligand IFN-omega theta, CI, diff, Holm p", c(0.214, 0.045, 0.382, 0.116, 0.018), paste0(C, "ligand_summary.csv"), lv("IFN-omega", c("theta", "ci_lower", "ci_upper", "diff_vs_ifnb", "diff_p_holm")), 5e-3)
add("Ligand IFN-gamma theta, CI, diff, Holm p", c(-0.249, -0.356, -0.143, -0.347, 0.015), paste0(C, "ligand_summary.csv"), lv("IFN-gamma", c("theta", "ci_lower", "ci_upper", "diff_vs_ifnb", "diff_p_holm")), 5e-3)
add("Ligand IL-15 theta, CI, diff, Holm p", c(-0.013, -0.200, 0.175, -0.110, 1.00), paste0(C, "ligand_summary.csv"), lv("IL-15", c("theta", "ci_lower", "ci_upper", "diff_vs_ifnb", "diff_p_holm")), 5e-3)
rf <- rd(paste0(C, "reference_panels.csv")); dr <- rd(paste0(C, "reference_panel_draws.csv"))
add("Matched random panels q025, median, q975, frac |theta|>=panel", c(-0.389, 0.026, 0.406, 0.586), paste0(C, "reference_panel_draws.csv"),
    c(qtl(dr$theta, .025), stats::median(dr$theta), qtl(dr$theta, .975), mean(abs(dr$theta) >= abs(mean(d)))), 5e-4)
add("Housekeeping panel theta", -0.322, paste0(C, "reference_panels.csv"), rf$theta[rf$panel == "housekeeping_10"], 5e-4)
gl <- rd(paste0(C, "gene_contributions.csv")); g2 <- gl[gl$transformation == "prior2", ]
add("Gene theta_g IFI6 and RSAD2; donors mono-greater", c(-0.61, 1, 0.93, 12), paste0(C, "gene_contributions.csv"),
    c(g2$theta_g[g2$gene == "IFI6"], g2$n_donors_positive[g2$gene == "IFI6"], g2$theta_g[g2$gene == "RSAD2"], g2$n_donors_positive[g2$gene == "RSAD2"]), 5e-3, "IFI6 NK greater in 11/12 equals 1/12 mono-greater")
add("Leave-one-gene-out range (without RSAD2, without IFI6)", c(0.004, 0.176), paste0(C, "gene_contributions.csv"), c(g2$theta_leave_gene_out[g2$gene == "RSAD2"], g2$theta_leave_gene_out[g2$gene == "IFI6"]), 5e-4)
of <- rd(paste0(C, "offsets.csv"))
add("Offsets c_mono, c_nk (CPM); control/stim mean libraries", c(0.05, 0.28, 64.5, 7.7, 12.1, 1.7), paste0(C, "offsets.csv"),
    c(of$c_prior2_cpm, of$ctrl_mean_lib[1] / 1e6, of$stim_mean_lib[1] / 1e6, of$ctrl_mean_lib[2] / 1e6, of$stim_mean_lib[2] / 1e6), c(5e-3, 5e-3, 0.05, 0.05, 0.05, 0.05), "c_mono 0.0529 rounds to 0.05")
add("Control/stim library ratio 'about 8x'", c(8, 8), paste0(C, "offsets.csv"), of$ctrl_mean_lib / of$stim_mean_lib, 0.5, "NK ratio 7.1x is not 'about 8x'; spec text says about 6-fold; report says about 8x; data give 8.4x mono and 7.1x NK")
gr <- rd(paste0(C, "groups.csv"))
add("Smallest group (cells)", 120, paste0(C, "groups.csv"), min(gr$n_cells), 0)

M <- "results/synthesis/counts/"
pi_ <- rd(paste0(M, "panel_interactions.csv")); cg <- rd(paste0(M, "comparison_by_gene.csv")); bs <- rd(paste0(M, "bootstrap.csv"))
lodo <- rd(paste0(M, "leave_one_donor_out.csv")); gi <- rd(paste0(M, "gene_interactions.csv")); dg <- rd(paste0(M, "diagnostics.csv"))
rep_G <- c(GSE96583 = 1.412, HIRISA = -4.860, HCD = 0.221, GSE226572_4h = -0.142, GSE226572_24h = 0.381)
rep_B <- list(GSE96583 = c(0.80, 1.95), HIRISA = c(-5.62, -2.51), HCD = c(0.02, 0.33))
rep_L <- list(GSE96583 = c(1.35, 1.83), HIRISA = c(-5.47, -4.56), HCD = c(0.18, 0.24), GSE226572_4h = c(-0.40, 0.01), GSE226572_24h = c(0.20, 0.51))
rep_F <- c(GSE96583 = 5, HIRISA = 10, HCD = 0, GSE226572_4h = 1, GSE226572_24h = 2)
rep_SS <- c(GSE96583 = 10, HIRISA = 10, HCD = 7, GSE226572_4h = 10, GSE226572_24h = 10)
rep_T <- list(GSE96583 = c(1.834, 1.233), HIRISA = c(-4.609, -4.454), HCD = c(0.097, 0.099), GSE226572_4h = c(-0.131, -0.141), GSE226572_24h = c(0.408, 0.399))
rep_rho <- c(GSE96583 = 0.92, HIRISA = 0.99, HCD = 0.99, GSE226572_4h = 1.00, GSE226572_24h = 0.99)
for (co in names(rep_G)) {
  x <- cg[cg$cohort == co, ]
  add(paste("Count-model Gamma = mean of 10 gamma_g:", co), rep_G[[co]], paste0(M, "comparison_by_gene.csv"), mean(x$gamma), 5e-4, sprintf("panel_interactions.csv joint = %.4f", pi_$Gamma_panel[pi_$cohort == co & pi_$spec == "joint"]))
  add(paste("theta_g mean prior 2 / log2(CPM+1):", co), rep_T[[co]], paste0(M, "comparison_by_gene.csv"), c(mean(x$theta_g.prior2), mean(x$theta_g.log2_cpm1)), 5e-4)
  add(paste("Spearman gamma_g vs theta_g prior 2:", co), rep_rho[[co]], paste0(M, "comparison_by_gene.csv"), stats::cor(x$gamma, x$theta_g.prior2, method = "spearman"), 5e-3)
  add(paste("Genes same sign gamma_g vs theta_g:", co), rep_SS[[co]], paste0(M, "comparison_by_gene.csv"), sum(sign(x$gamma) == sign(x$theta_g.prior2)), 0)
  add(paste("Panel genes FDR < 0.05:", co), rep_F[[co]], paste0(M, "gene_interactions.csv"), sum(gi$fdr_panel[gi$cohort == co & gi$spec == "joint"] < 0.05), 0)
  add(paste("Count-model LODO range:", co), rep_L[[co]], paste0(M, "leave_one_donor_out.csv"), range(lodo$Gamma_minus[lodo$cohort == co]), 5e-3)
  if (co %in% names(rep_B)) {
    b <- bs[bs$cohort == co, ]
    add(paste("Count-model bootstrap 95% (transcription only):", co), rep_B[[co]], paste0(M, "bootstrap.csv"), c(b$boot_lower, b$boot_upper), 5e-3, "individual bootstrap draws were not saved; quantiles cannot be recomputed, only transcribed")
    add(paste("Bootstrap attempted / completed / failed:", co), c(200, 200, 0), paste0(M, "bootstrap.csv"), c(b$B, b$B - b$n_failed, b$n_failed), 0, "attempted = B; completed = B - n_failed (NA Gammas); fit errors were caught to NA, so this also counts errors")
  }
}
add("Count-model Gamma via resampling (draws)", NA, paste0(M, "bootstrap.csv"), NA, NA, "boot_cm returns the 200 draws but count_model.R keeps only quantiles: draws not saved")
add("TMM within lineage moved Gamma by at most 0.07", 0.07, paste0(M, "panel_interactions.csv"),
    max(abs(sapply(names(rep_G), function(co) diff(pi_$Gamma_panel[pi_$cohort == co & pi_$spec %in% c("joint", "lineage")])))), 0, bound = TRUE)
add("Forced panel genes changed nothing", 0, paste0(M, "panel_interactions.csv"), max(abs(sapply(names(rep_G), function(co) diff(pi_$Gamma_panel[pi_$cohort == co & pi_$spec %in% c("joint", "joint_forced")])))), 1e-12)
dj <- dg[dg$spec == "joint", ]
add("Residual df GSE96583/HIRISA/HCD/GSE226572", c(14, 8, 22, 4, 4), paste0(M, "diagnostics.csv"), dj$resid_df[match(names(rep_G), dj$cohort)], 0)
add("Genes kept (min, max)", c(3407, 16249), paste0(M, "diagnostics.csv"), range(dj$genes_retained), 0)
add("Common dispersion (min, max)", c(0.018, 0.046), paste0(M, "diagnostics.csv"), range(dj$common_dispersion), 5e-4)
add("Median QL prior df (min, max)", c(2.7, 20), paste0(M, "diagnostics.csv"), range(dj$median_df_prior), c(0.05, 0.5))
st <- rd(paste0(M, "synthetic_tests.csv"))
add("Synthetic tests passed", 15, paste0(M, "synthetic_tests.csv"), sum(st$pass), 0, sprintf("%d tests in file", nrow(st)))

U <- "results/synthesis/subtypes/"
sd_ <- rd(paste0(U, "standardized.csv")); sc <- rd(paste0(U, "subtype_contrasts.csv"))
add("Raw-CPM (no TMM) HCD CD14 vs NK aggregate theta (11 donors)", -0.018, paste0(U, "standardized.csv"), sd_$theta[sd_$cohort == "HCD" & sd_$contrast == "CD14_vs_NK" & sd_$weights == "aggregate" & sd_$offset == "c1"], 5e-4,
    "standardized.csv carries no normalisation column; 'no TMM' inferred from report text and the gap to subtype_contrasts.csv (+0.101), not verifiable from the table alone")
chg <- do.call(rbind, lapply(split(sd_, list(sd_$cohort, sd_$contrast, sd_$offset), drop = TRUE), function(x) data.frame(cohort = x$cohort[1], contrast = x$contrast[1], offset = x$offset[1],
                                                                                                                       max_change = max(abs(x$theta[x$weights != "aggregate"] - x$theta[x$weights == "aggregate"])))))
add("Subtype standardisation max |change| (all cohorts, contrasts, offsets)", 0.012, paste0(U, "standardized.csv"), max(chg$max_change), 0, bound = TRUE,
    paste0("by cell: ", paste(sprintf("%s %s %s %.4f", chg$cohort, chg$contrast, chg$offset, chg$max_change), collapse = "; "), ". HIRISA Mono_vs_NK (2 donors) exceeds 0.012"))
add("Subtype standardisation max |change| CD14 vs NK only", 0.012, paste0(U, "standardized.csv"), max(chg$max_change[chg$contrast == "CD14_vs_NK"]), 0, "upper bound claim; holds for CD14_vs_NK", bound = TRUE)
hi <- sd_[sd_$cohort == "HIRISA" & sd_$contrast == "CD14_vs_NK", ]
add("HIRISA CD14 vs NK aggregate -4.50, standardised -4.50 to -4.65", c(-4.50, -4.50, -4.65), paste0(U, "standardized.csv"),
    c(hi$theta[hi$weights == "aggregate" & hi$offset == "c1"], range(hi$theta[hi$weights != "aggregate"])[2:1]), 5e-3,
    "aggregate -4.4944 rounds to -4.49; more importantly the -4.50 to -4.65 span is the c1 vs cL offset difference (about 0.15), not standardisation (<= 0.007 within an offset)")
scv <- function(co, ct, tr = "prior2", col = "theta") sc[sc$cohort == co & sc$contrast == ct & sc$transformation == tr, col]
add("Subtype table HCD prior 2 (CD14-NK, -bright, -dim, CD16-NK, Mono-NK)", c(0.101, 0.106, 0.086, -0.245, 0.066), paste0(U, "subtype_contrasts.csv"),
    sapply(c("CD14_vs_NK", "CD14_vs_NK_bright", "CD14_vs_NK_dim", "CD16_vs_NK", "Mono_vs_NK"), function(k) scv("HCD", k)), 5e-4)
add("Subtype table HCD n donors", c(11, 11, 12, 11, 11), paste0(U, "subtype_contrasts.csv"), sapply(c("CD14_vs_NK", "CD14_vs_NK_bright", "CD14_vs_NK_dim", "CD16_vs_NK", "Mono_vs_NK"), function(k) scv("HCD", k, col = "n_donors")), 0)
add("Subtype table HIRISA prior 2", c(-4.612, -4.432, -4.636, -4.997, -5.551), paste0(U, "subtype_contrasts.csv"),
    sapply(c("CD14_vs_NK", "CD14_vs_NK_bright", "CD14_vs_NK_dim", "CD16_vs_NK", "Mono_vs_NK"), function(k) scv("HIRISA", k)), 5e-4)
add("HCD CD16 vs NK log2(CPM+1) interval", c(-0.479, -0.001), paste0(U, "subtype_contrasts.csv"), c(scv("HCD", "CD16_vs_NK", "log2_cpm1", "ci_lower"), scv("HCD", "CD16_vs_NK", "log2_cpm1", "ci_upper")), 5e-4)
add("HIRISA re-read theta and t-interval", c(-4.612, -7.163, -2.061), paste0(U, "subtype_contrasts.csv"), c(scv("HIRISA", "CD14_vs_NK"), scv("HIRISA", "CD14_vs_NK", col = "ci_lower"), scv("HIRISA", "CD14_vs_NK", col = "ci_upper")), 5e-4)

k <- rd("results/primary/donor_contrasts.csv")
add("GSE96583 theta, t-interval, n positive (frozen donor table)", c(1.834, 1.163, 2.506, 8), "results/primary/donor_contrasts.csv", c(mean(k$delta), ci_t(k$delta), sum(k$delta > 0)), 5e-4)
h <- rd("results/hirisa/h2_donor_contrasts.csv"); h <- h[h$donor_set == "all_donors" & h$transformation == "edgeR logCPM, prior count 2", ]
add("HIRISA theta, t-interval, n positive (frozen donor table)", c(-4.609, -7.158, -2.060, 0), "results/hirisa/h2_donor_contrasts.csv", c(mean(h$delta), ci_t(h$delta), sum(h$delta > 0)), 5e-4)
add("HCD vs GSE96583 'about 19-fold smaller'", 19, "derived", mean(k$delta) / mean(d), 0.5)
gt <- rd("results/timecourse/g3_delta_by_time.csv"); gt <- gt[gt$setting == "primary", ]
add("GSE226572 frozen theta 4 h / 24 h", c(-0.173, 0.382), "results/timecourse/g3_delta_by_time.csv", c(mean(gt$delta[gt$time == "4h"]), mean(gt$delta[gt$time == "24h"])), 5e-4)

sv <- rd("results/synthesis/signalling/signalling_values.csv"); sv <- sv[sv$protein == "pSTAT1" & sv$cytokine %in% c("none", "IFN-beta"), ]
val <- function(lin, du, conc) sv$value[sv$lineage == lin & sv$duration == du & sv$concentration_U_per_ml == conc]
dlt <- function(lin, du, conc) val(lin, du, conc) - val(lin, du, 0)
add("Rigby 15 min pSTAT1 delta mono / CD56lo / CD56hi", c(2.71, 2.49, 3.12), "results/synthesis/signalling/signalling_values.csv",
    c(dlt("classical_monocyte", "15 min", 2500), dlt("NK_CD56lo", "15 min", 2500), dlt("NK_CD56hi", "15 min", 2500)), 5e-3)
later <- unlist(lapply(c("90 min", "24 h"), function(du) lapply(c(25, 250, 2500), function(cc) sapply(c("NK_CD56lo", "NK_CD56hi"), function(nl) dlt("classical_monocyte", du, cc) - dlt(nl, du, cc)))))
add("Rigby 90 min and 24 h mono - NK pSTAT1 delta range (CD56lo and CD56hi, all doses)", c(-0.60, -0.08), "results/synthesis/signalling/signalling_values.csv", range(later), 5e-3,
    sprintf("%d of %d comparisons negative; 24 h 25 U/mL CD56lo is +0.006 (mono >= NK), so 'smaller than NK at every dose' fails there; NK_other_cluster at 90 min reaches -0.602", sum(later < 0), length(later)))
later_o <- unlist(lapply(c(25, 250, 2500), function(cc) dlt("classical_monocyte", "90 min", cc) - dlt("NK_other_cluster", "90 min", cc)))
add("Rigby 90 min mono - NK_other_cluster delta range (not in report)", NA, "results/synthesis/signalling/signalling_values.csv", NA, NA, sprintf("informational: %s", paste(round(later_o, 3), collapse = ", ")))
add("Rigby mono pSTAT1 baseline 90 min / 24 h", c(2.7, 2.3), "results/synthesis/signalling/signalling_values.csv", c(val("classical_monocyte", "90 min", 0), val("classical_monocyte", "24 h", 0)), 0.05)
add("Rigby NK pSTAT1 baseline range 90 min / 24 h (CD56lo, CD56hi)", c(0.3, 0.9), "results/synthesis/signalling/signalling_values.csv",
    range(c(val("NK_CD56lo", "90 min", 0), val("NK_CD56hi", "90 min", 0), val("NK_CD56lo", "24 h", 0), val("NK_CD56hi", "24 h", 0))), 0.05)
add("Rigby mono 15 min pSTAT1 baseline (context)", NA, "results/synthesis/signalling/signalling_values.csv", NA, NA, sprintf("informational: %.2f, i.e. the 'mono baseline 2.3-2.7' applies only to 90 min and 24 h", val("classical_monocyte", "15 min", 0)))

txt <- c(readLines("README.md"), readLines("reports/sbs2026_extension.md"), readLines("reports/claims.tsv"))
flag <- function(claim, pattern, note) add(claim, NA, "README.md; reports/*.md; reports/claims.tsv", NA, NA, paste0(note, " [occurrences: ", sum(grepl(pattern, txt, fixed = TRUE)), "]"))
flag("Text: 'Subtype reweighting changed no contrast by more than 0.012' (README, report section 7/9, claims.tsv)", "0.012",
     "standardized.csv gives 0.022 for HIRISA Mono_vs_NK (2 donors); true for CD14_vs_NK; text should restrict scope or say 0.022")
flag("Text: Gamma symbol overloaded", "Gamma", "README uses Gamma for the GSE226572 24h-4h change (+0.555); the report uses Gamma for the count-model panel interaction")
flag("Text: control/stim library imbalance '6-fold' (specification) vs '8x' (report)", "6-fold", "data: 8.4x mono, 7.1x NK")
flag("Text: HCD Gamma bootstrap interval excludes zero", "0.02 to 0.33", "transcription matches; draws not saved; see bootstrap MC analysis for stability of the lower bound")
ce <- file.path(OUT, "c_donor_delta_vs_depth_descriptive.csv")
if (file.exists(ce)) {
  w <- rd(ce)
  L[[length(L) + 1]] <- data.frame(claim = "Text: 'Gamma is likelihood-weighted, so it gives deep libraries and high-count genes (RSAD2, IFIT1, ISG15) more weight' (report section 6)",
                                   reported = "deep libraries / high-count genes up-weighted", source_file = "results/synthesis/counts/comparison_by_gene.csv; results/sbs2026/stats/c_*.csv",
                                   recomputed = sprintf("Gamma is the equal-weight mean of 10 gamma_g; GLM-like donor precision weight shares %.3f to %.3f", min(w$mean_precision_weight_share), max(w$mean_precision_weight_share)),
                                   tolerance = NA, status = "mismatch", note = "gap is normalisation (joint vs per-lineage TMM) plus the unpaired common-stimulation design; see c_decomposition_steps.csv")
}
out <- do.call(rbind, L); out$label <- "exploratory_post_hoc"
utils::write.csv(out, file.path(OUT, "verification_ledger.csv"), row.names = FALSE)
print(table(out$status)); print(out[out$status == "mismatch", c("claim", "reported", "recomputed", "note")])
