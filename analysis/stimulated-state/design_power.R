source("analysis/stimulated-state/utils_state.R")
OUT <- "results/stimulated-state/design"
lv <- utils::read.csv("results/stimulated-state/endpoints/levels_by_donor.csv"); lv <- lv[lv$gene_set == "panel_10" & lv$transformation == "prior2", ]
wl <- utils::read.csv("results/stimulated-state/endpoints/hcd_control_wells.csv")
prep <- utils::read.csv("results/sbs2026/baseline/hirisa_preparation_levels.csv")
SDS <- data.frame(source = c("HCD within-donor PBS well SD of D_B", "HCD between-donor SD of D_B", "GSE96583 between-donor SD of D_B", "HIRISA between-donor SD of D_B",
                             "HCD within-donor PBS well SD of monocyte level"),
                  sd = c(sqrt(mean(tapply(wl$panel_DB, wl$donor, stats::var))), stats::sd(lv$D_B[lv$context == "HCD"]), stats::sd(lv$D_B[lv$context == "GSE96583"]),
                         stats::sd(lv$D_B[lv$context == "HIRISA_separated"]), sqrt(mean(tapply(wl$panel_mono, wl$donor, stats::var)))))
wr(SDS, OUT, "variance_inputs")
G <- expand.grid(effect = c(0.25, 0.5, 1, 2, 4), sd_paired = c(0.3, 0.6, 1, 2.1), KEEP.OUT.ATTRS = FALSE)
G$n_donors_80 <- mapply(function(e, s) { n <- tryCatch(stats::power.t.test(delta = e, sd = s, power = .8, sig.level = .05, type = "paired")$n, error = function(x) NA); ceiling(n) }, G$effect, G$sd_paired)
G$power_n6 <- mapply(function(e, s) stats::power.t.test(n = 6, delta = e, sd = s, sig.level = .05, type = "paired")$power, G$effect, G$sd_paired)
G$power_n10 <- mapply(function(e, s) stats::power.t.test(n = 10, delta = e, sd = s, sig.level = .05, type = "paired")$power, G$effect, G$sd_paired)
wr(G, OUT, "paired_power")
set.seed(SEED)
hill <- function(D, B, A, K, h) B + A * D^h / (K^h + D^h)
grids <- list(three_high = c(0, 100, 1000, 10000), six_log = c(0, 1, 10, 100, 1000, 10000), eight_half_log = c(0, 0.3, 1, 3, 10, 30, 100, 1000, 10000))
ID <- do.call(rbind, lapply(names(grids), function(gn) {
  D <- grids[[gn]]
  est <- t(replicate(300, {
    y <- hill(D, 7, 3.5, 20, 1) + stats::rnorm(length(D), 0, 0.2)
    f <- tryCatch(stats::nls(y ~ B + A * D^h / (K^h + D^h), start = list(B = 7, A = 3, K = 10, h = 1), algorithm = "port",
                             lower = c(0, 0, 1e-3, 0.2), upper = c(20, 20, 1e5, 5)), error = function(e) NULL)
    if (is.null(f)) c(K = NA, h = NA) else stats::coef(f)[c("K", "h")]
  }))
  data.frame(grid = gn, n_concentrations = length(D), concentrations_U_per_ml = paste(D, collapse = ";"), fit_success = mean(!is.na(est[, 1])),
             log10K_sd = stats::sd(log10(est[, 1]), na.rm = TRUE), h_iqr = stats::IQR(est[, 2], na.rm = TRUE),
             truth = "B 7, A 3.5, K 20 U/mL, h 1, residual SD 0.2 (one donor, one lineage)")
}))
wr(ID, OUT, "dose_grid_identifiability")
print(SDS); print(G); print(ID)
