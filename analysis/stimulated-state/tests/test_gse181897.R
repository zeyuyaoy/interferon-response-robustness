ok <- function(cond, msg) { if (!isTRUE(cond)) stop("FAIL: ", msg, call. = FALSE); cat("ok -", msg, "\n") }
AU <- "results/stimulated-state/gse181897-audit/"
rd <- function(f) utils::read.csv(paste0(AU, f), stringsAsFactors = FALSE)

tc <- utils::read.delim("analysis/inputs/gse181897_treatment_codes.tsv")
ok(setequal(tc$code, c("A", "B", "C", "G", "P", "R", "0")) && !anyDuplicated(tc$code), "treatment manifest maps every observed code exactly once")
ok(tc$treatment[tc$code == "C"] == "unstimulated control" && grepl("author code", tc$assignment_method[tc$code == "C"]), "control code is author-sourced")

A <- readRDS("cache/stimulated_state/gse181897_all_conditions.rds")
n_sel <- sum(A$obs$ct2 %in% c("cM", "NK") & A$obs$cond != "0")
ok(sum(A$meta$n_cells) == n_sel, "cell count conserved from obs to half-profiles")
key <- sub("\\|[12]$", "", colnames(A$counts))
ok(all(tapply(A$meta$n_cells, key, function(x) max(x) - min(x) <= 1)), "random halves differ by at most one cell")

ds <- rd("design_donor_condition_pool.csv")
ok(!anyDuplicated(ds[, c("exp_id", "cond")]) && all(ds$in_pool_code), "each donor-condition sample sits in one pool listed in its pool_code")
ok(all(table(ds$exp_id, ds$batch) <= 1), "no donor appears twice in a pool")

lv <- rd("levels_panel_ifnb_halves.csv")
sv <- utils::read.csv("results/stimulated-state/gse181897/sensitivity_theta.csv")
for (p in c("0", "5", "11")) {
  drop <- unique(ds$exp_id[ds$batch == p & ds$cond %in% c("C", "B")])
  kept <- setdiff(unique(lv$donor), as.integer(drop))
  ok(sv$n[sv$analysis == paste("leave out pool", p)] == length(kept), paste("leave-out pool", p, "drops whole donors whose C or B sample was in it"))
}

cv <- rd("convergence_panel_ifnb_measurement_aware.csv")
for (L in c("mono", "nk")) {
  d <- lv[lv$lineage == L, ]
  ok(abs(cv$C[cv$lineage == L] - log2(var(d$B) / var(d$S))) < 1e-12, paste("C arithmetic", L))
  ok(abs(cv$C_signal[cv$lineage == L] - log2(cov(d$B1, d$B2) / cov(d$S1, d$S2))) < 1e-12, paste("C_signal arithmetic", L))
}
set.seed(1); x <- rnorm(200); h1 <- x + rnorm(200, 0, .5); h2 <- x + rnorm(200, 0, .5)
ok(abs(cov(h1, h2) - var(x)) < .2 && var((h1 + h2) / 2) > var(x), "cross-half covariance recovers signal variance under independent noise")

pq <- rd("ifn_gamma_minus_beta.csv")
ok(all(pq$shared_control_cancels), "shared controls cancel exactly in Q under joint normalisation")
v1 <- utils::read.csv("results/stimulated-state/gse181897/paired_gamma_vs_beta.csv")
ok(abs(pq$Q[pq$gene_set == "ifng_only"] - v1$Q[v1$gene_set == "ifng_only"]) < 1e-10, "IFN-gamma minus IFN-beta Q on IFN-gamma-only genes reproduces v1 (+0.70)")

sm <- rd("simulation_measurement_scenarios.csv")
ok(all(abs(sm$C_median[sm$scenario == "S1"]) < 0.5) && all(sm$C_median[sm$scenario == "S2"] > 2), "simulation: unchanged latent variance gives C near 0; reduced latent variance gives large C")

xl <- rd("cross_cytokine_levels.csv"); pr <- rd("prediction_endpoint_vs_induction.csv")
z <- xl[xl$ligand == "B" & xl$gene_set == "panel_10" & xl$lineage == "mono", ]; n <- nrow(z)
loo_rmse <- sqrt(mean((z$S - mean(z$S))^2)) * n / (n - 1)
ok(abs(pr$rmse_endpoint[pr$ligand == "B" & pr$gene_set == "panel_10" & pr$lineage == "mono"] - loo_rmse) < 1e-10, "leave-one-donor-out endpoint error excludes the held-out donor (no leakage)")

cs <- rd("citeseq_all_pools_summary.csv"); wm <- rd("citeseq_well_mapping_check.csv")
ok(all(as.logical(cs$value[cs$statistic %in% c("well_mapping_diagonal_max", "pool0_reproduces_09")])) && all(sapply(split(wm, wm$pool), function(z) z$median_adt_umi[z$assumed] > 100 * max(z$median_adt_umi[!z$assumed]))), "every pool's ADT library is its own well (>100x off-diagonal) and pool 0 reproduces the 09 matrix")
led <- rd("verification_ledger.csv")
ok(all(led$status == "verified"), "every ledger entry reproduces the v1 output")
cat("all GSE181897 audit tests passed\n")
