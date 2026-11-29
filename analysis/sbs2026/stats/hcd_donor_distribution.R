source("analysis/shared/utils_estimation.R"); source("analysis/shared/utils_pipeline.R")
OUT <- "results/sbs2026/stats"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
out <- function(df, name) utils::write.csv(data.frame(df, label = "exploratory_post_hoc"), file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
C <- "results/cytokine-dictionary/"
dc <- utils::read.csv(paste0(C, "donor_contrasts.csv")); lib <- utils::read.csv(paste0(C, "library_sizes.csv")); gr <- utils::read.csv(paste0(C, "groups.csv"))

hl <- function(x) { w <- outer(x, x, "+") / 2; stats::median(w[upper.tri(w, diag = TRUE)]) }
huber <- function(x, k = 1.345) { mu <- stats::median(x); s <- stats::mad(x); for (i in 1:200) { r <- (x - mu) / s; w <- pmin(1, k / pmax(abs(r), 1e-12)); mu2 <- sum(w * x) / sum(w); if (abs(mu2 - mu) < 1e-12) break; mu <- mu2 }; mu }
signflip <- function(x, stat = mean) { S <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(x)))); t <- apply(S, 1, function(s) stat(s * x)); mean(abs(t) >= abs(stat(x)) - 1e-12) }
tost_t <- function(x, D) { n <- length(x); se <- stats::sd(x) / sqrt(n); max(stats::pt((mean(x) + D) / se, n - 1, lower.tail = FALSE), stats::pt((mean(x) - D) / se, n - 1)) }
tost_w <- function(x, D) max(stats::wilcox.test(x + D, alternative = "greater", exact = TRUE)$p.value, stats::wilcox.test(x - D, alternative = "less", exact = TRUE)$p.value)
ci90 <- function(x) mean(x) + c(-1, 1) * stats::qt(0.95, length(x) - 1) * stats::sd(x) / sqrt(length(x))

summ <- function(x, set, subset) {
  n <- length(x); w <- stats::wilcox.test(x, conf.int = TRUE, exact = TRUE)
  ord <- sort(x); kq <- stats::qbinom(0.025, n, 0.5)
  data.frame(gene_set = set, donors = subset, n = n, mean = mean(x), median = stats::median(x), sd = stats::sd(x), mad = stats::mad(x),
             hodges_lehmann = hl(x), hl_wilcoxon_ci_lower = w$conf.int[1], hl_wilcoxon_ci_upper = w$conf.int[2], wilcoxon_signed_rank_p = w$p.value,
             trimmed_mean_20 = mean(x, trim = 0.2), huber_m_k1.345 = huber(x),
             median_sign_ci_lower = ord[kq], median_sign_ci_upper = ord[n + 1 - kq], median_sign_ci_coverage = 1 - 2 * stats::pbinom(kq - 1, n, 0.5),
             t_ci_lower = ci_t(x)[1], t_ci_upper = ci_t(x)[2], t_ci90_lower = ci90(x)[1], t_ci90_upper = ci90(x)[2],
             n_positive = sum(x > 0), sign_test_p_exact = stats::binom.test(sum(x > 0), sum(x != 0))$p.value,
             signflip_mean_p_exact = signflip(x), signflip_median_p_exact = signflip(x, stats::median),
             tost_t_p_margin_0.25 = tost_t(x, 0.25), tost_t_p_margin_0.5 = tost_t(x, 0.5),
             tost_wilcoxon_p_margin_0.25 = tost_w(x, 0.25), tost_wilcoxon_p_margin_0.5 = tost_w(x, 0.5),
             lodo_min = min((sum(x) - x) / (n - 1)), lodo_max = max((sum(x) - x) / (n - 1)))
}
pick <- function(gs) { x <- dc[dc$gene_set == gs & dc$transformation == "prior2" & dc$control == "pooled_PBS", ]; x[order(x$donor), ] }
S <- list(); D <- list()
for (gs in c("panel_10", "hallmark_minus_panel_88", "hallmark_93")) {
  x <- pick(gs)
  S[[length(S) + 1]] <- summ(x$delta, gs, "all_12")
  S[[length(S) + 1]] <- summ(x$delta[x$donor != "Donor9"], gs, "without_Donor9")
  n <- nrow(x); lo <- (sum(x$delta) - x$delta) / (n - 1)
  D[[length(D) + 1]] <- data.frame(gene_set = gs, donor = x$donor, R_mono = x$R_mono, R_nk = x$R_nk, delta = x$delta, theta_minus = lo, influence = lo - mean(x$delta),
                                   robust_z = (x$delta - stats::median(x$delta)) / stats::mad(x$delta),
                                   loo_t_ci_lower = sapply(seq_len(n), function(i) ci_t(x$delta[-i])[1]), loo_t_ci_upper = sapply(seq_len(n), function(i) ci_t(x$delta[-i])[2]),
                                   loo_signflip_p = sapply(seq_len(n), function(i) signflip(x$delta[-i])))
}
S <- do.call(rbind, S); D <- do.call(rbind, D)
lb <- stats::setNames(lib$lib_size, lib$profile); nc <- stats::setNames(gr$n_cells, gr$profile)
pr <- data.frame(donor = sort(unique(gr$donor)))
for (L in c("mono", "nk")) for (c in c("ctrl", "stim")) {
  pr[[paste0("lib_", L, "_", c)]] <- lb[paste(pr$donor, L, c, sep = "|")]
  pr[[paste0("cells_", L, "_", c)]] <- nc[paste(pr$donor, L, c, sep = "|")]
}
pr$lib_harmonic_mean <- 4 / rowSums(1 / pr[, grep("^lib_", names(pr))])
pr$cells_min <- apply(pr[, grep("^cells_", names(pr))], 1, min)
pr$umi_per_cell_nk_stim <- pr$lib_nk_stim / pr$cells_nk_stim
pr <- merge(pr, D[D$gene_set == "panel_10", c("donor", "delta", "influence", "robust_z")], by = "donor")
pr$spearman_delta_vs_lib_harmonic <- stats::cor(pr$delta, pr$lib_harmonic_mean, method = "spearman")
pr$spearman_delta_vs_cells_min <- stats::cor(pr$delta, pr$cells_min, method = "spearman")
out(S, "b_hcd_location_estimators"); out(D, "b_hcd_donor_deltas_influence"); out(pr, "b_hcd_donor_precision_proxies")
notes <- data.frame(item = c("sign_test", "signflip", "tost", "estimand"),
                    text = c("Exact sign test: H0 P(delta_d > 0) = 1/2, i.e. donor median 0; uses only signs, so Donor9's magnitude does not matter (10/12 positive, p = 0.039).",
                             "Exact sign-flip on the mean: H0 donor contrasts symmetric about 0; uses magnitudes, so Donor9 (-0.65) dominates (p = 0.25). The two tests ask different questions and can disagree without contradiction.",
                             "TOST margins +-0.25 and +-0.5 log2 (fold 1.19 and 1.41) are exploratory and NOT biologically validated; equivalence at a margin holds if the 90% t-interval lies inside it.",
                             "All estimators target a location of the 12 donor contrasts (log2 ratio of monocyte to NK panel induction, relative RNA abundance)."))
out(notes, "b_hcd_test_notes")
print(S[, c("gene_set", "donors", "mean", "median", "hodges_lehmann", "trimmed_mean_20", "huber_m_k1.345", "t_ci90_lower", "t_ci90_upper", "sign_test_p_exact", "signflip_mean_p_exact", "tost_t_p_margin_0.25", "tost_t_p_margin_0.5", "tost_wilcoxon_p_margin_0.25")], digits = 3)
print(D[D$donor == "Donor9", ], digits = 3)
print(pr[, c("donor", "delta", "lib_harmonic_mean", "cells_min", "robust_z")], digits = 3)
