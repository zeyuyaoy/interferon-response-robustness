source("analysis/shared/utils_estimation.R"); source("analysis/shared/utils_pipeline.R")
OUT <- "results/sbs2026/stats"
out <- function(df, name) utils::write.csv(data.frame(df, label = "exploratory_post_hoc"), file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
B <- 200; P <- c(0.025, 0.975); R <- 500; SEED <- 20261126
bs <- utils::read.csv("results/count-model/bootstrap.csv")
k7 <- 1 + (B - 1) * P[1]
lev <- stats::qbeta(c(0.025, 0.975), k7, B + 1 - k7)
an <- do.call(rbind, lapply(seq_len(nrow(bs)), function(i) {
  x <- bs[i, ]; sl <- (x$boot_median - x$boot_lower) / stats::qnorm(0.975); su <- (x$boot_upper - x$boot_median) / stats::qnorm(0.975)
  se_l <- sqrt(P[1] * (1 - P[1]) / B) / (stats::dnorm(stats::qnorm(0.975)) / sl); se_u <- sqrt(P[1] * (1 - P[1]) / B) / (stats::dnorm(stats::qnorm(0.975)) / su)
  data.frame(cohort = x$cohort, B = x$B, boot_lower = x$boot_lower, boot_upper = x$boot_upper, tail_sd_lower = sl, tail_sd_upper = su,
             mc_se_lower_asymptotic = se_l, mc_se_upper_asymptotic = se_u,
             lower_orderstat_level_lo = lev[1], lower_orderstat_level_hi = lev[2],
             lower_bound_range_orderstat_lo = x$boot_median + sl * stats::qnorm(lev[1]), lower_bound_range_orderstat_hi = x$boot_median + sl * stats::qnorm(lev[2]),
             prob_lower_bound_at_B_inf_le_0_normal = if (x$boot_lower > 0) stats::pnorm(0, x$boot_lower, se_l) else NA)
}))
out(an, "d_bootstrap_mc_analytical")

dc <- utils::read.csv("results/cytokine-dictionary/donor_contrasts.csv")
d <- dc$delta[dc$gene_set == "panel_10" & dc$transformation == "prior2" & dc$control == "pooled_PBS"]
n <- length(d)
set.seed(SEED)
big <- replicate(1e5, mean(d[sample.int(n, n, TRUE)]))
qt_rep <- t(replicate(R, { b <- replicate(B, mean(d[sample.int(n, n, TRUE)])); c(qtl(b, P[1]), qtl(b, P[2])) }))
dens <- stats::density(big)
f_at <- function(q) stats::approx(dens$x, dens$y, q)$y
proxy1 <- data.frame(proxy = "donor-mean theta (prior 2)", B = B, replicates = R, q025_Binf = qtl(big, P[1]), q975_Binf = qtl(big, P[2]),
                     q025_mean = mean(qt_rep[, 1]), q025_sd_empirical = stats::sd(qt_rep[, 1]), q025_sd_asymptotic = sqrt(P[1] * (1 - P[1]) / B) / f_at(qtl(big, P[1])),
                     q975_sd_empirical = stats::sd(qt_rep[, 2]), q975_sd_asymptotic = sqrt(P[1] * (1 - P[1]) / B) / f_at(qtl(big, P[2])),
                     q025_range_2.5_97.5 = paste(signif(qtl(qt_rep[, 1], P), 3), collapse = " to "))

pg <- utils::read.csv(file.path(OUT, "c_per_donor_gene_interactions.csv"))
genes <- unique(pg$gene); donors <- unique(pg$donor)
Um <- matrix(pg$u_mono_log2 * log(2), length(genes), dimnames = list(genes, donors)); Un <- matrix(pg$u_nk_log2 * log(2), length(genes), dimnames = list(genes, donors))
stopifnot(identical(pg$gene, rep(genes, length(donors))), identical(pg$donor, rep(donors, each = length(genes))))
mloc <- function(x) { L <- stats::median(x); for (i in 1:100) { r <- x - L; g <- sum(tanh(r / 2)); h <- sum(0.5 / cosh(r / 2)^2); L2 <- L + g / h; if (abs(L2 - L) < 1e-10) break; L <- L2 }; L }
gM <- function(idx) mean(sapply(seq_along(genes), function(g) mloc(Um[g, idx]) - mloc(Un[g, idx]))) / log(2)
set.seed(SEED + 1)
full_M <- gM(seq_len(n))
bigM <- replicate(2e4, gM(sample.int(n, n, TRUE)))
qM <- t(replicate(R, { b <- replicate(B, gM(sample.int(n, n, TRUE))); c(qtl(b, P[1]), qtl(b, P[2])) }))
densM <- stats::density(bigM)
proxy2 <- data.frame(proxy = sprintf("logistic M-estimator Gamma proxy (joint TMM, fixed factors; full-data %.3f)", full_M), B = B, replicates = R,
                     q025_Binf = qtl(bigM, P[1]), q975_Binf = qtl(bigM, P[2]), q025_mean = mean(qM[, 1]), q025_sd_empirical = stats::sd(qM[, 1]),
                     q025_sd_asymptotic = sqrt(P[1] * (1 - P[1]) / B) / stats::approx(densM$x, densM$y, qtl(bigM, P[1]))$y,
                     q975_sd_empirical = stats::sd(qM[, 2]), q975_sd_asymptotic = sqrt(P[1] * (1 - P[1]) / B) / stats::approx(densM$x, densM$y, qtl(bigM, P[2]))$y,
                     q025_range_2.5_97.5 = paste(signif(qtl(qM[, 1], P), 3), collapse = " to "))
prox <- rbind(proxy1, proxy2); prox$frac_replicates_q025_le_0 <- c(mean(qt_rep[, 1] <= 0), mean(qM[, 1] <= 0))
out(prox, "d_bootstrap_mc_proxy")

ex <- file.path(OUT, "d_hcd_count_model_boot_draws_extra.csv")
if (file.exists(ex)) {
  e <- utils::read.csv(ex); g <- e$Gamma[is.finite(e$Gamma)]; m <- length(g); o <- sort(g)
  r_lo <- stats::qbinom(c(0.025, 0.975), m, P[1]); r_hi <- stats::qbinom(c(0.025, 0.975), m, P[2])
  dE <- stats::density(g)
  out(data.frame(source = "new HCD count-model cluster bootstrap (independent seed; original 200 draws not saved)", seed = unique(e$seed), attempted = nrow(e), completed = m, failed = nrow(e) - m,
                 q025 = qtl(g, P[1]), median = stats::median(g), q975 = qtl(g, P[2]), frac_le_0 = mean(g <= 0),
                 q025_mc_se_asymptotic = sqrt(P[1] * (1 - P[1]) / m) / stats::approx(dE$x, dE$y, qtl(g, P[1]))$y,
                 q025_distribution_free_95_lo = o[max(1, r_lo[1])], q025_distribution_free_95_hi = o[r_lo[2] + 1],
                 q975_distribution_free_95_lo = o[r_hi[1]], q975_distribution_free_95_hi = o[min(m, r_hi[2] + 1)],
                 q025_first200 = qtl(g[seq_len(min(200, m))], P[1]), q025_last200 = qtl(g[max(1, m - 199):m], P[1])), "d_bootstrap_extra_summary")
}
print(an, digits = 3); print(prox, digits = 3)
