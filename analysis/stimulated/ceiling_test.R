OUT <- "results/stimulated/ceiling"
SEED <- 20261207L
NB <- 4000
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)

h <- utils::read.csv("results/stimulated/ligands/levels.csv")
h <- h[h$gene_set == "panel_10", c("ligand", "lineage", "donor", "B", "S")]
h$cohort <- "HCD"
g <- utils::read.csv("results/stimulated/gse181897/levels_by_donor.csv")
g <- g[g$gene_set == "panel_10", ]
g <- rbind(data.frame(ligand = g$ligand, lineage = "mono", donor = as.character(g$donor), B = g$B_mono, S = g$S_mono),
           data.frame(ligand = g$ligand, lineage = "nk", donor = as.character(g$donor), B = g$B_nk, S = g$S_nk))
g$cohort <- "GSE181897"
d <- rbind(h, g)

stats_once <- function(ref, par) {
  K <- mean(ref$S)
  cf <- stats::coef(stats::lm(S ~ B, par))
  b <- unname(cf[2]); a <- unname(cf[1])
  xs <- if (b < 0.95) a / (1 - b) else NA_real_
  bp <- 1 - mean(par$S - par$B) / mean(K - par$B)
  c(K = K, a = a, b = b, x_star = xs, d1 = xs - K, b_pred = bp, d2 = b - bp)
}

ci <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
rule <- function(est, bs, m) {
  if (ci(bs, .025) > 0 || ci(bs, .975) < 0) return("contradicted")
  if (ci(bs, .05) > -m && ci(bs, .95) < m) return("supported")
  "consistent"
}

cells <- rbind(data.frame(cohort = "HCD", partial = c("IFN-alpha1", "IFN-gamma")), data.frame(cohort = "GSE181897", partial = "IFN-gamma"))
res <- list()
for (i in seq_len(nrow(cells))) for (L in c("mono", "nk")) {
  co <- cells$cohort[i]; pl <- cells$partial[i]
  ref <- d[d$cohort == co & d$lineage == L & d$ligand == "IFN-beta", ]
  par <- d[d$cohort == co & d$lineage == L & d$ligand == pl, ]
  don <- intersect(ref$donor, par$donor)
  ref <- ref[match(don, ref$donor), ]; par <- par[match(don, par$donor), ]
  est <- stats_once(ref, par)
  set.seed(SEED)
  bs <- t(replicate(NB, { k <- sample.int(length(don), length(don), TRUE); stats_once(ref[k, ], par[k, ]) }))
  und <- mean(is.na(bs[, "d1"]))
  p1 <- if (und > 0.10) "not_estimable" else rule(est["d1"], bs[, "d1"], 0.5)
  res[[length(res) + 1]] <- data.frame(cohort = co, lineage = L, partial = pl, n = length(don), K_hat = est["K"], slope = est["b"],
    slope_lo = ci(bs[, "b"], .025), slope_hi = ci(bs[, "b"], .975), x_star = est["x_star"], d1 = est["d1"],
    d1_lo95 = ci(bs[, "d1"], .025), d1_hi95 = ci(bs[, "d1"], .975), d1_lo90 = ci(bs[, "d1"], .05), d1_hi90 = ci(bs[, "d1"], .95),
    d1_undefined = und, P1 = p1, b_pred = est["b_pred"], d2 = est["d2"], d2_lo95 = ci(bs[, "d2"], .025), d2_hi95 = ci(bs[, "d2"], .975),
    d2_lo90 = ci(bs[, "d2"], .05), d2_hi90 = ci(bs[, "d2"], .95), P2 = rule(est["d2"], bs[, "d2"], 0.15),
    n_B_above_K = sum(par$B > est["K"] + 0.25), row.names = NULL)
}
tests <- do.call(rbind, res)

p3 <- list()
for (L in c("mono", "nk")) {
  ref <- d[d$cohort == "HCD" & d$lineage == L & d$ligand == "IFN-beta", ]
  om <- d[d$cohort == "HCD" & d$lineage == L & d$ligand == "IFN-omega", ]
  om <- om[match(ref$donor, om$donor), ]
  f <- function(k) c(diff = mean(om$S[k] - ref$S[k]), slope = unname(stats::coef(stats::lm(om$S[k] ~ om$B[k]))[2]))
  est <- f(seq_len(nrow(ref)))
  set.seed(SEED)
  bs <- t(replicate(NB, f(sample.int(nrow(ref), nrow(ref), TRUE))))
  ok <- ci(bs[, "diff"], .05) > -0.25 && ci(bs[, "diff"], .95) < 0.25 && ci(bs[, "slope"], .025) < 0 && ci(bs[, "slope"], .975) > 0
  p3[[L]] <- data.frame(lineage = L, n = nrow(ref), mean_diff_omega_minus_beta = est["diff"], diff_lo90 = ci(bs[, "diff"], .05), diff_hi90 = ci(bs[, "diff"], .95),
    slope_omega_on_B = est["slope"], slope_lo = ci(bs[, "slope"], .025), slope_hi = ci(bs[, "slope"], .975),
    n_B_above_K = sum(ref$B > mean(ref$S) + 0.25), P3 = if (ok) "supported" else "contradicted", row.names = NULL)
}
p3 <- do.call(rbind, p3)

ty <- tests$partial != "IFN-gamma"
p1_bad <- tests$P1 == "contradicted"
p2_ok <- mean(tests$P2 %in% c("supported", "consistent"))
contra <- mean(p1_bad | tests$P2 == "contradicted")
overall <- if (!any(p1_bad) && p2_ok >= 0.75) "explained_by_shared_plateau" else if (contra >= 0.5) "exceeds_plateau_prediction" else "inconclusive"
gamma_only <- any(p1_bad | tests$P2 == "contradicted") && !any((p1_bad | tests$P2 == "contradicted")[ty])
decision <- data.frame(overall = overall, P2_supported_or_consistent = p2_ok, share_cells_contradicted = contra,
  contradictions_confined_to_ifng = gamma_only, P3_mono = p3$P3[1], P3_nk = p3$P3[2])

wr(tests, "ceiling_tests"); wr(p3, "plateau_agreement"); wr(decision, "decision")
print(tests[, c("cohort", "lineage", "partial", "n", "K_hat", "slope", "x_star", "d1", "d1_lo95", "d1_hi95", "P1", "b_pred", "d2", "d2_lo95", "d2_hi95", "P2", "n_B_above_K")], digits = 3)
print(p3, digits = 3); print(decision)
