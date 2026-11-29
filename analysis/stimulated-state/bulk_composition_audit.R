source("analysis/stimulated-state/utils_gse181897.R")
suppressPackageStartupMessages(library(parallel))
OUT <- "results/stimulated-state/extensions"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
RNGkind("L'Ecuyer-CMRG"); CORES <- 10L; NP <- 200L

NZB <- norm_set(union(D10, D10G), c("C", "B", "G")); PANEL <- intersect(CORE, rownames(NZB$Y))
PP <- readRDS("cache/stimulated_state/gse181897_partitions.rds"); AL <- PP$all_lineages; rm(PP)
am <- do.call(rbind, strsplit(colnames(AL$counts), "|", fixed = TRUE))
AM <- data.frame(profile = colnames(AL$counts), donor = am[, 1], lineage = am[, 2], cond = am[, 3], n_cells = AL$n_cells)
LIN <- sort(unique(AM$lineage)); CNT <- AL$counts; storage.mode(CNT) <- "double"
G85 <- strsplit(utils::read.csv("results/stimulated-state/gse85176/gene_sets.csv")$genes[1], ";")[[1]]
PROG <- list(panel_10 = PANEL, gse85176_primary = intersect(G85, rownames(CNT)))
lin_arr <- function(donors, cond) lapply(setNames(nm = LIN), function(l) {
  p <- paste(donors, l, cond, sep = "|"); x <- matrix(0, nrow(CNT), length(p), dimnames = list(rownames(CNT), donors)); j <- p %in% AM$profile
  x[, j] <- CNT[, p[j]]; nc <- setNames(rep(0, length(p)), donors); nc[j] <- AM$n_cells[match(p[j], AM$profile)]; list(x = x, cells = nc)
})
profiles <- function(A) lapply(A, function(a) {
  ok <- a$cells >= 3 & colSums(a$x) > 0; pr <- a$x / rep(pmax(colSums(a$x), 1), each = nrow(a$x))
  pr[, !ok] <- if (any(ok)) rowSums(a$x[, ok, drop = FALSE]) / sum(a$x[, ok]) else 0; pr })
mix <- function(P, W, lib) { rel <- Reduce(`+`, lapply(colnames(W), function(l) P[[l]] * rep(W[, l], each = nrow(P[[l]])))); rel <- rel / rep(colSums(rel), each = nrow(rel)); rel * rep(lib, each = nrow(rel)) }
score_pair <- function(XC, XS) {
  X <- cbind(XC, XS); colnames(X) <- c(paste0(colnames(XC), "|C"), paste0(colnames(XS), "|S")); grp <- factor(rep(c("C", "S"), c(ncol(XC), ncol(XS))))
  y <- edgeR::DGEList(X, group = grp); k <- edgeR::filterByExpr(y, group = grp)
  y$samples$norm.factors <- edgeR::normLibSizes(y[k, , keep.lib.sizes = TRUE])$samples$norm.factors
  Y <- edgeR::cpm(y, log = TRUE, prior.count = 2)
  lapply(PROG, function(g) { g <- intersect(g, rownames(Y)[k]); list(B = colMeans(Y[g, seq_len(ncol(XC)), drop = FALSE]), S = colMeans(Y[g, ncol(XC) + seq_len(ncol(XS)), drop = FALSE])) })
}
Cv <- function(z, i = seq_along(z$B)) lg(stats::var(z$B[i]), stats::var(z$S[i]))

dd <- D10; n <- length(dd); AC <- lin_arr(dd, "C"); AS <- lin_arr(dd, "B"); PC <- profiles(AC); PS <- profiles(AS)
libC <- sapply(AC, function(a) colSums(a$x)); libS <- sapply(AS, function(a) colSums(a$x))
WC <- libC / rowSums(libC); WS <- libS / rowSums(libS); LC <- rowSums(libC); LS <- rowSums(libS)
cellsC <- sapply(AC, `[[`, "cells"); SPARSE <- LIN[apply(cellsC, 2, stats::median) < 5]
w <- colMeans(WC); w[SPARSE] <- 0; w <- w / sum(w); WF <- matrix(w, n, length(LIN), byrow = TRUE, dimnames = list(dd, LIN))
run <- function(Wc, Ws) score_pair(mix(PC, Wc, LC), mix(PS, Ws, LS))
fixed <- run(WF, WF); obs <- run(WC, WS)
set.seed(SEED); perms <- lapply(seq_len(NP), function(b) list(p1 = sample.int(n), p2 = sample.int(n)))
pp <- mclapply(perms, function(q) { a <- run(WC[q$p1, ], WS[q$p1, ]); b <- run(WC[q$p1, ], WS[q$p2, ]); sapply(names(PROG), function(g) c(paired = Cv(a[[g]]), indep = Cv(b[[g]]))) }, mc.cores = CORES)
vC <- apply(WC, 2, stats::var); vS <- apply(WS, 2, stats::var); mC <- colMeans(WC); mS <- colMeans(WS)
rdir <- function(m, a0) { g <- matrix(stats::rgamma(n * length(m), shape = rep(m * a0, each = n)), n); colnames(g) <- names(m); rownames(g) <- dd; g / rowSums(g) }
DIR <- list()
for (k in c(0.5, 1, 2)) {
  a0C <- sum(mC * (1 - mC)) / (k^2 * sum(vC)) - 1; a0S <- sum(mS * (1 - mS)) / (k^2 * sum(vS)) - 1
  set.seed(SEED + round(10 * k)); seeds <- sample.int(1e8, NP)
  r <- mclapply(seeds, function(s) { set.seed(s); z <- run(rdir(mC, a0C), rdir(mS, a0S)); sapply(names(PROG), function(g) Cv(z[[g]])) }, mc.cores = CORES)
  r <- do.call(rbind, r)
  for (g in names(PROG)) DIR[[length(DIR) + 1]] <- data.frame(programme = g, sd_scale = k, alpha0_C = a0C, alpha0_S = a0S, C_median = stats::median(r[, g], na.rm = TRUE),
    C_lo = qs(r[, g])[1], C_hi = qs(r[, g])[2], attenuation_median = Cv(fixed[[g]]) - stats::median(r[, g], na.rm = TRUE))
}
set.seed(SEED); bix <- lapply(seq_len(2000), function(b) sample.int(n, n, TRUE))
RES <- list()
for (g in names(PROG)) {
  P2 <- sapply(pp, function(m) m["paired", g]); P3 <- sapply(pp, function(m) m["indep", g]); cf <- Cv(fixed[[g]]); co <- Cv(obs[[g]])
  bo <- sapply(bix, function(i) Cv(obs[[g]], i)); bf <- sapply(bix, function(i) Cv(fixed[[g]], i))
  RES[[g]] <- data.frame(programme = g, n = n, C_fixed = cf, C_fixed_lo = qs(bf)[1], C_fixed_hi = qs(bf)[2], C_observed = co, C_observed_lo = qs(bo)[1], C_observed_hi = qs(bo)[2],
    C_perm_paired_median = stats::median(P2), C_perm_paired_lo = qs(P2)[1], C_perm_paired_hi = qs(P2)[2],
    C_perm_indep_median = stats::median(P3), C_perm_indep_lo = qs(P3)[1], C_perm_indep_hi = qs(P3)[2],
    A_obs = cf - co, A_obs_lo = qs(bf - bo)[1], A_obs_hi = qs(bf - bo)[2], A_perm_paired = cf - stats::median(P2), A_perm_paired_lo = cf - qs(P2)[2], A_perm_paired_hi = cf - qs(P2)[1],
    A_perm_indep = cf - stats::median(P3), dependence_component = stats::median(P2) - co, pairing_component = stats::median(P2) - stats::median(P3),
    stop_rule_triggered = qs(bo)[1] <= cf & qs(bo)[2] >= cf)
}
R3 <- do.call(rbind, RES)
R3$persists_without_dependence <- R3$A_perm_paired > 1 & R3$A_perm_paired_lo > 0
R3$dependence_driven <- R3$dependence_component > 1 & R3$A_perm_paired < 0.5
comp <- data.frame(lineage = LIN, share_mean_C = mC, share_sd_C = sqrt(vC), share_mean_S = mS, share_sd_S = sqrt(vS),
  cor_share_C_S = sapply(LIN, function(l) suppressWarnings(stats::cor(WC[, l], WS[, l]))), fixed_weight = w)
wr(R3, "ws3_attenuation"); wr(do.call(rbind, DIR), "ws3_dirichlet"); wr(comp, "ws3_composition")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_bulk_composition_audit.txt"))
