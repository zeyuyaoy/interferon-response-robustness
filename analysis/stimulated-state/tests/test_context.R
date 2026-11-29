ok <- 0L
chk <- function(cond, msg) { if (!isTRUE(cond)) stop("FAILED: ", msg); ok <<- ok + 1L; cat("ok -", msg, "\n") }
V3 <- "results/stimulated-state/measurement"; V5 <- "results/stimulated-state/context"

F <- readRDS(file.path(V3, "e3_fits.rds")); g <- utils::read.csv(file.path(V3, "e3_gene_level.csv"))
chk(length(F) == 8 && !anyDuplicated(names(F)), "E3 fits are stored once per programme x stimulus x lineage (no key collision)")
gap <- max(sapply(split(g, ~ programme + stim + lineage, drop = TRUE), function(k) {
  f <- F[[paste(k$programme[1], k$stim[1], k$lineage[1])]]
  max(abs(f$S[k$gene, "phi"] - k$phi_S), abs(f$C[k$gene, "sigma_b"] - k$sigma_b_C), abs(f$S[k$gene, "sigma_b"] - k$sigma_b_S))
}))
chk(gap < 1e-10, "every stored fit equals its gene-level table row")

lgi <- function(a, b) if (!is.finite(a) || !is.finite(b)) NA_real_ else if (a > 0 && b > 0) log2(a / b) else if (a > 0) Inf else if (b > 0) -Inf else NA_real_
chk(identical(lgi(1, -1), Inf) && identical(lgi(-1, 1), -Inf) && is.na(lgi(-1, -1)) && lgi(4, 1) == 2, "moment ratio codes non-positive sums as +/-Inf, both non-positive as undefined")

cv2 <- function(r1, r2) vapply(seq_len(nrow(r1)), function(i) stats::cov(r1[i, ], r2[i, ]), 0) / (rowMeans(r1) * rowMeans(r2))
set.seed(1); n <- 4000; s <- 0.6; lam <- 30 * exp(stats::rnorm(n, 0, s)); E <- cbind(stats::runif(n, 0.5, 2), stats::runif(n, 0.5, 2))
r1 <- matrix(stats::rpois(n, lam * E[, 1]) / E[, 1], 1); r2 <- matrix(stats::rpois(n, lam * E[, 2]) / E[, 2], 1)
chk(abs(cv2(r1, r2) - (exp(s^2) - 1)) / (exp(s^2) - 1) < 0.1, "split-cell CV2 recovers lognormal between-donor CV2 without a Poisson correction")

set.seed(2)
draw_panel <- function(pick) { out <- character(0); for (x in pick) { x <- setdiff(x, out); if (length(x)) out <- c(out, x[sample.int(length(x), 1)]) }; out }
chk(!anyDuplicated(draw_panel(lapply(1:10, function(i) letters[1:12]))), "random comparator panels contain distinct genes")

X <- matrix(stats::rnorm(300), 100); w <- c(.2, .3, .5); S <- stats::cov(X)
own <- w^2 * diag(S); cross <- as.vector(2 * (S %*% w) * w - 2 * w^2 * diag(S)) / 2
chk(abs(sum(own + cross) - stats::var(as.vector(X %*% w))) < 1e-10, "lineage own + cross terms sum to the bulk variance")

a <- utils::read.csv(file.path(V5, "phase1_ppc_adequacy.csv"))
chk(all(a$adequate), "corrected E3 posterior predictive check is adequate in every lineage x condition")
p <- utils::read.csv(file.path(V5, "phase14_power_check.csv"))
chk(all(p$identical), "phase 12 power table reproduces exactly")
cat(ok, "checks passed\n")
