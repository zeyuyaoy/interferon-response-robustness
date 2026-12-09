OUT <- "results/stimulated/ceiling"
P <- "cache/gse191317/GSE191317_Raw_gene_counts_matrix.txt.gz"
SEED <- 20261208L
NB <- 4000L
stopifnot(identical(strsplit(system2("shasum", c("-a", "256", shQuote(P)), stdout = TRUE), " ")[[1]][1], "c95af2ea0bd2338828ba1ecb946fd293ff99fd9d1afb32cc6efb8cdca0893960"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0("gse191317_rank1_", name, ".csv")), row.names = FALSE)

x <- utils::read.delim(gzfile(P), check.names = FALSE)
cnt <- as.matrix(x[, -(1:3)]); rownames(cnt) <- x$Gene_ID
dup <- x$Symbol %in% x$Symbol[duplicated(x$Symbol)]
cnt <- cnt[!dup, ]; sym <- stats::setNames(x$Symbol[!dup], x$Gene_ID[!dup])
donor <- sub("^(D[0-9]+).*$", "\\1", colnames(cnt)); cond <- sub("^D[0-9]+", "", colnames(cnt))
DON <- sort(unique(donor)); SUB <- c("a1", "a2", "a4", "a5", "a8", "a14")
stopifnot(length(DON) == 7, all(table(cond) == 7))
dge <- edgeR::normLibSizes(edgeR::DGEList(cnt))
lib <- dge$samples$lib.size * dge$samples$norm.factors
SCALES <- list(prior2 = edgeR::cpm(dge, log = TRUE, prior.count = 2), cpm1 = log2(t(t(cnt) / lib * 1e6) + 1))

k <- cond %in% c("m", "b")
y <- edgeR::DGEList(cnt[, k]); tr <- factor(cond[k], c("m", "b")); dn <- factor(donor[k])
X <- stats::model.matrix(~ dn + tr)
y <- y[edgeR::filterByExpr(y, X), , keep.lib.sizes = FALSE]
y <- edgeR::estimateDisp(edgeR::normLibSizes(y), X)
tt <- edgeR::topTags(edgeR::glmQLFTest(edgeR::glmQLFit(y, X), coef = "trb"), n = Inf)$table
R <- rownames(tt)[tt$FDR < 0.05 & tt$logFC >= 1]
stopifnot(length(R) >= 30)

gaps <- function(Y) {
  idx <- function(d, c) which(donor == d & cond == c)
  simplify2array(lapply(DON, function(d) sapply(SUB, function(L) Y[R, idx(d, L)] - Y[R, idx(d, "b")])))
}
r1 <- function(G) { s <- svd(G, nu = 1, nv = 1); list(R1 = s$d[1]^2 / sum(s$d^2), fit = s$d[1] * s$u %*% t(s$v), u = s$u[, 1], v = s$v[, 1], d = s$d[1]) }
kw <- function(G) { r <- t(apply(G, 1, rank)); m <- nrow(r); n <- ncol(r); 12 * sum((colSums(r) - m * (n + 1) / 2)^2) / (m^2 * (n^3 - n)) }

analyse <- function(A) {
  Gb <- apply(A, c(1, 2), mean); f <- r1(Gb); E <- sweep(A, c(1, 2), Gb)
  set.seed(SEED)
  nul <- t(replicate(NB, { s <- sample.int(length(DON), length(DON), TRUE); M <- f$fit + apply(E[, , s, drop = FALSE], c(1, 2), mean); c(R1 = r1(M)$R1, W = kw(M)) }))
  set.seed(SEED)
  bs <- replicate(NB, { s <- sample.int(length(DON), length(DON), TRUE); r1(apply(A[, , s, drop = FALSE], c(1, 2), mean))$R1 })
  D <- sweep(A, c(1, 2), f$fit); n <- dim(A)[3]
  se <- apply(D, c(1, 2), stats::sd) / sqrt(n); q <- stats::qt(0.975, n - 1)
  lo <- Gb - f$fit - q * se; hi <- Gb - f$fit + q * se
  list(A = A, Gb = Gb, f = f, W = kw(Gb), p = mean(1 - nul[, "R1"] >= 1 - f$R1), pW = mean(nul[, "W"] <= kw(Gb)),
       R1_ci = stats::quantile(bs, c(0.025, 0.975), names = FALSE), W_null = stats::quantile(nul[, "W"], c(0.025, 0.5), names = FALSE),
       R1_null = stats::quantile(nul[, "R1"], c(0.025, 0.5), names = FALSE), n_dev = sum(lo > 0 | hi < 0), dev = Gb - f$fit, lo = lo, hi = hi)
}
res <- lapply(SCALES, function(Y) analyse(gaps(Y)))

a <- res$prior2; j <- which.max(abs(a$f$v)); sc <- -1 / a$f$v[j]
panel <- utils::read.csv(file.path(OUT, "gse191317_tests.csv")); panel <- panel[panel$scale == "score_prior2", ]
gap_panel <- panel$gap_to_b[match(SUB, panel$ligand)]
wr(data.frame(subtype = SUB, s_hat = a$f$v * sc, mean_gap_R = colMeans(a$Gb), panel_gap = gap_panel), "loadings")
wr(data.frame(gene_id = R, symbol = sym[R], logFC_beta = tt[R, "logFC"], a_hat = a$f$d * a$f$u / sc, a$Gb,
              n_departures = rowSums(a$lo > 0 | a$hi < 0), check.names = FALSE, row.names = NULL), "genes")
tests <- do.call(rbind, lapply(names(res), function(s) with(res[[s]], data.frame(scale = s, n_genes = length(R), R1 = f$R1, R1_lo95 = R1_ci[1], R1_hi95 = R1_ci[2],
  R1_null_q025 = R1_null[1], R1_null_median = R1_null[2], p_rank1 = p, kendall_W = W, W_null_q025 = W_null[1], W_null_median = W_null[2], p_W = pW,
  cells = length(Gb), cells_departing = n_dev, expected_false = 0.05 * length(Gb)))))
wr(tests, "tests")
t0 <- tests[tests$scale == "prior2", ]
dec <- if (t0$p_rank1 >= 0.05 && t0$R1 >= 0.8) "single_signal_supported" else if (t0$p_rank1 < 0.05 && t0$R1 < 0.8) "departure_from_single_signal" else "inconclusive"
wr(data.frame(decision = dec, spearman_s_vs_panel_gap = stats::cor(a$f$v * sc, gap_panel, method = "spearman")), "decision")
print(tests, digits = 3); print(utils::read.csv(file.path(OUT, "gse191317_rank1_loadings.csv")), digits = 3); print(dec)
