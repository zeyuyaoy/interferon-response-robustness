OUT <- "results/stimulated/ceiling"
DIR <- "cache/gse191317"
SEED <- 20261207L
NB <- 4000
F <- c(GSE191317_Raw_gene_counts_matrix.txt.gz = "c95af2ea0bd2338828ba1ecb946fd293ff99fd9d1afb32cc6efb8cdca0893960")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
for (f in names(F)) {
  p <- file.path(DIR, f)
  if (!file.exists(p)) utils::download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE191nnn/GSE191317/suppl/", f), p, mode = "wb")
  h <- strsplit(system2("shasum", c("-a", "256", shQuote(p)), stdout = TRUE), " ")[[1]][1]
  stopifnot(identical(h, F[[f]]))
}
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0("gse191317_", name, ".csv")), row.names = FALSE)

x <- utils::read.delim(gzfile(file.path(DIR, names(F)[1])), check.names = FALSE)
cnt <- as.matrix(x[, -(1:3)])
sym <- x$Symbol
lab <- colnames(cnt)
donor <- sub("^(D[0-9]+).*$", "\\1", lab)
cond <- sub("^D[0-9]+", "", lab)
stopifnot(length(unique(donor)) == 7, all(table(cond) == 7))

CORE <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
stopifnot(all(CORE %in% sym))
dge <- edgeR::calcNormFactors(edgeR::DGEList(cnt), method = "TMM")
lib <- dge$samples$lib.size * dge$samples$norm.factors
score <- function(Y) {
  m <- rowsum(Y[sym %in% CORE, , drop = FALSE], sym[sym %in% CORE])
  stopifnot(nrow(m) == length(CORE))
  colMeans(m[CORE, , drop = FALSE] / as.numeric(table(sym[sym %in% CORE])[CORE]))
}
Yp <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
Yf <- log2(t(t(cnt) / lib * 1e6) + 1)
sc <- data.frame(donor = donor, cond = cond, score_prior2 = score(Yp), score_cpm1 = score(Yf), lib_size = dge$samples$lib.size, norm_factor = dge$samples$norm.factors)
wr(sc, "donor_scores")

LIG <- c("a1", "a2", "a4", "a5", "a8", "a14", "b")
DON <- sort(unique(donor))
tests <- list()
for (v in c("score_prior2", "score_cpm1")) {
  W <- sapply(c("m", LIG), function(k) sc[[v]][match(paste(DON, k), paste(sc$donor, sc$cond))])
  B <- W[, "m"]
  for (L in LIG) {
    S <- W[, L]
    g <- S - W[, "b"]
    tt95 <- stats::t.test(g, conf.level = 0.95)$conf.int
    tt90 <- stats::t.test(g, conf.level = 0.90)$conf.int
    t1 <- if (L == "b") NA_character_ else if (tt90[1] > -0.25 && tt90[2] < 0.25) "equivalent" else if (tt95[1] > 0 || tt95[2] < 0) "different" else "inconclusive"
    fit <- stats::lm(S ~ B)
    sl <- stats::confint(fit)[2, ]
    set.seed(SEED)
    bs <- replicate(NB, { k <- sample.int(length(DON), length(DON), TRUE); vs <- stats::var(S[k]); if (vs > 1e-8) log2(stats::var(B[k]) / vs) else NA_real_ })
    tests[[length(tests) + 1]] <- data.frame(scale = v, ligand = L, n = length(DON), mean_B = mean(B), mean_S = mean(S), mean_R = mean(S - B),
      gap_to_b = mean(g), gap_lo95 = tt95[1], gap_hi95 = tt95[2], gap_lo90 = tt90[1], gap_hi90 = tt90[2], T1 = t1,
      slope = unname(stats::coef(fit)[2]), slope_lo95 = sl[1], slope_hi95 = sl[2],
      var_B = stats::var(B), var_S = stats::var(S), C = log2(stats::var(B) / stats::var(S)),
      C_lo95 = stats::quantile(bs, .025, na.rm = TRUE, names = FALSE), C_hi95 = stats::quantile(bs, .975, na.rm = TRUE, names = FALSE), row.names = NULL)
  }
}
tests <- do.call(rbind, tests)
wr(tests, "tests")

pr <- tests[tests$scale == "score_prior2", ]
a1 <- pr[pr$ligand == "a1", ]
dec_a1 <- if (a1$T1 == "equivalent" && a1$slope_hi95 < 0.33) "potency_artefact" else if ((a1$T1 == "different" && abs(a1$gap_to_b) > 0.25) || a1$slope_lo95 > 0) "persists_at_matched_potency" else "inconclusive"
sub <- pr[pr$ligand != "b", ]
n_diff <- sum(sub$T1 == "different" & abs(sub$gap_to_b) > 0.25)
cf <- tests[tests$scale == "score_cpm1" & tests$ligand == "a1", ]
dec_a1_cpm1 <- if (cf$T1 == "equivalent" && cf$slope_hi95 < 0.33) "potency_artefact" else if ((cf$T1 == "different" && abs(cf$gap_to_b) > 0.25) || cf$slope_lo95 > 0) "persists_at_matched_potency" else "inconclusive"
decision <- data.frame(primary_a1 = dec_a1, primary_a1_cpm1_sensitivity = dec_a1_cpm1, n_subtypes_different_gt025 = n_diff,
  secondary = if (n_diff == 0) "ligand_specific_endpoints_not_supported" else "some_subtypes_differ_at_matched_potency")
wr(decision, "decision")
print(tests[, c("scale", "ligand", "mean_B", "mean_S", "mean_R", "gap_to_b", "gap_lo95", "gap_hi95", "T1", "slope", "slope_lo95", "slope_hi95", "C", "C_lo95", "C_hi95")], digits = 3)
print(decision)
