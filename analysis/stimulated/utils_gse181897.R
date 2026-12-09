for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R")) source(f)
A <- readRDS("cache/stimulated_state/gse181897_all_conditions.rds")
SEED <- 20261127L
CORE <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
IFNA <- hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"); IFNG <- hallmark_symbols("analysis/inputs/hallmark_ifng.tsv")
NON <- utils::read.delim("analysis/inputs/hallmark_nonifn.tsv")
NONL <- lapply(split(NON$gene_symbol, NON$gs_name), setdiff, c(IFNA, IFNG, CORE))
IFNALL <- unique(c(IFNA, IFNG, CORE))

key <- sub("\\|[12]$", "", colnames(A$counts))
hf <- A$meta$half
FULL <- t(rowsum(t(A$counts), key, reorder = TRUE))
H1 <- H2 <- FULL * 0
H1[, key[hf == 1]] <- A$counts[, hf == 1]; H2[, key[hf == 2]] <- A$counts[, hf == 2]
stopifnot(max(abs(H1 + H2 - FULL)) == 0)
pm <- do.call(rbind, strsplit(colnames(FULL), "|", fixed = TRUE))
M <- data.frame(profile = colnames(FULL), donor = pm[, 1], lineage = pm[, 2], cond = pm[, 3])
mm <- unique(A$meta[, c("donor", "cond", "batch", "pool_code", "viability_sample", "viability_eq_ctrl")])
M <- merge(M, mm, by = c("donor", "cond"), sort = FALSE); M <- M[match(colnames(FULL), M$profile), ]
M$n_cells <- as.vector(tapply(A$meta$n_cells, key, sum)[M$profile])
M$lib <- colSums(FULL); M$lib1 <- colSums(H1); M$lib2 <- colSums(H2)
stopifnot(identical(M$profile, colnames(FULL)))

prof <- function(d, L, c) paste(d, L, c, sep = "|")
ctrl_via <- with(M[M$cond == "C", ], tapply(viability_sample, donor, function(x) x[1]))
ncell <- function(d, L, c) { v <- M$n_cells[match(prof(d, L, c), M$profile)]; ifelse(is.na(v), 0L, v) }
eligible <- function(min_cells, conds, lineages = c("mono", "nk"), via_min = 50) {
  d <- sort(unique(M$donor))
  ok <- Reduce(`&`, lapply(conds, function(c) Reduce(`&`, lapply(lineages, function(L) ncell(d, L, c) >= min_cells))))
  d <- d[ok]
  if (!is.na(via_min)) d <- d[!is.na(ctrl_via[d]) & ctrl_via[d] >= via_min]
  d
}
D10 <- eligible(10, c("C", "B")); D10G <- eligible(10, c("C", "B", "G"))
stopifnot(length(D10) == 39, length(D10G) == 37)

norm_set <- function(donors, conds, lineages = c("mono", "nk"), counts = FULL, h1 = H1, h2 = H2, meta = M) {
  j <- meta$donor %in% donors & meta$cond %in% conds & meta$lineage %in% lineages & meta$n_cells > 0
  pb <- list(counts = counts[, j], meta = meta[j, ])
  pb$counts <- pb$counts[rowSums(pb$counts) > 0, ]
  nz <- logcpm_by_lineage(pb, 2)
  nf <- setNames(nz$norm$norm_factor, nz$norm$profile)
  half <- function(H) {
    h <- H[rownames(pb$counts), colnames(pb$counts)]
    out <- h
    for (L in unique(pb$meta$lineage)) {
      k <- pb$meta$lineage == L
      y <- edgeR::DGEList(h[, k], lib.size = colSums(h[, k]))
      y$samples$norm.factors <- nf[colnames(h)[k]]
      out[, k] <- edgeR::cpm(y, log = TRUE, prior.count = 2)
    }
    out
  }
  c(nz, list(meta = pb$meta, H1 = half(h1), H2 = half(h2), counts = pb$counts, nf = nf))
}

levels_of <- function(nz, rows, stim, donors, lineages = c("mono", "nk")) {
  do.call(rbind, lapply(lineages, function(L) {
    pb <- prof(donors, L, "C"); ps <- prof(donors, L, stim)
    sc <- function(Y, p) colMeans(Y[rows, p, drop = FALSE])
    data.frame(donor = donors, lineage = L, B = sc(nz$Y, pb), S = sc(nz$Y, ps), B1 = sc(nz$H1, pb), B2 = sc(nz$H2, pb), S1 = sc(nz$H1, ps), S2 = sc(nz$H2, ps),
               pool_C = M$batch[match(pb, M$profile)], pool_S = M$batch[match(ps, M$profile)])
  }))
}

lg <- function(a, b) if (is.finite(a) && is.finite(b) && a > 1e-6 && b > 1e-6) log2(a / b) else NA_real_
lgc <- function(a, b) if (is.finite(a) && is.finite(b) && a > 0 && b > 0) log2(a / b) else NA_real_
pool_var <- function(y, f) { f <- factor(f); if (nlevels(f) < 2) return(stats::var(y)); r <- stats::lm(y ~ f); sum(stats::resid(r)^2) / r$df.residual }
pm_p <- function(x, y) { r <- stats::cor(x + y, x - y); n <- length(x); 2 * stats::pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2) }
qs <- function(x, p = c(.025, .975)) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
