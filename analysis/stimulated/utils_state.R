for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R")) source(f)
P <- readRDS("cache/stimulated_state/pseudobulks.rds")
CORE <- utils::read.delim("analysis/inputs/core_isgs.tsv")$gene
EL <- utils::read.delim("analysis/synthesis/eligible_genes.tsv", stringsAsFactors = FALSE); EL <- EL[EL$eligible, ]
IFNA <- hallmark_symbols("analysis/inputs/hallmark_ifna.tsv"); IFNG <- hallmark_symbols("analysis/inputs/hallmark_ifng.tsv")
SEED <- 20261127L

rows_of <- function(nm, symbols, set = NULL) {
  z <- P[[nm]]; rn <- rownames(z$pb$counts)
  if (identical(set, "h88")) {
    e <- EL[!EL$in_core, ]
    r <- switch(nm, GSE96583 = e$gse96583_row, HCD = e$symbol, e$hgnc_ensembl)
    return(stats::setNames(r[r %in% rn], e$symbol[r %in% rn]))
  }
  i <- match(symbols, z$sym); i <- i[!is.na(i)]
  stats::setNames(rn[i], z$sym[i])
}

subset_pb <- function(pb, conds) {
  j <- pb$meta$cond %in% conds
  list(counts = pb$counts[, j, drop = FALSE], meta = pb$meta[j, ])
}

norm_y <- function(pb, tr = "prior2") {
  nz <- logcpm_by_lineage(pb, 2)
  eff <- stats::setNames(nz$norm$eff_lib_size, nz$norm$profile)[colnames(pb$counts)]
  list(Y = if (tr == "prior2") nz$Y else logcpm_fixed(pb$counts, eff, 1), norm = nz$norm, eff = eff)
}

levels_by_donor <- function(Y, meta, rows, ctrl, stim) {
  pr <- function(d, L, c) meta$profile[meta$donor == d & meta$lineage == L & meta$cond == c]
  do.call(rbind, lapply(sort(unique(meta$donor)), function(d) {
    p <- list(pr(d, MONO, ctrl), pr(d, NK, ctrl), pr(d, MONO, stim), pr(d, NK, stim))
    if (any(lengths(p) != 1)) return(NULL)
    v <- sapply(p, function(q) mean(Y[rows, q]))
    data.frame(donor = d, B_mono = v[1], B_nk = v[2], S_mono = v[3], S_nk = v[4])
  }))
}

add_derived <- function(d) {
  d$R_mono <- d$S_mono - d$B_mono; d$R_nk <- d$S_nk - d$B_nk
  d$D_B <- d$B_mono - d$B_nk; d$D_S <- d$S_mono - d$S_nk; d$delta <- d$D_S - d$D_B
  d
}

ols <- function(y, x) {
  f <- stats::lm(y ~ x); s <- summary(f)$coefficients
  df <- length(x) - 2
  ci <- if (df > 0) s[2, 1] + c(-1, 1) * stats::qt(.975, df) * s[2, 2] else c(NA, NA)
  c(slope = s[2, 1], se = if (df > 0) s[2, 2] else NA, lo = ci[1], hi = ci[2])
}

theil_sen <- function(y, x) {
  ij <- utils::combn(length(x), 2)
  s <- (y[ij[2, ]] - y[ij[1, ]]) / (x[ij[2, ]] - x[ij[1, ]])
  stats::median(s[is.finite(s)])
}

wr <- function(df, dir, name) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(df, file.path(dir, paste0(name, ".csv")), row.names = FALSE)
}
