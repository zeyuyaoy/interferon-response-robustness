suppressPackageStartupMessages(library(rhdf5))
source("analysis/stimulated-state/utils_gse181897.R")
OUT <- "results/stimulated-state/extensions"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
F <- "cache/gse181897/GSE181897_concat.4.raw.h5ad"; CHUNK <- 4000L; DEPTH <- 2000; MINC <- 20L; NB <- 2000L

cats <- h5ls(F)$name[h5ls(F)$group == "/obs/__categories"]
rd <- function(n) { v <- as.vector(h5read(F, paste0("obs/", n))); if (n %in% cats) as.character(h5read(F, paste0("obs/__categories/", n))[v + 1]) else v }
o <- data.frame(lapply(setNames(nm = c("cond", "ct2", "exp_id")), rd))
genes <- as.character(h5read(F, "var/_index")); ip <- as.numeric(h5read(F, "X/indptr"))
NZB <- norm_set(union(D10, D10G), c("C", "B", "G")); PANEL <- intersect(CORE, rownames(NZB$Y))
HIFNA <- intersect(setdiff(IFNA, CORE), Reduce(intersect, NZB$keep))
G <- c(PANEL, HIFNA); gi <- match(G, genes); stopifnot(!anyNA(gi))
sel <- which(o$ct2 %in% c("cM", "ncM", "NK") & o$cond %in% c("C", "B") & o$exp_id %in% D10)
X <- matrix(0, length(sel), length(G), dimnames = list(NULL, G)); tot <- numeric(length(sel)); pos <- integer(nrow(o)); pos[sel] <- seq_along(sel)
for (s in seq(1L, nrow(o), by = CHUNK)) {
  e <- min(s + CHUNK - 1L, nrow(o)); if (!any(pos[s:e] > 0)) next
  a <- ip[s] + 1; b <- ip[e + 1]; if (b < a) next
  ii <- h5read(F, "X/indices", index = list(a:b)) + 1L; xx <- as.numeric(h5read(F, "X/data", index = list(a:b)))
  cell <- rep(s:e, diff(ip[s:(e + 1)])); r <- pos[cell]; k <- r > 0
  tt <- rowsum(xx[k], r[k]); tot[as.integer(rownames(tt))] <- tt[, 1]
  j <- k & ii %in% gi; X[cbind(r[j], match(ii[j], gi))] <- xx[j]
}
stopifnot(max(abs(X - round(X))) == 0)
cells <- data.frame(donor = o$exp_id[sel], ct2 = o$ct2[sel], cond = o$cond[sel], total = tot)
RNGkind("L'Ecuyer-CMRG"); set.seed(SEED)
keep <- cells$total >= DEPTH
Xt <- matrix(stats::rbinom(length(X), as.vector(X), rep(pmin(1, DEPTH / pmax(cells$total, 1)), ncol(X))), nrow(X), dimnames = dimnames(X))
sc_thin <- list(cls = rowMeans(log1p(Xt[, HIFNA])), pan = rowMeans(log1p(Xt[, PANEL])))
Xn <- X / pmax(cells$total, 1) * 1e4
sc_norm <- list(cls = rowMeans(log1p(Xn[, HIFNA])), pan = rowMeans(log1p(Xn[, PANEL])))

decomp <- function(d) {
  p <- d$p; h <- ifelse(is.finite(d$h), d$h, mean(d$h, na.rm = TRUE)); l <- d$l; pb <- mean(p); hb <- mean(h); lb <- mean(l)
  vm <- stats::var(d$m); vp <- stats::var(pb * h + (1 - pb) * l); vv <- stats::var(p * hb + (1 - p) * lb)
  c(var_m = vm, prevalence_component = vv, within_state_component = vp, share_prevalence = vv / vm, share_within = vp / vm,
    var_l_corrected = stats::var(l) - mean(d$sl2 / d$nl, na.rm = TRUE), var_p_corrected = stats::var(p) - mean(p * (1 - p) / d$n), mean_p = pb)
}
donor_tab <- function(sub, cls, pan, thr) do.call(rbind, lapply(split(seq_len(nrow(sub)), sub$donor), function(i) {
  hi <- cls[i] >= thr; data.frame(donor = sub$donor[i[1]], n = length(i), p = mean(hi), h = if (any(hi)) mean(pan[i][hi]) else NA_real_, l = mean(pan[i][!hi]),
    sl2 = if (sum(!hi) > 1) stats::var(pan[i][!hi]) else NA_real_, nl = sum(!hi), m = mean(pan[i]))
}))
RES <- list(); ID <- list()
run <- function(lab, lineage, cts, sc, filt, thr_rule, sub20 = FALSE) {
  u <- which(cells$ct2 %in% cts & cells$cond == "C" & filt); s <- which(cells$ct2 %in% cts & cells$cond == "B" & filt)
  thr <- switch(thr_rule, ifnb_q05 = stats::quantile(sc$cls[s], 0.05, names = FALSE), untreated_q90 = stats::quantile(sc$cls[u], 0.9, names = FALSE), untreated_q95 = stats::quantile(sc$cls[u], 0.95, names = FALSE))
  nd <- table(cells$donor[u]); ok <- names(nd)[nd >= MINC]; u <- u[cells$donor[u] %in% ok]
  if (sub20) { set.seed(SEED); u <- unlist(lapply(split(u, cells$donor[u]), function(i) i[sample.int(length(i), MINC)])) }
  sub <- cells[u, ]; d <- donor_tab(sub, sc$cls[u], sc$pan[u], thr)
  frac_hi <- mean(sc$cls[u] >= thr); donors_hi <- mean(d$p > 0); prev_ok <- frac_hi >= 0.01 && donors_hi >= 0.5
  ob <- decomp(d); set.seed(SEED); bs <- replicate(NB, decomp(d[sample.int(nrow(d), nrow(d), TRUE), ]))
  ID[[length(ID) + 1]] <<- data.frame(analysis = lab, lineage = lineage, threshold = thr_rule, threshold_value = thr, donors = nrow(d), cells = length(u), frac_cells_high = frac_hi, frac_donors_with_high = donors_hi, prevalence_identifiable = prev_ok)
  RES[[length(RES) + 1]] <<- data.frame(analysis = lab, lineage = lineage, threshold = thr_rule, donors = nrow(d), t(ob),
    share_prevalence_lo = qs(bs["share_prevalence", ])[1], share_prevalence_hi = qs(bs["share_prevalence", ])[2], share_within_lo = qs(bs["share_within", ])[1], share_within_hi = qs(bs["share_within", ])[2],
    var_l_corrected_lo = qs(bs["var_l_corrected", ])[1], var_l_corrected_hi = qs(bs["var_l_corrected", ])[2], prevalence_identifiable = prev_ok)
}
LS <- list(mono = "cM", nk = "NK")
for (L in names(LS)) {
  for (t in c("ifnb_q05", "untreated_q90", "untreated_q95")) run("primary_thinned", L, LS[[L]], sc_thin, keep, t)
  run("no_thinning", L, LS[[L]], sc_norm, rep(TRUE, nrow(cells)), "ifnb_q05")
  run("subsample_20_cells", L, LS[[L]], sc_thin, keep, "ifnb_q05", sub20 = TRUE)
}
for (t in c("ifnb_q05", "untreated_q90", "untreated_q95")) run("mono_including_ncM", "mono", c("cM", "ncM"), sc_thin, keep, t)
R2 <- do.call(rbind, RES); I2 <- do.call(rbind, ID)
R2$within_state_present <- R2$var_l_corrected_lo > 0
R2$prevalence_dominated <- R2$prevalence_identifiable & R2$share_prevalence > 0.5 & R2$share_prevalence_lo > 0.3
wr(R2, "ws2_decomposition"); wr(I2, "ws2_identifiability")
wr(data.frame(cells_selected = length(sel), cells_depth_ok = sum(keep), depth = DEPTH, min_cells = MINC, panel_genes = length(PANEL), classifier_genes = length(HIFNA)), "ws2_inputs")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_cellular_origin.txt"))
