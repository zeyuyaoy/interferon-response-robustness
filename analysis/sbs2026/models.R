OUT <- "results/sbs2026/prediction"
SPEC <- "analysis/sbs2026/prediction_specification.tsv"
fe <- utils::read.csv(file.path(OUT, "feasibility.csv"))
if (fe$value[fe$item == "gate_20_donors_in_3_cohorts"] != "TRUE") stop("feasibility gate not met", call. = FALSE)
z <- readRDS(file.path(OUT, "pseudobulk_features.rds"))
G <- lapply(z$groups, function(g) intersect(g, z$common))
FG <- unique(unlist(G))
SEED <- 20261126; NB <- 2000; GRID <- 10^seq(-3, 3, by = 0.25)

rows <- do.call(rbind, lapply(names(z$pb), function(nm) {
  p <- z$pb[[nm]]; m <- p$meta
  Y <- log2(t(t(as.matrix(p$counts[FG, ])) / p$lib[colnames(p$counts)]) * 1e6 + 1)
  dl <- unique(m[, c("donor", "lineage")])
  do.call(rbind, lapply(seq_len(nrow(dl)), function(i) {
    c0 <- m$profile[m$donor == dl$donor[i] & m$lineage == dl$lineage[i] & m$cond == z$ctrl[nm]]
    s1 <- m$profile[m$donor == dl$donor[i] & m$lineage == dl$lineage[i] & m$cond == z$stim[nm]]
    if (length(c0) != 1 || length(s1) != 1) return(NULL)
    b <- Y[, c0]
    data.frame(cohort = nm, donor = paste(nm, dl$donor[i], sep = ":"), lineage = dl$lineage[i],
               S = mean(Y[G$core_outcome, s1]), B = mean(b[G$core_outcome]),
               receptor = mean(b[G$receptor]), signalling = mean(b[G$signalling]), feedback = mean(b[G$feedback]),
               ifna_rest = mean(b[G$hallmark_ifna_minus_core]), ifng = mean(b[G$hallmark_ifng]),
               identity = mean(b[G$identity_mono]) - mean(b[G$identity_nk]), t(b))
  }))
}))
rows <- rows[order(rows$cohort, rows$donor, rows$lineage), ]
SC <- c("B", "receptor", "synthesis/signalling", "feedback", "ifna_rest", "ifng", "identity")
GC <- make.names(FG)
stopifnot(nrow(rows) == 56, all(table(rows$donor) == 2))

centre <- function(d) {
  for (v in c(SC, GC)) d[[v]] <- d[[v]] - stats::ave(d[[v]], d$cohort)
  d
}
variant_data <- function(d, v) {
  d$off <- if (v == "centred") stats::ave(d$B, d$cohort) else 0
  if (v == "centred") d <- centre(d)
  d$y <- d$S - d$off
  d
}

ridge <- function(Xp, Xu, y, lambda) {
  mu <- colMeans(Xp); sdv <- apply(Xp, 2, stats::sd); sdv[!is.finite(sdv) | sdv == 0] <- 1
  Z <- cbind(1, Xu, scale(Xp, mu, sdv))
  P <- diag(c(rep(0, 1 + ncol(Xu)), rep(1, ncol(Xp))))
  beta <- solve(crossprod(Z) + lambda * nrow(Z) * P, crossprod(Z, y))
  function(Xp2, Xu2) drop(cbind(1, Xu2, scale(Xp2, mu, sdv)) %*% beta)
}
mono <- function(d) matrix(as.numeric(d$lineage == "mono"), ncol = 1)
pcs <- function(tr, te, k = 3) {
  A <- as.matrix(tr[, GC]); mu <- colMeans(A); sdv <- apply(A, 2, stats::sd); ok <- sdv > 0
  pr <- stats::prcomp(scale(A[, ok], mu[ok], sdv[ok]), center = FALSE)
  list(tr = pr$x[, 1:k, drop = FALSE], te = scale(as.matrix(te[, GC])[, ok, drop = FALSE], mu[ok], sdv[ok]) %*% pr$rotation[, 1:k, drop = FALSE])
}
fit_lambda <- function(model, tr, te, lambda) {
  if (model == "M3") return(ridge(as.matrix(tr[, SC]), mono(tr), tr$y, lambda)(as.matrix(te[, SC]), mono(te)))
  p <- pcs(tr, te); ridge(p$tr, mono(tr), tr$y, lambda)(p$te, mono(te))
}
donor_mae <- function(d, pred) mean(tapply(abs(pred - d$y), d$donor, mean))
predict_model <- function(model, tr, te, inner) {
  if (model == "M0") return(list(pred = te$B, lambda = NA))
  if (model == "M1") { r <- tapply(tr$y - tr$B, tr$lineage, mean); return(list(pred = te$B + r[te$lineage], lambda = NA)) }
  if (model == "M5") { r <- tapply(tr$y, tr$lineage, mean); return(list(pred = unname(r[te$lineage]), lambda = NA)) }
  if (model == "M2") { f <- stats::lm(y ~ B + lineage, tr); return(list(pred = unname(stats::predict(f, te)), lambda = NA)) }
  folds <- unique(tr[[inner]])
  cv <- sapply(GRID, function(l) {
    pr <- numeric(nrow(tr))
    for (f in folds) { k <- tr[[inner]] == f; pr[k] <- fit_lambda(model, tr[!k, ], tr[k, ], l) }
    donor_mae(tr, pr)
  })
  l <- GRID[which.min(cv)]
  list(pred = fit_lambda(model, tr, te, l), lambda = l)
}
MODELS <- c("M0", "M1", "M2", "M3", "M4", "M5")
run_cv <- function(v, outer, inner) {
  d <- variant_data(rows, v)
  do.call(rbind, parallel::mclapply(unique(d[[outer]]), function(f) {
    k <- d[[outer]] == f; tr <- d[!k, ]; te <- d[k, ]
    do.call(rbind, lapply(MODELS, function(mo) {
      p <- predict_model(mo, tr, te, inner)
      data.frame(variant = v, validation = outer, model = mo, cohort = te$cohort, donor = te$donor, lineage = te$lineage,
                 S = te$S, B = te$B + te$off, S_hat = p$pred + te$off, lambda = p$lambda)
    }))
  }, mc.cores = 6))
}
P <- do.call(rbind, list(run_cv("absolute", "cohort", "cohort"), run_cv("centred", "cohort", "cohort"),
                         run_cv("absolute", "donor", "donor"), run_cv("centred", "donor", "donor")))
P$validation <- c(cohort = "LOCO", donor = "LODO")[P$validation]
P$err <- P$S_hat - P$S

D <- do.call(rbind, lapply(split(P, list(P$variant, P$validation, P$model, P$donor), drop = TRUE), function(x) {
  m <- x[x$lineage == "mono", ]; n <- x[x$lineage == "nk", ]
  dl <- (m$S - m$B) - (n$S - n$B); dh <- (m$S_hat - m$B) - (n$S_hat - n$B)
  data.frame(variant = x$variant[1], validation = x$validation[1], model = x$model[1], cohort = x$cohort[1], donor = x$donor[1],
             e = mean(abs(x$err)), bias = mean(x$err), delta = dl, delta_hat = dh, delta_err = abs(dh - dl),
             direction_agree = if (abs(dh) < 1e-12) NA else sign(dh) == sign(dl))
}))
summ <- function(x) data.frame(n_donors = nrow(x), MAE = mean(x$e), MAE_induction = mean(x$e), bias = mean(x$bias),
                               delta_MAE = mean(x$delta_err), direction_agree = mean(x$direction_agree))
S_pool <- do.call(rbind, lapply(split(D, list(D$variant, D$validation, D$model), drop = TRUE), function(x)
  data.frame(variant = x$variant[1], validation = x$validation[1], model = x$model[1], cohort = "pooled", summ(x))))
S_coh <- do.call(rbind, lapply(split(D, list(D$variant, D$validation, D$model, D$cohort), drop = TRUE), function(x)
  data.frame(variant = x$variant[1], validation = x$validation[1], model = x$model[1], cohort = x$cohort[1], summ(x))))
SM <- rbind(S_pool, S_coh); SM <- SM[order(SM$validation, SM$variant, SM$cohort, SM$model), ]

lo <- S_pool[S_pool$validation == "LOCO" & S_pool$variant == "absolute" & S_pool$model %in% c("M0", "M1", "M2"), ]
BEST <- lo$model[which.min(lo$MAE)]
set.seed(SEED)
strata <- split(seq_len(28), sort(sub(":.*", "", unique(rows$donor))))
boot_idx <- lapply(seq_len(NB), function(b) unlist(lapply(strata, function(i) i[sample.int(length(i), length(i), TRUE)])))
pair <- list(); dec <- list()
for (BL in c(BEST, "M5")) for (va in c("absolute", "centred")) for (vl in c("LOCO", "LODO")) {
  base <- D[D$variant == va & D$validation == vl & D$model == BL, ]; base <- base[order(base$donor), ]
  for (mo in setdiff(MODELS, if (BL == "M5") c("M0", "M1", "M2", "M5") else BEST)) {
    cnd <- D[D$variant == va & D$validation == vl & D$model == mo, ]; cnd <- cnd[order(cnd$donor), ]
    stopifnot(identical(cnd$donor, base$donor), identical(sort(unique(base$cohort)), sort(unique(rows$cohort))))
    dd <- cnd$e - base$e; ddl <- cnd$delta_err - base$delta_err
    stopifnot(identical(base$cohort, sort(base$cohort)), identical(names(strata), unique(base$cohort)))
    bt <- sapply(boot_idx, function(i) mean(cnd$e[i]) / mean(base$e[i]) - 1)
    tt <- stats::t.test(dd)$conf.int
    ch <- sapply(split(seq_along(dd), cnd$cohort), function(i) mean(cnd$e[i]) / mean(base$e[i]) - 1)
    pair[[length(pair) + 1]] <- data.frame(variant = va, validation = vl, model = mo, baseline = BL, post_specification = BL == "M5" | mo == "M5",
      MAE_model = mean(cnd$e), MAE_baseline = mean(base$e), diff = mean(dd), diff_t_lower = tt[1], diff_t_upper = tt[2],
      rel_change = mean(cnd$e) / mean(base$e) - 1, rel_boot_lower = stats::quantile(bt, 0.025, names = FALSE), rel_boot_upper = stats::quantile(bt, 0.975, names = FALSE),
      donors_better = sum(dd < 0), delta_MAE_diff = mean(ddl),
      cohort_rel_change = paste(sprintf("%s:%+.3f", names(ch), ch), collapse = ";"))
    if (mo %in% c("M3", "M4") && vl == "LOCO") {
      a <- mean(cnd$e) <= 0.9 * mean(base$e)
      b <- sum(ch < 0) >= 3 && all(ch <= 0.10)
      cc <- mean(cnd$delta_err) <= 1.05 * mean(base$delta_err) && isTRUE(mean(cnd$direction_agree, na.rm = TRUE) >= mean(base$direction_agree, na.rm = TRUE) | all(is.na(base$direction_agree)))
      dec[[length(dec) + 1]] <- data.frame(variant = va, model = mo, baseline = BL, post_specification = BL == "M5" | mo == "M5", a_mae_10pct = a, b_cohort_consistent = b, c_delta_ok = cc, credible_gain = a && b && cc)
    }
  }
}
pair <- do.call(rbind, pair); dec <- do.call(rbind, dec)
cpl <- do.call(rbind, lapply(split(P, list(P$variant, P$validation, P$model), drop = TRUE), function(x)
  data.frame(variant = x$variant[1], validation = x$validation[1], model = x$model[1],
             cor_Rhat_B = stats::cor(x$S_hat - x$B, x$B), cor_R_B = stats::cor(x$S - x$B, x$B),
             cor_Rhat_B_within_lineage_cohort = mean(sapply(split(x, list(x$lineage, x$cohort)), function(y) suppressWarnings(stats::cor(y$S_hat - y$B, y$B))), na.rm = TRUE),
             cor_R_B_within_lineage_cohort = mean(sapply(split(x, list(x$lineage, x$cohort)), function(y) stats::cor(y$S - y$B, y$B)), na.rm = TRUE))))
utils::write.csv(cpl, file.path(OUT, "induction_baseline_coupling.csv"), row.names = FALSE)
lam <- unique(P[P$model %in% c("M3", "M4"), c("variant", "validation", "model", "cohort", "lambda")])
lam <- if (nrow(lam)) aggregate(lambda ~ variant + validation + model, lam, function(x) paste(signif(range(x), 2), collapse = " to ")) else lam
utils::write.csv(rows[, c("cohort", "donor", "lineage", "S", SC)], file.path(OUT, "donor_lineage_features.csv"), row.names = FALSE)
utils::write.csv(P, file.path(OUT, "predictions.csv"), row.names = FALSE)
utils::write.csv(D, file.path(OUT, "donor_errors.csv"), row.names = FALSE)
utils::write.csv(SM, file.path(OUT, "metrics.csv"), row.names = FALSE)
utils::write.csv(pair, file.path(OUT, "paired_vs_baseline.csv"), row.names = FALSE)
utils::write.csv(dec, file.path(OUT, "decision.csv"), row.names = FALSE)
utils::write.csv(lam, file.path(OUT, "lambda.csv"), row.names = FALSE)
utils::write.table(data.frame(item = c("spec_md5", "addendum_md5", "best_baseline", "n_rows", "n_donors", "feature_genes", "finished_utc"),
  value = c(unname(tools::md5sum(SPEC)), unname(tools::md5sum(sub("specification", "specification_addendum", SPEC))), BEST, nrow(rows), length(unique(rows$donor)), length(FG), format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))),
  file.path(OUT, "run_manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(S_pool[order(S_pool$validation, S_pool$variant, S_pool$model), ], digits = 3, row.names = FALSE)
print(SM[SM$validation == "LOCO" & SM$cohort != "pooled", ], digits = 3, row.names = FALSE)
print(pair, digits = 3, row.names = FALSE); print(dec, row.names = FALSE); print(lam, row.names = FALSE); print(cpl, digits = 3, row.names = FALSE)
