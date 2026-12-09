for (f in c("analysis/shared/utils_estimation.R", "analysis/shared/utils_pipeline.R", "analysis/synthesis/utils_count_model.R")) source(f)
SEED <- 1; CORES <- 2
res <- list()
expect <- function(name, ok, value) {
  res[[length(res) + 1]] <<- data.frame(test = name, pass = isTRUE(ok), value = paste(format(value, digits = 4), collapse = " / "))
}

simulate <- function(n = 8, G = 3000, gamma = 1, beta = 2, gamma_sd = 0, lib = c(mono = 4e6, nk = 1e6), disp = 0.05, seed = 1, base_panel = 5) {
  set.seed(seed)
  donors <- sprintf("D%02d", seq_len(n))
  mu0 <- exp(stats::rnorm(G, log(50), 1.5)); mu0[seq_len(10)] <- exp(base_panel)
  mu0 <- mu0 / sum(mu0)
  gd <- stats::rnorm(n, gamma, gamma_sd)
  rows <- list(); meta <- list()
  for (i in seq_len(n)) for (L in c(MONO, NK)) {
    a <- mu0 * exp(stats::rnorm(G, 0, 0.2))
    for (c in c("ctrl", "stim")) {
      eff <- rep(0, G)
      if (c == "stim") eff[1:10] <- log(2) * (beta + if (L == MONO) gd[i] else 0)
      m <- a * exp(eff); m <- m / sum(m) * lib[[L]] * exp(stats::rnorm(1, 0, 0.3))
      rows[[length(rows) + 1]] <- stats::rnbinom(G, mu = m, size = 1 / disp)
      meta[[length(meta) + 1]] <- data.frame(donor = donors[i], lineage = L, cond = c)
    }
  }
  meta <- do.call(rbind, meta); meta$profile <- paste(meta$donor, meta$lineage, meta$cond, sep = "|")
  cnt <- do.call(cbind, rows); dimnames(cnt) <- list(sprintf("g%04d", seq_len(G)), meta$profile)
  list(counts = cnt, meta = meta, panel = stats::setNames(rownames(cnt)[1:10], rownames(cnt)[1:10]), truth = mean(gd))
}

theta_of <- function(pb, pc) mean(donor_contrasts(induction(logcpm_by_lineage(pb, pc)$Y, pb$meta, pb$panel), MONO, NK)$delta)
fixed_of <- function(pb, offset) {
  nm <- logcpm_by_lineage(pb, 2)
  Y <- logcpm_fixed(pb$counts, stats::setNames(nm$norm$eff_lib_size, nm$norm$profile)[colnames(pb$counts)], offset)
  mean(donor_contrasts(induction(Y, pb$meta, pb$panel), MONO, NK)$delta)
}

s1 <- simulate()
f1 <- fit_cm(s1, s1$panel, "ctrl", "stim")
expect("count model recovers gamma = 1 (8 donors, unequal libraries)", abs(f1$Gamma - 1) < 0.15, f1$Gamma)
expect("log-expression theta recovers gamma = 1 at high counts", abs(theta_of(s1, 2) - 1) < 0.15, theta_of(s1, 2))
expect("design rank equals columns and resid df = 2n - 2", f1$diag$rank == f1$diag$n_coef && f1$diag$resid_df == 14, c(f1$diag$rank, f1$diag$resid_df))

s0 <- simulate(gamma = 0, seed = 2)
f0 <- fit_cm(s0, s0$panel, "ctrl", "stim")
expect("null interaction: count model near 0", abs(f0$Gamma) < 0.15, f0$Gamma)
expect("null interaction: theta near 0", abs(theta_of(s0, 2)) < 0.15, theta_of(s0, 2))

sh <- simulate(gamma = 1, gamma_sd = 0.8, seed = 3, n = 12)
fh <- fit_cm(sh, sh$panel, "ctrl", "stim")
expect("heterogeneous donors: count model within 0.35 of mean donor gamma", abs(fh$Gamma - sh$truth) < 0.35, c(fh$Gamma, sh$truth))
expect("heterogeneous donors: theta within 0.35 of mean donor gamma", abs(theta_of(sh, 2) - sh$truth) < 0.35, c(theta_of(sh, 2), sh$truth))

sl <- simulate(gamma = 0, seed = 4, lib = c(mono = 4e6, nk = 1e5), base_panel = 1)
tl2 <- theta_of(sl, 2); tl05 <- theta_of(sl, 0.5); fl <- fit_cm(sl, sl$panel, "ctrl", "stim", force = TRUE)
expect("low-count NK libraries: prior 2 inflates theta above prior 0.5 (regularisation attenuates NK induction)", tl2 > tl05 && tl2 > 0.2, c(tl2, tl05))
expect("low-count NK libraries: count model less biased than prior-2 theta", abs(fl$Gamma) < abs(tl2), c(fl$Gamma, tl2))
expect("fixed offset log2(CPM+1) differs from prior 2 when libraries are unequal", abs(fixed_of(sl, 1) - tl2) > 0.05, c(fixed_of(sl, 1), tl2))

sc <- s1; k <- !(sc$meta$lineage == MONO & sc$meta$cond == "ctrl")
sc <- list(counts = sc$counts[, k], meta = sc$meta[k, ], panel = sc$panel)
e <- tryCatch(fit_cm(sc, sc$panel, "ctrl", "stim"), not_estimable = function(e) "not_estimable", error = function(e) conditionMessage(e))
expect("confounded design (no monocyte controls) fails as not estimable", identical(e, "not_estimable"), e)

sa <- s1; drop <- sa$meta$donor == "D01" & sa$meta$lineage == NK & sa$meta$cond == "stim"
sa <- list(counts = sa$counts[, !drop], meta = sa$meta[!drop, ], panel = sa$panel)
da <- donor_contrasts(induction(logcpm_by_lineage(sa, 2)$Y, sa$meta, sa$panel), MONO, NK)
expect("absent group drops that donor and only that donor", nrow(da) == 7 && !"D01" %in% da$donor, nrow(da))

b <- boot_cm(s1, s1$panel, "ctrl", "stim", 8)
expect("cluster bootstrap with relabelled duplicate donors fits every resample", all(is.finite(b)), b)

d <- c(0.5, 1, -0.2, 0.8)
expect("ci_t matches t.test", isTRUE(all.equal(ci_t(d), as.numeric(stats::t.test(d)$conf.int))), ci_t(d))
expect("signflip_p one-sided on all-positive n = 4 equals 1/16", abs(signflip_p(c(1, 2, 3, 4)) - 1 / 16) < 1e-12, signflip_p(c(1, 2, 3, 4)))

r <- do.call(rbind, res)
print(r, right = FALSE)
dir.create("results/synthesis/counts", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(r, "results/synthesis/counts/synthetic_tests.csv", row.names = FALSE)
if (!all(r$pass)) stop("synthetic tests failed", call. = FALSE)
