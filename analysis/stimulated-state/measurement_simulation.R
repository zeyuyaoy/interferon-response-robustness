source("analysis/stimulated-state/utils_gse181897.R")
source("analysis/stimulated-state/utils_measurement.R")
suppressPackageStartupMessages(library(parallel))
OUT <- "results/stimulated-state/measurement"
wr <- function(df, name) utils::write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
REPS <- 100L; CORES <- 10L
RNGkind("L'Ecuyer-CMRG")
NZB <- norm_set(union(D10, D10G), c("C", "B", "G"))
PANEL <- intersect(CORE, rownames(NZB$Y))
FITS <- readRDS(file.path(OUT, "e3_fits.rds")); fit <- function(k) { f <- FITS[[k]]; stopifnot(!is.null(f)); f }
expo <- function(p) { nf <- NZB$nf[p]; cbind(M$lib1[match(p, M$profile)] * nf, M$lib2[match(p, M$profile)] * nf) }

setup <- function(L) {
  f <- fit(paste("panel_10 B", L))
  pC <- prof(D10, L, "C"); pS <- prof(D10, L, "B")
  EC <- expo(pC); ES <- expo(pS)
  a <- log((H1[PANEL, pC] + 0.5) / rep(EC[, 1], each = length(PANEL))); b <- log((H2[PANEL, pC] + 0.5) / rep(EC[, 2], each = length(PANEL)))
  K <- stats::cov(t(a), t(b)); K <- (K + t(K)) / 2
  diag(K) <- pmax(diag(K), 1e-4); R <- stats::cov2cor(K)
  R <- 0.5 * R + 0.5 * diag(length(PANEL))
  e <- eigen(R, symmetric = TRUE); R <- e$vectors %*% diag(pmax(e$values, 1e-3)) %*% t(e$vectors); R <- stats::cov2cor(R)
  nc <- cbind(A$meta$n_cells[match(paste0(pC, "|1"), A$meta$profile)], A$meta$n_cells[match(paste0(pC, "|2"), A$meta$profile)])
  ncS <- cbind(A$meta$n_cells[match(paste0(pS, "|1"), A$meta$profile)], A$meta$n_cells[match(paste0(pS, "|2"), A$meta$profile)])
  list(L = L, fC = f$C, fS = f$S, EC = EC, ES = ES, R = R, chol = chol(R), nC = nc, nS = ncS,
       yC1 = H1[PANEL, pC], yC2 = H2[PANEL, pC], yCf = H1[PANEL, pC] + H2[PANEL, pC])
}

gen_counts <- function(E, alpha, beff, phi, eps = NULL) {
  n <- nrow(E); g <- length(alpha)
  out <- lapply(1:2, function(h) {
    eta <- outer(alpha, rep(1, n)) + t(beff) + log(rep(E[, h], each = g)) + (if (is.null(eps)) 0 else eps[[h]])
    mu <- exp(eta)
    if (is.null(phi)) matrix(stats::rpois(length(mu), mu), g) else matrix(stats::rnbinom(length(mu), mu = mu, size = rep(1 / phi, n)), g)
  })
  out
}

simulate <- function(s, scen) {
  n <- nrow(s$EC); g <- length(PANEL)
  sC <- s$fC[, "sigma_b"]; aC <- s$fC[, "alpha"]; aS <- s$fS[, "alpha"]; pC <- s$fC[, "phi"]; pS <- s$fS[, "phi"]
  z <- matrix(stats::rnorm(n * g), n) %*% s$chol
  if (scen == "G1") z <- ((matrix(stats::rgamma(n * g, 2, 1), n) - 2) / sqrt(2)) %*% s$chol
  bC <- t(t(z) * sC)
  k <- c(N0 = 1, R4 = 1 / 4, R1 = 1 / sqrt(2), I1 = sqrt(2))[scen]; if (is.na(k)) k <- 1
  bS <- bC * k
  EC <- s$EC * if (scen == "NS") 0.5 else 1
  ES <- s$ES * if (scen == "NL") 0.5 else 1
  truth <- log2(sum(sC^2) / sum((k * sC)^2))
  if (scen == "G2") {
    t0C <- pC * stats::median(s$nC); t0S <- pS * stats::median(s$nS)
    epsf <- function(t0, nn) lapply(1:2, function(h) matrix(stats::rnorm(g * n, 0, sqrt(rep(t0, n) / rep(nn[, h], each = g))), g))
    yC <- gen_counts(EC, aC, bC, NULL, epsf(t0C, s$nC)); yS <- gen_counts(ES, aS, bS, NULL, epsf(t0S, s$nS))
  } else if (scen == "G3") {
    yC <- list(s$yC1, s$yC2)
    rateC <- log((s$yCf + 0.5) / rep(rowSums(s$EC), each = g))
    shift <- aS - rowMeans(rateC)
    yS <- lapply(1:2, function(h) matrix(stats::rnbinom(g * n, mu = exp(rateC + shift) * rep(ES[, h], each = g), size = rep(1 / pS, n)), g))
    lat <- apply(rateC, 1, stats::var)
    truth <- log2(sum(sC^2) / sum(lat))
  } else if (scen == "NU") {
    u <- stats::rnorm(n, 0, sqrt(mean(sC^2)))
    yC <- gen_counts(EC, aC, bC + u, pC); yS <- gen_counts(ES, aS, bS, pS)
  } else {
    yC <- gen_counts(EC, aC, bC, pC); yS <- gen_counts(ES, aS, bS, pS)
  }
  list(yC = yC, yS = yS, EC = EC, ES = ES, truth = truth)
}

procedures <- function(d, do_e3 = TRUE) {
  pr2 <- function(y, E) colMeans(log2(t((t(y) + 2 * E / mean(E)) / E) * 1e6))
  b <- pr2(d$yC[[1]] + d$yC[[2]], d$EC[, 1] + d$EC[, 2]); s <- pr2(d$yS[[1]] + d$yS[[2]], d$ES[, 1] + d$ES[, 2])
  b1 <- pr2(d$yC[[1]], d$EC[, 1]); b2 <- pr2(d$yC[[2]], d$EC[, 2]); s1 <- pr2(d$yS[[1]], d$ES[, 1]); s2 <- pr2(d$yS[[2]], d$ES[, 2])
  v2 <- conv_pair(b, s, b1, b2, s1, s2)
  rate <- t(t(cbind(d$yC[[1]], d$yC[[2]])) / c(d$EC[, 1], d$EC[, 2]))
  ce <- apply(rate, 1, stats::median) * mean(d$EC)
  q <- pmin(1, ce / pmax(apply(cbind(d$yS[[1]], d$yS[[2]]), 1, stats::median), 1e-9))
  ok <- ce >= 2
  e2 <- NA
  if (sum(ok) >= 6) {
    z <- lapply(d$yS, function(y) matrix(stats::rbinom(sum(ok) * ncol(y), y[ok, ], q[ok]), sum(ok)))
    sc <- function(y, E, qq) colMeans(log2((y + 0.5) / (qq * rep(E, each = nrow(y))) * 1e6))
    e2 <- lg(stats::var(sc(d$yC[[1]][ok, ] + d$yC[[2]][ok, ], d$EC[, 1] + d$EC[, 2], 1)), stats::var(sc(z[[1]] + z[[2]], d$ES[, 1] + d$ES[, 2], q[ok])))
  }
  e3 <- c(C_count_sum = NA, boundary = NA)
  if (do_e3) {
    fc <- t(sapply(seq_along(PANEL), function(i) fit_nbln(cbind(d$yC[[1]][i, ], d$yC[[2]][i, ]), d$EC)))
    fs <- t(sapply(seq_along(PANEL), function(i) fit_nbln(cbind(d$yS[[1]][i, ], d$yS[[2]][i, ]), d$ES)))
    e3 <- c(C_count_sum = log2(sum(fc[, "sigma_b"]^2) / sum(fs[, "sigma_b"]^2)), boundary = sum(fc[, "boundary"] == 1 | fs[, "boundary"] == 1))
  }
  c(truth = d$truth, C_obs_v2 = v2[["C_obs"]], C_shared = v2[["C_shared"]], C_obs_E2 = e2, e3)
}

SCEN <- c(N0 = "latent variance unchanged", R4 = "latent variance /16 (true C = 4)", R1 = "latent variance /2 (true C = 1)", I1 = "latent variance x2 (true C = -1)",
          NL = "N0 + stimulated libraries halved", NS = "N0 + control libraries halved (sparse controls)", G1 = "N0, gamma (skewed) donor effects",
          G2 = "N0, Poisson-lognormal partition noise ~ 1/n_cells (misspecified for E3)", G3 = "nonparametric: observed control halves; stimulated rates = each donor's own control rate x gene fold",
          NU = "N0 + control-only shared sample effect (variance = mean control sigma_b^2); latent X unchanged")
RAW <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  s <- setup(L)
  do.call(rbind, lapply(names(SCEN), function(sc) {
    r <- do.call(rbind, mclapply(seq_len(REPS), function(i) { set.seed(SEED + 7919L * i + match(sc, names(SCEN)) + if (L == "nk") 1e5 else 0); procedures(simulate(s, sc)) }, mc.cores = CORES, mc.set.seed = FALSE))
    data.frame(lineage = L, scenario = sc, rep = seq_len(REPS), r)
  }))
}))
wr(RAW, "e4_simulation_replicates")
SUM <- do.call(rbind, lapply(split(RAW, ~ lineage + scenario, drop = TRUE), function(z) {
  f <- function(v) c(median = stats::median(v, na.rm = TRUE), lo = qs(v)[1], hi = qs(v)[2], failed = mean(!is.finite(v)))
  t0 <- stats::median(z$truth)
  data.frame(lineage = z$lineage[1], scenario = z$scenario[1], label = SCEN[z$scenario[1]], truth_C_latent = t0,
             C_obs_v2_median = f(z$C_obs_v2)[1], C_obs_v2_lo = f(z$C_obs_v2)[2], C_obs_v2_hi = f(z$C_obs_v2)[3],
             C_shared_median = f(z$C_shared)[1], C_shared_undefined = f(z$C_shared)[4],
             C_obs_E2_median = f(z$C_obs_E2)[1], C_obs_E2_lo = f(z$C_obs_E2)[2], C_obs_E2_hi = f(z$C_obs_E2)[3], E2_failed = f(z$C_obs_E2)[4],
             C_count_median = f(z$C_count_sum)[1], C_count_lo = f(z$C_count_sum)[2], C_count_hi = f(z$C_count_sum)[3], C_count_bias = f(z$C_count_sum)[1] - t0,
             C_count_gt1 = mean(z$C_count_sum > 1, na.rm = TRUE), E2_gt1 = mean(z$C_obs_E2 > 1, na.rm = TRUE), boundary_genes_mean = mean(z$boundary, na.rm = TRUE), row.names = NULL)
}))
gate <- do.call(rbind, lapply(c("mono", "nk"), function(L) {
  z <- SUM[SUM$lineage == L, ]; g <- function(sc, col) z[[col]][z$scenario == sc]
  e2_ok <- all(abs(sapply(c("N0", "G1", "G2"), g, "C_obs_E2_median")) <= 0.5) && abs(g("G3", "C_obs_E2_median")) <= 0.5 && g("R4", "C_obs_E2_median") > 1
  e3_ok <- all(abs(sapply(c("N0", "R1", "R4", "G1", "G2", "G3"), g, "C_count_bias")) <= 0.5) && g("I1", "C_count_median") < 0 && g("N0", "C_count_gt1") <= 0.10
  data.frame(lineage = L, E2_gate = e2_ok, E3_gate = e3_ok)
}))
wr(SUM, "e4_simulation_summary"); wr(gate, "e4_gates")
print(SUM[, c("lineage", "scenario", "truth_C_latent", "C_obs_v2_median", "C_shared_median", "C_obs_E2_median", "C_count_median", "C_count_bias", "C_count_gt1")]); print(gate)
