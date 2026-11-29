source("analysis/shared/utils_estimation.R"); source("analysis/shared/utils_pipeline.R")
OUT <- "results/sbs2026/stats"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
out <- function(df, name) utils::write.csv(data.frame(df, label = "exploratory_post_hoc"), file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
SEED <- 20261126; NREP <- 200; N <- 12; G <- 10; PHI <- 0.05
meta <- expand.grid(cond = c("ctrl", "stim"), lineage = c(MONO, NK), donor = sprintf("D%02d", seq_len(N)), stringsAsFactors = FALSE)
meta$profile <- paste(meta$donor, meta$lineage, meta$cond, sep = "|")
block <- factor(paste(meta$donor, meta$lineage)); s <- as.numeric(meta$cond == "stim"); mono <- as.numeric(meta$lineage == MONO)
XU <- cbind(stats::model.matrix(~ 0 + block), stim = s, stim_mono = s * mono)
XP <- cbind(stats::model.matrix(~ 0 + block), stats::model.matrix(~ 0 + factor(meta$donor)) * s, stim_mono = s * mono)
mloc <- function(x) { L <- stats::median(x); for (i in 1:100) { r <- x - L; L2 <- L + sum(tanh(r / 2)) / sum(0.5 / cosh(r / 2)^2); if (abs(L2 - L) < 1e-10) break; L <- L2 }; L }

scen <- list(
  S1_homogeneous_equal_deep = list(b = function() rep(2, N), dl = function(b) stats::rnorm(N, 0.1, 0.15), lib = function() rep(5e7, 4 * N), base = 1e-4),
  S2_heterogeneous_induction_indep_delta = list(b = function() seq(-0.3, 6, length.out = N), dl = function(b) stats::rnorm(N, 0.1, 0.15), lib = function() rep(5e7, 4 * N), base = 1e-4),
  S3_heterogeneous_outlier_high_induction = list(b = function() seq(-0.3, 6, length.out = N), dl = function(b) { x <- stats::rnorm(N, 0.17, 0.15); x[N] <- -0.65; x }, lib = function() rep(5e7, 4 * N), base = 1e-4),
  S4_delta_decreases_with_induction = list(b = function() seq(-0.3, 6, length.out = N), dl = function(b) 0.35 - 0.08 * b + stats::rnorm(N, 0, 0.1), lib = function() rep(5e7, 4 * N), base = 1e-4),
  S5_homogeneous_unequal_libs_deep = list(b = function() rep(2, N), dl = function(b) stats::rnorm(N, 0.1, 0.15),
                                          lib = function() { l <- exp(stats::rnorm(N, log(4e7), 0.8)); as.vector(rbind(l, l / 8, l / 5, l / 40)) }, base = 1e-4),
  S6_homogeneous_unequal_libs_shallow = list(b = function() rep(2, N), dl = function(b) stats::rnorm(N, 0.1, 0.15),
                                             lib = function() { l <- exp(stats::rnorm(N, log(4e6), 0.8)); as.vector(rbind(l, l / 8, l / 5, l / 40)) }, base = 2e-6),
  S7_heterogeneous_outlier_unequal_libs = list(b = function() seq(-0.3, 6, length.out = N), dl = function(b) { x <- stats::rnorm(N, 0.17, 0.15); x[N] <- -0.65; x },
                                               lib = function() { l <- exp(stats::rnorm(N, log(4e7), 0.8)); as.vector(rbind(l, l / 8, l / 5, l / 40)) }, base = 1e-4))
set.seed(SEED)
res <- list()
for (nm in names(scen)) {
  sc <- scen[[nm]]
  for (r in seq_len(NREP)) {
    b <- sc$b(); dl <- sc$dl(b); lib <- sc$lib(); bg <- stats::rnorm(G, 0, 0.5); kg <- stats::runif(G, 0.5, 1.5)
    di <- match(meta$donor, sprintf("D%02d", seq_len(N)))
    a <- matrix(stats::rnorm(G * 2 * N, 0, 0.3), G, 2 * N)[, match(paste(meta$donor, meta$lineage), unique(paste(meta$donor, meta$lineage)))]
    eta <- log(sc$base) + a + outer(bg, s) * log(2) + log(2) * outer(kg, s * b[di]) + matrix(log(2) * s * mono * dl[di], G, nrow(meta), byrow = TRUE)
    mu <- t(t(exp(eta)) * lib)
    y <- matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / PHI), G)
    off <- matrix(log(lib), G, nrow(meta), byrow = TRUE)
    gU <- mean(edgeR::glmFit(y, XU, dispersion = PHI, offset = off)$coefficients[, "stim_mono"]) / log(2)
    gP <- mean(edgeR::glmFit(y, XP, dispersion = PHI, offset = off)$coefficients[, "stim_mono"]) / log(2)
    Y <- matrix(NA_real_, G, nrow(meta))
    for (L in c(MONO, NK)) { j <- meta$lineage == L; Y[, j] <- logcpm_hand(y[, j, drop = FALSE], lib[j], 2 / mean(lib[j])) }
    dimnames(Y) <- list(paste0("g", seq_len(G)), meta$profile)
    th <- mean(donor_contrasts(induction(Y, meta, rownames(Y)), MONO, NK)$delta)
    U <- lapply(c(MONO, NK), function(L) sapply(seq_len(N), function(i) { p <- function(c) which(meta$donor == sprintf("D%02d", i) & meta$lineage == L & meta$cond == c); log((y[, p("stim")] + 0.5) / lib[p("stim")]) - log((y[, p("ctrl")] + 0.5) / lib[p("ctrl")]) }))
    gM <- mean(sapply(seq_len(G), function(g) mloc(U[[1]][g, ]) - mloc(U[[2]][g, ]))) / log(2)
    res[[length(res) + 1]] <- data.frame(scenario = nm, rep = r, true_mean_delta = mean(dl), true_median_delta = stats::median(dl), theta_prior2 = th,
                                         Gamma_NB_unpaired = gU, Gamma_NB_paired = gP, logistic_M_unpaired = gM)
  }
}
res <- do.call(rbind, res)
sm <- do.call(rbind, lapply(split(res, res$scenario), function(z) data.frame(scenario = z$scenario[1], reps = nrow(z), true_mean_delta = mean(z$true_mean_delta), true_median_delta = mean(z$true_median_delta),
  theta_mean = mean(z$theta_prior2), Gamma_unpaired_mean = mean(z$Gamma_NB_unpaired), Gamma_paired_mean = mean(z$Gamma_NB_paired), logistic_M_mean = mean(z$logistic_M_unpaired),
  bias_theta = mean(z$theta_prior2 - z$true_mean_delta), bias_Gamma_unpaired = mean(z$Gamma_NB_unpaired - z$true_mean_delta), bias_Gamma_paired = mean(z$Gamma_NB_paired - z$true_mean_delta),
  mean_gap_Gamma_minus_theta = mean(z$Gamma_NB_unpaired - z$theta_prior2), sd_gap = stats::sd(z$Gamma_NB_unpaired - z$theta_prior2),
  sd_theta = stats::sd(z$theta_prior2), sd_Gamma_unpaired = stats::sd(z$Gamma_NB_unpaired))))
out(sm[match(names(scen), sm$scenario), ], "c_simulation_summary")
print(sm[match(names(scen), sm$scenario), c(1, 3, 5:8, 12, 13)], digits = 3)
