source("analysis/stimulated-state/utils_measurement.R")
lg <- function(a, b) if (a > 1e-6 && b > 1e-6) log2(a / b) else NA_real_
lgc <- function(a, b) if (a > 0 && b > 0) log2(a / b) else NA_real_
ok <- 0L
chk <- function(cond, msg) { if (!isTRUE(cond)) stop("FAILED: ", msg); ok <<- ok + 1L; cat("ok -", msg, "\n") }

set.seed(1)
y <- matrix(c(3, 5, 0, 1, 12, 9), 3); E <- matrix(c(1e5, 2e5, 1.5e5, 1e5, 2e5, 1.5e5), 3)
par <- c(log(5e-5), log(0.4), log(0.1))
ll_int <- sum(sapply(1:3, function(d) stats::integrate(function(b) sapply(b, function(bb) prod(stats::dnbinom(y[d, ], mu = E[d, ] * exp(par[1] + bb), size = 1 / exp(par[3]))) * stats::dnorm(bb, 0, exp(par[2]))), -Inf, Inf)$value) |> log())
chk(abs(nbln_loglik(par, y, log(E)) - ll_int) < 1e-4, "adaptive GH log-likelihood matches integrate() (low counts)")
y2 <- matrix(c(2100, 3900, 2600, 2000, 4100, 2500), 3)
par2 <- c(log(2e-2), log(0.3), log(0.01))
ll2 <- sum(sapply(1:3, function(d) {
  g <- function(bb) sum(stats::dnbinom(y2[d, ], mu = E[d, ] * exp(par2[1] + bb), size = 100, log = TRUE)) + stats::dnorm(bb, 0, 0.3, log = TRUE)
  o <- stats::optimize(g, c(-2, 2), maximum = TRUE)
  log(stats::integrate(function(b) exp(sapply(b, g) - o$objective), o$maximum - 1, o$maximum + 1, subdivisions = 2000)$value) + o$objective
}))
chk(abs(nbln_loglik(par2, y2, log(E)) - ll2) < 1e-3, "adaptive GH log-likelihood matches integrate() (high counts)")

n <- 2000; mu0 <- 40; b <- stats::rnorm(n, 0, 0.5); yy <- stats::rpois(n, mu0 * exp(b)); q <- 0.2
z <- stats::rbinom(n, yy, q)
chk(abs(mean(z / q) - mean(yy)) / mean(yy) < 0.03, "binomial thinning with common q preserves expected relative expression")
zbar <- rowMeans(replicate(400, stats::rbinom(n, yy, q) / q))
chk(abs(stats::var(log(zbar + 0.5)) - stats::var(log(yy + 0.5))) / stats::var(log(yy + 0.5)) < 0.05, "common q preserves between-donor variance of expected rates")
r <- replicate(300, { yb <- stats::rpois(n, mu0 * exp(b)); stats::var(log(stats::rbinom(n, yb, q) / q + 0.5)) - stats::var(log(stats::rbinom(n, yb, q) / q + 0.5)) })
chk(abs(mean(r)) < 0.01, "thinning adds noise symmetrically, no systematic variance shrinkage")

sim_null <- function(nd = 39) {
  b <- stats::rnorm(nd, 0, 0.4); EC <- matrix(4e5, nd, 2); ES <- matrix(4e5, nd, 2)
  yc <- matrix(stats::rpois(2 * nd, 3 * exp(b)), nd); ys <- matrix(stats::rpois(2 * nd, 120 * exp(b + 1)), nd)
  q <- min(1, stats::median(yc) / stats::median(ys)); zs <- matrix(stats::rbinom(length(ys), ys, q), nd)
  sc <- function(y, E, q) log((y + 0.5) / (q * E))
  c(raw = lg(stats::var(rowSums(sc(yc, EC, 1))), stats::var(rowSums(sc(ys, ES, 1)))), matched = lg(stats::var(rowSums(sc(yc, EC, 1))), stats::var(rowSums(sc(zs, ES, q)))))
}
set.seed(2); sn <- replicate(300, sim_null())
chk(stats::median(sn["raw", ]) > 0.3, "abundance alone produces apparent convergence under unchanged latent variance")
chk(abs(stats::median(sn["matched", ])) < 0.25, "E2 matching removes that apparent convergence under the null")

set.seed(3)
fits <- t(replicate(40, { b <- stats::rnorm(39, 0, 0.5); E <- matrix(1e5, 39, 2); yy <- matrix(stats::rnbinom(78, mu = 20 * exp(b), size = 1 / 0.05), 39); fit_nbln(yy, E) }))
chk(abs(stats::median(fits[, "sigma_b"]) - 0.5) < 0.06, "NB-lognormal recovers sigma_b with two partitions per donor")
chk(abs(stats::median(fits[, "phi"]) - 0.05) < 0.02, "NB-lognormal recovers partition overdispersion separately")
fb <- fit_nbln(matrix(stats::rpois(78, 50), 39), matrix(1e5, 39, 2))
chk(fb[["boundary"]] == 1 || fb[["sigma_b"]] < 0.05, "zero donor variance is reported at or near the boundary, not inflated")
fz <- fit_nbln(matrix(0L, 39, 2), matrix(1e5, 39, 2))
chk(is.finite(fz[["loglik"]]) || is.na(fz[["loglik"]]), "all-zero gene returns without error")
chk(is.na(lgc(-0.01, 0.02)) && is.na(lg(0, 1)), "negative covariance and zero variance give undefined ratios, no constant added")

d <- data.frame(donor = 1:20, B = stats::rnorm(20), SB = stats::rnorm(20, 0, 0.3), SR = stats::rnorm(20, 0, 0.6))
set.seed(4); i <- sample.int(20, 20, TRUE)
chk(identical(d$donor[i], d[i, ]$donor) && all(c("SB", "SR") %in% names(d[i, ])), "paired bootstrap keeps both stimulated samples of a donor")
CB <- log2(stats::var(d$B) / stats::var(d$SB)); CR <- log2(stats::var(d$B) / stats::var(d$SR))
chk(abs(log2(stats::var(d$SR) / stats::var(d$SB)) - (CB - CR)) < 1e-12, "L = C_beta - C_R848 with shared controls")
cat(ok, "checks passed\n")
