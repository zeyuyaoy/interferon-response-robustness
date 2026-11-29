gh_nodes <- function(n) {
  i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- sqrt(i); J[cbind(i + 1, i)] <- sqrt(i)
  e <- eigen(J, symmetric = TRUE); list(x = e$values, w = e$vectors[1, ]^2)
}
GH <- gh_nodes(15)

nb_lp <- function(y, mu, phi) {
  s <- 1 / phi
  lgamma(y + s) - lgamma(s) - lgamma(y + 1) + s * log(s / (s + mu)) + y * log(mu / (s + mu))
}

nbln_loglik <- function(par, y, lE, X = NULL) {
  a <- if (is.null(X)) par[1] else as.vector(X %*% par[seq_len(ncol(X))])
  k <- if (is.null(X)) 1 else ncol(X)
  sb <- exp(par[k + 1]); phi <- exp(par[k + 2])
  eta0 <- a + lE
  b <- rep(0, nrow(y))
  for (it in 1:30) {
    mu <- exp(eta0 + b)
    g1 <- rowSums((y - mu) / (1 + phi * mu)) - b / sb^2
    g2 <- -rowSums(mu * (1 + phi * y) / (1 + phi * mu)^2) - 1 / sb^2
    step <- g1 / g2
    b <- b - step
    if (max(abs(step)) < 1e-8) break
  }
  s <- 1 / sqrt(-g2)
  ll <- sapply(seq_along(GH$x), function(j) {
    bj <- b + s * GH$x[j]
    rowSums(nb_lp(y, exp(eta0 + bj), phi)) + stats::dnorm(bj, 0, sb, log = TRUE) + GH$x[j]^2 / 2
  })
  m <- apply(ll, 1, max)
  sum(m + log(as.vector(exp(ll - m) %*% GH$w)) + log(s) + 0.5 * log(2 * pi))
}

fit_nbln <- function(y, E, X = NULL) {
  y <- as.matrix(y); lE <- log(as.matrix(E))
  a0 <- log(sum(y) / sum(exp(lE)))
  r <- log((rowSums(y) + 0.5) / rowSums(exp(lE)))
  sb0 <- max(stats::sd(r), 0.05)
  k <- if (is.null(X)) 1 else ncol(X)
  start <- c(if (is.null(X)) a0 else c(a0, rep(0, k - 1)), log(sb0), log(0.05))
  lo <- c(rep(-Inf, k), log(1e-3), log(1e-6)); hi <- c(rep(Inf, k), log(5), log(10))
  f <- function(p) { v <- -nbln_loglik(p, y, lE, X); if (!is.finite(v)) 1e12 else v }
  o <- tryCatch(stats::optim(start, f, method = "L-BFGS-B", lower = lo, upper = hi), error = function(e) NULL)
  if (is.null(o)) return(c(alpha = NA, sigma_b = NA, phi = NA, conv = NA, boundary = NA, loglik = NA))
  c(alpha = o$par[1], sigma_b = exp(o$par[k + 1]), phi = exp(o$par[k + 2]), conv = o$convergence, boundary = exp(o$par[k + 1]) < 0.01, loglik = -o$value)
}

expo_score <- function(y, E, q = 1, c = 0.5) colMeans(log2((y + c) / (q * rep(E, each = nrow(y))) * 1e6))

conv_pair <- function(b, s, b1, b2, s1, s2) {
  c(C_obs = lg(stats::var(b), stats::var(s)), C_shared = lgc(stats::cov(b1, b2), stats::cov(s1, s2)),
    var_B = stats::var(b), var_S = stats::var(s), K_B = stats::cov(b1, b2), K_S = stats::cov(s1, s2),
    noise_B = stats::var(b1 - b2) / 4, noise_S = stats::var(s1 - s2) / 4)
}
