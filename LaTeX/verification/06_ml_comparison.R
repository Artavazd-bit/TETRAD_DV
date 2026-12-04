# Monte Carlo comparison with normal-theory ML (own implementation, base R optim):
#  - n * var(phi2_ML) vs the bound of 05_efficiency.R
#  - chi-square difference test (phi fixed at 1) vs Wald tests based on the tetrad
#    ratio and on the optimally weighted elementary ratios.
source("tr_funs.R")
cat("== 06 ML comparison ==\n")
jac <- function(f, x, h = 1e-6) sapply(seq_along(x), function(i) { e <- rep(0, length(x)); e[i] <- h; (f(x + e) - f(x - e)) / (2 * h) })

fit_ml <- function(S, p1, start, fix_phi = NULL) {
  p <- ncol(S); i1 <- 1:p1; i2 <- (p1 + 1):p
  unpack <- function(par) {
    lam <- par[1:p]; th <- par[(p + 1):(2 * p)]
    phi <- if (is.null(fix_phi)) par[2 * p + 1] else fix_phi
    L <- matrix(0, p, 2); L[i1, 1] <- lam[i1]; L[i2, 2] <- lam[i2]
    Phi <- matrix(c(1, phi, phi, 1), 2)
    list(L = L, Phi = Phi, th = th, Sigma = L %*% Phi %*% t(L) + diag(th))
  }
  fn <- function(par) {
    m <- unpack(par)
    ch <- tryCatch(chol(m$Sigma), error = function(e) NULL)   # NULL if Sigma is not p.d.
    if (is.null(ch)) return(1e10)
    2 * sum(log(diag(ch))) + sum(chol2inv(ch) * S)
  }
  gr <- function(par) {
    m <- unpack(par); Si <- solve(m$Sigma); A <- Si - Si %*% S %*% Si
    dL <- 2 * A %*% m$L %*% m$Phi
    g <- c(dL[i1, 1], dL[i2, 2], diag(A))
    if (is.null(fix_phi)) g <- c(g, 2 * (t(m$L) %*% A %*% m$L)[1, 2])
    g
  }
  o <- optim(start, fn, gr, method = "BFGS", control = list(maxit = 1000, reltol = 1e-14))
  Fmin <- o$value - as.numeric(determinant(S, logarithm = TRUE)$modulus) - p
  list(par = o$par, F = Fmin, conv = o$convergence)
}

elem_ratios_S <- function(S, p1) {
  p <- ncol(S); i1 <- 1:p1; i2 <- (p1 + 1):p; out <- c()
  for (a in i1) for (b in i1) if (a < b) for (c in i2) for (d in i2) if (c < d)
    out <- c(out, S[a, c] * S[b, d] / (S[a, b] * S[c, d]), S[a, d] * S[b, c] / (S[a, b] * S[c, d]))
  out
}

sim <- function(l1, l2, th, phi, n, reps, seed = 6) {
  set.seed(seed)
  p1 <- length(l1); p <- p1 + length(l2)
  Sg <- pop_sigma(l1, l2, phi, th)
  Q0 <- jac(function(v) elem_ratios_S(vec2sym(v, p), p1), Sg[lower.tri(Sg)])
  qrq <- qr(t(Q0), tol = 1e-8); keep <- qrq$pivot[1:qrq$rank]      # fixed nonredundant subset
  res <- matrix(NA_real_, reps, 9)
  for (r in 1:reps) {
    X <- matrix(rnorm(n * p), n) %*% chol(Sg)
    S <- cov(X) * (n - 1) / n
    f2 <- fit_ml(S, p1, c(l1, l2, th, phi))
    f1 <- fit_ml(S, p1, c(l1, l2, th), fix_phi = 1)
    Td <- n * (f1$F - f2$F)
    tr <- tr_se(X, p1)
    # optimally weighted elementary ratios, plug-in normal-theory weights
    Qs <- jac(function(v) elem_ratios_S(vec2sym(v, p), p1), S[lower.tri(S)])[keep, ]
    Gam <- Qs %*% omega_nt(S) %*% t(Qs); Gi <- solve(Gam)
    w <- rowSums(Gi) / sum(Gi)
    phi2w <- sum(w * elem_ratios_S(S, p1)[keep]); sew <- sqrt(1 / sum(Gi) / n)
    res[r, ] <- c(f2$par[2 * p + 1], Td, tr$rho2, tr$se, phi2w, sew, f2$conv, f1$conv, 0)
  }
  ok <- res[, 7] == 0 & res[, 8] == 0
  res <- res[ok, ]
  phiml <- res[, 1]; Td <- res[, 2]; ztr <- (res[, 3] - 1) / res[, 4]; zw <- (res[, 5] - 1) / res[, 6]
  cat(sprintf("\nphi=%.2f n=%d reps=%d (converged %d)\n", phi, n, reps, sum(ok)))
  cat(sprintf("  n*var: phi2_ML=%.4f | tetrad ratio=%.4f | optimally weighted ratios=%.4f | ratio var(ML)/var(TR)=%.3f\n",
              n * var(phiml^2), n * var(res[, 3]), n * var(res[, 5]), var(phiml^2) / var(res[, 3])))
  cat(sprintf("  cor(phi2_ML, optimal-weight estimate)=%.4f | cor(phi2_ML, tetrad ratio)=%.4f\n",
              cor(phiml^2, res[, 5]), cor(phiml^2, res[, 3])))
  if (phi == 1) {
    cat(sprintf("  H0: mean(Td)=%.3f (chi2_1: 1) | P(Td > 3.841)=%.4f | P(phi_ML>1)=%.3f | cor(Td, z_opt^2)=%.4f | cor(Td, z_TR^2)=%.4f\n",
                mean(Td), mean(Td > qchisq(.95, 1)), mean(phiml > 1), cor(Td, zw^2), cor(Td, ztr^2)))
    for (a in c(0.05, 0.025)) cat(sprintf("  one-sided size at alpha=%.3f: LR (Td > chi2_{1,1-2a} & phi_ML<1)=%.4f | tetrad ratio=%.4f | optimal weights=%.4f\n",
        a, mean(Td > qchisq(1 - 2 * a, 1) & phiml < 1), mean(ztr < qnorm(a)), mean(zw < qnorm(a))))
  } else {
    for (a in c(0.05, 0.025)) cat(sprintf("  one-sided power at alpha=%.3f: LR=%.4f | tetrad ratio=%.4f | optimal weights=%.4f\n",
        a, mean(Td > qchisq(1 - 2 * a, 1) & phiml < 1), mean(ztr < qnorm(a)), mean(zw < qnorm(a))))
  }
}
thS <- c(.6, .5, .2, .6, .5, .2)
sim(rep(1, 3), rep(1, 3), thS, 1, 1000, 2000)
sim(rep(1, 3), rep(1, 3), thS, 0.97, 1000, 2000)       # local alternative, study design
le <- c(.9, .6, .3)
sim(le, le, 1 - c(le, le)^2, 1, 2000, 2000)
sim(le, le, 1 - c(le, le)^2, 0.9, 2000, 2000)
