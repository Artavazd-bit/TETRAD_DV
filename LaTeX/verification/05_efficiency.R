# Efficiency: equal-weight tetrad ratio vs optimally weighted elementary ratios vs
# minimum-distance / normal-theory ML bound for phi^2 (population calculations).
source("tr_funs.R")
suppressPackageStartupMessages(library(MASS))
cat("== 05 efficiency ==\n")
jac <- function(f, x, h = 1e-6) sapply(seq_along(x), function(i) { e <- rep(0, length(x)); e[i] <- h; (f(x + e) - f(x - e)) / (2 * h) })

elem_ratios <- function(v, p, p1) {
  S <- vec2sym(v, p); i1 <- 1:p1; i2 <- (p1 + 1):p; out <- c()
  for (a in i1) for (b in i1) if (a < b) for (c in i2) for (d in i2) if (c < d)
    out <- c(out, S[a, c] * S[b, d] / (S[a, b] * S[c, d]), S[a, d] * S[b, c] / (S[a, b] * S[c, d]))
  out
}
vech_full_nt <- function(Sigma) {               # NT acov of vech(S) incl. diagonal
  p <- ncol(Sigma); idx <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE); m <- nrow(idx)
  V <- matrix(0, m, m)
  for (u in 1:m) for (v in 1:m) {
    i <- idx[u, 1]; j <- idx[u, 2]; k <- idx[v, 1]; l <- idx[v, 2]
    V[u, v] <- Sigma[i, k] * Sigma[j, l] + Sigma[i, l] * Sigma[j, k]
  }
  V
}

eff <- function(label, l1, l2, th, phi) {
  p1 <- length(l1); p2 <- length(l2); p <- p1 + p2
  Sg <- pop_sigma(l1, l2, phi, th); v0 <- Sg[lower.tri(Sg)]
  Om <- omega_nt(Sg)
  g <- tetrad_ratio(Sg, p1)$grad
  om_tr <- drop(t(g) %*% Om %*% g)
  # (i) MD bound from off-diagonal elements only
  sig_off <- function(par) { S <- pop_sigma(par[1:p1], par[(p1 + 1):p], par[p + 1], th); S[lower.tri(S)] }
  D <- jac(sig_off, c(l1, l2, phi))
  b_off <- 4 * phi^2 * solve(t(D) %*% solve(Om, D))[p + 1, p + 1]
  # (ii) full-information NT bound (ML): all of vech(S), free unique variances
  sig_full <- function(par) { S <- pop_sigma(par[1:p1], par[(p1 + 1):p], par[p + 1], par[(p + 2):(2 * p + 1)]); S[lower.tri(S, diag = TRUE)] }
  Df <- jac(sig_full, c(l1, l2, phi, th))
  b_full <- 4 * phi^2 * solve(t(Df) %*% solve(vech_full_nt(Sg), Df))[p + 1, p + 1]
  # (iii) optimally weighted mean of the elementary ratios
  Q <- jac(function(v) elem_ratios(v, p, p1), v0)
  Gam <- Q %*% Om %*% t(Q)
  one <- rep(1, nrow(Q))
  b_w <- 1 / drop(t(one) %*% ginv(Gam, tol = 1e-9) %*% one)
  # nonredundant subset (pivoted QR on Q')
  qrq <- qr(t(Q), tol = 1e-8); keep <- qrq$pivot[1:qrq$rank]
  b_w2 <- 1 / sum(solve(Gam[keep, keep]))
  # equal weights on the elementary ratios (first-order equivalent of HTMT2^2)
  w_eq <- one / length(one); om_eq <- drop(t(w_eq) %*% Gam %*% w_eq)
  # tetrad-ratio weights reproduce om_tr
  wtr <- rep(combn(l1, 2, prod) %o% combn(l2, 2, prod), each = 2)   # order check below
  # g of rho2 must be an affine combination of the rows of Q
  res <- lm.fit(t(Q), g)$residuals
  # asymptotic robustness term: g' sigma = 0
  cat(sprintf("[%s] phi=%.2f | n*avar: tetrad ratio=%.5f | HTMT2^2-type equal weights=%.5f | optimal weights=%.5f (subset: %.5f) | MD off-diag bound=%.5f | NT ML bound (full S)=%.5f | ARE(TR vs ML)=%.4f | rank(Q)=%d | g in rowspace(Q): resid=%.1e | g'sigma=%.1e\n",
              label, phi, om_tr, om_eq, b_w, b_w2, b_off, b_full, b_full / om_tr, qrq$rank,
              max(abs(res)), sum(g * v0)))
  invisible(c(om_tr, b_full))
}

thS <- c(.6, .5, .2, .6, .5, .2)
for (phi in c(0.7, 0.8, 0.9, 0.95, 1)) eff("study design: loadings 1, uniq (.6,.5,.2)", rep(1, 3), rep(1, 3), thS, phi)
for (phi in c(0.8, 1)) eff("parallel: loadings .8, uniq .36", rep(.8, 3), rep(.8, 3), rep(.36, 6), phi)
for (phi in c(0.8, 1)) eff("unequal loadings (.9,.6,.3) std.", c(.9, .6, .3), c(.9, .6, .3), 1 - c(.9, .6, .3, .9, .6, .3)^2, phi)
for (phi in c(0.8, 1)) eff("p1=3,p2=4 unequal", c(.9, .5, .7), c(.4, .8, .6, 1.3), c(.3, .9, .5, .7, .2, .6, 1.1), phi)
for (phi in c(0.8, 1)) eff("2+2 unequal", c(.9, .5), c(.4, .8), c(.3, .9, .5, .7), phi)
