# Additional checks for statements of tetrad_ratio_method.tex that are not covered by 01-06.
#  (A) invariance: what holds and what does not (Proposition "invariance")
#  (B) the constant matrix B: rank p(p-3)/2, kernel {u_i + u_j}; factorisation J = diag(pi) B Delta^-1
#  (C) vanishing cross tetrads => all tetrads vanish => sigma_ij = eps*lambda_i*lambda_j (numerical solve)
#  (D) phi = 0: degenerate first-order limit
#  (E) efficiency algebra for an arbitrary positive definite Omega; diagonal of S carries no information
#  (F) non-centrality of the joint test = delta^2 / omega_opt^2 ; local power comparison
#  (G) rank of the cross-tetrad Jacobian at a sample point
#  (H) cross-loadings at phi = 1; weighted-average form of the cross-loading limit
#  (I) Monte Carlo under a within-block error covariance at phi = 1 (spurious discriminant validity)
#  (J) covariance-based vs correlation-based tetrad ratio: asymptotic variances (normal theory)
#  (K) decision rules on the rho^2 and on the rho scale
source("tr_funs.R")
suppressPackageStartupMessages({library(MASS); library(Matrix)})
cat("== 07 additional checks ==\n")
set.seed(7)
jac <- function(f, x, h = 1e-6) sapply(seq_along(x), function(i) { e <- rep(0, length(x)); e[i] <- h; (f(x + e) - f(x - e)) / (2 * h) })
rk <- function(M, tol = 1e-8) { d <- svd(M)$d; sum(d > tol * d[1]) }

## ---------------------------------------------------------------- (A) invariance
cat("\n(A) invariance\n")
rsym <- function(p) { A <- matrix(rnorm(p * p), p, p); A + t(A) }
A22 <- rsym(4); d <- c(0.3, -2, 5, 0.7)
cat(sprintf("  p1=p2=2: rho2(A)=%.10f  rho2(DAD)=%.10f  (indicator-wise rescaling incl. a sign change)\n",
            tetrad_ratio(A22, 2)$rho2, tetrad_ratio(diag(d) %*% A22 %*% diag(d), 2)$rho2))
A23 <- rsym(5)
d1 <- c(0.3, 4, 1, 1, 1); d2 <- c(1, 1, 0.3, 4, 2)
cat(sprintf("  p1=2,p2=3: rho2(A)=%.10f | rescale block 1 only: %.10f | rescale block 2 only: %.10f\n",
            tetrad_ratio(A23, 2)$rho2, tetrad_ratio(diag(d1) %*% A23 %*% diag(d1), 2)$rho2,
            tetrad_ratio(diag(d2) %*% A23 %*% diag(d2), 2)$rho2))
# explicit counterexample of the text: block 1 = {1,2,3}, block 2 = {4,5}
ex <- function(dd, x = .5, y = .5) {
  A <- matrix(1, 5, 5); A[3, 4] <- A[4, 3] <- x; A[3, 5] <- A[5, 3] <- y
  D <- diag(c(1, 1, dd, 1, 1)); tetrad_ratio(D %*% A %*% D, 3)$rho2
}
cat(sprintf("  counterexample (x=y=1/2): d=1: %.6f (=2/3) | d=2: %.6f (=3/5) | formula (1+d(x+y))/(1+2d)\n", ex(1), ex(2)))
# permutations within blocks, exchange of blocks
A34 <- rsym(7); pm <- c(3, 1, 2, 6, 7, 4, 5); sw <- c(4:7, 1:3)
cat(sprintf("  p1=3,p2=4: rho2(A)=%.10f | permuted within blocks: %.10f | blocks exchanged: %.10f\n",
            tetrad_ratio(A34, 3)$rho2, tetrad_ratio(A34[pm, pm], 3)$rho2, tetrad_ratio(A34[sw, sw], 4)$rho2))
# population: rho2(D Sigma D) = phi^2 for every D with W1 W2 != 0 ; a single reflected indicator
l1 <- c(.9, .5, .7); l2 <- c(.4, .8, .6, 1.3); th <- c(.3, .9, .5, .7, .2, .6, 1.1)
Sg <- pop_sigma(l1, l2, .8, th)
mx <- 0
for (r in 1:200) { D <- diag(exp(rnorm(7)) * sample(c(-1, 1), 7, TRUE)); a <- tetrad_ratio(D %*% Sg %*% D, 3)
  if (abs(a$W1 * a$W2) > 1e-3) mx <- max(mx, abs(a$rho2 - .64)) }
cat("  population: max |rho2(D Sigma D) - phi^2| over 200 random rescalings/reflections:", format(mx, digits = 3), "\n")
X <- matrix(rnorm(300 * 7), 300) %*% chol(Sg); S <- cov(X); Dm <- diag(c(-1, 1, 1, 1, 1, 1, 1))
cat(sprintf("  sample: rho2(S)=%.6f | indicator 1 reflected: rho2=%.6f (W1=%.3f) | HTMT2 defined after reflection: %s\n",
            tetrad_ratio(S, 3)$rho2, tetrad_ratio(Dm %*% S %*% Dm, 3)$rho2, tetrad_ratio(Dm %*% S %*% Dm, 3)$W1,
            is.finite(suppressWarnings(htmt2(Dm %*% S %*% Dm, 3)))))

## ---------------------------------------------------------------- (B) the matrix B
cat("\n(B) constant matrix B (rows e_ab + e_cd - e_ac - e_bd and e_ab + e_cd - e_ad - e_bc)\n")
Bmat <- function(p1, p2) {
  p <- p1 + p2; pos <- matrix(0L, p, p); pos[lower.tri(pos)] <- seq_len(p * (p - 1) / 2); pos <- pos + t(pos)
  i1 <- 1:p1; i2 <- (p1 + 1):p; rows <- list()
  for (a in i1) for (b in i1) if (a < b) for (c in i2) for (d in i2) if (c < d) {
    r1 <- numeric(p * (p - 1) / 2); r1[c(pos[a, b], pos[c, d])] <- 1; r1[c(pos[a, c], pos[b, d])] <- -1
    r2 <- numeric(p * (p - 1) / 2); r2[c(pos[a, b], pos[c, d])] <- 1; r2[c(pos[a, d], pos[b, c])] <- -1
    rows[[length(rows) + 1]] <- r1; rows[[length(rows) + 1]] <- r2
  }
  do.call(rbind, rows)
}
Umat <- function(p) {            # additive map u -> (u_i + u_j), ordering of S[lower.tri(S)]
  idx <- which(lower.tri(matrix(0, p, p)), arr.ind = TRUE); U <- matrix(0, nrow(idx), p)
  U[cbind(seq_len(nrow(idx)), idx[, 1])] <- 1; U[cbind(seq_len(nrow(idx)), idx[, 2])] <- 1; U
}
for (cfg in list(c(2, 2), c(2, 3), c(3, 3), c(2, 4), c(3, 4), c(4, 4), c(2, 6), c(5, 3), c(5, 5), c(4, 7))) {
  p1 <- cfg[1]; p2 <- cfg[2]; p <- p1 + p2; B <- Bmat(p1, p2); U <- Umat(p)
  cat(sprintf("  p1=%d p2=%d: B is %3d x %2d | rank(B)=%2d (exact, Matrix::rankMatrix: %2d) | p(p-3)/2=%2d | max|B U|=%g | rank(U)=%d\n",
              p1, p2, nrow(B), ncol(B), rk(B), as.integer(rankMatrix(B)), p * (p - 3) / 2, max(abs(B %*% U)), rk(U)))
}
# factorisation J = diag(pi) B Delta^{-1} at a one-factor point, and Q = diag(q) (-B) Delta^{-1} everywhere
cross_tetrads <- function(v, p, p1) {
  S <- vec2sym(v, p); i1 <- 1:p1; i2 <- (p1 + 1):p; out <- c()
  for (a in i1) for (b in i1) if (a < b) for (c in i2) for (d in i2) if (c < d)
    out <- c(out, S[a, b] * S[c, d] - S[a, c] * S[b, d], S[a, b] * S[c, d] - S[a, d] * S[b, c])
  out
}
elem_ratios <- function(v, p, p1) {
  S <- vec2sym(v, p); i1 <- 1:p1; i2 <- (p1 + 1):p; out <- c()
  for (a in i1) for (b in i1) if (a < b) for (c in i2) for (d in i2) if (c < d)
    out <- c(out, S[a, c] * S[b, d] / (S[a, b] * S[c, d]), S[a, d] * S[b, c] / (S[a, b] * S[c, d]))
  out
}
wprod <- function(v, p, p1) { S <- vec2sym(v, p); i1 <- 1:p1; i2 <- (p1 + 1):p; out <- c()
  for (a in i1) for (b in i1) if (a < b) for (c in i2) for (d in i2) if (c < d) out <- c(out, rep(S[a, b] * S[c, d], 2)); out }
lam <- c(.9, -.5, .7, .4, .8, -.6, 1.3)                       # mixed signs on purpose
S1 <- tcrossprod(lam); v1 <- S1[lower.tri(S1)]; B <- Bmat(3, 4)
J1 <- jac(function(v) cross_tetrads(v, 7, 3), v1)
cat("  one-factor point (mixed-sign loadings): max |J - diag(pi) B Delta^-1| =",
    format(max(abs(J1 - diag(wprod(v1, 7, 3)) %*% B %*% diag(1 / v1))), digits = 3), "\n")
Ar <- rsym(7); vr <- Ar[lower.tri(Ar)]
Qr <- jac(function(v) elem_ratios(v, 7, 3), vr)
cat("  arbitrary symmetric matrix: max |Q + diag(q) B Delta^-1| =",
    format(max(abs(Qr + diag(elem_ratios(vr, 7, 3)) %*% B %*% diag(1 / vr))), digits = 3),
    "| rank(Q) =", rk(Qr), "\n")

## ---------------------------------------------------------------- (C) zero set of the cross tetrads
cat("\n(C) solutions of t(sigma) = 0 found numerically from random starts (Levenberg-Marquardt, analytic Jacobian)\n")
set.seed(73)
all_tetrads <- function(S) { p <- ncol(S); q <- combn(p, 4); mx <- 0
  for (u in 1:ncol(q)) { i <- q[1, u]; j <- q[2, u]; k <- q[3, u]; l <- q[4, u]
    pr <- c(S[i, j] * S[k, l], S[i, k] * S[j, l], S[i, l] * S[j, k]); mx <- max(mx, abs(outer(pr, pr, "-"))) }
  mx }
ct_index <- function(p1, p2) {     # positions (in S[lower.tri(S)]) of the four covariances of each cross tetrad
  p <- p1 + p2; pos <- matrix(0L, p, p); pos[lower.tri(pos)] <- seq_len(p * (p - 1) / 2); pos <- pos + t(pos)
  i1 <- 1:p1; i2 <- (p1 + 1):p; ix <- list()
  for (a in i1) for (b in i1) if (a < b) for (c in i2) for (d in i2) if (c < d) {
    ix[[length(ix) + 1]] <- c(pos[a, b], pos[c, d], pos[a, c], pos[b, d])
    ix[[length(ix) + 1]] <- c(pos[a, b], pos[c, d], pos[a, d], pos[b, c]) }
  do.call(rbind, ix)
}
ct_fj <- function(v, ix) {
  f <- v[ix[, 1]] * v[ix[, 2]] - v[ix[, 3]] * v[ix[, 4]]; k <- seq_len(nrow(ix)); J <- matrix(0, nrow(ix), length(v))
  J[cbind(k, ix[, 1])] <- v[ix[, 2]]; J[cbind(k, ix[, 2])] <- v[ix[, 1]]
  J[cbind(k, ix[, 3])] <- -v[ix[, 4]]; J[cbind(k, ix[, 4])] <- -v[ix[, 3]]
  list(f = f, J = J)
}
solve_ct <- function(v, ix, maxit = 3000) {
  mu <- 1e-2
  for (it in 1:maxit) {
    o <- ct_fj(v, ix); if (max(abs(o$f)) < 1e-14) break
    vn <- v + drop(solve(crossprod(o$J) + mu * diag(length(v)), -crossprod(o$J, o$f)))
    if (sum(ct_fj(vn, ix)$f^2) < sum(o$f^2)) { v <- vn; mu <- max(mu / 3, 1e-12) } else mu <- mu * 5
  }
  v
}
for (cfg in list(c(2, 2), c(2, 3), c(3, 3), c(2, 4), c(3, 4), c(4, 4))) {
  p1 <- cfg[1]; p <- sum(cfg); ix <- ct_index(cfg[1], cfg[2]); ps <- p * (p - 1) / 2
  nconv <- 0; nfound <- 0; worst_tet <- 0; worst_r1 <- 0; neps <- c(0, 0); nstart <- 300
  for (r in 1:nstart) {
    v0 <- runif(ps, .3, 1.5) * sample(c(-1, 1), ps, TRUE, prob = c(.3, .7))
    v <- solve_ct(v0, ix)
    if (max(abs(ct_fj(v, ix)$f)) < 1e-12) { nconv <- nconv + 1
      if (min(abs(v)) > 0.02) {
        nfound <- nfound + 1; S <- vec2sym(v, p, rep(0, p))
        worst_tet <- max(worst_tet, all_tetrads(S))
        mu1 <- S[1, 2] * S[1, 3] / S[2, 3]; eps <- sign(mu1)
        l <- numeric(p); l[1] <- sqrt(abs(mu1)); l[-1] <- eps * S[1, -1] / l[1]
        R1 <- eps * tcrossprod(l); worst_r1 <- max(worst_r1, max(abs((R1 - S)[lower.tri(S)])))
        neps[(eps > 0) + 1] <- neps[(eps > 0) + 1] + 1
      } }
  }
  cat(sprintf("  p1=%d p2=%d: %3d starts, %3d converged to a zero, %3d of these with all |sigma_ij| > .02 | there: max |any tetrad| = %.1e | max |sigma_ij - eps l_i l_j| = %.1e | eps=-1: %d, eps=+1: %d\n",
              cfg[1], cfg[2], nstart, nconv, nfound, worst_tet, worst_r1, neps[1], neps[2]))
}
# second start scheme for the larger designs: strongly perturbed rank-one points (log-normal factors, 15% sign flips)
for (cfg in list(c(3, 4), c(4, 4), c(3, 5))) {
  p1 <- cfg[1]; p <- sum(cfg); ix <- ct_index(cfg[1], cfg[2]); ps <- p * (p - 1) / 2
  nconv <- 0; nfound <- 0; worst_tet <- 0; worst_r1 <- 0; neps <- c(0, 0); nstart <- 200; moved <- 0
  for (r in 1:nstart) {
    l0 <- runif(p, .4, 1.3) * sample(c(-1, 1), p, TRUE); R0 <- sample(c(-1, 1), 1) * tcrossprod(l0)
    v0 <- R0[lower.tri(R0)] * exp(rnorm(ps, 0, .5)) * sample(c(-1, 1), ps, TRUE, prob = c(.15, .85))
    v <- solve_ct(v0, ix)
    if (max(abs(ct_fj(v, ix)$f)) < 1e-12) { nconv <- nconv + 1
      if (min(abs(v)) > 0.02) {
        nfound <- nfound + 1; S <- vec2sym(v, p, rep(0, p)); moved <- moved + mean(abs(v - v0))
        worst_tet <- max(worst_tet, all_tetrads(S))
        mu1 <- S[1, 2] * S[1, 3] / S[2, 3]; eps <- sign(mu1)
        l <- numeric(p); l[1] <- sqrt(abs(mu1)); l[-1] <- eps * S[1, -1] / l[1]
        R1 <- eps * tcrossprod(l); worst_r1 <- max(worst_r1, max(abs((R1 - S)[lower.tri(S)])))
        neps[(eps > 0) + 1] <- neps[(eps > 0) + 1] + 1
      } }
  }
  cat(sprintf("  perturbed starts p1=%d p2=%d: %3d starts, %3d converged, %3d with all |sigma_ij| > .02 (mean |move| %.2f) | max |any tetrad| = %.1e | max |sigma_ij - eps l_i l_j| = %.1e | eps=-1: %d, eps=+1: %d\n",
              cfg[1], cfg[2], nstart, nconv, nfound, moved / max(nfound, 1), worst_tet, worst_r1, neps[1], neps[2]))
}
Sm <- matrix(-0.1, 6, 6); diag(Sm) <- 1
cat("  eps = -1 example: sigma_ij = -0.1, unit variances: max |tetrad| =", all_tetrads(Sm),
    "| smallest eigenvalue =", min(eigen(Sm)$values), "| triad sigma_12 sigma_13 / sigma_23 =", Sm[1, 2] * Sm[1, 3] / Sm[2, 3], "\n")

## ---------------------------------------------------------------- (D) phi = 0
set.seed(74)
cat("\n(D) phi = 0: first-order limit is degenerate (normal data, loadings/uniquenesses of design A)\n")
mc0 <- function(phi, n, reps) { Sg <- pop_sigma(l1, l2, phi, th); R <- chol(Sg)
  o <- t(replicate(reps, { a <- tr_se(matrix(rnorm(n * 7), n) %*% R, 3); c(a$rho2, a$se) })); o }
for (phi in c(0, .8)) for (n in c(200, 800, 3200)) {
  o <- mc0(phi, n, 2000)
  cat(sprintf("  phi=%.1f n=%4d: mean(rho2)=%8.5f  n*mean=%7.3f | sd=%.5f  sqrt(n)*sd=%.4f  n*sd=%8.3f | mean SE/sd=%.3f | 95%% coverage=%.3f | P(rho2<0)=%.3f\n",
              phi, n, mean(o[, 1]), n * mean(o[, 1]), sd(o[, 1]), sqrt(n) * sd(o[, 1]), n * sd(o[, 1]), mean(o[, 2]) / sd(o[, 1]),
              mean(abs(o[, 1] - phi^2) <= qnorm(.975) * o[, 2]), mean(o[, 1] < 0)))
}

## ---------------------------------------------------------------- (E) efficiency algebra, arbitrary Omega
set.seed(75)
cat("\n(E) efficiency: arbitrary positive definite Omega (not normal theory)\n")
effE <- function(l1, l2, phi) {
  p1 <- length(l1); p <- p1 + length(l2); ps <- p * (p - 1) / 2
  th <- rep(.5, p); Sg <- pop_sigma(l1, l2, phi, th); v0 <- Sg[lower.tri(Sg)]
  # arbitrary p.d. acov V of vech(S), ordered (off-diagonal, diagonal)
  M <- matrix(rnorm((ps + p)^2), ps + p); V <- crossprod(M) / (ps + p) + diag(ps + p) * .1
  Om <- V[1:ps, 1:ps]
  sig_off <- function(par) { S <- pop_sigma(par[1:p1], par[(p1 + 1):p], par[p + 1], th); S[lower.tri(S)] }
  D <- jac(sig_off, c(l1, l2, phi)); cc <- c(rep(0, p), 2 * phi)
  bound <- drop(t(cc) %*% solve(t(D) %*% solve(Om, D), cc))
  gopt <- solve(Om, D) %*% solve(t(D) %*% solve(Om, D), cc)
  Q <- jac(function(v) elem_ratios(v, p, p1), v0); Gam <- Q %*% Om %*% t(Q); one <- rep(1, nrow(Q))
  Gp <- ginv(Gam, tol = 1e-10); w <- Gp %*% one / sum(Gp)
  # full information: parameters (lambda, phi, theta) and moments (off-diagonal, diagonal)
  sig_full <- function(par) { S <- pop_sigma(par[1:p1], par[(p1 + 1):p], par[p + 1], par[(p + 2):(2 * p + 1)]); c(S[lower.tri(S)], diag(S)) }
  Df <- jac(sig_full, c(l1, l2, phi, th)); cf <- c(rep(0, p), 2 * phi, rep(0, p))
  bfull <- drop(t(cf) %*% solve(t(Df) %*% solve(V, Df), cf))
  g <- tetrad_ratio(Sg, p1)$grad
  cat(sprintf("  p1=%d p2=%d phi=%.2f: rank(D)=%d (p+1=%d) | max|Q D - 1 c'|=%.1e | bound=%.6f | optimal weights 1/(1'Gam^+1)=%.6f | max|Q'w* - g_opt|=%.1e | full-S bound (free uniquenesses)=%.6f | tetrad ratio g'Om g=%.6f | sum(w*)=%.6f, range(w*)=[%.2f, %.2f]\n",
              p1, p - p1, phi, rk(D), p + 1, max(abs(Q %*% D - one %o% cc)), bound, 1 / sum(Gp),
              max(abs(t(Q) %*% w - gopt)), bfull, drop(t(g) %*% Om %*% g), sum(w), min(w), max(w)))
}
effE(c(.9, .5, .7), c(.4, .8, .6), .8); effE(c(.9, .5, .7), c(.4, .8, .6, 1.3), 1)
effE(c(.9, .5), c(.4, .8), .6); effE(c(.9, .5), c(.4, .8, .6), -.7)
# parallel indicators + normal theory: tetrad ratio attains the bound (symmetry argument)
parl <- function(p1, p2, phi) { p <- p1 + p2; l1 <- rep(.8, p1); l2 <- rep(.6, p2); th <- c(rep(.36, p1), rep(.64, p2))
  Sg <- pop_sigma(l1, l2, phi, th); Om <- omega_nt(Sg)
  D <- jac(function(par) { S <- pop_sigma(par[1:p1], par[(p1 + 1):p], par[p + 1], th); S[lower.tri(S)] }, c(l1, l2, phi))
  cc <- c(rep(0, p), 2 * phi); g <- tetrad_ratio(Sg, p1)$grad
  c(bound = drop(t(cc) %*% solve(t(D) %*% solve(Om, D), cc)), tetrad_ratio = drop(t(g) %*% Om %*% g)) }
cat("  parallel indicators, normal theory (3+3, phi=.9):", format(parl(3, 3, .9), digits = 10),
    " (2+4, phi=1):", format(parl(2, 4, 1), digits = 10), "\n")

## ---------------------------------------------------------------- (F) joint test: non-centrality, local power
cat("\n(F) joint test of all cross tetrads vs 1-df tests: non-centrality and local power (normal theory, phi = 1)\n")
locpow <- function(label, l1, l2, th, nvals, phis) {
  p1 <- length(l1); p <- p1 + length(l2); r <- p * (p - 3) / 2
  Sg <- pop_sigma(l1, l2, 1, th); Om <- omega_nt(Sg)
  D2 <- jac(function(par) { S <- pop_sigma(par[1:p1], par[(p1 + 1):p], par[p + 1], th); S[lower.tri(S)] }, c(l1, l2, 1))
  D1 <- D2[, 1:p]; dphi2 <- D2[, p + 1] / 2                           # d sigma / d phi^2 at phi = 1
  Qm <- solve(Om) - solve(Om, D1) %*% solve(t(D1) %*% solve(Om, D1), t(solve(Om, D1)))
  ncp_unit <- drop(t(dphi2) %*% Qm %*% dphi2)                         # non-centrality per unit (1 - phi^2)^2 * n
  cc <- c(rep(0, p), 2); om_opt <- drop(t(cc) %*% solve(t(D2) %*% solve(Om, D2), cc))
  g <- tetrad_ratio(Sg, p1)$grad; om_tr <- drop(t(g) %*% Om %*% g)
  # Wald statistic of the cross tetrads with a non-redundant subset: same non-centrality
  J <- jac(function(v) cross_tetrads(v, p, p1), Sg[lower.tri(Sg)]); keep <- qr(t(J), tol = 1e-8)$pivot[1:r]
  Jk <- J[keep, ]; ncp_wald <- drop(t(Jk %*% dphi2) %*% solve(Jk %*% Om %*% t(Jk), Jk %*% dphi2))
  cat(sprintf("  [%s] r=%d | d'Qd=%.6f | 1/omega_opt^2=%.6f | Wald(non-redundant cross tetrads) ncp=%.6f | omega_opt^2=%.5f omega^2=%.5f ARE=%.4f\n",
              label, r, ncp_unit, 1 / om_opt, ncp_wald, om_opt, om_tr, om_opt / om_tr))
  for (n in nvals) for (phi in phis) {
    dl <- sqrt(n) * (1 - phi^2)
    cat(sprintf("     n=%4d phi=%.2f (alpha=.05): tetrad ratio, one-sided z: %.3f | optimal 1-df one-sided z: %.3f | joint chi2_%d: %.3f\n",
                n, phi, pnorm(dl / sqrt(om_tr) - qnorm(.95)), pnorm(dl / sqrt(om_opt) - qnorm(.95)), r,
                pchisq(qchisq(.95, r), r, ncp = dl^2 / om_opt, lower.tail = FALSE)))
  }
}
locpow("study design 3+3", rep(1, 3), rep(1, 3), c(.6, .5, .2, .6, .5, .2), c(100, 200), c(.9, .95))
le <- c(.9, .6, .3)
locpow("std. loadings (.9,.6,.3) x 2", le, le, 1 - c(le, le)^2, c(400, 800), c(.8, .9))

## ---------------------------------------------------------------- (G) Jacobian rank at a sample point
set.seed(77)
cat("\n(G) rank of the cross-tetrad Jacobian at a sample covariance matrix\n")
for (cfg in list(c(2, 2), c(3, 3), c(2, 4), c(3, 4))) {
  p1 <- cfg[1]; p <- sum(cfg); lam <- runif(p, .5, 1)
  X <- matrix(rnorm(500 * p), 500) %*% chol(pop_sigma(lam[1:p1], lam[(p1 + 1):p], 1, rep(.5, p))); S <- cov(X)
  J <- jac(function(v) cross_tetrads(v, p, p1), S[lower.tri(S)])
  cat(sprintf("  p1=%d p2=%d: #tetrads=%d, #covariances=%d, rank at S=%d, rank under H0=%d\n",
              cfg[1], cfg[2], nrow(J), ncol(J), rk(J), p * (p - 3) / 2))
}

## ---------------------------------------------------------------- (H) cross-loadings
set.seed(78)
cat("\n(H) cross-loadings\n")
mx <- 0
for (r in 1:200) { L <- matrix(runif(14, .2, 1), 7, 2); for (ph in c(1, -1)) {
  Sg <- L %*% matrix(c(1, ph, ph, 1), 2) %*% t(L) + diag(.5, 7); a <- tetrad_ratio(Sg, 3)
  if (abs(a$W1 * a$W2) > 1e-3) mx <- max(mx, abs(a$rho2 - 1)) } }
cat("  phi = +-1 with a full 7 x 2 loading matrix (every indicator cross-loads): max |rho2 - 1| =", format(mx, digits = 3), "\n")
W1 <- sum(combn(l1, 2, prod)); L1 <- sum(l1)
for (phi in c(.8, .5)) for (gam in c(.3, -.3)) {
  L <- matrix(0, 7, 2); L[1:3, 1] <- l1; L[4:7, 2] <- l2; L[1, 2] <- gam
  Sg <- L %*% matrix(c(1, phi, phi, 1), 2) %*% t(L) + diag(th); Dd <- gam * phi * (L1 - l1[1])
  cat(sprintf("  gamma=%5.2f phi=%.1f: rho2=%.10f | (phi^2 W1 + D)/(W1 + D) = %.10f  (D=%.4f, W1=%.4f)\n",
              gam, phi, tetrad_ratio(Sg, 3)$rho2, (phi^2 * W1 + Dd) / (W1 + Dd), Dd, W1))
}

## ---------------------------------------------------------------- (I) MC under misspecification
set.seed(79)
cat("\n(I) Monte Carlo at phi = 1 with error covariances (design A, n = 400, 2000 replications, normal data)\n")
mis <- function(label, Sg, target) { R <- chol(Sg)
  o <- t(replicate(2000, { a <- tr_se(matrix(rnorm(400 * 7), 400) %*% R, 3); c(a$rho2, a$se) }))
  cat(sprintf("  %s: rho2(Sigma)=%.4f | mean(rho2)=%.4f | sd=%.4f mean SE=%.4f | coverage of rho2(Sigma) (95%%)=%.3f | P(upper 95%% limit < 1)=%.3f\n",
              label, target, mean(o[, 1]), sd(o[, 1]), mean(o[, 2]), mean(abs(o[, 1] - target) <= qnorm(.975) * o[, 2]),
              mean(o[, 1] + qnorm(.975) * o[, 2] < 1))) }
Sg <- pop_sigma(l1, l2, 1, th); Sw <- Sg; Sw[1, 2] <- Sw[2, 1] <- Sw[1, 2] + .2
mis("within-block error covariance +.2", Sw, tetrad_ratio(Sw, 3)$rho2)
Sx <- Sg; Sx[1, 4] <- Sx[4, 1] <- Sx[1, 4] + .2
mis("cross-block  error covariance +.2", Sx, tetrad_ratio(Sx, 3)$rho2)
mis("correctly specified              ", Sg, 1)

## ---------------------------------------------------------------- (J) covariance vs correlation input
cat("\n(J) asymptotic variance (normal theory) of rho2(S) and rho2(R)\n")
vech_full_nt <- function(Sigma) { p <- ncol(Sigma); idx <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE); m <- nrow(idx)
  V <- matrix(0, m, m)
  for (u in 1:m) for (v in 1:m) { i <- idx[u, 1]; j <- idx[u, 2]; k <- idx[v, 1]; l <- idx[v, 2]
    V[u, v] <- Sigma[i, k] * Sigma[j, l] + Sigma[i, l] * Sigma[j, k] }
  V }
avar_SR <- function(label, l1, l2, th, phi) {
  p1 <- length(l1); p <- p1 + length(l2); Sg <- pop_sigma(l1, l2, phi, th); V <- vech_full_nt(Sg)
  fS <- function(v) { A <- matrix(0, p, p); A[lower.tri(A, diag = TRUE)] <- v; A <- A + t(A) - diag(diag(A)); tetrad_ratio(A, p1)$rho2 }
  fR <- function(v) { A <- matrix(0, p, p); A[lower.tri(A, diag = TRUE)] <- v; A <- A + t(A) - diag(diag(A)); tetrad_ratio(cov2cor(A), p1)$rho2 }
  v0 <- Sg[lower.tri(Sg, diag = TRUE)]; gS <- fd_grad(fS, v0); gR <- fd_grad(fR, v0)
  # analytic gradient of the correlation version: A = G(P) - diag(h)
  P <- cov2cor(Sg); tR <- tetrad_ratio(P, p1); sdv <- sqrt(diag(Sg)); Gan <- tR$G / outer(sdv, sdv); diag(Gan) <- -rowSums(tR$G * P) / (2 * diag(Sg))
  cat(sprintf("  [%s] phi=%.2f: n*avar rho2(S)=%.5f | rho2(R)=%.5f (analytic gradient: %.5f) | asymptotic correlation of the two=%.4f\n",
              label, phi, drop(t(gS) %*% V %*% gS), drop(t(gR) %*% V %*% gR),
              drop(t(Gan[lower.tri(Gan, diag = TRUE)]) %*% V %*% Gan[lower.tri(Gan, diag = TRUE)]),
              drop(t(gS) %*% V %*% gR) / sqrt(drop(t(gS) %*% V %*% gS) * drop(t(gR) %*% V %*% gR))))
}
for (phi in c(.8, 1)) avar_SR("study design", rep(1, 3), rep(1, 3), c(.6, .5, .2, .6, .5, .2), phi)
for (phi in c(.8, 1)) avar_SR("design A (3+4, unequal)", l1, l2, th, phi)
for (phi in c(.8, 1)) avar_SR("2+2 unequal", c(.9, .5), c(.4, .8), c(.3, .9, .5, .7), phi)

## ---------------------------------------------------------------- (K) decision rules
cat("\n(K) decision rules: rho-scale rule implies rho2-scale rule (grid check)\n")
gr <- expand.grid(r = seq(.01, 1.5, by = .01), zs = seq(0, 2, by = .005))
A <- gr$r^2 + gr$zs < 1; Bq <- gr$r + gr$zs / (2 * gr$r) < 1
cat("  grid points:", nrow(gr), "| B and not A:", sum(Bq & !A), "| A and not B:", sum(A & !Bq), "\n")

## ---------------------------------------------------------------- (L) gradients of HTMT^2 and HTMT2^2
cat("\n(L) analytic gradients of HTMT^2 and HTMT2^2 (used in the first-order comparison) vs finite differences\n")
set.seed(82)
p1 <- 3; p2 <- 4; p <- 7; i1 <- 1:p1; i2 <- (p1 + 1):p
Ap <- pop_sigma(c(.9, .5, .7), c(.4, .8, .6, 1.3), .8, rep(1, 7)) * matrix(exp(rnorm(49, 0, .1)), 7); Ap <- (Ap + t(Ap)) / 2
v0 <- Ap[lower.tri(Ap)]
W1 <- sum(Ap[i1, i1][lower.tri(Ap[i1, i1])]); W2 <- sum(Ap[i2, i2][lower.tri(Ap[i2, i2])])
h <- htmt(Ap, p1)^2; h2 <- htmt2(Ap, p1)^2
GH <- matrix(0, p, p); GH[i1, i1] <- -h / W1; GH[i2, i2] <- -h / W2; GH[i1, i2] <- 2 * h / sum(Ap[i1, i2]); GH[i2, i1] <- t(GH[i1, i2])
GH2 <- matrix(0, p, p); GH2[i1, i1] <- -h2 / (choose(p1, 2) * Ap[i1, i1]); GH2[i2, i2] <- -h2 / (choose(p2, 2) * Ap[i2, i2])
GH2[i1, i2] <- 2 * h2 / (p1 * p2 * Ap[i1, i2]); GH2[i2, i1] <- t(GH2[i1, i2])
cat("  max |analytic - FD|: HTMT^2:", format(max(abs(GH[lower.tri(GH)] - fd_grad(function(v) htmt(vec2sym(v, p), p1)^2, v0))), digits = 3),
    "| HTMT2^2:", format(max(abs(GH2[lower.tri(GH2)] - fd_grad(function(v) htmt2(vec2sym(v, p), p1)^2, v0))), digits = 3), "\n")
# tau-equivalent population: the three gradients coincide (general p1, p2, unequal uniquenesses)
St <- pop_sigma(rep(.7, 3), rep(1.2, 4), .85, c(.3, .9, .5, .7, .2, .6, 1.1)); vt <- St[lower.tri(St)]
gt <- tetrad_ratio(St, 3)$grad
cat("  tau-equivalent 3+4 population: max |grad HTMT^2 - grad rho2| =",
    format(max(abs(fd_grad(function(v) htmt(vec2sym(v, 7), 3)^2, vt) - gt)), digits = 3),
    "| max |grad HTMT2^2 - grad rho2| =", format(max(abs(fd_grad(function(v) htmt2(vec2sym(v, 7), 3)^2, vt) - gt)), digits = 3), "\n")

## ---------------------------------------------------------------- (M) exact coincidence with HTMT^2
cat("\n(M) rho2(A) = HTMT(A)^2 iff products sharing an indicator have the same mean as the others\n")
set.seed(83)
p1 <- 3; p2 <- 4; i1 <- 1:p1; i2 <- (p1 + 1):(p1 + p2)
chk <- function(A) { C <- A[i1, i2]; all4 <- outer(as.vector(C), as.vector(C))        # products C_ac * C_bd over all (a,c),(b,d)
  ia <- as.vector(row(C)); ic <- as.vector(col(C)); share <- outer(ia, ia, "==") | outer(ic, ic, "==")
  c(rho2 = tetrad_ratio(A, p1)$rho2, htmt2 = htmt(A, p1)^2, n_share = sum(share), mean_share = mean(all4[share]), mean_other = mean(all4[!share])) }
A <- abs(matrix(rnorm(49), 7)); A <- A + t(A)
print(round(chk(A), 6))
A[i1, i2] <- 0.37; A[i2, i1] <- 0.37                              # constant cross block
print(round(chk(A), 6))
cat("  number of products sharing an indicator: p1 p2 (p1 + p2 - 1) =", p1 * p2 * (p1 + p2 - 1), "\n")

## ---------------------------------------------------------------- (N) nested tetrad difference = optimally weighted 1-df test
cat("\n(N) joint statistic (one-factor tetrads) minus statistic of the two-factor restrictions: quadratic-form identity at phi = 1\n")
nested_check <- function(l1, l2, th, Om_fun) {
  p1 <- length(l1); p <- p1 + length(l2); ps <- p * (p - 1) / 2; blk <- c(rep(1, p1), rep(2, p - p1))
  Sg <- pop_sigma(l1, l2, 1, th); v0 <- Sg[lower.tri(Sg)]; Om <- Om_fun(Sg)
  pos <- matrix(0L, p, p); pos[lower.tri(pos)] <- seq_len(ps); pos <- pos + t(pos)
  tet_row <- function(i, j, k, l) { r <- numeric(ps); r[c(pos[i, j], pos[k, l])] <- 1; r[c(pos[i, k], pos[j, l])] <- r[c(pos[i, k], pos[j, l])] - 1; r }
  rows2 <- list(); rows1 <- list(); q4 <- combn(p, 4)
  for (u in 1:ncol(q4)) { q <- q4[, u]; n1 <- sum(blk[q] == 1)
    prs <- list(c(q[1], q[2], q[3], q[4]), c(q[1], q[3], q[2], q[4]), c(q[1], q[4], q[2], q[3]))     # (ij|kl),(ik|jl),(il|jk)
    for (x in 1:2) for (y in (x + 1):3) { a <- prs[[x]]; b <- prs[[y]]
      r <- numeric(ps); r[c(pos[a[1], a[2]], pos[a[3], a[4]])] <- 1; r[c(pos[b[1], b[2]], pos[b[3], b[4]])] <- -1
      within_a <- blk[a[1]] == blk[a[2]] && blk[a[3]] == blk[a[4]]; within_b <- blk[b[1]] == blk[b[2]] && blk[b[3]] == blk[b[4]]
      if (n1 == 2 && (within_a != within_b)) rows1[[length(rows1) + 1]] <- r                     # cross tetrads
      else rows2[[length(rows2) + 1]] <- r } }                                                    # vanish for every phi
  B1 <- do.call(rbind, rows1); B2 <- do.call(rbind, rows2)
  toJ <- function(B) { pi_e <- apply(B, 1, function(r) prod(v0[r > 0])); diag(pi_e, nrow(B)) %*% B %*% diag(1 / v0) }
  pick <- function(J) { qrj <- qr(t(J), tol = 1e-9); J[qrj$pivot[seq_len(qrj$rank)], , drop = FALSE] }
  J1 <- pick(toJ(B1)); J2 <- pick(toJ(B2))
  A1 <- t(J1) %*% solve(J1 %*% Om %*% t(J1), J1); A2 <- t(J2) %*% solve(J2 %*% Om %*% t(J2), J2)
  D <- jac(function(par) { S <- pop_sigma(par[1:p1], par[(p1 + 1):p], par[p + 1], th); S[lower.tri(S)] }, c(l1, l2, 1))
  e <- c(rep(0, p), 2); M <- solve(t(D) %*% solve(Om, D)); gopt <- solve(Om, D) %*% M %*% e; om_opt <- drop(t(e) %*% M %*% e)
  cat(sprintf("  p1=%d p2=%d: #cross tetrads=%d (rank %d), #tetrads vanishing for every phi=%d (rank %d; p(p-3)/2-1=%d) | max |A1 - A2 - g_opt g_opt'/omega_opt^2| = %.1e (scale %.2f)\n",
              p1, p - p1, nrow(B1), nrow(J1), nrow(B2), nrow(J2), p * (p - 3) / 2 - 1,
              max(abs(A1 - A2 - tcrossprod(gopt) / om_opt)), max(abs(A1))))
}
set.seed(84)
nested_check(c(.9, .5, .7), c(.4, .8, .6), c(.3, .9, .5, .7, .2, .6), omega_nt)
nested_check(c(.9, .5, .7), c(.4, .8, .6, 1.3), c(.3, .9, .5, .7, .2, .6, 1.1), omega_nt)
nested_check(c(.9, .5), c(.4, .8), c(.3, .9, .5, .7), omega_nt)
nested_check(c(.9, .5, .7), c(.4, .8, .6), c(.3, .9, .5, .7, .2, .6),
             function(S) { m <- 15; M <- matrix(rnorm(m * m), m); crossprod(M) / m + diag(m) * .1 })   # arbitrary p.d. Omega
