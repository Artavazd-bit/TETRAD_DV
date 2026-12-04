# (a) rank of the Jacobian of all cross tetrads at one-factor points = p(p-3)/2
# (b) cross tetrads vanish => one-factor structure (constructive check)
# (c) limits of rho2 under a cross-loading and under correlated errors
source("tr_funs.R")
cat("== 04 joint test rank / misspecification ==\n")
set.seed(4)

cross_tetrads <- function(v, p, p1) {             # all 2*C(p1,2)*C(p2,2) cross tetrads
  S <- vec2sym(v, p); i1 <- 1:p1; i2 <- (p1 + 1):p; out <- c()
  for (a in i1) for (b in i1) if (a < b) for (c in i2) for (d in i2) if (c < d)
    out <- c(out, S[a, b] * S[c, d] - S[a, c] * S[b, d], S[a, b] * S[c, d] - S[a, d] * S[b, c])
  out
}
jac <- function(f, x, h = 1e-6) sapply(seq_along(x), function(i) { e <- rep(0, length(x)); e[i] <- h; (f(x + e) - f(x - e)) / (2 * h) })

cat("(a) rank of d(cross tetrads)/d(off-diagonal covariances):\n")
for (cfg in list(c(2, 2), c(2, 3), c(3, 3), c(3, 4), c(2, 5), c(4, 4), c(3, 5))) {
  p1 <- cfg[1]; p2 <- cfg[2]; p <- p1 + p2
  lam <- runif(p, .4, 1.2)
  S1 <- pop_sigma(lam[1:p1], lam[(p1 + 1):p], 1, rep(.5, p))       # one-factor point (phi = 1)
  S2 <- pop_sigma(lam[1:p1], lam[(p1 + 1):p], 0.7, rep(.5, p))     # two-factor point
  J1 <- jac(function(v) cross_tetrads(v, p, p1), S1[lower.tri(S1)])
  J2 <- jac(function(v) cross_tetrads(v, p, p1), S2[lower.tri(S2)])
  sv1 <- svd(J1)$d; sv2 <- svd(J2)$d
  cat(sprintf("  p1=%d p2=%d: #cross tetrads=%3d, #covariances=%2d | rank at phi=1: %2d (p(p-3)/2 = %2d) | rank at phi=.7: %2d | df two-factor model: %2d\n",
              p1, p2, nrow(J1), ncol(J1), sum(sv1 > 1e-6 * sv1[1]), p * (p - 3) / 2,
              sum(sv2 > 1e-6 * sv2[1]), p * (p - 3) / 2 - 1))
}

cat("(b) the single direction not implied by the two-factor model:\n")
p1 <- 3; p2 <- 3; p <- 6; lam <- c(.9, .5, .7, .4, .8, .6)
S1 <- pop_sigma(lam[1:3], lam[4:6], 1, rep(.5, 6)); v1 <- S1[lower.tri(S1)]
# model Jacobians wrt (lambda, phi) for the off-diagonal elements
sig_off <- function(par) { S <- pop_sigma(par[1:3], par[4:6], par[7], rep(.5, 6)); S[lower.tri(S)] }
D2 <- jac(sig_off, c(lam, 1))                # 15 x 7  (two-factor model, at phi = 1)
D1 <- D2[, 1:6]                              # one-factor model tangent space
J1 <- jac(function(v) cross_tetrads(v, p, p1), v1)
cat("  rank D1 =", qr(D1)$rank, " rank D2 =", qr(D2)$rank,
    " | max |J1 %*% D1| =", format(max(abs(J1 %*% D1)), digits = 2),
    " | max |J1 %*% d sigma/d phi| =", format(max(abs(J1 %*% D2[, 7])), digits = 3), "\n")
# dimension of row space of J1 orthogonal to d sigma / d phi  (restrictions of the two-factor model)
N2 <- svd(J1 %*% (diag(15) - D2 %*% solve(crossprod(D2), t(D2))))$d
cat("  rank of J1 restricted to the orthogonal complement of the two-factor tangent space:", sum(N2 > 1e-6 * N2[1]), "(= 8)\n")
g <- tetrad_ratio(S1, 3)$grad
cat("  gradient of rho2 at phi=1: g'D1 = 0? max =", format(max(abs(t(g) %*% D1)), digits = 2),
    " | g' d sigma/d phi =", format(drop(t(g) %*% D2[, 7]), digits = 6), "(= 2 phi = 2)\n")

cat("(c) misspecification limits:\n")
l1 <- c(.9, .5, .7); l2 <- c(.4, .8, .6, 1.3); th <- c(.3, .9, .5, .7, .2, .6, 1.1); p1 <- 3; p <- 7
mk <- function(phi, gam = 0, th_w = 0, th_x = 0) {
  L <- matrix(0, p, 2); L[1:3, 1] <- l1; L[4:7, 2] <- l2
  L[1, 2] <- gam                                             # indicator 1 cross-loads on xi_2
  Th <- diag(th); Th[1, 2] <- Th[2, 1] <- th_w               # within-block error covariance (1,2)
  Th[1, 4] <- Th[4, 1] <- th_x                               # cross-block error covariance (1,4)
  L %*% matrix(c(1, phi, phi, 1), 2) %*% t(L) + Th
}
W1 <- sum(combn(l1, 2, prod)); W2 <- sum(combn(l2, 2, prod)); L1 <- sum(l1); L2 <- sum(l2)
for (phi in c(1, 0.8)) for (gam in c(0.3, -0.3)) {
  W1t <- W1 + gam * phi * (L1 - l1[1])
  cat(sprintf("  cross-loading gamma=%5.2f phi=%.1f: rho2=%.10f | formula phi^2 + gamma phi (1-phi^2)(L1-l_a)/W1~ = %.10f\n",
              gam, phi, tetrad_ratio(mk(phi, gam = gam), p1)$rho2,
              phi^2 + gam * phi * (1 - phi^2) * (L1 - l1[1]) / W1t))
}
for (phi in c(1, 0.8)) for (t in c(0.2, -0.2)) {
  cat(sprintf("  within-block error cov theta=%5.2f phi=%.1f: rho2=%.10f | formula phi^2 W1/(W1+theta) = %.10f\n",
              t, phi, tetrad_ratio(mk(phi, th_w = t), p1)$rho2, phi^2 * W1 / (W1 + t)))
  cat(sprintf("  cross-block  error cov theta=%5.2f phi=%.1f: rho2=%.10f | formula phi^2 + theta phi (L1-l_a)(L2-l_c)/(2 W1 W2) = %.10f\n",
              t, phi, tetrad_ratio(mk(phi, th_x = t), p1)$rho2,
              phi^2 + t * phi * (L1 - l1[1]) * (L2 - l2[1]) / (2 * W1 * W2)))
}
# cross tetrads under a cross-loading at phi = 1: all still vanish (one-factor structure)
S <- mk(1, gam = 0.3)
cat("  max |cross tetrad| with cross-loading at phi=1:", format(max(abs(cross_tetrads(S[lower.tri(S)], p, p1))), digits = 2), "\n")
