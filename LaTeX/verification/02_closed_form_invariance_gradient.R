# Closed form vs brute force, (non-)invariance, gradient vs finite differences,
# standard error formula vs g' Omega g with the project's calcovcov().
source("tr_funs.R")
source("/Users/Arbeit/forschung/TETRAD_DV/R/HTMT.R")   # read-only: get_S, HTMT, HTMT_jacobian, calcovcov
cat("== 02 closed form / invariance / gradient / se ==\n")
set.seed(20261130)

## --- (a) closed form vs brute force on arbitrary symmetric matrices ---------
maxd <- 0
for (cfg in list(c(2, 2), c(2, 3), c(3, 3), c(3, 4), c(4, 2), c(5, 3), c(4, 6))) {
  p1 <- cfg[1]; p2 <- cfg[2]; p <- p1 + p2
  for (rep in 1:50) {
    A <- matrix(rnorm(p * p), p, p); A <- A + t(A)      # arbitrary symmetric, mixed signs
    d <- abs(tetrad_ratio(A, p1)$rho2 - tetrad_ratio_brute(A, p1)$rho2) /
      max(1, abs(tetrad_ratio_brute(A, p1)$rho2))
    maxd <- max(maxd, d)
  }
}
cat("closed form vs brute force, 7 (p1,p2) configs x 50 random symmetric matrices: max rel. diff =",
    format(maxd, digits = 3), "\n")

## --- (b) invariance -----------------------------------------------------------
p1 <- 3; p2 <- 4; p <- 7
X <- matrix(rnorm(200 * p), 200, p) %*% chol(pop_sigma(c(.9, .5, .7), c(.4, .8, .6, 1.3), .8,
                                                       c(.3, .9, .5, .7, .2, .6, 1.1)))
S <- cov(X)
r0 <- tetrad_ratio(S, p1)$rho2
cc <- c(rep(3.7, p1), rep(0.2, p2))                         # block-wise common rescaling
r_block <- tetrad_ratio(diag(cc) %*% S %*% diag(cc), p1)$rho2
ci <- c(0.5, 2, 7, 1, 0.3, 4, 1.5)                          # indicator-wise rescaling
r_ind <- tetrad_ratio(diag(ci) %*% S %*% diag(ci), p1)$rho2
r_cor <- tetrad_ratio(cov2cor(S), p1)$rho2
cat(sprintf("rho2(S)=%.10f | block-wise rescaled=%.10f | indicator-wise rescaled=%.10f | rho2(R)=%.10f\n",
            r0, r_block, r_ind, r_cor))
h0 <- htmt2(S, p1); h1 <- htmt2(diag(ci) %*% S %*% diag(ci), p1)
cat(sprintf("HTMT2(S)=%.10f | indicator-wise rescaled=%.10f | HTMT2(R)=%.10f\n", h0, h1, htmt2(cov2cor(S), p1)))
b0 <- tetrad_ratio_brute(S, p1)$q; b1 <- tetrad_ratio_brute(diag(ci) %*% S %*% diag(ci), p1)$q
cat("elementary ratios invariant to indicator-wise rescaling: max diff =", format(max(abs(b0 - b1)), digits = 3), "\n")
cat(sprintf("HTMT(S)=%.6f vs HTMT(R)=%.6f (HTMT not invariant either)\n", htmt(S, p1), htmt(cov2cor(S), p1)))

## --- (c) gradient vs central finite differences ------------------------------
f <- function(v) tetrad_ratio(vec2sym(v, p, diag(S)), p1)$rho2
v0 <- S[lower.tri(S)]
g_an <- tetrad_ratio(S, p1)$grad
g_fd <- fd_grad(f, v0, h = 1e-6)
cat("gradient (sample S, p1=3,p2=4): max |analytic - FD| =", format(max(abs(g_an - g_fd)), digits = 3),
    " max |grad| =", format(max(abs(g_an)), digits = 3), "\n")
cat("Euler check sum g_ij s_ij =", format(sum(g_an * v0), digits = 3), "\n")
# population gradient formula under the model
l1 <- c(.9, .5, .7); l2 <- c(.4, .8, .6, 1.3); phi <- .8
Sg <- pop_sigma(l1, l2, phi, c(.3, .9, .5, .7, .2, .6, 1.1))
tp <- tetrad_ratio(Sg, p1)
W1 <- sum(combn(l1, 2, prod)); W2 <- sum(combn(l2, 2, prod))
Gpop <- matrix(0, p, p)
Gpop[1:3, 1:3] <- -phi^2 / W1; Gpop[4:7, 4:7] <- -phi^2 / W2
Gpop[1:3, 4:7] <- phi * outer(sum(l1) - l1, sum(l2) - l2) / (2 * W1 * W2)
Gpop[4:7, 1:3] <- t(Gpop[1:3, 4:7]); diag(Gpop) <- 0
cat("population gradient formula vs tetrad_ratio(Sigma)$G: max diff =", format(max(abs(Gpop - tp$G)), digits = 3), "\n")
# gradient vanishes at phi = 0
cat("max |grad| at phi = 0:", format(max(abs(tetrad_ratio(pop_sigma(l1, l2, 0, rep(.5, 7)), p1)$grad)), digits = 3), "\n")

## --- (d) se formula vs g' Omega g / n with calcovcov() ------------------------
se_fast <- tr_se(X, p1)
Om <- calcovcov(X)
se_slow <- sqrt(drop(t(se_fast$grad) %*% Om %*% se_fast$grad) / nrow(X))
cat(sprintf("se(rho2): quadratic-form formula = %.12f | sqrt(g' Omega_hat g / n) with calcovcov = %.12f\n",
            se_fast$se, se_slow))

## --- (e) correlation input: gradient incl. diagonal elements vs FD ------------
fR <- function(v) {            # v = vech of full S (lower incl. diagonal)
  A <- matrix(0, p, p); A[lower.tri(A, diag = TRUE)] <- v; A <- A + t(A) - diag(diag(A))
  tetrad_ratio(cov2cor(A), p1)$rho2
}
vfull <- S[lower.tri(S, diag = TRUE)]
gfd <- fd_grad(fR, vfull, h = 1e-6)
R <- cov2cor(S); tR <- tetrad_ratio(R, p1); sd <- sqrt(diag(S))
hh <- rowSums(tR$G * R)
Gs <- tR$G / outer(sd, sd)                     # d/d s_ij, i != j
gd <- -hh / (2 * diag(S))                      # d/d s_ii
Gan <- Gs; diag(Gan) <- gd
cat("correlation input: max |analytic - FD| over off-diagonal and diagonal derivatives =",
    format(max(abs(Gan[lower.tri(Gan, diag = TRUE)] - gfd)), digits = 3), "\n")
# se via quadratic form vs explicit delta method with full fourth-moment matrix
n <- nrow(X); Z <- scale(X, scale = FALSE)
idx <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
Pm <- sapply(1:nrow(idx), function(u) Z[, idx[u, 1]] * Z[, idx[u, 2]])
Vfull <- crossprod(scale(Pm, scale = FALSE)) / n
se_explicit <- sqrt(drop(t(Gan[lower.tri(Gan, diag = TRUE)]) %*% Vfull %*% Gan[lower.tri(Gan, diag = TRUE)]) / n)
sc <- tr_se_cor(X, p1)
cat(sprintf("se(rho2(R)): quadratic-form formula = %.10f | explicit delta method = %.10f | mean(psi) = %.2e\n",
            sc$se, se_explicit, sc$mpsi))

## --- (f) HTMT_jacobian of the project (3+3) vs our general HTMT, for reference
X6 <- X[, c(1, 2, 3, 4, 5, 6)]
cat(sprintf("project HTMT (3+3) = %.10f | htmt() here = %.10f\n",
            HTMT(as.data.frame(X6), nindicator = 3), htmt(cov(X6), 3)))

## --- (g) first-order equivalence under tau-equivalence -------------------------
# gradients of HTMT^2, HTMT2^2 and rho2 coincide when loadings are equal within blocks
Sg <- pop_sigma(rep(1, 3), rep(1, 3), 0.9, c(.6, .5, .2, .6, .5, .2))
v0 <- Sg[lower.tri(Sg)]
g_tr <- tetrad_ratio(Sg, 3)$grad
g_h  <- fd_grad(function(v) htmt(vec2sym(v, 6, diag(Sg)), 3)^2, v0)
g_h2 <- fd_grad(function(v) htmt2(vec2sym(v, 6, diag(Sg)), 3)^2, v0)
cat("tau-equivalent population (study design, phi=.9): max |grad HTMT^2 - grad rho2| =",
    format(max(abs(g_h - g_tr)), digits = 3), "; max |grad HTMT2^2 - grad rho2| =",
    format(max(abs(g_h2 - g_tr)), digits = 3), "\n")
Sg <- pop_sigma(c(.9, .5, .7), c(.4, .8, .6), 0.9, c(.6, .5, .2, .6, .5, .2))
v0 <- Sg[lower.tri(Sg)]
g_tr <- tetrad_ratio(Sg, 3)$grad
g_h2 <- fd_grad(function(v) htmt2(vec2sym(v, 6, diag(Sg)), 3)^2, v0)
cat("unequal loadings: max |grad HTMT2^2 - grad rho2| =", format(max(abs(g_h2 - g_tr)), digits = 3),
    "(not first-order equivalent)\n")
# 2+2: rho2 and HTMT2^2 always first-order equivalent
Sg <- pop_sigma(c(.9, .5), c(.4, .8), 0.9, c(.6, .5, .2, .6))
v0 <- Sg[lower.tri(Sg)]
cat("2+2 unequal loadings: max |grad HTMT2^2 - grad rho2| =",
    format(max(abs(fd_grad(function(v) htmt2(vec2sym(v, 4, diag(Sg)), 2)^2, v0) - tetrad_ratio(Sg, 2)$grad)), digits = 3), "\n")
