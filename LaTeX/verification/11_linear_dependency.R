## 11_linear_dependency.R
## Numerical checks for tetrad_linear_dependency.tex:
##   discriminant validity as a rank condition on Phi (linear dependence among
##   three or more constructs), off-diagonal minors of Sigma (tetrads, sextads),
##   the sextad ratio and its test.
## Base R only. Run from this directory:  Rscript 11_linear_dependency.R > 11_out.txt
source("tr_funs.R")
suppressWarnings(RNGkind("L'Ecuyer-CMRG"))
set.seed(20261204)
library(parallel)
CORES <- 4
REPS  <- as.integer(Sys.getenv("LD_REPS", "4000"))   # set LD_REPS for a quick trial run

ok <- function(cond, msg) cat(sprintf("  [%s] %s\n", if (isTRUE(cond)) "ok" else "FAIL", msg))
rk <- function(M, tol = 1e-9) qr(M, tol = tol)$rank

## ---- model ------------------------------------------------------------------
blocks_of <- function(pp) split(seq_len(sum(pp)), rep(seq_along(pp), pp))
load_mat  <- function(lams) {
  pp <- lengths(lams); L <- matrix(0, sum(pp), length(pp)); bl <- blocks_of(pp)
  for (t in seq_along(pp)) L[bl[[t]], t] <- lams[[t]]
  L
}
pop_sigma_m <- function(lams, Phi, theta = NULL) {
  L <- load_mat(lams)
  if (is.null(theta)) theta <- rep(0.5, nrow(L))
  L %*% Phi %*% t(L) + diag(theta, nrow(L))
}
phi3 <- function(f12, f13, f23) matrix(c(1, f12, f13, f12, 1, f23, f13, f23, 1), 3, 3)
## xi3 = sqrt(R2) (w1 xi1 + w2 xi2)/sd + sqrt(1 - R2) zeta
phi_dep <- function(f12, w = c(1, 1), R2 = 1) {
  v <- w[1]^2 + w[2]^2 + 2 * w[1] * w[2] * f12
  phi3(f12, sqrt(R2) * (w[1] + w[2] * f12) / sqrt(v), sqrt(R2) * (w[2] + w[1] * f12) / sqrt(v))
}

## ---- sextad ratio: closed form and gradient ---------------------------------
## T = sum over a!=b (block 1), c!=d (block 2), e!=f (block 3) of s_ad s_cf s_eb
triad_T <- function(C12, C23, C31) {
  r12 <- rowSums(C12); c12 <- colSums(C12)
  r23 <- rowSums(C23); c23 <- colSums(C23)
  r31 <- rowSums(C31); c31 <- colSums(C31)
  sum(C12) * sum(C23) * sum(C31) -
    sum(C23) * sum(r12 * c31) - sum(C31) * sum(c12 * r23) - sum(C12) * sum(c23 * r31) +
    drop(c31 %*% C12 %*% r23) + drop(c23 %*% C31 %*% r12) + drop(c12 %*% C23 %*% r31) -
    sum(diag(C12 %*% C23 %*% C31))
}
triad_grad_first <- function(C12, C23, C31) {          # dT / dC12
  H <- outer(rowSums(C23), colSums(C31)) - C23 %*% C31  # H[c, b]
  sum(H) - outer(colSums(H), rowSums(H), "+") + t(H)
}
sextad_ratio <- function(S, pp) {
  bl <- blocks_of(pp); p <- sum(pp)
  W <- sapply(bl, function(i) (sum(S[i, i]) - sum(diag(S)[i])) / 2)
  pr <- list(c(1, 2), c(1, 3), c(2, 3))
  rho2 <- numeric(3); Gr <- vector("list", 3)
  for (h in 1:3) {
    ii <- c(bl[[pr[[h]][1]]], bl[[pr[[h]][2]]])
    tr <- tetrad_ratio(S[ii, ii], pp[pr[[h]][1]])
    rho2[h] <- tr$rho2
    G <- matrix(0, p, p); G[ii, ii] <- tr$G; Gr[[h]] <- G
  }
  C12 <- S[bl[[1]], bl[[2]], drop = FALSE]
  C23 <- S[bl[[2]], bl[[3]], drop = FALSE]
  C31 <- S[bl[[3]], bl[[1]], drop = FALSE]
  den <- 8 * prod(W)
  kap <- triad_T(C12, C23, C31) / den
  D <- 1 - sum(rho2) + 2 * kap
  Gk <- matrix(0, p, p)
  for (t in 1:3) Gk[bl[[t]], bl[[t]]] <- -kap / W[t]
  g12 <- triad_grad_first(C12, C23, C31) / den
  g23 <- triad_grad_first(C23, C31, C12) / den
  g31 <- triad_grad_first(C31, C12, C23) / den
  Gk[bl[[1]], bl[[2]]] <- g12; Gk[bl[[2]], bl[[1]]] <- t(g12)
  Gk[bl[[2]], bl[[3]]] <- g23; Gk[bl[[3]], bl[[2]]] <- t(g23)
  Gk[bl[[3]], bl[[1]]] <- g31; Gk[bl[[1]], bl[[3]]] <- t(g31)
  diag(Gk) <- 0
  G <- 2 * Gk - Gr[[1]] - Gr[[2]] - Gr[[3]]
  ## uniqueness of construct j given the other two: u_j = D / (1 - rho2 of the others)
  u <- D / (1 - rho2[3:1])                               # u_1, u_2, u_3
  Gu <- lapply(1:3, function(j) (G + u[j] * Gr[[4 - j]]) / (1 - rho2[4 - j]))
  list(D = D, rho2 = rho2, kappa = kap, W = W, G = G, grad = G[lower.tri(G)], u = u, Gu = Gu)
}
## brute force over all ordered a!=b, c!=d, e!=f
sextad_brute <- function(S, pp) {
  bl <- blocks_of(pp); num <- 0; den <- 0; el <- c(); tri <- 0
  for (a in bl[[1]]) for (b in bl[[1]]) if (a != b)
    for (c in bl[[2]]) for (d in bl[[2]]) if (c != d)
      for (e in bl[[3]]) for (f in bl[[3]]) if (e != f) {
        dd <- det(S[c(a, c, e), c(b, d, f)]); w <- S[a, b] * S[c, d] * S[e, f]
        num <- num + dd; den <- den + w; el <- c(el, dd / w)
        tri <- tri + S[a, d] * S[c, f] * S[e, b]
      }
  list(D = num / den, elem = el, T = tri, den = den)
}
## statistic, standard errors (influence-function form) and decisions
sx_se <- function(X, pp) {
  n <- nrow(X); S <- cov(X); sx <- sextad_ratio(S, pp)
  Z <- scale(X, center = TRUE, scale = FALSE)
  sef <- function(G) sqrt(sum((0.5 * rowSums((Z %*% G) * Z))^2)) / n
  list(D = sx$D, se = sef(sx$G), u = sx$u, se_u = sapply(sx$Gu, sef), rho2 = sx$rho2, S = S)
}

cat("=====================================================================\n")
cat("(A) Factorisation  Sigma[A,B] = D_A Phi[t(A),t(B)] D_B  for disjoint A, B\n")
cat("=====================================================================\n")
chk_fact <- function(pp, Phi, k) {
  lams <- lapply(pp, function(q) runif(q, 0.4, 1.3) * sample(c(-1, 1), q, replace = TRUE))
  lam <- unlist(lams); tt <- rep(seq_along(pp), pp); p <- sum(pp)
  Sg <- pop_sigma_m(lams, Phi, runif(p, 0.2, 1))
  As <- combn(p, k); err <- 0; nz <- 0; ntot <- 0; rkok <- TRUE
  for (i in seq_len(ncol(As))) {
    A <- As[, i]; rest <- setdiff(1:p, A); Bs <- combn(rest, k)
    for (j in seq_len(ncol(Bs))) {
      B <- Bs[, j]; ntot <- ntot + 1
      lhs <- det(Sg[A, B]); PhiAB <- Phi[tt[A], tt[B]]
      rhs <- prod(lam[c(A, B)]) * det(PhiAB)
      err <- max(err, abs(lhs - rhs))
      rep_blk <- any(duplicated(tt[A])) || any(duplicated(tt[B]))
      if (rep_blk) nz <- max(nz, abs(lhs))
      if (rk(Sg[A, B]) != rk(PhiAB)) rkok <- FALSE
    }
  }
  c(err = err, zero = nz, n = ntot, rank = rkok)
}
set.seed(1)
Phi_pd  <- phi3(0.4, -0.3, 0.55)
Phi_sg  <- phi_dep(0.3)
r2 <- chk_fact(c(3, 2, 3), Phi_pd, 2); r3 <- chk_fact(c(3, 2, 3), Phi_pd, 3)
ok(r2["err"] < 1e-12 && r2["zero"] < 1e-12 && r2["rank"] == 1,
   sprintf("k=2 (tetrads), p=3+2+3, PD Phi: %d pairs (A,B); max |det Sigma[A,B] - prod(lambda) det Phi[t(A),t(B)]| = %.1e; repeated construct => 0; ranks agree", r2["n"], r2["err"]))
ok(r3["err"] < 1e-12 && r3["zero"] < 1e-12 && r3["rank"] == 1,
   sprintf("k=3 (sextads), p=3+2+3, PD Phi: %d pairs (A,B); max error = %.1e; repeated construct => 0; ranks agree", r3["n"], r3["err"]))
r3s <- chk_fact(c(2, 3, 2), Phi_sg, 3)
ok(r3s["err"] < 1e-12, sprintf("k=3, singular Phi (rank 2): max error = %.1e (all 3x3 off-diagonal minors vanish: %s)",
                               r3s["err"], r3s["err"] < 1e-12))
## four constructs: tetrad with rows (s,t), columns (r,q) = tetrad of Phi
Phi4 <- cov2cor(crossprod(matrix(rnorm(24), 6, 4)))
r4 <- chk_fact(c(2, 2, 2, 2), Phi4, 2)
ok(r4["err"] < 1e-12, sprintf("four constructs, k=2: max error = %.1e (includes the type phi_sr phi_tq - phi_sq phi_tr)", r4["err"]))

cat("\n=====================================================================\n")
cat("(B) The types of tetrads with three constructs; Sylvester's identity\n")
cat("=====================================================================\n")
set.seed(2)
pp <- c(3, 3, 3); bl <- blocks_of(pp)
lams <- list(c(0.9, 0.7, 0.5), c(0.8, 0.6, 1.1), c(1.2, 0.5, 0.7)); lam <- unlist(lams)
for (nm in c("PD", "singular")) {
  Phi <- if (nm == "PD") Phi_pd else Phi_sg
  Sg <- pop_sigma_m(lams, Phi)
  a <- 1; b <- 2; c <- 4; d <- 6; e <- 8; f <- 9
  t12 <- Sg[a, b] * Sg[c, d] - Sg[a, d] * Sg[c, b]
  t13 <- Sg[a, b] * Sg[e, f] - Sg[a, f] * Sg[e, b]
  t1_23 <- Sg[a, b] * Sg[c, f] - Sg[a, f] * Sg[c, b]
  t1_32 <- Sg[a, b] * Sg[e, d] - Sg[a, d] * Sg[e, b]
  sx <- det(Sg[c(a, c, e), c(b, d, f)])
  pc <- Phi[2, 3] - Phi[1, 2] * Phi[1, 3]
  ok(abs(t12 - lam[a] * lam[b] * lam[c] * lam[d] * (1 - Phi[1, 2]^2)) < 1e-12 &&
     abs(t13 - lam[a] * lam[b] * lam[e] * lam[f] * (1 - Phi[1, 3]^2)) < 1e-12,
     sprintf("%s: cross tetrads = prod(lambda) (1 - phi_st^2)", nm))
  ok(abs(t1_23 - lam[a] * lam[b] * lam[c] * lam[f] * pc) < 1e-12 &&
     abs(t1_32 - lam[a] * lam[b] * lam[e] * lam[d] * pc) < 1e-12,
     sprintf("%s: mixed tetrads (2,1,1) = prod(lambda) (phi_23 - phi_12 phi_13) = %.4f x prod(lambda)", nm, pc))
  ok(abs(Sg[a, b] * sx - (t12 * t13 - t1_23 * t1_32)) < 1e-12,
     sprintf("%s: sigma_ab x sextad = tau12 tau13 - tau1|23 tau1|32  (sextad/prod = %.6f, det Phi = %.6f)",
             nm, sx / prod(lam[c(a, b, c, d, e, f)]), det(Phi)))
  r2p <- pc^2 / ((1 - Phi[1, 2]^2) * (1 - Phi[1, 3]^2))
  ok(abs(t1_23 * t1_32 / (t12 * t13) - r2p) < 1e-12,
     sprintf("%s: ratio of tetrads tau1|23 tau1|32 / (tau12 tau13) = squared partial correlation rho^2_23.1 = %.6f", nm, r2p))
}
## Sylvester for an arbitrary symmetric matrix (no model)
A <- crossprod(matrix(rnorm(81), 9, 9)); a <- 2; b <- 3; c <- 5; d <- 4; e <- 7; f <- 9
lhs <- A[a, b] * det(A[c(a, c, e), c(b, d, f)])
rhs <- (A[a, b] * A[c, d] - A[a, d] * A[c, b]) * (A[a, b] * A[e, f] - A[a, f] * A[e, b]) -
  (A[a, b] * A[c, f] - A[a, f] * A[c, b]) * (A[a, b] * A[e, d] - A[a, d] * A[e, b])
ok(abs(lhs - rhs) < 1e-8 * abs(lhs), "arbitrary symmetric matrix: a_ab x sextad = 2x2 determinant of tetrads")
## no tetrad vanishes under a three-way dependency with distinct pairs, except the model tetrads
Sg <- pop_sigma_m(lams, Phi_sg); tt <- rep(1:3, pp); quads <- combn(9, 4); nzero <- 0; nmodel <- 0; minabs <- Inf
for (h in seq_len(ncol(quads))) {
  q <- quads[, h]
  spl <- list(list(q[c(1, 2)], q[c(3, 4)]), list(q[c(1, 3)], q[c(2, 4)]), list(q[c(1, 4)], q[c(2, 3)]))
  for (s in spl) {
    v <- det(Sg[s[[1]], s[[2]]]); is_model <- tt[s[[1]]][1] == tt[s[[1]]][2] || tt[s[[2]]][1] == tt[s[[2]]][2]
    if (is_model) { nmodel <- nmodel + 1; nzero <- nzero + (abs(v) > 1e-12) } else minabs <- min(minabs, abs(v))
  }
}
ok(nzero == 0 && minabs > 1e-3,
   sprintf("singular Phi, distinct pairs: %d model tetrads vanish, the other %d tetrads are all non-zero (min |tetrad| = %.4f)",
           nmodel, 3 * ncol(quads) - nmodel, minabs))

cat("\n=====================================================================\n")
cat("(C) Linear dependence among three constructs: equivalent forms\n")
cat("=====================================================================\n")
dep_report <- function(Phi, nm) {
  R2 <- 1 - 1 / diag(solve(Phi + diag(1e-14, 3)))
  u  <- sapply(1:3, function(j) det(Phi) / det(Phi[-j, -j]))
  pcor <- function(s, t, r) (Phi[s, t] - Phi[s, r] * Phi[t, r]) / sqrt((1 - Phi[s, r]^2) * (1 - Phi[t, r]^2))
  cat(sprintf("  %-34s phi = (%5.3f, %5.3f, %5.3f)  det = %8.5f  eig_min = %8.5f\n", nm, Phi[1, 2], Phi[1, 3], Phi[2, 3],
              det(Phi), min(eigen(Phi)$values)))
  cat(sprintf("  %-34s u_j = (%6.4f, %6.4f, %6.4f)   partial cor: 23.1 = %6.3f, 13.2 = %6.3f, 12.3 = %6.3f\n", "",
              u[1], u[2], u[3], pcor(2, 3, 1), pcor(1, 3, 2), pcor(1, 2, 3)))
  invisible(list(u = u, pc = c(pcor(2, 3, 1), pcor(1, 3, 2), pcor(1, 2, 3))))
}
d1 <- dep_report(phi_dep(0.3), "xi3 = (xi1+xi2)/sd, phi12 = .3")
d2 <- dep_report(phi3(0, sqrt(.5), sqrt(.5)), "xi3 = (xi1+xi2)/sqrt2, phi12 = 0")
d3 <- dep_report(phi3(-.5, -.5, -.5), "xi1+xi2+xi3 = 0")
d4 <- dep_report(phi3(.5, .5, .5), "all phi = +.5 (same squares)")
d5 <- dep_report(phi_dep(0.3, R2 = 0.9), "R^2_3.12 = .9, phi12 = .3")
ok(max(abs(c(d1$u, d2$u, d3$u))) < 1e-12 && all(abs(abs(c(d1$pc, d2$pc, d3$pc)) - 1) < 1e-7),
   "det Phi = 0 with distinct pairs: u_j = 0 for every j and every partial correlation is +-1")
ok(abs(d4$u[1] - 2 / 3) < 1e-12, "same squared correlations (.25, .25, .25), product positive: det = .5, u_j = 2/3")
ok(abs(d5$u[3] - 0.1) < 1e-12, "u_3 = 1 - R^2_3.12 = det Phi / (1 - phi12^2)")
Phi <- phi3(0.4, -0.3, 0.55)
ok(abs(det(Phi) - (1 - .4^2) * (1 - .3^2) * (1 - ((.55 + .4 * .3) / sqrt((1 - .16) * (1 - .09)))^2)) < 1e-12,
   "det Phi = (1 - phi12^2)(1 - phi13^2)(1 - rho^2_23.1)")
## Gershgorin bound: singular Phi needs max |phi| >= 1/(m-1); attained by equicorrelation -1/(m-1)
for (m in 3:6) {
  E <- matrix(-1 / (m - 1), m, m); diag(E) <- 1
  sub <- E[-1, -1]
  ok(abs(det(E)) < 1e-12 && min(eigen(sub)$values) > 1e-6,
     sprintf("m = %d: equicorrelation -1/(m-1) = %.3f is singular, every %d of the constructs are linearly independent (min eig %.3f)",
             m, -1 / (m - 1), m - 1, min(eigen(sub)$values)))
}
set.seed(3); worst <- Inf
for (i in 1:20000) {
  m <- sample(3:6, 1); P <- cov2cor(crossprod(matrix(rnorm(m * (m + 2)), m + 2, m)))
  worst <- min(worst, min(eigen(P)$values) - (1 - (m - 1) * max(abs(P[lower.tri(P)]))))
}
ok(worst > -1e-10, sprintf("20000 random correlation matrices: eig_min >= 1 - (m-1) max|phi| (min slack %.4f)", worst))
## the 'split' representation: three-factor model with singular Phi = two-factor model
## in which the indicators of block 3 load on both factors (proportional loadings)
Phi <- phi_dep(0.3, w = c(1, 2)); w <- eigen(Phi)$vectors[, 3]; al <- -w[1] / w[3]; be <- -w[2] / w[3]
th <- runif(9, .2, 1); S3 <- pop_sigma_m(lams, Phi, th)
L2 <- matrix(0, 9, 2); L2[1:3, 1] <- lams[[1]]; L2[4:6, 2] <- lams[[2]]; L2[7:9, ] <- cbind(al * lams[[3]], be * lams[[3]])
S2 <- L2 %*% Phi[1:2, 1:2] %*% t(L2) + diag(th)
ok(max(abs(S3 - S2)) < 1e-12, sprintf("proportional split: xi3 = %.3f xi1 + %.3f xi2; Sigma(3 factors) = Sigma(2 factors, block 3 on both); max diff %.1e",
                                      al, be, max(abs(S3 - S2))))

cat("\n=====================================================================\n")
cat("(D) Sextad ratio: population value, closed form, gradient, degenerate case\n")
cat("=====================================================================\n")
set.seed(4)
for (cfg in list(c(2, 2, 2), c(3, 3, 3), c(2, 3, 4), c(4, 2, 3))) {
  lams <- lapply(cfg, function(q) runif(q, 0.4, 1.3)); p <- sum(cfg)
  Phi <- cov2cor(crossprod(matrix(rnorm(15), 5, 3)))
  Sg <- pop_sigma_m(lams, Phi, runif(p, .2, 1))
  sx <- sextad_ratio(Sg, cfg); br <- sextad_brute(Sg, cfg)
  ok(abs(sx$D - det(Phi)) < 1e-12 && abs(br$D - det(Phi)) < 1e-12 && max(abs(br$elem - det(Phi))) < 1e-10,
     sprintf("p = %d+%d+%d: D(Sigma) = det Phi = %.6f (closed form and brute force; all %d elementary sextad ratios equal det Phi)",
             cfg[1], cfg[2], cfg[3], det(Phi), length(br$elem)))
  ok(abs(sx$kappa - Phi[1, 2] * Phi[1, 3] * Phi[2, 3]) < 1e-12 &&
     max(abs(sx$rho2 - c(Phi[1, 2], Phi[1, 3], Phi[2, 3])^2)) < 1e-12,
     "          rho2_st(Sigma) = phi_st^2 and kappa(Sigma) = phi12 phi13 phi23")
  ok(max(abs(sx$u - sapply(1:3, function(j) det(Phi) / det(Phi[-j, -j])))) < 1e-12,
     "          u_j(Sigma) = det Phi / det Phi_(-j) = 1 - R^2_j")
  ## arbitrary symmetric matrix: closed form = brute force
  A <- crossprod(matrix(rnorm(p * p), p, p)) / p + 1
  sa <- sextad_ratio(A, cfg); ba <- sextad_brute(A, cfg)
  ok(abs(sa$D - ba$D) < 1e-10 * max(1, abs(ba$D)), "          arbitrary symmetric matrix: closed form = brute force")
  ## gradient against finite differences, Euler identity
  v0 <- A[lower.tri(A)]
  fD <- function(v) sextad_ratio(vec2sym(v, p), cfg)$D
  gfd <- fd_grad(fD, v0)
  fu <- function(v) sextad_ratio(vec2sym(v, p), cfg)$u[3]
  gufd <- fd_grad(fu, v0)
  ok(max(abs(gfd - sa$grad)) < 1e-5 * max(1, max(abs(gfd))) &&
     max(abs(gufd - sa$Gu[[3]][lower.tri(A)])) < 1e-5 * max(1, max(abs(gufd))),
     sprintf("          analytic gradient of D and of u_3 = finite differences (max abs diff %.1e)", max(abs(gfd - sa$grad))))
  ok(abs(sum(sa$grad * v0)) < 1e-9 * max(1, max(abs(sa$grad * v0))), "          Euler identity: sum_{i<j} G_ij a_ij = 0")
}
## invariance: permutation within blocks, permutation of blocks, block-wise rescaling and reflection
cfg <- c(3, 2, 3); p <- 8; A <- crossprod(matrix(rnorm(64), 8, 8)) / 8 + 1; D0 <- sextad_ratio(A, cfg)$D
perm <- c(3, 1, 2, 5, 4, 8, 6, 7)
ok(abs(sextad_ratio(A[perm, perm], cfg)$D - D0) < 1e-10, "invariance: permutation of indicators within blocks")
bp <- c(4, 5, 1, 2, 3, 6, 7, 8)
ok(abs(sextad_ratio(A[bp, bp], c(2, 3, 3))$D - D0) < 1e-10, "invariance: exchanging blocks")
dl <- rep(c(2, -0.5, 3), cfg)
ok(abs(sextad_ratio(A * tcrossprod(dl), cfg)$D - D0) < 1e-10, "invariance: block-wise rescaling, reflection of a block")
## gradient at the null: non-zero for rank 2, zero for rank 1
lams <- list(c(1, 1, 1), c(1, 1, 1), c(1, 1, 1)); th <- rep(c(.6, .5, .2), 3)
g2 <- sextad_ratio(pop_sigma_m(lams, phi_dep(0.3), th), c(3, 3, 3))$grad
g2b <- sextad_ratio(pop_sigma_m(lams, phi3(1, .5, .5), th), c(3, 3, 3))$grad
g1 <- sextad_ratio(pop_sigma_m(lams, phi3(1, 1, 1), th), c(3, 3, 3))$grad
ok(max(abs(g2)) > 1e-3 && max(abs(g2b)) > 1e-3 && max(abs(g1)) < 1e-12,
   sprintf("gradient of D at det Phi = 0: rank 2 (three-way) max|g| = %.3f, rank 2 (pair collapsed) max|g| = %.3f, rank 1: %.1e",
           max(abs(g2)), max(abs(g2b)), max(abs(g1))))
## ... and zero again at Phi = I (three uncorrelated constructs), where det Phi attains its maximum
sI <- sextad_ratio(pop_sigma_m(lams, diag(3), th), c(3, 3, 3))
ok(abs(sI$D - 1) < 1e-12 && max(abs(sI$grad)) < 1e-12,
   sprintf("gradient of D at Phi = I: D(Sigma) = %.4f, max|g| = %.1e", sI$D, max(abs(sI$grad))))
## collapsed pair (1,2), distinct third construct: G^D(Sigma) = -(1 - phi13^2) G^12(Sigma), so that the
## sextad rule is asymptotically the tetrad-ratio rule for the collapsed pair (both signs, unequal loadings)
lamu <- list(c(.9, .7, .5), c(1.1, .6, .8), c(.4, 1.2, .7)); errG <- 0
for (PhiC in list(phi3(1, .5, .5), phi3(-1, .6, -.6), phi3(1, -.3, -.3))) for (ll in list(lams, lamu)) {
  Sc <- pop_sigma_m(ll, PhiC, th); sc <- sextad_ratio(Sc, c(3, 3, 3))
  G12 <- matrix(0, 9, 9); G12[1:6, 1:6] <- tetrad_ratio(Sc[1:6, 1:6], 3)$G
  errG <- max(errG, max(abs(sc$G + (1 - PhiC[1, 3]^2) * G12)), abs(sc$D))
}
ok(errG < 1e-12, sprintf("pair (1,2) collapsed: G^D = -(1 - phi13^2) G^12 at Sigma (max abs diff %.1e)", errG))
## general loadings (no simple structure): fewer than three factors => all sextads vanish
set.seed(5)
Lg <- matrix(runif(18, .2, 1), 9, 2); Sg <- Lg %*% phi3(.3, 0, 0)[1:2, 1:2] %*% t(Lg) + diag(runif(9, .2, 1))
ok(abs(sextad_ratio(Sg, c(3, 3, 3))$D) < 1e-12, "two factors with arbitrary loadings of all nine indicators: D(Sigma) = 0")
## literal split: block 3 consists of two indicators of xi1 and one of xi2 (there is no xi3)
Ls <- matrix(0, 9, 2); Ls[1:3, 1] <- 1; Ls[4:6, 2] <- 1; Ls[7:8, 1] <- 1; Ls[9, 2] <- 1
Ssp <- Ls %*% matrix(c(1, .3, .3, 1), 2) %*% t(Ls) + diag(th); ssp <- sextad_ratio(Ssp, c(3, 3, 3))
ok(abs(ssp$D) < 1e-12, sprintf("literal split (block 3 = 2 indicators of xi1 + 1 of xi2, phi12 = .3): D = %.1e, pairwise tetrad ratios = (%.3f, %.3f, %.3f)",
                               ssp$D, ssp$rho2[1], ssp$rho2[2], ssp$rho2[3]))
## the same with two indicators of each: here no pairwise tetrad ratio equals one
Ls4 <- matrix(0, 10, 2); Ls4[1:3, 1] <- 1; Ls4[4:6, 2] <- 1; Ls4[7:8, 1] <- 1; Ls4[9:10, 2] <- 1
ss4 <- sextad_ratio(Ls4 %*% matrix(c(1, .3, .3, 1), 2) %*% t(Ls4) + diag(0.5, 10), c(3, 3, 4))
ok(abs(ss4$D) < 1e-12 && max(ss4$rho2) < 0.72,
   sprintf("literal split (block 3 = 2 indicators of xi1 + 2 of xi2, phi12 = .3): D = %.1e, pairwise tetrad ratios = (%.3f, %.3f, %.3f)",
           ss4$D, ss4$rho2[1], ss4$rho2[2], ss4$rho2[3]))
## cross-loadings do not move the null: singular Phi, arbitrary 9 x 3 loading matrix
Lc <- load_mat(list(c(1, 1, 1), c(1, 1, 1), c(1, 1, 1))) + matrix(runif(27, -.3, .3), 9, 3)
ok(abs(sextad_ratio(Lc %*% phi_dep(0.3) %*% t(Lc) + diag(th), c(3, 3, 3))$D) < 1e-12,
   "singular Phi with arbitrary cross-loadings: D(Sigma) = 0")
## error covariances do: within block 3 and across blocks
S0 <- pop_sigma_m(lams, phi_dep(0.3), th); S1 <- S0; S1[7, 8] <- S1[8, 7] <- S0[7, 8] + 0.2
S2 <- S0; S2[1, 7] <- S2[7, 1] <- S0[1, 7] + 0.2
cat(sprintf("  singular Phi + error covariance 0.2: within block 3: D = %.4f; between x1 and x7: D = %.4f\n",
            sextad_ratio(S1, c(3, 3, 3))$D, sextad_ratio(S2, c(3, 3, 3))$D))
## closed forms (D is affine in each single covariance):
##   within block 3:            D = {W3 det Phi + theta (1 - phi12^2)} / (W3 + theta)
##   between a0 in I1, e0 in I3: D = det Phi - theta (phi13 - phi12 phi23) sum_{a != a0} lambda_a sum_{e != e0} lambda_e / (2 W1 W3)
ec_check <- function(ll, Phi, theta, e0, f0, a0) {
  Sg <- pop_sigma_m(ll, Phi, th); W <- sapply(ll, function(l) (sum(l)^2 - sum(l^2)) / 2)
  Sw <- Sg; Sw[6 + e0, 6 + f0] <- Sw[6 + f0, 6 + e0] <- Sg[6 + e0, 6 + f0] + theta
  Sx <- Sg; Sx[a0, 6 + e0] <- Sx[6 + e0, a0] <- Sg[a0, 6 + e0] + theta
  fw <- (W[3] * det(Phi) + theta * (1 - Phi[1, 2]^2)) / (W[3] + theta)
  fx <- det(Phi) - theta * (Phi[1, 3] - Phi[1, 2] * Phi[2, 3]) * (sum(ll[[1]]) - ll[[1]][a0]) * (sum(ll[[3]]) - ll[[3]][e0]) / (2 * W[1] * W[3])
  c(within = sextad_ratio(Sw, c(3, 3, 3))$D, fw = fw, cross = sextad_ratio(Sx, c(3, 3, 3))$D, fx = fx)
}
eA <- ec_check(lams, phi_dep(0.3), 0.2, 1, 2, 1); eB <- ec_check(lams, phi3(-.5, -.5, -.5), 0.2, 1, 2, 1)
eU <- ec_check(lamu, phi3(0.4, -0.3, 0.55), -0.15, 2, 3, 3)
ok(max(abs(c(eA[1] - eA[2], eA[3] - eA[4], eB[1] - eB[2], eB[3] - eB[4], eU[1] - eU[2], eU[3] - eU[4]))) < 1e-12,
   sprintf("error covariance 0.2, closed forms = direct computation: population A: within %.4f, cross %.4f; population B: within %.4f, cross %.4f",
           eA[1], eA[3], eB[1], eB[3]))
## rank of a split-half cross-covariance block and canonical correlations
A_ <- c(1, 4, 7); B_ <- c(2, 3, 5, 6, 8, 9)
cc <- function(S, A, B) { ea <- eigen(S[A, A]); eb <- eigen(S[B, B])
  svd(ea$vectors %*% diag(ea$values^-.5) %*% t(ea$vectors) %*% S[A, B] %*% eb$vectors %*% diag(eb$values^-.5) %*% t(eb$vectors))$d }
c0 <- cc(S0, A_, B_); c1 <- cc(pop_sigma_m(lams, phi_dep(0.3, R2 = .9), th), A_, B_)
ok(rk(S0[A_, B_]) == 2 && c0[3] < 1e-7 && c1[3] > 1e-3,
   sprintf("split halves A = {1,4,7}, B = rest: canonical correlations (%.3f, %.3f, %.3f) if det Phi = 0; (%.3f, %.3f, %.3f) if R^2 = .9",
           c0[1], c0[2], c0[3], c1[1], c1[2], c1[3]))

cat("\n=====================================================================\n")
cat("(E) Monte Carlo: p = 3+3+3, sextad-ratio test of det Phi = 0\n")
cat("    conclude collective DV iff D - z se > 0 (alpha = .05 two-sided, nominal .025)\n")
cat("    pairwise: tetrad-ratio rule U < 1 for all three pairs; HTMT: all |HTMT(R)| < .85\n")
cat("=====================================================================\n")
gen <- function(n, L, Phi, theta, dist = "normal") {
  ev <- eigen(Phi, symmetric = TRUE); Ah <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)))
  rz <- if (dist == "normal") function(k) rnorm(k) else function(k) (rchisq(k, 3) - 3) / sqrt(6)
  Xi <- matrix(rz(n * ncol(L)), n) %*% t(Ah)
  Xi %*% t(L) + matrix(rz(n * nrow(L)), n) %*% diag(sqrt(theta))
}
one_rep <- function(n, L, Phi, theta, dist, pp, z) {
  X <- gen(n, L, Phi, theta, dist); r <- sx_se(X, pp); bl <- blocks_of(pp)
  pr <- list(c(1, 2), c(1, 3), c(2, 3)); pw <- logical(3); ht <- numeric(3); R <- cov2cor(r$S)
  for (h in 1:3) {
    ii <- c(bl[[pr[[h]][1]]], bl[[pr[[h]][2]]]); t2 <- tr_se(X[, ii], pp[pr[[h]][1]])
    pw[h] <- (t2$rho2 + z * t2$se) < 1
    ht[h] <- htmt(R[ii, ii], pp[pr[[h]][1]])
  }
  c(D = r$D, se = r$se, rej = (r$D - z * r$se) > 0, u3 = r$u[3], se_u3 = r$se_u[3],
    rej_u = (r$u[3] - z * r$se_u[3]) > 0, pair = all(pw), htmt = all(abs(ht) < 0.85))
}
lam_eq <- list(c(1, 1, 1), c(1, 1, 1), c(1, 1, 1)); th_eq <- rep(c(.6, .5, .2), 3)
lam_het <- list(c(.9, .7, .5), c(.9, .7, .5), c(.9, .7, .5)); th_het <- 1 - unlist(lam_het)^2
pops <- list(
  A  = list(lab = "A: det=0, xi3=(xi1+xi2)/sd, phi12=.3",   Phi = phi_dep(0.3),            lam = lam_eq,  th = th_eq,  dist = "normal"),
  B  = list(lab = "B: det=0, xi1+xi2+xi3=0 (all phi=-.5)",  Phi = phi3(-.5, -.5, -.5),     lam = lam_eq,  th = th_eq,  dist = "normal"),
  C  = list(lab = "C: as A, loadings (.9,.7,.5)",            Phi = phi_dep(0.3),            lam = lam_het, th = th_het, dist = "normal"),
  D  = list(lab = "D: as A, skewed (chi2_3) data",           Phi = phi_dep(0.3),            lam = lam_eq,  th = th_eq,  dist = "chisq"),
  E  = list(lab = "E: det=0, pair collapsed (1,.5,.5)",     Phi = phi3(1, .5, .5),         lam = lam_eq,  th = th_eq,  dist = "normal"),
  F  = list(lab = "F: rank 1, all phi = 1",                 Phi = phi3(1, 1, 1),           lam = lam_eq,  th = th_eq,  dist = "normal"),
  G  = list(lab = "G: R2_3.12=.9, phi12=.3",                 Phi = phi_dep(0.3, R2 = 0.9),  lam = lam_eq,  th = th_eq,  dist = "normal"),
  H  = list(lab = "H: R2_3.12=.8, phi12=.3",                 Phi = phi_dep(0.3, R2 = 0.8),  lam = lam_eq,  th = th_eq,  dist = "normal"),
  I  = list(lab = "I: phi=(.3,.5,.5), det=.56",              Phi = phi3(.3, .5, .5),        lam = lam_eq,  th = th_eq,  dist = "normal"))
z <- qnorm(0.975); pp <- c(3, 3, 3); ns <- c(100, 200, 400, 800, 1600)
t0 <- proc.time()[3]; res <- list()
for (nm in names(pops)) {
  P <- pops[[nm]]; L <- load_mat(P$lam); Sg <- pop_sigma_m(P$lam, P$Phi, P$th)
  sx <- sextad_ratio(Sg, pp); om2 <- drop(t(sx$grad) %*% omega_nt(Sg) %*% sx$grad)
  R <- cov2cor(Sg); bl <- blocks_of(pp)
  hp <- sapply(list(c(1, 2), c(1, 3), c(2, 3)), function(q) { ii <- c(bl[[q[1]]], bl[[q[2]]]); htmt(R[ii, ii], 3) })
  ## 1 - R^2_3.12 as a residual variance (generalised inverse: also valid if phi12^2 = 1)
  sv <- svd(P$Phi[1:2, 1:2]); dinv <- ifelse(sv$d > 1e-10, 1 / sv$d, 0)
  u3pop <- 1 - drop(P$Phi[3, 1:2] %*% sv$v %*% diag(dinv) %*% t(sv$u) %*% P$Phi[1:2, 3])
  cat(sprintf("\n%s\n  population: phi = (%.3f, %.3f, %.3f), det Phi = D(Sigma) = %.4f, 1 - R2_3.12 = %.4f, HTMT(P) = (%.3f, %.3f, %.3f), omega^2_NT = %.4f\n",
              P$lab, P$Phi[1, 2], P$Phi[1, 3], P$Phi[2, 3], sx$D, u3pop, hp[1], hp[2], hp[3], om2))
  cat("     n   mean(D)   n*var(D)  mean(se)/sd(D)  DV3(D)  DV3(u3)  pairs   HTMT.85  asy.power  med(u3)\n")
  cnt <- NULL
  for (n in ns) {
    out <- do.call(rbind, mclapply(1:REPS, function(i) one_rep(n, L, P$Phi, P$th, P$dist, pp, z),
                                   mc.cores = CORES, mc.set.seed = TRUE))
    ap <- if (om2 > 1e-12) pnorm(sqrt(n) * sx$D / sqrt(om2) - z) else NA
    cat(sprintf("  %4d  %8.4f  %8.4f  %8.3f       %6.3f  %6.3f   %6.3f  %6.3f   %6.3f    %7.4f\n", n, mean(out[, "D"]),
                n * var(out[, "D"]), mean(out[, "se"]) / sd(out[, "D"]), mean(out[, "rej"]), mean(out[, "rej_u"]),
                mean(out[, "pair"]), mean(out[, "htmt"]), ap, median(out[, "u3"])))
    res[[paste(nm, n)]] <- c(n = n, colMeans(out))
    cnt <- rbind(cnt, c(n, sum(out[, "rej"]), sum(out[, "pair"]), sum(out[, "htmt"])))
  }
  cat(sprintf("  counts out of %d:  DV3(D) = %s;  pairs = %s;  HTMT.85 = %s\n", REPS, paste(cnt[, 2], collapse = ", "),
              paste(cnt[, 3], collapse = ", "), paste(cnt[, 4], collapse = ", ")))
}
cat(sprintf("\nMonte Carlo: %d replications per cell, %.0f s\n", REPS, proc.time()[3] - t0))
cat("DV3(D): D - z se(D) > 0;  u3 = D / (1 - rho2_12) estimates 1 - R2_3.12 if phi12^2 < 1, DV3(u3): u3 - z se(u3) > 0;\n")
cat("med(u3): median of u3. In E and F the denominator 1 - rho2_12 tends to zero and u3 is not a regular estimator.\n")
