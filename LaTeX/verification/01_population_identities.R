# Population identities: tetrad classification, rho^2 = phi^2, HTMT / HTMT2 limits.
source("tr_funs.R")
cat("== 01 population identities ==\n")

l1 <- c(0.9, 0.5, 0.7); l2 <- c(0.4, 0.8, 0.6, 1.3)   # unequal loadings, p1 = 3, p2 = 4
th <- c(0.3, 0.9, 0.5, 0.7, 0.2, 0.6, 1.1)
p1 <- 3; p2 <- 4; p <- 7
lam <- c(l1, l2); blk <- c(rep(1, p1), rep(2, p2))

## --- (1) classification of all tetrads of four distinct indicators ----------
maxdev <- 0; cnt <- c(vanish_31_40 = 0, cross_phi = 0, cross_free = 0)
for (phi in c(-1, -0.4, 0, 0.6, 0.8, 1)) {
  Sg <- pop_sigma(l1, l2, phi, th)
  quads <- combn(p, 4)
  for (u in 1:ncol(quads)) {
    q <- quads[, u]; i <- q[1]; j <- q[2]; k <- q[3]; l <- q[4]
    # three pairings (ij|kl), (ik|jl), (il|jk)
    pr <- list(c(i, j, k, l), c(i, k, j, l), c(i, l, j, k))
    prd <- sapply(pr, function(z) Sg[z[1], z[2]] * Sg[z[3], z[4]])
    within <- sapply(pr, function(z) blk[z[1]] == blk[z[2]] && blk[z[3]] == blk[z[4]])
    n1 <- sum(blk[q] == 1)
    L4 <- prod(lam[q])
    if (n1 %in% c(0, 1, 3, 4)) {
      # all three tetrads must vanish
      dev <- max(abs(outer(prd, prd, "-")))
      if (phi == 0.6) cnt[1] <- cnt[1] + 1
    } else {
      # exactly one pairing is within x within; the other two are cross x cross
      w <- which(within); x <- which(!within)
      stopifnot(length(w) == 1, length(x) == 2)
      dev <- max(abs(prd[w] - prd[x] - L4 * (1 - phi^2)),   # two cross tetrads
                 abs(prd[x[1]] - prd[x[2]]))                 # cross x cross tetrad
      if (phi == 0.6) { cnt[2] <- cnt[2] + 2; cnt[3] <- cnt[3] + 1 }
    }
    maxdev <- max(maxdev, dev)
  }
}
cat("classification: max |deviation from predicted tetrad values| over all quadruples and phi:",
    format(maxdev, digits = 3), "\n")
cat("counts (p1=3,p2=4): quadruples with >=3 in one block:", cnt[1],
    "| phi-dependent cross tetrads:", cnt[2], "(expected", 2 * choose(p1, 2) * choose(p2, 2), ")",
    "| phi-free cross tetrads:", cnt[3], "\n")

## --- (2) rho^2(Sigma) = phi^2 ; 1 - rho^2 = mean cross tetrad / mean within product
for (phi in c(-1, -0.4, 0, 0.6, 0.8, 1)) {
  Sg <- pop_sigma(l1, l2, phi, th)
  a <- tetrad_ratio(Sg, p1); b <- tetrad_ratio_brute(Sg, p1)
  cat(sprintf("phi=%5.2f  rho2 closed=%.12f  brute=%.12f  phi^2=%.4f  1-rho2=%.12f  mean(tau)/mean(wprod)=%.12f\n",
              phi, a$rho2, b$rho2, phi^2, 1 - a$rho2, mean(b$tau) / mean(b$wprod)))
}

## --- (3) mixed-sign loadings: identity still holds when W1*W2 != 0 ----------
l1m <- c(0.9, -0.5, 0.7); l2m <- c(0.4, 0.8, -0.6, 1.3)
Sg <- pop_sigma(l1m, l2m, 0.7, th)
a <- tetrad_ratio(Sg, p1)
cat(sprintf("mixed signs: W1=%.3f W2=%.3f rho2=%.12f (phi^2=0.49); HTMT=%s\n",
            a$W1, a$W2, a$rho2, format(suppressWarnings(htmt(Sg, p1)))))
# degenerate case W1 = 0: loadings (1, -1/2, 1) => sum_{a<b} l_a l_b = 0
cat("degenerate W1 for loadings (1,-.5,1):", sum(combn(c(1, -0.5, 1), 2, prod)), "\n")

## --- (4) HTMT limit: phi*sqrt((1+c1)(1+c2)), c_k = v_k/((p_k-1) m_k) ---------
cfun <- function(l) { pk <- length(l); m <- mean(combn(l, 2, prod)); v <- mean((l - mean(l))^2); v / ((pk - 1) * m) }
for (phi in c(0.6, 0.8, 1)) {
  Sg <- pop_sigma(l1, l2, phi, th)
  cat(sprintf("phi=%.2f  HTMT(Sigma)=%.10f  formula=%.10f  HTMT2(Sigma)=%.10f  sqrt(rho2)=%.10f\n",
              phi, htmt(Sg, p1), phi * sqrt((1 + cfun(l1)) * (1 + cfun(l2))),
              htmt2(Sg, p1), sqrt(tetrad_ratio(Sg, p1)$rho2)))
}
# example used in the text: standardized loadings (.9,.6,.3) in both blocks
le <- c(0.9, 0.6, 0.3)
Sg <- pop_sigma(le, le, 1, 1 - le^2)
cat(sprintf("example loadings (.9,.6,.3)x2: inflation factor = %.6f (=12/11=%.6f); phi threshold = %.6f; HTMT at phi=1: %.6f; at phi=.95: %.6f\n",
            (1 + cfun(le)), 12 / 11, 1 / (1 + cfun(le)), htmt(Sg, 3),
            htmt(pop_sigma(le, le, 0.95, 1 - le^2), 3)))
# tau-equivalent loadings: HTMT is exact
Sg <- pop_sigma(rep(1, 3), rep(1, 3), 0.8, c(.6, .5, .2, .6, .5, .2))
cat(sprintf("study design (loadings 1, uniq .6,.5,.2), phi=.8: HTMT(cov)=%.10f  HTMT(cor)=%.10f  rho(cov)=%.10f  rho(cor)=%.10f\n",
            htmt(Sg, 3), htmt(cov2cor(Sg), 3), sqrt(tetrad_ratio(Sg, 3)$rho2),
            sqrt(tetrad_ratio(cov2cor(Sg), 3)$rho2)))

## --- (5) exact sample identity between rho2 and HTMT^2 ----------------------
set.seed(1)
A <- crossprod(matrix(rnorm(70), 10, 7)) / 10
a <- tetrad_ratio(A, p1); C <- A[1:3, 4:7]
htmt_sq <- mean(C)^2 / ((a$W1 / choose(p1, 2)) * (a$W2 / choose(p2, 2)))   # HTMT^2 without the sqrt
rhs <- p1 * p2 / ((p1 - 1) * (p2 - 1)) * htmt_sq -
  (sum(rowSums(C)^2) + sum(colSums(C)^2) - sum(C^2)) / (4 * a$W1 * a$W2)
cat(sprintf("identity rho2 = p1p2/((p1-1)(p2-1)) HTMT^2 - (sum r^2 + sum k^2 - sum C^2)/(4 W1 W2): %.12f vs %.12f\n",
            a$rho2, rhs))

## --- (6) HTMT2^2 = geometric mean of elementary ratios; rho2 = weighted arithmetic mean
B <- abs(A); diag(B) <- diag(A) + 5                      # all positive entries
b <- tetrad_ratio_brute(B, p1)
w <- rep(b$wprod, each = 2)
cat(sprintf("HTMT2^2=%.12f  geomean(q)=%.12f | rho2=%.12f  weighted mean(q)=%.12f\n",
            htmt2(B, p1)^2, exp(mean(log(b$q))), tetrad_ratio(B, p1)$rho2, sum(w * b$q) / sum(w)))

## --- (7) p1 = p2 = 2 -------------------------------------------------------
B2 <- B[c(1, 2, 4, 5), c(1, 2, 4, 5)]
q1 <- B2[1, 3] * B2[2, 4] / (B2[1, 2] * B2[3, 4]); q2 <- B2[1, 4] * B2[2, 3] / (B2[1, 2] * B2[3, 4])
cat(sprintf("2+2: rho2=%.10f (q+q')/2=%.10f | HTMT2^2=%.10f sqrt(qq')=%.10f | HTMT^2=%.10f (Spearman mean form)^2=%.10f\n",
            tetrad_ratio(B2, 2)$rho2, (q1 + q2) / 2, htmt2(B2, 2)^2, sqrt(q1 * q2), htmt(B2, 2)^2,
            (sum(B2[1:2, 3:4]) / (4 * sqrt(B2[1, 2] * B2[3, 4])))^2))
