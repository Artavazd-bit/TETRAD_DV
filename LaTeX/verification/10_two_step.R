## 10_two_step.R
## Numerical checks for the two-step procedure (tetrad_two_step.tex):
##   step 1: specification test of the measurement model with the tetrads that
##           vanish for every phi ("model tetrads"),
##   step 2: tetrad-ratio test of phi^2 = 1.
## Base R only. Run from this directory:  Rscript 10_two_step.R > 10_out.txt
source("tr_funs.R")
suppressWarnings(RNGkind("L'Ecuyer-CMRG"))
set.seed(20261130)
library(parallel)
CORES <- 4
REPS  <- 4000

ok <- function(cond, msg) cat(sprintf("  [%s] %s\n", if (isTRUE(cond)) "ok" else "FAIL", msg))
rk <- function(M) qr(M, tol = 1e-9)$rank

## ---- index helpers ----------------------------------------------------------
pairs_of <- function(p) which(lower.tri(matrix(0, p, p)), arr.ind = TRUE)
pos_fun  <- function(p) {
  idx <- pairs_of(p); P <- matrix(0L, p, p); P[idx] <- seq_len(nrow(idx)); P + t(P)
}
## design matrix of the log-linear form: log s_ij = u_i + u_j + u_0 * 1{cross}
design_X <- function(p1, p2) {
  p <- p1 + p2; idx <- pairs_of(p); m <- nrow(idx)
  X <- matrix(0, m, p + 1)
  X[cbind(1:m, idx[, 1])] <- 1
  X[cbind(1:m, idx[, 2])] <- 1
  blk <- c(rep(1, p1), rep(2, p2))
  X[, p + 1] <- as.numeric(blk[idx[, 1]] != blk[idx[, 2]])
  X
}
## all tetrads, as positions (plus1, plus2, minus1, minus2) in the pair vector:
## tetrad = s[plus1]*s[plus2] - s[minus1]*s[minus2]
tetrad_sets <- function(p1, p2) {
  p <- p1 + p2; P <- pos_fun(p); blk <- c(rep(1, p1), rep(2, p2))
  model <- list(); cross <- list()
  quads <- combn(p, 4)
  for (h in seq_len(ncol(quads))) {
    q <- quads[, h]; i <- q[1]; j <- q[2]; k <- q[3]; l <- q[4]
    pr <- list(c(P[i, j], P[k, l]), c(P[i, k], P[j, l]), c(P[i, l], P[j, k]))
    if (sum(blk[q] == 1) == 2) {          # i<j in block 1, k<l in block 2
      cross[[length(cross) + 1]] <- c(pr[[1]], pr[[2]])
      cross[[length(cross) + 1]] <- c(pr[[1]], pr[[3]])
      model[[length(model) + 1]] <- c(pr[[2]], pr[[3]])   # homogeneity between
    } else {                              # >= 3 indicators in one block
      model[[length(model) + 1]] <- c(pr[[1]], pr[[2]])
      model[[length(model) + 1]] <- c(pr[[1]], pr[[3]])
      model[[length(model) + 1]] <- c(pr[[2]], pr[[3]])
    }
  }
  list(model = do.call(rbind, model), cross = do.call(rbind, cross))
}
to_B <- function(tet, m) {                # constant contrast matrix (0, +1, -1)
  B <- matrix(0, nrow(tet), m); r <- seq_len(nrow(tet))
  for (cc in 1:2) B[cbind(r, tet[, cc])] <- B[cbind(r, tet[, cc])] + 1
  for (cc in 3:4) B[cbind(r, tet[, cc])] <- B[cbind(r, tet[, cc])] - 1
  B
}
tet_val <- function(s, tet) s[tet[, 1]] * s[tet[, 2]] - s[tet[, 3]] * s[tet[, 4]]
tet_jac <- function(s, tet) {
  J <- matrix(0, nrow(tet), length(s)); r <- seq_len(nrow(tet))
  J[cbind(r, tet[, 1])] <- J[cbind(r, tet[, 1])] + s[tet[, 2]]
  J[cbind(r, tet[, 2])] <- J[cbind(r, tet[, 2])] + s[tet[, 1]]
  J[cbind(r, tet[, 3])] <- J[cbind(r, tet[, 3])] - s[tet[, 4]]
  J[cbind(r, tet[, 4])] <- J[cbind(r, tet[, 4])] - s[tet[, 3]]
  J
}
basis_rows <- function(B) {               # data-free choice of independent rows
  q <- qr(t(B), tol = 1e-9); sort(q$pivot[seq_len(q$rank)])
}

## ---- estimators of Omega ----------------------------------------------------
omega_adf <- function(Xd, idx) {
  Z <- scale(Xd, center = TRUE, scale = FALSE); n <- nrow(Z)
  Pm <- Z[, idx[, 1]] * Z[, idx[, 2]]
  crossprod(Pm) / n - tcrossprod(colMeans(Pm))
}
omega_nt_fast <- function(S, idx) {
  r <- idx[, 1]; cc <- idx[, 2]
  S[r, r] * S[cc, cc] + S[r, cc] * S[cc, r]
}

## ---- step 1 statistics ------------------------------------------------------
## log-linear (GLS) form: T_M (two-factor structure), T_1 (one-factor structure),
## Z_0 = z statistic of u_0 = log|phi|
spec_stats <- function(s, Omega, n, X) {
  if (any(s <= 0)) return(c(TM = NA, T1 = NA, Z0 = NA, phi2 = NA))
  l <- log(s); W <- solve(Omega / tcrossprod(s))
  fit <- function(Xm) {
    XtW <- crossprod(Xm, W); A <- XtW %*% Xm
    th <- solve(A, XtW %*% l); r <- l - Xm %*% th
    list(th = drop(th), T = n * drop(crossprod(r, W %*% r)), Ainv = solve(A))
  }
  f2 <- fit(X); f1 <- fit(X[, -ncol(X), drop = FALSE]); k <- ncol(X)
  c(TM = f2$T, T1 = f1$T, Z0 = f2$th[k] / sqrt(f2$Ainv[k, k] / n),
    phi2 = exp(2 * f2$th[k]))
}
## the same T_M written with contrasts K (rows span the row space of B_0)
spec_K <- function(s, Omega, n, K) {
  l <- log(s); Ol <- Omega / tcrossprod(s); k <- K %*% l
  n * drop(crossprod(k, solve(K %*% Ol %*% t(K), k)))
}
## Wald statistic of tetrad DIFFERENCES for a fixed set of tetrads
wald_diff <- function(s, Omega, n, tet) {
  t0 <- tet_val(s, tet); J <- tet_jac(s, tet)
  n * drop(crossprod(t0, solve(J %*% Omega %*% t(J), t0)))
}
## Wald statistic of ALL model tetrad differences, generalised inverse with the
## rank fixed at r (eigen-truncation after scaling the tetrads to unit variance)
wald_trunc <- function(s, Omega, n, tet, r) {
  t0 <- tet_val(s, tet); J <- tet_jac(s, tet); V <- J %*% Omega %*% t(J)
  d <- 1 / sqrt(diag(V)); e <- eigen(V * tcrossprod(d), symmetric = TRUE)
  z <- crossprod(e$vectors[, seq_len(r), drop = FALSE], d * t0)
  n * sum(z^2 / e$values[seq_len(r)])
}

cat("=====================================================================\n")
cat("(A) Counts and ranks of the constant contrast matrices\n")
cat("    m0 = number of model tetrads, rM = p(p-3)/2 - 1\n")
cat("=====================================================================\n")
cfg <- rbind(c(2, 2), c(2, 3), c(3, 3), c(2, 4), c(3, 4), c(4, 4), c(3, 5), c(5, 5), c(2, 6), c(4, 7))
for (h in seq_len(nrow(cfg))) {
  p1 <- cfg[h, 1]; p2 <- cfg[h, 2]; p <- p1 + p2; m <- p * (p - 1) / 2
  ts <- tetrad_sets(p1, p2); B0 <- to_B(ts$model, m); B <- to_B(ts$cross, m); X <- design_X(p1, p2)
  K <- choose(p1, 2) * choose(p2, 2)
  m0 <- 3 * (choose(p1, 4) + choose(p2, 4) + choose(p1, 3) * p2 + p1 * choose(p2, 3)) + K
  rM <- p * (p - 3) / 2 - 1
  good <- nrow(B0) == m0 && rk(B0) == rM && rk(X) == p + 1 && max(abs(B0 %*% X)) == 0 &&
    rk(rbind(B0, B)) == rM + 1 && rk(B) == rM + 1 && max(abs(B %*% X[, 1:p])) == 0 &&
    all(abs(B %*% X[, p + 1] + 2) < 1e-12)
  ok(good, sprintf("%d+%d: m0=%3d, rank(B0)=%2d (rM=%2d), rank(X)=%2d, B0 X=0, rank(B0;B)=rank(B)=%2d, B X1=0, B x0=-2",
                   p1, p2, nrow(B0), rk(B0), rM, rk(X), rk(B)))
}

cat("\n=====================================================================\n")
cat("(B) Structure: sigma_ab = c1 mu_a mu_b, sigma_cd = c2 mu_c mu_d, sigma_ac = mu_a mu_c\n")
cat("=====================================================================\n")
struct_sigma <- function(mu, p1, c1, c2) {
  p <- length(mu); S <- tcrossprod(mu); i1 <- 1:p1; i2 <- (p1 + 1):p
  S[i1, i1] <- c1 * S[i1, i1]; S[i2, i2] <- c2 * S[i2, i2]; diag(S) <- 0; S
}
for (case in list(c(3, 3, 1.3, 1.1), c(3, 4, 0.7, 0.9), c(4, 4, -1.2, 0.8), c(2, 3, 2, -0.5), c(3, 3, 1, 1))) {
  p1 <- case[1]; p2 <- case[2]; c1 <- case[3]; c2 <- case[4]; p <- p1 + p2
  mu <- runif(p, 0.4, 1.5) * sample(c(-1, 1), p, replace = TRUE)
  S <- struct_sigma(mu, p1, c1, c2); idx <- pairs_of(p); s <- S[idx]
  ts <- tetrad_sets(p1, p2)
  e1 <- max(abs(tet_val(s, ts$model)))
  ## cross tetrads against mu_a mu_b mu_c mu_d (c1 c2 - 1): recompute by brute force
  br <- tetrad_ratio_brute(S, p1)
  i1 <- 1:p1; i2 <- (p1 + 1):p; pm <- c()
  for (a in i1) for (b in i1) if (a < b) for (cc in i2) for (d in i2) if (cc < d)
    pm <- c(pm, rep(mu[a] * mu[b] * mu[cc] * mu[d] * (c1 * c2 - 1), 2))
  e2 <- max(abs(br$tau - pm))
  e3 <- abs(tetrad_ratio(S, p1)$rho2 - 1 / (c1 * c2))
  rJ <- rk(tet_jac(s, ts$model) / max(abs(s))^1)
  ok(e1 < 1e-12 && e2 < 1e-12 && e3 < 1e-12 && rJ == p * (p - 3) / 2 - 1,
     sprintf("%d+%d, c1=%5.2f, c2=%5.2f: max|model tetrad|=%.1e, cross tetrads=mu^4(c1c2-1) (err %.1e), rho2=1/(c1c2) (err %.1e), rank J0=%d",
             p1, p2, c1, c2, e1, e2, e3, rJ))
}
## rank of the Jacobian of the model tetrads under the two-factor model, incl. phi = 1
for (phi in c(0.7, 0.9, 1, -1)) {
  l1 <- c(0.9, 0.6, 0.3); l2 <- c(0.8, 0.7, 0.5)
  Sg <- pop_sigma(l1, l2, phi, rep(0.5, 6)); s <- Sg[pairs_of(6)]; ts <- tetrad_sets(3, 3)
  ok(rk(tet_jac(s, ts$model)) == 8 && max(abs(tet_val(s, ts$model))) < 1e-14,
     sprintf("two-factor model, unequal loadings, phi=%5.2f: rank J0 = %d, model tetrads vanish", phi, rk(tet_jac(s, ts$model))))
}

cat("\n=====================================================================\n")
cat("(C) Exact identities of the log-linear form on random samples (3+3 and 3+4)\n")
cat("=====================================================================\n")
for (case in list(c(3, 3), c(3, 4))) {
  p1 <- case[1]; p2 <- case[2]; p <- p1 + p2; idx <- pairs_of(p); m <- nrow(idx)
  X <- design_X(p1, p2); ts <- tetrad_sets(p1, p2); B0 <- to_B(ts$model, m)
  l1 <- seq(0.9, 0.6, length.out = p1); l2 <- seq(0.8, 0.5, length.out = p2)
  Sg <- pop_sigma(l1, l2, 0.9, rep(0.5, p)); n <- 300
  Xd <- matrix(rnorm(n * p), n) %*% chol(Sg)
  S <- cov(Xd); s <- S[idx]; Om <- omega_adf(Xd, idx)
  st <- spec_stats(s, Om, n, X)
  rows <- basis_rows(B0); K1 <- B0[rows, , drop = FALSE]
  ## a second basis: random non-singular recombination of another set of rows
  K2 <- matrix(rnorm(length(rows)^2), length(rows)) %*% K1
  e1 <- abs(spec_K(s, Om, n, K1) - st["TM"]); e2 <- abs(spec_K(s, Om, n, K2) - st["TM"])
  e3 <- abs(st["T1"] - st["TM"] - st["Z0"]^2)
  ## invariance: indicator-wise rescaling, permutation within blocks
  dl <- exp(runif(p, -2, 2)); Xr <- sweep(Xd, 2, dl, "*")
  st_r <- spec_stats(cov(Xr)[idx], omega_adf(Xr, idx), n, X)
  pe <- c(sample(1:p1), p1 + sample(1:p2)); Xp <- Xd[, pe]
  st_p <- spec_stats(cov(Xp)[idx], omega_adf(Xp, idx), n, X)
  e4 <- max(abs(st_r[1:3] - st[1:3])); e5 <- max(abs(st_p[1:3] - st[1:3]))
  ok(max(e1, e2, e3) < 1e-7 && e4 < 1e-6 && e5 < 1e-6,
     sprintf("%d+%d: GLS form = contrast form (%.1e), basis-free (%.1e), T1 = TM + Z0^2 (%.1e), rescaling (%.1e), relabelling (%.1e)",
             p1, p2, e1, e2, e3, e4, e5))
  ## the Wald statistic of tetrad differences depends on the tetrads selected
  rows2 <- (nrow(B0):1)[basis_rows(B0[nrow(B0):1, , drop = FALSE])]
  w1 <- wald_diff(s, Om, n, ts$model[rows, , drop = FALSE])
  w2 <- wald_diff(s, Om, n, ts$model[rows2, , drop = FALSE])
  cat(sprintf("       difference form with two different non-redundant sets: %.4f and %.4f (log-linear form: %.4f)\n",
              w1, w2, st["TM"]))
  ## Wald statistic of all model tetrad differences with the rank fixed: invariance
  r0 <- length(rows); wt0 <- wald_trunc(s, Om, n, ts$model, r0)
  wtr <- wald_trunc(cov(Xr)[idx], omega_adf(Xr, idx), n, ts$model, r0)
  wtp <- wald_trunc(cov(Xp)[idx], omega_adf(Xp, idx), n, ts$model, r0)
  ok(abs(wtr - wt0) < 1e-6 * wt0 && abs(wtp - wt0) < 1e-6 * wt0,
     sprintf("%d+%d: rank-fixed Wald statistic of all model tetrad differences = %.4f; rescaling (%.1e), relabelling (%.1e)",
             p1, p2, wt0, abs(wtr - wt0), abs(wtp - wt0)))
}

cat("\n=====================================================================\n")
cat("(D) exp(2 u0_hat) attains the efficiency bound omega_opt^2 (population, normal theory)\n")
cat("=====================================================================\n")
for (case in list(list(c(1, 1, 1), c(1, 1, 1), c(.6, .5, .2, .6, .5, .2), 1),
                  list(c(1, 1, 1), c(1, 1, 1), c(.6, .5, .2, .6, .5, .2), 0.8),
                  list(c(.9, .6, .3), c(.9, .6, .3), 1 - c(.9, .6, .3, .9, .6, .3)^2, 0.8))) {
  l1 <- case[[1]]; l2 <- case[[2]]; th <- case[[3]]; phi <- case[[4]]; p <- 6; idx <- pairs_of(p)
  Sg <- pop_sigma(l1, l2, phi, th); s <- Sg[idx]; Om <- omega_nt(Sg); X <- design_X(3, 3)
  a <- 4 * phi^4 * solve(crossprod(X, solve(Om / tcrossprod(s), X)))[p + 1, p + 1]
  sig <- function(par) pop_sigma(par[1:3], par[4:6], par[7], th)[idx]
  par0 <- c(l1, l2, phi)
  D <- sapply(1:7, function(i) { e <- rep(0, 7); e[i] <- 1e-6; (sig(par0 + e) - sig(par0 - e)) / 2e-6 })
  b <- 4 * phi^2 * solve(crossprod(D, solve(Om, D)))[7, 7]
  g <- tetrad_ratio(Sg, 3)$grad; w2 <- drop(crossprod(g, Om %*% g))
  ok(abs(a - b) / b < 1e-6, sprintf("phi=%.1f, loadings (%s): n*avar exp(2u0)=%.5f, omega_opt^2=%.5f, tetrad ratio omega^2=%.5f",
                                   phi, paste(l1, collapse = ","), a, b, w2))
}

cat("\n=====================================================================\n")
cat("(E) Monte Carlo: study design (3+3, loadings 1, unique variances .6/.5/.2)\n")
cat(sprintf("    %d replications per cell; step 1 at level .05 (8 df); step 2: upper 95%% limit < 1\n", REPS))
cat("=====================================================================\n")
p1 <- 3; p2 <- 3; p <- 6; idx <- pairs_of(p); X <- design_X(p1, p2)
ts <- tetrad_sets(p1, p2); B0 <- to_B(ts$model, nrow(idx)); rowsM <- basis_rows(B0)
tetM <- ts$model[rowsM, , drop = FALSE]; rM <- length(rowsM); critM <- qchisq(0.95, rM)
th0 <- c(.6, .5, .2, .6, .5, .2); l0 <- rep(1, 3)

gen_normal <- function(n, Sigma) matrix(rnorm(n * ncol(Sigma)), n) %*% chol(Sigma)
gen_chisq <- function(n, phi, df = 3) {    # skewed and heavy-tailed factors and errors
  sc <- function(k) (matrix(rchisq(n * k, df), n) - df) / sqrt(2 * df)
  f <- sc(2); xi1 <- f[, 1]; xi2 <- phi * f[, 1] + sqrt(1 - phi^2) * f[, 2]
  E <- sweep(sc(6), 2, sqrt(th0), "*")
  cbind(outer(xi1, l0), outer(xi2, l0)) + E
}
one_rep <- function(Xd, n) {
  S <- cov(Xd); s <- S[idx]
  tr <- tr_se(Xd, p1); dv <- (tr$rho2 + qnorm(0.975) * tr$se) < 1
  Oa <- omega_adf(Xd, idx); On <- omega_nt_fast(S, idx)
  a <- spec_stats(s, Oa, n, X); b <- spec_stats(s, On, n, X)
  wd <- if (all(is.finite(a))) wald_diff(s, Oa, n, tetM) else NA
  wt <- wald_trunc(s, Oa, n, ts$model, rM)
  c(TM_adf = a[["TM"]], TM_nt = b[["TM"]], WD_adf = wd, WT_adf = wt, dv = dv,
    Z0_adf = a[["Z0"]], rho2 = tr$rho2)
}
cell <- function(label, n, gen) {
  r <- t(sapply(seq_len(REPS), function(i) one_rep(gen(n), n)))
  bad <- !is.finite(r[, "TM_adf"])
  r <- r[!bad, , drop = FALSE]
  rejA <- r[, "TM_adf"] > critM; rejN <- r[, "TM_nt"] > critM; rejD <- r[, "WD_adf"] > critM
  rejT <- r[, "WT_adf"] > critM
  dv <- r[, "dv"] == 1
  data.frame(scenario = label, n = n,
             mean_TM = mean(r[, "TM_adf"]),
             rej_M_adf = mean(rejA), rej_M_nt = mean(rejN), rej_M_diff = mean(rejD), rej_M_trunc = mean(rejT),
             dv_ratio = mean(dv), dv_twostep = mean(dv & !rejA), dv_twostep_nt = mean(dv & !rejN),
             dv_twostep_trunc = mean(dv & !rejT),
             dv_eff = mean(r[, "Z0_adf"] < -qnorm(0.975)),
             mean_rho2 = mean(r[, "rho2"]), n_na = sum(bad))
}
S_ok  <- function(phi) pop_sigma(l0, l0, phi, th0)
S_e12 <- { A <- S_ok(1); A[1, 2] <- A[2, 1] <- A[1, 2] + 0.2; A }
S_eall <- { A <- S_ok(1); for (i in 1:2) for (j in (i + 1):3) A[i, j] <- A[j, i] <- A[i, j] + 0.2; A }
S_x14 <- { A <- S_ok(1); A[1, 4] <- A[4, 1] <- A[1, 4] - 0.2; A }
scen <- list(
  "A  model holds, phi=1, normal"            = function(n) gen_normal(n, S_ok(1)),
  "B  model holds, phi=.9, normal"           = function(n) gen_normal(n, S_ok(0.9)),
  "C  phi=1, error cov .2 (x1,x2), normal"   = function(n) gen_normal(n, S_e12),
  "D  phi=1, error cov .2 all pairs block 1" = function(n) gen_normal(n, S_eall),
  "E  phi=1, error cov -.2 (x1,x4), normal"  = function(n) gen_normal(n, S_x14),
  "F  model holds, phi=1, chisq(3)"          = function(n) gen_chisq(n, 1),
  "G  model holds, phi=.9, chisq(3)"         = function(n) gen_chisq(n, 0.9))
grid <- expand.grid(n = c(100, 200, 400, 800, 1600), sc = seq_along(scen))
t0 <- Sys.time()
res <- mclapply(seq_len(nrow(grid)), function(g)
  cell(names(scen)[grid$sc[g]], grid$n[g], scen[[grid$sc[g]]]),
  mc.cores = CORES, mc.set.seed = TRUE)
res <- do.call(rbind, res)
num <- sapply(res, is.numeric); res[num] <- lapply(res[num], function(x) round(x, 3))
options(width = 200)
cat("Columns: mean_TM = mean of T_M (ADF); rej_M_* = rejection rate of step 1 with ADF Omega, normal-theory Omega,\n")
cat("         the Wald statistic of 8 selected tetrad differences (ADF), and the Wald statistic of all 27 tetrad differences\n")
cat("         with a rank-8 truncated inverse (ADF); dv_ratio = P(upper limit < 1), tetrad ratio alone;\n")
cat("         dv_twostep = P(step 1 not rejected and upper limit < 1), step 1 with ADF (_nt: normal-theory; _trunc: truncated Wald) ;\n")
cat("         dv_eff = P(Z0 < -1.96), efficient 1-df statistic of the log-linear form; n_na = samples with a non-positive covariance.\n\n")
print(res, row.names = FALSE)
cat(sprintf("\nMonte Carlo time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

cat("\n=====================================================================\n")
cat("(F) Population values and asymptotic power of step 1 (normal theory, level .05, 8 df)\n")
cat("=====================================================================\n")
K1 <- B0[rowsM, , drop = FALSE]
for (nm in c("S_e12", "S_eall", "S_x14")) {
  Sg <- get(nm); s <- Sg[idx]; Ol <- omega_nt(Sg) / tcrossprod(s); k <- K1 %*% log(s)
  ncp1 <- drop(crossprod(k, solve(K1 %*% Ol %*% t(K1), k)))
  pw <- sapply(c(100, 200, 400, 800, 1600), function(n) 1 - pchisq(critM, rM, ncp = n * ncp1))
  cat(sprintf("  %-7s rho2(Sigma)=%.4f | max|log contrast|=%.4f | ncp per obs=%.5f | power n=100..1600: %s\n",
              nm, tetrad_ratio(Sg, 3)$rho2, max(abs(B0 %*% log(s))), ncp1, paste(sprintf("%.3f", pw), collapse = " ")))
}
