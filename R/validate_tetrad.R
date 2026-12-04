# Standalone validation of tetrad.R
#
# Run with   Rscript R/validate_tetrad.R      (or Rscript Rcode/validate_tetrad.R)
# The script only prints, it does not write any file. Parts (i) to (vi) need
# base R only; dplyr is used if it is installed (the original myboot() needs
# it). Part (vii) uses the project's own data generator and is skipped if
# lavaan or covsim are not installed.
#
#   (i)   population checks on the covariance matrices implied by the design
#   (ii)  analytic vs. finite-difference derivatives
#   (iii) rank checks and invariance of the Wald test
#   (iv)  edge cases
#   (v)   Monte Carlo: delta-method CI and Wald test (Type I error, coverage,
#         power), own generators
#   (vi)  Monte Carlo: bootstrap CIs, own generators
#   (vii) Monte Carlo with generate_data() in the conditions of design.R,
#         with the HTMT as benchmark
#
# Environment variables: TETRAD_VAL_REPS (Monte Carlo replications, default
# 1000), TETRAD_VAL_CORES (parallel workers for (v) to (vii), default: all
# but one, at most 8). With 8 workers the script takes about 5 minutes with
# the default and about 10 minutes with TETRAD_VAL_REPS=2000.

file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
code_dir <- if(length(file_arg) == 1) dirname(file_arg) else if(dir.exists("Rcode")) "Rcode" else "R"
source(file.path(code_dir, "HTMT.R"))
source(file.path(code_dir, "boot.R"))
source(file.path(code_dir, "tetrad.R"))

REPS  <- as.integer(Sys.getenv("TETRAD_VAL_REPS", "1000"))
CORES <- as.integer(Sys.getenv("TETRAD_VAL_CORES",
                               min(8, max(1, parallel::detectCores() - 1))))
if(.Platform$OS.type == "windows") CORES <- 1L
options(width = 200)
t_start <- Sys.time()

n_fail <- 0
check <- function(label, ok){
  if(!isTRUE(ok)) n_fail <<- n_fail + 1
  cat(sprintf("  [%s] %s\n", if(isTRUE(ok)) "ok" else "FAIL", label))
}
# what an expression signals: "none", "warning: ..." or "error: ..."
signal_of <- function(expr){
  tryCatch({ expr; "none" },
           warning = function(w) paste("warning:", conditionMessage(w)),
           error = function(e) paste("error:", conditionMessage(e)))
}

# ---- population model of design.R -----------------------------------------
# two factors, loadings l1 / l2, factor correlation phi, error variances th
popcov <- function(phi, l1 = rep(1, 3), l2 = rep(1, 3),
                   th = c(0.6, 0.5, 0.2, 0.6, 0.5, 0.2)){
  lam <- cbind(c(l1, rep(0, length(l2))), c(rep(0, length(l1)), l2))
  lam %*% matrix(c(1, phi, phi, 1), 2) %*% t(lam) + diag(th)
}
# the statistic functions take data, so evaluate them at a covariance matrix
# through a small data set whose sample covariance matrix is exactly S
data_with_cov <- function(S, n = 50){
  p <- ncol(S)
  z <- scale(matrix(rnorm(n * p), n), center = TRUE, scale = FALSE)
  z <- z %*% solve(chol(cov(z)))
  z %*% chol(S)
}
# tetrad ratio by brute force, straight from the definition
rho2_brute <- function(S, p1){
  p <- ncol(S)
  num <- 0; w1 <- 0; w2 <- 0
  for(a in 1:(p1 - 1)) for(b in (a + 1):p1) w1 <- w1 + S[a, b]
  for(c in (p1 + 1):(p - 1)) for(d in (c + 1):p) w2 <- w2 + S[c, d]
  for(a in 1:(p1 - 1)) for(b in (a + 1):p1)
    for(c in (p1 + 1):(p - 1)) for(d in (c + 1):p)
      num <- num + S[a, c] * S[b, d] + S[a, d] * S[b, c]
  num / (2 * w1 * w2)
}

set.seed(20260313)
idx33 <- tetrad_index(3, 3)

cat("\n(i) Population checks\n")
check("3 + 3 indicators give 18 cross tetrads", nrow(idx33$ix) == 18)
for(phi in c(0.7, 0.8, 0.9, 0.95, 1)){
  S <- popcov(phi)
  tt <- cross_tetrads(S, idx33)$tetrads
  check(sprintf("design, phi = %.2f: all cross tetrads = l^4 (1 - phi^2) = %.4f",
                phi, 1 - phi^2), max(abs(tt - (1 - phi^2))) < 1e-12)
  check(sprintf("design, phi = %.2f: tetrad_ratio = phi", phi),
        abs(tetrad_ratio(data_with_cov(S), 3) - phi) < 1e-10)
}
# unequal loadings: tetrads = l_a l_b l_c l_d (1 - phi^2), ratio still = phi,
# HTMT (on covariances) is not consistent any more
l1 <- c(0.9, 0.6, 1.3); l2 <- c(0.5, 1.1, 0.8)
for(phi in c(0.7, 0.9, 1)){
  S <- popcov(phi, l1, l2, th = c(0.6, 0.5, 0.2, 0.3, 0.5, 0.4))
  tt <- cross_tetrads(S, idx33)$tetrads
  q <- idx33$quad
  expected <- c(l1, l2)[q$a] * c(l1, l2)[q$b] * c(l1, l2)[q$c] * c(l1, l2)[q$d] * (1 - phi^2)
  d <- data_with_cov(S)
  check(sprintf("unequal loadings, phi = %.2f: tetrads = l_a l_b l_c l_d (1 - phi^2)", phi),
        max(abs(tt - expected)) < 1e-12)
  check(sprintf("unequal loadings, phi = %.2f: tetrad_ratio = %.4f (HTMT = %.4f)",
                phi, tetrad_ratio(d, 3), HTMT(d, nindicator = 3)),
        abs(tetrad_ratio(d, 3) - phi) < 1e-10)
}
# standardised loadings .9 / .6 / .3 in both blocks: HTMT = phi * 12/11
# (mean cross covariance .36 phi, mean within covariance .33), tetrad ratio = phi
l_het <- c(0.9, 0.6, 0.3)
for(phi in c(0.9, 1)){
  d <- data_with_cov(popcov(phi, l_het, l_het, th = 1 - c(l_het, l_het)^2))
  check(sprintf("loadings .9/.6/.3, phi = %.2f: tetrad_ratio = phi, HTMT = phi * 12/11 = %.4f", phi, phi * 12 / 11),
        abs(tetrad_ratio(d, 3) - phi) < 1e-10 && abs(HTMT(d, nindicator = 3) - phi * 12 / 11) < 1e-10)
}
# closed form of the ratio against brute force, at random covariance matrices
# and for other block sizes
for(pp in list(c(3, 3), c(2, 2), c(2, 4), c(4, 3))){
  d <- matrix(rnorm(40 * sum(pp)), 40) %*% chol(popcov(0.8, runif(pp[1], 0.5, 1.5), runif(pp[2], 0.5, 1.5), th = runif(sum(pp), 0.2, 0.8)))
  check(sprintf("%d + %d indicators: closed form = brute force", pp[1], pp[2]),
        abs(tetrad_ratio(d, pp[1])^2 - rho2_brute(cov(d), pp[1])) < 1e-12)
  ct <- cross_tetrads(cov(d), tetrad_index(pp[1], pp[2]))
  w1 <- sum(cov(d)[1:pp[1], 1:pp[1]][lower.tri(diag(pp[1]))])
  w2 <- sum(cov(d)[-(1:pp[1]), -(1:pp[1])][lower.tri(diag(pp[2]))])
  check(sprintf("%d + %d indicators: 1 - rho2 = sum of cross tetrads / (2 w1 w2)", pp[1], pp[2]),
        abs((1 - tetrad_ratio(d, pp[1])^2) - sum(ct$tetrads) / (2 * w1 * w2)) < 1e-12)
}

cat("\n(ii) Analytic vs. finite-difference derivatives\n")
num_jac <- function(f, s, h = 1e-6){
  sapply(seq_along(s), function(k){
    e <- replace(numeric(length(s)), k, h)
    (f(s + e) - f(s - e)) / (2 * h)
  })
}
fill <- function(s, S){ S[lower.tri(S)] <- s; S <- t(S); S[lower.tri(S)] <- s; S }
for(pp in list(c(3, 3), c(2, 2), c(2, 4), c(4, 3))){
  d <- matrix(rnorm(60 * sum(pp)), 60) %*% chol(popcov(0.8, runif(pp[1], 0.5, 1.5), runif(pp[2], 0.5, 1.5), th = runif(sum(pp), 0.2, 0.8)))
  S <- cov(d); s <- S[lower.tri(S)]; idx <- tetrad_index(pp[1], pp[2])
  J_num <- num_jac(function(x) cross_tetrads(fill(x, S), idx)$tetrads, s)
  check(sprintf("%d + %d indicators: Jacobian of the cross tetrads", pp[1], pp[2]),
        max(abs(J_num - cross_tetrads(S, idx)$jacobian)) < 1e-7)
  g_num <- num_jac(function(x) sqrt(rho2_brute(fill(x, S), pp[1])), s)
  check(sprintf("%d + %d indicators: gradient of the tetrad ratio", pp[1], pp[2]),
        max(abs(g_num - tetrad_ratio_jacobian(d, pp[1])$grad)) < 1e-7)
}
d <- matrix(rnorm(60 * 6), 60) %*% chol(popcov(0.9))
S <- cov(d)
om <- calcovcov_normal(S)
ind <- which(lower.tri(S), arr.ind = TRUE)
om_loop <- matrix(0, 15, 15)
for(u in 1:15) for(v in 1:15)
  om_loop[u, v] <- S[ind[u, 1], ind[v, 1]] * S[ind[u, 2], ind[v, 2]] + S[ind[u, 1], ind[v, 2]] * S[ind[u, 2], ind[v, 1]]
check("calcovcov_normal: s_ik s_jl + s_il s_jk", max(abs(om - om_loop)) < 1e-12)
ds <- tetrad_delta_se(d, 3)
check("tetrad_delta_se: estimate equals tetrad_ratio", abs(ds$tetrad - tetrad_ratio(d, 3)) < 1e-14)
g <- tetrad_ratio_jacobian(d, 3)$grad
check("tetrad_delta_se: se = sqrt(g' Omega g / n)",
      abs(ds$se - sqrt(sum(g * (calcovcov(d) %*% g)) / nrow(d))) < 1e-14)
ci <- tetradDM(d, 3, alpha = 0.05)
check("tetradDM: bounds = estimate -/+ 1.96 se",
      abs(ci$lowerbound - (ds$tetrad - qnorm(0.975) * ds$se)) < 1e-14 &&
      abs(ci$upperbound - (ds$tetrad + qnorm(0.975) * ds$se)) < 1e-14)
# scale = "rho2": se(rho^2) = 2 rho se(rho); here from the gradient of rho^2
g2 <- num_jac(function(x) rho2_brute(fill(x, S), 3), S[lower.tri(S)])
se2 <- sqrt(sum(g2 * (calcovcov(d) %*% g2)) / nrow(d))
ci2 <- tetradDM(d, 3, alpha = 0.05, scale = "rho2")
check("tetradDM(scale = \"rho2\"): bounds = sqrt(rho^2 -/+ 1.96 se(rho^2)), upper bound below the one for rho",
      abs(ci2$lowerbound - sqrt(ds$tetrad^2 - qnorm(0.975) * se2)) < 1e-8 &&
      abs(ci2$upperbound - sqrt(ds$tetrad^2 + qnorm(0.975) * se2)) < 1e-8 &&
      ci2$upperbound < ci$upperbound)
check("tetradDM_ci(scale = \"rho2\"): negative lower bound is set to 0, NA stays NA",
      identical(tetradDM_ci(c(0.1, NA), c(0.2, 0.1), 0.05, scale = "rho2")$lowerbound, c(0, NA_real_)))

cat("\n(iii) Rank checks and invariance of the Wald test\n")
nrank <- function(m){ sv <- svd(m)$d; sum(sv > 1e-8 * sv[1]) }
for(phi in c(0.7, 0.8, 0.9, 0.95, 1)){
  check(sprintf("design, phi = %.2f: Jacobian of the 18 cross tetrads has rank 9", phi),
        nrank(cross_tetrads(popcov(phi), idx33)$jacobian) == 9)
}
J1 <- cross_tetrads(popcov(1), idx33)$jacobian
check("design, phi = 1: only tau1 (9 tetrads): rank 7", nrank(J1[idx33$quad$type == 1, ]) == 7)
check("design, phi = 1: only tau2 (9 tetrads, archive version): rank 7", nrank(J1[idx33$quad$type == 2, ]) == 7)
check("design, phi = 1: non-redundant subset has rank 9", nrank(J1[idx33$nonredundant, ]) == 9)
J_gen <- cross_tetrads(popcov(1, l1, l2), idx33)$jacobian
check("unequal loadings, phi = 1: rank 9, non-redundant subset rank 9",
      nrank(J_gen) == 9 && nrank(J_gen[idx33$nonredundant, ]) == 9)
# at a sample covariance matrix the rank is higher. It is 14 and not 15:
# multiplying the within-block-1 covariances by k and dividing the
# within-block-2 covariances by k leaves every cross tetrad unchanged.
check("sample covariance matrix (n = 60): rank 14", nrank(cross_tetrads(S, idx33)$jacobian) == 14)
for(pp in list(c(2, 2), c(2, 3), c(3, 3), c(2, 4), c(3, 4), c(4, 4), c(5, 3))){
  idx <- tetrad_index(pp[1], pp[2]); p <- sum(pp)
  S1 <- tcrossprod(rep(1, p))
  check(sprintf("%d + %d indicators: %d cross tetrads, rank %d = p(p-3)/2, also with equal loadings",
                pp[1], pp[2], nrow(idx$ix), idx$rank),
        nrow(idx$ix) == 2 * choose(pp[1], 2) * choose(pp[2], 2) &&
        idx$rank == p * (p - 3) / 2 && nrank(cross_tetrads(S1, idx)$jacobian) == idx$rank)
}
# invariance of the Wald test (method = "truncate")
d <- matrix(rnorm(200 * 6), 200) %*% chol(popcov(0.95))
w0 <- tetrad_wald(d, 3)$T
check("tetrad_wald: invariant to the order of the indicators within the blocks",
      abs(tetrad_wald(d[, c(3, 1, 2, 5, 6, 4)], 3)$T - w0) < 1e-8 * w0)
check("tetrad_wald: invariant to exchanging the two blocks",
      abs(tetrad_wald(d[, c(4:6, 1:3)], 3)$T - w0) < 1e-8 * w0)
check("tetrad_wald: invariant to the scale of the indicators",
      abs(tetrad_wald(sweep(d, 2, c(0.01, 1, 100, 5, 0.2, 30), "*"), 3)$T - w0) < 1e-8 * w0)
check("tetrad_wald: invariant to the location of the indicators",
      abs(tetrad_wald(sweep(d, 2, c(1e4, -50, 0, 3, 7, 1e3), "+"), 3)$T - w0) < 1e-6 * w0)
check("tetrad_wald: a precomputed idx gives the same result",
      identical(tetrad_wald(d, 3, idx = idx33), tetrad_wald(d, 3)))
ws <- tetrad_wald(d, 3, method = "subset")$T
cat(sprintf("  (method = \"subset\": T = %.3f, after reordering the indicators T = %.3f; truncate: T = %.3f)\n",
            ws, tetrad_wald(d[, c(3, 1, 2, 5, 6, 4)], 3, method = "subset")$T, w0))

cat("\n(iv) Edge cases\n")
d <- matrix(rnorm(100 * 6), 100) %*% chol(popcov(0.9))
r0 <- tetrad_ratio(d, 3)
check("data frame and matrix input give identical results",
      identical(tetrad_ratio(as.data.frame(d), 3), r0) &&
      identical(tetrad_delta_se(as.data.frame(d), 3), tetrad_delta_se(d, 3)) &&
      identical(tetrad_wald(as.data.frame(d), 3), tetrad_wald(d, 3)))
# block sizes
size_error <- "error: Each block needs at least 2 indicators"
check("fewer than 2 indicators in a block: tetrad_ratio stops",
      all(sapply(c(0, 1, 5, 6), function(k) signal_of(tetrad_ratio(d, k))) == size_error))
check("fewer than 2 indicators in a block: tetrad_delta_se and tetrad_wald stop",
      signal_of(tetrad_delta_se(d, 1)) == size_error && signal_of(tetrad_wald(d, 5)) == size_error)
check("2 + 2 indicators: ratio, delta se and Wald test (df = 2) work",
      is.finite(tetrad_ratio(d[, c(1, 2, 4, 5)], 2)) && is.finite(tetrad_delta_se(d[, c(1, 2, 4, 5)], 2)$se) &&
      tetrad_wald(d[, c(1, 2, 4, 5)], 2)$df == 2)
check("2 + 4 and 4 + 2 indicators: same ratio, Wald test with df = 9",
      abs(tetrad_ratio(d, 2) - tetrad_ratio(d[, c(3:6, 1:2)], 4)) < 1e-12 &&
      tetrad_wald(d, 2)$df == 9 && abs(tetrad_wald(d, 2)$T - tetrad_wald(d[, c(3:6, 1:2)], 4)$T) < 1e-8 * tetrad_wald(d, 2)$T)
check("tetrad_wald: idx of other block sizes is refused",
      signal_of(tetrad_wald(d, 2, idx = idx33)) == "error: idx does not belong to these block sizes")
# sign and scale
d_rev <- d; d_rev[, 4:6] <- -d_rev[, 4:6]
check(sprintf("block 2 reversed (phi < 0): ratio unchanged = %.4f, i.e. |phi| (HTMT = %.4f)",
              tetrad_ratio(d_rev, 3), HTMT(d_rev, nindicator = 3)),
      abs(tetrad_ratio(d_rev, 3) - r0) < 1e-12)
# The ratio is computed from covariances. It is invariant to the scale of a
# whole block, to the location, to the order of the indicators within a block
# and to exchanging the blocks, but NOT to the scale of single indicators.
check("ratio and se invariant to the scale of a block and to the location",
      abs(tetrad_ratio(sweep(d, 2, c(100, 100, 100, 0.1, 0.1, 0.1), "*"), 3) - r0) < 1e-12 &&
      abs(tetrad_delta_se(d * 1e8, 3)$se - tetrad_delta_se(d, 3)$se) < 1e-10 &&
      abs(tetrad_delta_se(d + 1e6, 3)$se - tetrad_delta_se(d, 3)$se) < 1e-8)
check("ratio and se invariant to the order of the indicators within a block and to exchanging the blocks",
      abs(tetrad_ratio(d[, c(3, 1, 2, 5, 6, 4)], 3) - r0) < 1e-12 && abs(tetrad_ratio(d[, c(4:6, 1:3)], 3) - r0) < 1e-12 &&
      abs(tetrad_delta_se(d[, c(6, 4, 5, 2, 3, 1)], 3)$se - tetrad_delta_se(d, 3)$se) < 1e-12)
r_scaled <- tetrad_ratio(sweep(d, 2, c(100, 1, 1, 1, 1, 1), "*"), 3)
r_cor <- tetrad_ratio(sweep(d, 2, apply(d, 2, sd), "/"), 3)
check(sprintf("3 + 3: NOT invariant to the scale of single indicators (%.4f; x1 * 100: %.4f; from correlations: %.4f)",
              r0, r_scaled, r_cor), abs(r_scaled - r0) > 1e-4 && abs(r_cor - r0) > 1e-4)
d22 <- d[, c(1, 2, 4, 5)]
check("2 + 2: invariant to the scale of single indicators (two indicators per block)",
      abs(tetrad_ratio(sweep(d22, 2, c(100, 0.3, 7, 1), "*"), 2) - tetrad_ratio(d22, 2)) < 1e-12)
# undefined ratio: NA with a warning
# (a) reversed indicator in block 1: s_12 + s_13 + s_23 < 0
d_wneg <- data_with_cov(popcov(0.9))
d_wneg[, 1] <- -d_wneg[, 1]
check("non-positive sum of within-block covariances: warning, NA",
      signal_of(tetrad_ratio(d_wneg, 3)) == "warning: Non-positive sum of within-block covariances" &&
      is.na(suppressWarnings(tetrad_ratio(d_wneg, 3))) &&
      is.na(suppressWarnings(tetrad_delta_se(d_wneg, 3)$se)))
# (b) cross covariances of mixed sign: negative ratio
S_neg <- popcov(0)
S_neg[1:3, 4:6] <- 0.1 * matrix(c(1, 1, 0, 1, -2, 0, 0, 0, 0), 3)
S_neg[4:6, 1:3] <- t(S_neg[1:3, 4:6])
d_neg <- data_with_cov(S_neg)
check("negative tetrad ratio: warning, NA",
      rho2_brute(S_neg, 3) < 0 &&
      signal_of(tetrad_ratio(d_neg, 3)) == "warning: Negative tetrad ratio inside sqrt()" &&
      is.na(suppressWarnings(tetrad_ratio(d_neg, 3))) &&
      is.na(suppressWarnings(tetrad_delta_se(d_neg, 3)$se)))
check("negative tetrad ratio: tetrad_ratio_signed = -sqrt(-rho2), no warning",
      signal_of(tetrad_ratio_signed(d_neg, 3)) == "none" &&
      abs(tetrad_ratio_signed(d_neg, 3) + sqrt(-rho2_brute(S_neg, 3))) < 1e-10)
check("tetrad_ratio_signed = tetrad_ratio where that is defined; NA with the same warnings otherwise",
      identical(tetrad_ratio_signed(d, 3), r0) &&
      signal_of(tetrad_ratio_signed(d, 1)) == size_error &&
      signal_of(tetrad_ratio_signed(d_wneg, 3)) == "warning: Non-positive sum of within-block covariances" &&
      is.na(suppressWarnings(tetrad_ratio_signed(d_wneg, 3))))
# (c) missing values, one observation, constant block
d_na <- d; d_na[5, 2] <- NA
check("missing value: tetrad_ratio and tetrad_delta_se give NA with a warning",
      signal_of(tetrad_ratio(d_na, 3)) == "warning: Missing values in the covariance matrix" &&
      is.na(suppressWarnings(tetrad_ratio(d_na, 3))) &&
      is.na(suppressWarnings(tetrad_delta_se(d_na, 3)$tetrad)) && is.na(suppressWarnings(tetrad_delta_se(d_na, 3)$se)))
check("one observation: NA with a warning",
      signal_of(tetrad_ratio(d[1, , drop = FALSE], 3)) == "warning: Missing values in the covariance matrix")
d_const <- d; d_const[, 1:3] <- 1
check("constant block: NA with a warning",
      signal_of(tetrad_ratio(d_const, 3)) == "warning: Non-positive sum of within-block covariances")
# (d) resampling a data set with rho2 = 0, so that rho2 < 0 in about half
#     of the leave-one-out samples: with tetrad_ratio() jackknife() drops
#     these samples, with tetrad_ratio_signed() it keeps them
offdiag <- row(S_neg) != col(S_neg)
shift <- uniroot(function(x) rho2_brute(S_neg + x * offdiag, 3), c(0, 0.02), tol = 1e-12)$root
d_small <- data_with_cov(S_neg + shift * offdiag, n = 12)
j_small <- suppressWarnings(jackknife(d_small, tetrad_ratio, nindicator = 3))
j_signed <- jackknife(d_small, tetrad_ratio_signed, nindicator = 3)
check(sprintf("jackknife(): %d of 12 samples left with tetrad_ratio, 12 with tetrad_ratio_signed (%d negative)",
              length(j_small), sum(j_signed < 0)),
      length(j_small) > 0 && length(j_small) < 12 && all(is.finite(j_small)) &&
      length(j_signed) == 12 && sum(j_signed < 0) == 12 - length(j_small) &&
      isTRUE(all.equal(sort(j_signed[j_signed >= 0]), sort(j_small))))
# (e) phi = 0: outside the range the method is meant for. rho2 < 0 in a
#     large share of the samples; the functions return NA and do not fail.
r_phi0 <- t(sapply(1:500, function(k){
  x <- matrix(rnorm(200 * 6), 200) %*% chol(popcov(0))
  ds0 <- suppressWarnings(tetrad_delta_se(x, 3))
  c(ds0$tetrad, ds0$se, tetrad_ratio_signed(x, 3))
}))
check(sprintf("phi = 0, n = 200, 500 samples: estimate NA in %.0f%% (se NA exactly there), signed statistic always finite",
              100 * mean(is.na(r_phi0[, 1]))),
      mean(is.na(r_phi0[, 1])) > 0.15 && mean(is.na(r_phi0[, 1])) < 0.6 &&
      identical(is.na(r_phi0[, 1]), is.na(r_phi0[, 2])) && all(is.finite(r_phi0[, 3])))
# Wald test: clear errors instead of meaningless numbers
check("tetrad_wald: missing value stops", signal_of(tetrad_wald(d_na, 3)) == "error: Missing values in data")
d_const <- d; d_const[, 2] <- 1
check("tetrad_wald: constant column stops", signal_of(tetrad_wald(d_const, 3)) == "error: Constant column in data")
check("tetrad_wald: n = 10 (not more than the 9 contrasts need) stops, for both omega",
      signal_of(tetrad_wald(d[1:10, ], 3)) == "error: Too few observations for the tetrad Wald test" &&
      signal_of(tetrad_wald(d[1:10, ], 3, omega = "normal")) == "error: Too few observations for the tetrad Wald test")
check("tetrad_wald: n = 11 passes this check",
      signal_of(tetrad_wald(d[1:11, ], 3)) != "error: Too few observations for the tetrad Wald test")

cat(sprintf("\nDeterministic checks: %d failed\n", n_fail))

# ---- Monte Carlo ------------------------------------------------------------
LAM <- cbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0, 1, 1, 1))
TH  <- c(0.6, 0.5, 0.2, 0.6, 0.5, 0.2)
# factor model data with standardised draws from `rz` for factors and errors
gen_factor <- function(n, phi, rz, lam = LAM, th = TH){
  z <- matrix(rz(2 * n), n)
  xi <- cbind(z[, 1], phi * z[, 1] + sqrt(1 - phi^2) * z[, 2])
  xi %*% t(lam) + matrix(rz(n * 6), n) %*% diag(sqrt(th))
}
generators <- list(
  # multivariate normal
  normal = function(n, phi) gen_factor(n, phi, rnorm),
  # skewed: independent chi-square(1) factors and errors
  # (skewness 2.8, excess kurtosis 12 before mixing)
  skewed = function(n, phi) gen_factor(n, phi, function(m) (rchisq(m, 1) - 1) / sqrt(2)),
  # heavy tails: normal scale mixture (elliptical, excess kurtosis 3). Factors
  # and errors are uncorrelated but dependent, so normal-theory standard
  # errors are not valid here.
  heavy = function(n, phi) gen_factor(n, phi, rnorm) * sqrt(sample(c(0.5, 3), n, replace = TRUE, prob = c(0.8, 0.2))),
  # normal data with unequal loadings: standardised loadings .9 / .6 / .3 in
  # both blocks. The design of the study has equal loadings, where the HTMT
  # is consistent as well; here it converges to phi * 12/11.
  hetero = function(n, phi) gen_factor(n, phi, rnorm, lam = LAM * c(l_het, l_het), th = 1 - c(l_het, l_het)^2)
)
# sampler() returns a function that delivers data set r. The own generators
# draw on demand; design = TRUE uses the project's generate_data() (part vii,
# design_sampler() is defined there).
sampler <- function(dist, phi, n, reps, design = FALSE){
  if(design) return(design_sampler(dist, phi, n, reps))
  function(r) generators[[dist]](n, phi)
}

# one Monte Carlo condition: delta-method CI of the tetrad ratio (and of the
# HTMT as benchmark) and the joint Wald test
mc_delta <- function(dist, phi, n, reps, seed, wald = c("adf", "nt", "adf_sub", "nt_sub"), design = FALSE){
  set.seed(seed)
  draw <- sampler(dist, phi, n, reps, design)
  conf <- c(0.90, 0.95, 0.99)
  out <- matrix(NA_real_, reps, 7,
                dimnames = list(NULL, c("est", "se", "htmt", "w_adf", "w_nt", "w_adf_sub", "w_nt_sub")))
  for(r in seq_len(reps)){
    d <- draw(r)
    ds <- suppressWarnings(tetrad_delta_se(d, 3))
    h <- suppressWarnings(HTMT(d, nindicator = 3))
    w <- function(name, ...) if(name %in% wald) tryCatch(tetrad_wald(d, 3, idx = idx33, ...)$p, error = function(e) NA_real_) else NA_real_
    out[r, ] <- c(ds$tetrad, ds$se, h,
                  w("adf", omega = "adf"), w("nt", omega = "normal"),
                  w("adf_sub", omega = "adf", method = "subset"), w("nt_sub", omega = "normal", method = "subset"))
  }
  z <- qnorm(1 - (1 - conf) / 2)
  cover <- sapply(z, function(q) mean(abs(out[, "est"] - phi) <= q * out[, "se"], na.rm = TRUE))
  reject <- sapply(z, function(q) mean(out[, "est"] + q * out[, "se"] < 1, na.rm = TRUE))
  # the same with the interval built for rho^2
  reject2 <- sapply(1 - conf, function(a) mean(tetradDM_ci(out[, "est"], out[, "se"], a, scale = "rho2")$upperbound < 1, na.rm = TRUE))
  data.frame(dist = dist, phi = phi, n = n, reps = reps,
             mean = mean(out[, "est"], na.rm = TRUE), sd = sd(out[, "est"], na.rm = TRUE),
             se = mean(out[, "se"], na.rm = TRUE),
             cov90 = cover[1], cov95 = cover[2], cov99 = cover[3],
             lo95 = mean(out[, "est"] - z[2] * out[, "se"] > phi, na.rm = TRUE),
             up95 = mean(out[, "est"] + z[2] * out[, "se"] < phi, na.rm = TRUE),
             rej90 = reject[1], rej95 = reject[2], rej99 = reject[3],
             r2_rej90 = reject2[1], r2_rej95 = reject2[2], r2_rej99 = reject2[3],
             htmt_mean = mean(out[, "htmt"], na.rm = TRUE), htmt_sd = sd(out[, "htmt"], na.rm = TRUE),
             wald_adf = mean(out[, "w_adf"] < 0.05, na.rm = TRUE),
             wald_nt = mean(out[, "w_nt"] < 0.05, na.rm = TRUE),
             wald_adf_sub = mean(out[, "w_adf_sub"] < 0.05, na.rm = TRUE),
             wald_nt_sub = mean(out[, "w_nt_sub"] < 0.05, na.rm = TRUE),
             n_na = sum(is.na(out[, "est"])), htmt_na = sum(is.na(out[, "htmt"])),
             wald_na = sum(is.na(out[, "w_adf"])),
             stringsAsFactors = FALSE)
}

# grid: one row per condition (dist, phi, n, id, and optionally reps)
run_grid <- function(grid, fun, reps, ...){
  if(is.null(grid$reps)) grid$reps <- reps
  jobs <- seq_len(nrow(grid))
  one <- function(k) fun(grid$dist[k], grid$phi[k], grid$n[k], reps = grid$reps[k], seed = 1000 + grid$id[k], ...)
  res <- if(CORES > 1) parallel::mclapply(jobs, one, mc.cores = CORES, mc.preschedule = FALSE) else lapply(jobs, one)
  bad <- !sapply(res, is.data.frame)
  if(any(bad)) stop("Monte Carlo job failed: ", paste(unlist(res[bad]), collapse = " | "))
  do.call(rbind, res)
}
show <- function(x, cols){
  x <- x[, cols]
  num <- sapply(x, is.numeric) & !(names(x) %in% c("n", "reps", "n_na", "htmt_na", "wald_na", "n_boot_na", "max_boot_na"))
  x[num] <- lapply(x[num], round, 3)
  print(x, row.names = FALSE)
}
mc_se <- function(p, reps) sqrt(p * (1 - p) / reps)

cat(sprintf("\n(v) Monte Carlo, delta method and Wald test, %d replications per condition, %d worker(s)\n", REPS, CORES))
cat(sprintf("    Monte Carlo standard error of a rate: %.4f at .025, %.4f at .05, %.4f at .95\n",
            mc_se(0.025, REPS), mc_se(0.05, REPS), mc_se(0.95, REPS)))
grid0 <- expand.grid(n = c(25, 50, 100, 200, 400, 800, 1600, 6400), phi = 1,
                     dist = c("normal", "skewed", "heavy"), stringsAsFactors = FALSE)
grid1 <- rbind(expand.grid(n = c(25, 50, 100, 200, 400, 800), phi = c(0.95, 0.9, 0.7),
                           dist = "normal", stringsAsFactors = FALSE),
               expand.grid(n = c(25, 50, 100, 200, 400, 800), phi = 0.9,
                           dist = c("skewed", "heavy"), stringsAsFactors = FALSE),
               expand.grid(n = c(100, 200, 400, 800, 1600), phi = c(1, 0.9),
                           dist = "hetero", stringsAsFactors = FALSE))
grid <- rbind(grid0, grid1)
grid$id <- seq_len(nrow(grid))
# large conditions first, so that the workers are balanced
res <- run_grid(grid[order(-grid$n), ], mc_delta, reps = REPS)
res <- res[order(match(res$dist, names(generators)), -res$phi, res$n), ]

cat("\nTetrad ratio, delta method. covXX = two-sided coverage of phi; lo95 / up95 = share of 95%\n",
    "intervals that lie above / below phi (nominal .025 each); rejXX = share of upper bounds < 1\n",
    "(nominal at phi = 1: 0.05 / 0.025 / 0.005); r2_rej95 = the same for scale = \"rho2\".\n",
    "n_na = data sets without an estimate. dist = hetero: normal data, loadings .9 / .6 / .3.\n", sep = "")
show(res, c("dist", "phi", "n", "mean", "sd", "se", "cov90", "cov95", "cov99", "lo95", "up95",
            "rej90", "rej95", "rej99", "r2_rej95", "n_na"))
cat("\nHTMT on the same data (benchmark). With dist = hetero the HTMT converges to phi * 12/11.\n")
show(res, c("dist", "phi", "n", "htmt_mean", "htmt_sd"))
cat("\nJoint Wald test of the cross tetrads (df = 9), rejection rate at alpha = 0.05.\n",
    "adf / nt = distribution-free / normal-theory Omega, _sub = method \"subset\".\n", sep = "")
show(res, c("dist", "phi", "n", "wald_adf", "wald_nt", "wald_adf_sub", "wald_nt_sub", "wald_na"))

# why the rank must not be taken from the sample: Moore-Penrose inverse of
# the full J Omega J' (rank 14 at a sample covariance matrix), df = 9
naive <- sapply(c(200, 1600), function(n){
  set.seed(n)
  mean(replicate(300, {
    d <- generators$normal(n, 1)
    ct <- cross_tetrads(cov(d), idx33)
    e <- eigen(ct$jacobian %*% calcovcov(d) %*% t(ct$jacobian), symmetric = TRUE)
    k <- 1:14
    n * sum(crossprod(e$vectors[, k], ct$tetrads)^2 / e$values[k]) > qchisq(0.95, 9)
  }))
})
cat(sprintf("\nNaive Wald test with the sample rank (14) against chi2(9), normal data, phi = 1:\n  rejection rate %.3f (n = 200), %.3f (n = 1600), 300 replications\n",
            naive[1], naive[2]))

# ---- (vi) bootstrap CIs ---------------------------------------------------------
# myboot() from boot.R needs dplyr; this is the same resampling in base R
myboot_base <- function(data, statisticfun, ..., nboot){
  n <- nrow(data)
  boot <- sapply(1:nboot, function(x) statisticfun(data = data[sample.int(n, n, replace = TRUE), , drop = FALSE], ...))
  boot[!is.na(boot)]
}
cat("\n(vi) Bootstrap\n")
has_dplyr <- requireNamespace("dplyr", quietly = TRUE)
d <- as.data.frame(generators$normal(100, 0.9))
if(has_dplyr){
  set.seed(1); b <- myboot(d, tetrad_ratio_signed, nindicator = 3, nboot = 200)
  set.seed(1); b_base <- myboot_base(as.matrix(d), tetrad_ratio_signed, nindicator = 3, nboot = 200)
  check("myboot() from boot.R runs with tetrad_ratio_signed (dplyr available)",
        length(b) == 200 && all(is.finite(b)))
  check("myboot() and the base-R resampling used below give identical results", identical(b, b_base))
} else {
  cat("  dplyr is not installed: myboot() from boot.R was NOT run, the base-R copy myboot_base() is used\n")
}
j <- jackknife(d, tetrad_ratio_signed, nindicator = 3)
check("jackknife() from boot.R runs with tetrad_ratio_signed", length(j) == 100 && all(is.finite(j)))

NBOOT <- 500L
# percentile, BC and BCa bounds as ci_battery() computes them
boot_bounds <- function(b, j, estimate, alpha){
  bc <- bootbc(b, alpha = alpha, estimate = estimate)
  bca <- bootbca(b, j, alpha = alpha, estimate = estimate)
  c(unname(quantile(b, alpha / 2)), unname(quantile(b, 1 - alpha / 2)),
    bc$lowerbound, bc$upperbound, bca$lowerbound, bca$upperbound)
}
# one Monte Carlo condition: bootstrap CIs of the tetrad ratio as in
# ci_battery(): no intervals if the estimate is not defined, `statfun` for
# the bootstrap and the jackknife. htmt = TRUE adds the HTMT intervals.
mc_boot <- function(dist, phi, n, reps, seed, statfun = tetrad_ratio_signed, htmt = FALSE, design = FALSE){
  set.seed(seed)
  draw <- sampler(dist, phi, n, reps, design)
  alpha <- 0.05
  res <- matrix(NA_real_, reps, 9, dimnames = list(NULL, c("est", "d_lo", "d_up", "p_lo", "p_up", "bc_lo", "bc_up", "bca_lo", "bca_up")))
  hres <- matrix(NA_real_, reps, 6, dimnames = list(NULL, c("p_lo", "p_up", "bc_lo", "bc_up", "bca_lo", "bca_up")))
  boot_na <- rep(NA_real_, reps)
  for(r in seq_len(reps)){
    d <- draw(r)
    if(htmt){
      # HTMT block of ci_battery(): bootstrap even if the estimate is NaN
      h <- suppressWarnings(HTMT(d, nindicator = 3))
      hb <- suppressWarnings(myboot_base(d, HTMT, nindicator = 3, nboot = NBOOT))
      hj <- suppressWarnings(jackknife(d, HTMT, nindicator = 3))
      hres[r, ] <- boot_bounds(hb, hj, h, alpha)
    }
    ds <- suppressWarnings(tetrad_delta_se(d, 3))
    if(is.na(ds$tetrad)) next
    b <- suppressWarnings(myboot_base(d, statfun, nindicator = 3, nboot = NBOOT))
    j <- suppressWarnings(jackknife(d, statfun, nindicator = 3))
    boot_na[r] <- NBOOT - length(b)
    dm <- tetradDM_ci(ds$tetrad, ds$se, alpha)
    res[r, ] <- c(ds$tetrad, dm$lowerbound, dm$upperbound, boot_bounds(b, j, ds$tetrad, alpha))
  }
  cover <- function(x, lo, up) mean(x[, lo] <= phi & phi <= x[, up], na.rm = TRUE)
  reject <- function(x, up) mean(x[, up] < 1, na.rm = TRUE)
  data.frame(dist = dist, phi = phi, n = n, reps = reps,
             cov_delta = cover(res, "d_lo", "d_up"), cov_perc = cover(res, "p_lo", "p_up"),
             cov_bc = cover(res, "bc_lo", "bc_up"), cov_bca = cover(res, "bca_lo", "bca_up"),
             rej_delta = reject(res, "d_up"), rej_perc = reject(res, "p_up"),
             rej_bc = reject(res, "bc_up"), rej_bca = reject(res, "bca_up"),
             n_na = sum(is.na(res[, "est"])), n_boot_na = sum(boot_na, na.rm = TRUE),
             max_boot_na = max(c(0, boot_na), na.rm = TRUE),
             htmt_cov_perc = cover(hres, "p_lo", "p_up"), htmt_cov_bc = cover(hres, "bc_lo", "bc_up"),
             htmt_cov_bca = cover(hres, "bca_lo", "bca_up"),
             htmt_rej_perc = reject(hres, "p_up"), htmt_rej_bc = reject(hres, "bc_up"),
             htmt_rej_bca = reject(hres, "bca_up"), stringsAsFactors = FALSE)
}
boot_cols <- c("dist", "phi", "n", "cov_delta", "cov_perc", "cov_bc", "cov_bca",
               "rej_delta", "rej_perc", "rej_bc", "rej_bca", "n_na", "n_boot_na", "max_boot_na")
boot_note <- function(reps) cat(sprintf(
  "95%% level, %d replications, %d bootstrap samples. cov_* = two-sided coverage, rej_* = share of\nupper bounds < 1 (nominal at phi = 1: 0.025, Monte Carlo standard error %.4f). n_na = data sets\nwithout an estimate (no intervals), n_boot_na = undefined bootstrap statistics in all data sets\ntogether, max_boot_na = largest number in one data set.\n",
  reps, NBOOT, mc_se(0.025, reps)))
gridb <- rbind(expand.grid(n = c(25, 50, 200), phi = c(1, 0.9), dist = c("normal", "heavy"),
                           stringsAsFactors = FALSE),
               data.frame(n = 25, phi = 0.7, dist = c("normal", "heavy"), stringsAsFactors = FALSE))
gridb$id <- 500 + seq_len(nrow(gridb))
resb <- run_grid(gridb[order(-gridb$n), ], mc_boot, reps = REPS)
resb <- resb[order(match(resb$dist, names(generators)), -resb$phi, resb$n), ]
cat("\nBootstrap CIs of the tetrad ratio (bootstrap and jackknife with tetrad_ratio_signed), own generators.\n")
boot_note(REPS)
show(resb, boot_cols)

# ---- (vii) the conditions of design.R with the project's generator -----------
cat("\n(vii) Monte Carlo with generate_data() in the conditions of design.R\n")
has_gen <- requireNamespace("lavaan", quietly = TRUE) && requireNamespace("covsim", quietly = TRUE) &&
  file.exists(file.path(code_dir, "generate_data.R"))
if(!has_gen){
  cat("  skipped: needs lavaan, covsim and generate_data.R\n")
} else {
  source(file.path(code_dir, "generate_data.R"))
  # population model, same lavaan syntax as in design.R
  design_model <- function(phi){
    x <- c("x11", "x12", "x13", "x21", "x22", "x23")
    th <- c(0.6, 0.5, 0.2, 0.6, 0.5, 0.2)
    paste(c("xi_1 =~ 1*x11 + 1*x12 + 1*x13",
            "xi_2 =~ 1*x21 + 1*x22 + 1*x23",
            sprintf("xi_1 ~~ 1*xi_1 + %s*xi_2", phi),
            "xi_2 ~~ 1*xi_2",
            sapply(1:6, function(k) paste0(x[k], " ~~ ", th[k], "*", x[k],
                                           if(k < 6) paste0(" + 0*", x[(k + 1):6], collapse = ""))),
            paste0(x, " ~ 0*1")), collapse = "\n")
  }
  # skewness / excess kurtosis of the three data types of design.R
  design_types <- list(normal = NULL, moderate = c(2, 7), severe = c(3, 21))
  # generate_data() calibrates the non-normal distribution anew in every call
  # (0.1 to 0.2 s). The calibration does not depend on the random numbers, so
  # one call for n * reps rows, cut into data sets of n rows, gives the same
  # distribution of data sets as `reps` calls and is much faster.
  design_sampler <- function(dist, phi, n, reps){
    sk <- design_types[[dist]]
    big <- suppressWarnings(generate_data(
      n = n * reps, population_model = design_model(phi),
      datatype = if(is.null(sk)) "normal" else "nonnormal",
      skewness = if(is.null(sk)) NULL else rep(sk[1], 6),
      kurtosis = if(is.null(sk)) NULL else rep(sk[2], 6)))
    big <- as.matrix(big)
    function(r) big[(r - 1) * n + seq_len(n), , drop = FALSE]
  }
  set.seed(4711)
  big <- sampler("severe", 0.9, 1000, 1000, design = TRUE)
  S_big <- cov(do.call(rbind, lapply(1:1000, big)))
  check(sprintf("generate_data(), severe, phi = 0.9, 10^6 rows: covariance matrix as in the design (max deviation %.3f)",
                max(abs(S_big - popcov(0.9)))), max(abs(S_big - popcov(0.9))) < 0.05)
  rm(big, S_big)
  set.seed(4712)
  d_design <- sampler("normal", 1, 50, 20, design = TRUE)(1)
  check("design sampler, normal: data come from generate_data() (lavaan's variable names, 50 x 6)",
        identical(colnames(d_design), c("x11", "x12", "x13", "x21", "x22", "x23")) && identical(dim(d_design), c(50L, 6L)))

  # n = 3200 with a quarter of the replications (memory)
  gridd <- expand.grid(n = c(25, 50, 100, 200, 800, 3200), phi = c(1, 0.9),
                       dist = names(design_types), stringsAsFactors = FALSE)
  gridd$id <- 700 + seq_len(nrow(gridd))
  gridd$reps <- ifelse(gridd$n > 800, max(100L, REPS %/% 4L), REPS)
  resd <- run_grid(gridd[order(-gridd$n), ], mc_delta, wald = "adf", design = TRUE)
  resd <- resd[order(match(resd$dist, names(design_types)), -resd$phi, resd$n), ]
  cat("\nDelta method (tetrad ratio, HTMT as benchmark) and Wald test (ADF, truncate). Columns as in (v);\n",
      "r2_* = interval built for rho^2, htmt_na = data sets without an HTMT.\n", sep = "")
  show(resd, c("dist", "phi", "n", "reps", "mean", "sd", "se", "cov95", "lo95", "up95", "rej90", "rej95", "rej99",
               "r2_rej95", "r2_rej99", "htmt_mean", "htmt_sd", "wald_adf", "n_na", "htmt_na", "wald_na"))

  BOOT_REPS <- max(100L, REPS %/% 2L)
  gride <- rbind(expand.grid(n = c(25, 50, 200), phi = c(1, 0.9), dist = c("normal", "severe"),
                             stringsAsFactors = FALSE),
                 data.frame(n = 25, phi = 0.7, dist = c("normal", "severe"), stringsAsFactors = FALSE))
  gride$id <- 800 + seq_len(nrow(gride))
  rese <- run_grid(gride[order(-gride$n), ], mc_boot, reps = BOOT_REPS, htmt = TRUE, design = TRUE)
  rese <- rese[order(match(rese$dist, names(design_types)), -rese$phi, rese$n), ]
  cat("\nBootstrap CIs of the tetrad ratio (bootstrap and jackknife with tetrad_ratio_signed).\n")
  boot_note(BOOT_REPS)
  show(rese, boot_cols)
  cat("\nBootstrap CIs of the HTMT on the same data sets (benchmark; computed as in ci_battery())\n")
  show(rese, c("dist", "phi", "n", "htmt_cov_perc", "htmt_cov_bc", "htmt_cov_bca",
               "htmt_rej_perc", "htmt_rej_bc", "htmt_rej_bca"))

  # why the resampling uses tetrad_ratio_signed: the same data sets and
  # resamples with tetrad_ratio, where myboot() drops the negative ratios
  gridf <- gride[gride$dist == "severe" & gride$n <= 50, ]
  resf <- run_grid(gridf[order(-gridf$n), ], mc_boot, reps = BOOT_REPS, statfun = tetrad_ratio, design = TRUE)
  resf <- resf[order(-resf$phi, resf$n), ]
  cat("\nFor comparison: bootstrap and jackknife with tetrad_ratio (negative ratios dropped), same data\n",
      "sets and resamples as above\n", sep = "")
  show(resf, boot_cols)
}

cat(sprintf("\nDeterministic checks failed: %d.  Total time: %.1f min\n",
            n_fail, as.numeric(Sys.time() - t_start, units = "mins")))
