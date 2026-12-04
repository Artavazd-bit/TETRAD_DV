# Monte Carlo: delta-method standard error vs empirical standard deviation,
# one-sided rejection rates at phi = 1, coverage, rho-scale rule, correlation input.
source("tr_funs.R")
cat("== 03 Monte Carlo ==\n")

gen_normal <- function(n, Sigma) matrix(rnorm(n * ncol(Sigma)), n) %*% chol(Sigma)
gen_chisq <- function(n, l1, l2, phi, theta, df = 3) {       # skewed, heavy-tailed
  sc <- function(m) (matrix(rchisq(m, df), n) - df) / sqrt(2 * df)
  eta <- sc(2 * n)
  xi <- cbind(eta[, 1], phi * eta[, 1] + sqrt(1 - phi^2) * eta[, 2])
  p <- length(l1) + length(l2)
  E <- sc(n * p) %*% diag(sqrt(theta))
  cbind(xi[, 1] %o% l1, xi[, 2] %o% l2) + E
}

run <- function(label, l1, l2, theta, phi, n, reps, dist = "normal", seed = 1) {
  set.seed(seed)
  p1 <- length(l1); Sigma <- pop_sigma(l1, l2, phi, theta)
  out <- matrix(NA_real_, reps, 4)
  for (r in 1:reps) {
    X <- if (dist == "normal") gen_normal(n, Sigma) else gen_chisq(n, l1, l2, phi, theta)
    a <- tr_se(X, p1); b <- tr_se_cor(X, p1)
    out[r, ] <- c(a$rho2, a$se, b$rho2, b$se)
  }
  r2 <- out[, 1]; se <- out[, 2]
  tp <- tetrad_ratio(Sigma, p1)
  om_nt <- sqrt(drop(t(tp$grad) %*% omega_nt(Sigma) %*% tp$grad))
  cat(sprintf("\n[%s] dist=%s phi=%.2f n=%d reps=%d\n", label, dist, phi, n, reps))
  cat(sprintf("  cov input: mean(rho2)=%.4f (phi^2=%.4f) | empirical SD=%.5f | mean delta SE=%.5f | ratio SE/SD=%.3f | NT asymptotic sd omega/sqrt(n)=%.5f\n",
              mean(r2), phi^2, sd(r2), mean(se), mean(se) / sd(r2), om_nt / sqrt(n)))
  cat(sprintf("  cor input: mean(rho2)=%.4f | empirical SD=%.5f | mean delta SE=%.5f | ratio=%.3f | cor(rho2_cov, rho2_cor)=%.4f | mean|diff|=%.4f\n",
              mean(out[, 3]), sd(out[, 3]), mean(out[, 4]), mean(out[, 4]) / sd(out[, 3]),
              cor(r2, out[, 3]), mean(abs(r2 - out[, 3]))))
  ok <- r2 > 0
  rho <- sqrt(r2[ok]); se_rho <- se[ok] / (2 * rho)
  cat(sprintf("  rho scale: P(rho2<=0)=%.4f | mean(rho)=%.4f | empirical SD=%.5f | mean SE=%.5f | ratio=%.3f\n",
              mean(!ok), mean(rho), sd(rho), mean(se_rho), mean(se_rho) / sd(rho)))
  for (cl in c(0.90, 0.95, 0.99)) {
    z <- qnorm(1 - (1 - cl) / 2)
    cover <- mean(r2 - z * se <= phi^2 & phi^2 <= r2 + z * se)
    rejA <- mean(r2 + z * se < 1)                          # upper two-sided limit below 1 (rho2 scale)
    rejB <- mean(ok & (sqrt(pmax(r2, 0)) + z * se / (2 * sqrt(pmax(r2, 1e-12))) < 1))  # rho scale
    nested <- all(!(ok & (sqrt(pmax(r2, 0)) + z * se / (2 * sqrt(pmax(r2, 1e-12))) < 1)) | (r2 + z * se < 1))
    cat(sprintf("  level %.2f: coverage=%.4f | P(upper<1) rho2-scale=%.4f, rho-scale=%.4f (one-sided nominal %.3f) | miss below=%.4f above=%.4f | B implies A: %s\n",
                cl, cover, rejA, rejB, (1 - cl) / 2, mean(phi^2 < r2 - z * se), mean(phi^2 > r2 + z * se), nested))
  }
  if (phi < 1) {
    for (cl in c(0.90, 0.95)) {
      z <- qnorm(1 - (1 - cl) / 2)
      cat(sprintf("  power of 'upper<1' at level %.2f: empirical=%.4f | normal approx Phi((1-phi^2)sqrt(n)/omega - z)=%.4f\n",
                  cl, mean(r2 + z * se < 1), pnorm((1 - phi^2) * sqrt(n) / om_nt - z)))
    }
  } else cat(sprintf("  P(rho2 > 1) = %.4f\n", mean(r2 > 1)))
  invisible(out)
}

lA1 <- c(.9, .5, .7); lA2 <- c(.4, .8, .6, 1.3); thA <- c(.3, .9, .5, .7, .2, .6, 1.1)
reps <- 5000
for (phi in c(1, 0.8)) for (n in c(200, 800)) run("A: p1=3,p2=4 unequal loadings", lA1, lA2, thA, phi, n, reps)
lS <- rep(1, 3); thS <- c(.6, .5, .2, .6, .5, .2)
for (phi in c(1, 0.8)) run("B: study design 3+3", lS, lS, thS, phi, 400, reps)
for (phi in c(1, 0.8)) run("C: p1=3,p2=4 unequal loadings", lA1, lA2, thA, phi, 800, reps, dist = "chisq3")
run("D: phi=-1", lA1, lA2, thA, -1, 800, reps)
