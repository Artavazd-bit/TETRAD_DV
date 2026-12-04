# Monte Carlo illustration of the population result on HTMT (Proposition "HTMT"):
# with unequal loadings HTMT converges to phi*sqrt((1+kappa_1)(1+kappa_2)) > phi, so the rule
# "upper confidence limit < 1" cannot detect phi in [phi*, 1), whereas the tetrad ratio can.
# HTMT and its delta-method standard error are those of the project (R/HTMT.R, read-only, 3+3 indicators).
source("tr_funs.R")
source("/Users/Arbeit/forschung/TETRAD_DV/R/HTMT.R")
cat("== 08 HTMT vs tetrad ratio, heterogeneous loadings (.9,.6,.3) in both blocks, normal data ==\n")
le <- c(.9, .6, .3); th <- 1 - c(le, le)^2
cat(sprintf("population: kappa = 1/11, HTMT(Sigma) = (12/11) phi; phi* = 11/12 = %.4f\n", 11 / 12))
run <- function(phi, n, reps, seed) {
  set.seed(seed); Sg <- pop_sigma(le, le, phi, th); R <- chol(Sg); z <- qnorm(.975)
  o <- t(replicate(reps, {
    X <- as.data.frame(matrix(rnorm(n * 6), n) %*% R)
    h <- HTMT_delta_se(X, 3); a <- tr_se(X, 3)
    c(h$htmt, h$se, a$rho2, a$se)
  }))
  cat(sprintf("phi=%.2f n=%4d reps=%d | HTMT: mean=%.4f (limit %.4f), sd=%.4f, mean SE=%.4f, P(upper 95%% limit < 1)=%.3f | tetrad ratio: mean rho2=%.4f (phi^2=%.4f), sd=%.4f, mean SE=%.4f, P(upper 95%% limit < 1)=%.3f\n",
              phi, n, reps, mean(o[, 1]), htmt(Sg, 3), sd(o[, 1]), mean(o[, 2]), mean(o[, 1] + z * o[, 2] < 1),
              mean(o[, 3]), phi^2, sd(o[, 3]), mean(o[, 4]), mean(o[, 3] + z * o[, 4] < 1)))
}
for (phi in c(0.8, 0.95, 1)) for (n in c(400, 1600, 6400)) run(phi, n, 1000, 8)
