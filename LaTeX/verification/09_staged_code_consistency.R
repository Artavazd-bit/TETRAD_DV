# Consistency of the formulas of tetrad_ratio_method.tex (as coded in tr_funs.R) with the staged
# implementation /Users/claudeno1/TETRAD_DV/R/tetrad.R (previous agent; rho scale, covariance input).
source("tr_funs.R")
source("/Users/Arbeit/forschung/TETRAD_DV/R/HTMT.R")          # calcovcov(), read-only
source("/Users/claudeno1/TETRAD_DV/R/tetrad.R")                # masks tetrad_ratio(); keep ours under another name
source("tr_funs.R", local = (tf <- new.env()))
cat("== 09 staged implementation vs formulas of the text ==\n")
set.seed(9)
mx <- c(0, 0, 0)
for (cfg in list(c(3, 3), c(2, 2), c(3, 4), c(2, 5))) for (r in 1:20) {
  p1 <- cfg[1]; p <- sum(cfg); lam <- runif(p, .4, 1.2)
  X <- matrix(rnorm(150 * p), 150) %*% chol(tf$pop_sigma(lam[1:p1], lam[(p1 + 1):p], .85, runif(p, .3, 1)))
  a <- tf$tr_se(X, p1)                                         # rho2 and se(rho2), eqs. (closed form), (gradient), (se)
  b <- tetrad_delta_se(as.data.frame(X), p1)                   # staged: rho and se(rho)
  mx <- pmax(mx, c(abs(sqrt(a$rho2) - b$tetrad), abs(a$se / (2 * sqrt(a$rho2)) - b$se),
                   abs(sqrt(a$rho2) - tetrad_ratio(as.data.frame(X), p1))))
}
cat("max |rho_hat (text) - staged tetrad_delta_se()$tetrad| =", format(mx[1], digits = 3),
    "| max |se(rho2)/(2 rho) - staged se| =", format(mx[2], digits = 3),
    "| max |rho_hat - staged tetrad_ratio()| =", format(mx[3], digits = 3), "\n")
