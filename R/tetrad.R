# Vanishing-tetrad statistics for discriminant validity
#
# Data layout (same convention as HTMT.R): the first `nindicator` columns of
# `data` are the indicators of factor 1 (block 1), all remaining columns are
# the indicators of factor 2 (block 2). The blocks may differ in size, each
# needs at least 2 indicators.
#
# Congeneric two-factor model: s_ab = l_a*l_b within a block and
# s_ac = l_a*l_c*phi across blocks. For a < b in block 1 and c < d in block 2
# the two "cross tetrads"
#   tau1 = s_ab*s_cd - s_ac*s_bd
#   tau2 = s_ab*s_cd - s_ad*s_bc
# both equal l_a*l_b*l_c*l_d*(1 - phi^2), i.e. they vanish iff phi^2 = 1.
# All other tetrads vanish for every phi and are therefore not used.
#
# Two statistics are provided:
#   (A) tetrad_wald():  joint Wald test that all cross tetrads vanish
#   (B) tetrad_ratio(): 1-df estimate of |phi|, a ratio of sums of products
#                       of covariances, with delta-method and bootstrap
#                       inference (main proposal)
#
# Covariances, not correlations: (B) is computed from the covariance matrix
# of `data`. Only the population value phi^2 is free of the scale of the
# indicators. The sample ratio is invariant to rescaling a whole block, to
# the order of the indicators within a block and to exchanging the blocks,
# but not to rescaling single indicators (unless their block has exactly two
# indicators). The same ratio computed from the correlation matrix is
# therefore a different estimator with a different standard error; it is not
# implemented here, and the standard error from calcovcov() is valid for the
# covariance version only.
#
# Functions:
#   tetrad_index(p1, p2)                     bookkeeping for the cross tetrads
#   cross_tetrads(S, idx)                    cross tetrads and their Jacobian
#   calcovcov(data)                          covariance matrix of the covariances
#   calcovcov_normal(S)                      normal-theory version of calcovcov()
#   tetrad_wald(data, nindicator, ...)       (A): list(T, df, p)
#   tetrad_ratio(data, nindicator)           (B): point estimate
#   tetrad_ratio_signed(data, nindicator)    (B): statistic for myboot() / jackknife()
#   tetrad_ratio_jacobian(data, nindicator)  (B): gradient
#   tetrad_delta_se(data, nindicator)        (B): list(tetrad, se)
#   tetradDM_ci(tetrad, se, alpha, scale)    (B): delta-method bounds
#   tetradDM(data, nindicator, alpha, scale) (B): estimate, se and bounds
#
# All covariance vectors are ordered like S[lower.tri(S)], which is the
# ordering calcovcov() uses.


## tetrad_index: bookkeeping for the cross tetrads of a (p1, p2) design.
# Only depends on the block sizes, so it can be computed once and reused.
# Returns
#   ix    one row per cross tetrad, four positions in S[lower.tri(S)]:
#         tetrad = s[ix[,1]] * s[ix[,2]] - s[ix[,3]] * s[ix[,4]]
#   quad  the indicators (a, b, c, d) and the type (1 = tau1, 2 = tau2)
#   rank  rank of the Jacobian of all cross tetrads under phi = 1
#   nonredundant  a fixed set of `rank` tetrads with linearly independent
#         gradients (only used by tetrad_wald(method = "subset"))
tetrad_index <- function(p1, p2 = p1){
  if(p1 < 2 || p2 < 2){
    stop("Each block needs at least 2 indicators")
  }
  p <- p1 + p2

  # position of s_ij in the vector S[lower.tri(S)]
  pos <- matrix(0L, p, p)
  pos[lower.tri(pos)] <- seq_len(p * (p - 1) / 2)
  pos <- pos + t(pos)

  pairs1 <- t(combn(p1, 2))        # a < b in block 1
  pairs2 <- t(combn(p2, 2)) + p1   # c < d in block 2
  grid <- expand.grid(k2 = seq_len(nrow(pairs2)), k1 = seq_len(nrow(pairs1)))
  ia <- pairs1[grid$k1, 1]
  ib <- pairs1[grid$k1, 2]
  ic <- pairs2[grid$k2, 1]
  id <- pairs2[grid$k2, 2]

  # tau1 and tau2 of the same quadruple are stored in adjacent rows
  nquad <- length(ia)
  ix <- matrix(0L, 2 * nquad, 4)
  odd  <- seq(1, 2 * nquad, by = 2)
  even <- odd + 1
  ix[odd, ]  <- cbind(pos[cbind(ia, ib)], pos[cbind(ic, id)],
                      pos[cbind(ia, ic)], pos[cbind(ib, id)])
  ix[even, ] <- cbind(pos[cbind(ia, ib)], pos[cbind(ic, id)],
                      pos[cbind(ia, id)], pos[cbind(ib, ic)])
  quad <- data.frame(a = rep(ia, each = 2), b = rep(ib, each = 2),
                     c = rep(ic, each = 2), d = rep(id, each = 2),
                     type = rep(1:2, times = nquad))

  idx <- list(p1 = p1, p2 = p2, p = p, ix = ix, quad = quad)

  # Rank of the Jacobian under H0. It has to come from the model and not
  # from the data: at a sample covariance matrix the Jacobian has a higher
  # rank, and the additional directions are pure sampling noise. Under
  # phi = 1 the model is a one-factor model, so the Jacobian is evaluated at
  # a one-factor covariance matrix with arbitrary unequal loadings.
  l <- log(seq_len(p) + 1)
  J0 <- cross_tetrads(tcrossprod(l), idx)$jacobian
  sv <- svd(J0)$d
  idx$rank <- sum(sv > 1e-8 * sv[1])
  # theory: the vanishing cross tetrads generate the one-factor model, which
  # has codimension p(p-3)/2 in the space of the off-diagonal covariances
  if(idx$rank != p * (p - 3) / 2){
    stop("Numerical rank of the tetrad Jacobian differs from p(p-3)/2")
  }
  # qr() only moves a column to the end if it is linearly dependent on the
  # previous ones, so this picks the first `rank` independent tetrads
  qrJ <- qr(t(J0))
  if(qrJ$rank != idx$rank){
    stop("qr() and svd() disagree about the rank of the tetrad Jacobian")
  }
  idx$nonredundant <- sort(qrJ$pivot[seq_len(idx$rank)])
  idx
}


## cross_tetrads: the cross tetrads of a covariance matrix and their
#  analytic Jacobian w.r.t. the off-diagonal covariances S[lower.tri(S)].
cross_tetrads <- function(S, idx){
  s <- S[lower.tri(S)]
  ix <- idx$ix
  tetrads <- s[ix[, 1]] * s[ix[, 2]] - s[ix[, 3]] * s[ix[, 4]]

  # d(s1*s2 - s3*s4) = s2 ds1 + s1 ds2 - s4 ds3 - s3 ds4
  k <- seq_len(nrow(ix))
  jacobian <- matrix(0, nrow(ix), length(s))
  jacobian[cbind(k, ix[, 1])] <- s[ix[, 2]]
  jacobian[cbind(k, ix[, 2])] <- s[ix[, 1]]
  jacobian[cbind(k, ix[, 3])] <- -s[ix[, 4]]
  jacobian[cbind(k, ix[, 4])] <- -s[ix[, 3]]

  list(tetrads = tetrads, jacobian = jacobian)
}


## calcovcov: Caluclates the variance covariance matrix of the off diagonal 
#              non-redundant covariances. 
# this function is used within the delta method function to derive omega for cov-
# matrices
calcovcov <- function(data) {
  n <- nrow(data)
  p <- ncol(data)
  size_n <- (p * p - p) / 2
  
  data_centered <- scale(data, center = TRUE, scale = FALSE)
  
  # Create indices for lower triangle
  indices <- which(lower.tri(matrix(0, p, p)), arr.ind = TRUE)
  
  # Initialize result matrix
  vc_r <- matrix(0, nrow = size_n, ncol = size_n)
  
  # Pre-calculate all possible products of centered variables
  products <- array(0, dim = c(n, p, p))
  for(i in 1:p) {
    for(j in i:p) {
      products[, i, j] <- data_centered[, i] * data_centered[, j] 
      products[, j, i] <- products[, i, j]
    }
  }
  
  # Calculate covariances using vectorized operations
  for(idx1 in 1:nrow(indices)) {
    x <- indices[idx1, "row"] 
    y <- indices[idx1, "col"]
    for(idx2 in idx1:nrow(indices)) {
      z <- indices[idx2, "row"] 
      t <- indices[idx2, "col"]
      # Calculate fourth-order moments using pre-computed products
      omega_xyzt <- mean(products[, x, y] * products[, z, t]) - 
        ( mean(products[, x, y]) * mean(products[, z, t]) )
      vc_r[idx1, idx2] <- omega_xyzt
      vc_r[idx2, idx1] <- omega_xyzt  
    }
  }
  return(vc_r)
}


## calcovcov_normal: normal-theory counterpart of calcovcov().
# Under normality n * cov(s_ij, s_kl) = s_ik * s_jl + s_il * s_jk.
# Same ordering as calcovcov().
calcovcov_normal <- function(S){
  indices <- which(lower.tri(S), arr.ind = TRUE)
  i <- indices[, "row"]
  j <- indices[, "col"]
  S[i, i] * S[j, j] + S[i, j] * S[j, i]
}


## tetrad_wald: joint Wald test of H0: all cross tetrads vanish
#  (Bollen & Ting style), T = n * t' (J Omega J')^- t.
#
# The Jacobian J of the 2*choose(p1,2)*choose(p2,2) cross tetrads has rank
# p(p-3)/2 under the model (9 for 3 + 3 indicators), so J Omega J' is singular
# and the generalised inverse has to respect that rank:
#   method = "truncate": J is replaced by its best approximation of the
#       theoretical rank (truncated singular value decomposition) and the
#       Moore-Penrose inverse of the resulting covariance matrix is used.
#       Uses all cross tetrads symmetrically, so the result does not depend
#       on the order of the indicators within a block.
#   method = "subset": classical choice, only the fixed non-redundant
#       tetrads idx$nonredundant are tested. The result depends on the order
#       of the indicators.
# The variables are rescaled to unit variance first. The hypothesis does not
# depend on the scale of the indicators, and without this step the truncated
# decomposition would.
#
# omega = "adf" uses the distribution-free calcovcov(), omega = "normal" the
# normal-theory covariance matrix of the covariances (only valid for normal
# data).
#
# Notes:
# - p(p-3)/2 are the degrees of freedom of the one-factor model for all
#   p indicators. This is a test of the whole one-factor model and not of
#   phi = 1 alone: for 3 + 3 indicators 8 of the 9 degrees of freedom belong
#   to the fit of the two-factor model, only 1 to phi = 1.
# - The chi-square approximation needs large samples. With the ADF matrix
#   the test is liberal for very small n and conservative for non-normal
#   data up to n of several hundred (see validate_tetrad.R).
# - Stops if the test cannot be computed (missing values, constant column,
#   not more observations than needed to estimate the covariance matrix of
#   the tested contrasts).
tetrad_wald <- function(data, nindicator, omega = c("adf", "normal"),
                        method = c("truncate", "subset"), idx = NULL){
  omega <- match.arg(omega)
  method <- match.arg(method)
  data <- as.matrix(data)
  n <- nrow(data)
  if(is.null(idx)) idx <- tetrad_index(nindicator, ncol(data) - nindicator)
  if(idx$p1 != nindicator || idx$p != ncol(data)){
    stop("idx does not belong to these block sizes")
  }
  r <- idx$rank
  if(anyNA(data)){
    stop("Missing values in data")
  }
  if(n - 1 <= max(r, idx$p)){
    stop("Too few observations for the tetrad Wald test")
  }
  sds <- apply(data, 2, sd)
  if(any(sds <= 0)){
    stop("Constant column in data")
  }

  data <- sweep(data, 2, sds, "/")
  S <- cov(data)
  ct <- cross_tetrads(S, idx)
  om <- if(omega == "adf") calcovcov(data) else calcovcov_normal(S)

  if(method == "truncate"){
    sv <- svd(ct$jacobian, nu = r, nv = r)
    # t = U D V' (s - sigma) + ..., so y estimates the r contrasts V'(s - sigma)
    y <- crossprod(sv$u, ct$tetrads) / sv$d[seq_len(r)]
    vy <- crossprod(sv$v, om %*% sv$v)
  } else {
    k <- idx$nonredundant
    y <- ct$tetrads[k]
    vy <- ct$jacobian[k, , drop = FALSE] %*% om %*% t(ct$jacobian[k, , drop = FALSE])
  }
  stat <- n * sum(y * solve(vy, y))

  list(T = stat, df = r, p = pchisq(stat, df = r, lower.tail = FALSE))
}


## tetrad_ratio: tetrad-ratio estimate of the factor correlation
#  (covariance version, see the top of the file).
#   rho2 = sum_{a<b, c<d} (s_ac*s_bd + s_ad*s_bc) / (2 * sum_{a<b} s_ab * sum_{c<d} s_cd)
# equals phi^2 under the congeneric two-factor model (no tau-equivalence
# needed), and 1 - rho2 is the mean cross tetrad divided by the mean of
# s_ab*s_cd. The function returns rho = sqrt(rho2) so that it is on the same
# scale as the HTMT and the CFA correlation.
#
# The numerator is computed from the block C = S[block 1, block 2]:
#   sum_{a != b, c != d} C_ac * C_bd
#     = sum(C)^2 - sum(rowSums(C)^2) - sum(colSums(C)^2) + sum(C^2)
# which is 2 times the sum over a < b, c < d above.
#
# Notes:
# - Tetrads only identify phi^2, so rho estimates |phi|: the sign of the
#   factor correlation is lost (HTMT keeps it).
# - rho does not depend on the scale of a block, but like the HTMT on
#   covariances it changes if single indicators are rescaled (not so in a
#   block of two indicators).
# - rho is not bounded by 1.
# - The method is meant for phi well away from 0. At phi = 0 the gradient of
#   rho2 vanishes: the normal approximation behind the standard error does
#   not hold, the intervals are not valid, and rho2 is negative (NA) in a
#   large share of the samples.
# - rho is not defined, and NA is returned with a warning, if the sum of
#   the covariances within a block is not positive, if rho2 is negative
#   (cross covariances of mixed sign) or if covariances are missing.

# tetrad_rho2: rho2 and its ingredients from a covariance matrix. Shared by
# tetrad_ratio(), tetrad_ratio_signed() and tetrad_ratio_jacobian().
# keep_negative = TRUE returns a negative rho2 as it is (no warning).
tetrad_rho2 <- function(S, nindicator, keep_negative = FALSE){
  if(nindicator < 2 || ncol(S) - nindicator < 2){
    stop("Each block needs at least 2 indicators")
  }
  i <- 1:nindicator
  C <- S[i, -i, drop = FALSE]
  w1 <- sum(S[i, i][lower.tri(S[i, i])])
  w2 <- sum(S[-i, -i][lower.tri(S[-i, -i])])
  num <- sum(C)^2 - sum(rowSums(C)^2) - sum(colSums(C)^2) + sum(C^2)
  rho2 <- num / (4 * w1 * w2)
  if(is.na(w1) || is.na(w2) || is.na(num)){
    warning("Missing values in the covariance matrix")
    rho2 <- NA_real_
  } else if(w1 <= 0 || w2 <= 0){
    warning("Non-positive sum of within-block covariances")
    rho2 <- NA_real_
  } else if(rho2 < 0 && !keep_negative){
    warning("Negative tetrad ratio inside sqrt()")
    rho2 <- NA_real_
  }
  list(rho2 = rho2, w1 = w1, w2 = w2, C = C)
}

# The point estimate.
tetrad_ratio <- function(data, nindicator){
  sqrt(tetrad_rho2(cov(data), nindicator)$rho2)
}

## tetrad_ratio_signed: the statistic for myboot() and jackknife().
# Equal to tetrad_ratio() whenever that is defined. A negative rho2 is not
# turned into NA but returned as -sqrt(-rho2), so that resamples with a
# negative ratio stay where they belong, in the lower tail of the bootstrap
# distribution (HTMT also keeps its negative values). myboot() drops NA
# values; with tetrad_ratio() as statistic the lower tail would be cut off,
# and in small non-normal samples the BC and BCa intervals would then lie too
# low (see validate_tetrad.R, part vii).
# A lower bound below 0 means that the interval for |phi| reaches 0.
# NA (with a warning) only if the sum of the covariances within a block is
# not positive or if covariances are missing.
tetrad_ratio_signed <- function(data, nindicator){
  rho2 <- tetrad_rho2(cov(data), nindicator, keep_negative = TRUE)$rho2
  sign(rho2) * sqrt(abs(rho2))
}

# function for analytical derivatives of the tetrad_ratio function
# (gradient of rho w.r.t. S[lower.tri(S)], same ordering as calcovcov())
tetrad_ratio_jacobian <- function(data, nindicator){
  S <- cov(data)
  p <- ncol(S)
  i <- 1:nindicator
  out <- tetrad_rho2(S, nindicator)
  if(is.na(out$rho2)){
    return(list(grad = rep(NA_real_, p * (p - 1) / 2), tetrad = NA_real_))
  }
  rho2 <- out$rho2
  C <- out$C

  # derivatives of rho2, arranged like S
  G <- matrix(0, p, p)
  G[i, i] <- -rho2 / out$w1
  G[-i, -i] <- -rho2 / out$w2
  # d num / d C_ac = 2 * (sum(C) - rowSums(C)[a] - colSums(C)[c] + C_ac)
  dC <- 2 * (sum(C) - outer(rowSums(C), colSums(C), "+") + C) / (4 * out$w1 * out$w2)
  G[-i, i] <- t(dC)

  # chain rule for rho = sqrt(rho2)
  rho <- sqrt(rho2)
  list(grad = G[lower.tri(G)] / (2 * rho), tetrad = rho)
}

# Delta-method core: jacobian + omega + standard error.
# Reused across multiple alphas without recomputation.
tetrad_delta_se <- function(data, nindicator){
  out <- tetrad_ratio_jacobian(data, nindicator)
  if(is.na(out$tetrad)){
    return(list(tetrad = NA_real_, se = NA_real_))
  }
  omega <- calcovcov(data)
  se <- sqrt(t(out$grad) %*% omega %*% out$grad / nrow(data))[1]
  list(tetrad = out$tetrad, se = se)
}

# Per-alpha extraction of the delta-method bounds from estimate + se.
#   scale = "rho":  symmetric interval for rho itself (default).
#   scale = "rho2": symmetric interval for rho^2 (standard error 2*rho*se),
#       square roots of its bounds, a negative lower bound is set to 0.
# The two differ in small samples only. The estimate and its standard error
# are negatively correlated, so on the rho scale the upper bound is somewhat
# conservative for normal data (the HTMT interval behaves the same way). The
# rho^2 scale gives a smaller upper bound: closer to the nominal level for
# normal data, but too liberal in small non-normal samples (see
# validate_tetrad.R). The two-sided coverage is about the same on both
# scales.
tetradDM_ci <- function(tetrad, se, alpha, scale = c("rho", "rho2")){
  scale <- match.arg(scale)
  z <- qnorm(p = 1 - (alpha / 2), mean = 0, sd = 1)
  if(scale == "rho"){
    return(list(lowerbound = tetrad - z * se, upperbound = tetrad + z * se))
  }
  list(lowerbound = sqrt(pmax(tetrad^2 - 2 * tetrad * z * se, 0)),
       upperbound = sqrt(tetrad^2 + 2 * tetrad * z * se))
}

# Full delta-method CI for one alpha.
tetradDM <- function(data, nindicator, alpha = 0.05, scale = c("rho", "rho2")){
  ds <- tetrad_delta_se(data, nindicator)
  ci <- tetradDM_ci(ds$tetrad, ds$se, alpha, scale = scale)
  list(tetrad = ds$tetrad, se = ds$se,
       lowerbound = ci$lowerbound, upperbound = ci$upperbound)
}
