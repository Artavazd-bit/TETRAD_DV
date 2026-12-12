# chi-square test of vanishing tetrads (Bollen & Ting, 1993)
# only the tetrads that vanish when discriminant validity is violated are used
# the first three columns of data belong to factor 1, the last three to factor 2

## calcovcov: Caluclates the variance covariance matrix of the off diagonal 
#              non-redundant covariances. 
# this function is used within the tetrad test to derive omega for cov-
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

# the tetrads s_ab * s_cd - s_ef * s_gh, one row per tetrad: a, b, c, d, e, f, g, h
# 18 tetrads vanish only if the correlation of the factors is 1,
# these 9 are non-redundant

# ein redunantes tetrad mitaufnehmen und dann überprüfen wie sich die test statistik verhält
# ob die type 1 error rate alpha hält
# 
tetrads <- rbind(c(1, 2, 4, 5, 1, 4, 2, 5),
                 c(1, 2, 4, 5, 1, 5, 2, 4),
                 c(1, 2, 4, 6, 1, 4, 2, 6),
                 c(1, 2, 4, 6, 1, 6, 2, 4),
                 c(1, 2, 5, 6, 1, 5, 2, 6),
                 c(1, 3, 4, 5, 1, 4, 3, 5),
                 c(1, 3, 4, 5, 1, 5, 3, 4),
                 c(1, 3, 4, 6, 1, 4, 3, 6),
                 c(2, 3, 4, 5, 2, 4, 3, 5))

# test statistic T = n * t' (J omega J')^-1 t, chi-square with 9 degrees of freedom
tetrad_test <- function(data){
  n <- nrow(data)
  S <- cov(data) * (n-1)/n
  s <- S[lower.tri(S)]
  # position of s_ij in s, same ordering as in calcovcov
  pos <- matrix(0, ncol(S), ncol(S))
  pos[lower.tri(pos)] <- seq_along(s)
  pos <- pos + t(pos)
  i1 <- pos[tetrads[, 1:2]]
  i2 <- pos[tetrads[, 3:4]]
  i3 <- pos[tetrads[, 5:6]]
  i4 <- pos[tetrads[, 7:8]]
  tau <- s[i1] * s[i2] - s[i3] * s[i4]
  # derivatives of the tetrads with respect to the covariances
  k <- 1:nrow(tetrads)
  J <- matrix(0, nrow(tetrads), length(s))
  J[cbind(k, i1)] <- s[i2]
  J[cbind(k, i2)] <- s[i1]
  J[cbind(k, i3)] <- -s[i4]
  J[cbind(k, i4)] <- -s[i3]
  omega <- calcovcov(data)
  stat <- n * drop(t(tau) %*% solve(J %*% omega %*% t(J)) %*% tau)
  df <- nrow(tetrads)
  list(T = stat, df = df, p = pchisq(stat, df = df, lower.tail = FALSE))
}
