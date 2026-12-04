# Common functions for the numerical checks of the tetrad ratio (base R only).

## ---- population covariance matrix of the congeneric two-factor model -------
pop_sigma <- function(l1, l2, phi, theta = NULL) {
  p1 <- length(l1); p2 <- length(l2); p <- p1 + p2
  L <- matrix(0, p, 2); L[1:p1, 1] <- l1; L[(p1 + 1):p, 2] <- l2
  Phi <- matrix(c(1, phi, phi, 1), 2, 2)
  if (is.null(theta)) theta <- rep(0.5, p)
  L %*% Phi %*% t(L) + diag(theta, p)
}

## ---- tetrad ratio: closed form, gradient matrix G ---------------------------
tetrad_ratio <- function(S, p1) {
  p <- ncol(S); i1 <- 1:p1; i2 <- (p1 + 1):p
  C  <- S[i1, i2, drop = FALSE]
  r  <- rowSums(C); k <- colSums(C); Tt <- sum(C)
  W1 <- (sum(S[i1, i1]) - sum(diag(S)[i1])) / 2
  W2 <- (sum(S[i2, i2]) - sum(diag(S)[i2])) / 2
  N  <- (Tt^2 - sum(r^2) - sum(k^2) + sum(C^2)) / 2
  rho2 <- N / (2 * W1 * W2)
  M  <- Tt - outer(r, k, "+") + C            # M_ac = sum of C without row a, col c
  G  <- matrix(0, p, p)
  G[i1, i1] <- -rho2 / W1
  G[i2, i2] <- -rho2 / W2
  G[i1, i2] <- M / (2 * W1 * W2)
  G[i2, i1] <- t(M) / (2 * W1 * W2)
  diag(G) <- 0
  list(rho2 = rho2, N = N, W1 = W1, W2 = W2, M = M, G = G,
       grad = G[lower.tri(G)])               # same ordering as calcovcov()
}

## ---- brute force over all (a<b, c<d) ---------------------------------------
tetrad_ratio_brute <- function(S, p1) {
  p <- ncol(S); i1 <- 1:p1; i2 <- (p1 + 1):p
  num <- 0; W1 <- 0; W2 <- 0; tau <- c(); wprod <- c(); q <- c()
  for (a in i1) for (b in i1) if (a < b) W1 <- W1 + S[a, b]
  for (c in i2) for (d in i2) if (c < d) W2 <- W2 + S[c, d]
  for (a in i1) for (b in i1) if (a < b)
    for (c in i2) for (d in i2) if (c < d) {
      num <- num + S[a, c] * S[b, d] + S[a, d] * S[b, c]
      tau <- c(tau, S[a, b] * S[c, d] - S[a, c] * S[b, d],
                    S[a, b] * S[c, d] - S[a, d] * S[b, c])
      wprod <- c(wprod, S[a, b] * S[c, d])
      q <- c(q, S[a, c] * S[b, d] / (S[a, b] * S[c, d]),
                S[a, d] * S[b, c] / (S[a, b] * S[c, d]))
    }
  list(rho2 = num / (2 * W1 * W2), tau = tau, wprod = wprod, q = q,
       W1 = W1, W2 = W2, num = num)
}

## ---- HTMT (as in R/HTMT.R, general p1) and HTMT2 ----------------------------
htmt <- function(S, p1) {
  p <- ncol(S); i1 <- 1:p1; i2 <- (p1 + 1):p
  A1 <- S[i1, i1]; A2 <- S[i2, i2]
  m1 <- mean(A1[lower.tri(A1)]); m2 <- mean(A2[lower.tri(A2)])
  mean(S[i1, i2]) / sqrt(m1 * m2)
}
htmt2 <- function(S, p1) {
  p <- ncol(S); i1 <- 1:p1; i2 <- (p1 + 1):p
  A1 <- S[i1, i1]; A2 <- S[i2, i2]
  gm <- function(x) exp(mean(log(x)))
  gm(S[i1, i2]) / sqrt(gm(A1[lower.tri(A1)]) * gm(A2[lower.tri(A2)]))
}

## ---- standard error of rho2 (covariance input), O(n p^2) form ---------------
tr_se <- function(X, p1) {
  X <- as.matrix(X); n <- nrow(X)
  S <- cov(X)
  tr <- tetrad_ratio(S, p1)
  Z <- scale(X, center = TRUE, scale = FALSE)
  psi <- 0.5 * rowSums((Z %*% tr$G) * Z)     # influence values, mean 0
  se2 <- sqrt(sum(psi^2)) / n
  list(rho2 = tr$rho2, se = se2, G = tr$G, grad = tr$grad)
}

## ---- correlation input: statistic and standard error ------------------------
tr_se_cor <- function(X, p1) {
  X <- as.matrix(X); n <- nrow(X)
  R <- cor(X)
  tr <- tetrad_ratio(R, p1)
  Zs <- scale(X, center = TRUE, scale = TRUE)   # standardised with the same divisor as cor()/cov()
  h <- rowSums(tr$G * R)
  A <- tr$G - diag(h)
  psi <- 0.5 * rowSums((Zs %*% A) * Zs)
  list(rho2 = tr$rho2, se = sqrt(sum(psi^2)) / n, mpsi = mean(psi))
}

## ---- normal-theory acov of the off-diagonal covariances ---------------------
omega_nt <- function(Sigma) {
  p <- ncol(Sigma)
  idx <- which(lower.tri(Sigma), arr.ind = TRUE)
  m <- nrow(idx); O <- matrix(0, m, m)
  for (u in 1:m) for (v in 1:m) {
    i <- idx[u, 1]; j <- idx[u, 2]; k <- idx[v, 1]; l <- idx[v, 2]
    O[u, v] <- Sigma[i, k] * Sigma[j, l] + Sigma[i, l] * Sigma[j, k]
  }
  O
}

## ---- central finite differences (hand-coded; no numDeriv) -------------------
fd_grad <- function(f, x, h = 1e-6) {
  sapply(seq_along(x), function(i) {
    e <- rep(0, length(x)); e[i] <- h * max(1, abs(x[i]))
    (f(x + e) - f(x - e)) / (2 * e[i])
  })
}
vec2sym <- function(v, p, dg = rep(1, p)) {       # off-diagonal vector -> matrix
  S <- matrix(0, p, p); S[lower.tri(S)] <- v; S <- S + t(S); diag(S) <- dg; S
}
