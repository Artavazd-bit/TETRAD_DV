# helper function
get_S <- function(data, use_cor = FALSE){
  if(use_cor) cor(data) else cov(data)
}

# Very simple function to calculate the HTMT
HTMT <- function(data, use_cor = FALSE, nindicator){
  S <- get_S(data, use_cor)
  i <- 1:nindicator
  m1 <- mean(S[i,i][lower.tri(S[i,i])])
  m2 <- mean(S[-i,-i][lower.tri(S[-i,-i])])
  if(m1 <= 0 || m2 <= 0){
    warning("Non-positive mean inside sqrt()")
    return(NaN)
  }
  mean(S[i,-i]) / sqrt(m1 * m2)
}

# helper function: geometric mean as the nth root of the product
geomean <- function(x){
  if(prod(x) < 0){
    warning("Negative product inside the root")
  }
  prod(x)^(1/length(x))
}

# Very simple function to calculate the HTMT2
HTMT2 <- function(data, use_cor = FALSE, nindicator){
  S <- get_S(data, use_cor)
  i <- 1:nindicator
  g1 <- geomean(S[i,i][lower.tri(S[i,i])])
  g2 <- geomean(S[-i,-i][lower.tri(S[-i,-i])])
  geomean(S[i,-i]) / sqrt(g1 * g2)
}
