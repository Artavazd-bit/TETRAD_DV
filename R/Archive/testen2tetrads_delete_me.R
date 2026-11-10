library(lavaan)
library(semTools)
library(doParallel)
library(foreach)
library(dplyr)
library(numDeriv)
library(Matrix)

source("Simu2/2026_03_07_setup_v2.R")
source("Simu2/2026_03_13_tetrads_v2.R")

model3 <- simModels$model[3]
model1 <- simModels$model[4]

n <- 1000

data3 <- lavaan::simulateData(model = model3,
                             sample.nobs = n, # Number of observations.
                             skewness = NULL,
                             kurtosis = NULL,
                             seed = NULL, # Set random seed.
                             empirical = TRUE, # Logical. If TRUE, the implied moments (Mu and Sigma) specify the empirical not population mean and covariance matrix.
                             return.type = "data.frame"
)

data1 <- lavaan::simulateData(model = model1,
                              sample.nobs = n, # Number of observations.
                              skewness = NULL,
                              kurtosis = NULL,
                              seed = NULL, # Set random seed.
                              empirical = TRUE, # Logical. If TRUE, the implied moments (Mu and Sigma) specify the empirical not population mean and covariance matrix.
                              return.type = "data.frame"
)

t3 <- tetrad(data3, model_unconstrained)
t1 <- tetrad(data1, model_unconstrained)

covcov1 <- calcovcov(data1)
covcov3 <- calcovcov(data3) 

grad1 <- tetrad_outer(data1, model_unconstrained)
grad3 <- tetrad_outer(data3, model_unconstrained)

tetradcov1 <- grad1$grad_tetrads %*% covcov1 %*% t(grad1$grad_tetrads)
tetradcov3 <- grad3$grad_tetrads %*% covcov3 %*% t(grad3$grad_tetrads)

T1 <- n * grad1$tetrads %*% solve(tetradcov1) %*% t(grad1$tetrads)
T3 <- n * grad3$tetrads %*% solve(tetradcov3) %*% t(grad3$tetrads)

rankMatrix(tetradcov1)
rankMatrix(tetradcov3)

rankMatrix(covcov1)
rankMatrix(covcov3)
