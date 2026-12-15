# calibrates the vines for the non-normal data (VITA)
# run once before the array job, creates the vines.rds file
source("renv/activate.R")
library(lavaan)
library(covsim)

source("R/generate_data.R")

conditions <- readRDS("conditions.rds")
models <- unique(conditions[, c("model_id", "model")])

# margins of the three indicators of a construct
margins <- list(list(distr = "chisq", df = 7),
                list(distr = "t", df = 5),
                list(distr = "chisq", df = 14))
margin_sd <- c(sqrt(2 * 7), sqrt(5 / 3), sqrt(2 * 14))
sdm <- rep(margin_sd, 2)

set.seed(20260501)
vines <- vector("list", nrow(models))
names(vines) <- models$model_id
for(i in 1:nrow(models)){
  fit <- lavaan::sem(models$model[i], do.fit = FALSE)
  popcov <- lavaan::lavInspect(fit, "implied")$cov
  sigma <- diag(sdm) %*% cov2cor(popcov) %*% diag(sdm)

  vine <- covsim::vita(margins = rep(margins, 2),
                       sigma.target = sigma,
                       family_set = c("clayton", "joe", "gumbel", "frank", "gauss"),
                       verbose = FALSE,
                       cores = 8)
  if(is.null(vine)) stop("calibration failed for model ", models$model_id[i])
  vines[[i]] <- list(vine = vine, scale = sqrt(diag(popcov)) / sdm, names = colnames(popcov))

  # check with a large sample
  d <- generate_data(n = 10^6, datatype = "vita", vine = vines[[i]])
  message(sprintf("model %d: largest deviation from the covariance matrix of the model: %.3f",
                  models$model_id[i], max(abs(cov(d) - popcov))))
}

saveRDS(vines, file = "vines.rds")