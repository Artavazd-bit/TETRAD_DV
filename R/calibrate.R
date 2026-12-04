# calibrates the vines for the non-normal data (VITA)
# run once before the array job, creates the vines.rds file
source("renv/activate.R")
library(lavaan)
library(covsim)

source("Rcode/generate_data.R")

conditions <- readRDS("conditions.rds")
models <- unique(conditions[, c("model_id", "model")])

# margins of the three indicators of a construct
margins <- list(list(distr = "chisq", df = 3),
                list(distr = "t", df = 5),
                list(distr = "chisq", df = 3))
margin_sd <- c(sqrt(2 * 3), sqrt(5 / 3), sqrt(2 * 3))

set.seed(20260501)
vines <- vector("list", nrow(models))
names(vines) <- models$model_id
for(i in 1:nrow(models)){
  fit <- lavaan::sem(models$model[i], do.fit = FALSE)
  popcov <- lavaan::lavInspect(fit, "implied")$cov
  sdm <- rep(margin_sd, ncol(popcov) / 3)

  # vita needs the variances of the margins, so the vine is calibrated to the
  # correlations of the model and generate_data() rescales the columns
  vine <- covsim::vita(margins = rep(margins, ncol(popcov) / 3),
                       sigma.target = diag(sdm) %*% cov2cor(popcov) %*% diag(sdm),
                       family_set = c("clayton", "joe", "gumbel", "frank"),
                       verbose = FALSE,
                       cores = 1)
  if(is.null(vine)) stop("calibration failed for model ", models$model_id[i])
  vines[[i]] <- list(vine = vine, scale = sqrt(diag(popcov)) / sdm, names = colnames(popcov))

  # check with a large sample
  d <- generate_data(n = 10^6, datatype = "vita", vine = vines[[i]])
  message(sprintf("model %d: largest deviation from the covariance matrix of the model: %.3f",
                  models$model_id[i], max(abs(cov(d) - popcov))))
}

saveRDS(vines, file = "vines.rds")
