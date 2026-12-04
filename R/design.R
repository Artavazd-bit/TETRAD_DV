
# creates the condition.rds file
# includes all simulation conditions and is used for the SLURM tasks
library(lavaan)
library(dplyr)
library(foreach)

nindicator <- 3
coefs <- 1
errorvar <- c(0.6, 0.5, 0.2)
corr <- c(0.7, 0.8, 0.9, 0.95, 1)
param <- expand.grid(loading = coefs, correlation = corr, nconstruct = c(2, 3, 4))
simModels <- foreach(i = 1:nrow(param), .combine = "rbind") %do%
  {
    k <- param$nconstruct[i]
    x <- function(j) paste0("x", j, 1:nindicator)
    pairs <- combn(k, 2)
    # all pairs of constructs have the same correlation
    simCommonFactor <- 
      paste(c(
        sapply(1:k, function(j) paste0("xi_", j, " =~ ", paste0(param$loading[i], "*", x(j), collapse = " + ")))
        , paste0("xi_", 1:k, " ~~ 1*xi_", 1:k)
        , paste0("xi_", pairs[1,], " ~~ ", param$correlation[i], "*xi_", pairs[2,])
        , sapply(1:k, function(j) paste0(x(j), " ~~ ", errorvar, "*", x(j)))
      ), collapse = "\n")
    save <- data.frame(
      loading = param$loading[i],
      correlation = param$correlation[i],
      nconstruct = k,
      model_id = i,
      model = simCommonFactor
    )
    save
  }
simModels
rm(coefs, corr, param, simCommonFactor, save, i, k, x, pairs)
short_models <- simModels[c("nconstruct", "correlation", "model", "model_id")]

dt_lookup <- data.frame(datatype = c(1, 2), 
                     dtype = c("normal", "vita")
)

conditions <- expand.grid(rep_batch = 1:10,
                          nconstruct = c(2, 3, 4),
                          correlation = c(0.7, 0.8, 0.9, 0.95, 1),
                          n = c(25, 50, 100, 200, 400, 800, 1600, 3200, 6400),
                          datatype = c(1 , 2)
                          )

conditions <- conditions %>%
              left_join(dt_lookup, by = "datatype") %>%
              left_join(short_models, by = c("nconstruct", "correlation"))

unique_cond <- unique(conditions[, c("nconstruct", "correlation", "n", "datatype")])
unique_cond <- unique_cond[order(unique_cond$nconstruct, unique_cond$correlation, unique_cond$n, unique_cond$datatype), ]
unique_cond$condition_id <- seq_len(nrow(unique_cond))

conditions <- conditions %>% left_join(unique_cond, by = c("nconstruct", "correlation", "n", "datatype"))
conditions <- conditions[order(conditions$condition_id, conditions$rep_batch), ]
conditions$task_id <- seq_len(nrow(conditions))

conditions <- conditions[, c("task_id", "condition_id", "rep_batch", "nconstruct",
                             "correlation", "n", "datatype", "dtype",
                             "model", "model_id")]
rownames(conditions) <- NULL

saveRDS(conditions, file = "conditions.rds")
message(sprintf("Wrote conditions.rds: %d rows (%d unique conditions x %d batches).",
                nrow(conditions), length(unique(conditions$condition_id)),
                length(unique(conditions$rep_batch))))








