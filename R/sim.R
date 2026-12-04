source("renv/activate.R")

suppressPackageStartupMessages({
  library(lavaan)
  library(covsim)
})

# loads the helper functions
source("Rcode/cfa.R")
source("Rcode/HTMT.R")
source("Rcode/boot.R")
source("Rcode/tetrad.R")
source("Rcode/analyse.R")
source("Rcode/generate_data.R")

# setting for SLURM and L'Ecuyer
MASTER_SEED   <- 20260501L
REPS_PER_TASK <- 100L
NBOOT         <- 1000L
CONF_LEVELS   <- c(0.90, 0.95, 0.99)

# task_id is the task from SLURM if run on local task_id is set to 1
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
if (is.na(task_id) || task_id < 1L) stop("Invalid SLURM_ARRAY_TASK_ID: ", task_id)

# read the conditions
conditions <- readRDS("conditions.rds")
cond <- conditions[conditions$task_id == task_id, , drop = FALSE]
if (nrow(cond) != 1L) {
  stop(sprintf("Expected 1 row for task_id=%d, got %d.", task_id, nrow(cond)))
}

# set the simulation conditions
# the calibrated vine for the non-normal data (calibrate.R)
vine <- if (cond$dtype == "vita") readRDS("vines.rds")[[as.character(cond$model_id)]] else NULL

# all pairs of constructs, each pair is analysed with its six indicators
pairs <- combn(cond$nconstruct, 2)

message(sprintf(
  "Task %d: condition_id=%d batch=%d | constructs=%d n=%d rho=%.2f dtype=%s | %d reps",
  task_id, cond$condition_id, cond$rep_batch, cond$nconstruct, cond$n, cond$correlation,
  cond$dtype, REPS_PER_TASK
))

# reproducibility
# we set a master set and then set the streams of random states
RNGkind("L'Ecuyer-CMRG")
set.seed(MASTER_SEED)
stream <- .Random.seed
first  <- (task_id - 1L) * REPS_PER_TASK
for (i in seq_len(first)) stream <- parallel::nextRNGStream(stream)
streams <- vector("list", REPS_PER_TASK)
for (k in seq_len(REPS_PER_TASK)) {
  stream <- parallel::nextRNGStream(stream)
  streams[[k]] <- stream
}

# initialising output files
ci_list   <- vector("list", REPS_PER_TASK)
lrt_list  <- vector("list", REPS_PER_TASK)
err_list  <- vector("list", REPS_PER_TASK)
data_list <- vector("list", REPS_PER_TASK)

cond_cols <- cond[, c("task_id", "condition_id", "rep_batch", "nconstruct",
                      "correlation", "n", "datatype", "dtype")]

# main simulation script
for (k in seq_len(REPS_PER_TASK)) {
  seed_k <- streams[[k]]
  assign(".Random.seed", seed_k, envir = globalenv())

  gen_err   <- NA_character_
  gen_warns <- character()
  d <- withCallingHandlers(
    tryCatch(
      generate_data(n = cond$n, population_model = cond$model,
                    datatype = cond$dtype, vine = vine),
      error = function(e) { gen_err <<- conditionMessage(e); NULL }
    ),
    warning = function(w) {
      gen_warns <<- c(gen_warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  data_list[[k]] <- list(
    rep_in_batch = k,
    task_id      = task_id,
    condition_id = cond$condition_id,
    rep_batch    = cond$rep_batch,
    seed         = seed_k,
    data         = d
  )

  if (is.null(d)) {
    msg <- paste0("generate_data: ", gen_err)
    res_na <- list(
      ci = data.frame(
        conf_level = rep(CONF_LEVELS, each = 8),
        estimator  = rep(c("cfa", "cfa", "htmt", "htmt2",
                           "tetrad", "tetrad", "tetrad", "tetrad"),
                         times = length(CONF_LEVELS)),
        method     = rep(c("wald_cfa", "wald_cfa_robust",
                           "perc", "htmt2_perc",
                           "tetrad_delta", "tetrad_perc",
                           "tetrad_bc", "tetrad_bca"),
                         times = length(CONF_LEVELS)),
        estimate   = NA_real_, lowerbound = NA_real_, upperbound = NA_real_,
        time       = NA_real_,
        stringsAsFactors = FALSE
      ),
      lrt = data.frame(
        method     = c("standard", "robust", "tetrad_wald"),
        chisq_diff = NA_real_, df_diff = NA_real_,
        p_diff     = NA_real_, time    = NA_real_,
        stringsAsFactors = FALSE
      ),
      errors = data.frame(
        estimator       = c(rep("cfa", 3), rep("cfa_robust", 3), "htmt", "htmt2", "tetrad"),
        scope           = c("uncon", "con", "lrt",
                            "uncon", "con", "lrt", NA_character_, NA_character_, NA_character_),
        attempted       = FALSE,
        error_message   = msg,
        warning_message = NA_character_,
        n_boot_valid    = NA_integer_,
        n_jack_valid    = NA_integer_,
        stringsAsFactors = FALSE
      )
    )
    res_list <- lapply(seq_len(ncol(pairs)), function(p) res_na)
  } else {
    res_list <- lapply(seq_len(ncol(pairs)), function(p) {
      dp <- d[, c(paste0("x", pairs[1, p], 1:3), paste0("x", pairs[2, p], 1:3))]
      colnames(dp) <- c("x11", "x12", "x13", "x21", "x22", "x23")
      ci_battery(dp, nboot = NBOOT, conf_levels = CONF_LEVELS)
    })
  }

  # add the pair to every table and stack the pairs
  res <- lapply(c(ci = "ci", lrt = "lrt", errors = "errors"), function(tab)
    do.call(rbind, lapply(seq_len(ncol(pairs)), function(p)
      cbind(construct1 = pairs[1, p], construct2 = pairs[2, p], res_list[[p]][[tab]]))))

  if (length(gen_warns) > 0L) {
    gen_msg <- paste0("generate_data: ",
                      paste(unique(gen_warns), collapse = " || "))
    res$errors$warning_message <- ifelse(
      is.na(res$errors$warning_message),
      gen_msg,
      paste(gen_msg, res$errors$warning_message, sep = " || ")
    )
  }

  prefix <- cbind(cond_cols, rep_in_batch = k, row.names = NULL)
  prefix$seed <- I(list(seed_k))

  expand <- function(p, n) {
    out <- p[rep(1L, n), , drop = FALSE]
    rownames(out) <- NULL
    out
  }

  ci_list[[k]]  <- cbind(expand(prefix, nrow(res$ci)),     res$ci,     row.names = NULL)
  lrt_list[[k]] <- cbind(expand(prefix, nrow(res$lrt)),    res$lrt,    row.names = NULL)
  err_list[[k]] <- cbind(expand(prefix, nrow(res$errors)), res$errors, row.names = NULL)
}

# storing of the results
# ci tables include the main findings
# error tables report the missings, warning and error messages
# datasets lists include all the datasets generated for each simulation run
# lrt tables report the findings of constrained phi approach
results_ci  <- do.call(rbind, ci_list)
results_lrt <- do.call(rbind, lrt_list)
results_err <- do.call(rbind, err_list)

dir.create("results/ci",       recursive = TRUE, showWarnings = FALSE)
dir.create("results/lrt",      recursive = TRUE, showWarnings = FALSE)
dir.create("results/errors",   recursive = TRUE, showWarnings = FALSE)
dir.create("results/datasets", recursive = TRUE, showWarnings = FALSE)

saveRDS(results_ci,
        file = file.path("results/ci",       sprintf("ci_task_%05d.rds",     task_id)))
saveRDS(results_lrt,
        file = file.path("results/lrt",      sprintf("lrt_task_%05d.rds",    task_id)))
saveRDS(results_err,
        file = file.path("results/errors",   sprintf("errors_task_%05d.rds", task_id)))
saveRDS(data_list,
        file = file.path("results/datasets", sprintf("df_task_%05d.rds",     task_id)))

message(sprintf("Task %d done: ci=%d, lrt=%d, errors=%d rows, datasets=%d.",
                task_id, nrow(results_ci), nrow(results_lrt), nrow(results_err),
                length(data_list)))

writeLines(capture.output(sessionInfo()), con = stderr())
