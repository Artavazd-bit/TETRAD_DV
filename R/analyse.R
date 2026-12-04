source("Rcode/cfa.R")
source("Rcode/HTMT.R")
source("Rcode/boot.R")
source("Rcode/tetrad.R")

collapse_warns <- function(w) {
  if (length(w) == 0L) return(NA_character_)
  paste(unique(w), collapse = " || ")
}

# Build three rows (uncon/con/lrt) of the long-format errors frame from a
# cfa_one() result. `attempted` is FALSE for the lrt row when either fit
# failed and lavTestLRT was therefore skipped.
build_cfa_err_rows <- function(estimator, res) {
  data.frame(
    estimator       = estimator,
    scope           = c("uncon", "con", "lrt"),
    attempted       = c(TRUE, TRUE,
                        !is.null(res$fit_uncon) && !is.null(res$fit_con)),
    error_message   = c(res$err_uncon, res$err_con, res$err_lrt),
    warning_message = c(collapse_warns(res$warns_uncon),
                        collapse_warns(res$warns_con),
                        collapse_warns(res$warns_lrt)),
    n_boot_valid    = NA_integer_,
    n_jack_valid    = NA_integer_,
    stringsAsFactors = FALSE
  )
}

# Time a single expression; returns list(value, secs).
time_call <- function(expr) {
  t0 <- Sys.time()
  val <- force(expr)
  list(value = val, secs = as.numeric(Sys.time() - t0, units = "secs"))
}

ci_battery <- function(data, nboot = 1000, nindicator = 3,
                       conf_levels = c(0.90, 0.95, 0.99)) {

  htmt_err   <- NA_character_
  warns_htmt <- character()

  # ---- CFA blocks: cfa_one handles per-step errors internally and never
  # throws, so the valid uncon point estimate survives a downstream LRT
  # failure (Heywood-driven NA in the SB scaling factor).
  cfa_res        <- cfa_one(data, estimator = "ML")
  cfa_robust_res <- cfa_one(data, estimator = "MLR")

  # ---- HTMT block: shared across alphas ----
  # Compute the point estimate and the bootstrap once per dataset; per-alpha
  # steps reuse them.
  htmt_res <- withCallingHandlers(
    tryCatch({
      pe   <- HTMT(data, use_cor = TRUE, nindicator = nindicator)
      tb   <- time_call(myboot(data, HTMT, use_cor = TRUE, nindicator = nindicator, nboot = nboot))
      b    <- tb$value
      list(htmt_pe = pe, b = b, t_boot = tb$secs, n_boot_valid = length(b))
    }, error = function(e) { htmt_err <<- conditionMessage(e); NULL }),
    warning = function(w) {
      warns_htmt <<- c(warns_htmt, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  # ---- HTMT2 block: same structure as the HTMT block ----
  htmt2_err   <- NA_character_
  warns_htmt2 <- character()
  htmt2_res <- withCallingHandlers(
    tryCatch({
      pe   <- HTMT2(data, use_cor = TRUE, nindicator = nindicator)
      tb   <- time_call(myboot(data, HTMT2, use_cor = TRUE, nindicator = nindicator, nboot = nboot))
      b    <- tb$value
      list(htmt2_pe = pe, b = b, t_boot = tb$secs, n_boot_valid = length(b))
    }, error = function(e) { htmt2_err <<- conditionMessage(e); NULL }),
    warning = function(w) {
      warns_htmt2 <<- c(warns_htmt2, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  # ---- Tetrad block: shared across alphas ----
  # Same structure as the HTMT block. The point estimate is tetrad_ratio();
  # the bootstrap and the jackknife use tetrad_ratio_signed(), which keeps
  # resamples with a negative ratio as negative values instead of NA.
  # If the tetrad ratio is not defined for the data set (NA with a warning),
  # no bootstrap is run and all four tetrad intervals are NA.
  tetrad_err   <- NA_character_
  warns_tetrad <- character()
  tetrad_res <- withCallingHandlers(
    tryCatch({
      td   <- time_call(tetrad_delta_se(data, nindicator))
      ds   <- td$value
      if (is.na(ds$tetrad)) stop("tetrad ratio not defined, see warning_message")
      tb   <- time_call(myboot(data, tetrad_ratio_signed, nindicator = nindicator, nboot = nboot))
      b    <- tb$value
      tj   <- time_call(jackknife(data, tetrad_ratio_signed, nindicator = nindicator))
      j    <- tj$value
      list(tetrad_pe = ds$tetrad, se = ds$se, b = b, j = j,
           t_delta_core = td$secs, t_boot = tb$secs, t_jack = tj$secs,
           n_boot_valid = length(b), n_jack_valid = length(j))
    }, error = function(e) { tetrad_err <<- conditionMessage(e); NULL }),
    warning = function(w) {
      warns_tetrad <<- c(warns_tetrad, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  # ---- Tetrad Wald test: joint test of all cross tetrads (lrt table) ----
  wald_err   <- NA_character_
  warns_wald <- character()
  wald_res <- withCallingHandlers(
    tryCatch(time_call(tetrad_wald(data, nindicator)),
             error = function(e) { wald_err <<- conditionMessage(e); NULL }),
    warning = function(w) {
      warns_wald <<- c(warns_wald, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  # ---- Per-conf-level CI extraction ----
  ci_rows <- vector("list", length(conf_levels))
  for (idx in seq_along(conf_levels)) {
    cl    <- conf_levels[idx]
    alpha <- 1 - cl

    # wald_cfa (ML) — keyed on the uncon fit, independent of con/LRT outcome.
    if (!is.null(cfa_res$fit_uncon)) {
      tw <- time_call({
        pe  <- lavaan::parameterEstimates(cfa_res$fit_uncon, level = cl)
        pe[pe$lhs == "xi_1" & pe$op == "~~" & pe$rhs == "xi_2", ]
      })
      row     <- tw$value
      cfa_est <- row$est
      cfa_lo  <- row$ci.lower
      cfa_up  <- row$ci.upper
      t_wald  <- cfa_res$t_uncon + tw$secs
    } else {
      cfa_est <- NA_real_; cfa_lo <- NA_real_; cfa_up <- NA_real_
      t_wald  <- NA_real_
    }

    # wald_cfa_robust (MLR)
    if (!is.null(cfa_robust_res$fit_uncon)) {
      tw_r <- time_call({
        pe_r <- lavaan::parameterEstimates(cfa_robust_res$fit_uncon, level = cl)
        pe_r[pe_r$lhs == "xi_1" & pe_r$op == "~~" & pe_r$rhs == "xi_2", ]
      })
      row_r       <- tw_r$value
      cfa_r_est   <- row_r$est
      cfa_r_lo    <- row_r$ci.lower
      cfa_r_up    <- row_r$ci.upper
      t_wald_r    <- cfa_robust_res$t_uncon + tw_r$secs
    } else {
      cfa_r_est <- NA_real_; cfa_r_lo <- NA_real_; cfa_r_up <- NA_real_
      t_wald_r  <- NA_real_
    }

    # perc derives from htmt_res
    if (!is.null(htmt_res)) {
      htmt_pe <- htmt_res$htmt_pe

      tq_p <- time_call(list(
        lo = unname(quantile(htmt_res$b, alpha / 2)),
        up = unname(quantile(htmt_res$b, 1 - alpha / 2))
      ))
      perc_lo <- tq_p$value$lo
      perc_up <- tq_p$value$up
      t_perc  <- htmt_res$t_boot + tq_p$secs
    } else {
      htmt_pe <- NA_real_
      perc_lo  <- perc_up  <- NA_real_; t_perc  <- NA_real_
    }

    # htmt2_perc derives from htmt2_res
    if (!is.null(htmt2_res)) {
      htmt2_pe <- htmt2_res$htmt2_pe

      tq_p2 <- time_call(list(
        lo = unname(quantile(htmt2_res$b, alpha / 2)),
        up = unname(quantile(htmt2_res$b, 1 - alpha / 2))
      ))
      perc2_lo <- tq_p2$value$lo
      perc2_up <- tq_p2$value$up
      t_perc2  <- htmt2_res$t_boot + tq_p2$secs
    } else {
      htmt2_pe <- NA_real_
      perc2_lo <- perc2_up <- NA_real_; t_perc2 <- NA_real_
    }

    # tetrad_delta / tetrad_perc / tetrad_bc / tetrad_bca all derive from
    # tetrad_res
    if (!is.null(tetrad_res)) {
      tetrad_pe <- tetrad_res$tetrad_pe

      tq_td <- time_call(tetradDM_ci(tetrad_pe, tetrad_res$se, alpha))
      td_lo <- tq_td$value$lowerbound
      td_up <- tq_td$value$upperbound
      t_td  <- tetrad_res$t_delta_core + tq_td$secs

      tq_tp <- time_call(list(
        lo = unname(quantile(tetrad_res$b, alpha / 2)),
        up = unname(quantile(tetrad_res$b, 1 - alpha / 2))
      ))
      tp_lo <- tq_tp$value$lo
      tp_up <- tq_tp$value$up
      t_tp  <- tetrad_res$t_boot + tq_tp$secs

      tq_tbc <- time_call(bootbc(tetrad_res$b, alpha = alpha, estimate = tetrad_pe))
      tbc_lo <- tq_tbc$value$lowerbound
      tbc_up <- tq_tbc$value$upperbound
      t_tbc  <- tetrad_res$t_boot + tq_tbc$secs

      tq_tbca <- time_call(bootbca(tetrad_res$b, tetrad_res$j,
                                   alpha = alpha, estimate = tetrad_pe))
      tbca_lo <- tq_tbca$value$lowerbound
      tbca_up <- tq_tbca$value$upperbound
      t_tbca  <- tetrad_res$t_boot + tetrad_res$t_jack + tq_tbca$secs
    } else {
      tetrad_pe <- NA_real_
      td_lo   <- td_up   <- NA_real_; t_td   <- NA_real_
      tp_lo   <- tp_up   <- NA_real_; t_tp   <- NA_real_
      tbc_lo  <- tbc_up  <- NA_real_; t_tbc  <- NA_real_
      tbca_lo <- tbca_up <- NA_real_; t_tbca <- NA_real_
    }

    ci_rows[[idx]] <- data.frame(
      conf_level = cl,
      estimator  = c("cfa",      "cfa",             "htmt",  "htmt2",
                     "tetrad",       "tetrad",      "tetrad",    "tetrad"),
      method     = c("wald_cfa", "wald_cfa_robust", "perc",  "htmt2_perc",
                     "tetrad_delta", "tetrad_perc", "tetrad_bc", "tetrad_bca"),
      estimate   = c(cfa_est,    cfa_r_est,         htmt_pe, htmt2_pe,
                     tetrad_pe,      tetrad_pe,     tetrad_pe,   tetrad_pe),
      lowerbound = c(cfa_lo,     cfa_r_lo,          perc_lo, perc2_lo,
                     td_lo,          tp_lo,         tbc_lo,      tbca_lo),
      upperbound = c(cfa_up,     cfa_r_up,          perc_up, perc2_up,
                     td_up,          tp_up,         tbc_up,      tbca_up),
      time       = c(t_wald,     t_wald_r,          t_perc,  t_perc2,
                     t_td,           t_tp,          t_tbc,       t_tbca),
      stringsAsFactors = FALSE
    )
  }

  ci <- do.call(rbind, ci_rows)
  rownames(ci) <- NULL

  lrt_ml  <- cfa_res$lrt
  lrt_mlr <- cfa_robust_res$lrt
  # The third row is the tetrad Wald test: statistic, degrees of freedom and
  # p-value in the chisq_diff / df_diff / p_diff columns. It is not a
  # difference test and its 9 degrees of freedom (3 + 3 indicators) test the
  # whole one-factor model, not phi = 1 alone.
  wald <- if (!is.null(wald_res)) wald_res$value else NULL
  lrt <- data.frame(
    method     = c("standard", "robust", "tetrad_wald"),
    chisq_diff = c(if (!is.null(lrt_ml))  lrt_ml$chisq_diff  else NA_real_,
                   if (!is.null(lrt_mlr)) lrt_mlr$chisq_diff else NA_real_,
                   if (!is.null(wald))    wald$T             else NA_real_),
    df_diff    = c(if (!is.null(lrt_ml))  lrt_ml$df_diff     else NA_real_,
                   if (!is.null(lrt_mlr)) lrt_mlr$df_diff    else NA_real_,
                   if (!is.null(wald))    wald$df            else NA_integer_),
    p_diff     = c(if (!is.null(lrt_ml))  lrt_ml$p_diff      else NA_real_,
                   if (!is.null(lrt_mlr)) lrt_mlr$p_diff     else NA_real_,
                   if (!is.null(wald))    wald$p             else NA_real_),
    time       = c(cfa_res$t_uncon        + cfa_res$t_con        + cfa_res$t_lrt,
                   cfa_robust_res$t_uncon + cfa_robust_res$t_con + cfa_robust_res$t_lrt,
                   if (!is.null(wald_res)) wald_res$secs else NA_real_),
    stringsAsFactors = FALSE
  )

  errors <- rbind(
    build_cfa_err_rows("cfa",        cfa_res),
    build_cfa_err_rows("cfa_robust", cfa_robust_res),
    data.frame(
      estimator       = "htmt",
      scope           = NA_character_,
      attempted       = TRUE,
      error_message   = htmt_err,
      warning_message = collapse_warns(warns_htmt),
      n_boot_valid    = if (!is.null(htmt_res)) htmt_res$n_boot_valid else NA_integer_,
      n_jack_valid    = NA_integer_,
      stringsAsFactors = FALSE
    ),
    data.frame(
      estimator       = "htmt2",
      scope           = NA_character_,
      attempted       = TRUE,
      error_message   = htmt2_err,
      warning_message = collapse_warns(warns_htmt2),
      n_boot_valid    = if (!is.null(htmt2_res)) htmt2_res$n_boot_valid else NA_integer_,
      n_jack_valid    = NA_integer_,
      stringsAsFactors = FALSE
    ),
    # one row for both tetrad statistics; messages of the Wald test carry
    # the prefix "tetrad_wald: "
    data.frame(
      estimator       = "tetrad",
      scope           = NA_character_,
      attempted       = TRUE,
      error_message   = collapse_warns(c(
        if (!is.na(tetrad_err)) tetrad_err,
        if (!is.na(wald_err))   paste0("tetrad_wald: ", wald_err))),
      warning_message = collapse_warns(c(
        warns_tetrad,
        if (length(warns_wald) > 0L) paste0("tetrad_wald: ", warns_wald))),
      n_boot_valid    = if (!is.null(tetrad_res)) tetrad_res$n_boot_valid else NA_integer_,
      n_jack_valid    = if (!is.null(tetrad_res)) tetrad_res$n_jack_valid else NA_integer_,
      stringsAsFactors = FALSE
    )
  )

  list(ci = ci, lrt = lrt, errors = errors)
}
