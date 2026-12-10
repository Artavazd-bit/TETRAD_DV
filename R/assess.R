# assesses discriminant validity with the 7 methods
# reads the ci and lrt tables of all tasks and creates the results/dv.rds file

ci  <- do.call(rbind, lapply(list.files("results/ci",  pattern = "\\.rds$", full.names = TRUE), readRDS))
lrt <- do.call(rbind, lapply(list.files("results/lrt", pattern = "\\.rds$", full.names = TRUE), readRDS))

# confidence intervals: discriminant validity if the interval does not contain 1
ci$method <- c(wald_cfa = "cfa_ml", wald_cfa_robust = "cfa_mlr",
               perc = "htmt", htmt2_perc = "htmt2")[ci$method]
ci$source <- "ci"
ci$dv <- !(ci$lowerbound < 1 & ci$upperbound > 1)
ci$chisq <- ci$df <- ci$p <- NA

# chi-square tests: discriminant validity if a correlation of 1 is rejected
lrt$method <- c(standard = "con_phi_ml", robust = "con_phi_mlr",
                tetrad = "tetrad")[lrt$method]
lrt$source <- "chisq"
lrt$chisq <- lrt$chisq_diff
lrt$df <- lrt$df_diff
lrt$p <- lrt$p_diff
lrt$dv <- lrt$p < 0.05
lrt$conf_level <- lrt$estimate <- lrt$lowerbound <- lrt$upperbound <- NA

cols <- c("task_id", "condition_id", "rep_batch", "correlation", "n", "dtype",
          "rep_in_batch", "method", "source", "estimate", "lowerbound",
          "upperbound", "conf_level", "chisq", "df", "p", "time", "dv")
dv <- rbind(lrt[, cols], ci[, cols])
dv$method <- factor(dv$method, levels = c("tetrad", "cfa_ml", "cfa_mlr", "htmt", "htmt2",
                                          "con_phi_ml", "con_phi_mlr"))
dv <- dv[order(dv$task_id, dv$rep_in_batch, dv$method), ]
rownames(dv) <- NULL

saveRDS(dv, file = "results/dv.rds")
