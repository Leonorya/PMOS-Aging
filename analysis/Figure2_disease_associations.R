# Figure 2 and Tables S2-S3: associations of PMOS with incident aging-related diseases.
# Input : results/cohort/cohort.rds, results/cohort/imputed.rds
# Output: results/disease_associations/*
source("analysis/utils.R")
cohort <- load_cohort()[, id := .I]; imputed <- load_imputed()

# ---------------- Part 1: settings ----------------
LAG_YEARS <- 2
REPRODUCTIVE <- c("menopause", "hrt", "ocp")
ENDPOINTS <- c("any", CATEGORIES)

events <- function(q, e) q[, .(n = .N, pmos_n = sum(pmos), pmos_events = sum(get(paste0("event_", e)) * pmos),
                               non_pmos_events = sum(get(paste0("event_", e)) * (1 - pmos)))]

# ---------------- Part 2: Cox models, Models 1-3 (Figure 2a; Table S2) ----------------
# Individual diseases without events among women with PMOS are not analyzed separately.
diseases <- DISEASES$disease[sapply(DISEASES$disease, function(e) events(cohort, e)$pmos_events > 0)]
associations <- rbind_list(lapply(names(MODELS), function(m) rbind_list(lapply(union(ENDPOINTS, diseases), function(e)
  cbind(model = m, endpoint = e, events(cohort, e),
        pool_over_imputations(cohort, imputed, function(q) term(fit_cox(q, e, MODELS[[m]])))))))) |> exp_ci()

# Proportional hazards for PMOS: Schoenfeld residuals (first imputed dataset)
ph_test <- rbind_list(lapply(ENDPOINTS, function(e)
  data.table(endpoint = e, p = cox.zph(fit_cox(complete_data(cohort, imputed, 1), e, MODEL3))$table["pmos", "p"])))

# ---------------- Part 3: heterogeneity across the seven disease categories ----------------
# Separate Cox models per category in the first imputed dataset; covariance of the category estimates from the
# participants' dfbeta residuals.
q1 <- complete_data(cohort, imputed, 1)
category_fits <- lapply(CATEGORIES, function(e) fit_cox(q1, e, MODEL3))
b <- sapply(category_fits, function(f) coef(f)[["pmos"]])
dfbeta <- sapply(category_fits, function(f) residuals(f, type = "dfbeta")[, which(names(coef(f)) == "pmos")])
heterogeneity <- equality_test(b, crossprod(dfbeta))

# ---------------- Part 4: standardized 10-year cumulative incidence (Figure 2b) ----------------
# Cause-specific Cox models for any aging-related disease and for death before it (Model 3); each woman with PMOS is
# predicted with PMOS present and with PMOS set to absent, and the predictions are averaged.
CURVE_TIMES <- seq(0, HORIZON, by = 1 / 12)
cumulative_incidence_curves <- function(q) {
  fits <- competing_cox(q, MODEL3)
  hh <- sapply(fits, hazard_increments, times = CURVE_TIMES)
  sapply(1:0, function(a) {
    population <- copy(q[pmos == 1])[, pmos := a]
    mean_cumulative_incidence(sapply(fits, relative_risk, newdata = population), hh)
  })
}
curve_summary <- function(q) { x <- cumulative_incidence_curves(q); cbind(x, x[, 1] - x[, 2]) }
point <- simplify2array(lapply(seq_along(imputed), function(i) curve_summary(complete_data(cohort, imputed, i))))
boot <- simplify2array(par_map(seq_len(BOOT_CURVES), function(b, q) {
  set.seed(SEED + b); curve_summary(q[sample.int(nrow(q), replace = TRUE)])
}, q = q1))
curves <- rbind_list(lapply(1:3, function(k) data.table(
  group = c("PMOS", "PMOS absent", "Difference")[k], time = CURVE_TIMES, estimate = rowMeans(point[, k, ]),
  lower = apply(boot[, k, ], 1, quantile, 0.025), upper = apply(boot[, k, ], 1, quantile, 0.975))))

# ---------------- Part 5: sensitivity analyses, Model 3 (Table S3) ----------------
# Excluding outcomes in the first 2 years
lagged <- rbind_list(lapply(ENDPOINTS, function(e) {
  keep <- !(cohort[[paste0("event_", e)]] == 1 & cohort[[paste0("time_", e)]] < LAG_YEARS)
  cbind(analysis = "Excluding first 2 years", endpoint = e, events(cohort[keep], e),
        pool_over_imputations(cohort[keep], lapply(imputed, function(x) x[keep]), function(q) term(fit_cox(q, e, MODEL3))))
}))
# Fine-Gray subdistribution hazards with death as a competing event
fine_gray <- function(q, e) {
  q <- copy(q)[, status := factor(get(paste0("status_", e)), 0:2, c("censored", "outcome", "death"))]
  fg <- finegray(model_formula(sprintf("Surv(time_%s, status)", e), c(MODEL3, "id")), data = q, etype = "outcome")
  term(coxph(model_formula("Surv(fgstart, fgstop, fgstatus)", MODEL3), data = fg, weights = fgwt, cluster = id, ties = "breslow"))
}
competing <- rbind_list(lapply(ENDPOINTS, function(e)
  cbind(analysis = "Fine-Gray", endpoint = e, events(cohort, e),
        pool_over_imputations(cohort, imputed, function(q) fine_gray(q, e)))))
# Additional adjustment for menopause, hormone replacement therapy and oral contraceptive use
reproductive <- rbind_list(lapply(ENDPOINTS, function(e)
  cbind(analysis = "Adjusted for reproductive factors", endpoint = e, events(cohort, e),
        pool_over_imputations(cohort, imputed, function(q) term(fit_cox(q, e, c(MODEL3, REPRODUCTIVE)))))))
sensitivity <- exp_ci(rbind(lagged, competing, reproductive))

saveRDS(list(associations = associations, ph_test = ph_test, heterogeneity = heterogeneity, curves = curves,
             sensitivity = sensitivity), result_path("disease_associations", "results.rds"))
