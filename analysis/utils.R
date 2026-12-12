# Shared settings and helper functions sourced by every analysis script.
# Run all scripts from the repository root, e.g. `Rscript analysis/00_cohort.R`.
suppressPackageStartupMessages({library(data.table); library(survival)})

# ---------------- Part 1: settings ----------------
DATA_DIR        <- "data"
RESULTS_DIR     <- "results"
N_CORES         <- 10                       # maximum number of parallel workers
SEED            <- 20260913
N_IMPUTATIONS   <- 20
MICE_ITERATIONS <- 20
END_OF_FOLLOWUP <- as.Date("2023-11-01")
HORIZON         <- 10                       # years, standardized risks
TIE_OFFSET      <- 0.5 / 365.25             # years between same-day state entries
BOOT_CURVES     <- 1000                     # standardized cumulative incidence, state occupation, years lived
BOOT_RISK       <- 500                      # effect modification risk differences
BOOT_AF         <- 100                      # attributable fractions
BMI_BREAKS      <- c(-Inf, 25, 30, Inf)     # Model 3 BMI category: <25, 25 to <30, >=30 kg/m2

MODEL1 <- c("age", "ethnicity", "townsend", "education")
MODEL2 <- c(MODEL1, "diet_score", "physical_activity", "smoking", "alcohol", "sleep_duration", "menarche_age")
MODEL3 <- c(MODEL2, "bmi_category")
MODELS <- list(M1 = MODEL1, M2 = MODEL2, M3 = MODEL3)
COVARIATES <- c(setdiff(MODEL3, "bmi_category"), "bmi")   # imputed; BMI category derived from imputed BMI

# Aging-related diseases: ICD-10 codes of hospital inpatient records (Table S1)
DISEASES <- data.frame(
  disease  = c("CAD", "Stroke", "HF", "AF", "AS", "T2D", "Cancer", "Dementia", "PD", "CKD",
               "Fatty_liver", "Fibrosis_cirrhosis", "Portal_hypertension", "Liver_decompensation", "COPD"),
  category = c("CVD", "CVD", "CVD", "CVD", "CVD", "T2D", "Cancer", "Neuro", "Neuro", "CKD",
               "Liver", "Liver", "Liver", "Liver", "COPD"),
  icd10    = c("^I2[0-5]", "^I6[0-4]", "^I50", "^I48", "^I35[02]$", "^E11", "^C(?!44)[0-9]{2}",
               "^(A810|F0[0-3]|F051|F106|G30|G31[018]|I673)", "^G20", "^N18",
               "^K760", "^K74[0126]", "^K766", "^(K72[19]|K767)", "^J4[34]"))
CATEGORIES <- unique(DISEASES$category)
STATES <- c("Disease_free", "First_disease", "Multimorbidity", "Death")

# ---------------- Part 2: input/output ----------------
result_path <- function(...) {
  path <- file.path(RESULTS_DIR, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}
read_result <- function(...) readRDS(file.path(RESULTS_DIR, ...))
load_cohort <- function() read_result("cohort", "cohort.rds")
load_imputed <- function() read_result("cohort", "imputed.rds")

# Run fun over x on up to N_CORES workers; functions and settings in the global environment are copied to the workers,
# and data are passed through `...`. `setup` runs on each worker afterwards (e.g. compiling C++ code).
par_map <- function(x, fun, ..., setup = NULL) {
  cl <- parallel::makeCluster(min(N_CORES, parallel::detectCores()))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, function() suppressPackageStartupMessages({library(data.table); library(survival)}))
  shared <- Filter(function(n) is.function(get(n, globalenv())) || grepl("^[A-Z_0-9]+$", n), ls(globalenv()))
  parallel::clusterExport(cl, shared, envir = globalenv())
  if (!is.null(setup)) parallel::clusterCall(cl, setup)
  parallel::parLapply(cl, x, fun, ...)
}
rbind_list <- function(x) rbindlist(x, fill = TRUE)

# ---------------- Part 3: multiple imputation ----------------
# MICE with predictive mean matching (continuous), logistic and polytomous regression (categorical); the event
# indicator and the Nelson-Aalen cumulative hazard of any aging-related disease enter as auxiliary predictors.
impute <- function(d, variables) {
  x <- d[, c("pmos", "event_any", variables), with = FALSE]
  x[, cumhaz := nelson_aalen(d$time_any, d$event_any)]
  imp <- mice::mice(x, m = N_IMPUTATIONS, maxit = MICE_ITERATIONS, donors = 5, seed = SEED, printFlag = FALSE)
  lapply(seq_len(N_IMPUTATIONS), function(i) as.data.table(mice::complete(imp, i))[, variables, with = FALSE])
}
nelson_aalen <- function(time, event) {
  fit <- survfit(Surv(time, event) ~ 1)
  stepfun(fit$time, c(0, cumsum(fit$n.event / fit$n.risk)))(time)
}
# Completed dataset i: the cohort with the imputed variables replaced.
complete_data <- function(d, imputed, i) {
  q <- copy(d)
  for (v in names(imputed[[i]])) set(q, j = v, value = imputed[[i]][[v]])
  if ("bmi" %in% names(imputed[[i]])) q[, bmi_category := cut(bmi, BMI_BREAKS, right = FALSE)]
  q
}

# Rubin's rules
pool_rubin <- function(estimate, variance) {
  m <- length(estimate); q <- mean(estimate); u <- mean(variance); b <- var(estimate)
  v <- u + (1 + 1 / m) * b
  df <- (m - 1) * (1 + u / ((1 + 1 / m) * b))^2
  crit <- qt(0.975, df)
  data.table(estimate = q, se = sqrt(v), lower = q - crit * sqrt(v), upper = q + crit * sqrt(v),
             p = 2 * pt(-abs(q / sqrt(v)), df))
}
# Multivariate Rubin's rules for a coefficient vector
pool_rubin_vector <- function(coefficients, covariances) {
  b <- do.call(rbind, coefficients); m <- nrow(b)
  list(b = colMeans(b), v = Reduce(`+`, covariances) / m + (1 + 1 / m) * cov(b))
}
exp_ci <- function(x) x[, `:=`(HR = exp(estimate), HR_lower = exp(lower), HR_upper = exp(upper))][]

# ---------------- Part 4: regression models ----------------
model_formula <- function(response, covariates, exposure = "pmos")
  as.formula(paste(response, "~", paste(c(exposure, covariates), collapse = " + ")))
term <- function(fit, name = "pmos") c(estimate = coef(fit)[[name]], variance = vcov(fit)[name, name])

# Cox model for an endpoint with time since baseline as the time scale
fit_cox <- function(q, endpoint, covariates, exposure = "pmos")
  coxph(model_formula(sprintf("Surv(time_%s, event_%s)", endpoint, endpoint), covariates, exposure), data = q, ties = "efron",
        model = TRUE)

# Estimate for PMOS pooled across imputed datasets; fit(q) returns c(estimate, variance)
pool_over_imputations <- function(d, imputed, fit) {
  est <- t(vapply(seq_along(imputed), function(i) fit(complete_data(d, imputed, i)), numeric(2)))
  pool_rubin(est[, 1], est[, 2])
}

# Wald test that k estimates are equal, given their k x k covariance
equality_test <- function(b, v) {
  contrast <- cbind(-1, diag(length(b) - 1))
  d <- as.numeric(contrast %*% b)
  chisq <- as.numeric(t(d) %*% solve(contrast %*% v %*% t(contrast), d))
  data.table(chisq = chisq, df = length(b) - 1, p = pchisq(chisq, length(b) - 1, lower.tail = FALSE))
}

# ---------------- Part 5: standardized risks ----------------
# Baseline cumulative hazard increments of a Cox model between successive points of a time grid
hazard_increments <- function(fit, times) {
  bh <- basehaz(fit, centered = TRUE)
  pmax(0, diff(c(0, bh$hazard)[findInterval(times, bh$time) + 1L]))
}
relative_risk <- function(fit, newdata) as.numeric(predict(fit, newdata = newdata, type = "risk", reference = "sample"))

# Cumulative incidence of the event with a competing event, averaged over participants, at each grid time.
# rr: participant x 2 relative risks (event, competing event); hh: interval x 2 hazard increments.
mean_cumulative_incidence <- function(rr, hh) {
  free <- rep(1, nrow(rr)); cif <- numeric(nrow(rr)); out <- numeric(nrow(hh) + 1)
  for (t in seq_len(nrow(hh))) {
    h1 <- rr[, 1] * hh[t, 1]; h <- h1 + rr[, 2] * hh[t, 2]
    cif <- cif + ifelse(h > 0, free * -expm1(-h) * h1 / h, 0)
    free <- free * exp(-h)
    out[t + 1] <- mean(cif)
  }
  out
}
# Cause-specific Cox models for any aging-related disease and for death before it
competing_cox <- function(q, covariates, exposure = "pmos") {
  q <- copy(q)[, death_first := as.integer(status_any == 2)]
  list(coxph(model_formula("Surv(time_any, event_any)", covariates, exposure), data = q, ties = "breslow", model = TRUE),
       coxph(model_formula("Surv(time_any, death_first)", covariates, exposure), data = q, ties = "breslow", model = TRUE))
}
# Standardized risk at HORIZON with every row of `population` set to the given exposure value
standardized_risk <- function(fits, population, exposure, value) {
  times <- seq(0, HORIZON, by = 1 / 12)
  population <- copy(population); set(population, j = exposure, value = value)
  rr <- sapply(fits, relative_risk, newdata = population)
  tail(mean_cumulative_incidence(rr, sapply(fits, hazard_increments, times = times)), 1)
}
# Point estimate as the mean over imputed datasets; 95% CI from bootstrap resamples of the first imputed dataset
bootstrap_summary <- function(point, boot, names) {
  data.table(quantity = names, estimate = colMeans(point),
             lower = apply(boot, 2, quantile, 0.025), upper = apply(boot, 2, quantile, 0.975))
}
