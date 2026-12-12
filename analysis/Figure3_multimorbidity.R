# Figure 3 and Tables S4-S5: multistate model of disease progression, years lived from age 50 to 80, and first
# disease categories.
# Input : results/cohort/cohort.rds, results/cohort/imputed.rds, analysis/state_occupation.cpp
# Output: results/multimorbidity/*
source("analysis/utils.R")
Rcpp::sourceCpp("analysis/state_occupation.cpp")
cohort <- load_cohort(); imputed <- load_imputed()

# ---------------- Part 1: settings ----------------
TRANSITIONS <- c("Disease-free to first disease", "Disease-free to death", "First disease to multimorbidity",
                 "First disease to death", "Multimorbidity to death")
AGE_START <- 50; AGE_END <- 80
AGE_BANDS <- c(-Inf, seq(45, 80, 5), Inf)   # age at first disease, indirect standardization

# ---------------- Part 2: multistate data ----------------
# First disease: earliest category; multimorbidity: diagnosis in a second category. Same-day entries into successive
# states are separated by 0.5 days.
category_dates <- as.matrix(cohort[, lapply(.SD, function(x) as.numeric(x - cohort$baseline_date) / 365.25),
                                   .SDcols = paste0("date_", CATEGORIES)])
followup_end <- as.numeric(cohort$end_date - cohort$baseline_date) / 365.25
category_dates[is.na(category_dates) | category_dates > followup_end] <- Inf
ordered_dates <- t(apply(category_dates, 1, sort))
died <- !is.na(cohort$death_date) & cohort$death_date <= END_OF_FOLLOWUP
td <- ifelse(died, as.numeric(cohort$death_date - cohort$baseline_date) / 365.25, Inf)
t2 <- ifelse(is.finite(ordered_dates[, 2]) & ordered_dates[, 2] >= td, td - TIE_OFFSET, ordered_dates[, 2])
t1 <- ifelse(is.finite(ordered_dates[, 1]) & ordered_dates[, 1] >= pmin(t2, td), pmin(t2, td) - TIE_OFFSET, ordered_dates[, 1])

transition_rows <- function(rows, trans, start, stop, event)
  data.table(id = cohort$eid[rows], trans = trans, Tstart = start[rows], Tstop = stop[rows], status = as.integer(event[rows]))
all_rows <- seq_len(nrow(cohort)); first_rows <- which(is.finite(t1)); second_rows <- which(is.finite(t2))
stop0 <- pmin(t1, td, followup_end); stop1 <- pmin(t2, td, followup_end); stop2 <- pmin(td, followup_end)
multistate <- rbindlist(list(
  transition_rows(all_rows, 1L, rep(0, nrow(cohort)), stop0, is.finite(t1)),
  transition_rows(all_rows, 2L, rep(0, nrow(cohort)), stop0, !is.finite(t1) & died),
  transition_rows(first_rows, 3L, t1, stop1, is.finite(t2)),
  transition_rows(first_rows, 4L, t1, stop1, !is.finite(t2) & died),
  transition_rows(second_rows, 5L, t2, stop2, died)))
cohort[, id := eid]

# ---------------- Part 3: transition-specific Cox models (Figure 3b; Table S4) ----------------
# Time since baseline with delayed entry into each state (attained age for Figure 3d); Model 3.
transition_cox <- function(q, ms, k, covariates = MODEL3, attained_age = FALSE) {
  x <- merge(ms[trans == k], q[, unique(c("id", "pmos", "age", covariates)), with = FALSE], by = "id")
  if (attained_age) x[, `:=`(Tstart = age + Tstart, Tstop = age + Tstop)]
  coxph(model_formula("Surv(Tstart, Tstop, status)", covariates), data = x, ties = "breslow", model = TRUE)
}
transitions <- rbind_list(lapply(1:5, function(k) {
  x <- merge(multistate[trans == k], cohort[, .(id, pmos)], by = "id")
  cbind(transition = TRANSITIONS[k], at_risk = nrow(x), pmos_at_risk = sum(x$pmos), events = sum(x$status),
        pmos_events = sum(x$status * x$pmos),
        pool_over_imputations(cohort, imputed, function(q) term(transition_cox(q, multistate, k))))
})) |> exp_ci()

# ---------------- Part 4: standardized state occupation probabilities (Figure 3c) ----------------
# Occupation probabilities from the five transition models, standardized to women with PMOS with PMOS present and set
# to absent. Attained-age scale (Figure 3d): Model 3 covariates other than age.
standardized_occupation <- function(q, ms, times, attained_age = FALSE) {
  covariates <- if (attained_age) setdiff(MODEL3, "age") else MODEL3
  fits <- lapply(1:5, function(k) transition_cox(q, ms, k, covariates, attained_age))
  hh <- sapply(fits, hazard_increments, times = times)
  rbind_list(lapply(1:0, function(a) {
    population <- copy(q[pmos == 1])[, pmos := a]
    p <- state_occupation(sapply(fits, relative_risk, newdata = population), hh)
    data.table(pmos = a, time = times, setNames(as.data.table(p), STATES))
  }))
}
# Point estimate over the imputed datasets; bootstrap resamples of participants in the first imputed dataset, with all
# multistate rows of a participant kept together.
occupation_bootstrap <- function(times, attained_age) {
  point <- rbind_list(lapply(seq_along(imputed), function(i)
    standardized_occupation(complete_data(cohort, imputed, i), multistate, times, attained_age)[, imputation := i]))
  boot <- rbind_list(par_map(seq_len(BOOT_CURVES), function(b, q, ms) {
    set.seed(SEED + b); ix <- sample.int(nrow(q), replace = TRUE)
    copies <- data.table(id = q$id[ix], new_id = seq_along(ix))
    ms_b <- merge(copies, ms, by = "id", allow.cartesian = TRUE)[, id := new_id]
    standardized_occupation(q[ix][, id := seq_along(ix)], ms_b, times, attained_age)[, replicate := b]
  }, q = complete_data(cohort, imputed, 1), ms = multistate,
  setup = function() Rcpp::sourceCpp("analysis/state_occupation.cpp", env = globalenv())))
  list(point = point, boot = boot)
}
summarise_curves <- function(x, states) rbind_list(lapply(states, function(s) {
  est <- x$point[, .(estimate = mean(get(s))), by = .(pmos, time)]
  ci <- x$boot[, .(lower = quantile(get(s), 0.025), upper = quantile(get(s), 0.975)), by = .(pmos, time)]
  wide <- dcast(x$boot, replicate + time ~ pmos, value.var = s)
  difference <- merge(dcast(est, time ~ pmos, value.var = "estimate")[, .(time, estimate = `1` - `0`)],
                      wide[, .(lower = quantile(`1` - `0`, 0.025), upper = quantile(`1` - `0`, 0.975)), by = time], by = "time")
  rbind(merge(est, ci, by = c("pmos", "time")), difference[, pmos := NA], fill = TRUE)[, state := s]
}))
occupation <- summarise_curves(occupation_bootstrap(seq(0, HORIZON, by = 1 / 12), FALSE), STATES)

# ---------------- Part 5: expected years lived from age 50 to 80 (Figure 3d) ----------------
# Women with PMOS free of disease at age 50; years in each state as the integral of the occupation probabilities.
ages <- seq(AGE_START, AGE_END, by = 1 / 12)
healthspan_curves <- occupation_bootstrap(ages, TRUE)
for (x in healthspan_curves) x[, `:=`(With_disease = First_disease + Multimorbidity, Alive = 1 - Death)]
years_in_state <- function(z) z[, lapply(.SD, function(p) sum(diff(time) * (head(p, -1) + tail(p, -1)) / 2)),
                                by = pmos, .SDcols = c("Disease_free", "With_disease", "Multimorbidity", "Alive")]
years_point <- melt(healthspan_curves$point[, years_in_state(.SD), by = imputation], id.vars = c("imputation", "pmos"))
years_boot <- melt(healthspan_curves$boot[, years_in_state(.SD), by = replicate], id.vars = c("replicate", "pmos"))
years_lived <- merge(
  dcast(years_point, imputation + variable ~ pmos)[, .(pmos = mean(`1`), pmos_absent = mean(`0`), difference = mean(`1` - `0`)), by = variable],
  dcast(years_boot, replicate + variable ~ pmos)[, .(difference_lower = quantile(`1` - `0`, 0.025),
                                                      difference_upper = quantile(`1` - `0`, 0.975)), by = variable], by = "variable")
healthspan <- summarise_curves(healthspan_curves, c("Disease_free", "With_disease", "Multimorbidity"))

# ---------------- Part 6: first disease category, observed and expected for age (Table S5) ----------------
# Indirect age standardization: category distribution of non-PMOS women within 5-year bands of age at first disease,
# applied to the women with PMOS; exact Poisson 95% CI.
first_cases <- which(is.finite(ordered_dates[, 1]))
first_category <- sapply(first_cases, function(i) {
  k <- CATEGORIES[category_dates[i, ] == ordered_dates[i, 1]]
  if (length(k) > 1) "Multiple categories on the same day" else k
})
cases <- data.table(pmos = cohort$pmos[first_cases], first = first_category,
                    age_band = cut(cohort$age[first_cases] + ordered_dates[first_cases, 1], AGE_BANDS, right = FALSE))
reference <- cases[pmos == 0, .N, by = .(age_band, first)][, share := N / sum(N), by = age_band]
expected <- merge(cases[pmos == 1, .(n = .N), by = age_band], reference, by = "age_band",
                  allow.cartesian = TRUE)[, .(expected = sum(n * share)), by = first]
first_disease <- merge(cases[, .N, by = .(first, pmos)] |> dcast(first ~ pmos, value.var = "N", fill = 0), expected, by = "first")
setnames(first_disease, c("0", "1"), c("non_pmos", "observed"))
first_disease[, `:=`(ratio = observed / expected,
                     lower = qchisq(0.025, 2 * observed) / 2 / expected,
                     upper = qchisq(0.975, 2 * observed + 2) / 2 / expected,
                     p = mapply(function(o, e) poisson.test(o, e)$p.value, observed, expected))]

saveRDS(list(transitions = transitions, occupation = occupation, healthspan = healthspan, years_lived = years_lived,
             first_disease = first_disease), result_path("multimorbidity", "results.rds"))
