# Figure 5 and Tables S11-S15: Life's Essential 8 (LE8), age and reproductive factors as modifiers of the association
# of PMOS with any aging-related disease.
# Input : results/cohort/cohort.rds
# Output: results/effect_modification/*
source("analysis/utils.R")
cohort <- load_cohort()

# ---------------- Part 1: settings ----------------
LE8_INPUTS <- c("moderate_minutes", "vigorous_minutes", "years_since_quit", "secondhand_smoke", "total_cholesterol",
                "hdl_cholesterol", "lipid_medication", "sbp", "dbp", "bp_medication", "hba1c")
BEHAVIORS <- c("le8_diet", "le8_activity", "le8_nicotine", "le8_sleep")
FACTORS   <- c("le8_bmi", "le8_lipids", "le8_glucose", "le8_bp")
BEHAVIOR_COVARIATES <- c("diet_score", "physical_activity", "smoking", "sleep_duration")

# ---------------- Part 2: LE8 scores (Table S11) ----------------
points <- function(x, cuts, scores) scores[findInterval(x, cuts) + 1L]
score_le8 <- function(x, dash_cuts) {
  x <- copy(x)
  non_hdl <- (x$total_cholesterol - x$hdl_cholesterol) * 38.67
  tobacco <- fcase(x$smoking == "never", 100, x$smoking == "current", 0, x$years_since_quit >= 5, 75,
                   x$years_since_quit >= 1, 50, default = 25)
  x[, `:=`(
    le8_diet     = points(dash_score, dash_cuts, c(0, 25, 50, 80, 100)),
    le8_activity = points(moderate_minutes + 2 * vigorous_minutes, c(1, 30, 60, 90, 120, 150), c(0, 20, 40, 60, 80, 90, 100)),
    le8_nicotine = pmax(0, tobacco - 20 * secondhand_smoke),
    le8_sleep    = points(sleep_duration, c(4, 5, 6, 7, 9, 10), c(0, 20, 40, 70, 100, 90, 40)),
    le8_bmi      = points(bmi, c(25, 30, 35, 40), c(100, 70, 30, 15, 0)),
    le8_lipids   = pmax(0, points(non_hdl, c(130, 160, 190, 220), c(100, 60, 40, 20, 0)) - 20 * lipid_medication),
    le8_glucose  = points(hba1c, 5.7, c(100, 60)),
    le8_bp       = pmax(0, pmin(points(sbp, c(120, 130, 140, 160), c(100, 75, 50, 25, 0)),
                                points(dbp, c(80, 90, 100), c(100, 50, 25, 0))) - 20 * bp_medication))]
  x[, le8_total := rowMeans(.SD), .SDcols = c(BEHAVIORS, FACTORS)]
  # Adverse health factors at clinical thresholds
  x[, `:=`(bmi_adverse = as.integer(bmi < 18.5 | bmi >= 25),
           lipids_adverse = as.integer(non_hdl >= 130 | lipid_medication == 1),
           glucose_adverse = as.integer(hba1c >= 5.7),
           bp_adverse = as.integer(sbp >= 120 | dbp >= 80 | bp_medication == 1))]
  x[]
}
# Diet scored by percentiles of the DASH score in the cohort
dash_cuts <- quantile(cohort$dash_score, c(0.25, 0.5, 0.75, 0.95), na.rm = TRUE)

# Medians of the overall LE8 score and the behavior scores among non-PMOS women (observed data)
observed <- score_le8(cohort, dash_cuts)
medians <- sapply(c("le8_total", BEHAVIORS), function(v) median(observed[pmos == 0][[v]], na.rm = TRUE))

# ---------------- Part 3: modifiers ----------------
# Level 1 is favorable; covariates that form part of the modifier are removed from Model 3.
below_median <- function(v) function(q) 1L + as.integer(q[[v]] < medians[[v]])
# Numbers of adverse health factors and unfavorable health behaviors: 0-1, 2, >=3
count_level <- function(x) 1L + findInterval(rowSums(x), c(2, 3))
adverse_factors <- function(q) as.matrix(q[, .(bmi_adverse, lipids_adverse, glucose_adverse, bp_adverse)])
unfavorable_behaviors <- function(q) sapply(BEHAVIORS, function(v) as.integer(q[[v]] < medians[[v]]))
MODIFIERS <- list(
  le8_total    = list(level = below_median("le8_total"), drop = c(BEHAVIOR_COVARIATES, "bmi_category"), diet = TRUE),
  le8_diet     = list(level = below_median("le8_diet"), drop = "diet_score", diet = TRUE),
  le8_activity = list(level = below_median("le8_activity"), drop = "physical_activity"),
  le8_nicotine = list(level = below_median("le8_nicotine"), drop = "smoking"),
  le8_sleep    = list(level = below_median("le8_sleep"), drop = "sleep_duration"),
  bmi          = list(level = function(q) 1L + q$bmi_adverse, drop = "bmi_category"),
  lipids       = list(level = function(q) 1L + q$lipids_adverse),
  glucose      = list(level = function(q) 1L + q$glucose_adverse),
  bp           = list(level = function(q) 1L + q$bp_adverse),
  n_factors    = list(level = function(q) count_level(adverse_factors(q)), drop = "bmi_category"),
  n_behaviors  = list(level = function(q) count_level(unfavorable_behaviors(q)), drop = BEHAVIOR_COVARIATES, diet = TRUE),
  age          = list(level = function(q) 1L + as.integer(q$age >= 55)),
  menopause    = list(level = function(q) 1L + as.integer(q$menopause == "yes")),
  ocp          = list(level = function(q) 1L + as.integer(q$ocp == "yes")),
  hrt          = list(level = function(q) 1L + as.integer(q$hrt == "yes")),
  oophorectomy = list(level = function(q) 1L + as.integer(q$oophorectomy == "yes")),
  parity       = list(level = function(q) 1L + findInterval(q$parity, c(1, 3))))
LE8_MODIFIERS <- names(MODIFIERS)[1:9]
COUNT_MODIFIERS <- c("n_factors", "n_behaviors")
SUBGROUP_MODIFIERS <- c("age", "menopause", "ocp", "hrt", "oophorectomy", "parity")

# Multiple imputation of covariates, LE8 metrics other than diet, and parity; joint group 2 * (level - 1) + PMOS
imputed <- impute(cohort, c(COVARIATES, LE8_INPUTS, "parity"))
analysis_data <- function(modifier, i) {
  q <- score_le8(complete_data(cohort, imputed, i), dash_cuts)
  if (isTRUE(MODIFIERS[[modifier]]$diet)) q <- q[!is.na(dash_score)]
  level <- MODIFIERS[[modifier]]$level(q)
  q[, `:=`(level = level, joint = factor(2L * (level - 1L) + pmos, levels = 0:(2L * max(level) - 1L)))][]
}
modifier_covariates <- function(modifier) setdiff(MODEL3, MODIFIERS[[modifier]]$drop)

# ---------------- Part 4: joint Cox models and interaction (Figure 5a; Tables S12, S13 and S15) ----------------
# Reference: non-PMOS women at the favorable level. Multiplicative interaction: Wald test of the PMOS-by-modifier
# contrasts of the pooled coefficients. Additive interaction: RERI and AP with delta-method 95% CIs.
joint_cox <- function(modifier) {
  fits <- lapply(seq_along(imputed), function(i) {
    q <- analysis_data(modifier, i)
    f <- coxph(model_formula("Surv(time_any, event_any)", modifier_covariates(modifier), "joint"), data = q, ties = "efron")
    k <- grep("^joint", names(coef(f)))
    list(b = coef(f)[k], v = vcov(f)[k, k], counts = q[, .(n = .N, events = sum(event_any)), keyby = joint])
  })
  pooled <- pool_rubin_vector(lapply(fits, `[[`, "b"), lapply(fits, `[[`, "v"))
  b <- pooled$b; v <- pooled$v; n_levels <- (length(b) + 1) / 2
  groups <- cbind(fits[[1]]$counts, rbind(data.table(estimate = 0, se = 0, lower = 0, upper = 0, p = NA_real_),
    rbind_list(lapply(seq_along(b), function(g) pool_rubin(sapply(fits, function(x) x$b[g]), sapply(fits, function(x) x$v[g, g]))))))
  # Coefficient positions: 1 = PMOS at the favorable level; 2j = non-PMOS and 2j + 1 = PMOS at unfavorable level j
  contrast <- t(sapply(seq_len(n_levels - 1), function(j) replace(numeric(length(b)), c(2 * j + 1, 1, 2 * j), c(1, -1, -1))))
  delta <- as.numeric(contrast %*% b)
  p_multiplicative <- pchisq(as.numeric(t(delta) %*% solve(contrast %*% v %*% t(contrast), delta)), n_levels - 1, lower.tail = FALSE)
  additive <- rbind_list(lapply(seq_len(n_levels - 1), function(j) {
    hr10 <- exp(b[1]); hr01 <- exp(b[2 * j]); hr11 <- exp(b[2 * j + 1])
    reri <- hr11 - hr10 - hr01 + 1
    g <- replace(numeric(length(b)), c(1, 2 * j, 2 * j + 1), c(-hr10, -hr01, hr11))
    g_ap <- g / hr11; g_ap[2 * j + 1] <- g_ap[2 * j + 1] - reri / hr11
    se_reri <- sqrt(as.numeric(t(g) %*% v %*% g)); se_ap <- sqrt(as.numeric(t(g_ap) %*% v %*% g_ap))
    data.table(level = j + 1, RERI = reri, RERI_lower = reri - 1.96 * se_reri, RERI_upper = reri + 1.96 * se_reri,
               AP = reri / hr11, AP_lower = reri / hr11 - 1.96 * se_ap, AP_upper = reri / hr11 + 1.96 * se_ap)
  }))
  list(groups = exp_ci(cbind(modifier = modifier, groups)), additive = cbind(modifier = modifier, additive),
       p_multiplicative = p_multiplicative, b = b, v = v)
}
joint <- setNames(lapply(c(LE8_MODIFIERS, COUNT_MODIFIERS, SUBGROUP_MODIFIERS), joint_cox),
                  c(LE8_MODIFIERS, COUNT_MODIFIERS, SUBGROUP_MODIFIERS))

# ---------------- Part 5: standardized 10-year risks and risk differences (Figure 5a-b; Tables S12-S13) ----------------
# Every participant assigned to each joint group in turn; risk difference between women with and without PMOS within
# each modifier level.
group_risks <- function(q, modifier) {
  fits <- competing_cox(q, modifier_covariates(modifier), "joint")
  risk <- sapply(levels(q$joint), function(g) standardized_risk(fits, q, "joint", factor(g, levels(q$joint))))
  c(risk, risk[c(FALSE, TRUE)] - risk[c(TRUE, FALSE)])
}
risk_differences <- function(modifier) {
  point <- t(sapply(seq_along(imputed), function(i) group_risks(analysis_data(modifier, i), modifier)))
  boot <- do.call(rbind, par_map(seq_len(BOOT_RISK), function(b, q, modifier) {
    set.seed(SEED + b); group_risks(q[sample.int(nrow(q), replace = TRUE)], modifier)
  }, q = analysis_data(modifier, 1), modifier = modifier))
  n_levels <- ncol(point) / 3
  cbind(modifier = modifier, bootstrap_summary(point, boot, c(paste0("risk_group", seq_len(2 * n_levels) - 1),
                                                              paste0("risk_difference_level", seq_len(n_levels)))))
}
risks <- rbind_list(lapply(c(LE8_MODIFIERS, COUNT_MODIFIERS), risk_differences))

# ---------------- Part 6: women with PMOS: risk by level and attributable fraction (Figure 5c; Table S14) ----------------
# Standardized to women with PMOS; attributable fraction = (risk under the observed distribution - risk with all women
# with PMOS at the most favorable level) / risk under the observed distribution.
pmos_risks <- function(q, modifier) {
  fits <- competing_cox(q, modifier_covariates(modifier), "joint")
  women <- q[pmos == 1]
  observed_risk <- standardized_risk(fits, women, "joint", women$joint)
  by_level <- sapply(seq_len(max(q$level)), function(l)
    standardized_risk(fits, women, "joint", factor(2L * (l - 1L) + 1L, levels(q$joint))))
  c(by_level, by_level[-1] - by_level[1], observed_risk, (observed_risk - by_level[1]) / observed_risk)
}
attributable <- lapply(c("le8_total", COUNT_MODIFIERS), function(modifier) {
  point <- t(sapply(seq_along(imputed), function(i) pmos_risks(analysis_data(modifier, i), modifier)))
  boot <- do.call(rbind, par_map(seq_len(BOOT_AF), function(b, q, modifier) {
    set.seed(SEED + b); pmos_risks(q[sample.int(nrow(q), replace = TRUE)], modifier)
  }, q = analysis_data(modifier, 1), modifier = modifier))
  n_levels <- (ncol(point) - 1) / 2
  # HRs versus women with PMOS at the most favorable level, from the joint Cox model
  j <- joint[[modifier]]
  hr <- rbind_list(lapply(seq_len(n_levels)[-1], function(l) {
    k <- 2 * l - 1; d <- j$b[k] - j$b[1]; se <- sqrt(j$v[k, k] + j$v[1, 1] - 2 * j$v[k, 1])
    data.table(level = l, HR = exp(d), HR_lower = exp(d - 1.96 * se), HR_upper = exp(d + 1.96 * se), p = 2 * pnorm(-abs(d / se)))
  }))
  list(risk = cbind(modifier = modifier, bootstrap_summary(point, boot, c(paste0("risk_level", seq_len(n_levels)),
         paste0("risk_difference_level", seq_len(n_levels)[-1]), "observed_risk", "attributable_fraction"))),
       hr = cbind(modifier = modifier, hr),
       boot = data.table(modifier = modifier, level = rep(seq_len(n_levels), each = nrow(boot)), estimate = c(boot[, seq_len(n_levels)])))
})
attributable <- list(risk = rbind_list(lapply(attributable, `[[`, "risk")), hr = rbind_list(lapply(attributable, `[[`, "hr")),
                     boot = rbind_list(lapply(attributable, `[[`, "boot")))

saveRDS(list(le8_scoring = list(dash_cuts = dash_cuts, medians = medians),
             joint = lapply(joint, `[`, c("groups", "additive", "p_multiplicative")), risks = risks,
             attributable = attributable), result_path("effect_modification", "results.rds"))
