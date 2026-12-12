# Figure 4 and Tables S6, S8-S10: whole-body aging phenotypes and proteomic organ and cell-type aging clocks.
# Input : results/cohort/cohort.rds, results/cohort/imputed.rds,
#         data/olink_npx.csv (eid and 2920 proteins, NPX after k-nearest-neighbor imputation),
#         data/organ_proteins.csv (protein, organ; Wang et al.), data/cell_type_markers.csv (protein, cell_type, cell_group;
#         Ding et al.)
# Output: results/biological_aging/*
source("analysis/utils.R")
cohort <- load_cohort(); imputed <- load_imputed()

# ---------------- Part 1: settings ----------------
PHENOAGE_BIOMARKERS <- c("albumin", "creatinine", "glucose", "crp", "lymphocyte_pct", "mcv", "rdw", "alp", "wbc")
KDM_BIOMARKERS      <- c("fev", "sbp", "totchol", "hba1c", "albumin", "creat", "lncrp", "alp", "bun")
BIOMARKERS <- c("albumin", "creatinine", "glucose", "crp", "lymphocyte_pct", "mcv", "rdw", "alp", "wbc",
                "fev1", "sbp", "total_cholesterol", "hba1c", "urea")
FI_ITEMS <- sprintf("fi_%02d", 1:49)          # 49 deficits coded 0 to 1 (Williams et al.)
OUTER_FOLDS      <- 5
CALIBRATION_FRAC <- 0.2
MIN_PROTEINS     <- 4
CELL_ALPHA       <- 0.5
CELL_BOOTSTRAPS  <- 100
CELL_INNER_FOLDS <- 10
PYTHON           <- Sys.getenv("PYTHON", "python3")

# ---------------- Part 2: whole-body aging phenotypes ----------------
# PhenoAge, original equation (Levine et al.); units: albumin g/L, creatinine umol/L, glucose mmol/L, CRP mg/L.
phenoage <- function(x) {
  xb <- -19.90667 - 0.03359355 * x$albumin + 0.009506491 * x$creatinine + 0.1953192 * x$glucose +
    0.09536762 * log(x$crp / 10) - 0.01199984 * x$lymphocyte_pct + 0.02676401 * x$mcv + 0.3306156 * x$rdw +
    0.001868778 * x$alp + 0.05542406 * x$wbc + 0.08035356 * x$age
  (log(0.0055305 * 1.51714 / 0.007692696) + xb) / 0.09165 + 141.50225
}
# KDM biological age (BioAge), trained in women aged 30-75 years in NHANES III, with biomarkers in NHANES units
kdm_units <- function(x) data.frame(age = x$age, fev = x$fev1 * 1000, sbp = x$sbp, totchol = x$total_cholesterol * 38.67,
  hba1c = x$hba1c, albumin = x$albumin / 10, creat = x$creatinine * 0.0113, lncrp = log(x$crp / 10),
  alp = x$alp, bun = x$urea * 2.8)
nhanes <- get(utils::data("NHANES3", package = "BioAge", envir = environment()))
kdm_fit <- BioAge::kdm_calc(subset(nhanes, age >= 30 & age <= 75 & gender == 2 & pregnant == 0),
                            biomarkers = KDM_BIOMARKERS)$fit
kdm <- function(x) BioAge::kdm_calc(kdm_units(x), biomarkers = KDM_BIOMARKERS, fit = kdm_fit, s_ba2 = kdm_fit$s_ba2)$data$kdm

# Acceleration: residual from linear regression of biological age on chronological age
whole_body_phenotypes <- function(q) {
  q[, fi49 := rowMeans(as.matrix(.SD)), .SDcols = FI_ITEMS]
  q[, phenoage_acceleration := residuals(lm(phenoage(q) ~ age, data = q))]
  q[, kdm_acceleration := residuals(lm(kdm(q) ~ age, data = q))]
  q[]
}
cohort[, telomere_z := as.numeric(scale(log(telomere_ts_ratio)))]

# Covariates, biomarkers and frailty deficits imputed together
imputed_bio <- impute(cohort, c(COVARIATES, BIOMARKERS, FI_ITEMS))
completed_bio <- lapply(seq_along(imputed_bio), function(i) whole_body_phenotypes(complete_data(cohort, imputed_bio, i)))

# Linear regression, Model 3; beta also in SD units of women without PMOS (Figure 4a; Table S6)
PHENOTYPES <- c("fi49", "phenoage_acceleration", "kdm_acceleration", "telomere_z")
whole_body <- rbind_list(lapply(PHENOTYPES, function(y) {
  est <- t(sapply(completed_bio, function(q) term(lm(model_formula(y, MODEL3), data = q[is.finite(get(y))]))))
  sd_non_pmos <- mean(sapply(completed_bio, function(q) sd(q[pmos == 0][[y]], na.rm = TRUE)))
  cbind(phenotype = y, n = sum(is.finite(completed_bio[[1]][[y]])), sd_non_pmos = sd_non_pmos,
        pool_rubin(est[, 1], est[, 2]))
}))
whole_body[, `:=`(beta_sd = estimate / sd_non_pmos, lower_sd = lower / sd_non_pmos, upper_sd = upper / sd_non_pmos)]

# ---------------- Part 3: proteomic clock groups ----------------
proteins <- fread(file.path(DATA_DIR, "olink_npx.csv"))
proteomic <- cohort[eid %in% proteins$eid]
npx <- as.matrix(proteins[match(proteomic$eid, eid), !"eid"])
organ_map <- fread(file.path(DATA_DIR, "organ_proteins.csv"))
cell_map <- fread(file.path(DATA_DIR, "cell_type_markers.csv"))
clock_groups <- list(
  organs = c(list(Organismal = colnames(npx)), split(organ_map$protein, organ_map$organ)),
  cells  = split(cell_map$protein, cell_map$cell_type))
clock_groups <- lapply(clock_groups, function(g) Filter(function(p) length(p) >= MIN_PROTEINS, lapply(g, intersect, colnames(npx))))

# Outer folds stratified by PMOS status and 5-year age group
set.seed(SEED)
strata <- interaction(proteomic$pmos, cut(proteomic$age, c(-Inf, 45, 50, 55, 60, 65, Inf)))
folds <- integer(nrow(proteomic))
for (s in levels(strata)) folds[strata == s] <- sample(rep_len(seq_len(OUTER_FOLDS), sum(strata == s)))

# ---------------- Part 4: clock training by 5-fold cross-fitting (Table S8) ----------------
# Cell-type clocks: elastic net; inner 10-fold CV (copies of a participant in one inner fold); coefficients averaged
# over 100 bootstrap fits. Proteins standardized with the training mean and SD.
fit_cell_clock <- function(x, age, train, seed) {
  coefficients <- sapply(seq_len(CELL_BOOTSTRAPS), function(b) {
    set.seed(seed + b); ids <- sample(train, replace = TRUE); unique_ids <- unique(ids)
    inner <- sample(rep_len(seq_len(CELL_INNER_FOLDS), length(unique_ids)))[match(ids, unique_ids)]
    cv <- glmnet::cv.glmnet(x[ids, , drop = FALSE], age[ids], alpha = CELL_ALPHA, foldid = inner, standardize = FALSE)
    as.numeric(coef(cv, s = "lambda.min"))
  })
  w <- rowMeans(coefficients)
  as.numeric(w[1] + x %*% w[-1])
}
# Organ clocks: LightGBM with Boruta selection and Optuna tuning (analysis/organ_clock.py). Proteins scaled with the
# training median and range.
fit_organ_clock <- function(x, age, train, seed) {
  folder <- result_path("biological_aging", "organ_clock_tmp"); dir.create(folder, showWarnings = FALSE)
  input <- file.path(folder, "input.csv"); output <- file.path(folder, "predictions.csv")
  fwrite(data.table(age = age, training = as.integer(seq_along(age) %in% train), x), input)
  system2(PYTHON, c("analysis/organ_clock.py", input, output, seed))
  fread(output)$predicted_age
}
cross_fit_clock <- function(kind, features) rbind_list(lapply(seq_len(OUTER_FOLDS), function(k) {
  seed <- SEED + 10000 * k; set.seed(seed)
  development <- which(proteomic$pmos == 0 & folds != k)
  calibration <- sample(development, floor(CALIBRATION_FRAC * length(development)))
  train <- setdiff(development, calibration)
  x <- npx[, features, drop = FALSE]
  center <- if (kind == "cells") colMeans(x[train, , drop = FALSE]) else apply(x[train, , drop = FALSE], 2, median)
  spread <- if (kind == "cells") apply(x[train, , drop = FALSE], 2, sd) else apply(x[train, , drop = FALSE], 2, function(v) diff(range(v)))
  x <- sweep(sweep(x, 2, center), 2, spread, "/")
  predicted <- if (kind == "cells") fit_cell_clock(x, proteomic$age, train, seed) else fit_organ_clock(x, proteomic$age, train, seed)
  # Age-bias calibration in the held-out 20%: linear regression (organs) or LOWESS (cell types)
  expected <- if (kind == "cells") {
    curve <- lowess(proteomic$age[calibration], predicted[calibration])
    approx(curve$x, curve$y, xout = proteomic$age, rule = 2, ties = mean)$y
  } else {
    calibration_fit <- lm(p ~ a, data = data.frame(p = predicted[calibration], a = proteomic$age[calibration]))
    predict(calibration_fit, newdata = data.frame(a = proteomic$age))
  }
  test <- which(folds == k)
  data.table(eid = proteomic$eid[test], pmos = proteomic$pmos[test], age = proteomic$age[test],
             predicted_age = predicted[test], age_gap = predicted[test] - expected[test])
}))
clock_scores <- rbind_list(lapply(names(clock_groups), function(kind) rbind_list(lapply(names(clock_groups[[kind]]), function(g)
  cbind(kind = kind, clock = g, n_proteins = length(clock_groups[[kind]][[g]]), cross_fit_clock(kind, clock_groups[[kind]][[g]]))))))

# Out-of-fold performance in women without PMOS
performance <- clock_scores[pmos == 0, .(n_proteins = n_proteins[1], r = cor(age, predicted_age),
  R2 = 1 - sum((age - predicted_age)^2) / sum((age - mean(age))^2), MAE = mean(abs(age - predicted_age))), by = .(kind, clock)]

# ---------------- Part 5: PMOS and proteomic age gaps (Figure 4c-d; Tables S9-S10) ----------------
# Linear regression, Model 3, pooled across imputed datasets; Benjamini-Hochberg FDR across the 16 organ clocks plus
# the organismal clock and across the 46 cell-type clocks.
in_subset <- match(proteomic$eid, cohort$eid)
imputed_subset <- lapply(imputed, function(x) x[in_subset])
clock_associations <- clock_scores[, {
  q <- merge(proteomic, .SD[, .(eid, age_gap)], by = "eid", sort = FALSE)
  cbind(n = nrow(q), pmos_n = sum(q$pmos), pool_over_imputations(q, lapply(imputed_subset, function(x) x[match(q$eid, proteomic$eid)]),
        function(z) term(lm(model_formula("age_gap", MODEL3), data = z))))
}, by = .(kind, clock)]
clock_associations[, fdr := p.adjust(p, "BH"), by = kind]

# Heterogeneity across the 16 organ clocks and across the 46 cell-type clocks (first imputed dataset); covariance from
# the participants' influence functions of the separate regressions.
q1 <- complete_data(proteomic, imputed_subset, 1)
clock_heterogeneity <- rbind_list(lapply(names(clock_groups), function(type) {
  clocks <- setdiff(names(clock_groups[[type]]), "Organismal")
  fits <- lapply(clocks, function(g) lm(model_formula("age_gap", MODEL3),
    data = merge(q1, clock_scores[kind == type & clock == g, .(eid, age_gap)], by = "eid", sort = FALSE)))
  b <- sapply(fits, function(f) coef(f)[["pmos"]])
  influence <- sapply(fits, function(f) (sandwich::estfun(f) %*% sandwich::bread(f))[, "pmos"] / nobs(f))
  cbind(kind = type, clocks = length(clocks), equality_test(b, crossprod(influence)))
}))

saveRDS(list(whole_body = whole_body, performance = performance, clock_scores = clock_scores[, !c("eid", "age")],
             clock_associations = clock_associations, clock_heterogeneity = clock_heterogeneity),
        result_path("biological_aging", "results.rds"))
