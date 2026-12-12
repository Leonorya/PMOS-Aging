# Analytic cohort, outcomes and multiple imputation of covariates; Table 1, Table S7 and Figure 1a.
# Input : data/participants.csv (one row per woman: PMOS status, baseline and death dates, covariates, diabetes
#         self-report, HbA1c, reproductive factors, availability of proteomic and dietary data),
#         data/hospital_icd10.csv (hospital inpatient diagnoses: eid, ICD-10 code, date)
# Output: results/cohort/*
source("analysis/utils.R")

# ---------------- Part 1: settings ----------------
HBA1C_DIABETES <- 6.5   # %
FACTORS <- c("ethnicity", "education", "smoking", "alcohol", "menopause", "hrt", "ocp", "oophorectomy")

women <- fread(file.path(DATA_DIR, "participants.csv"), colClasses = list(Date = c("baseline_date", "death_date")))
women[, (intersect(FACTORS, names(women))) := lapply(.SD, factor), .SDcols = intersect(FACTORS, names(women))]
icd <- fread(file.path(DATA_DIR, "hospital_icd10.csv"), colClasses = list(Date = "date"))

# ---------------- Part 2: aging-related diseases from hospital records ----------------
# Earliest recorded date of each disease
for (k in seq_len(nrow(DISEASES))) {
  first <- icd[grepl(DISEASES$icd10[k], code, perl = TRUE), .(date = min(date)), by = eid]
  women[, (paste0("date_", DISEASES$disease[k])) := first$date[match(eid, first$eid)]]
}
first_date <- function(cols) do.call(pmin, c(women[, cols, with = FALSE], na.rm = TRUE))
for (g in CATEGORIES) women[, (paste0("date_", g)) := first_date(paste0("date_", DISEASES$disease[DISEASES$category == g]))]
women[, date_any := first_date(paste0("date_", CATEGORIES))]

# ---------------- Part 3: exclusions (Figure 1a) ----------------
# Aging-related disease on or before baseline; diabetes from self-reported physician diagnosis, gestational diabetes
# (self-report or ICD-10 O24.4 on or before baseline) or HbA1c >= 6.5%.
gdm_icd <- icd[grepl("^O244", code), .(date = min(date)), by = eid]
women[, gdm_date := gdm_icd$date[match(eid, gdm_icd$eid)]]
women[, gdm_hospital := !is.na(gdm_date) & gdm_date <= baseline_date]
women[, prevalent_disease := !is.na(date_any) & date_any <= baseline_date]
women[, prevalent_diabetes := diabetes_selfreport == 1 | gestational_diabetes_selfreport == 1 | gdm_hospital |
          (!is.na(hba1c) & hba1c >= HBA1C_DIABETES)]
flow <- data.table(step = c("Women in UK Biobank", "Aging-related disease at baseline", "Analytic cohort",
                            "With plasma proteomic data", "With dietary data"),
                   n = c(nrow(women), women[prevalent_disease | prevalent_diabetes, .N],
                         women[!prevalent_disease & !prevalent_diabetes, .N],
                         women[!prevalent_disease & !prevalent_diabetes & has_proteomics == 1, .N],
                         women[!prevalent_disease & !prevalent_diabetes & has_diet == 1, .N]))
cohort <- women[!prevalent_disease & !prevalent_diabetes]

# ---------------- Part 4: follow-up and outcomes ----------------
# Follow-up from baseline to the outcome, death or 1 November 2023; status 0 censored, 1 outcome, 2 death first.
cohort[, end_date := pmin(death_date, END_OF_FOLLOWUP, na.rm = TRUE)]
for (e in c("any", CATEGORIES, DISEASES$disease)) {
  onset <- cohort[[paste0("date_", e)]]
  event <- !is.na(onset) & onset <= cohort$end_date
  stop_date <- fifelse(event, onset, cohort$end_date)
  died <- !event & !is.na(cohort$death_date) & cohort$death_date <= END_OF_FOLLOWUP
  cohort[, (paste0("time_", e)) := as.numeric(stop_date - baseline_date) / 365.25]
  cohort[, (paste0("event_", e)) := as.integer(event)]
  cohort[, (paste0("status_", e)) := fifelse(event, 1L, fifelse(died, 2L, 0L))]
}
cohort[, bmi_category := cut(bmi, BMI_BREAKS, right = FALSE)]

# ---------------- Part 5: baseline characteristics (Table 1; Table S7) ----------------
# Mean (SD) with t test; n (%) with chi-square test
TABLE1_VARIABLES <- c("age", "ethnicity", "townsend", "education", "diet_score", "physical_activity", "smoking",
                      "alcohol", "sleep_duration", "menarche_age", "bmi", "bmi_category", "hba1c")
baseline_table <- function(d, group) rbind_list(lapply(TABLE1_VARIABLES, function(v) {
  x <- d[[v]]
  if (is.numeric(x)) {
    s <- tapply(x, group, function(z) sprintf("%.1f (%.1f)", mean(z, na.rm = TRUE), sd(z, na.rm = TRUE)))
    data.table(variable = v, level = "", group0 = s[["0"]], group1 = s[["1"]], p = t.test(x ~ group)$p.value)
  } else {
    tab <- table(x, group)
    pct <- sweep(tab, 2, colSums(tab), "/") * 100
    data.table(variable = v, level = rownames(tab), group0 = sprintf("%d (%.1f)", tab[, "0"], pct[, "0"]),
               group1 = sprintf("%d (%.1f)", tab[, "1"], pct[, "1"]), p = chisq.test(tab)$p.value)
  }
}))
table1 <- baseline_table(cohort, cohort$pmos)
table_s8 <- baseline_table(cohort, cohort$has_proteomics)

# ---------------- Part 6: multiple imputation of covariates ----------------
imputed <- impute(cohort, COVARIATES)

saveRDS(cohort, result_path("cohort", "cohort.rds"))
saveRDS(imputed, result_path("cohort", "imputed.rds"))
saveRDS(list(flow = flow, table1 = table1, table_s8 = table_s8), result_path("cohort", "baseline_tables.rds"))
