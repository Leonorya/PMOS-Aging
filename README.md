# Polyendocrine metabolic ovarian syndrome and aging in UK Biobank women

Analysis and plotting code for the study of polyendocrine metabolic ovarian syndrome (PMOS), incident aging-related
diseases, multimorbidity progression, biological aging and Life's Essential 8 in women in UK Biobank.

## Requirements

Analyses were performed in R 4.3.1. Packages used by the scripts:

- Survival and multiple imputation: survival 3.7-0, mice 3.19.0
- Biological age and proteomic clocks: BioAge 0.1.0, glmnet 4.1-8, sandwich 3.1-1
- Data handling and compiled code: data.table 1.15.4, Rcpp 1.0.11
- Plotting: ggplot2 4.0.1, patchwork 1.3.2, ggrepel 0.9.5

Organ clocks were trained in Python 3.12.2 with LightGBM 4.7.0, BorutaPy (`boruta`) 0.4.3, Optuna 4.9.0, scikit-learn
1.7.2, NumPy 2.5.3 and pandas 2.3.3 (`analysis/organ_clock.py`, called from R; set the `PYTHON` environment variable to
the Python executable).

Standardized state occupation probabilities are computed by a small C++ function (`analysis/state_occupation.cpp`),
compiled with Rcpp; a C++ compiler is required (Rtools on Windows).

Analyses were performed on Windows 11 (64-bit). Proteomic clocks were trained on Rocky Linux 8.10. No non-standard
hardware is required; the scripts run on CPU and use up to 10 cores by default.

## Installation

1. Download the repository:

   ```
   git clone https://github.com/Leonorya/PMOS-Aging.git
   ```

2. Install the R packages in R (on Windows, install Rtools first):

   ```r
   install.packages(c("survival", "mice", "glmnet", "sandwich", "data.table", "Rcpp", "ggplot2", "patchwork",
                      "ggrepel", "remotes"))
   remotes::install_github("dayoonkwon/BioAge@380cd3e")
   ```

3. Install the Python packages:

   ```
   pip install lightgbm==4.7.0 boruta==0.4.3 optuna==4.9.0 scikit-learn==1.7.2 numpy==2.5.3 pandas==2.3.3
   ```

Installation takes approximately 30 minutes on a standard desktop computer.

## Data

UK Biobank data are available to approved researchers through the UK Biobank Access Management System
(https://www.ukbiobank.ac.uk); this study used application 101169. The scripts expect the following files under `data/`:

- `participants.csv`: one row per woman, with PMOS status, baseline and death dates, covariates, self-reported diabetes
  and gestational diabetes, HbA1c, reproductive factors, LE8 components, blood biomarkers, the 49 frailty deficits,
  telomere length and indicators of proteomic and dietary data
- `hospital_icd10.csv`: hospital inpatient diagnoses (participant, ICD-10 code, date)
- `olink_npx.csv`: Olink Explore 3072 NPX values of the 2920 proteins after quality control and k-nearest-neighbor
  imputation
- `organ_proteins.csv` and `cell_type_markers.csv`: organ-enriched proteins (Wang et al.) and cell-type marker genes
  mapped to Olink proteins (Ding et al.)

## Running the code

Run the scripts from the repository root in the following order; results are written to `results/` and figures to
`figures/`.

1. `analysis/00_cohort.R`
2. `analysis/Figure2_disease_associations.R`
3. `analysis/Figure3_multimorbidity.R`
4. `analysis/Figure4_biological_aging.R`
5. `analysis/Figure5_LE8_effect_modification.R`
6. `plotting/Figure2.R` to `plotting/Figure5.R`

Shared settings (number of imputations, bootstrap resamples, follow-up end, random seed and model covariates) are set at
the top of `analysis/utils.R`. Parallel steps use at most `N_CORES` workers.

## Repository structure

```
analysis/
  utils.R                               Shared settings and helper functions: disease definitions (Table S1), models
                                        1-3, multiple imputation and Rubin's rules, Cox models, Wald tests,
                                        standardized cumulative incidence
  00_cohort.R                           Aging-related diseases from hospital records; exclusions (Figure 1a);
                                        follow-up; baseline characteristics (Table 1; Table S7); imputation of
                                        covariates
  Figure2_disease_associations.R        Cox models for any aging-related disease, disease categories and individual
                                        diseases (Table S2); proportional hazards; heterogeneity across categories;
                                        standardized 10-year cumulative incidence (Figure 2b); sensitivity analyses
                                        (Table S3)
  Figure3_multimorbidity.R              Multistate model and transition-specific Cox models (Table S4); standardized
                                        state occupation probabilities (Figure 3c); expected years lived from age 50
                                        to 80 (Figure 3d); first disease category with indirect age standardization
                                        (Table S5)
  state_occupation.cpp                  State occupation probabilities of the four-state model
  Figure4_biological_aging.R            FI49, PhenoAge, KDM biological age and telomere length (Figure 4a; Table S6);
                                        training of organ and cell-type proteomic clocks by cross-fitting (Table S8);
                                        associations with proteomic age gaps and heterogeneity across clocks
                                        (Figures 4c-d; Tables S9-S10)
  organ_clock.py                        Boruta selection, Optuna tuning and LightGBM training of an organ clock
  Figure5_LE8_effect_modification.R     LE8 scoring (Table S11); joint Cox models, multiplicative and additive
                                        interaction (Table S12); standardized 10-year risks and risk differences
                                        (Figure 5a-b; Tables S12-S13); risks and attributable fractions in women with
                                        PMOS (Figure 5c; Table S14); age and reproductive factors (Table S15)
plotting/
  plot_utils.R                          Palette, theme and shared panels (forest plots, standardized curves)
  Figure2.R ... Figure5.R               Figures 2-5
```

Figure 1, Figure 3a, Figure 4b and the anatomical drawing of Figure 4c are schematics drawn manually. The plotting
scripts draw the content of each panel; the final panel arrangement and styling were edited manually.
