# Cancer history and hypertension: BRFSS 2023

Code for a cross-sectional, survey-weighted analysis of the association between cancer history (including skin cancer) and hypertension

## Study Objectives

- Estimate survey-weighted hypertension prevalence among
  adults with and without a cancer history.
- Quantify overall and age-specific absolute prevalence
  differences.
- Estimate crude and adjusted prevalence odds ratios (PORs)
  using survey-weighted logistic regression.
- Assess effect modification by age, sex, and race/ethnicity.
- Evaluate the robustness of findings through complete-case
  sensitivity analysis. among U.S. adults, using the 2023 Behavioral Risk Factor Surveillance System (BRFSS).

## Data

Download the 2023 (SAS transport format) from the [CDC BRFSS 2023 page](https://www.cdc.gov/brfss/annual_data/annual_2023.html) and save `LLCP2023.XPT` in a folder named `data_raw/`.

## Running the analysis

The analysis was run in R 4.5.2. Install the packages once:

```r
install.packages(c("haven", "dplyr", "tidyr", "ggplot2", "survey", "mice",
                   "mitools", "mitml", "naniar", "car", "officer",
                   "flextable", "patchwork", "lattice"))
```


Set the working directory to the
repository folder.

To run the complete analysis:

```r
source("run.R")
```

Alternatively, run the following command from a terminal:

```bash
Rscript run.R
```

Multiple imputation may take several hours. Previously
saved imputed datasets can be reused by running:

```r
Sys.setenv(REUSE_IMPUTATION = "1")
source("run.R")
```

Only reuse saved imputations generated using the same
dataset, variable definitions, and imputation settings.

## Scripts

| Script | What it does |
|---|---|
| `run.R` | Settings (number of imputations, skin cancer definition) and runs the scripts below in order |
| `R/01_data.R` | Reads the BRFSS file, recodes variables, applies eligibility criteria and writes the participant flow |
| `R/02_imputation.R` | Summarises missing data and imputes covariates with MICE, separately for participants with and without cancer history |
| `R/03_analysis.R` | Survey designs, four sequential logistic regression models, weighted prevalence, complete-case sensitivity analysis and effect modification by age, sex and race/ethnicity |
| `R/04_diagnostics.R` | Imputation diagnostics, BMI linearity check, GVIF, calibration, Brier score and cell counts |
| `R/05_publication.R` | Tables, figures and a combined Word document |
| `R/06_verify.R` | Compares the results with the original results stored in `reference/` |

## Outputs

Everything is written to `output/`. Tables and figures (PNG, TIFF, PDF) and `BRFSS_2023_Complete_Publication_Results.docx` are in `output/Publication_Outputs/`. Package versions and system settings for each run are saved in `output/sessionInfo.txt`.

## Study Variables

- Exposure: Self-reported history of any cancer,
  including non-melanoma skin cancer.
- Outcome: Self-reported hypertension diagnosed by
  a healthcare professional.

### Adjustment Covariates

- Demographic: Age, sex, and race/ethnicity.
- Socioeconomic: Education and household income.
- Clinical: BMI and diabetes status.
- Behavioral: Smoking status and physical activity.

### Effect Modifiers

- Age: 18–44, 45–54, 55–64, 65–74, and 75 years or older.
- Sex.
- Race/ethnicity.

## Statistical Models

Four sequential survey-weighted logistic regression
models were fitted:

| Model | Adjustment |
|---|---|
| Model 1 | Crude (cancer history only) |
| Model 2 | Age, sex, and race/ethnicity |
| Model 3 | Model 2 + education and income |
| Model 4 | Model 3 + BMI, diabetes, smoking, and physical activity |

Results are reported as prevalence odds ratios (PORs)
with 95% confidence intervals.
## Methods notes

- Eligible: respondents from the 50 states and DC with non-missing hypertension and cancer history (n = 420,174). The complete-case sample is 310,174.
- Survey design: `_PSU`, `_STSTR` and `_LLCPWT`, analysed with the `survey` package.
- Imputation: 3 imputations with 5 iterations each (seeds 12345 and 12346). Estimates are pooled with Rubin's rules. Interaction tests for age and race/ethnicity use the D1 multivariate Wald test; sex has a single interaction term and uses Rubin's rules.
- Insurance and having a personal doctor are used only as auxiliary variables in the imputation model only.(no covariates)
- Fully adjusted odds ratios in the original analysis: 1.177 (multiple imputation) and 1.191 (complete case).

## Reproducibility

- ` Reproduced estimates are compared with the original
- The leverage screen and calibration deciles in `R/04_diagnostics.R` are supplementary checks and may differ slightly from earlier versions of the analysis.
- Three imputations were used. Point estimates agreed closely with the complete-case analysis, but interaction p-values should be interpreted with caution given the small number of imputations.

## Author

- Name: Mikias Engeda
- Program: MPH, Epidemiology and Biostatistics
- Institution: Washington University in St. Louis
- Course: Advanced Data Analysis
- Date: December 2026