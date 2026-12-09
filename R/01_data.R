# 01_data.R
# Read BRFSS 2023, recode variables and define the analytic sample

# Short names for the BRFSS variables used
std_map <- c(
  state      = "_STATE",
  strata     = "_STSTR",
  psu        = "_PSU",
  weight     = "_LLCPWT",
  htn_raw    = "_RFHYPE6",   # 1 = no, 2 = yes, 9 = DK/refused/missing
  cancer_raw = "CHCOCNC1",   # other (non-skin) cancer: 1 yes, 2 no, 7/9
  skin_raw   = "CHCSCNC1",   # skin cancer: 1 yes, 2 no, 7/9
  age_raw    = "_AGEG5YR",   # 1-13, 14 = missing
  sex_raw    = "SEXVAR",     # 1 male, 2 female
  race_raw   = "_RACEPRV",   # 1 W, 2 B, 3 AIAN, 4 Asian, 5 NHPI, 6 other, 7 multi, 8 Hisp
  educ_raw   = "_EDUCAG",    # 1 <HS, 2 HS, 3 some college, 4 college grad, 9
  income_raw = "_INCOMG1",   # 1-7, 9 = missing
  bmi_raw    = "_BMI5",      # BMI x 100
  smoke_raw  = "_SMOKER3",   # 1 daily, 2 some days, 3 former, 4 never, 9
  diab_raw   = "DIABETE4",   # 1 yes, 2 pregnancy only, 3 no, 4 prediabetes, 7/9
  insurance_raw = "_HLTHPL1",
  persdoc_raw = "PERSDOC3",
  pa_raw     = "_TOTINDA"    # 1 active, 2 inactive, 9
)
# Read only the needed columns and stop if any are missing from the file
avail <- names(haven::read_xpt(data_file, n_max = 0))
not_found <- setdiff(std_map, avail)
if (length(not_found)) stop("Not in ", data_file, ": ", paste(not_found, collapse = ", "))

raw <- haven::read_xpt(data_file, col_select = all_of(unname(std_map)))
names(raw) <- names(std_map)[match(names(raw), std_map)]
raw <- haven::zap_labels(raw)

brfss <- raw %>%
  mutate(
    hypertension = case_when(htn_raw == 2 ~ 1, htn_raw == 1 ~ 0),

    cancer_history = if (include_skin_cancer) {
      case_when(cancer_raw == 1 | skin_raw == 1 ~ 1,
                cancer_raw == 2 & skin_raw == 2 ~ 0)
    } else {
      case_when(cancer_raw == 1 ~ 1, cancer_raw == 2 ~ 0)
    },

    age_detail = factor(ifelse(age_raw %in% 1:13, age_raw, NA), levels = 1:13),
    age_group = factor(case_when(
      age_raw %in% 1:5   ~ "18-44",
      age_raw %in% 6:7   ~ "45-54",
      age_raw %in% 8:9   ~ "55-64",
      age_raw %in% 10:11 ~ "65-74",
      age_raw %in% 12:13 ~ "75+"),
      levels = c("18-44", "45-54", "55-64", "65-74", "75+")),

    sex = factor(case_when(sex_raw == 1 ~ "Male", sex_raw == 2 ~ "Female"),
                 levels = c("Male", "Female")),

    race = factor(case_when(
      race_raw == 1 ~ "White, NH",
      race_raw == 2 ~ "Black, NH",
      race_raw == 4 ~ "Asian, NH",
      race_raw == 3 ~ "AI/AN, NH",
      race_raw %in% c(5, 6, 7) ~ "Other/Multiracial, NH",
      race_raw == 8 ~ "Hispanic"),
      levels = c("White, NH", "Black, NH", "AI/AN, NH", "Asian, NH",
                 "Other/Multiracial, NH", "Hispanic")),

    education = factor(case_when(
      educ_raw == 1 ~ "Less than high school",
      educ_raw == 2 ~ "High school graduate",
      educ_raw == 3 ~ "Some college",
      educ_raw == 4 ~ "College graduate"),
      levels = c("College graduate", "Some college",
                 "High school graduate", "Less than high school")),

    income = factor(case_when(
      income_raw %in% 1:2 ~ "<$25K",
      income_raw %in% 3:4 ~ "$25K-<50K",
      income_raw == 5     ~ "$50K-<100K",
      income_raw == 6     ~ "$100K-<200K",
      income_raw == 7     ~ ">=$200K"),
      levels = c(">=$200K", "$100K-<200K", "$50K-<100K", "$25K-<50K", "<$25K")),

    bmi = bmi_raw / 100,

    smoking = factor(case_when(
      smoke_raw %in% 1:2 ~ "Current",
      smoke_raw == 3     ~ "Former",
      smoke_raw == 4     ~ "Never"),
      levels = c("Never", "Former", "Current")),

    diabetes = factor(case_when(diab_raw == 1 ~ "Yes",
                                diab_raw %in% 2:4 ~ "No"),
                      levels = c("No", "Yes")),

    insurance = factor(case_when(insurance_raw == 1 ~ "Yes",
                                 insurance_raw == 2 ~ "No"),
                       levels = c("No", "Yes")),

    persdoc = factor(case_when(persdoc_raw %in% c(1, 2) ~ "Yes",
                               persdoc_raw == 3 ~ "No"),
                     levels = c("No", "Yes")),

    physical_activity = factor(case_when(pa_raw == 1 ~ "Active",
                                         pa_raw == 2 ~ "Inactive"),
                               levels = c("Active", "Inactive"))
  )

# Check recodes against the raw codes (printed to the log)
print(with(brfss, table(htn_raw, hypertension, useNA = "always")))
print(with(brfss, table(cancer_raw, skin_raw, cancer_history, useNA = "always")))
print(with(brfss, table(race_raw, race, useNA = "always")))
print(summary(brfss$bmi))

# Eligibility: 50 states + DC, non-missing outcome and exposure
n_raw <- nrow(brfss)
brfss <- brfss %>% filter(state < 60)
flow <- data.frame(
  Step = c("All respondents", "Outside state filter", "Missing hypertension", "Missing cancer history"),
  N = c(n_raw, n_raw - nrow(brfss), sum(is.na(brfss$hypertension)),
        sum(!is.na(brfss$hypertension) & is.na(brfss$cancer_history)))
)
analytic <- brfss %>% filter(!is.na(hypertension), !is.na(cancer_history))
flow <- rbind(flow, data.frame(Step = "Analytic sample", N = nrow(analytic)))
print(flow)
write.csv(flow, out("00_Sample_Flow.csv"), row.names = FALSE)
saveRDS(analytic, clean("brfss2023_analytic.rds"))

# Log weight is used as a predictor in the imputation model
analytic <- analytic %>% mutate(log_weight = log(weight))

stopifnot(!anyNA(analytic$weight), !anyNA(analytic$strata),
          !anyNA(analytic$psu), all(is.finite(analytic$weight)),
          all(analytic$weight > 0))
