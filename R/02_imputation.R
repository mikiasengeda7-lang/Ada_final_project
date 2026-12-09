# 02_imputation.R
# Describe missing data and impute covariates separately within each cancer group

# Analysis variables plus two auxiliary variables (insurance, persdoc) used only to help imputation
model_vars <- c("hypertension", "cancer_history", "age_detail", "sex", "race",
                "education", "income", "bmi", "smoking", "diabetes",
                "physical_activity", "insurance", "persdoc")

missing_data <- analytic %>%
  select(all_of(model_vars)) %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "value",
               values_transform = as.character) %>%
  group_by(Variable) %>%
  summarise(Missing_n = sum(is.na(value)),
            Missing_pct = round(100 * mean(is.na(value)), 1)) %>%
  arrange(desc(Missing_pct))
print(missing_data)
write.csv(missing_data, out("01_Missing_Data.csv"), row.names = FALSE)

# Percentage of records missing at least one analysis variable (matches the complete-case exclusion)
analysis_vars <- setdiff(model_vars, c("insurance", "persdoc"))
pct_any_missing <- round(100 * mean(!complete.cases(analytic[, analysis_vars])), 1)
message("Records with at least one missing analysis variable: ", pct_any_missing, "%")

ggsave(out("01_Missingness.png"),
       naniar::gg_miss_var(analytic[, model_vars], show_pct = TRUE) +
         labs(title = "Missing data by variable"),
       width = 8, height = 5, dpi = 300)

# Which characteristics are associated with missingness (unweighted logistic models)
miss_model <- function(var) {
  d <- analytic %>% mutate(miss = as.integer(is.na(.data[[var]])))
  if (sum(d$miss) == 0) return(NULL)
  fit <- glm(miss ~ cancer_history + hypertension + age_group + sex + race,
             data = d, family = binomial())
  res <- exp(cbind(coef(fit), confint.default(fit)))
  colnames(res) <- c("OR", "Lower", "Upper")
  data.frame(Missing_variable = var, Term = rownames(res), res, row.names = NULL)
}
missingness_models <- bind_rows(lapply(c("income", "bmi", "smoking", "education",
                                         "diabetes", "physical_activity"), miss_model))
write.csv(missingness_models, out("02_Missingness_Models.csv"), row.names = FALSE)

design_vars <- c("strata", "psu", "weight")
imp_file    <- clean(sprintf("brfss2023_imputed_region_m%d_it%d.rds", n_imp, n_iter))

if (reuse_imputation && all(file.exists(c(imp_file, out("03_mice_0.rds"), out("03_mice_1.rds"))))) {

  message("Loading saved imputed datasets: ", imp_file)
  imp_list <- readRDS(imp_file)
  # Caches made before the single-year cleanup used template column names
  old_names <- c(strata_y = "strata", psu_y = "psu", adj_weight = "weight")
  imp_list <- lapply(imp_list, function(d) {
    hit <- intersect(names(old_names), names(d))
    names(d)[match(hit, names(d))] <- old_names[hit]
    d
  })

} else {

  imputed_by_cancer <- list()
  for (g in c(0, 1)) {
    message("Imputing cancer group ", g)
    dat       <- analytic %>% filter(cancer_history == g)
    keep_back <- dat[, design_vars]
    # Census region from state FIPS code, used as an imputation predictor
    to_imp    <- dat %>%
      mutate(region = factor(case_when(
        state %in% c(9, 23, 25, 33, 44, 50, 34, 36, 42) ~ "Northeast",
        state %in% c(17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46) ~ "Midwest",
        state %in% c(10, 11, 12, 13, 24, 37, 45, 51, 54, 1, 21, 28, 47, 5, 22, 40, 48) ~ "South",
        state %in% c(4, 8, 16, 30, 32, 35, 49, 56, 2, 6, 15, 41, 53) ~ "West"
      ), levels = c("Northeast", "Midwest", "South", "West"))) %>%
      select(all_of(model_vars), log_weight, region)
    stopifnot(!anyNA(to_imp$region))

    # Outcome, exposure, log weight and region are predictors only, never imputed
    meth <- mice::make.method(to_imp)
    pred <- mice::make.predictorMatrix(to_imp)
    fixed <- c("cancer_history", "hypertension", "log_weight", "region")
    meth[fixed] <- ""
    pred[fixed, ] <- 0
    pred[, "cancer_history"] <- 0  # constant within each cancer group

    imp <- mice::mice(to_imp, m = n_imp, maxit = n_iter, method = meth,
                      predictorMatrix = pred, seed = 12345 + g, printFlag = FALSE)
    print(imp$loggedEvents)
    saveRDS(imp, out(paste0("03_mice_", g, ".rds")))

    imputed_by_cancer[[as.character(g)]] <- lapply(seq_len(n_imp), function(i)
      bind_cols(mice::complete(imp, i), keep_back))
  }

  # Stack the two cancer groups back together for each imputation
  imp_list <- lapply(seq_len(n_imp), function(i) {
    bind_rows(lapply(imputed_by_cancer, `[[`, i)) %>%
      mutate(age_group = factor(case_when(
        as.integer(age_detail) <= 5 ~ "18-44",
        as.integer(age_detail) <= 7 ~ "45-54",
        as.integer(age_detail) <= 9 ~ "55-64",
        as.integer(age_detail) <= 11 ~ "65-74",
        TRUE ~ "75+"), levels = c("18-44", "45-54", "55-64", "65-74", "75+")))
  })
  saveRDS(imp_list, imp_file)
}

# Every imputed dataset should have no missing values left
stopifnot(all(vapply(imp_list, function(d) all(complete.cases(d[, model_vars])), logical(1))))
