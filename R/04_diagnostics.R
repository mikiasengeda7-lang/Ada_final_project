# 04_diagnostics.R
# Imputation and model diagnostics

# ---- Missing data, overall and by cancer history ----
missingness <- bind_rows(lapply(c("Overall", "No cancer", "Cancer history"), function(g) {
  rows <- if (g == "Overall") {
    rep(TRUE, nrow(analytic))
  } else {
    analytic$cancer_history == as.integer(g == "Cancer history")
  }
  d <- analytic[rows, ]
  data.frame(Group = g, Variable = model_vars,
             Missing_n = colSums(is.na(d[, model_vars])),
             Missing_pct = 100 * colMeans(is.na(d[, model_vars])))
}))
write_result(missingness, "Missingness_Summary")


# ---- Imputation checks for each cancer group ----
imp_checks       <- list()
predictor_checks <- list()
imp_events       <- list()

for (g in 0:1) {
  obj   <- readRDS(out(paste0("03_mice_", g, ".rds")))
  label <- cancer_labels[g + 1]

  # Trace plots (convergence) and imputed vs observed BMI
  pdf(out(paste0("Trace_Plots_", g, ".pdf")), width = 10, height = 8)
  print(plot(obj))
  dev.off()
  pdf(out(paste0("BMI_Imputation_Distributions_", g, ".pdf")), width = 7, height = 5)
  print(lattice::densityplot(obj, ~bmi))
  dev.off()

  # Method and predictors used for each variable
  pred <- obj$predictorMatrix
  predictor_checks[[g + 1]] <- data.frame(
    Group = label,
    Variable = rownames(pred),
    Method = unname(obj$method[rownames(pred)]),
    Predictors = apply(pred, 1, function(x) paste(colnames(pred)[x != 0], collapse = "; "))
  )
  if (!is.null(obj$loggedEvents)) imp_events[[g + 1]] <- cbind(Group = label, obj$loggedEvents)

  # Observed vs imputed percentages for each categorical variable
  for (v in names(obj$imp)) {
    observed <- obj$data[[v]]
    imputed  <- obj$imp[[v]]
    if (!is.factor(observed) || !nrow(imputed)) next
    for (lev in levels(observed)) {
      obs_pct <- 100 * mean(observed == lev, na.rm = TRUE)
      imp_pct <- mean(vapply(imputed, function(x) 100 * mean(x == lev, na.rm = TRUE), numeric(1)))
      imp_checks[[length(imp_checks) + 1]] <- data.frame(
        Group = label, Variable = v, Level = lev,
        Observed_pct = obs_pct, Imputed_pct = imp_pct, Difference_pp = imp_pct - obs_pct
      )
    }
  }
}

write_result(bind_rows(predictor_checks), "Imputation_Predictors")
write_result(bind_rows(imp_checks), "Categorical_Imputation_Check")
if (length(imp_events)) write_result(bind_rows(imp_events), "Imputation_Logged_Events")


# ---- Checks on the fully adjusted model, per imputation ----
bmi_test    <- list()
vif_results <- list()
calibration <- list()
fit_checks  <- list()
sparse      <- list()
influence   <- list()

for (i in seq_along(designs)) {
  d <- designs[[i]]
  f <- full_fits[[i]]

  # BMI linearity (Box-Tidwell term): supports using BMI categories
  d$variables$bmi_log <- d$variables$bmi * log(d$variables$bmi)
  stopifnot(all(is.finite(d$variables$bmi_log)))
  bt <- fit_model(reformulate(c("cancer_history", setdiff(covs, "bmi_cat"), "bmi", "bmi_log"),
                              "hypertension"), d)
  bmi_test[[i]] <- data.frame(Imputation = i,
                              Term = "BMI × log(BMI)",
                              Log_OR = unname(coef(bt)["bmi_log"]),
                              SE = sqrt(vcov(bt)["bmi_log", "bmi_log"]),
                              P = summary(bt)$coefficients["bmi_log", 4])

  # Multicollinearity
  vv <- car::vif(f)
  vif_results[[i]] <- cbind(Imputation = i, Term = rownames(vv), as.data.frame(vv))

  # In-sample calibration by decile of predicted risk, and weighted Brier score
  p <- as.numeric(f$fitted.values)
  y <- d$variables$hypertension
  w <- weights(d)
  stopifnot(length(p) == length(y))
  bins <- cut(rank(p, ties.method = "first") / length(p), breaks = seq(0, 1, 0.1),
              include.lowest = TRUE, labels = FALSE)
  calibration[[i]] <- data.frame(
    Imputation = i,
    Decile = 1:10,
    Predicted = sapply(1:10, function(k) weighted.mean(p[bins == k], w[bins == k])),
    Observed  = sapply(1:10, function(k) weighted.mean(y[bins == k], w[bins == k]))
  )
  fit_checks[[i]] <- data.frame(Imputation = i,
                                Brier = weighted.mean((y - p)^2, w),
                                Baseline_Brier = weighted.mean((y - weighted.mean(y, w))^2, w))

  # Cell counts by covariate level, cancer history and hypertension
  sparse[[i]] <- bind_rows(lapply(covs, function(v) {
    t <- as.data.frame(table(Level = d$variables[[v]],
                             Cancer = d$variables$cancer_history,
                             Hypertension = y))
    cbind(Imputation = i, Variable = v, t)
  }))

  # Leverage from the working GLM (a rough screen, not a survey influence measure)
  h <- tryCatch(hatvalues(f), error = function(e) NULL)
  if (!is.null(h)) influence[[i]] <- data.frame(Imputation = i, Maximum_leverage = max(h, na.rm = TRUE))
}

write_result(bind_rows(bmi_test), "BMI_Linearity")
write_result(bind_rows(vif_results), "GVIF")
write_result(bind_rows(calibration), "Calibration")
write_result(bind_rows(fit_checks), "Brier_Scores")
write_result(bind_rows(sparse), "Marginal_Cell_Counts")
if (length(influence)) write_result(bind_rows(influence), "Leverage_Screen")
