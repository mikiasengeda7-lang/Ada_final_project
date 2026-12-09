# 03_analysis.R
# Survey designs, sequential models, prevalence and effect modification

age_levels <- c("18-44", "45-54", "55-64", "65-74", "75+")

# BMI categories, with normal weight as the reference
prepare <- function(d) {
  d$bmi_cat <- cut(d$bmi, c(-Inf, 18.5, 25, 30, Inf), right = FALSE,
                   labels = c("Underweight", "Normal", "Overweight", "Obese"))
  d$bmi_cat <- relevel(d$bmi_cat, "Normal")
  d
}

make_design <- function(d) {
  svydesign(ids = ~psu, strata = ~strata, weights = ~weight,
            nest = TRUE, data = prepare(d))
}

original <- make_design(analytic)          # observed data, used for complete-case analyses
designs  <- lapply(imp_list, make_design)  # one design per imputed dataset

covs <- c("age_detail", "sex", "race", "education", "income", "bmi_cat",
          "smoking", "diabetes", "physical_activity")
vars <- c("hypertension", "cancer_history", covs)

stopifnot(all(vapply(designs, function(d) all(complete.cases(d$variables[, vars])),
                     logical(1))))

original$variables$complete_case <- complete.cases(original$variables[, vars])
cc <- subset(original, complete_case)

write_result <- function(x, name) {
  write.csv(x, out(paste0(name, ".csv")), row.names = FALSE)
}

fit_model <- function(f, d) {
  fit <- svyglm(f, design = d, family = quasibinomial())
  stopifnot(isTRUE(fit$converged), all(is.finite(coef(fit))), all(is.finite(vcov(fit))))
  fit
}

# Rubin's rules for one parameter (estimates q, variances u)
pool_rubin <- function(q, u, df = Inf, exponentiate = FALSE) {
  p   <- MIcombine(as.list(q), as.list(u), df.complete = df)
  b   <- as.numeric(coef(p))
  se  <- sqrt(as.numeric(vcov(p)))
  nu  <- as.numeric(p$df)
  lim <- b + c(-1, 1) * qt(0.975, nu) * se
  pval <- 2 * pt(-abs(b / se), nu)
  if (exponentiate) {
    b   <- exp(b)
    lim <- exp(lim)
  }
  data.frame(Estimate = b, Lower = lim[1], Upper = lim[2], P = pval, DF = nu,
             row.names = NULL)
}

# OR, CI and P from a single model (log-OR b, variance u)
wald_or <- function(b, u, df) {
  se  <- sqrt(u)
  lim <- b + c(-1, 1) * qt(0.975, df) * se
  data.frame(Estimate = exp(b), Lower = exp(lim[1]), Upper = exp(lim[2]),
             P = 2 * pt(-abs(b / se), df), DF = df)
}

model_diagnostics <- function(fit) {
  data.frame(N = nobs(fit),
             Converged = fit$converged,
             Parameters = length(coef(fit)),
             Max_Coefficient = max(abs(coef(fit))),
             Max_SE = max(sqrt(diag(vcov(fit)))))
}


# ---- Sequential logistic models (Table 4) ----
# 1 crude; 2 + age, sex, race; 3 + education, income; 4 + BMI, smoking, diabetes, activity
model_names <- c("Crude", "Demographic", "Socioeconomic", "Fully adjusted")
n_covs      <- c(0, 3, 5, length(covs))
formulas    <- lapply(n_covs, function(k)
  reformulate(c("cancer_history", head(covs, k)), "hypertension"))

model_results <- list()
model_by_imp  <- list()
diagnostics   <- list()

for (j in seq_along(formulas)) {
  fits <- lapply(designs, function(d) fit_model(formulas[[j]], d))
  q  <- vapply(fits, function(f) unname(coef(f)["cancer_history"]), numeric(1))
  u  <- vapply(fits, function(f) vcov(f)["cancer_history", "cancer_history"], numeric(1))
  df <- min(vapply(fits, function(f) f$df.residual, numeric(1)))

  model_results[[j]] <- cbind(Model = model_names[j], N = nobs(fits[[1]]),
                              pool_rubin(q, u, df, exponentiate = TRUE))
  model_by_imp[[j]] <- bind_rows(lapply(seq_along(fits), function(i)
    cbind(Model = model_names[j], Imputation = i,
          wald_or(q[i], u[i], fits[[i]]$df.residual))))
  diagnostics[[j]] <- bind_rows(lapply(seq_along(fits), function(i)
    cbind(Model = model_names[j], Imputation = i, model_diagnostics(fits[[i]]))))

  if (j == 4) full_fits <- fits
}

models <- bind_rows(model_results)
write_result(models, "Sequential_Models")
write_result(bind_rows(model_by_imp), "Models_By_Imputation")
write_result(bind_rows(diagnostics), "Model_Diagnostics")


# ---- Complete-case sensitivity analysis ----
cc_fit <- fit_model(formulas[[4]], cc)
cc_result <- wald_or(coef(cc_fit)["cancer_history"],
                     vcov(cc_fit)["cancer_history", "cancer_history"],
                     cc_fit$df.residual)

overall_sensitivity <- bind_rows(
  cbind(Analysis = "Multiple imputation", N = models$N[4], models[4, -c(1, 2)]),
  cbind(Analysis = "Complete case", N = nobs(cc_fit), cc_result)
)
write_result(overall_sensitivity, "MI_CC_Comparison")

# Do complete cases differ from excluded records on exposure or outcome?
selection <- as.data.frame(svyby(~cancer_history + hypertension, ~complete_case,
                                 original, svymean, vartype = c("se", "ci")))
write_result(selection, "CC_Selection_Weighted")


# ---- Weighted prevalence and prevalence differences (Tables 2 and 3) ----
prev_one <- function(d, age = NULL) {
  if (!is.null(age)) d <- subset(d, age_group == age)
  overall   <- svymean(~hypertension, d)
  by_cancer <- svyby(~hypertension, ~cancer_history, d, svymean, covmat = TRUE)
  stopifnot(identical(as.numeric(by_cancer$cancer_history), c(0, 1)))

  q <- as.numeric(coef(by_cancer))
  V <- vcov(by_cancer)
  L <- c(-1, 1)  # cancer minus no cancer
  list(q = c(as.numeric(coef(overall)), q, sum(L * q)),
       u = c(as.numeric(vcov(overall)), diag(V), as.numeric(t(L) %*% V %*% L)))
}

measures <- c("Overall", "No cancer", "Cancer history", "Difference")

prevalence <- bind_rows(lapply(c("Overall", age_levels), function(g) {
  z <- lapply(designs, prev_one, age = if (g == "Overall") NULL else g)
  bind_rows(lapply(seq_along(measures), function(j) {
    p <- pool_rubin(vapply(z, function(x) x$q[j], numeric(1)),
                    vapply(z, function(x) x$u[j], numeric(1)))
    p[c("Estimate", "Lower", "Upper")] <- 100 * p[c("Estimate", "Lower", "Upper")]
    cbind(Age = g, Measure = measures[j], p)
  }))
}))
write_result(prevalence, "Prevalence")


# ---- Effect modification by age, sex and race (Table 5) ----
modifiers <- c("age_group", "sex", "race")

# Fully interacted model: every covariate effect is allowed to differ by the modifier.
# For age, the 13-level age_detail term keeps fine age adjustment inside each age group.
interaction_formula <- function(mod) {
  if (mod == "age_group") {
    rhs <- paste(c("cancer_history", setdiff(covs, "age_detail")), collapse = " + ")
    as.formula(paste("hypertension ~ 0 + age_detail + age_group:(", rhs, ")"))
  } else {
    rhs <- paste(c("cancer_history", setdiff(covs, mod)), collapse = " + ")
    as.formula(paste("hypertension ~", mod, "* (", rhs, ")"))
  }
}

# Cancer log-OR in each level of the modifier (L) and differences from the first level (C)
contrasts_for <- function(fit, d, mod) {
  groups <- levels(d$variables[[mod]])
  b <- coef(fit)
  V <- vcov(fit)
  tt <- delete.response(terms(fit))

  L <- do.call(rbind, lapply(groups, function(g) {
    z <- d$variables[which(d$variables[[mod]] == g)[1], , drop = FALSE]
    z$cancer_history <- 0
    x0 <- model.matrix(tt, z, contrasts.arg = fit$contrasts, xlev = fit$xlevels)
    z$cancer_history <- 1
    x1 <- model.matrix(tt, z, contrasts.arg = fit$contrasts, xlev = fit$xlevels)
    (x1 - x0)[, names(b), drop = FALSE]
  }))
  rownames(L) <- groups
  C <- sweep(L[-1, , drop = FALSE], 2, L[1, ], "-")

  list(q = drop(L %*% b), u = L %*% V %*% t(L),
       joint_q = drop(C %*% b), joint_u = C %*% V %*% t(C),
       df = fit$df.residual)
}

# Joint Wald test of the interaction terms, pooled across imputations (D1)
pool_d1 <- function(z) {
  Q <- do.call(cbind, lapply(z, `[[`, "joint_q"))
  U <- simplify2array(lapply(z, `[[`, "joint_u"))
  rownames(Q) <- paste0("b", seq_len(nrow(Q)))
  dimnames(U) <- list(rownames(Q), rownames(Q), NULL)
  mitml::testConstraints(qhat = Q, uhat = U, constraints = rownames(Q), method = "D1")
}

subgroups    <- list()
interactions <- list()
checks       <- list()
em_diag      <- list()
inputs       <- list()

for (mod in modifiers) {
  f          <- interaction_formula(mod)
  fits       <- lapply(designs, function(d) fit_model(f, d))
  cc_fit_mod <- fit_model(f, cc)
  z   <- Map(function(fit, d) contrasts_for(fit, d, mod), fits, designs)
  ccz <- contrasts_for(cc_fit_mod, cc, mod)
  inputs[[mod]] <- z
  groups <- levels(designs[[1]]$variables[[mod]])

  # Subgroup ORs: pooled MI estimate and complete-case estimate
  subgroups[[mod]] <- bind_rows(lapply(seq_along(groups), function(j) {
    p <- pool_rubin(vapply(z, function(x) x$q[j], numeric(1)),
                    vapply(z, function(x) x$u[j, j], numeric(1)),
                    exponentiate = TRUE)
    s <- wald_or(ccz$q[j], ccz$u[j, j], ccz$df)
    data.frame(Modifier = mod, Level = groups[j],
               MI_OR = p$Estimate, MI_Lower = p$Lower, MI_Upper = p$Upper, MI_P_value = p$P,
               CC_OR = s$Estimate, CC_Lower = s$Lower, CC_Upper = s$Upper, CC_P_value = s$P,
               CC_N = sum(cc$variables[[mod]] == groups[j]))
  }))

  # P for interaction: sex has one term (Rubin's rules); age and race have several (D1)
  if (mod == "sex") {
    mi_p <- pool_rubin(vapply(z, function(x) x$joint_q[1], numeric(1)),
                       vapply(z, function(x) x$joint_u[1, 1], numeric(1)))$P
  } else {
    mi_p <- as.numeric(pool_d1(z)$test[1, 4])
  }
  k      <- length(ccz$joint_q)
  f_stat <- drop(crossprod(ccz$joint_q, solve(ccz$joint_u, ccz$joint_q))) / k
  interactions[[mod]] <- data.frame(
    Modifier = mod,
    MI_P_interaction = mi_p,
    CC_P_interaction = pf(f_stat, k, ccz$df, lower.tail = FALSE)
  )

  em_diag[[mod]] <- bind_rows(
    lapply(seq_along(fits), function(i)
      cbind(Modifier = mod, Imputation = as.character(i), model_diagnostics(fits[[i]]))),
    cbind(Modifier = mod, Imputation = "CC", model_diagnostics(cc_fit_mod))
  )

  # Check: refit the model within each subgroup; log-ORs should match the interaction model
  h <- reformulate(c("cancer_history", setdiff(covs, mod)), "hypertension")
  checks[[mod]] <- bind_rows(lapply(seq_along(groups), function(j) {
    q <- vapply(designs, function(d) {
      d <- d[d$variables[[mod]] == groups[j], ]
      unname(coef(fit_model(h, d))["cancer_history"])
    }, numeric(1))
    data.frame(Modifier = mod, Level = groups[j],
               Max_Absolute_LogOR_Difference =
                 max(abs(q - vapply(z, function(x) x$q[j], numeric(1)))))
  }))
}

subgroups    <- bind_rows(subgroups)
interactions <- bind_rows(interactions)
write_result(subgroups, "MI_CC_Subgroups")
write_result(interactions, "MI_CC_Interactions")
write_result(bind_rows(checks), "Effect_Modification_Verification")
write_result(bind_rows(em_diag), "Interaction_Diagnostics")
saveRDS(inputs, out("Interaction_Inputs.rds"))
saveRDS(pool_d1(inputs$race), out("Race_D1_Validation.rds"))
