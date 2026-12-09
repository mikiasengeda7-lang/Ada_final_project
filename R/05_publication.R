# 05_publication.R
# Tables, figures and the combined Word document

publication_dir <- file.path(output_dir, "Publication_Outputs")
dir.create(publication_dir, showWarnings = FALSE)

# ---- Formatting helpers ----
fmt_n  <- function(x) formatC(round(x), format = "f", digits = 0, big.mark = ",")
fmt_p  <- function(x) ifelse(is.na(x), "", ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
fmt_ci <- function(x, l, u, d = 2) {
  sprintf(paste0("%.", d, "f (%.", d, "f–%.", d, "f)"), x, l, u)
}

labels <- c(age_group = "Age, years",
            sex = "Sex",
            race = "Race/ethnicity",
            education = "Educational attainment",
            income = "Annual household income",
            bmi_cat = "BMI category",
            smoking = "Smoking status",
            diabetes = "Diabetes",
            physical_activity = "Physical activity",
            hypertension = "Hypertension")

category_labels <- c("White, NH" = "Non-Hispanic White",
                     "Black, NH" = "Non-Hispanic Black",
                     "AI/AN, NH" = "Non-Hispanic American Indian/Alaska Native",
                     "Asian, NH" = "Non-Hispanic Asian",
                     "Other/Multiracial, NH" = "Non-Hispanic Other/Multiracial",
                     "75+" = "75 and older")

clean_label <- function(x) {
  x <- as.character(x)
  i <- match(x, names(category_labels))
  x[!is.na(i)] <- unname(category_labels[i[!is.na(i)]])
  x
}

col_groups <- c("Overall", "No cancer history", "Cancer history")


# ---- Table 1: participant characteristics ----
# Unweighted n and survey-weighted % for each level, by cancer history
describe <- function(d) {
  dat <- d$variables
  w   <- weights(d)
  bind_rows(lapply(names(labels), function(v) {
    x <- as.character(dat[[v]])
    if (v == "hypertension") x <- ifelse(x == "1", "Yes", "No")
    lev <- if (v == "hypertension") c("No", "Yes") else levels(designs[[1]]$variables[[v]])
    stopifnot(all(x[!is.na(x)] %in% lev))
    x[is.na(x)] <- "Missing"

    bind_rows(lapply(col_groups, function(g) {
      sel <- if (g == "Overall") {
        rep(TRUE, nrow(dat))
      } else {
        dat$cancer_history == as.integer(g == "Cancer history")
      }
      bind_rows(lapply(c(lev, "Missing"), function(l) {
        data.frame(Variable = v, Level = l, Group = g,
                   N = sum(sel & x == l),
                   Percent = 100 * sum(w[sel & x == l]) / sum(w[sel]))
      }))
    }))
  }))
}

obs <- describe(original)
mi  <- bind_rows(lapply(designs, describe)) %>%
  group_by(Variable, Level, Group) %>%
  summarise(N = mean(N), Percent = mean(Percent), .groups = "drop")
write_result(obs, "Observed_Descriptives_Numeric")
write_result(mi, "Imputed_Descriptives_Numeric")

format_desc <- function(x) {
  sizes <- c(nrow(original$variables),
             sum(original$variables$cancer_history == 0),
             sum(original$variables$cancer_history == 1))
  header <- data.frame(Characteristic = "Participants, n", Overall = fmt_n(sizes[1]),
                       check.names = FALSE)
  header[[col_groups[2]]] <- fmt_n(sizes[2])
  header[[col_groups[3]]] <- fmt_n(sizes[3])
  header$Section <- TRUE

  body <- bind_rows(lapply(names(labels), function(v) {
    order_levels <- unique(obs$Level[obs$Variable == v])
    z <- x[x$Variable == v, ] %>%
      group_by(Level) %>%
      filter(Level != "Missing" | any(N > 0)) %>%   # show "Missing" only if there is any
      ungroup() %>%
      mutate(Value = paste0(fmt_n(N), sprintf(" (%.1f%%)", Percent))) %>%
      select(Level, Group, Value) %>%
      pivot_wider(names_from = Group, values_from = Value)
    z <- z[order(match(z$Level, order_levels)), ]
    z$Characteristic <- paste0("    ", clean_label(z$Level))
    z$Section <- FALSE

    row <- data.frame(Characteristic = unname(labels[v]), Overall = "", check.names = FALSE)
    row[[col_groups[2]]] <- ""
    row[[col_groups[3]]] <- ""
    row$Section <- TRUE
    bind_rows(row, z[, c("Characteristic", col_groups, "Section")])
  }))

  bind_rows(header, body)
}

T1A <- format_desc(obs)
T1B <- format_desc(mi)


# ---- Tables 2-5 ----
T2 <- prevalence %>%
  filter(Age == "Overall") %>%
  mutate(Value = fmt_ci(Estimate, Lower, Upper, 2)) %>%
  select(Measure, Value)

T3 <- prevalence %>%
  filter(Age != "Overall", Measure != "Overall") %>%
  mutate(Value = ifelse(Measure == "Difference",
                        fmt_ci(Estimate, Lower, Upper),
                        fmt_ci(Estimate, Lower, Upper, 1))) %>%
  select(Age, Measure, Value) %>%
  pivot_wider(names_from = Measure, values_from = Value)
T3$`P value` <- fmt_p(prevalence$P[prevalence$Age != "Overall" &
                                   prevalence$Measure == "Difference"])

T4 <- models %>%
  transmute(Model,
            N = fmt_n(N),
            `OR (95% CI)` = fmt_ci(Estimate, Lower, Upper),
            `P value` = fmt_p(P))

T5 <- subgroups %>%
  left_join(interactions, by = "Modifier") %>%
  group_by(Modifier) %>%
  mutate(Interaction = ifelse(row_number() == 1, fmt_p(MI_P_interaction), "")) %>%
  ungroup() %>%
  transmute(Modifier = unname(labels[Modifier]),
            Subgroup = clean_label(Level),
            `Adjusted OR (95% CI)` = fmt_ci(MI_OR, MI_Lower, MI_Upper),
            `P value` = fmt_p(MI_P_value),
            `P for interaction` = Interaction)


# ---- Supplementary tables ----
auxiliary_vars <- c("insurance", "persdoc")

S1 <- missingness %>%
  mutate(Variable = ifelse(Variable %in% auxiliary_vars,
                           paste0(Variable, " (imputation only, not in models)"), Variable),
         Value = paste0(fmt_n(Missing_n), sprintf(" (%.1f%%)", Missing_pct))) %>%
  select(Variable, Group, Value) %>%
  pivot_wider(names_from = Group, values_from = Value)

n_included <- nrow(cc$variables)
n_excluded <- nrow(original$variables) - n_included
S2 <- selection %>%
  transmute(Group = ifelse(complete_case, "Included", "Excluded"),
            N = fmt_n(ifelse(complete_case, n_included, n_excluded)),
            `Cancer prevalence (%)` = sprintf("%.2f", 100 * cancer_history),
            `Hypertension prevalence (%)` = sprintf("%.2f", 100 * hypertension))

S3 <- overall_sensitivity %>%
  transmute(Analysis,
            N = fmt_n(N),
            `Adjusted OR (95% CI)` = fmt_ci(Estimate, Lower, Upper),
            `P value` = fmt_p(P))

S4 <- subgroups %>%
  transmute(Modifier = unname(labels[Modifier]),
            Subgroup = clean_label(Level),
            `MI OR (95% CI)` = fmt_ci(MI_OR, MI_Lower, MI_Upper),
            `CC OR (95% CI)` = fmt_ci(CC_OR, CC_Lower, CC_Upper),
            `OR change (%)` = sprintf("%.1f", 100 * (CC_OR - MI_OR) / MI_OR))

S5 <- interactions %>%
  transmute(Modifier = unname(labels[Modifier]),
            `MI interaction P` = fmt_p(MI_P_interaction),
            `CC interaction P` = fmt_p(CC_P_interaction))


# ---- Figures ----
pub_theme <- theme_classic(base_size = 11, base_family = "serif") +
  theme(legend.position = "bottom",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))

forest <- function(d, ref = 1, log = TRUE, xlab = "Odds ratio (95% CI)") {
  p <- ggplot(d, aes(Estimate, Label)) +
    geom_vline(xintercept = ref, linetype = 2, colour = "grey45") +
    geom_errorbar(aes(xmin = Lower, xmax = Upper), orientation = "y", width = 0.14) +
    geom_point(size = 2.4) +
    labs(x = xlab, y = NULL) +
    pub_theme
  if (log) p <- p + scale_x_log10()
  p
}

prev <- prevalence %>%
  filter(Age != "Overall", Measure %in% c("No cancer", "Cancer history")) %>%
  mutate(Age = factor(Age, levels = age_levels))

F2 <- ggplot(prev, aes(Age, Estimate, group = Measure, shape = Measure, linetype = Measure)) +
  geom_line() +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.12) +
  geom_point(size = 2.5) +
  labs(x = "Age group (years)", y = "Weighted hypertension prevalence (%)",
       shape = NULL, linetype = NULL) +
  pub_theme

F3 <- prevalence %>%
  filter(Age != "Overall", Measure == "Difference") %>%
  mutate(Label = factor(Age, levels = rev(age_levels))) %>%
  forest(ref = 0, log = FALSE, xlab = "Prevalence difference (percentage points)")

F4 <- models %>%
  mutate(Label = factor(Model, levels = rev(model_names))) %>%
  forest()

em <- subgroups %>%
  mutate(Group = factor(Modifier, levels = modifiers,
                        labels = c("Age", "Sex", "Race/ethnicity")),
         Label = factor(clean_label(Level), levels = rev(unique(clean_label(Level)))))

F5 <- em %>%
  mutate(Estimate = MI_OR, Lower = MI_Lower, Upper = MI_Upper) %>%
  forest(xlab = "Adjusted odds ratio (95% CI)") +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y")

sens <- bind_rows(
  em %>% transmute(Group, Label, Analysis = "Multiple imputation",
                   Estimate = MI_OR, Lower = MI_Lower, Upper = MI_Upper),
  em %>% transmute(Group, Label, Analysis = "Complete case",
                   Estimate = CC_OR, Lower = CC_Lower, Upper = CC_Upper)
)
dodge <- position_dodge(0.55)

FS1 <- ggplot(sens, aes(Estimate, Label, shape = Analysis, group = Analysis)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey45") +
  geom_errorbar(aes(xmin = Lower, xmax = Upper), orientation = "y",
                width = 0.13, position = dodge) +
  geom_point(position = dodge, size = 2) +
  scale_x_log10() +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Adjusted odds ratio (95% CI)", y = NULL, shape = NULL) +
  pub_theme

FS2 <- ggplot(bind_rows(calibration),
              aes(Predicted, Observed, group = factor(Imputation), shape = factor(Imputation))) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  geom_line() +
  geom_point() +
  coord_equal() +
  labs(x = "Predicted probability", y = "Observed proportion", shape = "Imputation") +
  pub_theme


# ---- Word document ----
doc <- read_docx()

add_text <- function(text, size = 11, bold = FALSE) {
  style <- fp_text(font.family = "Times New Roman", font.size = size, bold = bold)
  doc <<- body_add_fpar(doc, fpar(ftext(text, style)))
}

# Adds a table to the document and also saves it as CSV
add_table <- function(name, title, x, note = "") {
  doc <<- body_add_break(doc)
  add_text(title, bold = TRUE)

  section <- if ("Section" %in% names(x)) which(x$Section) else integer()
  x$Section <- NULL
  write.csv(x, file.path(publication_dir, paste0(name, ".csv")), row.names = FALSE)

  ft <- flextable(as.data.frame(x)) %>%
    theme_booktabs() %>%
    font(fontname = "Times New Roman", part = "all") %>%
    fontsize(size = 10, part = "all") %>%
    bold(part = "header") %>%
    padding(padding = 2, part = "all")
  if (length(section)) ft <- bg(bold(ft, i = section), i = section, bg = "#F2F2F2")
  ft <- fit_to_width(autofit(ft), max_width = 6.3)

  doc <<- body_add_flextable(doc, ft)
  if (nzchar(note)) add_text(note, 9)
}

# Saves a figure as PNG, TIFF and PDF and adds it to the document
add_figure <- function(name, title, p, w = 6.3, h = 4) {
  path <- file.path(publication_dir, paste0(name, ".png"))
  ggsave(path, p, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(publication_dir, paste0(name, ".tiff")), p, width = w, height = h,
         dpi = 600, compression = "lzw", bg = "white")
  ggsave(file.path(publication_dir, paste0(name, ".pdf")), p, width = w, height = h)
  doc <<- body_add_break(doc)
  add_text(title, bold = TRUE)
  doc <<- body_add_img(doc, src = path, width = w, height = h)
}

add_text("Cancer History and Hypertension: BRFSS 2023", 15, TRUE)
add_text("Main tables, figures and supplementary analyses")

add_table("Table_1A", "Table 1A. Observed participant characteristics", T1A,
          "Unweighted counts and survey-weighted column percentages; missing observations included in denominators.")
add_table("Table_1B", "Table 1B. Multiply imputed participant characteristics", T1B,
          paste0("Rounded mean unweighted counts and mean survey-weighted percentages across ",
                 n_imp, " imputations."))
add_table("Table_2", "Table 2. Overall hypertension prevalence and prevalence difference", T2,
          "Prevalence in percent; difference in percentage points. Values include 95% confidence intervals.")
add_table("Table_3", "Table 3. Age-specific hypertension prevalence and prevalence differences", T3,
          "Prevalence in percent; unadjusted difference in percentage points; 95% confidence intervals.")
add_table("Table_4", "Table 4. Sequential survey-weighted logistic regression models", T4,
          paste("Model 1 crude; model 2 age, sex and race/ethnicity; model 3 additionally education and income;",
                "model 4 additionally BMI category, smoking, diabetes and physical activity.",
                "Reference: no cancer history."))
add_table("Table_5", "Table 5. Subgroup-specific adjusted odds ratios", T5,
          paste0("Fully interacted models pooled across ", n_imp,
                 " imputations; interaction tests on the multiplicative odds-ratio scale."))

add_figure("Figure_2", "Figure 2. Weighted hypertension prevalence by age and cancer history", F2)
add_figure("Figure_3", "Figure 3. Age-specific absolute prevalence differences", F3)
add_figure("Figure_4", "Figure 4. Sequential regression models", F4, h = 3.5)
add_figure("Figure_5", "Figure 5. Subgroup-specific adjusted odds ratios", F5, h = 7)

add_table("Table_S1", "Table S1. Missing covariate information", S1, "Unweighted counts and percentages.")
add_table("Table_S2", "Table S2. Complete-case selection assessment", S2)
add_table("Table_S3", "Table S3. Overall sensitivity analysis", S3)
add_table("Table_S4", "Table S4. Subgroup sensitivity analysis", S4)
add_table("Table_S5", "Table S5. Interaction sensitivity analysis", S5)

add_figure("Figure_S1", "Figure S1. Multiple imputation versus complete-case estimates", FS1, h = 7)
add_figure("Figure_S2", "Figure S2. In-sample calibration", FS2)

appendix_tables <- c("BMI_Linearity", "GVIF", "Brier_Scores", "Model_Diagnostics",
                     "Interaction_Diagnostics", "Effect_Modification_Verification",
                     "Models_By_Imputation", "Categorical_Imputation_Check",
                     "Imputation_Predictors", "CC_Selection_Weighted")
for (nm in appendix_tables) {
  x <- read.csv(out(paste0(nm, ".csv")), check.names = FALSE)
  x[] <- lapply(x, function(z) if (is.numeric(z)) format(signif(z, 4), trim = TRUE) else z)
  add_table(paste0("Appendix_", nm), paste("Appendix:", gsub("_", " ", nm)), x)
}

print(doc, target = file.path(publication_dir, "BRFSS_2023_Complete_Publication_Results.docx"))
