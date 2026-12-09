# 06_verify.R
# Compare this run with the results saved from the original analysis (reference/)

compare <- function(current, original, keys, columns) {
  x <- merge(current, original, by = keys, suffixes = c("_new", "_original"), all = TRUE)
  bind_rows(lapply(columns, function(v) {
    a <- x[[paste0(v, "_new")]]
    b <- x[[paste0(v, "_original")]]
    data.frame(Comparison = v,
               Rows = nrow(x),
               Missing = sum(!is.finite(a) | !is.finite(b)),
               Max_Absolute_Difference = max(abs(a - b), na.rm = TRUE))
  }))
}

read_reference <- function(f) read.csv(file.path("reference", f), check.names = FALSE)

overall_now <- overall_sensitivity %>%
  transmute(Analysis, N, OR = Estimate, Lower_95CI = Lower, Upper_95CI = Upper, P_value = P)

overall_check <- compare(overall_now, read_reference("MI_CC_Comparison.csv"), "Analysis",
                         c("N", "OR", "Lower_95CI", "Upper_95CI", "P_value"))
subgroup_check <- compare(subgroups, read_reference("MI_CC_Subgroups.csv"), c("Modifier", "Level"),
                          c("MI_OR", "MI_Lower", "MI_Upper", "CC_OR", "CC_Lower", "CC_Upper", "CC_N"))
interaction_check <- compare(interactions, read_reference("MI_CC_Interactions.csv"), "Modifier",
                             c("MI_P_interaction", "CC_P_interaction"))

checks <- bind_rows(Overall = overall_check,
                    Subgroups = subgroup_check,
                    Interactions = interaction_check,
                    .id = "Section")
write_result(checks, "Reproduction_Check")
print(checks)

if (any(checks$Missing > 0 | checks$Max_Absolute_Difference > 1e-4)) {
  warning("Some results differ from reference/; see output/Reproduction_Check.csv.")
}
