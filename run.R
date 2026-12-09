# Cancer history and hypertension, BRFSS 2023
# Run from the repository root: Rscript run.R

# Check that required packages are installed
packages <- c("haven", "dplyr", "tidyr", "ggplot2", "survey", "mice", "mitools", "mitml",
              "naniar", "car", "officer", "flextable", "patchwork", "lattice")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))

attached <- c("dplyr", "tidyr", "ggplot2", "survey", "mitools", "officer", "flextable")
invisible(lapply(attached, library, character.only = TRUE))
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

# Settings
data_file <- file.path("data_raw", "LLCP2023.XPT")
include_skin_cancer <- TRUE
cancer_labels <- c("No cancer", "Cancer history")
n_imp  <- 3L   # number of imputations
n_iter <- 5L   # MICE iterations
reuse_imputation <- identical(Sys.getenv("REUSE_IMPUTATION"), "1")

output_dir <- "output"
clean_dir <- "data_clean"
dir.create(output_dir, showWarnings = FALSE)
dir.create(clean_dir, showWarnings = FALSE)
out <- function(f) file.path(output_dir, f)
clean <- function(f) file.path(clean_dir, f)

# Run the analysis scripts in order
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) {
  source(f, encoding = "UTF-8")
}
writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
