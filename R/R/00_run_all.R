# =============================================================================
# R/00_run_all.R — Master script: source pipeline 01 → 07b in order
# =============================================================================
# Prerequisites:
#   1. Place input CSV/XLSX files in data/ (see config/paths.R)
#   2. Edit config/paths.R to match your filenames
#   3. Set working directory to repository root, then:
#        source("R/00_run_all.R")
#   Or from shell:  Rscript R/00_run_all.R  (run from repo root)
#
# Runtime: MSA + permutation tests may take several hours (~14k patients).
# All scripts share one R session; objects persist between steps.
# =============================================================================

if (file.exists("config/paths.R")) {
  REPO_ROOT <- normalizePath(getwd())
} else {
  stop("Set working directory to the repository root before running.")
}
source(file.path(REPO_ROOT, "config", "paths.R"))
ensure_output_dirs()

scripts <- c(
  "01_egfr_cohort_cleaning_pbst_sakida.R",
  "02_comorbidity_index_nadir_baseline_egfr.R",
  "03_prescription_drug_flags.R",
  "04_msa_clustering_validation_figures.R",
  "05_outcome_regression_diagnostics_tobit.R",
  "06_pbst_illustrative_figures.R",
  "07_revision_analyses.R",
  "07b_measurement_density_sensitivity.R"
)

for (scr in scripts) {
  path <- file.path(REPO_ROOT, "R", scr)
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("Sourcing:", scr, "\n")
  cat(rep("=", 70), "\n", sep = "")
  source(path, local = FALSE)
}

cat("\n=== Pipeline complete (01–07b) ===\n")
cat("Tables:  ", PATH_TABLES, "\n")
cat("Figures: ", PATH_FIGURES, "\n")
