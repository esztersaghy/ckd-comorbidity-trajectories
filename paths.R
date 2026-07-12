# =============================================================================
# config/paths.R — EDIT THESE paths before running the analysis pipeline
# =============================================================================
# Set working directory to the repository root (parent of config/) before sourcing.

if (!exists("REPO_ROOT")) {
  REPO_ROOT <- normalizePath(getwd())
}

PATH_DATA    <- file.path(REPO_ROOT, "data")
PATH_TABLES  <- file.path(REPO_ROOT, "output", "tables")
PATH_FIGURES <- file.path(REPO_ROOT, "output", "figures")
PATH_FIGURES_DIAG <- file.path(PATH_FIGURES, "diagnostics")

ensure_output_dirs <- function() {
  dir.create(PATH_DATA,    recursive = TRUE, showWarnings = FALSE)
  dir.create(PATH_TABLES,  recursive = TRUE, showWarnings = FALSE)
  dir.create(PATH_FIGURES, recursive = TRUE, showWarnings = FALSE)
  dir.create(PATH_FIGURES_DIAG, recursive = TRUE, showWarnings = FALSE)
}

# --- Input files (place exports in data/ and update filenames below) -----------

path_lab1            <- file.path(PATH_DATA, "lab_export_part1.csv")       # script 01
path_lab2            <- file.path(PATH_DATA, "lab_export_part2.csv")       # script 01
path_location        <- file.path(PATH_DATA, "patient_location.csv")         # script 01
path_jaras_xlsx      <- file.path(PATH_DATA, "city_jaras_lookup.xlsx")     # script 01
path_transplant      <- file.path(PATH_DATA, "transplant_procedures.csv")  # script 01
path_dialysis        <- file.path(PATH_DATA, "dialysis_procedures.csv")    # script 01
path_demog1          <- file.path(PATH_DATA, "demographics_part1.csv")     # script 01
path_demog2          <- file.path(PATH_DATA, "demographics_part2.csv")     # script 01
path_comorbidity     <- file.path(PATH_DATA, "comorbidity_diagnoses.csv")  # script 02
path_bp              <- file.path(PATH_DATA, "blood_pressure_observations.csv")  # script 02
path_drug_outpatient <- file.path(PATH_DATA, "drug_prescriptions_outpatient.csv")  # script 03
path_drug_inpatient  <- file.path(PATH_DATA, "drug_prescriptions_inpatient.csv")   # script 03

# Drug exports must include a pre-classified drug_group column with values:
# ppi, nsaid, statin, metformin, ace_arb (ATC-to-class mapping is done upstream).

# --- Analysis parameters (fixed; do not edit unless reproducing a sensitivity) ---

SAKIDA_THR                  <- 1.5
SAKIDA_MIN_SEG_POINTS       <- 3L
SAKIDA_MAX_SEG_DAYS         <- 180L
SAKIDA_MIN_AKI_SEPARATION   <- 30L
PBST_L_YEARS                <- 3
PBST_S_YEARS                <- 0.5
PBST_SD_YEARS               <- 0.75
NADIR_WINDOW_DAYS           <- 90L
NADIR_CONFIRM_DELTA         <- 15
MSA_K_FINAL                 <- 8L
TOBIT_UPPER_EGFR            <- 90
