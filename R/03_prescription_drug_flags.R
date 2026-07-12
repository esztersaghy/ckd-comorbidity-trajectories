## =============================================================================
## Repository setup — working directory + paths
## =============================================================================
if (file.exists("config/paths.R")) {
  REPO_ROOT <- normalizePath(getwd())
} else if (file.exists("../config/paths.R")) {
  REPO_ROOT <- normalizePath("..")
  setwd(REPO_ROOT)
} else {
  stop("Cannot find config/paths.R. Set working directory to the repository root.")
}
source(file.path(REPO_ROOT, "config", "paths.R"))
ensure_output_dirs()

drug_prescriptions = read.csv(path_drug_outpatient)
drug_inpatient = read.csv(path_drug_inpatient)

# =============================================================================
# Drug Exposure Flags for CKD Analysis
# =============================================================================
# Purpose:
#   1. Pool outpatient (drug_prescriptions) and inpatient (drug_inpatient)
#      prescription records
#   2. Apply the 5-year pre-index lookback window per patient
#   3. Apply the chronicity rule: >= 2 prescriptions >= 90 days apart
#   4. Create five binary drug exposure columns and join to analysis_table_5yr
#
# Input objects expected in R environment:
#   - drug_prescriptions  : outpatient prescriptions (6 cols)
#   - drug_inpatient      : inpatient medications (6 cols)
#   - analysis_table_5yr  : patient-level analysis table with patient_id
#                           and index_date
#
# Output: analysis_table_5yr with five new binary columns added:
#   drug_ppi, drug_nsaid, drug_statin, drug_metformin, drug_ace_arb
#
# Chronicity rule (consistent with comorbidity flag methodology):
#   A patient is considered exposed to a drug group if, within the
#   5-year window prior to their index date, they have >= 2 prescriptions
#   for that drug group with >= 90 days between the first and last
#   prescription in that window.
# =============================================================================

library(dplyr)
library(lubridate)

# -----------------------------------------------------------------------------
# STEP 1: Harmonise column names across the two source tables
# -----------------------------------------------------------------------------
# Outpatient columns:  patient_id, medicine_id, indication_code,
#                      order_from_datetime, order_to_datetime, drug_group
# Inpatient columns:   patient_id, medicine_id, indication_code,
#                      medication_order_from_datetime,
#                      medication_order_to_datetime, drug_group
#
# We only need patient_id, drug_group, and the start datetime for the
# chronicity rule, so we rename to a common set before pooling.

drug_prescriptions_clean <- drug_prescriptions %>%
  select(
    patient_id,
    drug_group,
    prescription_date = order_from_datetime
  )

drug_inpatient_clean <- drug_inpatient %>%
  select(
    patient_id,
    drug_group,
    prescription_date = medication_order_from_datetime
  )

# -----------------------------------------------------------------------------
# STEP 2: Pool outpatient and inpatient records
# -----------------------------------------------------------------------------

drug_all <- bind_rows(drug_prescriptions_clean, drug_inpatient_clean) %>%
  mutate(prescription_date = as.Date(prescription_date))

cat("Total pooled prescription records:", nrow(drug_all), "\n")
cat("Records per drug group:\n")
print(table(drug_all$drug_group))

drug_all$patient_id = as.character(drug_all$patient_id)

# -----------------------------------------------------------------------------
# STEP 3: Attach index dates from analysis_table_5yr
# -----------------------------------------------------------------------------
# index_date must be a Date column in analysis_table_5yr.
# If stored as character or POSIXct, coerce it here.

index_dates <- analysis_table_5yr %>%
  select(patient_id, index_date) %>%
  mutate(index_date = as.Date(index_date)) %>%
  distinct(patient_id, .keep_all = TRUE)

# Verify
stopifnot(nrow(index_dates) == n_distinct(index_dates$patient_id))
cat("Unique patients with index date:", nrow(index_dates), "\n")

drug_all <- drug_all %>%
  inner_join(index_dates, by = "patient_id",
             relationship = "many-to-many")

cat("Records after joining to index dates:", nrow(drug_all), "\n")

# -----------------------------------------------------------------------------
# STEP 4: Apply the 5-year pre-index lookback window
# -----------------------------------------------------------------------------
# Keep only prescriptions strictly before index_date and
# on or after (index_date - 5 years).
# "Strictly before" mirrors the comorbidity rule: the diagnosis/prescription
# must precede the index date, not coincide with it.

drug_window <- drug_all %>%
  filter(
    prescription_date <  index_date,
    prescription_date >= index_date - years(5)
  )

cat("Records within 5-year pre-index window:", nrow(drug_window), "\n")

# -----------------------------------------------------------------------------
# STEP 5: Apply the chronicity rule per patient × drug group
# -----------------------------------------------------------------------------
# Rule: >= 2 prescriptions with >= 90 days between the FIRST and LAST
# prescription date within the window.
# This is identical to the comorbidity chronicity rule used in the MSA.

drug_flags_long <- drug_window %>%
  group_by(patient_id, drug_group) %>%
  summarise(
    n_prescriptions  = n(),
    first_rx         = min(prescription_date),
    last_rx          = max(prescription_date),
    days_span        = as.numeric(last_rx - first_rx),
    .groups          = "drop"
  ) %>%
  mutate(
    exposed = if_else(n_prescriptions >= 2 & days_span >= 90, 1L, 0L)
  )

# Quick summary of exposures before pivoting
cat("\nExposure counts (patients meeting chronicity rule):\n")
drug_flags_long %>%
  filter(exposed == 1) %>%
  count(drug_group) %>%
  print()

# -----------------------------------------------------------------------------
# STEP 6: Pivot to wide format (one binary column per drug group)
# -----------------------------------------------------------------------------

drug_flags_wide <- drug_flags_long %>%
  select(patient_id, drug_group, exposed) %>%
  tidyr::pivot_wider(
    names_from  = drug_group,
    values_from = exposed,
    values_fill = 0L,          # patients with no records in a group = 0
    names_prefix = "drug_"
  )

# Ensure all five columns exist even if a drug group has zero exposed patients
expected_cols <- c("drug_ppi", "drug_nsaid", "drug_statin",
                   "drug_metformin", "drug_ace_arb")

for (col in expected_cols) {
  if (!col %in% names(drug_flags_wide)) {
    drug_flags_wide[[col]] <- 0L
    cat("Warning: column", col, "had no exposed patients - added as all-zero\n")
  }
}

drug_flags_wide <- drug_flags_wide %>%
  select(patient_id, all_of(expected_cols))

cat("\nDrug flags wide table: ", nrow(drug_flags_wide), "patients\n")

# -----------------------------------------------------------------------------
# STEP 7: Ensure ALL patients in analysis_table_5yr are represented
# -----------------------------------------------------------------------------
# Patients with no drug records in either source table will be absent from
# drug_flags_wide. They should be coded 0 (unexposed) for all five groups,
# consistent with the comorbidity-free coding in the MSA dataset.

all_patients <- analysis_table_5yr %>%
  select(patient_id) %>%
  distinct()

drug_flags_complete <- all_patients %>%
  left_join(drug_flags_wide, by = "patient_id") %>%
  mutate(across(all_of(expected_cols), ~ replace_na(.x, 0L)))

cat("Patients with at least one drug exposure:\n")
drug_flags_complete %>%
  summarise(across(all_of(expected_cols), sum)) %>%
  print()

cat("\nPrevalence (%) of each drug exposure:\n")
drug_flags_complete %>%
  summarise(across(all_of(expected_cols),
                   ~ round(mean(.x) * 100, 1))) %>%
  print()

# -----------------------------------------------------------------------------
# STEP 8: Join drug flags to analysis_table_5yr
# -----------------------------------------------------------------------------
# Remove any pre-existing drug flag columns to avoid duplication on re-runs

analysis_table_5yr <- analysis_table_5yr %>%
  select(-any_of(expected_cols)) %>%
  left_join(drug_flags_complete, by = "patient_id")

cat("\nFinal analysis_table_5yr dimensions:", dim(analysis_table_5yr), "\n")
cat("New columns added:", expected_cols, "\n")

# -----------------------------------------------------------------------------
# STEP 9: Verification checks
# -----------------------------------------------------------------------------

cat("\n--- Verification ---\n")

# 1. No NAs in drug flag columns
na_check <- analysis_table_5yr %>%
  summarise(across(all_of(expected_cols), ~ sum(is.na(.x))))
cat("NA counts in drug flag columns:\n")
print(na_check)

# 2. All values are 0 or 1
binary_check <- analysis_table_5yr %>%
  summarise(across(all_of(expected_cols),
                   ~ all(.x %in% c(0L, 1L))))
cat("All values binary (TRUE = OK):\n")
print(binary_check)

# 3. Cross-tab of metformin x ACE/ARB as a sanity check
#    (both common in CKD+diabetes, should overlap substantially)
cat("\nCross-tab metformin x ace_arb (sanity check):\n")
print(table(
  metformin = analysis_table_5yr$drug_metformin,
  ace_arb   = analysis_table_5yr$drug_ace_arb
))

# 4. Flag SGLT-2 metformin combination patients for sensitivity analysis
sglt2_atc_prefixes <- c("A10BD10", "A10BD11", "A10BD15", "A10BD20", "A10BD23")

sglt2_patients <- drug_window %>%
  inner_join(
    bind_rows(
      drug_prescriptions %>%
        select(patient_id, medicine_id, drug_group,
               prescription_date = order_from_datetime),
      drug_inpatient %>%
        select(patient_id, medicine_id, drug_group,
               prescription_date = medication_order_from_datetime)
    ) %>%
      select(patient_id, medicine_id, drug_group),
    by = c("patient_id", "drug_group")
  ) %>%
  filter(drug_group == "metformin") %>%
  distinct(patient_id, medicine_id) %>%
  # medicine_ids for SGLT-2 metformin combos from drug_codes.xlsx:
  # A10BD10 (VOKANAMET), A10BD11 (SYNJARDY), A10BD15 (XIGDUO),
  # A10BD20, A10BD23 (SEGLUROMET)
  # These medicine_ids were flagged during code review - filter here if needed
  # Uncomment and populate with actual medicine_ids if sensitivity needed:
  # filter(medicine_id %in% c(...)) %>%
  distinct(patient_id) %>%
  mutate(drug_metformin_sglt2_combo = 1L)

analysis_table_5yr <- analysis_table_5yr %>%
  left_join(sglt2_patients, by = "patient_id") %>%
  mutate(drug_metformin_sglt2_combo =
           replace_na(drug_metformin_sglt2_combo, 0L))

cat("\nPatients with SGLT-2 metformin combination (sensitivity flag):",
    sum(analysis_table_5yr$drug_metformin_sglt2_combo), "\n")

cat("\n=== Drug flag derivation complete ===\n")
