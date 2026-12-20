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

comorbidity_data = read.csv(path_comorbidity)

# Print column names immediately after loading to confirm date column name (Fix 6)
cat("comorbidity_data columns:", paste(names(comorbidity_data), collapse = ", "), "\n")

# Ensure patient_id is character throughout (Fix 8)
comorbidity_data$patient_id <- as.character(comorbidity_data$patient_id)
pbst_outcome_final$patient_id <- as.character(pbst_outcome_final$patient_id)

library(dplyr)
library(tidyr)
library(lubridate)
library(scales)

# === DEPENDENCY CHECK ===
cat("=== DEPENDENCY CHECK ===\n")
required_objects <- c("pbst_outcome_final", "egfr_data_final",
                      "lab_data_precensored", "demog_full_cohort",
                      "comorbidity_data")
for (obj in required_objects) {
  exists_flag <- exists(obj)
  cat(sprintf("  %-30s %s\n", obj, ifelse(exists_flag, "[OK]", "[MISSING]")))
}
cat("========================\n\n")

###############################################################
# 1. Clean comorbidity dates
###############################################################

comorbidity_data$visit_start_date = as.Date(comorbidity_data$visit_start_date)

# MSA (script 04) filters on admission_datetime; alias from visit_start_date if absent.
if (!"admission_datetime" %in% names(comorbidity_data)) {
  comorbidity_data$admission_datetime <- as.Date(comorbidity_data$visit_start_date)
} else {
  comorbidity_data$admission_datetime <- as.Date(comorbidity_data$admission_datetime)
}

###############################################################
# 2. Function to check comorbidity chronicity (≥2 dates ≥90 days apart)
###############################################################

has_comorbidity_chronicity <- function(dates) {
  dates <- sort(unique(dates))
  if (length(dates) < 2) return(FALSE)
  any(diff(dates) >= 90)  
}

###############################################################
# 3. Determine qualifying comorbidities per patient & disease
###############################################################

comorbidity_flags <- comorbidity_data %>%
  group_by(patient_id, disease_name) %>%
  summarise(
    first_date = min(visit_start_date, na.rm = TRUE),
    chronic = has_comorbidity_chronicity(visit_start_date),
    .groups = "drop"
  )

comorbidity_flags = comorbidity_flags[comorbidity_flags$chronic == TRUE,]

###############################################################
# 4. Join CKD staging information
# Timing rule: ny chronic condition diagnosed any time from 2 years before index_date 
# to 1 year after index_date is considered a baseline comorbidity if it meets the 
# chronicity rule (≥2 diagnoses 90+ days apart)
###############################################################
comorbidity_flags$patient_id = as.character(comorbidity_flags$patient_id)

## ------------------------------------------------------------
## Calculate CKD index date per patient (moved before section 5
## so that index_date is available when data_comorbidity_egfr
## and all downstream sections are created)
## Rule:
## - CKD group:    index_date = date of the first eGFR <60 that starts an
##                 uninterrupted episode (no recovery to >=60) confirmed by
##                 at least one subsequent eGFR <60 at least 90 days later.
##                 If a recovery occurs before confirmation, discard that
##                 episode, advance to the next <60 measurement, and repeat.
## - No CKD group: index_date = date of last observed eGFR measurement
## ------------------------------------------------------------

find_ckd_index <- function(dates, egfrs) {
  n <- length(dates)
  i <- 1
  while (i <= n) {
    if (egfrs[i] < 60) {
      episode_broken <- FALSE
      confirmed      <- FALSE
      if (i < n) {
        for (j in (i + 1):n) {
          if (egfrs[j] >= 60) {
            episode_broken <- TRUE
            i <- j + 1
            break
          }
          if (as.numeric(dates[j] - dates[i]) >= 90) {
            confirmed <- TRUE
            break
          }
        }
      }
      if (confirmed) {
        return(tibble(index_date = dates[i], ckd_group = "CKD"))
      }
      if (!episode_broken) break  # ran out of data without confirmation
    } else {
      i <- i + 1
    }
  }
  tibble(index_date = max(dates), ckd_group = "No CKD")
}

ckd_index_dates <- egfr_data_final %>%
  mutate(
    patient_id = as.character(patient_id),
    date       = as.Date(date),
    egfr       = as.numeric(egfr)
  ) %>%
  filter(!is.na(patient_id), !is.na(date), !is.na(egfr)) %>%
  arrange(patient_id, date) %>%
  group_by(patient_id) %>%
  group_modify(~ find_ckd_index(.x$date, .x$egfr)) %>%
  ungroup()

## View result
ckd_index_dates

## Add index_date and ckd_group to pbst_outcome_final
pbst_outcome_final <- pbst_outcome_final %>%
  select(-any_of(c("index_date", "ckd_group"))) %>%
  mutate(patient_id = as.character(patient_id)) %>%
  left_join(ckd_index_dates, by = "patient_id")

head(pbst_outcome_final)

## Create data_comorbidity_egfr now that index_date is available
data_comorbidity_egfr <- pbst_outcome_final %>%
  left_join(comorbidity_flags, by = "patient_id") %>%
  filter(is.na(first_date) | first_date <= index_date)

###############################################################
# 5. Convert to wide format: one dummy variable per disease
###############################################################

library(tidyr)

comorbidity_wide <- data_comorbidity_egfr %>%
  filter(!is.na(disease_name), chronic == TRUE) %>%  # keep only chronic comorbidities
  mutate(has_comorbidity = 1L) %>%
  select(patient_id, disease_name, has_comorbidity) %>%
  distinct() %>%
  pivot_wider(
    names_from  = disease_name,
    values_from = has_comorbidity,
    values_fill = 0L          # patients without that disease → 0
  )

patient_info <- pbst_outcome_final

data_outcome_wide <- patient_info %>%
  left_join(comorbidity_wide, by = "patient_id")

data_outcome_wide <- data_outcome_wide %>%
  mutate(across(
    where(is.numeric) & !all_of(c("expected_slope", "expected_slope_capped",
                                   "pred_mean_egfr_last")),
    ~ replace_na(., 0)
  ))




###############################################################
###############################################################
###############################################################
##### COMORBIDITY DESCRIPTIVES
###############################################################



# -----------------------------------
# 1. Stage denominators (gold standard)
# -----------------------------------
stage_totals <- pbst_outcome_final %>%
  filter(!is.na(ckd_stage)) %>%
  distinct(patient_id, ckd_stage) %>%
  count(ckd_stage, name = "N_stage")


# -----------------------------------
# 2. Create base dataset
#    (all patients retained)
# -----------------------------------
base <- pbst_outcome_final %>%
  select(patient_id, ckd_stage) %>%
  filter(!is.na(ckd_stage))


# -----------------------------------
# 3. Identify patients WITH any comorbidity
# -----------------------------------
patients_with_comorb <- data_comorbidity_egfr %>%
  filter(!is.na(disease_name)) %>%
  distinct(patient_id, ckd_stage)


# -----------------------------------
# 4. Patients WITHOUT comorbidity (NA group)
# -----------------------------------
no_comorb <- base %>%
  anti_join(patients_with_comorb,
            by = c("patient_id", "ckd_stage")) %>%
  count(ckd_stage, name = "n") %>%
  mutate(disease_name = "No comorbidity recorded")


# -----------------------------------
# 5. Count each comorbidity
# -----------------------------------
comorb_counts <- data_comorbidity_egfr %>%
  filter(!is.na(disease_name)) %>%
  distinct(patient_id, ckd_stage, disease_name) %>%
  count(disease_name, ckd_stage, name = "n")


# -----------------------------------
# 6. Combine NA + real comorbidities
# -----------------------------------
all_counts <- bind_rows(comorb_counts, no_comorb)


# -----------------------------------
# 7. Add denominators and percentages
# -----------------------------------
all_counts2 <- all_counts %>%
  left_join(stage_totals, by = "ckd_stage") %>%
  mutate(
    pct = 100 * n / N_stage,
    cell = paste0(n, " (", round(pct, 1), "%)")
  )

all_counts2 <- all_counts2 %>%
  mutate(
    pct = 100 * n / N_stage,
    cell = paste0(
      scales::comma(n), 
      " (", round(pct, 1), "%)"
    )
  )

# -----------------------------------
# 8. Wide descriptive table
# -----------------------------------
comorb_table <- all_counts2 %>%
  select(disease_name, ckd_stage, cell) %>%
  pivot_wider(names_from = ckd_stage,
              values_from = cell,
              values_fill = "0 (0.0%)") %>%
  arrange(disease_name)


# -----------------------------------
# 9. Add total row by stage
# -----------------------------------
total_row <- stage_totals %>%
  mutate(
    disease_name = "Total patients in stage",
    cell = paste0(scales::comma(N_stage), " (100%)")
  ) %>%
  select(disease_name, ckd_stage, cell) %>%
  pivot_wider(names_from = ckd_stage, values_from = cell)

# Final table
comorb_table_final <- bind_rows(comorb_table, total_row)



##############################################################################################################################
##############################################################################################################################
##############################################################################################################################
# COMORBIDITIES BY EGFR SLOPE CATEGORIES ###############################################################
##############################################################################################################################


library(dplyr)
library(tidyr)

# -----------------------------------
# 1. Stage denominators (gold standard)
# -----------------------------------
stage_totals <- pbst_outcome_final %>%
  filter(!is.na(risk)) %>%
  distinct(patient_id, risk) %>%
  count(risk, name = "N_stage")


# -----------------------------------
# 2. Create base dataset
#    (all patients retained)
# -----------------------------------
base <- pbst_outcome_final %>%
  select(patient_id, risk) %>%
  filter(!is.na(risk))


# -----------------------------------
# 3. Identify patients WITH any comorbidity
# -----------------------------------
patients_with_comorb <- data_comorbidity_egfr %>%
  filter(!is.na(disease_name)) %>%
  distinct(patient_id, risk)


# -----------------------------------
# 4. Patients WITHOUT comorbidity (NA group)
# -----------------------------------
no_comorb <- base %>%
  anti_join(patients_with_comorb,
            by = c("patient_id", "risk")) %>%
  count(risk, name = "n") %>%
  mutate(disease_name = "No comorbidity recorded")


# -----------------------------------
# 5. Count each comorbidity
# -----------------------------------
comorb_counts <- data_comorbidity_egfr %>%
  filter(!is.na(disease_name)) %>%
  distinct(patient_id, risk, disease_name) %>%
  count(disease_name, risk, name = "n")


# -----------------------------------
# 6. Combine NA + real comorbidities
# -----------------------------------
all_counts <- bind_rows(comorb_counts, no_comorb)


# -----------------------------------
# 7. Add denominators and percentages
# -----------------------------------
all_counts2 <- all_counts %>%
  left_join(stage_totals, by = "risk") %>%
  mutate(
    pct = 100 * n / N_stage,
    cell = paste0(n, " (", round(pct, 1), "%)")
  )

all_counts2 <- all_counts2 %>%
  mutate(
    pct = 100 * n / N_stage,
    cell = paste0(
      scales::comma(n), 
      " (", round(pct, 1), "%)"
    )
  )

# -----------------------------------
# 8. Wide descriptive table
# -----------------------------------
comorb_table <- all_counts2 %>%
  select(disease_name, risk, cell) %>%
  pivot_wider(names_from = risk,
              values_from = cell,
              values_fill = "0 (0.0%)") %>%
  arrange(disease_name)


# -----------------------------------
# 9. Add total row by stage
# -----------------------------------
total_row <- stage_totals %>%
  mutate(
    disease_name = "Total patients in stage",
    cell = paste0(N_stage, " (100%)")
  ) %>%
  select(disease_name, risk, cell) %>%
  pivot_wider(names_from = risk, values_from = cell)

# Final table
comorb_table_final_risk <- bind_rows(comorb_table, total_row)










## ============================================================
## Comorbidities (rows) x CKD stage (cols): counts + % + totals
## - Inputs needed:
##   1) data_comorbidity_egfr (long): patient_id, ckd_stage, disease_name
##      (ckd_stage can be character/factor; disease_name is comorbidity label)
##   2) pbst_outcome_final: patient_id, ckd_stage (one row per patient)
## Output:
##   comorb_table_final (wide table with cells "n (pct%)", row totals, col totals)
## ============================================================

library(dplyr)
library(tidyr)
library(scales)

# ---- 0) Standardise column names (edit here if yours differ) ----
d_long <- data_comorbidity_egfr %>%
  transmute(
    patient_id   = as.character(patient_id),
    ckd_stage    = as.character(ckd_stage),
    comorbidity  = as.character(disease_name)
  )

stages_all <- pbst_outcome_final %>%
  transmute(
    patient_id = as.character(patient_id),
    ckd_stage  = as.character(ckd_stage)
  )

# ---- 1) Denominators per stage (TOTAL patients in each CKD stage) ----
stage_denoms <- stages_all %>%
  distinct(patient_id, ckd_stage) %>%
  count(ckd_stage, name = "N_stage")

# ---- 2) For each comorbidity x stage: count UNIQUE patients (avoid double counting) ----
all_counts <- d_long %>%
  filter(!is.na(comorbidity), comorbidity != "") %>%
  distinct(patient_id, ckd_stage, comorbidity) %>%
  count(comorbidity, ckd_stage, name = "n") %>%
  left_join(stage_denoms, by = "ckd_stage") %>%
  mutate(
    pct  = ifelse(N_stage > 0, 100 * n / N_stage, NA_real_),
    cell = paste0(comma(n), " (", sprintf("%.1f", pct), "%)")
  )

# ---- 3) Pivot to wide: comorbidity rows, stage columns ----
comorb_wide <- all_counts %>%
  select(comorbidity, ckd_stage, cell) %>%
  pivot_wider(
    names_from  = ckd_stage,
    values_from = cell,
    values_fill = "0 (0.0%)"
  )

# ---- 4) Add ROW TOTALS (total patients with the comorbidity across all stages) ----
row_totals <- d_long %>%
  filter(!is.na(comorbidity), comorbidity != "") %>%
  distinct(patient_id, comorbidity) %>%
  count(comorbidity, name = "row_total")

comorb_wide <- comorb_wide %>%
  left_join(row_totals, by = "comorbidity") %>%
  mutate(row_total = comma(replace_na(row_total, 0)))

# ---- 5) Add "No comorbidity recorded" row (NA comorbidity) by stage ----
no_comorb_by_stage <- d_long %>%
  group_by(patient_id, ckd_stage) %>%
  summarise(has_any_comorb = any(!is.na(comorbidity) & comorbidity != ""), .groups = "drop") %>%
  filter(!has_any_comorb) %>%
  count(ckd_stage, name = "n") %>%
  left_join(stage_denoms, by = "ckd_stage") %>%
  mutate(
    pct  = ifelse(N_stage > 0, 100 * n / N_stage, NA_real_),
    cell = paste0(comma(n), " (", sprintf("%.1f", pct), "%)")
  )

no_comorb_row <- no_comorb_by_stage %>%
  select(ckd_stage, cell) %>%
  pivot_wider(names_from = ckd_stage, values_from = cell, values_fill = "0 (0.0%)") %>%
  mutate(
    comorbidity = "No comorbidity recorded",
    row_total = comma(sum(no_comorb_by_stage$n, na.rm = TRUE))
  ) %>%
  select(comorbidity, everything())

# ---- 6) Add COLUMN TOTALS row (TOTAL patients per stage; counts only) ----
stage_totals_row <- stage_denoms %>%
  transmute(ckd_stage, cell = comma(N_stage)) %>%
  pivot_wider(names_from = ckd_stage, values_from = cell) %>%
  mutate(
    comorbidity = "Total patients in stage",
    row_total = comma(sum(stage_denoms$N_stage, na.rm = TRUE))
  ) %>%
  select(comorbidity, everything())

# ---- 7) Bind everything together ----
comorb_table_final <- bind_rows(
  comorb_wide,
  no_comorb_row,
  stage_totals_row
)

# Optional: order by row_total (numeric) descending, keeping totals rows at bottom
# (If you want this, uncomment below)
# comorb_table_final <- comorb_table_final %>%
#   mutate(row_total_num = as.numeric(gsub(",", "", row_total))) %>%
#   arrange(desc(row_total_num)) %>%
#   select(-row_total_num)

# View result
comorb_table_final





##############################################################################################################################
##############################################################################################################################
##############################################################################################################################
######################### GROUPING COMORBIDITIES BY BNO CODES  ###############################################################
##############################################################################################################################

## ============================================================
## Descriptives of BNO major disease groups (Hungarian labels)
## Table: comorbidity_data
## Columns needed: diagnosis_code, patient_id, disease_name
## Grouping based on ICD-10 / BNO chapter ranges supplied by user
## ============================================================

library(dplyr)
library(stringr)
library(tidyr)

# ------------------------------------------------------------
# 1) Clean diagnosis codes and extract ICD/BNO components
# ------------------------------------------------------------
comorbidity_data$patient_id = as.character(comorbidity_data$patient_id)

comorbidity_data_filtered <- comorbidity_data %>%
  mutate(patient_id = as.character(patient_id)) %>%
  semi_join(
    pbst_outcome_final %>% select(patient_id) %>% mutate(patient_id = as.character(patient_id)),
    by = "patient_id"
  )

comorbidity_bno <- comorbidity_data_filtered %>%
  mutate(
    patient_id = as.character(patient_id),
    diagnosis_code = str_to_upper(str_trim(as.character(diagnosis_code))),
    disease_name = as.character(disease_name),
    
    # Keep only the core ICD-like code pattern: letter + 2 digits (e.g. I10, N18)
    code3 = str_extract(diagnosis_code, "^[A-Z][0-9]{2}"),
    code_letter = str_extract(code3, "^[A-Z]"),
    code_num = suppressWarnings(as.integer(str_extract(code3, "[0-9]{2}")))
  )

# Quick check
table(is.na(comorbidity_bno$code3))

# ------------------------------------------------------------
# 2) Assign BNO major group based on the provided ranges
# ------------------------------------------------------------
comorbidity_bno <- comorbidity_bno %>%
  mutate(
    bno_group_no = case_when(
      code_letter %in% c("A", "B") ~ "01",
      code_letter == "C" ~ "02",
      code_letter == "D" & !is.na(code_num) & code_num <= 48 ~ "02",
      code_letter == "D" & !is.na(code_num) & code_num >= 50 ~ "03",
      code_letter == "E" ~ "04",
      code_letter == "F" ~ "05",
      code_letter == "G" ~ "06",
      code_letter == "H" & !is.na(code_num) & code_num <= 59 ~ "07",
      code_letter == "H" & !is.na(code_num) & code_num >= 60 ~ "08",
      code_letter == "I" ~ "09",
      code_letter == "J" ~ "10",
      code_letter == "K" ~ "11",
      code_letter == "L" ~ "12",
      code_letter == "M" ~ "13",
      code_letter == "N" ~ "14",
      code_letter == "O" ~ "15",
      code_letter == "P" ~ "16",
      code_letter == "Q" ~ "17",
      code_letter == "R" ~ "18",
      code_letter %in% c("S", "T") ~ "19",
      code_letter %in% c("V", "W", "X", "Y") ~ "20",
      code_letter == "Z" ~ "21",
      code_letter == "U" ~ "22",
      TRUE ~ NA_character_
    ),
    bno_group_hu = case_when(
      bno_group_no == "01" ~ "Fertőző és parazitás betegségek",
      bno_group_no == "02" ~ "Daganatok",
      bno_group_no == "03" ~ "A vér és a vérképző szervek betegségei és az immunrendszert érintő bizonyos rendellenességek",
      bno_group_no == "04" ~ "Endokrin, táplálkozási és anyagcsere betegségek",
      bno_group_no == "05" ~ "Mentális és viselkedészavarok",
      bno_group_no == "06" ~ "Az idegrendszer betegségei",
      bno_group_no == "07" ~ "A szem és függelékeinek betegségei",
      bno_group_no == "08" ~ "A fül és a csecsnyúlvány megbetegedései",
      bno_group_no == "09" ~ "A keringési rendszer betegségei",
      bno_group_no == "10" ~ "A légzőrendszer betegségei",
      bno_group_no == "11" ~ "Az emésztőrendszer betegségei",
      bno_group_no == "12" ~ "A bőr és bőralatti szövet betegségei",
      bno_group_no == "13" ~ "A csont-izomrendszer és kötőszövet betegségei",
      bno_group_no == "14" ~ "Az urogenitális rendszer megbetegedései",
      bno_group_no == "15" ~ "Terhesség, szülés és a gyermekágy",
      bno_group_no == "16" ~ "A perinatális szakban keletkező bizonyos állapotok",
      bno_group_no == "17" ~ "Veleszületett rendellenességek, deformitások és kromoszómaabnormitások",
      bno_group_no == "18" ~ "Máshova nem osztályozott panaszok, tünetek és kóros klinikai és laboratóriumi leletek",
      bno_group_no == "19" ~ "Sérülés, mérgezés és külső okok bizonyos egyéb következményei",
      bno_group_no == "20" ~ "A morbiditás és mortalitás külső okai",
      bno_group_no == "21" ~ "Az egészségi állapotot és egészségügyi szolgálatokkal való kapcsolatot befolyásoló tényezők",
      bno_group_no == "22" ~ "Speciális kódok",
      TRUE ~ NA_character_
    ),
    bno_group_label = case_when(
      bno_group_no == "01" ~ "BNO-10-01",
      bno_group_no == "02" ~ "BNO-10-02",
      bno_group_no == "03" ~ "BNO-10-03",
      bno_group_no == "04" ~ "BNO-10-04",
      bno_group_no == "05" ~ "BNO-10-05",
      bno_group_no == "06" ~ "BNO-10-06",
      bno_group_no == "07" ~ "BNO-10-07",
      bno_group_no == "08" ~ "BNO-10-08",
      bno_group_no == "09" ~ "BNO-10-09",
      bno_group_no == "10" ~ "BNO-10-10",
      bno_group_no == "11" ~ "BNO-10-11",
      bno_group_no == "12" ~ "BNO-10-12",
      bno_group_no == "13" ~ "BNO-10-13",
      bno_group_no == "14" ~ "BNO-10-14",
      bno_group_no == "15" ~ "BNO-10-15",
      bno_group_no == "16" ~ "BNO-10-16",
      bno_group_no == "17" ~ "BNO-10-17",
      bno_group_no == "18" ~ "BNO-10-18",
      bno_group_no == "19" ~ "BNO-10-19",
      bno_group_no == "20" ~ "BNO-10-20",
      bno_group_no == "21" ~ "BNO-10-21",
      bno_group_no == "22" ~ "BNO-10-22",
      TRUE ~ NA_character_
    )
  )

# ------------------------------------------------------------
# 3) Number of BNO groups present in your data
# ------------------------------------------------------------
n_bno_groups <- comorbidity_bno %>%
  filter(!is.na(bno_group_no)) %>%
  summarise(n_groups = n_distinct(bno_group_no))

n_bno_groups

# ------------------------------------------------------------
# 4) Main descriptive summary by BNO major group
# ------------------------------------------------------------
bno_group_summary <- comorbidity_bno %>%
  filter(!is.na(bno_group_no)) %>%
  group_by(bno_group_no, bno_group_label, bno_group_hu) %>%
  summarise(
    n_rows = n(),                               # total diagnosis rows
    n_patients = n_distinct(patient_id),       # unique patients
    n_diseases = n_distinct(disease_name),     # unique disease names
    n_codes = n_distinct(code3),               # unique 3-character BNO codes
    .groups = "drop"
  ) %>%
  arrange(bno_group_no)

bno_group_summary

# ------------------------------------------------------------
# 5) Add percentages
# ------------------------------------------------------------
total_rows <- nrow(comorbidity_bno)
total_patients <- n_distinct(comorbidity_bno$patient_id)

bno_group_summary <- bno_group_summary %>%
  mutate(
    pct_rows = round(100 * n_rows / total_rows, 1),
    pct_patients = round(100 * n_patients / total_patients, 1)
  )

bno_group_summary

# ------------------------------------------------------------
# 6) Optional: show example diseases within each BNO group
# ------------------------------------------------------------
bno_group_examples <- comorbidity_bno %>%
  filter(!is.na(bno_group_no), !is.na(disease_name)) %>%
  distinct(bno_group_no, disease_name) %>%
  group_by(bno_group_no) %>%
  summarise(
    example_diseases = paste(head(sort(disease_name), 10), collapse = "; "),
    .groups = "drop"
  )

bno_group_descriptive <- bno_group_summary %>%
  left_join(bno_group_examples, by = "bno_group_no")

bno_group_descriptive

# ------------------------------------------------------------
# 7) Optional: table of unmatched / unclassifiable codes
# ------------------------------------------------------------
unmatched_codes <- comorbidity_bno %>%
  filter(is.na(bno_group_no)) %>%
  count(diagnosis_code, sort = TRUE)

unmatched_codes

# ------------------------------------------------------------
# 8) Optional: export
# ------------------------------------------------------------
write.csv(bno_group_descriptive,
          file.path(PATH_TABLES, "bno_major_group_descriptive_hu.csv"),
          row.names = FALSE)

write.csv(unmatched_codes,
          file.path(PATH_TABLES, "bno_unmatched_codes.csv"),
          row.names = FALSE)



## ------------------------------------------------------------
## Calculate first comorbidity diagnosis date per patient
## ------------------------------------------------------------

first_comorbidity_date <- comorbidity_data %>%
  mutate(
    patient_id = as.character(patient_id),
    diagnosis_date = as.Date(visit_start_date)
  ) %>%
  filter(!is.na(patient_id), !is.na(diagnosis_date)) %>%
  group_by(patient_id) %>%
  summarise(
    first_date = min(diagnosis_date),
    .groups = "drop"
  )

## ------------------------------------------------------------
## 1. Prepare comorbidity data with index date
## ------------------------------------------------------------

comorb_index <- pbst_outcome_final %>%
  select(patient_id, index_date) %>%
  mutate(patient_id = as.character(patient_id)) %>%
  left_join(first_comorbidity_date, by = "patient_id")


## ------------------------------------------------------------
## 2. Calculate time difference between diagnosis and index
## ------------------------------------------------------------

comorb_index <- comorb_index %>%
  mutate(
    first_date = as.Date(first_date),
    years_before_index = as.numeric(difftime(index_date, first_date, units = "days")) / 365.25
  )

comorb_index <- comorb_index %>%
  left_join(
    egfr_data_final %>%
      mutate(patient_id = as.character(patient_id)) %>%
      group_by(patient_id) %>%
      summarise(first_egfr_date = min(date), .groups = "drop"),
    by = "patient_id"
  ) %>%
  mutate(
    has_5yr_egfr_data = as.numeric(
      difftime(index_date, first_egfr_date, units = "days")
    ) / 365.25 >= 5,
    has_comorbidity = !is.na(first_date)
  )

final_data = left_join(pbst_outcome_final, comorb_index, by = "patient_id")

final_data$index_date.x = NULL

final_data = rename(final_data, index_date = index_date.y)

## ------------------------------------------------------------
## 3. Define lookback windows
## ------------------------------------------------------------

lookback_windows <- c(1, 3, 5, 7)

## ------------------------------------------------------------
## 4. Calculate number of patients with ≥1 diagnosis
## within each lookback window
## ------------------------------------------------------------

## ------------------------------------------------------------
## 5. Add total cohort size
## ------------------------------------------------------------

total_patients <- n_distinct(pbst_outcome_final$patient_id)

lookback_summary <- lapply(lookback_windows, function(w) {
  n_with_comorb <- comorb_index %>%
    filter(!is.na(years_before_index), years_before_index >= w) %>%
    summarise(n = n_distinct(patient_id)) %>%
    pull(n)

  n_no_comorb <- comorb_index %>%
    filter(!has_comorbidity, has_5yr_egfr_data == TRUE) %>%
    summarise(n = n_distinct(patient_id)) %>%
    pull(n)

  tibble(
    lookback_years        = w,
    n_with_comorbidity    = n_with_comorb,
    n_no_comorbidity      = n_no_comorb,
    n_patients_total      = n_with_comorb + n_no_comorb
  )
}) %>%
  bind_rows() %>%
  mutate(
    total_patients    = total_patients,
    pct_of_cohort     = round(100 * n_patients_total / total_patients, 1)
  ) %>%
  arrange(lookback_years)

lookback_summary






## ------------------------------------------------------------
## Categorise lookback time
## ------------------------------------------------------------

lookback_categories <- comorb_index %>%
  mutate(
    lookback_category = case_when(
      !has_comorbidity & has_5yr_egfr_data  ~ "No comorbidity (≥5yr eGFR data)",
      !has_comorbidity & !has_5yr_egfr_data ~ "No comorbidity (<5yr eGFR data)",
      years_before_index < 1                ~ "<1 year",
      years_before_index < 3                ~ "1–<3 years",
      years_before_index < 5                ~ "3–<5 years",
      years_before_index < 7                ~ "5–<7 years",
      TRUE                                  ~ "≥7 years"
    )
  )

## ------------------------------------------------------------
## Create descriptive table
## ------------------------------------------------------------

lookback_distribution <- lookback_categories %>%
  count(lookback_category, name = "n_patients") %>%
  mutate(
    total_patients = total_patients,
    pct_of_cohort = round(100 * n_patients / total_patients, 1)
  ) %>%
  arrange(match(
    lookback_category,
    c("<1 year", "1–<3 years", "3–<5 years", "5–<7 years", "≥7 years",
      "No comorbidity (≥5yr eGFR data)", "No comorbidity (<5yr eGFR data)")
  ))

lookback_distribution

lookback_distribution %>%
  mutate(
    n_patients = scales::comma(n_patients),
    total_patients = scales::comma(total_patients)
  )

length(which(!is.na(final_data$first_date)))



## ------------------------------------------------------------
## Ensure CKD stage is available
## ------------------------------------------------------------

comorb_index_stage <- comorb_index %>%
  left_join(
    pbst_outcome_final %>%
      select(patient_id, ckd_stage),
    by = "patient_id"
  )

## ------------------------------------------------------------
## Descriptive table
## ------------------------------------------------------------

na_firstdate_summary <- final_data %>%
  group_by(ckd_stage) %>%
  summarise(
    total_patients = n_distinct(patient_id),
    n_firstdate_na = sum(is.na(first_date)),
    pct_na = round(100 * n_firstdate_na / total_patients, 1),
    .groups = "drop"
  ) %>%
  arrange(ckd_stage)

na_firstdate_summary



## ------------------------------------------------------------
## Number of patients with NA first_date by CKD stage
## ------------------------------------------------------------

na_firstdate_by_stage <- final_data %>%
  group_by(ckd_stage) %>%
  summarise(
    total_patients = n_distinct(patient_id),
    n_firstdate_na = sum(is.na(first_date)),
    pct_na = round(100 * n_firstdate_na / total_patients, 1),
    .groups = "drop"
  ) %>%
  arrange(ckd_stage)


na_firstdate_by_stage


## ------------------------------------------------------------
## 1. Create lookback categories
## ------------------------------------------------------------

final_data <- final_data %>%
  mutate(
    lookback_category = case_when(
      is.na(first_date) ~ "No comorbidity",
      years_before_index < 1 ~ "<1 year",
      years_before_index >= 1 & years_before_index < 3 ~ "1–<3 years",
      years_before_index >= 3 & years_before_index < 5 ~ "3–<5 years",
      years_before_index >= 5 & years_before_index < 7 ~ "5–<7 years",
      years_before_index >= 7 ~ "≥7 years"
    )
  )


## ------------------------------------------------------------
## 2. Count patients by CKD stage and lookback category
## ------------------------------------------------------------

lookback_stage <- final_data %>%
  count(ckd_stage, lookback_category)

## ------------------------------------------------------------
## 3. Calculate percentages within CKD stage
## ------------------------------------------------------------

lookback_stage <- lookback_stage %>%
  group_by(ckd_stage) %>%
  mutate(
    stage_total = sum(n),
    pct = round(100 * n / stage_total, 1),
    cell = paste0(scales::comma(n), " (", pct, "%)")
  ) %>%
  ungroup()

## ------------------------------------------------------------
## 4. Convert to wide table
## ------------------------------------------------------------

lookback_stage_table <- lookback_stage %>%
  select(ckd_stage, lookback_category, cell) %>%
  pivot_wider(
    names_from = lookback_category,
    values_from = cell,
    values_fill = "0 (0%)"
  ) %>%
  arrange(ckd_stage)

lookback_stage_table


## ------------------------------------------------------------
## Final analysis table: patients with >=5 years of eGFR data
## prior to their CKD index date
## ------------------------------------------------------------

## Step 1: First eGFR date per patient
first_egfr_date <- egfr_data_final %>%
  mutate(
    patient_id = as.character(patient_id),
    date       = as.Date(date)
  ) %>%
  filter(!is.na(patient_id), !is.na(date)) %>%
  group_by(patient_id) %>%
  summarise(first_egfr_date = min(date), .groups = "drop")

## Step 2: Filter to patients with >=5 years of eGFR data before index date
pbst_5yr <- pbst_outcome_final %>%
  left_join(first_egfr_date, by = "patient_id") %>%
  filter(as.numeric(index_date - first_egfr_date) >= 5 * 365.25) %>%
  select(-first_egfr_date)

cat("\n=== pbst_5yr: patients with >=5yr eGFR data before index date ===\n")
cat(sprintf("Total patients:            %d\n", n_distinct(pbst_5yr$patient_id)))

n_with_any_comorb <- pbst_5yr %>%
  semi_join(
    comorbidity_bno %>%
      filter(!is.na(bno_group_no)) %>%
      distinct(patient_id),
    by = "patient_id"
  ) %>%
  n_distinct(.$patient_id)

cat(sprintf("With >=1 comorbidity:      %d\n", n_with_any_comorb))
cat(sprintf("With no comorbidity:       %d\n",
    n_distinct(pbst_5yr$patient_id) - n_with_any_comorb))
cat("=================================================================\n\n")

## Step 3: Join non-duplicate columns from comorbidity_bno
extra_cols <- setdiff(names(comorbidity_bno), names(pbst_5yr))

analysis_table_5yr <- pbst_5yr %>%
  left_join(
    comorbidity_bno %>% select(patient_id, all_of(extra_cols)),
    by = "patient_id"
  )

analysis_table_5yr

cat("\n=== analysis_table_5yr validation ===\n")
cat(sprintf("Total unique patients:              %d\n",
    n_distinct(analysis_table_5yr$patient_id)))
cat(sprintf("Patients with no bno_group_no:     %d\n",
    analysis_table_5yr %>%
      filter(is.na(bno_group_no)) %>%
      distinct(patient_id) %>%
      nrow()))
cat(sprintf("Patients with >=1 bno_group_no:    %d\n",
    analysis_table_5yr %>%
      filter(!is.na(bno_group_no)) %>%
      distinct(patient_id) %>%
      nrow()))
cat("=====================================\n\n")



##############################################################################################################
###### TABLE 3: COMORBIDITY PREVALENCE BY CKD STAGE — FINAL ANALYTIC COHORT (n = 14,353) ##################
##############################################################################################################

## Uses:
##   data_outcome_wide  — wide binary comorbidity flags (all patients, chronic only)
##   pbst_5yr           — the 14,353-patient final cohort with ckd_stage
##
## Strategy: restrict data_outcome_wide to the 14,353 patients in pbst_5yr,
## then compute n (%) per disease per CKD stage.

library(scales)

## 1. Restrict wide comorbidity table to final 14,353-patient cohort
## Explicitly select only binary flag columns (integer/logical, not date/character)
disease_flag_cols <- data_outcome_wide %>%
  select(-patient_id) %>%
  select(where(~ is.integer(.x) | is.logical(.x))) %>%
  names()

cat("Binary disease flag columns:", length(disease_flag_cols), "\n")
cat("First few:", paste(head(disease_flag_cols, 5), collapse = ", "), "\n")
cat("Last few:", paste(tail(disease_flag_cols, 5), collapse = ", "), "\n")
cohort_14353 <- pbst_5yr %>%
  select(patient_id, ckd_stage) %>%
  left_join(
    data_outcome_wide %>% select(patient_id, all_of(disease_flag_cols)),
    by = "patient_id"
  ) %>%
  mutate(across(all_of(disease_flag_cols), ~ replace_na(.x, 0L)))

cat(sprintf("Cohort for Table 3: %d patients\n", nrow(cohort_14353)))

## 2. Stage denominators
stage_denoms_t3 <- cohort_14353 %>%
  count(ckd_stage, name = "N_stage")
print(stage_denoms_t3)

## 3. Prevalence per disease per stage
disease_counts_t3 <- lapply(disease_flag_cols, function(d) {
  cohort_14353 %>%
    group_by(ckd_stage) %>%
    summarise(n_with = sum(.data[[d]], na.rm = TRUE), .groups = "drop") %>%
    left_join(stage_denoms_t3, by = "ckd_stage") %>%
    mutate(
      pct   = round(100 * n_with / N_stage, 1),
      cell  = paste0(comma(n_with), " (", pct, "%)")
    ) %>%
    select(ckd_stage, cell) %>%
    pivot_wider(names_from = ckd_stage, values_from = cell) %>%
    mutate(
      disease   = d,
      row_total = sum(cohort_14353[[d]], na.rm = TRUE)
    )
}) %>%
  bind_rows() %>%
  filter(row_total >= 100) %>%
  arrange(desc(row_total))

## 4. No-comorbidity row
no_comorb_t3 <- cohort_14353 %>%
  mutate(no_comorb = as.integer(
    rowSums(across(all_of(disease_flag_cols)), na.rm = TRUE) == 0)) %>%
  group_by(ckd_stage) %>%
  summarise(n_with = sum(no_comorb), .groups = "drop") %>%
  left_join(stage_denoms_t3, by = "ckd_stage") %>%
  mutate(pct  = round(100 * n_with / N_stage, 1),
         cell = paste0(comma(n_with), " (", pct, "%)")) %>%
  select(ckd_stage, cell) %>%
  pivot_wider(names_from = ckd_stage, values_from = cell) %>%
  mutate(disease   = "No comorbidity recorded",
         row_total = sum(
           rowSums(cohort_14353[, disease_flag_cols], na.rm = TRUE) == 0))

## 5. Total row
total_row_t3 <- stage_denoms_t3 %>%
  mutate(cell = comma(N_stage)) %>%
  select(ckd_stage, cell) %>%
  pivot_wider(names_from = ckd_stage, values_from = cell) %>%
  mutate(disease = "Total patients in stage", row_total = nrow(cohort_14353))

## 6. Combine
comorb_table_bystage_14353 <- bind_rows(
  disease_counts_t3,
  no_comorb_t3,
  total_row_t3
) %>%
  select(disease, `Stage 1`, `Stage 2`, `Stage 3`, `Stage 4`, `Stage 5`, row_total)

print(comorb_table_bystage_14353)
write.csv(comorb_table_bystage_14353,
          "Table3_comorbidity_by_CKD_stage_14353.csv",
          row.names = FALSE)
cat("Table 3 saved.\n")

# Check the row_total distribution before filtering
disease_counts_t3_unfiltered <- lapply(disease_flag_cols, function(d) {
  data.frame(
    disease   = d,
    row_total = sum(cohort_14353[[d]], na.rm = TRUE)
  )
}) %>%
  bind_rows() %>%
  arrange(desc(row_total))

print(tibble::as_tibble(disease_counts_t3_unfiltered), n = 60)

##############################################################################################################
###### TEABLE 1 FOR INCLUDED AND EXCLUDED PATIENT COHORTS ###################################################################################
##############################################################################################################

final_ids <- analysis_table_5yr %>%
  distinct(patient_id) %>%
  pull(patient_id)

# Drop existing final_cohort column (may be a factor from the cleaning script)
demog_full_cohort$final_cohort <- NULL

demog_full_cohort <- demog_full_cohort %>%
  mutate(
    final_cohort = ifelse(patient_id %in% final_ids, 1L, 0L)
  )

table(demog_full_cohort$final_cohort)

# Number of patients in final cohort
sum(demog_full_cohort$final_cohort == 1)

## Add first eGFR date to calculate age with
baseline_dates <- lab_data_precensored %>%
  group_by(patient_id) %>%
  summarise(
    baseline_date = min(observation_datetime),
    .groups = "drop"
  )



baseline_egfr <- lab_data_precensored %>%
  arrange(patient_id, observation_datetime) %>%
  group_by(patient_id) %>%
  summarise(
    baseline_date = first(observation_datetime),
    baseline_egfr = first(value_num_clean),
    .groups = "drop"
  )

library(lubridate)

# demog_data should contain: patient_id, birth_date (and optionally other vars)
demog_full_cohort <- demog_full_cohort %>%
  select(-any_of(c("baseline_egfr", "bl_date", "baseline_date"))) %>%
  mutate(
    patient_id   = as.character(patient_id),
    birth_date   = as.Date(birth_date),   # adjust format if needed
    final_cohort = ifelse(patient_id %in% final_ids, 1L, 0L)
  ) %>%
  left_join(
    baseline_egfr %>%
      mutate(
        patient_id    = as.character(patient_id),
        bl_date       = as.Date(baseline_date),
        baseline_egfr = as.numeric(baseline_egfr)
      ) %>%
      select(patient_id, bl_date, baseline_egfr),
    by = "patient_id"
  ) %>%
  mutate(
    # baseline age in years (recommended)
    age_baseline = as.numeric(interval(birth_date, bl_date) / years(1))
  )








##### Create Table 1

# --- Table 1: compare excluded vs final cohort ---
library(tableone)

# Optional but recommended: ensure types are correct
demog_full_cohort <- demog_full_cohort %>%
  mutate(
    final_cohort = factor(final_cohort, levels = c(0, 1), labels = c("Excluded", "Final cohort")),
    gender       = factor(gender),
    death_flag   = factor(death_flag)
  )

vars <- c("age_baseline", "gender", "death_flag","baseline_egfr")
factorVars <- c("gender", "death_flag")

tab1 <- CreateTableOne(
  vars       = vars,
  strata     = "final_cohort",
  data       = demog_full_cohort,
  factorVars = factorVars,
  addOverall = FALSE
)

# Print with:
# - p-values (Wilcoxon for nonnormal continuous by specifying nonnormal)
# - standardized mean differences (optional but useful)
print(
  tab1,
  nonnormal      = c("age_baseline","baseline_egfr"),
  test           = TRUE,
  showAllLevels  = TRUE,
  quote          = FALSE,
  noSpaces       = TRUE,
  smd            = TRUE
)

# If you want the table as a data.frame you can export:
tab1_df <- print(
  tab1,
  nonnormal     = "age_baseline",
  test          = TRUE,
  showAllLevels = TRUE,
  quote         = FALSE,
  noSpaces      = TRUE,
  smd           = TRUE,
  printToggle   = FALSE
) %>% as.data.frame()

tab1_df



###############################################################
###############################################################
###############################################################
# BLOOD PRESSURE CLEANING
# Input:  bp  (patient_id, observation_code, observation_description, result_value, ...)
# Output: bp_clean  (adds systolic and diastolic columns)
###############################################################

library(dplyr)
library(stringr)

bp = read.csv(path_bp)

## Filter to analytic cohort (analysis_table_5yr patients)
cohort_patient_ids <- analysis_table_5yr %>%
  distinct(patient_id) %>%
  pull(patient_id)
bp <- bp %>%
  mutate(patient_id = as.character(patient_id)) %>%
  filter(patient_id %in% cohort_patient_ids)

# --- Code classification ---

# observation_codes that record ONLY the diastolic value
diastolic_codes <- c("FKVDIA", "PORRD", "PORRD2", "W-DIA")

# observation_codes that record ONLY the systolic value
systolic_codes  <- c("FKVSYS", "PORRS", "PORRS2", "W-SYS")

# Non-mmHg fields: scores, flags, text, categorical – exclude entirely
exclude_codes <- c(
  "POVMH",    # measurement site (text)
  "POVMH2",   # measurement site (text)
  "W-NIBPSY", # EWS systolic score (0–3 points, not mmHg)
  "W-NIBPSC", # EWS systolic colour category
  "W-NIBPSR", # EWS systolic grade
  "NORMEMEL", # "normal with BP-raising medication" categorical flag
  "NLSEAV",   # ABCD2 score BP component (0 or 1 point)
  "NLPSVEM1", # BP quality/classification text
  "NLMON",    # BP and pulse monitoring note (text)
  "FKVEREL",  # BP deviation description (text)
  "B2DIMAGA", # hypertension diet recommendation
  "EMELKEDE", # elevated BP abnormal value flag
  "SZPMBEA4", # BP and frequency response note (text)
  "POVUX",    # repeat measurement prompt
  "POVUX2"    # repeat measurement prompt
)

# All remaining codes (generic "Vérnyomás" entries, ANKM01, ANKL01, etc.) are
# treated as "combined": result_value may be "SYS/DIA" or a single number

# --- Cleaning ---

bp_clean <- bp %>%
  mutate(
    val_raw   = str_trim(as.character(result_value)),
    
    # Detect "SYS/DIA" slash-separated format (e.g. "120/80")
    has_slash = str_detect(val_raw, "/"),
    
    # Extract both components from slash format using capturing groups
    # (avoids variable-length lookbehind unsupported by R's ICU regex engine)
    sys_slash = suppressWarnings(
      as.numeric(str_match(val_raw, "^([0-9]+)\\s*/")[, 2])),
    dia_slash = suppressWarnings(
      as.numeric(str_match(val_raw, "/\\s*([0-9]+)")[, 2])),
    
    # Single numeric value
    val_num   = suppressWarnings(as.numeric(val_raw)),
    
    # Classify each row's code
    code_type = case_when(
      observation_code %in% diastolic_codes ~ "diastolic",
      observation_code %in% systolic_codes  ~ "systolic",
      observation_code %in% exclude_codes   ~ "exclude",
      TRUE                                   ~ "combined"
    )
  ) %>%
  
  mutate(
    # ---- SYSTOLIC (plausible range: 70–250 mmHg) ----
    systolic = case_when(
      code_type == "exclude"   ~ NA_real_,
      code_type == "diastolic" ~ NA_real_,   # diastolic-only code → no systolic
      
      # Explicitly systolic code: single numeric value
      code_type == "systolic" & !has_slash &
        val_num >= 70 & val_num <= 250       ~ val_num,
      
      # Combined code, slash format: sys > dia and both plausible
      code_type == "combined" & has_slash &
        !is.na(sys_slash) & !is.na(dia_slash) &
        sys_slash > dia_slash &
        sys_slash >= 70 & sys_slash <= 250   ~ sys_slash,
      
      # Combined code, single value >= 100: likely systolic
      code_type == "combined" & !has_slash &
        val_num >= 100 & val_num <= 250      ~ val_num,
      
      # Values 70–99 from combined codes are ambiguous → left as NA
      TRUE ~ NA_real_
    ),
    
    # ---- DIASTOLIC (plausible range: 30–150 mmHg) ----
    diastolic = case_when(
      code_type == "exclude"  ~ NA_real_,
      code_type == "systolic" ~ NA_real_,   # systolic-only code → no diastolic
      
      # Explicitly diastolic code: single numeric value
      code_type == "diastolic" & !has_slash &
        val_num >= 30 & val_num <= 150      ~ val_num,
      
      # Combined code, slash format: sys > dia and both plausible
      code_type == "combined" & has_slash &
        !is.na(sys_slash) & !is.na(dia_slash) &
        sys_slash > dia_slash &
        dia_slash >= 30 & dia_slash <= 150  ~ dia_slash,
      
      # Combined code, single value < 70: likely diastolic
      code_type == "combined" & !has_slash &
        val_num >= 30 & val_num < 70        ~ val_num,
      
      # Values 70–99 from combined codes are ambiguous → left as NA
      TRUE ~ NA_real_
    )
  ) %>%
  
  # Drop rows where neither component could be determined
  filter(!is.na(systolic) | !is.na(diastolic)) %>%
  
  mutate(observation_date = as.Date(observation_datetime)) %>%
  dplyr::select(patient_id, observation_code, observation_description,
                result_value, observation_date, systolic, diastolic)

# Quick sanity check
cat("Rows in bp_clean:     ", nrow(bp_clean), "\n")
cat("Systolic non-NA:      ", sum(!is.na(bp_clean$systolic)),  "\n")
cat("Diastolic non-NA:     ", sum(!is.na(bp_clean$diastolic)), "\n")
cat("Both present:         ", sum(!is.na(bp_clean$systolic) & !is.na(bp_clean$diastolic)), "\n")

# Check for implausible pairs (systolic <= diastolic)
implausible <- bp_clean %>%
  filter(!is.na(systolic) & !is.na(diastolic) & systolic <= diastolic)
cat("Implausible pairs (sys <= dia):", nrow(implausible), "\n")





## ============================================================
## Confirmed nadir eGFR within 5-year pre-index window
## Methodology: lowest eGFR confirmed by a second measurement
##   within +-90 days and within 15 mL/min/1.73m² of candidate
##   Fallback: median of 3 lowest measurements if unconfirmed
## ============================================================

find_confirmed_nadir <- function(dates, egfrs,
                                 window_days   = 90,
                                 confirm_delta = 15) {
  
  # Require at least 2 measurements
  if (length(egfrs) < 2) {
    return(tibble(
      nadir_egfr        = min(egfrs, na.rm = TRUE),
      nadir_confirmed   = FALSE,
      nadir_method      = "single measurement only"
    ))
  }
  
  # Sort by eGFR ascending — lowest first
  ord      <- order(egfrs)
  egfrs_s  <- egfrs[ord]
  dates_s  <- dates[ord]
  
  for (i in seq_along(egfrs_s)) {
    candidate_egfr <- egfrs_s[i]
    candidate_date <- dates_s[i]
    
    # Find all other measurements within +-90 days
    day_diff <- abs(as.numeric(difftime(dates, candidate_date, units = "days")))
    in_window <- day_diff <= window_days & seq_along(egfrs) != ord[i]   # exclude the candidate itself, not equal values
    
    if (!any(in_window)) next
    
    # Check if any within-window measurement is within 15 mL/min
    confirming_egfrs <- egfrs[in_window]
    confirmed <- any(abs(confirming_egfrs - candidate_egfr) <= confirm_delta)
    
    if (confirmed) {
      # Use mean of candidate and closest confirming measurement
      closest_idx    <- which(in_window)[which.min(
        abs(confirming_egfrs - candidate_egfr))]
      nadir_val      <- mean(c(candidate_egfr, egfrs[closest_idx]))
      return(tibble(
        nadir_egfr      = round(nadir_val, 2),
        nadir_confirmed = TRUE,
        nadir_method    = "confirmed nadir (mean of candidate + confirming)"
      ))
    }
  }
  
  # Fallback: median of 3 lowest values
  n_low     <- min(3, length(egfrs))
  low_vals  <- sort(egfrs)[seq_len(n_low)]
  return(tibble(
    nadir_egfr      = round(median(low_vals), 2),
    nadir_confirmed = FALSE,
    nadir_method    = paste0("fallback: median of ", n_low, " lowest values")
  ))
}

## ============================================================
## Apply to all patients in the study window (not restricted until index date)
## Requires: egfr_data_final (patient_id, date, egfr)
##           analysis_table_5yr (patient_id, index_date)
## ============================================================

patient_index_nadir <- analysis_table_5yr %>%
  select(patient_id, index_date) %>%
  mutate(patient_id = as.character(patient_id)) %>%
  distinct(patient_id, index_date) %>%
  filter(!is.na(index_date)) %>%
  mutate(
    window_start = index_date - years(5),
    window_end   = index_date
  )

nadir_results <- egfr_data_final %>%
  mutate(patient_id = as.character(patient_id)) %>%
  inner_join(patient_index_nadir, by = "patient_id") %>%
  filter(date >= window_start, date < window_end) %>%
  group_by(patient_id) %>%
  group_modify(~ find_confirmed_nadir(
    dates  = .x$date,
    egfrs  = .x$egfr
  )) %>%
  ungroup()

## Confirmation rate summary
cat("\n=== Confirmed nadir eGFR summary ===\n")
cat(sprintf("Total patients:          %d\n", nrow(nadir_results)))
cat(sprintf("Confirmed nadirs:        %d (%.1f%%)\n",
            sum(nadir_results$nadir_confirmed),
            100 * mean(nadir_results$nadir_confirmed)))
cat(sprintf("Fallback (unconfirmed):  %d (%.1f%%)\n",
            sum(!nadir_results$nadir_confirmed),
            100 * mean(!nadir_results$nadir_confirmed)))
print(summary(nadir_results$nadir_egfr))
cat("Method breakdown:\n")
print(table(nadir_results$nadir_method))



## Add to analysis_table_5yr
analysis_table_5yr <- analysis_table_5yr %>%
  left_join(
    nadir_results %>%
      select(patient_id, nadir_egfr, nadir_confirmed, nadir_method),
    by = "patient_id"
  )

cat(sprintf("\nnadir_egfr added to analysis_table_5yr\n"))
cat(sprintf("Missing nadir values: %d\n",
            sum(is.na(analysis_table_5yr$nadir_egfr))))

write.csv(nadir_results,
          file.path(PATH_TABLES, "nadir_results.csv"),
          row.names = FALSE)

## ============================================================
## Confirmed baseline eGFR
## Definition: mean of all eGFR measurements within the first
##   6 months of the 5-year pre-index observation window
##   (i.e. from window_start to window_start + 6 months)
##
## Fallback: if no measurements exist in the first 6 months,
##   use the single earliest measurement in the window with a
##   flag indicating fallback status.
##
## Requires:
##   egfr_data_final  — patient_id, date, egfr
##   analysis_table_5yr — patient_id, index_date (one row per patient
##                        after deduplication)
## ============================================================

library(dplyr)
library(lubridate)

## Step 1 — Get unique patient-index_date pairs from analysis_table_5yr
patient_index <- analysis_table_5yr %>%
  select(patient_id, index_date) %>%
  mutate(patient_id = as.character(patient_id)) %>%
  distinct(patient_id, index_date) %>%
  filter(!is.na(index_date)) %>%
  mutate(
    window_start = index_date - years(5),
    window_end   = index_date,
    baseline_end = window_start + months(6)
  )

cat(sprintf("Unique patients with valid index_date: %d\n",
            nrow(patient_index)))

## Step 2 — Restrict eGFR data to the 5-year pre-index window
egfr_window <- egfr_data_final %>%
  mutate(patient_id = as.character(patient_id)) %>%
  inner_join(patient_index, by = "patient_id") %>%
  filter(
    date >= window_start,
    date <= window_end
  ) %>%
  arrange(patient_id, date)

cat(sprintf("Patients with >=1 measurement in 5yr window: %d\n",
            n_distinct(egfr_window$patient_id)))

## Step 3 — Primary: mean of measurements in first 6 months of window
baseline_primary <- egfr_window %>%
  filter(date <= baseline_end) %>%
  group_by(patient_id) %>%
  summarise(
    baseline_egfr         = round(mean(egfr, na.rm = TRUE), 2),
    baseline_n_meas       = n(),
    baseline_date_first   = min(date),
    baseline_date_last    = max(date),
    baseline_egfr_min     = round(min(egfr, na.rm = TRUE), 2),
    baseline_egfr_max     = round(max(egfr, na.rm = TRUE), 2),
    baseline_egfr_sd      = round(sd(egfr, na.rm = TRUE), 2),
    baseline_method       = "mean of first 6-month window",
    baseline_confirmed    = TRUE,
    .groups = "drop"
  )

cat(sprintf("Patients with primary baseline (>=1 meas in first 6mo): %d\n",
            nrow(baseline_primary)))

## Step 4 — Fallback: earliest single measurement for patients
##           with no measurements in the first 6 months
patients_needing_fallback <- patient_index %>%
  filter(!patient_id %in% baseline_primary$patient_id) %>%
  pull(patient_id)

cat(sprintf("Patients requiring fallback:                           %d\n",
            length(patients_needing_fallback)))

baseline_fallback <- egfr_window %>%
  filter(patient_id %in% patients_needing_fallback) %>%
  arrange(patient_id, date) %>%
  group_by(patient_id) %>%
  slice(1) %>%   # earliest measurement in the window
  summarise(
    baseline_egfr         = round(egfr, 2),
    baseline_n_meas       = 1L,
    baseline_date_first   = date,
    baseline_date_last    = date,
    baseline_egfr_min     = round(egfr, 2),
    baseline_egfr_max     = round(egfr, 2),
    baseline_egfr_sd      = NA_real_,
    baseline_method       = "fallback: earliest single measurement",
    baseline_confirmed    = FALSE,
    .groups = "drop"
  )

cat(sprintf("Patients with fallback baseline:                       %d\n",
            nrow(baseline_fallback)))

## Step 5 — Combine primary and fallback
baseline_egfr_table <- bind_rows(baseline_primary, baseline_fallback) %>%
  arrange(patient_id)

## Step 6 — Patients in analysis_table_5yr with no eGFR in window at all
n_no_egfr <- n_distinct(patient_index$patient_id) -
  n_distinct(baseline_egfr_table$patient_id)
cat(sprintf("Patients with no eGFR in 5yr window (NA baseline): %d\n",
            n_no_egfr))

## Step 7 — Validation summary
cat("\n=== Baseline eGFR summary ===\n")
cat(sprintf("Total patients with baseline eGFR: %d\n",
            nrow(baseline_egfr_table)))
cat(sprintf("Primary (6-month mean):            %d (%.1f%%)\n",
            sum(baseline_egfr_table$baseline_confirmed),
            100 * mean(baseline_egfr_table$baseline_confirmed)))
cat(sprintf("Fallback (earliest single):        %d (%.1f%%)\n",
            sum(!baseline_egfr_table$baseline_confirmed),
            100 * mean(!baseline_egfr_table$baseline_confirmed)))

cat("\nBaseline eGFR distribution:\n")
print(summary(baseline_egfr_table$baseline_egfr))

cat("\nNumber of measurements contributing to baseline:\n")
print(summary(baseline_egfr_table$baseline_n_meas))

cat("\nMethod breakdown:\n")
print(table(baseline_egfr_table$baseline_method))

## Step 8 — Add to analysis_table_5yr
analysis_table_5yr <- analysis_table_5yr %>%
  mutate(patient_id = as.character(patient_id)) %>%
  left_join(
    baseline_egfr_table %>%
      select(patient_id, baseline_egfr, baseline_n_meas,
             baseline_date_first, baseline_confirmed, baseline_method),
    by = "patient_id"
  )

cat(sprintf("\nbaseline_egfr added to analysis_table_5yr\n"))
cat(sprintf("Missing baseline_egfr values: %d\n",
            sum(is.na(analysis_table_5yr$baseline_egfr))))

## Step 9 — Save standalone baseline table
write.csv(baseline_egfr_table,
          file.path(PATH_TABLES, "baseline_egfr_table.csv"),
          row.names = FALSE)
cat("Saved: baseline_egfr_table.csv\n")

