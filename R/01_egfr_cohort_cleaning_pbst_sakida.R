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

library(dplyr)
library(stringr)
library(lubridate)
library(tidyr)
library(ggplot2)
library(purrr)
library(readxl)
library(tableone)
library(patchwork)


##==============================================================
## LAB DATA CLEANING
##==============================================================

# Read the lab data
lab_data1 = read.csv(path_lab1)
lab_data2 = read.csv(path_lab2)

lab_data = rbind(lab_data1, lab_data2)

remove(lab_data1, lab_data2)


# Include rows with CKD relevant lab results
keep_codes <- c("KKEGFR", "KKBGFRE")
lab_data <- lab_data[lab_data$observation_code %in% keep_codes, ]

#Convert variable types
lab_data$patient_id = as.character(lab_data$patient_id)
lab_data$visit_id = as.character(lab_data$visit_id)

lab_data$admission_datetime = as.Date(lab_data$admission_datetime)
lab_data$result_update_ts = as.Date(lab_data$result_update_ts)
lab_data$observation_datetime = as.Date(lab_data$observation_datetime)
lab_data$result_datetime = as.Date(lab_data$result_datetime)




##==============================================================
###### Exclude patients outside Komló, Pécs, Pécsávrad, Sellye, Siklós, Szentlőrinc
##==============================================================

# Capture initial patient count (before geographic filtering) for attrition table
n_initial <- length(unique(lab_data$patient_id))

location = read.csv(path_location)
city_jaras = read_xlsx(path_jaras_xlsx)

location = left_join(location, city_jaras, by = "city")

location <- location %>%
  mutate(jaras = ifelse(str_detect(city, "Pécs"), "Pécsi", jaras))

location_inc <- location %>%
  filter(jaras %in% c("Komlói", "Pécsi", "Pécsváradi", "Sellyei", "Siklósi", "Szentlőrinci"))

patient_inc = as.data.frame(location_inc[,"org_patient_id"])
patient_inc = rename(patient_inc, patient_id = 'location_inc[, "org_patient_id"]')
patient_inc = unique(patient_inc)
patient_inc$patient_id = as.character(patient_inc$patient_id)

lab_data <- lab_data %>%
  semi_join(patient_inc, by = "patient_id")



# 123,613
length(unique(lab_data$patient_id))
n_after_geographic <- length(unique(lab_data$patient_id))
cat(sprintf("[COHORT] After geographic filter (Pécs catchment area): %d patients\n", n_after_geographic))

rm(location, location_inc, patient_inc, city_jaras)

## The result_value column includes values such as <2 and >90, so it cannot be converted to numeric
## These need to be parsed properly before classification

## Step 1 - Create a clean numeric column and a comparator column
lab_data <- lab_data %>%
  mutate(
    raw_value = result_value,

    # Extract inequality sign
    comparator = case_when(
      str_detect(result_value, "^>") ~ ">",
      str_detect(result_value, "^<") ~ "<",
      TRUE ~ "="
    ),

    # Extract numeric value
    value_num = as.numeric(str_extract(result_value, "\\d+\\.*\\d*"))
  )

## Remove rows with NA in the numeric result value columns
lab_data = lab_data[which(!is.na(lab_data$value_num)),]

## Number of unique patients: 116,366
n_after_numeric_egfr <- length(unique(lab_data$patient_id))
cat(sprintf("[COHORT] After parseable numeric eGFR filter: %d patients\n", n_after_numeric_egfr))

# Min date: 2014-01-02
min(lab_data$observation_datetime)
# Max date: 2025-07-01
max(lab_data$observation_datetime)


##==============================================================
## PROCEDURE DATA CLEANING
##==============================================================

# Transplant procedures csv
transplant <- read.csv(path_transplant, stringsAsFactors = FALSE)

# Dialysis procedures csv
dialysis <- read.csv(path_dialysis, stringsAsFactors = FALSE)

# Transplant dates
transplant <- transplant %>%
  mutate(procedure_datetime = as.Date(procedure_datetime, "%d/%m/%y")) %>%
  filter(!is.na(procedure_datetime)) %>%
  distinct(patient_id, procedure_datetime) %>%
  mutate(event_type = "transplant")

# Dialysis dates
dialysis <- dialysis %>%
  mutate(procedure_datetime = as.Date(procedure_datetime)) %>%
  filter(!is.na(procedure_datetime)) %>%
  distinct(patient_id, procedure_datetime) %>%
  mutate(event_type = "dialysis")

# Combine all events in one table
procedure_all <- bind_rows(transplant, dialysis)

# Earliest KRT event per patient (dialysis OR transplant)
first_krt <- procedure_all %>%
  group_by(patient_id) %>%
  summarise(
    first_krt_date = min(procedure_datetime, na.rm = TRUE),
    first_krt_type = event_type[which.min(procedure_datetime)],
    .groups = "drop"
  )

first_krt$patient_id = as.character(first_krt$patient_id)

# Sanity check
summary(first_krt$first_krt_date)

# Join KRT dates to the lab data
lab_data_krt <- lab_data %>%
  left_join(first_krt, by = "patient_id")

# Censor eGFR values after first KRT
lab_data_precensored <- lab_data_krt %>%
  filter(
    is.na(first_krt_date) |                # keep all labs if no KRT
      observation_datetime <= first_krt_date # keep labs up to KRT
  )

# Check that no post-KRT labs remain
check_post_krt <- lab_data_precensored %>%
  filter(!is.na(first_krt_date), !is.na(observation_datetime)) %>%
  summarise(
    any_after_krt = any(observation_datetime > first_krt_date, na.rm = TRUE),
    n_after_krt   = sum(observation_datetime > first_krt_date, na.rm = TRUE),
    n_checked     = n()
  )

check_post_krt

## 116,243
n_after_krt_censor <- length(unique(lab_data_precensored$patient_id))
cat(sprintf("[COHORT] After KRT censoring: %d patients\n", n_after_krt_censor))

rm(lab_data_krt, check_post_krt, transplant, dialysis, procedure_all, first_krt)


##==============================================================
## ADD PATIENT DEMOGRAPHICS TO THE DATA
##==============================================================

demog = read.csv(path_demog1)
demog2 = read.csv(path_demog2)

demog_data = rbind(demog, demog2)
demog_data = unique(demog_data)

rm(demog, demog2)

lab_data_precensored <- lab_data_precensored %>%
  mutate(patient_id = as.character(patient_id))

demog_data <- demog_data %>%
  mutate(patient_id = as.character(patient_id))

# Create patient-level demographic table
demog_full_cohort <- lab_data_precensored %>%
  distinct(patient_id) %>%                    # one row per patient
  left_join(
    demog_data %>%
      select(
        patient_id,
        birth_date,
        gender,
        death_flag,
        death_datetime
      ),
    by = "patient_id"
  )

rm(demog_data)

# Quick sanity checks
nrow(demog_full_cohort)
length(unique(demog_full_cohort$patient_id))
length(unique(lab_data_precensored$patient_id))
summary(demog_full_cohort)


##==============================================================
## eGFR PLAUSIBILITY FILTER
##==============================================================

# Exclude rows with implausible lab results
lab_data_precensored <- lab_data_precensored %>%
  mutate(value_num_clean =
           case_when(
             # eGFR: keep 0<value<=120
             observation_code %in% c("KKEGFR", "KKBGFRE") &
               (value_num <= 0 | value_num > 120) ~ NA_real_,

             TRUE ~ value_num
           )
  ) %>%
  # Remove rows where cleaned numeric value is NA
  filter(!is.na(value_num_clean))

# Number of unique patients: 116,216
n_after_plausibility <- length(unique(lab_data_precensored$patient_id))
cat(sprintf("[COHORT] After eGFR plausibility filter (0 < eGFR <= 120): %d patients\n", n_after_plausibility))


##==============================================================
## FOLLOW-UP BASED ON eGFR VALUES
##==============================================================

unique_patient_3y <- lab_data_precensored %>%
  group_by(patient_id) %>%
  summarise(
    first_lab = min(observation_datetime, na.rm = TRUE),
    last_lab  = max(observation_datetime, na.rm = TRUE),
    fu_days   = as.numeric(difftime(last_lab, first_lab, units = "days")),
    fu_years  = fu_days / 365.25,
    n_labs    = n(),
    .groups   = "drop"
  )

## Basic summaries
print(summary(unique_patient_3y$fu_years))
print(quantile(unique_patient_3y$fu_years,
               probs = c(0, 0.10, 0.25, 0.5, 0.75, 0.90, 1),
               na.rm = TRUE))
print(summary(unique_patient_3y$n_labs))

## Categorise follow-up into useful bins
fu_cuts <- c(0, 1, 2, 3, 4, 5, 10, Inf)

fu_dist_all <- unique_patient_3y %>%
  mutate(
    fu_cat = cut(
      fu_years,
      breaks = fu_cuts,
      right = FALSE,
      labels = c("<1y", "1-<2y", "2-<3y", "3-<4y", "4-<5y", "5-<10y", ">=10y")
    )
  ) %>%
  count(fu_cat) %>%
  mutate(
    pct = 100 * n / sum(n)
  )

cat("\nDistribution of follow-up categories (ALL renal labs):\n")
print(fu_dist_all)


##  CREATE TABLE OF PATIENTS WITH >= 3 YEARS FOLLOW-UP
unique_patient_3y <- unique_patient_3y %>%
  filter(fu_years >= 3)

# Display summary
# 61,355
cat("Number of patients:", nrow(unique_patient_3y), "\n\n")
print(summary(unique_patient_3y$fu_years))
print(summary(unique_patient_3y$n_labs))

n_after_followup <- length(unique(unique_patient_3y$patient_id))
cat(sprintf("[COHORT] After >= 3 year follow-up filter: %d patients\n", n_after_followup))

# Optional: distribution categories
unique_patient_3y <- unique_patient_3y %>%
  mutate(
    fu_cat = cut(
      fu_years,
      breaks = c(3, 4, 5, 10, Inf),
      labels = c("3-<4y", "4-<5y", "5-<10y", ">=10y"),
      right = FALSE
    )
  )

fu_dist_3y <- unique_patient_3y %>%
  count(fu_cat) %>%
  mutate(pct = round(100 * n / sum(n), 2))

cat("\nDistribution of follow-up categories for >=3y subgroup:\n")
print(fu_dist_3y)

rm(fu_dist_all, fu_dist_3y)


##==============================================================
## EXCLUDE PATIENTS WITH >3 YEAR GAP BETWEEN MEASUREMENTS
## Gap is computed only within the qualifying window [first_lab, last_lab]
## to avoid penalising patients for measurements outside the PBST window.
##==============================================================

# Join first_lab and last_lab onto lab_data_precensored for qualifying patients only,
# filter to measurements within [first_lab, last_lab], then compute max gap
patient_gaps <- lab_data_precensored %>%
  inner_join(unique_patient_3y %>% select(patient_id, first_lab, last_lab), by = "patient_id") %>%
  filter(observation_datetime >= first_lab, observation_datetime <= last_lab) %>%
  arrange(patient_id, observation_datetime) %>%
  group_by(patient_id) %>%
  summarise(
    max_gap_days  = max(diff(as.numeric(observation_datetime)), na.rm = TRUE),
    max_gap_years = max_gap_days / 365.25,
    .groups = "drop"
  ) %>%
  filter(max_gap_years <= 3)

unique_patient_3y_nogaps <- unique_patient_3y %>%
  inner_join(patient_gaps %>% select(patient_id, max_gap_years), by = "patient_id")

n_after_gap <- length(unique(unique_patient_3y_nogaps$patient_id))
cat(sprintf("[COHORT] After gap filter (max gap <= 3 years within qualifying window): %d patients\n", n_after_gap))
cat(sprintf("[COHORT]   Removed at gap step: %d patients\n", n_after_followup - n_after_gap))

rm(patient_gaps)


##==============================================================
## SAKIDA ALGORITHM FOR AKI DETECTION
## Primary analysis: estimate chronic trajectory after excluding AKI episodes
## rather than excluding whole patients.
## Sensitivity analysis: fully exclude AKI patients (Option A) and compare
## comorbidity effect estimates.
##==============================================================

# ============================================================
# 1) Core SAKIDA peak/minimal detection (close Python translation)
# ============================================================

sakida_detect_ehr <- function(egfr, dates,
                              thr = 1.5,
                              min_seg_points = 3,
                              max_seg_days = 180,
                              min_aki_separation_days = 30) {
  # egfr: numeric vector sorted by dates
  # dates: Date vector, same length, sorted ascending
  stopifnot(length(egfr) == length(dates))

  n <- length(egfr)
  if (n < 2) {
    return(list(
      n_aki = 0L,
      aki_positions = integer(0),
      aki_onsets = as.Date(character()),
      peak_idx = integer(0),
      loc = integer(0),
      rate_of_change = numeric(0)
    ))
  }

  # Remove any non-finite egfr (just in case)
  ok <- is.finite(egfr) & !is.na(dates)
  egfr <- egfr[ok]
  dates <- dates[ok]
  n <- length(egfr)

  if (n < 2) {
    return(list(
      n_aki = 0L,
      aki_positions = integer(0),
      aki_onsets = as.Date(character()),
      peak_idx = integer(0),
      loc = integer(0),
      rate_of_change = numeric(0)
    ))
  }

  # ---- Python equivalent:
  # X = np.insert(np.diff(egfr), 0, 1)
  # B = np.insert(X, len(X), -1)
  X <- c(1, diff(egfr))
  B <- c(X, -1)

  # peak_indices = where(B[:-1]<=0 & B[1:]>=0)
  peak_idx <- which(B[1:(length(B)-1)] <= 0 & B[2:length(B)] >= 0)

  # ln = insert(peak_indices, 0, 0)
  # In R 1-based indexing: use 1 as the "start"
  loc <- c(1, peak_idx)

  # rate_of_change computed per segment i: median(segment)/egfr[loc[i+1]]
  roc <- rep(NA_real_, max(0, length(loc) - 1))
  seg_n <- rep(NA_integer_, length(roc))
  seg_days <- rep(NA_real_, length(roc))

  if (length(loc) >= 2) {
    for (i in seq_len(length(loc) - 1)) {
      s <- loc[i]
      e <- loc[i + 1]
      seg <- egfr[s:e]
      roc[i] <- median(seg, na.rm = TRUE) / egfr[e]
      seg_n[i] <- length(seg)
      seg_days[i] <- as.numeric(dates[e] - dates[s])
    }
  }

  # Candidate AKI based on SAKIDA threshold
  idx_thr <- which(roc > thr)

  # ============================================================
  # 2) EHR safeguards applied to candidates
  # ============================================================

  # Only keep candidates with enough points in segment
  idx_ok_n <- idx_thr[seg_n[idx_thr] >= min_seg_points]

  # Only keep candidates with segment duration <= max_seg_days
  idx_ok <- idx_ok_n[seg_days[idx_ok_n] <= max_seg_days]

  # Python: AKI_idx = idx + 1, then AKI onsets at loc[AKI_idx]
  aki_loc_index <- idx_ok + 1L
  aki_positions <- loc[aki_loc_index]  # positions in egfr vector
  aki_onsets <- dates[aki_positions]

  # De-duplicate AKI events that are too close together (optional)
  if (length(aki_onsets) > 1 && is.finite(min_aki_separation_days) && min_aki_separation_days > 0) {
    ord <- order(aki_onsets)
    aki_positions <- aki_positions[ord]
    aki_onsets <- aki_onsets[ord]

    keep <- rep(TRUE, length(aki_onsets))
    for (j in 2:length(aki_onsets)) {
      if (as.numeric(aki_onsets[j] - aki_onsets[j - 1]) < min_aki_separation_days) {
        keep[j] <- FALSE
      }
    }
    aki_positions <- aki_positions[keep]
    aki_onsets <- aki_onsets[keep]
  }

  list(
    n_aki = length(aki_onsets),
    aki_positions = aki_positions,
    aki_onsets = as.Date(aki_onsets),
    peak_idx = peak_idx,
    loc = loc,
    rate_of_change = roc
  )
}

# ============================================================
# 3) Patient-level wrapper: expects a data.frame for ONE patient
# ============================================================

detect_aki_patient_sakida_ehr <- function(d,
                                          date_col = "observation_datetime",
                                          egfr_col = "value_num_clean",
                                          thr = 1.5,
                                          min_seg_points = 3,
                                          max_seg_days = 180,
                                          min_aki_separation_days = 30) {

  d2 <- d %>%
    transmute(
      date = as.Date(.data[[date_col]]),
      egfr = as.numeric(.data[[egfr_col]])
    ) %>%
    filter(!is.na(date), !is.na(egfr), is.finite(egfr)) %>%
    arrange(date)

  # Collapse duplicate same-day measurements by median (common EHR safeguard)
  d2 <- d2 %>%
    group_by(date) %>%
    summarise(egfr = median(egfr, na.rm = TRUE), .groups = "drop") %>%
    arrange(date)

  if (nrow(d2) < 2) {
    return(tibble(
      n_aki = 0L,
      aki_onsets = list(as.Date(character())),
      first_aki_date = as.Date(NA)
    ))
  }

  res <- sakida_detect_ehr(
    egfr = d2$egfr,
    dates = d2$date,
    thr = thr,
    min_seg_points = min_seg_points,
    max_seg_days = max_seg_days,
    min_aki_separation_days = min_aki_separation_days
  )

  tibble(
    n_aki = res$n_aki,
    aki_onsets = list(res$aki_onsets),
    first_aki_date = if (res$n_aki > 0) res$aki_onsets[1] else as.Date(NA)
  )
}

# ============================================================
# 4) Restrict to qualifying measurement window before running SAKIDA.
#    AKI episodes outside the qualifying window would not affect the PBST
#    calculation and should not cause patient exclusion.
# ============================================================

lab_data_for_sakida <- lab_data_precensored %>%
  inner_join(
    unique_patient_3y_nogaps %>% select(patient_id, first_lab, last_lab),
    by = "patient_id"
  ) %>%
  filter(observation_datetime >= first_lab, observation_datetime <= last_lab)

# ---- Set parameters suitable for EHR ----
thr <- 1.5
min_seg_points <- 3
max_seg_days <- 180
min_aki_separation_days <- 30

aki_patient_summary <- lab_data_for_sakida %>%
  group_by(patient_id) %>%
  summarise(
    res = list(
      detect_aki_patient_sakida_ehr(
        pick(everything()),
        date_col = "observation_datetime",
        egfr_col = "value_num_clean",
        thr = thr,
        min_seg_points = min_seg_points,
        max_seg_days = max_seg_days,
        min_aki_separation_days = min_aki_separation_days
      )
    ),
    .groups = "drop"
  ) %>%
  unnest_wider(res) %>%
  mutate(any_aki = n_aki > 0)

# View counts
table(aki_patient_summary$any_aki)
summary(aki_patient_summary$n_aki)

# ============================================================
# 5) Exclude AKI patients for broken-stick modelling
# ============================================================

aki_ids <- aki_patient_summary %>%
  filter(any_aki == TRUE) %>%
  pull(patient_id)

unique_patient_3y_nogap_no_aki <- unique_patient_3y_nogaps %>%
  filter(!patient_id %in% aki_ids)

n_after_aki <- length(unique(unique_patient_3y_nogap_no_aki$patient_id))
cat(sprintf("[COHORT] After AKI exclusion: %d patients\n", n_after_aki))
cat(sprintf("[COHORT]   Removed at AKI step: %d patients\n", n_after_gap - n_after_aki))

rm(aki_patient_summary, aki_ids)


##==============================================================
## MINIMUM MEASUREMENT COUNT FILTER
## Require >= 5 unique eGFR measurement dates within the qualifying window.
## Patients with fewer measurements cannot produce a reliable PBST slope.
##==============================================================

meas_counts <- lab_data_for_sakida %>%
  semi_join(unique_patient_3y_nogap_no_aki, by = "patient_id") %>%
  distinct(patient_id, observation_datetime) %>%
  group_by(patient_id) %>%
  summarise(n_unique_dates = n(), .groups = "drop") %>%
  filter(n_unique_dates >= 5)

unique_patient_final_cohort <- unique_patient_3y_nogap_no_aki %>%
  semi_join(meas_counts, by = "patient_id")

n_after_minmeas <- length(unique(unique_patient_final_cohort$patient_id))
cat(sprintf("[COHORT] After >= 5 unique eGFR dates filter: %d patients\n", n_after_minmeas))
cat(sprintf("[COHORT]   Removed at minimum measurement step: %d patients\n", n_after_aki - n_after_minmeas))

rm(meas_counts, lab_data_for_sakida)


##==============================================================
## PROBABILISTIC BROKEN-STICK MODEL (PBST) FOR eGFR TRAJECTORIES
## — Single, final implementation (numerically stable, windowed)
## — window length = 3 years, window step = 0.5 years
## — Outputs 1 row per patient: expected_slope and pred_mean_egfr_last
##==============================================================

egfr_data_final <- lab_data_precensored %>%
  inner_join(
    unique_patient_final_cohort %>% select(patient_id, first_lab, last_lab),
    by = "patient_id"
  ) %>%
  filter(observation_datetime >= first_lab, observation_datetime <= last_lab) %>%
  mutate(
    date = as.Date(observation_datetime),
    egfr = as.numeric(value_num_clean)
  ) %>%
  filter(!is.na(patient_id), !is.na(date), !is.na(egfr), is.finite(egfr)) %>%
  # EHR safeguard: collapse multiple eGFRs on same day
  group_by(patient_id, date) %>%
  summarise(egfr = median(egfr, na.rm = TRUE), .groups = "drop") %>%
  arrange(patient_id, date)

cat(sprintf("[COHORT] egfr_data_final: %d patients, %d measurement rows\n",
            length(unique(egfr_data_final$patient_id)), nrow(egfr_data_final)))

# Capture last observed raw eGFR per patient for model validation (Fix 10)
egfr_last_raw <- egfr_data_final %>%
  arrange(patient_id, date) %>%
  group_by(patient_id) %>%
  summarise(
    last_raw_egfr = last(egfr),
    last_raw_date = last(date),
    .groups = "drop"
  )

## ----------------------------
## PBST parameters (paper)
## ----------------------------
L_years  <- 3           # window length
S_years  <- 0.5         # window step
sd_years <- L_years / 4 # smoothing width (0.75)

## ----------------------------
## pbst_patient_stable: fit PBST windows and return outcomes
##   expected_slope:       weighted mean annual eGFR change (mL/min/1.73m2/year)
##   pred_mean_egfr_last:  predicted mean eGFR at last observed timepoint
## ----------------------------
pbst_patient_stable <- function(d,
                                L_years = 3,
                                S_years = 0.5,
                                sd_years = 0.75,
                                min_pts_per_window = 3,
                                egfr_min = 0,
                                egfr_max = 120) {

  d <- d %>% arrange(date) %>%
    mutate(
      date = as.Date(date),
      egfr = as.numeric(egfr)
    ) %>%
    filter(!is.na(date), !is.na(egfr), is.finite(egfr))

  # Enforce same eGFR range used in cleaning
  d <- d %>% filter(egfr >= egfr_min, egfr <= egfr_max)

  # Ensure chronological order before extracting the last observed eGFR
  d <- d %>% arrange(date)

  if (nrow(d) < 2) {
    return(tibble(expected_slope = NA_real_, pred_mean_egfr_last = NA_real_))
  }

  t0 <- min(d$date)
  d <- d %>%
    mutate(t_years = as.numeric(difftime(date, t0, units = "days"))/365.25)

  t_min <- min(d$t_years)
  t_max <- max(d$t_years)

  if ((t_max - t_min) < L_years) {
    return(tibble(expected_slope = NA_real_, pred_mean_egfr_last = NA_real_))
  }

  win_starts <- seq(from = t_min, to = (t_max - L_years), by = S_years)
  # Anchor a final window at the last measurement so the series end is covered
  # (otherwise the last observation falls outside every window for most patients)
  if (t_max - L_years - max(win_starts) > 1e-8) {
    win_starts <- c(win_starts, t_max - L_years)
  }
  eps <- 1e-8   # tolerance for floating-point window bounds

  # Fit window models with centered time at window midpoint (numerically stable)
  win_models <- map_dfr(win_starts, function(ws) {
    we    <- ws + L_years
    w_mid <- (ws + we) / 2

    dw <- d %>% filter(t_years >= ws - eps, t_years <= we + eps)
    if (nrow(dw) < min_pts_per_window) return(NULL)

    # Windows where all measurements fall within 6 months cannot reliably
    # estimate an annual slope and are excluded.
    if (as.numeric(max(dw$t_years) - min(dw$t_years)) < 0.5) return(NULL)

    dw <- dw %>% mutate(t_c = t_years - w_mid)

    fit <- lm(egfr ~ t_c, data = dw)
    co  <- coef(fit)

    # Discard windows with physiologically implausible local slopes.
    # Local annual eGFR change beyond +-20 mL/min/1.73m2/year within a 3-year
    # window is considered a model artefact rather than genuine chronic
    # progression, consistent with the nephrology literature on CKD progression
    # rates.
    if (abs(unname(co["t_c"])) > 20) return(NULL)

    tibble(
      w_start   = ws,
      w_end     = we,
      w_mid     = w_mid,
      alpha_mid = unname(co["(Intercept)"]),  # predicted mean at window midpoint
      beta      = unname(co["t_c"])           # slope per year
    )
  })

  if (nrow(win_models) == 0) {
    return(tibble(expected_slope = NA_real_, pred_mean_egfr_last = NA_real_))
  }

  t_obs <- d$t_years

  # Compute posterior weights for each observed time point over surviving windows.
  # Weights are Gaussian-kernel-based, zeroed outside each window's bounds.
  # If a time point has no overlapping window coverage after the plausibility
  # filter, it receives NA weights and is excluded from all downstream
  # calculations. The dangerous fallback of equal-weighting all windows
  # (which caused large extrapolation errors in pred_mean_egfr_last) is removed.
  wmat <- sapply(t_obs, function(ti) {
    w <- dnorm(ti, mean = win_models$w_mid, sd = sd_years)
    w[ti < win_models$w_start - eps | ti > win_models$w_end + eps] <- 0

    if (sum(w) == 0) {
      # No window covers this time point after plausibility filtering.
      # Return NA weights — this time point will not contribute to slope
      # or prediction calculations.
      return(rep(NA_real_, nrow(win_models)))
    }
    w / sum(w)
  })
  # sapply() returns a plain vector when nrow(win_models) == 1 (each iteration
  # produces a scalar), which breaks apply() downstream. Force matrix shape.
  wmat <- matrix(wmat, nrow = nrow(win_models))

  # Expected slope — computed only over time points with valid window coverage.
  # Time points with NA weights (no covering window) are excluded.
  valid_cols <- apply(wmat, 2, function(w) all(!is.na(w)))

  if (!any(valid_cols)) {
    # No time point has valid window coverage — cannot estimate slope
    return(tibble(expected_slope = NA_real_, pred_mean_egfr_last = NA_real_))
  }

  slopes_t <- as.numeric(t(win_models$beta) %*% wmat[, valid_cols, drop = FALSE])

  # ── Predicted mean eGFR at last observed time point ──────────────────────────
  # The prediction uses the Gaussian-weighted average of local window predictions
  # at the last time point: mu_w(t) = alpha_mid_w + beta_w * (t - w_mid)
  #
  # Three cases are handled in order:
  #
  #   Case 1 — Last time point has valid Gaussian weights from covering windows:
  #            use the standard weighted prediction. This is the normal case.
  #
  #   Case 2 — Last time point falls outside all surviving windows (because the
  #            boundary window was removed by the |beta|>20 filter), but the
  #            nearest surviving window midpoint is within 1.5 years (half a
  #            window length). In this case, use the nearest window's local
  #            model to predict at the last time point. The Poh et al. (2017)
  #            paper explicitly states that boundary time points are dominated
  #            by the nearest window, so limited extrapolation is consistent
  #            with the published methodology.
  #
  #   Case 3 — The nearest surviving window is more than 1.5 years from the
  #            last time point. Extrapolation over this distance is unreliable
  #            and pred_mean_egfr_last is returned as NA.

  # ── Predicted mean eGFR at last observed time point ──────────────────────────
  # Following Poh et al. (2017) equation (7), pred_mean_egfr_last is the
  # model's smoothed estimate of eGFR at the last observed time point,
  # computed as the Gaussian-kernel-weighted average of local window
  # predictions: mu_w(t) = alpha_mid_w + beta_w * (t - w_mid).
  #
  # This is evaluated at the last OBSERVED time point, not a future forecast.
  # Two cases are handled:
  #
  #   Case 1 — The last observed time point is covered by at least one
  #            surviving window: use the standard weighted prediction.
  #            This is the normal case for most patients.
  #
  #   Case 2 — The last observed time point has no covering window because
  #            the boundary window was removed by the |beta|>20 plausibility
  #            filter. In this case, use the raw last observed eGFR value
  #            directly. This is conservative and clinically sensible: the
  #            most recent observed measurement is always the most direct
  #            estimate of kidney function at that time point, and is
  #            preferable to extrapolation or returning NA.

  last_t        <- t_obs[length(t_obs)]
  last_egfr_raw <- d$egfr[length(d$egfr)]   # raw last observed eGFR
  w_last        <- wmat[, ncol(wmat)]

  if (!all(is.na(w_last))) {
    # Case 1: standard weighted prediction from covering windows
    dt_last             <- last_t - win_models$w_mid
    mu_last             <- win_models$alpha_mid + win_models$beta * dt_last
    pred_mean_egfr_last <- sum(mu_last * w_last, na.rm = FALSE)
  } else {
    # Case 2: no covering window — use raw last observed eGFR
    pred_mean_egfr_last <- last_egfr_raw
  }

  # Clamp predicted eGFR to physiologically plausible range.
  # Values outside 0-120 cannot represent valid eGFR and indicate
  # residual model instability. These are set to NA rather than
  # clamped to a boundary value, to avoid artificially inflating
  # counts at the boundary stages in the CKD staging.
  if (!is.na(pred_mean_egfr_last) &&
      (pred_mean_egfr_last < 0 | pred_mean_egfr_last > 120)) {
    pred_mean_egfr_last <- NA_real_
  }

  tibble(
    expected_slope      = if (all(is.na(slopes_t))) NA_real_ else mean(slopes_t, na.rm = TRUE),
    pred_mean_egfr_last = pred_mean_egfr_last
  )
}

## Run PBST for ALL patients (returns 1 row/patient)
pbst_outcome_fixed <- egfr_data_final %>%
  group_by(patient_id) %>%
  summarise(
    res = list(pbst_patient_stable(
      cur_data(),
      L_years = L_years,
      S_years = S_years,
      sd_years = sd_years,
      min_pts_per_window = 3
    )),
    .groups = "drop"
  ) %>%
  unnest_wider(res)

summary(pbst_outcome_fixed$expected_slope)
summary(pbst_outcome_fixed$pred_mean_egfr_last)

cat("\n========== POST-FIX VALIDATION ==========\n")
cat(sprintf("expected_slope    — N valid: %d | N NA: %d | min: %.2f | max: %.2f\n",
  sum(!is.na(pbst_outcome_fixed$expected_slope)),
  sum( is.na(pbst_outcome_fixed$expected_slope)),
  min(pbst_outcome_fixed$expected_slope, na.rm = TRUE),
  max(pbst_outcome_fixed$expected_slope, na.rm = TRUE)))

cat(sprintf("pred_mean_egfr_last — N valid: %d | N NA: %d | min: %.2f | max: %.2f\n",
  sum(!is.na(pbst_outcome_fixed$pred_mean_egfr_last)),
  sum( is.na(pbst_outcome_fixed$pred_mean_egfr_last)),
  min(pbst_outcome_fixed$pred_mean_egfr_last, na.rm = TRUE),
  max(pbst_outcome_fixed$pred_mean_egfr_last, na.rm = TRUE)))

cat(sprintf("pred_mean_egfr_last outside 0-120: %d\n",
  sum(pbst_outcome_fixed$pred_mean_egfr_last < 0 |
      pbst_outcome_fixed$pred_mean_egfr_last > 120, na.rm = TRUE)))
cat("==========================================\n\n")


### # Quick test on a single patient to see window survival
test_patient <- egfr_data_final %>%
  filter(patient_id == egfr_data_final$patient_id[1])

# Join pred_mean_egfr_last back to egfr_data_final
na_check <- pbst_outcome_fixed %>%
  left_join(
    egfr_data_final %>%
      group_by(patient_id) %>%
      summarise(
        span_years = as.numeric(difftime(max(date), min(date), units="days"))/365.25,
        n_meas = n(),
        .groups = "drop"
      ),
    by = "patient_id"
  ) %>%
  mutate(pred_na = is.na(pred_mean_egfr_last))

# Summary by NA status
na_check %>%
  group_by(pred_na) %>%
  summarise(
    median_span = median(span_years, na.rm=TRUE),
    median_n_meas = median(n_meas, na.rm=TRUE),
    n = n()
  )

## ── Post-run validation: pred_mean_egfr_last plausibility ──────────────────
cat("\n========== pred_mean_egfr_last: post-fix validation ==========\n")
pred_vals <- pbst_outcome_fixed$pred_mean_egfr_last

cat(sprintf("  N non-missing:          %d\n",   sum(!is.na(pred_vals))))
cat(sprintf("  N missing (NA):         %d\n",   sum(is.na(pred_vals))))
cat(sprintf("  N below 0:              %d\n",   sum(pred_vals < 0,   na.rm = TRUE)))
cat(sprintf("  N above 120:            %d\n",   sum(pred_vals > 120, na.rm = TRUE)))
cat(sprintf("  Min:                    %.2f\n", min(pred_vals,  na.rm = TRUE)))
cat(sprintf("  1st percentile:         %.2f\n", quantile(pred_vals, 0.01, na.rm = TRUE)))
cat(sprintf("  Median:                 %.2f\n", median(pred_vals,   na.rm = TRUE)))
cat(sprintf("  Mean:                   %.2f\n", mean(pred_vals,     na.rm = TRUE)))
cat(sprintf("  99th percentile:        %.2f\n", quantile(pred_vals, 0.99, na.rm = TRUE)))
cat(sprintf("  Max:                    %.2f\n", max(pred_vals,  na.rm = TRUE)))
cat("==============================================================\n\n")

# Flag: how many patients still have implausible predicted eGFR
n_implausible_pred <- sum(pred_vals < 0 | pred_vals > 120, na.rm = TRUE)
if (n_implausible_pred > 0) {
  cat(sprintf("[WARNING] %d patients still have pred_mean_egfr_last outside 0-120.\n",
              n_implausible_pred))
  cat("These patients should be inspected — consider setting their pred_mean_egfr_last to NA.\n\n")
} else {
  cat("[OK] All non-missing pred_mean_egfr_last values are within the plausible 0-120 range.\n\n")
}

pbst_outcome_final <- pbst_outcome_fixed[!is.na(pbst_outcome_fixed$expected_slope), ]
rm(pbst_outcome_fixed)

n_after_pbst <- length(unique(pbst_outcome_final$patient_id))
cat(sprintf("[COHORT] After PBST (valid expected_slope): %d patients\n", n_after_pbst))

# How many are still outside plausible range?
pbst_outcome_final %>%
  summarise(
    n                    = n(),
    n_slope_abs_gt_50    = sum(abs(expected_slope) > 50, na.rm = TRUE),
    n_pred_outside_0_120 = sum(pred_mean_egfr_last < 0 | pred_mean_egfr_last > 120, na.rm = TRUE)
  )

# Inspect the worst offenders (if any remain)
pbst_outcome_final %>%
  filter(
    abs(expected_slope) > 50 |
      pred_mean_egfr_last < 0 | pred_mean_egfr_last > 120
  ) %>%
  arrange(desc(abs(expected_slope))) %>%
  head(50)


##==============================================================
## CAPPED SLOPE VARIABLE AND RISK / STAGE CATEGORISATION
##==============================================================

# Create capped slope variable for use in outcome models.
# Cap at +-15 mL/min/1.73m2/year — values beyond this threshold represent
# the extreme tail of physiologically plausible annual eGFR change and likely
# reflect model artefacts from sparse or irregular measurements rather than
# genuine chronic trajectories.
pbst_outcome_final <- pbst_outcome_final %>%
  mutate(
    expected_slope_capped = case_when(
      expected_slope < -15 ~ -15,
      expected_slope >  15 ~  15,
      TRUE ~ expected_slope
    )
  )

# Add CKD stage and risk category to the outcome table.
# slope_col: column used for risk stratification — use expected_slope_capped
#            to avoid assigning clinical risk labels based on artefactual slopes
# egfr_col:  column used for CKD staging — pred_mean_egfr_last (unchanged)
add_stage_and_risk_pbst <- function(df,
                                    slope_col = "expected_slope_capped",
                                    egfr_col  = "pred_mean_egfr_last") {
  df %>%
    mutate(
      slope_tmp = as.numeric(.data[[slope_col]]),
      egfr_tmp  = as.numeric(.data[[egfr_col]]),

      # ---- CLIP predicted eGFR to plausible range for staging only ----
      egfr_stage = pmin(pmax(egfr_tmp, 0), 120),

      # ---- CKD stage (KDIGO-consistent) ----
      ckd_stage = case_when(
        is.na(egfr_stage) ~ NA_character_,
        egfr_stage >= 90  ~ "Stage 1",
        egfr_stage >= 60  ~ "Stage 2",
        egfr_stage >= 30  ~ "Stage 3",
        egfr_stage >= 15  ~ "Stage 4",
        egfr_stage <  15  ~ "Stage 5"
      ),

      # ---- Risk stratification from capped PBST slope ----
      risk = case_when(
        is.na(slope_tmp)    ~ NA_character_,
        slope_tmp >= -1     ~ "Stable / no progression",
        slope_tmp >= -3     ~ "Slow progression",
        slope_tmp >= -5     ~ "Moderate progression",
        slope_tmp <  -5     ~ "Rapid progression"
      )
    ) %>%
    select(-slope_tmp, -egfr_tmp)
}

pbst_outcome_final <- add_stage_and_risk_pbst(
  pbst_outcome_final,
  slope_col = "expected_slope_capped",
  egfr_col  = "pred_mean_egfr_last"
)

sum(is.na(pbst_outcome_final$expected_slope))
sum(is.na(pbst_outcome_final$risk))
table(pbst_outcome_final$ckd_stage)
table(pbst_outcome_final$risk)


##==============================================================
## PREDICTED vs RAW LAST eGFR VALIDATION DIAGNOSTIC
##==============================================================

pbst_outcome_final <- pbst_outcome_final %>%
  left_join(egfr_last_raw, by = "patient_id") %>%
  mutate(
    pred_vs_raw_discrepancy = abs(pred_mean_egfr_last - last_raw_egfr)
  )

cat("\n========== pred_mean_egfr_last vs raw last eGFR ==========\n")
cat(sprintf("  N with discrepancy > 20 mL/min:  %d (%.1f%%)\n",
            sum(pbst_outcome_final$pred_vs_raw_discrepancy > 20, na.rm = TRUE),
            100 * mean(pbst_outcome_final$pred_vs_raw_discrepancy > 20, na.rm = TRUE)))
cat(sprintf("  N with discrepancy > 10 mL/min:  %d (%.1f%%)\n",
            sum(pbst_outcome_final$pred_vs_raw_discrepancy > 10, na.rm = TRUE),
            100 * mean(pbst_outcome_final$pred_vs_raw_discrepancy > 10, na.rm = TRUE)))
cat(sprintf("  Median discrepancy:               %.2f mL/min\n",
            median(pbst_outcome_final$pred_vs_raw_discrepancy, na.rm = TRUE)))
cat("===========================================================\n\n")

n_high_discrepancy   <- sum(pbst_outcome_final$pred_vs_raw_discrepancy > 20, na.rm = TRUE)
pct_high_discrepancy <- round(100 * n_high_discrepancy / nrow(pbst_outcome_final), 2)

rm(egfr_last_raw)


##==============================================================
###### TABLE 1 FOR INCLUDED AND EXCLUDED PATIENT COHORTS
##==============================================================

final_ids <- pbst_outcome_final %>%
  distinct(patient_id) %>%
  pull(patient_id)

demog_full_cohort <- demog_full_cohort %>%
  mutate(
    final_cohort = ifelse(patient_id %in% final_ids, 1L, 0L)
  )

table(demog_full_cohort$final_cohort)

# Number of patients in final cohort
sum(demog_full_cohort$final_cohort == 1)

baseline_egfr <- lab_data_precensored %>%
  arrange(patient_id, observation_datetime) %>%
  group_by(patient_id) %>%
  summarise(
    baseline_date = first(observation_datetime),
    baseline_egfr = first(value_num_clean),
    .groups = "drop"
  )

# demog_data should contain: patient_id, birth_date (and optionally other vars)
demog_full_cohort <- demog_full_cohort %>%
  mutate(
    patient_id = as.character(patient_id),
    birth_date = as.Date(birth_date)   # adjust format if needed
  ) %>%
  left_join(
    baseline_egfr %>%
      mutate(
        patient_id    = as.character(patient_id),
        baseline_date = as.Date(baseline_date)
      ),
    by = "patient_id"
  ) %>%
  mutate(
    # baseline age in years (recommended)
    age_baseline = as.numeric(interval(birth_date, baseline_date) / years(1))
  )

rm(baseline_egfr, final_ids)

###### Create Table 1

# --- Table 1: compare excluded vs final cohort ---

# Optional but recommended: ensure types are correct
demog_full_cohort <- demog_full_cohort %>%
  mutate(
    final_cohort = factor(final_cohort, levels = c(0, 1), labels = c("Excluded", "Final cohort")),
    gender       = factor(gender),
    death_flag   = factor(death_flag)
  )

vars       <- c("age_baseline", "gender", "death_flag", "baseline_egfr")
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
  nonnormal     = c("age_baseline", "baseline_egfr"),
  test          = TRUE,
  showAllLevels = TRUE,
  quote         = FALSE,
  noSpaces      = TRUE,
  smd           = TRUE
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


##==============================================================
###### QUALITY ASSESSMENT: expected_slope PLAUSIBILITY CHECK
##==============================================================

# ── 1. Descriptive summary of expected_slope ─────────────────────────────────

cat("\n========== expected_slope: distributional summary ==========\n")
slope_vals <- pbst_outcome_final$expected_slope

cat(sprintf("  N (non-missing): %d\n", sum(!is.na(slope_vals))))
cat(sprintf("  Mean   : %.4f\n", mean(slope_vals, na.rm = TRUE)))
cat(sprintf("  Median : %.4f\n", median(slope_vals, na.rm = TRUE)))
cat(sprintf("  SD     : %.4f\n", sd(slope_vals, na.rm = TRUE)))
cat(sprintf("  Min    : %.4f\n", min(slope_vals, na.rm = TRUE)))
cat(sprintf("  Max    : %.4f\n", max(slope_vals, na.rm = TRUE)))

pct_probs <- c(0.001, 0.01, 0.05, 0.25, 0.75, 0.95, 0.99, 0.999)
pct_vals  <- quantile(slope_vals, probs = pct_probs, na.rm = TRUE)

cat("\n  Percentiles:\n")
for (i in seq_along(pct_probs)) {
  cat(sprintf("    %6.1f%%  ->  %10.4f\n", pct_probs[i] * 100, pct_vals[i]))
}
cat("=============================================================\n\n")


# ── 2. Classify patients by slope plausibility ───────────────────────────────

pbst_outcome_final <- pbst_outcome_final %>%
  mutate(
    slope_flag = case_when(
      is.na(expected_slope)       ~ NA_character_,
      abs(expected_slope) <= 15   ~ "plausible",
      abs(expected_slope) <= 1000 ~ "extreme",
      TRUE                        ~ "implausible"
    ),
    slope_flag = factor(slope_flag, levels = c("plausible", "extreme", "implausible"))
  )

cat("========== slope_flag frequency table ==========\n")
flag_tbl <- pbst_outcome_final %>%
  filter(!is.na(slope_flag)) %>%
  count(slope_flag) %>%
  mutate(pct = round(100 * n / sum(n), 2))
print(flag_tbl)
cat("=================================================\n\n")


# ── 3. Identify implausible patients ─────────────────────────────────────────

implausible_patients <- pbst_outcome_final %>%
  filter(slope_flag == "implausible") %>%
  arrange(desc(abs(expected_slope)))

n_implausible <- nrow(implausible_patients)
cat(sprintf("Number of implausible patients (|slope| > 1000): %d\n\n", n_implausible))

if (n_implausible > 0) {

  implausible_egfr_history <- egfr_data_final %>%
    semi_join(implausible_patients, by = "patient_id") %>%
    arrange(patient_id, date)

  cat("Sample: first 20 implausible patients\n")
  print(head(implausible_patients, 20))

  # ── 4. Plot individual eGFR trajectories ─────────────────────────────────

  # Limit to 50 worst if needed
  patients_to_plot <- if (n_implausible > 50) {
    implausible_patients %>%
      slice_max(order_by = abs(expected_slope), n = 50)
  } else {
    implausible_patients
  }

  n_plot <- nrow(patients_to_plot)
  ncols  <- 4L
  nrows  <- ceiling(n_plot / ncols)

  plot_list <- map(patients_to_plot$patient_id, function(pid) {
    pt_data  <- egfr_data_final %>% filter(patient_id == pid) %>% arrange(date)
    pt_slope <- implausible_patients %>% filter(patient_id == pid) %>% pull(expected_slope)
    n_meas   <- nrow(pt_data)

    ggplot(pt_data, aes(x = date, y = egfr)) +
      geom_line(colour = "#E05C2A", linewidth = 0.5) +
      geom_point(colour = "#E05C2A", size = 1.2) +
      geom_hline(yintercept = 60, linetype = "dashed", colour = "steelblue", linewidth = 0.4) +
      geom_hline(yintercept = 90, linetype = "dotted", colour = "darkgreen", linewidth = 0.4) +
      labs(
        title = sprintf("Patient %s | n = %d | slope = %.1f", pid, n_meas, pt_slope),
        x     = "Date",
        y     = "eGFR"
      ) +
      theme_bw(base_size = 8) +
      theme(plot.title = element_text(size = 7))
  })

  combined_plot <- wrap_plots(plot_list, ncol = ncols)

  img_height <- 5 * nrows
  ggsave(
    filename  = file.path(PATH_FIGURES, "qc_implausible_slopes.png"),
    plot      = combined_plot,
    width     = 20,
    height    = img_height,
    dpi       = 200,
    limitsize = FALSE
  )
  cat(sprintf("Saved: qc_implausible_slopes.png  (%d cols x %d rows)\n\n", ncols, nrows))


  # ── 5. Diagnose likely causes ─────────────────────────────────────────────

  implausible_diagnostics <- egfr_data_final %>%
    semi_join(implausible_patients, by = "patient_id") %>%
    arrange(patient_id, date) %>%
    group_by(patient_id) %>%
    summarise(
      n_measurements  = n(),
      span_years      = as.numeric(difftime(max(date), min(date), units = "days")) / 365.25,
      egfr_min        = min(egfr, na.rm = TRUE),
      egfr_max        = max(egfr, na.rm = TRUE),
      max_step_change = if (n() >= 2) max(abs(diff(egfr)), na.rm = TRUE) else NA_real_,
      n_large_steps   = if (n() >= 2) sum(abs(diff(egfr)) > 30, na.rm = TRUE) else 0L,
      .groups = "drop"
    ) %>%
    left_join(implausible_patients %>% select(patient_id, expected_slope), by = "patient_id") %>%
    arrange(desc(abs(expected_slope)))

  cat("========== Per-patient diagnostics for implausible cases ==========\n")
  print(implausible_diagnostics)

  cat("\n========== Summary across all implausible patients ==========\n")
  diag_summary <- implausible_diagnostics %>%
    summarise(
      across(
        c(n_measurements, span_years, egfr_min, egfr_max, max_step_change, n_large_steps),
        list(
          median = ~median(.x, na.rm = TRUE),
          min    = ~min(.x, na.rm = TRUE),
          max    = ~max(.x, na.rm = TRUE)
        ),
        .names = "{.col}__{.fn}"
      )
    ) %>%
    tidyr::pivot_longer(everything(),
                        names_to  = c("variable", "stat"),
                        names_sep = "__") %>%
    tidyr::pivot_wider(names_from = stat, values_from = value)

  print(diag_summary)
  cat("=============================================================\n\n")

} else {
  cat("No implausible patients found — no trajectory plots or diagnostics needed.\n\n")
}


# ── 6. Slope distribution plots with flagged categories ──────────────────────

p1_lim <- quantile(pbst_outcome_final$expected_slope,
                   probs = c(0.01, 0.99), na.rm = TRUE)

shared_theme <- theme_bw(base_size = 11) + theme(legend.position = "bottom")
shared_scale <- scale_fill_manual(
  values = c("plausible" = "grey60", "extreme" = "orange", "implausible" = "red"),
  name   = "Slope category"
)

p_hist_full <- ggplot(
  pbst_outcome_final %>% filter(!is.na(slope_flag)),
  aes(x = expected_slope, fill = slope_flag)
) +
  geom_histogram(bins = 100, colour = NA, alpha = 0.85) +
  shared_scale +
  coord_cartesian(xlim = c(p1_lim[1], p1_lim[2])) +
  geom_vline(xintercept = c(-15, -5, 0, 5), linetype = "dashed",
             colour = "black", linewidth = 0.4) +
  labs(
    title    = "expected_slope distribution (1st-99th percentile range)",
    subtitle = "Vertical lines at -15, -5, 0, +5",
    x        = "expected_slope (mL/min/1.73m2/year)",
    y        = "Count"
  ) +
  shared_theme

p_hist_zoom <- ggplot(
  pbst_outcome_final %>% filter(!is.na(slope_flag)),
  aes(x = expected_slope, fill = slope_flag)
) +
  geom_histogram(bins = 100, colour = NA, alpha = 0.85) +
  shared_scale +
  coord_cartesian(xlim = c(-50, 50)) +
  geom_vline(xintercept = c(-15, -5, 0, 5), linetype = "dashed",
             colour = "black", linewidth = 0.4) +
  labs(
    title    = "expected_slope distribution (+-50 range)",
    subtitle = "Clinically meaningful range",
    x        = "expected_slope (mL/min/1.73m2/year)",
    y        = "Count"
  ) +
  shared_theme

slope_dist_combined <- p_hist_full + p_hist_zoom + plot_layout(guides = "collect")

ggsave(
  filename = file.path(PATH_FIGURES, "qc_slope_distribution.png"),
  plot     = slope_dist_combined,
  width    = 14,
  height   = 6,
  dpi      = 300
)
cat("Saved: qc_slope_distribution.png\n\n")

cat("========== QC section complete ==========\n")


##==============================================================
###### PATIENT ATTRITION TABLE
##==============================================================

attrition <- data.frame(
  step = 1:10,
  description = c(
    "All patients with at least one CKD-relevant eGFR result (KKEGFR or KKBGFRE code) present in the institutional database.",
    "Patients residing in the Pecs catchment area (Komlo, Pecs, Pecsavarad, Sellye, Siklos, or Szentlorinci counties) were retained; all others were excluded.",
    "Patients with at least one parseable numeric eGFR value were retained; records where the result string could not be converted to a number were removed.",
    "Patients with eGFR measurements recorded after initiation of kidney replacement therapy (dialysis or transplantation) were excluded, retaining only pre-KRT measurements.",
    "Patients with valid eGFR values (0 < eGFR <= 120 mL/min/1.73m2) were retained; measurements outside this physiologically plausible range were treated as implausible and removed.",
    "Patients with at least 3 years of eGFR follow-up (from first to last measurement date) were retained as required by the PBST window length.",
    "Patients with a maximum inter-measurement gap exceeding 3 years within their qualifying follow-up window were excluded to ensure continuity of the eGFR trajectory.",
    "Patients with at least one AKI episode detected by the SAKIDA algorithm within the qualifying measurement window were excluded, as acute kidney injury episodes distort the chronic eGFR slope estimate.",
    "Patients with at least 5 unique eGFR measurement dates within the qualifying window were retained; those with fewer measurements were excluded as insufficient for reliable PBST slope estimation.",
    "Patients with a valid (non-missing) PBST-estimated eGFR slope (expected_slope) were retained as the final analytic cohort."
  ),
  n_patients = c(
    n_initial,
    n_after_geographic,
    n_after_numeric_egfr,
    n_after_krt_censor,
    n_after_plausibility,
    n_after_followup,
    n_after_gap,
    n_after_aki,
    n_after_minmeas,
    n_after_pbst
  ),
  stringsAsFactors = FALSE
)

attrition$n_excluded <- c(
  NA_integer_,
  attrition$n_patients[1] - attrition$n_patients[2],
  attrition$n_patients[2] - attrition$n_patients[3],
  attrition$n_patients[3] - attrition$n_patients[4],
  attrition$n_patients[4] - attrition$n_patients[5],
  attrition$n_patients[5] - attrition$n_patients[6],
  attrition$n_patients[6] - attrition$n_patients[7],
  attrition$n_patients[7] - attrition$n_patients[8],
  attrition$n_patients[8] - attrition$n_patients[9],
  attrition$n_patients[9] - attrition$n_patients[10]
)

cat("\n========== PATIENT ATTRITION TABLE ==========\n")
if (requireNamespace("knitr", quietly = TRUE)) {
  print(knitr::kable(attrition, format = "simple"))
} else {
  print(attrition)
}

write.csv(attrition, file.path(PATH_TABLES, "cohort_attrition_table.csv"), row.names = FALSE)
cat("Saved: cohort_attrition_table.csv\n\n")


##==============================================================
## FINAL COHORT SUMMARY
##==============================================================

cat("\n========== FINAL COHORT SUMMARY ==========\n")
cat(sprintf("  Patients in pbst_outcome_final             : %d\n",
            nrow(pbst_outcome_final)))
cat(sprintf("  Patients with valid expected_slope         : %d\n",
            sum(!is.na(pbst_outcome_final$expected_slope))))
cat(sprintf("  Patients with |expected_slope| > 15        : %d\n",
            sum(abs(pbst_outcome_final$expected_slope) > 15, na.rm = TRUE)))
cat(sprintf("  Patients with pred_vs_raw_discrepancy > 20 : %d (%.2f%%)\n",
            n_high_discrepancy, pct_high_discrepancy))
cat("==========================================\n")

remove(na_check, implausible_patients, flag_tbl,p_hist_full, p_hist_zoom)

rm(unique_patient_3y,unique_patient_3y_nogap_no_aki,unique_patient_3y_nogaps,unique_patient_final_cohort)
rm(test_patient)
rm(shared_theme, slope_dist_combined)
