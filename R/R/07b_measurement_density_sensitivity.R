## =============================================================================
## 07b_measurement_density_sensitivity.R
##
## Follow-up to 07: patients in comorbidity clusters have many more eGFR
## measurements (more chances to record a low value) and their eGFR is less
## often at the 90 ceiling. This script tests whether the cluster associations
## survive adjustment for measurement intensity, and whether the mixed-model
## slope result is affected by the ceiling at 90.
##
##   D1  M4 + log(number of pre-index eGFR measurements) for all three outcomes
##   D2  Nadir and eGFR-at-last-observation models in densely measured patients
##       (>= 10 pre-index measurements)
##   D3  Mixed model of raw eGFR restricted to patients whose baseline eGFR is
##       below 75 (series rarely touch the 90 ceiling)
##
## Output: output/tables/revision/R07b_*.csv and R07b_log.txt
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
PATH_REV <- file.path(PATH_TABLES, "revision")
dir.create(PATH_REV, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(survival); library(AER)
  library(lmtest); library(sandwich); library(lme4)
})
options(width = 200)
TOBIT_UPPER <- 90

needed <- c("sequence_data_wide", "egfr_data_final")
if (!all(vapply(needed, exists, logical(1)))) {
  ck <- sort(list.files(file.path(REPO_ROOT, "output"), pattern = "^ckpt_after_04_key", full.names = TRUE))
  if (length(ck) == 0) stop("Objects missing and no ckpt_after_04_key checkpoint found.")
  list2env(readRDS(ck[length(ck)])[needed], envir = globalenv())
}

sink(file.path(PATH_REV, "R07b_log.txt"), split = TRUE)
hdr <- function(x) cat("\n", strrep("=", 75), "\n", x, "\n", strrep("=", 75), "\n", sep = "")

cluster_labels <- c(
  "1" = "Isolated digestive disease", "2" = "No discernible comorbidity trajectory",
  "3" = "Cardiorespiratory multimorbidity", "4" = "Cardiovascular-dominant",
  "5" = "Cardiometabolic comorbidity", "6" = "Cardiometabolic-genitourinary",
  "7" = "Isolated genitourinary disease", "8" = "Metabolic-dominant")
REF_LABEL <- "No discernible comorbidity trajectory"

analysis_data <- sequence_data_wide %>%
  mutate(patient_id = as.character(patient_id),
         cluster = factor(as.integer(gsub("\\D", "", as.character(cluster_k8))),
                          levels = 1:8, labels = unname(cluster_labels)),
         cluster = relevel(cluster, ref = REF_LABEL),
         sex = factor(case_when(sex == "F" ~ "Female", sex == "M" ~ "Male", TRUE ~ NA_character_),
                      levels = c("Male", "Female"))) %>%
  filter(!is.na(expected_slope), !is.na(pred_mean_egfr_last), !is.na(age_baseline),
         !is.na(cluster), !is.na(sex), !is.na(baseline_egfr),
         !is.na(drug_ppi), !is.na(drug_nsaid), !is.na(drug_statin),
         !is.na(drug_metformin), !is.na(drug_ace_arb))

egfr <- egfr_data_final %>% mutate(patient_id = as.character(patient_id), date = as.Date(date))
dens <- egfr %>%
  inner_join(analysis_data %>% transmute(patient_id, index_date = as.Date(index_date)), by = "patient_id") %>%
  group_by(patient_id) %>%
  summarise(n_pre5 = sum(date < index_date & date >= index_date - 1826),
            fu_years = as.numeric(max(date) - min(date)) / 365.25,
            n_all = n(), .groups = "drop") %>%
  mutate(egfr_per_year = n_all / pmax(fu_years, 0.5))
ad <- analysis_data %>% left_join(dens, by = "patient_id")
cat(sprintf("Analysis set: %d patients\n", nrow(ad)))

tidy_ols <- function(m, label) {
  ct <- coeftest(m, vcov = vcovHC(m, type = "HC3"))
  data.frame(model = label, term = rownames(ct), estimate = ct[, 1], se = ct[, 2], p_value = ct[, 4],
             ci_low = ct[, 1] - 1.96 * ct[, 2], ci_high = ct[, 1] + 1.96 * ct[, 2], n = nobs(m), row.names = NULL)
}
tidy_tobit <- function(m, label) {
  tab <- suppressWarnings(summary(m))$coefficients
  tab <- tab[rownames(tab) != "Log(scale)", , drop = FALSE]
  data.frame(model = label, term = rownames(tab), estimate = tab[, 1], se = tab[, 2], p_value = tab[, ncol(tab)],
             ci_low = tab[, 1] - 1.96 * tab[, 2], ci_high = tab[, 1] + 1.96 * tab[, 2], n = nobs(m), row.names = NULL)
}
add_holm <- function(res) {
  res %>% group_by(model) %>%
    mutate(p_holm = { is_cl <- grepl("^cluster", term); out <- rep(NA_real_, n())
                      out[is_cl] <- p.adjust(p_value[is_cl], method = "holm"); out }) %>% ungroup()
}
show <- function(res, title) {
  cat("\n--- ", title, " ---\n", sep = "")
  res %>% filter(grepl("^cluster|log\\(", term)) %>%
    transmute(model, term = sub("^cluster", "", term), estimate = round(estimate, 3),
              ci = sprintf("[%.3f, %.3f]", ci_low, ci_high), p = signif(p_value, 3),
              p_holm = signif(p_holm, 3), n) %>% as.data.frame() %>% print(row.names = FALSE)
}
tob <- function(f, d) tobit(as.formula(f), right = TOBIT_UPPER, data = d[!is.na(d[[all.vars(as.formula(f))[1]]]), ])
BASE <- "cluster + age_baseline + sex + baseline_egfr"

## ---- D1 -------------------------------------------------------------------
hdr("D1  M4 additionally adjusted for measurement intensity")
cat("Pre-index eGFR measurements by cluster (median [IQR]):\n")
ad %>% group_by(cluster) %>%
  summarise(n = n(), median = median(n_pre5), q1 = quantile(n_pre5, .25), q3 = quantile(n_pre5, .75), .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)
d1 <- bind_rows(
  tidy_ols(lm(as.formula(paste("expected_slope ~", BASE)), ad), "Slope M4"),
  tidy_ols(lm(as.formula(paste("expected_slope ~", BASE, "+ log1p(n_pre5)")), ad), "Slope M4 + log(1+n pre-index)"),
  tidy_ols(lm(as.formula(paste("expected_slope ~", BASE, "+ log(egfr_per_year)")), ad), "Slope M4 + log(measurements/year)"),
  tidy_tobit(tob(paste("pred_mean_egfr_last ~", BASE), ad), "eGFR last M4"),
  tidy_tobit(tob(paste("pred_mean_egfr_last ~", BASE, "+ log1p(n_pre5)"), ad), "eGFR last M4 + log(1+n pre-index)"),
  tidy_tobit(tob(paste("nadir_egfr ~", BASE), ad), "Nadir M4"),
  tidy_tobit(tob(paste("nadir_egfr ~", BASE, "+ log1p(n_pre5)"), ad), "Nadir M4 + log(1+n pre-index)")
) %>% add_holm()
show(d1, "Cluster coefficients with and without adjustment for measurement intensity")
write.csv(d1, file.path(PATH_REV, "R07b_D1_density_adjusted.csv"), row.names = FALSE)

## ---- D2 -------------------------------------------------------------------
hdr("D2  Densely measured patients only (>= 10 pre-index eGFR measurements)")
dd <- ad %>% filter(n_pre5 >= 10) %>% droplevels()
cat(sprintf("Patients: %d\n", nrow(dd))); print(table(dd$cluster))
d2 <- bind_rows(
  tidy_ols(lm(as.formula(paste("expected_slope ~", BASE)), dd), "Slope M4 (dense)"),
  tidy_tobit(tob(paste("pred_mean_egfr_last ~", BASE), dd), "eGFR last M4 (dense)"),
  tidy_tobit(tob(paste("nadir_egfr ~", BASE), dd), "Nadir M4 (dense)")
) %>% add_holm()
show(d2, "M4 within densely measured patients")
write.csv(d2, file.path(PATH_REV, "R07b_D2_dense_subgroup.csv"), row.names = FALSE)

## ---- D3 -------------------------------------------------------------------
hdr("D3  Mixed model restricted to baseline eGFR < 75 (little ceiling at 90)")
d3 <- egfr %>%
  inner_join(ad %>% filter(baseline_egfr < 75) %>% dplyr::select(patient_id, cluster, age_baseline, sex), by = "patient_id") %>%
  group_by(patient_id) %>% mutate(t = as.numeric(date - min(date)) / 365.25) %>% ungroup() %>%
  mutate(age10 = (age_baseline - 60) / 10)
cat(sprintf("Measurements: %d from %d patients; %.1f%% of measurements at 90\n",
            nrow(d3), n_distinct(d3$patient_id), 100 * mean(d3$egfr >= 90)))
m3 <- lmer(egfr ~ t * (cluster + age10 + sex) + (1 + t | patient_id), data = d3, REML = FALSE,
           control = lmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
fe <- summary(m3)$coefficients
r3 <- data.frame(term = rownames(fe), estimate = fe[, 1], se = fe[, 2],
                 p_value = 2 * pnorm(-abs(fe[, 1] / fe[, 2])), row.names = NULL) %>%
  filter(grepl("^t:cluster", term)) %>%
  mutate(p_holm = p.adjust(p_value, "holm"), term = sub("^t:cluster", "", term),
         ci = sprintf("[%.3f, %.3f]", estimate - 1.96 * se, estimate + 1.96 * se))
cat("\nCluster differences in annual eGFR change (baseline eGFR < 75):\n")
print(r3 %>% transmute(term, estimate = round(estimate, 3), ci, p = signif(p_value, 3), p_holm = signif(p_holm, 3)),
      row.names = FALSE)
## PBST slope M4 in the same patients, for a like-for-like comparison
r3b <- tidy_ols(lm(as.formula(paste("expected_slope ~", BASE)), ad %>% filter(baseline_egfr < 75)),
                "PBST slope M4 (baseline < 75)") %>% add_holm()
show(r3b, "PBST slope M4 in the same patients")
write.csv(bind_rows(r3 %>% mutate(model = "LMM baseline<75"), r3b),
          file.path(PATH_REV, "R07b_D3_lmm_low_baseline.csv"), row.names = FALSE)

cat("\n07b complete.\n")
sink()
