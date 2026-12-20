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

## ============================================================
## Article3_OutcomeModels.R
##
## Purpose: Descriptive table of outcome variables by cluster
##          and stepwise regression tables for three outcomes:
##            1. expected_slope
##            2. pred_mean_egfr_last
##            3. nadir_egfr
##
## Input:   sequence_data_wide  — MSA output with cluster_k8,
##                                patient-level variables
##
## Output:  manuscript_outputs/
##            09_descriptive_outcomes.csv
##            09b_risk_distribution.csv
##            09_descriptive_outcomes_wide.csv
##            10_regression_slope.csv
##            11_regression_egfr_last.csv
##            12_regression_nadir_egfr.csv
## ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lmtest)
  library(sandwich)
  library(scales)
})

ensure_output_dirs()

msg <- function(...) cat(sprintf("[%s] %s\n",
                                 format(Sys.time(), "%H:%M:%S"), paste0(..., collapse = "")))

## ============================================================
## 0. PREPARATION
## ============================================================

CLUSTER_COL <- "cluster_k8"

cluster_labels <- c(
  "1" = "Isolated digestive disease",
  "2" = "No discernible comorbidity trajectory",
  "3" = "Cardiorespiratory multimorbidity",
  "4" = "Cardiovascular-dominant",
  "5" = "Cardiometabolic comorbidity",
  "6" = "Cardiometabolic-genitourinary",
  "7" = "Isolated genitourinary disease",
  "8" = "Metabolic-dominant"
)

## Build modelling dataset
model_data <- sequence_data_wide %>%
  mutate(
    cluster = factor(as.integer(gsub("\\D", "", as.character(cluster_k8))),
                     levels = 1:8,
                     labels = unname(cluster_labels)),
    cluster = relevel(cluster, ref = "No discernible comorbidity trajectory"),
    sex  = factor(
      case_when(sex == "F" ~ "Female",
                sex == "M" ~ "Male",
                TRUE          ~ NA_character_),
      levels = c("Male", "Female")
    )
  ) %>%
  filter(
    !is.na(expected_slope),
    !is.na(pred_mean_egfr_last),
    !is.na(age_baseline)
  )



msg(sprintf("model_data: %d patients", nrow(model_data)))

cat("\nCluster sizes in model_data:\n")
print(table(model_data$cluster))

stopifnot(!anyNA(model_data$cluster))

## ============================================================
## 1. DESCRIPTIVE TABLE — outcomes by cluster
## ============================================================
msg("Building descriptive table...")

describe_outcome <- function(data, var, var_label) {
  data %>%
    group_by(cluster) %>%
    summarise(
      outcome    = var_label,
      n          = sum(!is.na(.data[[var]])),
      mean       = round(mean(.data[[var]],              na.rm = TRUE), 3),
      sd         = round(sd(.data[[var]],                na.rm = TRUE), 3),
      median     = round(median(.data[[var]],            na.rm = TRUE), 3),
      q25        = round(quantile(.data[[var]], 0.25,    na.rm = TRUE), 3),
      q75        = round(quantile(.data[[var]], 0.75,    na.rm = TRUE), 3),
      min        = round(min(.data[[var]],               na.rm = TRUE), 3),
      max        = round(max(.data[[var]],               na.rm = TRUE), 3),
      .groups    = "drop"
    ) %>%
    mutate(
      mean_sd    = sprintf("%.3f (%.3f)", mean, sd),
      median_iqr = sprintf("%.3f [%.3f, %.3f]", median, q25, q75)
    )
}

## Risk category distribution by cluster
risk_tbl <- model_data %>%
  filter(!is.na(risk)) %>%
  count(cluster, risk) %>%
  group_by(cluster) %>%
  mutate(
    pct  = round(100 * n / sum(n), 1),
    cell = paste0(comma(n), " (", pct, "%)")
  ) %>%
  ungroup() %>%
  dplyr::select(cluster, risk, cell) %>%
  pivot_wider(names_from  = risk,
              values_from = cell,
              values_fill = "0 (0.0%)")

## Continuous outcomes
slope_desc <- describe_outcome(model_data, "expected_slope",
                               "eGFR slope (mL/min/1.73 m\u00b2/yr)")
egfr_desc  <- describe_outcome(model_data, "pred_mean_egfr_last",
                               "Model-estimated eGFR at index date")
nadir_desc <- describe_outcome(model_data, "nadir_egfr",
                               "Nadir eGFR (mL/min/1.73 m\u00b2)")

desc_long <- bind_rows(slope_desc, egfr_desc, nadir_desc) %>%
  dplyr::select(cluster, outcome, n, mean_sd, median_iqr, min, max)

cat("\n=== Descriptive table — outcome variables by cluster ===\n")
print(desc_long, n = Inf)

cat("\n=== Risk category distribution by cluster ===\n")
print(risk_tbl)

desc_wide <- bind_rows(slope_desc, egfr_desc, nadir_desc) %>%
  dplyr::select(cluster, outcome, mean_sd, median_iqr) %>%
  pivot_wider(names_from  = cluster,
              values_from = c(mean_sd, median_iqr))

write.csv(desc_long, file.path(PATH_TABLES, "09_descriptive_outcomes.csv"),
          row.names = FALSE)
write.csv(risk_tbl,  file.path(PATH_TABLES, "09b_risk_distribution.csv"),
          row.names = FALSE)
write.csv(desc_wide, file.path(PATH_TABLES, "09_descriptive_outcomes_wide.csv"),
          row.names = FALSE)
msg("Descriptive tables written.")

## ============================================================
## 2. SHARED HELPERS
## ============================================================



## Stepwise model building — 4 models, full cohort only
build_models <- function(outcome_var, data) {
  f1 <- as.formula(paste(outcome_var, "~ cluster"))
  f2 <- as.formula(paste(outcome_var, "~ cluster + age_baseline"))
  f3 <- as.formula(paste(outcome_var, "~ cluster + age_baseline + sex"))
  f4 <- as.formula(paste(outcome_var,
                         "~ cluster + age_baseline + sex + baseline_egfr"))
  f5 <- as.formula(paste(outcome_var,
                         "~ cluster + age_baseline + sex + baseline_egfr",
                         "+ drug_ppi + drug_nsaid + drug_statin + drug_metformin + drug_ace_arb"))
  
  list(
    models = list(
      lm(f1, data = data),
      lm(f2, data = data),
      lm(f3, data = data),
      lm(f4, data = data),
      lm(f5, data = data)
    ),
    names = c(
      "M1: Cluster only",
      "M2: + Age",
      "M3: + Age + Gender",
      "M4: + Age + Gender + Baseline eGFR",
      "M5: + Age + Gender + Baseline eGFR + Medications"
    )
  )
}
## Breusch-Pagan heteroscedasticity tests
run_bp_tests <- function(models, model_names) {
  cat("=== Breusch-Pagan test for heteroscedasticity ===\n")
  for (i in seq_along(models)) {
    bp <- bptest(models[[i]])
    cat(sprintf("  %s:  BP = %.3f,  df = %d,  p %s\n",
                model_names[i],
                as.numeric(bp$statistic),
                as.integer(bp$parameter),
                ifelse(bp$p.value < 0.001, "< 0.001",
                       sprintf("= %.4f", bp$p.value))))
  }
}

## Extract HC3 robust coefficients
extract_robust <- function(model, model_name) {
  vcov_hc3  <- vcovHC(model, type = "HC3")
  robust_se <- coeftest(model, vcov = vcov_hc3)
  robust_ci <- coefci(model,   vcov = vcov_hc3, level = 0.95)
  n_obs     <- nobs(model)
  r2        <- summary(model)$r.squared
  adj_r2    <- summary(model)$adj.r.squared
  
  data.frame(
    model     = model_name,
    term      = rownames(robust_se),
    estimate  = round(robust_se[, "Estimate"],   3),
    robust_se = round(robust_se[, "Std. Error"], 3),
    t_stat    = round(robust_se[, "t value"],    3),
    p_value   = round(robust_se[, "Pr(>|t|)"],   4),
    ci_low    = round(robust_ci[, 1],            3),
    ci_high   = round(robust_ci[, 2],            3),
    n         = n_obs,
    r2        = round(r2,     4),
    adj_r2    = round(adj_r2, 4),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

## Format as wide presentation table
format_wide <- function(results_table) {
  results_table %>%
    mutate(
      sig = case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01  ~ "**",
        p_value < 0.05  ~ "*",
        p_value < 0.1   ~ ".",
        TRUE            ~ ""
      ),
      estimate_ci = sprintf("%.3f [%.3f, %.3f]%s",
                            estimate, ci_low, ci_high, sig),
      p_fmt = ifelse(p_value < 0.001, "< 0.001",
                     sprintf("%.4f", p_value))
    ) %>%
    dplyr::select(term, model, estimate_ci) %>%
    pivot_wider(names_from  = model,
                values_from = estimate_ci,
                values_fill = "\u2014")
}

## Model fit summary
format_fit <- function(results_table) {
  results_table %>%
    distinct(model, n, r2, adj_r2) %>%
    mutate(
      r2     = sprintf("%.4f", r2),
      adj_r2 = sprintf("%.4f", adj_r2)
    )
}

## Full pipeline for one outcome
run_outcome_pipeline <- function(outcome_var, outcome_label,
                                 data, out_file) {
  
  cat(rep("=", 65), "\n", sep = "")
  cat(sprintf("OUTCOME: %s\n", outcome_label))
  cat(rep("=", 65), "\n\n", sep = "")
  
  if (!outcome_var %in% names(data)) {
    cat(sprintf("  [SKIP] '%s' not found in data.\n\n", outcome_var))
    return(invisible(NULL))
  }
  
  ## Drop rows missing this outcome or baseline_egfr
  data_fit <- data %>%
    filter(
      !is.na(.data[[outcome_var]]),
      !is.na(baseline_egfr),
      !is.na(sex),
      !is.na(drug_ppi),
      !is.na(drug_nsaid),
      !is.na(drug_statin),
      !is.na(drug_metformin),
      !is.na(drug_ace_arb)
    )
  
  cat(sprintf("  Observations used: %d\n\n", nrow(data_fit)))
  
  ml   <- build_models(outcome_var, data_fit)
  mods <- ml$models
  nms  <- ml$names
  
  run_bp_tests(mods, nms)
  
  results <- bind_rows(
    mapply(extract_robust, mods, nms, SIMPLIFY = FALSE)
  )
  
  wide <- format_wide(results)
  fit  <- format_fit(results)
  
  cat("\n=== Regression table: estimate [95% CI] ===\n")
  print(wide, row.names = FALSE)
  
  cat("\n=== Model fit ===\n")
  print(fit, row.names = FALSE)
  
  write.csv(results, out_file, row.names = FALSE)
  msg(sprintf("Written: %s", out_file))
  
  invisible(list(results = results, wide = wide, fit = fit))
}

## ============================================================
## 3. REGRESSION — expected_slope
## ============================================================
cat("\n")
results_slope <- run_outcome_pipeline(
  outcome_var   = "expected_slope",
  outcome_label = "Chronic eGFR trajectory slope (mL/min/1.73 m\u00b2/year)",
  data          = model_data,
  out_file      = file.path(PATH_TABLES, "10_regression_slope.csv")
)


## ============================================================
## 4. REGRESSION — pred_mean_egfr_last
## ============================================================
cat("\n")
results_egfr <- run_outcome_pipeline(
  outcome_var   = "pred_mean_egfr_last",
  outcome_label = "Model-estimated eGFR at index date (mL/min/1.73 m\u00b2)",
  data          = model_data,
  out_file      = file.path(PATH_TABLES, "11_regression_egfr_last.csv")
)

## ============================================================
## 5. REGRESSION — nadir_egfr
## ============================================================
cat("\n")
results_nadir <- run_outcome_pipeline(
  outcome_var   = "nadir_egfr",
  outcome_label = "Nadir eGFR (mL/min/1.73 m\u00b2)",
  data          = model_data,
  out_file      = file.path(PATH_TABLES, "12_regression_nadir_egfr.csv")
)

## ============================================================
## 6. SANITY CHECKS
## ============================================================
cat("\n")
cat(rep("=", 65), "\n", sep = "")
cat("SANITY CHECKS\n")
cat(rep("=", 65), "\n\n", sep = "")

cat("Reference level:", levels(model_data$cluster)[1], "\n\n")

cat("Mean expected_slope by cluster:\n")
model_data %>%
  group_by(cluster) %>%
  summarise(n          = n(),
            mean_slope = round(mean(expected_slope, na.rm = TRUE), 3),
            .groups    = "drop") %>%
  print()

if (!is.null(results_slope)) {
  cat("\nCluster coefficients in M1 (unadjusted, vs No discernible comorbidity trajectory):\n")
  results_slope$results %>%
    filter(model == "M1: Cluster only",
           term  != "(Intercept)") %>%
    dplyr::select(term, estimate, ci_low, ci_high, p_value) %>%
    print(row.names = FALSE)
}

cat(rep("=", 65), "\n", sep = "")
cat("Files written to", PATH_TABLES, "\n")
cat("  09_descriptive_outcomes.csv\n")
cat("  09b_risk_distribution.csv\n")
cat("  09_descriptive_outcomes_wide.csv\n")
cat("  10_regression_slope.csv\n")
cat("  11_regression_egfr_last.csv\n")
cat("  12_regression_nadir_egfr.csv\n")
cat(rep("=", 65), "\n", sep = "")

msg("Article3_OutcomeModels.R complete.")










## ============================================================
## Article3_ModelDiagnostics.R
##
## Purpose: Comprehensive diagnostics for the three outcome
##          regression models to determine whether OLS with
##          robust SEs is appropriate or whether an alternative
##          modelling approach is needed.
##
## Outcomes tested:
##   1. expected_slope        (eGFR trajectory slope)
##   2. pred_mean_egfr_last   (model-estimated eGFR at index)
##   3. nadir_egfr            (nadir eGFR)
##
## Tests performed:
##   A. Distribution of outcome variables
##   B. Linearity (component-plus-residual plots)
##   C. Normality of residuals
##   D. Homoscedasticity (Breusch-Pagan, scale-location plot)
##   E. Influential observations (Cook's distance, leverage)
##   F. Outcome ceiling effects (pile-up at eGFR = 90)
##   G. Summary recommendation
## ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(gridExtra)
  library(car)       # for crPlots, vif
  library(lmtest)    # for bptest
  library(sandwich)  # for vcovHC
  library(MASS)      # for studres, boxcox
  library(moments)   # for skewness, kurtosis
})

dir.create(PATH_FIGURES_DIAG, recursive = TRUE, showWarnings = FALSE)

msg <- function(...) cat(sprintf("[%s] %s\n",
                                 format(Sys.time(), "%H:%M:%S"), paste0(..., collapse="")))

## ── Use the fully adjusted M4 model for diagnostics ──────────────────────────
## M4 is the most complete substantively justified model (before medications)
## Diagnostics on M5 would be very similar

outcomes <- list(
  slope    = list(var="expected_slope",
                  label="eGFR slope (mL/min/1.73 m\u00b2/yr)",
                  model_formula=expected_slope ~
                    cluster + age_baseline + sex + baseline_egfr),
  egfr_last= list(var="pred_mean_egfr_last",
                  label="Model-estimated eGFR at index date",
                  model_formula=pred_mean_egfr_last ~
                    cluster + age_baseline + sex + baseline_egfr),
  nadir    = list(var="nadir_egfr",
                  label="Nadir eGFR (mL/min/1.73 m\u00b2)",
                  model_formula=nadir_egfr ~
                    cluster + age_baseline + sex + baseline_egfr)
)

## ── Fit all three M4 models ───────────────────────────────────────────────────
data_fit <- model_data %>%
  filter(!is.na(baseline_egfr), !is.na(sex),
         !is.na(expected_slope), !is.na(pred_mean_egfr_last),
         !is.na(nadir_egfr))

msg(sprintf("Diagnostic sample: %d patients", nrow(data_fit)))

models <- lapply(outcomes, function(o) lm(o$model_formula, data=data_fit))

## ============================================================
## A. DISTRIBUTION OF OUTCOME VARIABLES
## ============================================================
msg("A. Outcome distributions...")

cat("\n=== A. OUTCOME DISTRIBUTIONS ===\n\n")
for (nm in names(outcomes)) {
  o   <- outcomes[[nm]]
  val <- data_fit[[o$var]]
  cat(sprintf("%-40s\n", o$label))
  cat(sprintf("  n            = %d\n",   length(val)))
  cat(sprintf("  Mean (SD)    = %.3f (%.3f)\n", mean(val,na.rm=T), sd(val,na.rm=T)))
  cat(sprintf("  Median [IQR] = %.3f [%.3f, %.3f]\n",
              median(val,na.rm=T),
              quantile(val,.25,na.rm=T), quantile(val,.75,na.rm=T)))
  cat(sprintf("  Min / Max    = %.3f / %.3f\n", min(val,na.rm=T), max(val,na.rm=T)))
  cat(sprintf("  Skewness     = %.3f\n",   skewness(val,na.rm=T)))
  cat(sprintf("  Kurtosis     = %.3f\n",   kurtosis(val,na.rm=T)))
  ## Ceiling check
  pct_at_max <- mean(val >= 90, na.rm=T) * 100
  cat(sprintf("  %% at ceiling (>=90) = %.1f%%\n", pct_at_max))
  if (pct_at_max > 5)
    cat("  *** CEILING EFFECT WARNING: >5% of values at or above 90\n")
  cat("\n")
}





## Distribution plots
dist_plots <- lapply(names(outcomes), function(nm) {
  o   <- outcomes[[nm]]
  val <- data_fit[[o$var]]
  df  <- data.frame(x=val)
  p1 <- ggplot(df, aes(x=x)) +
    geom_histogram(bins=60, fill="steelblue", colour="white", alpha=0.8) +
    geom_vline(xintercept=mean(val,na.rm=T), colour="red", linetype="dashed") +
    labs(title=paste("Histogram:", o$label), x=o$label, y="Count") +
    theme_bw(base_size=10)
  p2 <- ggplot(df, aes(sample=x)) +
    stat_qq(alpha=0.3, size=0.5) + stat_qq_line(colour="red") +
    labs(title=paste("Q-Q Plot:", o$label)) +
    theme_bw(base_size=10)
  list(p1, p2)
})
png(file.path(PATH_FIGURES_DIAG, "A_outcome_distributions.png"),
    width=14, height=10, units="in", res=200)
grid.arrange(grobs=unlist(dist_plots, recursive=FALSE), ncol=2)
dev.off()
msg("Saved: diagnostics/A_outcome_distributions.png")

## ============================================================
## B. LINEARITY — component-plus-residual (partial residual) plots
##    for continuous covariates: age_baseline, baseline_egfr
## ============================================================
msg("B. Linearity checks...")

for (nm in names(outcomes)) {
  o <- outcomes[[nm]]
  m <- models[[nm]]
  png(file.path(PATH_FIGURES_DIAG, sprintf("B_linearity_%s.png", nm)),
      width=10, height=5, units="in", res=200)
  par(mfrow=c(1,2))
  tryCatch(
    crPlots(m, terms = ~ age_baseline + baseline_egfr,
            main=paste("Partial residual plots:", o$label),
            smooth=TRUE, col.smooth="red"),
    error=function(e) {
      plot.new(); text(0.5,0.5, paste("crPlots error:", e$message), cex=0.8)
    }
  )
  par(mfrow=c(1,1))
  dev.off()
}
msg("Saved: diagnostics/B_linearity_*.png")

## ============================================================
## C. NORMALITY OF RESIDUALS
## ============================================================
msg("C. Normality of residuals...")

cat("\n=== C. NORMALITY OF RESIDUALS (M4) ===\n\n")

resid_plots <- lapply(names(outcomes), function(nm) {
  o   <- outcomes[[nm]]
  m   <- models[[nm]]
  rs  <- studres(m)           # studentised residuals
  
  ## Shapiro-Wilk on random subsample (max n=5000)
  set.seed(42)
  rs_sample <- sample(rs, min(5000, length(rs)))
  sw <- shapiro.test(rs_sample)
  
  cat(sprintf("%-40s\n", o$label))
  cat(sprintf("  Skewness of residuals   = %.3f\n", skewness(rs)))
  cat(sprintf("  Kurtosis of residuals   = %.3f\n", kurtosis(rs)))
  cat(sprintf("  Shapiro-Wilk (n=%d): W = %.4f, p %s\n\n",
              length(rs_sample), sw$statistic,
              ifelse(sw$p.value<0.001,"< 0.001",sprintf("= %.4f",sw$p.value))))
  
  df <- data.frame(resid=rs)
  p1 <- ggplot(df, aes(x=resid)) +
    geom_histogram(bins=60, fill="darkorange", colour="white", alpha=0.8) +
    geom_vline(xintercept=0, colour="red", linetype="dashed") +
    labs(title=paste("Residuals:", o$label), x="Studentised residual", y="Count") +
    theme_bw(base_size=10)
  p2 <- ggplot(df, aes(sample=resid)) +
    stat_qq(alpha=0.3, size=0.5) + stat_qq_line(colour="red") +
    labs(title=paste("Q-Q residuals:", o$label)) +
    theme_bw(base_size=10)
  list(p1, p2)
})

png(file.path(PATH_FIGURES_DIAG, "C_residual_normality.png"),
    width=14, height=10, units="in", res=200)
grid.arrange(grobs=unlist(resid_plots, recursive=FALSE), ncol=2)
dev.off()
msg("Saved: diagnostics/C_residual_normality.png")

## ============================================================
## D. HOMOSCEDASTICITY
## ============================================================
msg("D. Homoscedasticity...")

cat("\n=== D. HOMOSCEDASTICITY ===\n\n")

hetero_plots <- lapply(names(outcomes), function(nm) {
  o  <- outcomes[[nm]]
  m  <- models[[nm]]
  bp <- bptest(m)
  
  cat(sprintf("%-40s\n", o$label))
  cat(sprintf("  Breusch-Pagan: BP = %.3f, df = %d, p %s\n\n",
              as.numeric(bp$statistic), as.integer(bp$parameter),
              ifelse(bp$p.value<0.001,"< 0.001",sprintf("= %.4f",bp$p.value))))
  
  df <- data.frame(
    fitted  = fitted(m),
    sqrt_abs_resid = sqrt(abs(studres(m)))
  )
  p1 <- ggplot(df, aes(x=fitted, y=studres(m))) +
    geom_point(alpha=0.1, size=0.5) +
    geom_hline(yintercept=0, colour="red") +
    geom_smooth(method="loess", se=FALSE, colour="blue", linewidth=0.8) +
    labs(title=paste("Residuals vs Fitted:", o$label),
         x="Fitted values", y="Studentised residuals") +
    theme_bw(base_size=10)
  p2 <- ggplot(df, aes(x=fitted, y=sqrt_abs_resid)) +
    geom_point(alpha=0.1, size=0.5) +
    geom_smooth(method="loess", se=FALSE, colour="red", linewidth=0.8) +
    labs(title=paste("Scale-location:", o$label),
         x="Fitted values", y=expression(sqrt("|Studentised residuals|"))) +
    theme_bw(base_size=10)
  list(p1, p2)
})

png(file.path(PATH_FIGURES_DIAG, "D_homoscedasticity.png"),
    width=14, height=10, units="in", res=200)
grid.arrange(grobs=unlist(hetero_plots, recursive=FALSE), ncol=2)
dev.off()
msg("Saved: diagnostics/D_homoscedasticity.png")

## ============================================================
## E. INFLUENTIAL OBSERVATIONS
## ============================================================
msg("E. Influential observations...")

cat("\n=== E. INFLUENTIAL OBSERVATIONS ===\n\n")

for (nm in names(outcomes)) {
  o    <- outcomes[[nm]]
  m    <- models[[nm]]
  cd   <- cooks.distance(m)
  lev  <- hatvalues(m)
  n    <- nobs(m)
  p    <- length(coef(m))
  
  ## Thresholds
  cook_thresh <- 4 / n
  lev_thresh  <- 2 * p / n
  
  n_high_cook <- sum(cd  > cook_thresh, na.rm=TRUE)
  n_high_lev  <- sum(lev > lev_thresh,  na.rm=TRUE)
  
  cat(sprintf("%-40s\n", o$label))
  cat(sprintf("  High Cook's distance (> 4/n = %.5f): n = %d (%.2f%%)\n",
              cook_thresh, n_high_cook, 100*n_high_cook/n))
  cat(sprintf("  High leverage (> 2p/n = %.4f):       n = %d (%.2f%%)\n\n",
              lev_thresh, n_high_lev, 100*n_high_lev/n))
}

## Cook's distance plot for nadir (most informative)
m_nadir <- models[["nadir"]]
cd_nadir <- cooks.distance(m_nadir)
png(file.path(PATH_FIGURES_DIAG, "E_cooks_distance_nadir.png"),
    width=10, height=5, units="in", res=200)
plot(cd_nadir, type="h",
     main="Cook's distance — Nadir eGFR model (M4)",
     ylab="Cook's distance", xlab="Observation index",
     col=ifelse(cd_nadir > 4/nobs(m_nadir), "red", "grey60"),
     cex=0.5)
abline(h=4/nobs(m_nadir), col="red", lty=2)
dev.off()
msg("Saved: diagnostics/E_cooks_distance_nadir.png")

## ============================================================
## F. CEILING EFFECT — eGFR capped at 90
## ============================================================
msg("F. Ceiling effect assessment...")

cat("\n=== F. CEILING EFFECT (eGFR = 90) ===\n\n")

for (nm in c("egfr_last","nadir")) {
  o   <- outcomes[[nm]]
  val <- data_fit[[o$var]]
  pct_90  <- mean(val >= 90, na.rm=TRUE) * 100
  pct_89  <- mean(val >= 89, na.rm=TRUE) * 100
  pct_85  <- mean(val >= 85, na.rm=TRUE) * 100
  cat(sprintf("%-40s\n", o$label))
  cat(sprintf("  %% >= 90 (at ceiling):  %.1f%%\n", pct_90))
  cat(sprintf("  %% >= 89:               %.1f%%\n", pct_89))
  cat(sprintf("  %% >= 85:               %.1f%%\n", pct_85))
  if (pct_90 > 5)
    cat("  *** CEILING EFFECT: consider Tobit regression\n")
  cat("\n")
}

## Check distribution near ceiling by cluster
cat("Distribution near ceiling (>=85) by cluster:\n")
data_fit %>%
  mutate(near_ceiling_egfr = pred_mean_egfr_last >= 85,
         near_ceiling_nadir = nadir_egfr >= 85) %>%
  group_by(cluster) %>%
  summarise(
    n = n(),
    pct_egfr_near_ceiling  = round(mean(near_ceiling_egfr)*100,  1),
    pct_nadir_near_ceiling = round(mean(near_ceiling_nadir)*100, 1),
    .groups="drop"
  ) %>%
  print()

## ============================================================
## G. BOX-COX TRANSFORMATION CHECK (for positive outcomes)
## ============================================================
msg("G. Box-Cox transformation check...")

cat("\n=== G. BOX-COX TRANSFORMATION ===\n")
cat("(Applicable only to positive outcomes: egfr_last and nadir)\n\n")

for (nm in c("egfr_last","nadir")) {
  o <- outcomes[[nm]]
  m <- models[[nm]]
  
  ## Box-Cox only works with positive response
  min_val <- min(data_fit[[o$var]], na.rm=TRUE)
  if (min_val > 0) {
    png(file.path(PATH_FIGURES_DIAG, sprintf("G_boxcox_%s.png", nm)),
        width=7, height=5, units="in", res=200)
    bc <- boxcox(m, lambda=seq(-2, 2, by=0.1),
                 main=paste("Box-Cox:", o$label))
    lambda_opt <- bc$x[which.max(bc$y)]
    dev.off()
    cat(sprintf("  %s: optimal lambda = %.2f\n", o$label, lambda_opt))
    if (abs(lambda_opt - 1) < 0.2)
      cat("    lambda ~ 1: no transformation needed\n")
    else if (abs(lambda_opt - 0.5) < 0.2)
      cat("    lambda ~ 0.5: square root transformation suggested\n")
    else if (abs(lambda_opt) < 0.1)
      cat("    lambda ~ 0: log transformation suggested\n")
    else
      cat(sprintf("    lambda = %.2f: consider power transformation\n", lambda_opt))
  } else {
    cat(sprintf("  %s: min value = %.2f (<=0), Box-Cox not applicable\n",
                o$label, min_val))
  }
  cat("\n")
}

## ============================================================
## H. VARIANCE INFLATION FACTORS (multicollinearity)
## ============================================================
msg("H. Multicollinearity check...")

cat("\n=== H. VARIANCE INFLATION FACTORS ===\n\n")
for (nm in names(outcomes)) {
  o <- outcomes[[nm]]
  m <- models[[nm]]
  cat(sprintf("%-40s\n", o$label))
  tryCatch({
    v <- vif(m)
    ## GVIF for factors — use GVIF^(1/(2*Df)) for comparison
    if (is.matrix(v)) {
      v_adj <- v[,"GVIF^(1/(2*Df))"]^2
      cat("  GVIF (adjusted):\n")
    } else {
      v_adj <- v
      cat("  VIF:\n")
    }
    for (nm2 in names(v_adj))
      cat(sprintf("    %-40s: %.3f%s\n", nm2, v_adj[nm2],
                  ifelse(v_adj[nm2]>5," *** HIGH","" )))
  }, error=function(e) cat("  Error:", e$message, "\n"))
  cat("\n")
}

## ============================================================
## I. SUMMARY AND RECOMMENDATION
## ============================================================
cat("\n")
cat(rep("=",65),"\n",sep="")
cat("DIAGNOSTIC SUMMARY AND MODEL RECOMMENDATIONS\n")
cat(rep("=",65),"\n\n",sep="")

cat(
  "Based on the diagnostics above, the following issues are common
in EHR-derived CKD eGFR data and likely affect your models:

1. NON-NORMALITY OF RESIDUALS
   Expected given:
   - Large right-skewed tails in eGFR slope (some patients have
     very steep decline or apparent improvement)
   - Ceiling effect at eGFR = 90 creating left truncation
   - Heterogeneous cluster sizes (see cluster-size table above)
   At this sample size, OLS estimates are consistent by CLT, but
   inference depends on the robust SE correction already applied.
   Residual non-normality does NOT invalidate OLS with robust SEs
   at this sample size.

2. HETEROSCEDASTICITY
   Already addressed by HC3 robust standard errors. The BP test
   results indicate heteroscedasticity is present (as expected),
   but robust SEs directly correct for this.

3. CEILING EFFECT (eGFR capped at 90)
   This is the most serious structural issue. If a substantial
   proportion of patients have eGFR = 90 (the measurement ceiling
   in your PBST model), OLS will underestimate true effects for
   patients above the ceiling. The appropriate model depends on
   what % are at the ceiling:

   < 5% at ceiling:  OLS with robust SEs is acceptable
   5-15% at ceiling: Tobit regression (censored normal model)
   > 15% at ceiling: Tobit or quantile regression

4. NON-LINEARITY
   If component-plus-residual plots show non-linear relationships
   for age_baseline or baseline_egfr, consider:
   - Adding a quadratic term: I(age_baseline^2)
   - Using restricted cubic splines (rcs() from rms package)

5. INFLUENTIAL OBSERVATIONS
   At this sample size, even a large number of high Cook's distance
   points has minimal impact on estimates. Check whether the
   most extreme outliers are data entry errors.

RECOMMENDED APPROACHES BY OUTCOME:

  expected_slope:
    - OLS with robust SEs is appropriate (no ceiling; see R^2 in the slope table)
    - Consider quantile regression at median as robustness check
    - The low R^2 is the main finding, not a model failure

  pred_mean_egfr_last:
    - Check % at ceiling (eGFR=90) from output above
    - If >5%: fit Tobit model as sensitivity analysis
    - Primary: OLS with robust SEs; sensitivity: Tobit

  nadir_egfr:
    - Same as pred_mean_egfr_last — ceiling check is critical
    - Nadir is more likely to avoid ceiling (it is the LOWEST
      eGFR recorded, so ceiling pile-up less likely)
    - OLS with robust SEs likely appropriate

NEXT STEPS:
  1. Review the diagnostic plots in diagnostics/
  2. Check the ceiling % output from Section F above
  3. If ceiling is >5% for egfr_last or nadir:
       Run: Article3_TobitSensitivity.R (to be created)
  4. If non-linearity detected:
       Refit adding I(age_baseline^2) and check AIC
  5. Report OLS as primary; Tobit/quantile as sensitivity
\n")

cat(rep("=",65),"\n",sep="")
msg("Article3_ModelDiagnostics.R complete.")
cat("Output plots saved to:", PATH_FIGURES_DIAG, "\n")





## ============================================================
## Article3_FinalModels.R
##
## Final models based on diagnostic assessment
##
## expected_slope      -> OLS + HC3 robust SE
## pred_mean_egfr_last -> Tobit (right censored at 90)
## nadir_egfr          -> Tobit (right censored at 90)
## ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lmtest)
  library(sandwich)
  library(AER)      # Tobit
})

ensure_output_dirs()

## ============================================================
## MODEL BUILDERS
## ============================================================

build_lm_models <- function(outcome_var, data) {
  
  f1 <- as.formula(
    paste(outcome_var, "~ cluster")
  )
  
  f2 <- as.formula(
    paste(outcome_var,
          "~ cluster + age_baseline")
  )
  
  f3 <- as.formula(
    paste(outcome_var,
          "~ cluster + age_baseline + sex")
  )
  
  f4 <- as.formula(
    paste(outcome_var,
          "~ cluster + age_baseline + sex + baseline_egfr")
  )
  
  f5 <- as.formula(
    paste(outcome_var,
          "~ cluster + age_baseline + sex + baseline_egfr",
          "+ drug_ppi + drug_nsaid + drug_statin",
          "+ drug_metformin + drug_ace_arb")
  )
  
  list(
    models = list(
      lm(f1, data=data),
      lm(f2, data=data),
      lm(f3, data=data),
      lm(f4, data=data),
      lm(f5, data=data)
    ),
    names = c(
      "M1: Cluster only",
      "M2: + Age",
      "M3: + Age + Gender",
      "M4: + Age + Gender + Baseline eGFR",
      "M5: + Age + Gender + Baseline eGFR + Medications"
    )
  )
}

## ============================================================
## TOBIT MODELS
## ============================================================

build_tobit_models <- function(outcome_var,
                               data,
                               upper_limit = 90) {
  
  f1 <- as.formula(
    paste(outcome_var, "~ cluster")
  )
  
  f2 <- as.formula(
    paste(outcome_var,
          "~ cluster + age_baseline")
  )
  
  f3 <- as.formula(
    paste(outcome_var,
          "~ cluster + age_baseline + sex")
  )
  
  f4 <- as.formula(
    paste(outcome_var,
          "~ cluster + age_baseline + sex + baseline_egfr")
  )
  
  f5 <- as.formula(
    paste(outcome_var,
          "~ cluster + age_baseline + sex + baseline_egfr",
          "+ drug_ppi + drug_nsaid + drug_statin",
          "+ drug_metformin + drug_ace_arb")
  )
  
  list(
    models = list(
      tobit(f1, data=data, right=upper_limit),
      tobit(f2, data=data, right=upper_limit),
      tobit(f3, data=data, right=upper_limit),
      tobit(f4, data=data, right=upper_limit),
      tobit(f5, data=data, right=upper_limit)
    ),
    names = c(
      "M1: Cluster only",
      "M2: + Age",
      "M3: + Age + Gender",
      "M4: + Age + Gender + Baseline eGFR",
      "M5: + Age + Gender + Baseline eGFR + Medications"
    )
  )
}

## ============================================================
## EXTRACT OLS (HC3 ROBUST)
## ============================================================

extract_lm_robust <- function(model, model_name) {
  vcov_hc3 <- vcovHC(model, type = "HC3")
  ct <- coeftest(model, vcov = vcov_hc3)
  ci <- coefci(model, vcov. = vcov_hc3, level = 0.95)
  s  <- summary(model)
  
  data.frame(
    model     = model_name,
    term      = rownames(ct),
    estimate  = ct[, 1],
    se        = ct[, 2],
    statistic = ct[, 3],
    p_value   = ct[, 4],
    ci_low    = ci[, 1],
    ci_high   = ci[, 2],
    n         = nobs(model),
    r2        = s$r.squared,
    adj_r2    = s$adj.r.squared,
    row.names = NULL
  )
}

## ============================================================
## EXTRACT TOBIT
## ============================================================

## Replace pseudo-R2 with LR chi-square vs null
extract_tobit <- function(model, model_name, upper_limit = 90,
                          data = analysis_data) {
  sm       <- summary(model)
  coef_tab <- sm$coefficients
  coef_tab <- coef_tab[!rownames(coef_tab) %in% "Log(scale)", , drop = FALSE]
  
  ## Likelihood ratio statistic vs null (intercept-only) model.
  ## REVISION FIX: the previous version computed -2 * (LL_full - LL_null)
  ## (wrong sign) and fitted the null model on all rows of `data`, including
  ## rows the full model had dropped. The null model is now fitted on the
  ## full model's own censored response (model$y), so both models use
  ## exactly the same observations, and LR = 2 * (LL_full - LL_null).
  y_resp <- model$y
  if (is.null(y_resp)) stop("Tobit model has no stored response (model$y).")
  null_mod  <- survival::survreg(y_resp ~ 1, dist = "gaussian")
  ll_full   <- as.numeric(logLik(model))
  ll_null   <- as.numeric(logLik(null_mod))
  lr_stat   <- 2 * (ll_full - ll_null)
  df_diff   <- length(coef(model)) - length(coef(null_mod))
  lr_pvalue <- pchisq(lr_stat, df = df_diff, lower.tail = FALSE)
  
  ci_low  <- coef_tab[, 1] - 1.96 * coef_tab[, 2]
  ci_high <- coef_tab[, 1] + 1.96 * coef_tab[, 2]
  
  data.frame(
    model     = model_name,
    term      = rownames(coef_tab),
    estimate  = coef_tab[, 1],
    se        = coef_tab[, 2],
    statistic = coef_tab[, 3],
    p_value   = coef_tab[, 4],
    ci_low    = ci_low,
    ci_high   = ci_high,
    n         = nobs(model),
    ll        = round(ll_full, 2),
    lr_chi2   = round(lr_stat, 2),
    lr_df     = df_diff,
    lr_p      = lr_pvalue,
    r2        = NA_real_,   # not reported — see table note
    adj_r2    = NA_real_,
    row.names = NULL
  )
}

## ============================================================
## FORMAT TABLE
## ============================================================

format_results <- function(results) {
  
  ## Wide coefficient table
  wide <- results %>%
    mutate(
      sig = case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01  ~ "**",
        p_value < 0.05  ~ "*",
        p_value < 0.10  ~ ".",
        TRUE            ~ ""
      ),
      estimate_ci = sprintf("%.3f [%.3f, %.3f]%s",
                            estimate, ci_low, ci_high, sig)
    ) %>%
    dplyr::select(term, model, estimate_ci) %>%
    pivot_wider(names_from = model, values_from = estimate_ci)
  
  ## Model fit summary — one row per model
  ## Handle both OLS (has r2/adj_r2) and Tobit (has ll/lr_chi2)
  has_r2  <- "r2"     %in% names(results) &&
    any(!is.na(results$r2))
  has_lr  <- "lr_chi2" %in% names(results) &&
    any(!is.na(results$lr_chi2))
  
  fit <- results %>%
    distinct(model, n,
             r2     = if ("r2"      %in% names(.)) r2      else NA_real_,
             adj_r2 = if ("adj_r2"  %in% names(.)) adj_r2  else NA_real_,
             ll     = if ("ll"      %in% names(.)) ll      else NA_real_,
             lr_chi2= if ("lr_chi2" %in% names(.)) lr_chi2 else NA_real_,
             lr_df  = if ("lr_df"   %in% names(.)) lr_df   else NA_integer_,
             lr_p   = if ("lr_p"    %in% names(.)) lr_p    else NA_real_)
  
  make_fit_row <- function(label, values) {
    df <- data.frame(t(values))
    names(df) <- fit$model
    df$term   <- label
    dplyr::select(df, term, everything())
  }
  
  n_row <- make_fit_row(
    "N observations",
    format(fit$n, big.mark = ",")
  )
  
  fit_rows <- list(n_row)
  
  if (has_r2) {
    fit_rows <- c(fit_rows, list(
      make_fit_row("R\u00b2",
                   ifelse(is.na(fit$r2), "\u2014",
                          sprintf("%.4f", fit$r2))),
      make_fit_row("Adjusted R\u00b2",
                   ifelse(is.na(fit$adj_r2), "\u2014",
                          sprintf("%.4f", fit$adj_r2)))
    ))
  }
  
  if (has_lr) {
    fit_rows <- c(fit_rows, list(
      make_fit_row("Log-likelihood",
                   ifelse(is.na(fit$ll), "\u2014",
                          sprintf("%.2f", fit$ll))),
      make_fit_row("LR \u03c7\u00b2 (vs null)",
                   ifelse(is.na(fit$lr_chi2), "\u2014",
                          sprintf("%.2f", fit$lr_chi2))),
      make_fit_row("LR df",
                   ifelse(is.na(fit$lr_df), "\u2014",
                          as.character(fit$lr_df))),
      make_fit_row("LR p-value",
                   ifelse(is.na(fit$lr_p), "\u2014",
                          ifelse(fit$lr_p < 0.001, "< 0.001",
                                 sprintf("%.4f", fit$lr_p))))
    ))
  }
  
  bind_rows(wide, fit_rows)
}


## ============================================================
## HOLM CORRECTION (revision): adjusts the p-values of the
## 7 cluster-vs-reference contrasts within each model.
## Covariate p-values are left unadjusted (p_holm = NA).
## ============================================================

add_holm <- function(results) {
  results %>%
    group_by(model) %>%
    mutate(
      is_cluster = grepl("^cluster", term),
      p_holm     = ifelse(is_cluster,
                          p.adjust(ifelse(is_cluster, p_value, NA_real_), method = "holm"),
                          NA_real_)
    ) %>%
    ungroup() %>%
    dplyr::select(-is_cluster)
}

## ============================================================
## ANALYSIS DATASET
## ============================================================

analysis_data <- model_data %>%
  filter(
    !is.na(cluster),
    !is.na(age_baseline),
    !is.na(sex),
    !is.na(baseline_egfr),
    !is.na(drug_ppi),
    !is.na(drug_nsaid),
    !is.na(drug_statin),
    !is.na(drug_metformin),
    !is.na(drug_ace_arb)
  )

## ============================================================
## OUTCOME 1
## OLS + HC3
## ============================================================

mods_slope <- build_lm_models(
  "expected_slope",
  analysis_data
)

results_slope <- bind_rows(
  mapply(
    extract_lm_robust,
    mods_slope$models,
    mods_slope$names,
    SIMPLIFY=FALSE
  )
)

results_slope <- add_holm(results_slope)

write.csv(
  results_slope,
  file.path(PATH_TABLES, "final_expected_slope.csv"),
  row.names=FALSE
)

## ============================================================
## OUTCOME 2
## TOBIT
## ============================================================

mods_egfr <- build_tobit_models(
  "pred_mean_egfr_last",
  analysis_data,
  upper_limit=90
)

results_egfr <- bind_rows(
  mapply(
    extract_tobit,
    mods_egfr$models,
    mods_egfr$names,
    MoreArgs = list(upper_limit = 90, data = analysis_data),
    SIMPLIFY = FALSE
  )
)

results_egfr <- add_holm(results_egfr)

write.csv(
  results_egfr,
  file.path(PATH_TABLES, "final_pred_mean_egfr_last.csv"),
  row.names=FALSE
)

## ============================================================
## OUTCOME 3
## TOBIT
## ============================================================

mods_nadir <- build_tobit_models(
  "nadir_egfr",
  analysis_data,
  upper_limit=90
)

results_nadir <- bind_rows(
  mapply(
    extract_tobit,
    mods_nadir$models,
    mods_nadir$names,
    MoreArgs = list(upper_limit = 90, data = analysis_data),
    SIMPLIFY = FALSE
  )
)

results_nadir <- add_holm(results_nadir)

write.csv(
  results_nadir,
  file.path(PATH_TABLES, "final_nadir_egfr.csv"),
  row.names=FALSE
)

## ============================================================
## PUBLICATION TABLES
## ============================================================

table_slope <- format_results(results_slope)
table_egfr  <- format_results(results_egfr)
table_nadir <- format_results(results_nadir)

write.csv(
  table_slope,
  file.path(PATH_TABLES, "table_expected_slope.csv"),
  row.names=FALSE
)

write.csv(
  table_egfr,
  file.path(PATH_TABLES, "table_pred_mean_egfr_last.csv"),
  row.names=FALSE
)

write.csv(
  table_nadir,
  file.path(PATH_TABLES, "table_nadir_egfr.csv"),
  row.names=FALSE
)

## ============================================================
## CONSOLE SUMMARY (for checking against the manuscript tables)
## ============================================================

show_m4 <- function(res, label) {
  cat("\n=== ", label, " — M4 cluster terms (Holm-adjusted p) ===\n", sep = "")
  res %>%
    filter(model == "M4: + Age + Gender + Baseline eGFR", grepl("^cluster", term)) %>%
    transmute(term = sub("^cluster", "", term),
              estimate = round(estimate, 3), ci_low = round(ci_low, 3),
              ci_high = round(ci_high, 3), p = signif(p_value, 3),
              p_holm = signif(p_holm, 3)) %>%
    print(row.names = FALSE)
}
show_m4(results_slope, "Slope (OLS, HC3)")
show_m4(results_egfr,  "Model-estimated eGFR at last observation (Tobit)")
show_m4(results_nadir, "Nadir eGFR (Tobit)")

cat("\n=== Tobit fit statistics (corrected LR) ===\n")
bind_rows(
  results_egfr  %>% mutate(outcome = "egfr_last"),
  results_nadir %>% mutate(outcome = "nadir")
) %>%
  distinct(outcome, model, n, ll, lr_chi2, lr_df, lr_p) %>%
  print(row.names = FALSE)

cat("\nAnalysis complete.\n")






