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
## Analysis3_MSA.R
## Multichannel Sequence Analysis (MSA)
## Following Emery & Berchtold (2023)
##
## SECTION A — Data preparation (Steps 1–7, including Step 5b carry-forward)
##   Input:  analysis_table_5yr (from Article3_comorbidities.R)
##   Output: sequence_data_wide (25 binary cols + patient vars)
##
## SECTION B — MSA pipeline
##   Step 1  Create sequence objects (TraMineR)
##   Step 2  Check channel association (Cronbach alpha + PCA)
##   Step 3  Multichannel dissimilarity matrix (seqdistmc)
##   Step 4  Hierarchical clustering (Ward.D2)
##   Step 5  Optimal cluster number (ASW + HC, k = 2-15)
##   Step 6  Cluster profiles (prevalence, slope, CKD stage)
##
## Saved outputs:
##   msa_dendrogram.png        (Step 4b)
##   msa_cluster_quality.png   (Step 5b)
## ============================================================

library(dplyr)
library(tidyr)
library(lubridate)

## Disease groups and years of interest
MSA_GROUPS <- c("04", "09", "10", "11", "14")
MSA_YEARS  <- 1:5

## Expected column names in the final wide table (group-first ordering)
expected_cols <- paste0(
  rep(paste0("g", MSA_GROUPS), each = length(MSA_YEARS)),
  "_y",
  rep(MSA_YEARS, times = length(MSA_GROUPS))
)

## ------------------------------------------------------------
## Step 1 — Filter to the 5-year pre-index window
## Keep rows where: index_date - 1826 <= admission_datetime < index_date
## ------------------------------------------------------------
seq_filtered <- analysis_table_5yr %>%
  mutate(
    admission_datetime = as.Date(admission_datetime),
    index_date         = as.Date(index_date)
  ) %>%
  filter(
    admission_datetime <  index_date,
    admission_datetime >= index_date - 1826
  )

## ------------------------------------------------------------
## Step 2 — Filter to the 5 disease groups of interest
## ------------------------------------------------------------
seq_filtered <- seq_filtered %>%
  filter(bno_group_no %in% MSA_GROUPS)

## ------------------------------------------------------------
## Step 3 — Assign each record to an annual time step
## years_before_index: 1 = year immediately before index date,
##                     5 = year 5-to-4 years before index date
## ------------------------------------------------------------
seq_filtered <- seq_filtered %>%
  mutate(
    days_before        = as.numeric(as.Date(index_date) - as.Date(admission_datetime)),
    years_before_index = as.integer(pmin(ceiling(days_before / 365.25), 5L))
  ) %>%
  filter(years_before_index >= 1L, years_before_index <= 5L)

## ------------------------------------------------------------
## Step 4 — Binary presence indicator per patient x group x year
## 1 if any diagnosis exists for that combination, 0 otherwise
## ------------------------------------------------------------
seq_binary <- seq_filtered %>%
  distinct(patient_id, bno_group_no, years_before_index) %>%
  mutate(present = 1L)

## ------------------------------------------------------------
## Step 5 — Pivot to wide format (25 binary columns)
## Columns named g{bno_group_no}_y{years_before_index}
## All 25 columns present for every patient; missing = 0
## ------------------------------------------------------------
seq_wide <- seq_binary %>%
  mutate(col_name = paste0("g", bno_group_no, "_y", years_before_index)) %>%
  select(patient_id, col_name, present) %>%
  pivot_wider(
    names_from  = col_name,
    values_from = present,
    values_fill = 0L
  )

## Add any of the 25 columns absent from the pivot (no patient had that combo)
missing_cols <- setdiff(expected_cols, names(seq_wide))
seq_wide[missing_cols] <- 0L
seq_wide <- seq_wide %>% select(patient_id, all_of(expected_cols))

## ------------------------------------------------------------
## Step 5b — Carry-forward transformation (chronic disease persistence)
##
## Rationale: all five BNO channels represent chronic disease groups.
## Once a disease is established (i.e., present in any annual time step),
## it is assumed to persist in all subsequent (more recent) time steps,
## regardless of whether a diagnosis code was recorded in those years.
## This reflects the clinical reality that absence of a code does not
## indicate resolution of a chronic condition.
##
## Time order: y5 = 5 years before index (oldest)
##             y1 = 1 year before index  (most recent)
## Carry direction: y5 -> y4 -> y3 -> y2 -> y1 (left to right)
##
## Method: for each channel and each consecutive year pair, set the
## later year to 1 if either the later OR the earlier year is 1.
## Applied iteratively so that a 1 at y5 propagates through to y1.
## ------------------------------------------------------------

cat("\n--- Step 5b: Carry-forward transformation (chronic disease persistence) ---\n\n")

channels_cf   <- paste0("g", MSA_GROUPS)       # g04, g09, g10, g11, g14
time_steps_cf <- paste0("y", 5:1)              # y5 -> y4 -> y3 -> y2 -> y1

## Record pre-transformation prevalence for comparison
pre_cf_prev <- sapply(expected_cols, function(col) mean(seq_wide[[col]]))

## Apply carry-forward iteratively within each channel
for (ch in channels_cf) {
  for (i in 2:length(time_steps_cf)) {
    current_col  <- paste0(ch, "_", time_steps_cf[i])      # e.g. g04_y4
    previous_col <- paste0(ch, "_", time_steps_cf[i - 1])  # e.g. g04_y5
    seq_wide[[current_col]] <- as.integer(
      seq_wide[[current_col]] == 1L |
        seq_wide[[previous_col]] == 1L
    )
  }
}

## Post-transformation prevalence
post_cf_prev <- sapply(expected_cols, function(col) mean(seq_wide[[col]]))

## Summary report
cat("Prevalence change after carry-forward (proportion of patients with 1):\n\n")
cat(sprintf("  %-15s  %8s  %8s  %8s\n", "Column", "Before", "After", "Delta"))
cat(sprintf("  %s\n", paste(rep("-", 46), collapse = "")))
for (col in expected_cols) {
  cat(sprintf("  %-15s  %8.3f  %8.3f  %+8.3f\n",
              col,
              pre_cf_prev[col],
              post_cf_prev[col],
              post_cf_prev[col] - pre_cf_prev[col]))
}
cat("\n")

## Verification: after carry-forward, no patient should have
## a 1 followed by a 0 in any channel (zero violations expected)
cat("Verification: patients with a '1->0' transition after carry-forward (must be 0):\n")
for (ch in channels_cf) {
  cols <- paste0(ch, "_", time_steps_cf)
  violations <- sum(apply(seq_wide[, cols], 1, function(row) any(diff(row) < 0)))
  cat(sprintf("  Channel %s: %d violations\n", ch, violations))
}
cat("\n")

## ------------------------------------------------------------
## Step 6 — Merge back patient-level variables
## Left join keeps all patients from analysis_table_5yr;
## patients with no records in the 5 groups get 0 for all binary columns
## ------------------------------------------------------------
## One row per patient: kidney outcomes, comorbidity index, nadir, baseline eGFR, drugs, demographics
patient_level <- analysis_table_5yr %>%
  mutate(patient_id = as.character(patient_id)) %>%
  group_by(patient_id) %>%
  slice(1) %>%
  ungroup() %>%
  select(
    patient_id,
    any_of(c(
      "expected_slope", "pred_mean_egfr_last", "egfr_stage", "ckd_stage",
      "risk", "index_date", "ckd_group",
      "nadir_egfr", "nadir_confirmed", "nadir_method",
      "baseline_egfr", "baseline_n_meas", "baseline_confirmed",
      "drug_ppi", "drug_nsaid", "drug_statin", "drug_metformin", "drug_ace_arb"
    ))
  )

demog_covars <- demog_full_cohort %>%
  transmute(
    patient_id = as.character(patient_id),
    sex          = as.character(gender),
    age_baseline = age_baseline
  ) %>%
  distinct(patient_id, .keep_all = TRUE)

patient_vars <- patient_level %>%
  left_join(demog_covars, by = "patient_id") %>%
  distinct(patient_id, .keep_all = TRUE)

sequence_data_wide <- patient_vars %>%
  left_join(seq_wide, by = "patient_id") %>%
  mutate(across(all_of(expected_cols), ~ replace_na(.x, 0L)))

## ------------------------------------------------------------
## Step 7 — Validate
## ------------------------------------------------------------

cat("--- Validation ---\n\n")

cat("Rows in sequence_data_wide:              ", nrow(sequence_data_wide), "\n")
cat("Unique patients in analysis_table_5yr:   ", n_distinct(analysis_table_5yr$patient_id), "\n\n")

cat("Column names:\n")
print(names(sequence_data_wide))
cat("\n")

cat("Summary of 25 binary columns:\n")
print(summary(sequence_data_wide[, expected_cols]))
cat("\n")

n_all_zero <- sequence_data_wide %>%
  filter(rowSums(across(all_of(expected_cols))) == 0) %>%
  nrow()
cat("Patients with all 25 columns == 0:       ", n_all_zero, "\n")

## ============================================================
## MULTICHANNEL SEQUENCE ANALYSIS PIPELINE
## Following Emery & Berchtold (2023)
## Packages: TraMineR, TraMineRextras, WeightedCluster
## ============================================================

## ------------------------------------------------------------
## Package installation and loading
## Posit PPM provides pre-built arm64 binaries, avoiding
## Fortran/compilation failures on macOS Apple Silicon.
## ------------------------------------------------------------
posit_repo <- "https://packagemanager.posit.co/cran/latest"

all_pkgs <- c("vegan", "vegclust", "TraMineR", "TraMineRextras")
new_pkgs <- all_pkgs[!all_pkgs %in% installed.packages()[, "Package"]]
if (length(new_pkgs) > 0) {
  install.packages(
    new_pkgs,
    repos        = posit_repo,
    dependencies = TRUE
  )
}

library(TraMineR)
library(TraMineRextras)


## ============================================================
## STEP 1 — Create sequence objects (one per channel)
## Columns ordered from furthest to closest to index date:
##   y5, y4, y3, y2, y1
## ============================================================

channel_groups <- c("04", "09", "10", "11", "14")

## Helper: extract columns for one channel in time order y5 → y1
get_channel_cols <- function(grp) {
  paste0("g", grp, "_y", 5:1)
}

## seqdef() parameters common to all channels
seq_alphabet <- c(0, 1)
seq_states   <- c("absent", "present")
seq_labels   <- c("Absent", "Present")

## Create individual sequence objects
seq_g04 <- seqdef(
  sequence_data_wide[, get_channel_cols("04")],
  alphabet = seq_alphabet,
  states   = seq_states,
  labels   = seq_labels,
  xtstep   = 1
)

seq_g09 <- seqdef(
  sequence_data_wide[, get_channel_cols("09")],
  alphabet = seq_alphabet,
  states   = seq_states,
  labels   = seq_labels,
  xtstep   = 1
)

seq_g10 <- seqdef(
  sequence_data_wide[, get_channel_cols("10")],
  alphabet = seq_alphabet,
  states   = seq_states,
  labels   = seq_labels,
  xtstep   = 1
)

seq_g11 <- seqdef(
  sequence_data_wide[, get_channel_cols("11")],
  alphabet = seq_alphabet,
  states   = seq_states,
  labels   = seq_labels,
  xtstep   = 1
)

seq_g14 <- seqdef(
  sequence_data_wide[, get_channel_cols("14")],
  alphabet = seq_alphabet,
  states   = seq_states,
  labels   = seq_labels,
  xtstep   = 1
)

## Named list of all 5 sequence objects
seq_list <- list(
  g04 = seq_g04,
  g09 = seq_g09,
  g10 = seq_g10,
  g11 = seq_g11,
  g14 = seq_g14
)

## ------------------------------------------------------------
## Print summary of each channel: state distributions over time
## ------------------------------------------------------------
channel_labels <- c(
  g04 = "g04 — Endocrine, nutritional & metabolic diseases (E00-E90)",
  g09 = "g09 — Diseases of the circulatory system (I00-I99)",
  g10 = "g10 — Diseases of the respiratory system (J00-J99)",
  g11 = "g11 — Diseases of the digestive system (K00-K93)",
  g14 = "g14 — Diseases of the genitourinary system (N00-N99)"
)

cat("\n--- STEP 1: Sequence object summaries ---\n\n")
for (nm in names(seq_list)) {
  cat("Channel:", channel_labels[nm], "\n")
  print(summary(seq_list[[nm]]))
  cat("\n")
}

## ============================================================
## STEP 2 — Check association between channels
## Following Piccarreta (2017) & Emery & Berchtold (2023)
## ============================================================

## ------------------------------------------------------------
## 2a — Pairwise optimal matching distance matrices per channel
##      method = "OM", constant substitution cost, indel = 0.5,
##      normalised to sequence length
## ------------------------------------------------------------
cat("\n--- STEP 2a: Computing OM distance matrices ---\n")

dist_g04 <- seqdist(seq_g04, method = "OM", sm = "CONSTANT", indel = 0.5, norm = TRUE)
dist_g09 <- seqdist(seq_g09, method = "OM", sm = "CONSTANT", indel = 0.5, norm = TRUE)
dist_g10 <- seqdist(seq_g10, method = "OM", sm = "CONSTANT", indel = 0.5, norm = TRUE)
dist_g11 <- seqdist(seq_g11, method = "OM", sm = "CONSTANT", indel = 0.5, norm = TRUE)
dist_g14 <- seqdist(seq_g14, method = "OM", sm = "CONSTANT", indel = 0.5, norm = TRUE)

cat("Distance matrices computed for all 5 channels.\n")

## ------------------------------------------------------------
## 2b — Extract upper triangular values; bind into a matrix
##      Each column = one channel (d_1, ..., d_5 in Piccarreta)
## ------------------------------------------------------------
cat("\n--- STEP 2b: Building dist_matrix from upper triangles ---\n")

upper_tri_vals <- function(d) d[upper.tri(d)]

dist_matrix <- cbind(
  g04 = upper_tri_vals(dist_g04),
  g09 = upper_tri_vals(dist_g09),
  g10 = upper_tri_vals(dist_g10),
  g11 = upper_tri_vals(dist_g11),
  g14 = upper_tri_vals(dist_g14)
)

cat("dist_matrix dimensions:", nrow(dist_matrix), "pairs x", ncol(dist_matrix), "channels\n")

## ------------------------------------------------------------
## 2c — Cronbach's alpha on dist_matrix (psych package)
## ------------------------------------------------------------
cat("\n--- STEP 2c: Cronbach's alpha ---\n")

if (!"psych" %in% installed.packages()[, "Package"]) {
  install.packages("psych", repos = posit_repo, type = "binary")
}
library(psych)

# Sample rows for Cronbach's alpha computation
# Full matrix is too large — sample is statistically equivalent
# with n > 10,000 patients (Emery & Berchtold 2023)
set.seed(42)
n_sample <- 5000
sample_idx <- sample(nrow(dist_matrix), n_sample)
dist_matrix_sample <- dist_matrix[sample_idx, ]

# Compute Cronbach's alpha on sampled matrix
alpha_result <- psych::alpha(dist_matrix_sample)

cat("Overall Cronbach's alpha: ", round(alpha_result$total$raw_alpha, 3), "\n\n")
cat("Alpha if item deleted (per channel):\n")
print(round(alpha_result$alpha.drop[, "raw_alpha", drop = FALSE], 3))

## ------------------------------------------------------------
## 2d — PCA on dist_matrix
## ------------------------------------------------------------
cat("\n--- STEP 2d: PCA on dist_matrix ---\n")

pca_result <- prcomp(dist_matrix, scale. = TRUE)

pca_summary <- summary(pca_result)
cat("Proportion of variance explained by each PC:\n")
print(round(pca_summary$importance, 3))

cat("\nLoadings of PC1 and PC2:\n")
print(round(pca_result$rotation[, 1:2], 3))

pc1_var <- pca_summary$importance["Proportion of Variance", "PC1"]
cat("\nPC1 explains", round(pc1_var * 100, 1), "% of total variance.\n")
if (pc1_var >= 0.5) {
  cat("=> The first component alone summarises the majority of variance across channels.\n")
} else {
  cat("=> The first component does NOT summarise the majority of variance alone; multiple components are needed.\n")
}

## ------------------------------------------------------------
## 2e — Interpretation of association between channels
## ------------------------------------------------------------
cat("\n--- STEP 2e: Interpretation ---\n")

overall_alpha <- alpha_result$total$raw_alpha
pc1_loadings  <- abs(pca_result$rotation[, "PC1"])
low_loading_threshold <- 0.3

cat("Overall Cronbach's alpha =", round(overall_alpha, 3), "\n")
if (overall_alpha > 0.3) {
  cat("=> Alpha > 0.3: the channels are sufficiently associated.",
      "A joint multichannel analysis appears justified.\n")
} else {
  cat("=> Alpha <= 0.3: the channels show weak linear association.",
      "Consider whether a joint analysis is appropriate.\n")
}

cat("\nPC1 loadings by channel:\n")
for (ch in names(pc1_loadings)) {
  flag <- if (pc1_loadings[ch] < low_loading_threshold) "  <-- LOW: potentially unrelated to other channels" else ""
  cat(sprintf("  %s: %.3f%s\n", ch, pc1_loadings[ch], flag))
}

## ============================================================
## STEP 3 — Compute multichannel dissimilarity matrix
## seqdistmc() combines all 5 channels into a single pairwise
## dissimilarity matrix (MSA approach, Emery & Berchtold 2023)
## ============================================================
cat("\n--- STEP 3: Multichannel dissimilarity matrix (seqdistmc) ---\n")

dist_mc <- seqdistmc(
  channels = seq_list,
  method   = "OM",
  sm       = "CONSTANT",
  indel    = 0.5,
  norm     = TRUE
)

cat("Dimensions of dist_mc:", nrow(dist_mc), "x", ncol(dist_mc), "\n\n")

mc_vals <- dist_mc[upper.tri(dist_mc)]
cat("Distribution of pairwise multichannel distances:\n")
cat(sprintf("  Min:    %.4f\n", min(mc_vals)))
cat(sprintf("  Median: %.4f\n", median(mc_vals)))
cat(sprintf("  Mean:   %.4f\n", mean(mc_vals)))
cat(sprintf("  Max:    %.4f\n", max(mc_vals)))

## ============================================================
## STEP 4 — Hierarchical clustering with Ward's criterion
## Ward.D2 implements the true Ward (1963) criterion as in
## Murtagh & Legendre (2014), used by Emery & Berchtold (2023)
## ============================================================

## ------------------------------------------------------------
## 4a — Hierarchical clustering on dist_mc
## ------------------------------------------------------------
cat("\n--- STEP 4a: Hierarchical clustering (Ward.D2) ---\n")

hc_ward <- hclust(as.dist(dist_mc), method = "ward.D2")
cat("Clustering complete. Number of observations:", length(hc_ward$order), "\n")

## ------------------------------------------------------------
## 4b — Dendrogram plot (display + save to file)
## ------------------------------------------------------------
cat("\n--- STEP 4b: Plotting dendrogram ---\n")

.plot_dendrogram <- function() {
  plot(
    hc_ward,
    labels = FALSE,
    hang   = -1,
    main   = "Multichannel Sequence Analysis \u2014 Ward D2 Dendrogram",
    xlab   = "Patients",
    ylab   = "Height",
    sub    = ""
  )
}

## Display in RStudio viewer
.plot_dendrogram()

## Save to file
png(file.path(PATH_FIGURES, "msa_dendrogram.png"), width = 15, height = 7, units = "in", res = 300)
.plot_dendrogram()
dev.off()
cat("Saved: msa_dendrogram.png\n")

## ------------------------------------------------------------
## 4c — Cut tree for k = 2 to 15; store in cluster_solutions
## ------------------------------------------------------------
cat("\n--- STEP 4c: Cutting dendrogram for k = 2 to 15 ---\n")

k_range <- 2:15

cluster_solutions <- as.data.frame(
  sapply(k_range, function(k) cutree(hc_ward, k = k))
)
names(cluster_solutions) <- paste0("k", k_range)

cat("cluster_solutions dimensions:", nrow(cluster_solutions), "rows x",
    ncol(cluster_solutions), "columns\n")
cat("Columns:", paste(names(cluster_solutions), collapse = ", "), "\n\n")
cat("Cluster sizes per solution:\n")
for (col in names(cluster_solutions)) {
  cat(sprintf("  %s: %s\n", col,
              paste(sort(table(cluster_solutions[[col]]), decreasing = TRUE),
                    collapse = " / ")))
}

## ============================================================
## STEP 5 — Determine optimal number of clusters
## ============================================================

## ------------------------------------------------------------
## 5a — Compute cluster quality indices for k = 2 to 15
## as.clustrange() applies the hierarchical solution across k
## and computes ASW, HC and other WeightedCluster indices
## ------------------------------------------------------------
cat("\n--- STEP 5a: Cluster quality indices (k = 2 to 15) ---\n")

## Attempt to use WeightedCluster::as.clustrange; fall back to
## manual computation (cluster::silhouette for ASW, direct formula
## for Hubert's C) if the function is unavailable.

diss_obj <- as.dist(dist_mc)

clust_mat <- as.matrix(cluster_solutions)
storage.mode(clust_mat) <- "integer"

cluster_range <- tryCatch(
  WeightedCluster::as.clustrange(clust_mat, diss = diss_obj),
  error = function(e) NULL
)

if (is.null(cluster_range)) {
  ## ---- Manual fallback ----------------------------------------
  ## ASW via cluster::silhouette
  ## HC  (Hubert & Levin 1976): C = (W - W_min) / (W_max - W_min)
  ##   W     = sum of within-cluster pairwise distances
  ##   W_min = sum of the n_w smallest pairwise distances
  ##   W_max = sum of the n_w largest pairwise distances
  ## -------------------------------------------------------------
  if (!requireNamespace("cluster", quietly = TRUE))
    install.packages("cluster", repos = posit_repo)
  library(cluster)
  
  cat("WeightedCluster::as.clustrange unavailable — using manual ASW/HC.\n")
  
  d_vec <- as.vector(diss_obj)           # all n*(n-1)/2 distances
  d_sorted_asc  <- sort(d_vec)
  d_sorted_desc <- rev(d_sorted_asc)
  
  compute_hc <- function(cl, d_vec_full, diss_full) {
    n  <- attr(diss_full, "Size")
    pairs_same <- outer(cl, cl, "==")
    within_idx <- which(pairs_same[lower.tri(pairs_same)])
    nw <- length(within_idx)
    if (nw == 0 || nw == length(d_vec_full)) return(NA_real_)
    W     <- sum(d_vec_full[within_idx])
    W_min <- sum(sort(d_vec_full)[seq_len(nw)])
    W_max <- sum(sort(d_vec_full, decreasing = TRUE)[seq_len(nw)])
    (W - W_min) / (W_max - W_min)
  }
  
  asw_vals_manual <- numeric(length(k_range))
  hc_vals_manual  <- numeric(length(k_range))
  
  for (i in seq_along(k_range)) {
    k  <- k_range[i]
    cl <- cluster_solutions[[paste0("k", k)]]
    sil <- silhouette(cl, diss_obj)
    asw_vals_manual[i] <- mean(sil[, "sil_width"])
    hc_vals_manual[i]  <- compute_hc(cl, d_vec, diss_obj)
    cat(sprintf("  k = %2d  ASW = %.4f  HC = %.4f\n",
                k, asw_vals_manual[i], hc_vals_manual[i]))
  }
  
  ## Package results into a list that mirrors as.clustrange output
  cluster_range <- list(
    stats = data.frame(
      row.names = as.character(k_range),
      ASW       = asw_vals_manual,
      HC        = hc_vals_manual
    )
  )
}

print(summary(as.data.frame(cluster_range$stats)))

## ------------------------------------------------------------
## 5b — Dual-panel plot: ASW and HC across k = 2 to 15
## ASW: higher = better | HC: lower = better
## ------------------------------------------------------------
cat("\n--- STEP 5b: Plotting cluster quality indices ---\n")

stats_df  <- as.data.frame(cluster_range$stats)
k_vals    <- as.integer(gsub("[^0-9]", "", rownames(stats_df)))
k_plot    <- k_vals[k_vals >= 2]
stats_df  <- stats_df[k_vals >= 2, , drop = FALSE]

asw_vals  <- stats_df[["ASW"]]
hc_vals   <- stats_df[["HC"]]

k_max_asw <- k_plot[which.max(asw_vals)]
k_min_hc  <- k_plot[which.min(hc_vals)]

.plot_cluster_quality <- function() {
  op <- par(mfrow = c(2, 1), mar = c(4, 4, 3, 2))
  
  ## ASW panel
  plot(k_plot, asw_vals, type = "b", pch = 19, col = "steelblue",
       xlab = "Number of clusters (k)", ylab = "ASW (higher = better)",
       main = "Cluster Quality Indices by Number of Clusters")
  abline(v = k_max_asw, lty = 2, col = "steelblue")
  text(k_max_asw, max(asw_vals), labels = paste0("max k=", k_max_asw),
       pos = 4, col = "steelblue", cex = 0.8)
  grid()
  
  ## HC panel
  plot(k_plot, hc_vals, type = "b", pch = 19, col = "tomato",
       xlab = "Number of clusters (k)", ylab = "HC (lower = better)")
  abline(v = k_min_hc, lty = 2, col = "tomato")
  text(k_min_hc, min(hc_vals), labels = paste0("min k=", k_min_hc),
       pos = 4, col = "tomato", cex = 0.8)
  grid()
  
  par(op)
}

## Display in RStudio viewer
.plot_cluster_quality()

## Save to file
png(file.path(PATH_FIGURES, "msa_cluster_quality.png"), width = 12, height = 7, units = "in", res = 300)
.plot_cluster_quality()
dev.off()
cat("Saved: msa_cluster_quality.png\n")

## ------------------------------------------------------------
## 5c — Summary table: ASW, HC, cluster sizes, % per cluster
## ------------------------------------------------------------
cat("\n--- STEP 5c: Quality index summary table ---\n")

n_patients <- nrow(sequence_data_wide)

size_pct <- lapply(names(cluster_solutions), function(col) {
  tbl  <- sort(table(cluster_solutions[[col]]), decreasing = TRUE)
  size_str <- paste(as.integer(tbl), collapse = " / ")
  pct_str  <- paste(round(as.numeric(tbl) / n_patients * 100, 1), collapse = " / ")
  list(sizes = size_str, pcts = pct_str)
})

quality_table <- data.frame(
  k       = k_plot,
  ASW     = round(asw_vals, 4),
  HC      = round(hc_vals, 4),
  sizes   = sapply(size_pct, `[[`, "sizes"),
  pct     = sapply(size_pct, `[[`, "pcts"),
  stringsAsFactors = FALSE
)
rownames(quality_table) <- NULL
print(quality_table)

## ------------------------------------------------------------
## 5d — Identify candidate k values
## Local max ASW: ASW(k) > both neighbours
## Local min HC:  HC(k)  < both neighbours
## ------------------------------------------------------------
cat("\n--- STEP 5d: Candidate cluster solutions ---\n")


is_local_max <- function(x) {
  n <- length(x)
  vapply(seq_along(x), function(i) {
    left  <- if (i == 1) -Inf else x[i - 1]
    right <- if (i == n) -Inf else x[i + 1]
    x[i] > left & x[i] > right
  }, logical(1))
}

is_local_min <- function(x) {
  n <- length(x)
  vapply(seq_along(x), function(i) {
    left  <- if (i == 1) Inf else x[i - 1]
    right <- if (i == n) Inf else x[i + 1]
    x[i] < left & x[i] < right
  }, logical(1))
}

local_max_asw <- k_plot[is_local_max(asw_vals)]
local_min_hc  <- k_plot[is_local_min(hc_vals)]
dual_candidates <- intersect(local_max_asw, local_min_hc)

cat("k with highest overall ASW:        ", k_max_asw, "\n")
cat("k with lowest overall HC:          ", k_min_hc,  "\n")
cat("k as local ASW maximum:            ", paste(local_max_asw, collapse = ", "), "\n")
cat("k as local HC minimum:             ", paste(local_min_hc,  collapse = ", "), "\n")
cat("k flagged as PRIMARY candidates\n")
cat("  (local ASW max AND local HC min):",
    if (length(dual_candidates) > 0) paste(dual_candidates, collapse = ", ") else "none", "\n")

## Top 3 candidate solutions (manually selected)
top3_candidates <- c(5,8,10)
cat("\nTop 3 candidate solutions selected for further analysis:",
    paste(top3_candidates, collapse = ", "), "\n")

## ------------------------------------------------------------
## 5e — Add top-3 cluster assignments to sequence_data_wide
## ------------------------------------------------------------
cat("\n--- STEP 5e: Adding cluster assignments to sequence_data_wide ---\n")

for (k in top3_candidates) {
  col_name <- paste0("cluster_k", k)
  sequence_data_wide[[col_name]] <- factor(cluster_solutions[[paste0("k", k)]])
  cat(sprintf("  Added column '%s' — cluster sizes: %s\n",
              col_name,
              paste(table(sequence_data_wide[[col_name]]), collapse = " / ")))
}

## ============================================================
## STEP 6 — Basic cluster profile output
## ============================================================

for (k in top3_candidates) {
  
  cluster_col <- paste0("cluster_k", k)
  cl_var      <- sequence_data_wide[[cluster_col]]
  
  cat(rep("=", 60), "\n", sep = "")
  cat(sprintf("CLUSTER SOLUTION: k = %d\n", k))
  cat(rep("=", 60), "\n\n", sep = "")
  
  ## ----------------------------------------------------------
  ## 6a — Frequency table: n and % per cluster x ckd_group
  ## ----------------------------------------------------------
  cat("--- 6a: Patient counts and % by cluster and ckd_group ---\n\n")
  
  freq_tbl <- as.data.frame(
    table(cluster = cl_var,
          ckd_group = sequence_data_wide$ckd_group)
  )
  freq_tbl$pct <- round(
    freq_tbl$Freq / n_patients * 100, 1
  )
  freq_tbl$n_pct <- paste0(freq_tbl$Freq, " (", freq_tbl$pct, "%)")
  freq_wide <- reshape(
    freq_tbl[, c("cluster", "ckd_group", "n_pct")],
    idvar     = "cluster",
    timevar   = "ckd_group",
    direction = "wide"
  )
  names(freq_wide) <- gsub("n_pct\\.", "", names(freq_wide))
  rownames(freq_wide) <- NULL
  print(freq_wide)
  cat("\n")
  
  ## Cluster totals
  cat("Cluster totals:\n")
  cl_totals <- as.data.frame(table(cluster = cl_var))
  cl_totals$pct <- round(cl_totals$Freq / n_patients * 100, 1)
  print(cl_totals)
  cat("\n")
  
  ## ----------------------------------------------------------
  ## 6b — Mean of each of the 25 binary columns per cluster
  ## Rows = clusters, columns = binary sequence variables
  ## ----------------------------------------------------------
  cat("--- 6b: Mean prevalence of each disease-group/year per cluster ---\n\n")
  
  bin_means <- aggregate(
    sequence_data_wide[, expected_cols],
    by   = list(cluster = cl_var),
    FUN  = mean
  )
  bin_means[, expected_cols] <- round(bin_means[, expected_cols], 3)
  print(bin_means)
  cat("\n")
  
  ## ----------------------------------------------------------
  ## 6c — Mean expected_slope and ckd_stage distribution
  ##      per cluster
  ## ----------------------------------------------------------
  cat("--- 6c: Mean expected_slope and ckd_stage distribution per cluster ---\n\n")
  
  slope_means <- aggregate(
    expected_slope ~ cluster,
    data = data.frame(
      cluster        = cl_var,
      expected_slope = sequence_data_wide$expected_slope
    ),
    FUN = function(x) round(mean(x, na.rm = TRUE), 4)
  )
  names(slope_means)[2] <- "mean_expected_slope"
  print(slope_means)
  cat("\n")
  
  cat("ckd_stage distribution per cluster (n / %):\n")
  stage_tbl <- as.data.frame(
    table(cluster   = cl_var,
          ckd_stage = sequence_data_wide$ckd_stage)
  )
  stage_tbl$pct <- round(
    ave(stage_tbl$Freq, stage_tbl$cluster,
        FUN = function(x) x / sum(x) * 100),
    1
  )
  stage_tbl$n_pct <- paste0(stage_tbl$Freq, " (", stage_tbl$pct, "%)")
  stage_wide <- reshape(
    stage_tbl[, c("cluster", "ckd_stage", "n_pct")],
    idvar     = "cluster",
    timevar   = "ckd_stage",
    direction = "wide"
  )
  names(stage_wide) <- gsub("n_pct\\.", "", names(stage_wide))
  rownames(stage_wide) <- NULL
  print(stage_wide)
  cat("\n")
}

## ============================================================
## STEP 7 — Channel-specific R² (Piccarreta, 2017)
## R² for channel c = between-cluster dissimilarity / total
## dissimilarity, computed on each channel's distance matrix.
## ============================================================

## Named list of per-channel distance matrices (computed in Step 2a)
channel_dist_list <- list(
  g04 = dist_g04,
  g09 = dist_g09,
  g10 = dist_g10,
  g11 = dist_g11,
  g14 = dist_g14
)

## ------------------------------------------------------------
## 7a — R² function: between / total dissimilarity
## ------------------------------------------------------------
compute_r2 <- function(dist_mat, cluster_vec) {
  d_upper    <- dist_mat[upper.tri(dist_mat)]
  total_diss <- sum(d_upper)
  if (total_diss == 0) return(NA_real_)
  
  within_diss <- 0
  for (cl in unique(cluster_vec)) {
    idx <- which(cluster_vec == cl)
    if (length(idx) > 1) {
      sub_d        <- dist_mat[idx, idx]
      within_diss  <- within_diss + sum(sub_d[upper.tri(sub_d)])
    }
  }
  
  (total_diss - within_diss) / total_diss
}

## Compute R² for every channel x candidate k combination
cat("\n--- STEP 7a: Channel-specific R² ---\n\n")

r2_rows <- vector("list", length(top3_candidates) * length(channel_dist_list))
row_i   <- 1L

for (k in top3_candidates) {
  cl_vec <- as.integer(cluster_solutions[[paste0("k", k)]])
  for (ch in names(channel_dist_list)) {
    r2_val <- compute_r2(channel_dist_list[[ch]], cl_vec)
    r2_rows[[row_i]] <- data.frame(
      k             = k,
      channel       = ch,
      channel_label = channel_labels[ch],
      r_squared     = round(r2_val, 4),
      stringsAsFactors = FALSE
    )
    row_i <- row_i + 1L
  }
}

r2_df <- do.call(rbind, r2_rows)
rownames(r2_df) <- NULL

## ------------------------------------------------------------
## 7b — Print R² table per candidate k
## ------------------------------------------------------------
cat("--- STEP 7b: R² table per candidate solution ---\n\n")

for (k in top3_candidates) {
  cat(sprintf("k = %d:\n", k))
  sub <- r2_df[r2_df$k == k, c("channel", "channel_label", "r_squared")]
  rownames(sub) <- NULL
  print(sub)
  cat("\n")
}

## ------------------------------------------------------------
## 7c — Grouped bar chart: R² by channel, one bar per k
## ------------------------------------------------------------
cat("--- STEP 7c: Plotting channel-specific R² ---\n")

## Build matrix: rows = k solutions, cols = channels
r2_mat <- matrix(
  r2_df$r_squared,
  nrow     = length(top3_candidates),
  ncol     = length(channel_dist_list),
  byrow    = FALSE,
  dimnames = list(
    paste0("k=", top3_candidates),
    names(channel_dist_list)
  )
)

bar_colours <- c("steelblue", "darkorange", "forestgreen")[seq_along(top3_candidates)]

.plot_r2 <- function() {
  op <- par(mar = c(5, 5, 4, 7), xpd = TRUE)
  bp <- barplot(
    r2_mat,
    beside      = TRUE,
    col         = bar_colours,
    ylim        = c(0, max(r2_mat, na.rm = TRUE) * 1.2),
    xlab        = "Channel",
    ylab        = expression(R^2),
    main        = expression("Channel-specific " * R^2 * " by Cluster Solution"),
    names.arg   = names(channel_dist_list),
    las         = 1
  )
  abline(h = 0.1, lty = 2, col = "red", lwd = 1.5)
  text(x = max(bp) + 0.5, y = 0.1, labels = "R²=0.1", col = "red",
       adj = c(0, 0.5), cex = 0.8)
  legend(
    x      = max(bp) + 1,
    y      = max(r2_mat, na.rm = TRUE) * 1.2,
    legend = rownames(r2_mat),
    fill   = bar_colours,
    title  = "Solution",
    bty    = "n",
    cex    = 0.85
  )
  par(op)
}

## Display in RStudio viewer
.plot_r2()

## Save to file
png(file.path(PATH_FIGURES, "msa_r2_channels.png"), width = 10, height = 6, units = "in", res = 300)
.plot_r2()
dev.off()
cat("Saved: msa_r2_channels.png\n")

## ------------------------------------------------------------
## 7d — Interpretation: flag poorly summarised channels and
##      solutions driven by dominant channels
## ------------------------------------------------------------
cat("\n--- STEP 7d: Interpretation ---\n\n")

poor_threshold    <- 0.1
imbalance_ratio   <- 3.0

for (k in top3_candidates) {
  sub   <- r2_df[r2_df$k == k, ]
  r2v   <- sub$r_squared
  names(r2v) <- sub$channel
  
  cat(sprintf("k = %d:\n", k))
  
  ## Flag channels below threshold
  poor_channels <- names(r2v[!is.na(r2v) & r2v < poor_threshold])
  if (length(poor_channels) > 0) {
    cat(sprintf(
      "  [WARN] Channel(s) poorly summarised (R² < %.1f): %s\n",
      poor_threshold, paste(poor_channels, collapse = ", ")
    ))
  } else {
    cat(sprintf(
      "  [OK]  All channels have R² >= %.1f\n", poor_threshold
    ))
  }
  
  ## Flag solutions with highly unbalanced R² across channels
  r2_nonmissing <- r2v[!is.na(r2v)]
  if (length(r2_nonmissing) >= 2) {
    ratio <- max(r2_nonmissing) / min(r2_nonmissing)
    if (ratio > imbalance_ratio) {
      dominant <- names(which.max(r2_nonmissing))
      cat(sprintf(
        "  [WARN] Unbalanced R² across channels (max/min ratio = %.1f > %.0f): ",
        ratio, imbalance_ratio
      ))
      cat(sprintf("clustering may be driven by channel %s\n", dominant))
    } else {
      cat(sprintf(
        "  [OK]  R² is reasonably balanced across channels (max/min ratio = %.1f)\n",
        ratio
      ))
    }
  }
  cat("\n")
}

## ============================================================
## STEP 8 — Permutation test for inter-channel association
## Studer (2019), applied in Emery & Berchtold (2023)
## Anchor channel: g09 (circulatory diseases)
## ============================================================
cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("STEP 8 — Permutation test (1,000 permutations)\n")
cat(rep("=", 60), "\n\n", sep = "")

cat(
  "NOTE: Running 1,000 full seqdistmc() calls on the full dataset\n",
  "is computationally prohibitive (~14,000 patients). This test\n",
  "uses a stratified random sample of ~1,000 patients preserving\n",
  "ckd_group proportions. Empirical quality indices are computed\n",
  "on the same sample for a fair comparison. seqdistmc() is called\n",
  "once per permutation (Ward D2 + cut evaluated at all candidate k\n",
  "simultaneously), keeping total computation tractable.\n\n"
)

## ------------------------------------------------------------
## 8a — Stratified random sample (~1,000 patients)
## ------------------------------------------------------------
set.seed(42L)
n_sample_target <- 1000L


strat_sample <- sequence_data_wide %>%
  mutate(.row = row_number()) %>%
  group_by(ckd_group) %>%
  slice_sample(prop = n_sample_target / n_patients, replace = FALSE) %>%
  ungroup()

sample_idx <- strat_sample$.row
n_s        <- length(sample_idx)
cat(sprintf("Stratified sample: %d patients (target %d)\n\n",
            n_s, n_sample_target))

## Subset all 5 sequence objects to the sample
seq_list_s <- lapply(seq_list, function(s) s[sample_idx, ])

## Precompute upper-triangle pair indices once (reused every permutation)
## For n_s = 1000: 499,500 pairs — one-time cost
pairs_idx_s <- which(upper.tri(matrix(0L, n_s, n_s)), arr.ind = TRUE)

## Efficient HC: d_sorted passed in so sorting happens once per permutation
.hc_from_sorted <- function(d_upper, d_sorted, cluster_vec) {
  same_cl <- cluster_vec[pairs_idx_s[, 1L]] == cluster_vec[pairs_idx_s[, 2L]]
  nw <- sum(same_cl)
  if (nw == 0L || nw == length(d_upper)) return(NA_real_)
  W     <- sum(d_upper[same_cl])
  nd    <- length(d_sorted)
  W_min <- sum(d_sorted[seq_len(nw)])
  W_max <- sum(d_sorted[(nd - nw + 1L):nd])
  (W - W_min) / (W_max - W_min)
}

## ------------------------------------------------------------
## Empirical clustering on the sample (real data, not permuted)
## ------------------------------------------------------------
cat("Computing empirical clustering on sample...\n")

d_sample      <- seqdistmc(seq_list_s, method = "OM",
                           sm = "CONSTANT", indel = 0.5, norm = TRUE)
dist_sample   <- as.dist(d_sample)
hc_sample_obj <- hclust(dist_sample, method = "ward.D2")
d_samp_vec    <- as.vector(dist_sample)
d_samp_sorted <- sort(d_samp_vec)

k_chars <- as.character(top3_candidates)
emp_asw <- setNames(numeric(length(top3_candidates)), k_chars)
emp_hc  <- setNames(numeric(length(top3_candidates)), k_chars)

for (k in top3_candidates) {
  cl_s <- cutree(hc_sample_obj, k = k)
  emp_asw[as.character(k)] <- mean(
    silhouette(cl_s, dist_sample)[, "sil_width"]
  )
  emp_hc[as.character(k)] <- .hc_from_sorted(d_samp_vec, d_samp_sorted, cl_s)
}
cat("Empirical ASW (sample):", paste(round(emp_asw, 4), collapse = " / "), "\n")
cat("Empirical HC  (sample):", paste(round(emp_hc,  4), collapse = " / "), "\n\n")

## ------------------------------------------------------------
## Permutation loop
## seqdistmc computed ONCE per permutation; Ward + cut evaluated
## at all candidate k simultaneously.
## ------------------------------------------------------------
n_perm   <- 1000L
null_asw <- matrix(NA_real_, n_perm, length(top3_candidates),
                   dimnames = list(NULL, k_chars))
null_hc  <- matrix(NA_real_, n_perm, length(top3_candidates),
                   dimnames = list(NULL, k_chars))

cat(sprintf("Running %d permutations (anchor = g09)...\n", n_perm))
set.seed(123L)

for (perm in seq_len(n_perm)) {
  
  perm_idx <- sample(n_s)
  
  ## Keep g09 fixed; permute all other channels
  seq_perm <- list(
    g04 = seq_list_s[["g04"]][perm_idx, ],
    g09 = seq_list_s[["g09"]],              # anchor — unchanged
    g10 = seq_list_s[["g10"]][perm_idx, ],
    g11 = seq_list_s[["g11"]][perm_idx, ],
    g14 = seq_list_s[["g14"]][perm_idx, ]
  )
  
  d_p       <- seqdistmc(seq_perm, method = "OM",
                         sm = "CONSTANT", indel = 0.5, norm = TRUE)
  dist_p    <- as.dist(d_p)
  hc_p      <- hclust(dist_p, method = "ward.D2")
  d_p_vec   <- as.vector(dist_p)
  d_p_sort  <- sort(d_p_vec)           # sort once; reused for each k
  
  for (k in top3_candidates) {
    cl_p <- cutree(hc_p, k = k)
    null_asw[perm, as.character(k)] <- mean(
      silhouette(cl_p, dist_p)[, "sil_width"]
    )
    null_hc[perm, as.character(k)]  <- .hc_from_sorted(d_p_vec, d_p_sort, cl_p)
  }
  
  if (perm %% 100L == 0L)
    cat(sprintf("  %d / %d permutations complete\n", perm, n_perm))
}
cat("Permutation loop complete.\n\n")

## ------------------------------------------------------------
## 8b — Compare empirical vs null distributions
## Pass: empirical ASW > 95th pct of null
##       empirical HC  < 5th  pct of null
## ------------------------------------------------------------
cat("--- STEP 8b: Empirical vs null comparison ---\n\n")

perm_results <- vector("list", length(top3_candidates))
names(perm_results) <- k_chars

for (k in top3_candidates) {
  kc  <- as.character(k)
  n95 <- quantile(null_asw[, kc], 0.95, na.rm = TRUE)
  n05 <- quantile(null_hc[,  kc], 0.05, na.rm = TRUE)
  perm_results[[kc]] <- list(
    emp_asw  = emp_asw[kc],
    emp_hc   = emp_hc[kc],
    null_p95_asw = n95,
    null_p05_hc  = n05,
    pass_asw = emp_asw[kc] > n95,
    pass_hc  = emp_hc[kc]  < n05
  )
}

## ------------------------------------------------------------
## 8c — Histogram plots: null distribution + empirical value
## ------------------------------------------------------------
cat("--- STEP 8c: Permutation test plots ---\n")

for (k in top3_candidates) {
  kc  <- as.character(k)
  res <- perm_results[[kc]]
  
  .plot_permtest <- function() {
    op <- par(mfrow = c(1, 2), mar = c(5, 4, 4, 2))
    
    ## ASW panel
    hist(null_asw[, kc], breaks = 40, col = "lightsteelblue",
         border = "white",
         main = sprintf("Null ASW — k = %d", k),
         xlab = "ASW (null)", ylab = "Frequency")
    abline(v = res$emp_asw,      col = "red",       lty = 2, lwd = 2)
    abline(v = res$null_p95_asw, col = "darkgreen", lty = 3, lwd = 1.5)
    legend("topright",
           legend = c(
             sprintf("Empirical: %.4f", res$emp_asw),
             sprintf("95th pct: %.4f",  res$null_p95_asw)
           ),
           col    = c("red", "darkgreen"),
           lty    = c(2, 3), lwd = 2, bty = "n", cex = 0.8)
    
    ## HC panel
    hist(null_hc[, kc], breaks = 40, col = "mistyrose",
         border = "white",
         main = sprintf("Null HC — k = %d", k),
         xlab = "HC (null)", ylab = "Frequency")
    abline(v = res$emp_hc,      col = "red",       lty = 2, lwd = 2)
    abline(v = res$null_p05_hc, col = "darkgreen", lty = 3, lwd = 1.5)
    legend("topright",
           legend = c(
             sprintf("Empirical: %.4f", res$emp_hc),
             sprintf("5th pct:   %.4f", res$null_p05_hc)
           ),
           col    = c("red", "darkgreen"),
           lty    = c(2, 3), lwd = 2, bty = "n", cex = 0.8)
    
    par(op)
  }
  
  ## Display in RStudio viewer
  .plot_permtest()
  
  ## Save to file
  fname <- file.path(PATH_FIGURES, sprintf("msa_permtest_k%d.png", k))
  png(fname, width = 10, height = 5, units = "in", res = 300)
  .plot_permtest()
  dev.off()
  cat(sprintf("Saved: %s\n", fname))
}

## ------------------------------------------------------------
## 8d — Pass / fail statements
## ------------------------------------------------------------
cat("\n--- STEP 8d: Pass/fail summary ---\n\n")

for (k in top3_candidates) {
  kc  <- as.character(k)
  res <- perm_results[[kc]]
  
  ## ASW
  asw_verdict <- if (res$pass_asw) "PASS" else "FAIL"
  cat(sprintf(
    "Clustering k=%d [%s] permutation test on ASW:\n  empirical = %.4f  |  95th pct of null = %.4f\n",
    k, asw_verdict, res$emp_asw, res$null_p95_asw
  ))
  
  ## HC
  hc_verdict <- if (res$pass_hc) "PASS" else "FAIL"
  cat(sprintf(
    "Clustering k=%d [%s] permutation test on HC:\n  empirical = %.4f  |  5th pct of null  = %.4f\n\n",
    k, hc_verdict, res$emp_hc, res$null_p05_hc
  ))
}

## ============================================================
## STEP 9 — Cluster separation and homogeneity
## Silhouette analysis on full dist_mc for each candidate k
## ============================================================
cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("STEP 9 — Cluster separation and homogeneity\n")
cat(rep("=", 60), "\n\n", sep = "")

## dist_mc as a dist object (computed once, reused across sub-steps)
dist_mc_obj <- as.dist(dist_mc)

for (k in top3_candidates) {
  
  cl_vec <- as.integer(cluster_solutions[[paste0("k", k)]])
  sil    <- silhouette(cl_vec, dist_mc_obj)
  sil_df <- as.data.frame(sil[, c("cluster", "neighbor", "sil_width")])
  
  cat(rep("-", 60), "\n", sep = "")
  cat(sprintf("k = %d\n", k))
  cat(rep("-", 60), "\n\n", sep = "")
  
  ## ----------------------------------------------------------
  ## 9a — Per-cluster ASW table
  ## ----------------------------------------------------------
  cat("--- STEP 9a: Per-cluster silhouette summary ---\n\n")
  
  cl_summary <- do.call(rbind, lapply(sort(unique(cl_vec)), function(cl) {
    idx      <- sil_df$cluster == cl
    cl_size  <- sum(idx)
    cl_pct   <- round(cl_size / n_patients * 100, 1)
    cl_asw   <- round(mean(sil_df$sil_width[idx]), 4)
    data.frame(
      cluster    = cl,
      n          = cl_size,
      pct        = cl_pct,
      ASW        = cl_asw,
      stringsAsFactors = FALSE
    )
  }))
  
  overall_asw <- round(mean(sil_df$sil_width), 4)
  cl_summary  <- rbind(
    cl_summary,
    data.frame(cluster = NA, n = n_patients,
               pct = 100.0, ASW = overall_asw)
  )
  cl_summary$cluster <- as.character(cl_summary$cluster)
  cl_summary$cluster[is.na(cl_summary$cluster)] <- "Overall"
  
  print(cl_summary)
  cat("\n")
  
  ## ----------------------------------------------------------
  ## 9b — Flag clusters with ASW < 0.05
  ## ----------------------------------------------------------
  cat("--- STEP 9b: Cluster quality flags ---\n\n")
  
  poor_clusters <- cl_summary$cluster[
    !cl_summary$cluster %in% "Overall" &
      cl_summary$ASW < 0.05
  ]
  
  if (length(poor_clusters) > 0) {
    cat(sprintf(
      "  [WARN] k=%d: Cluster(s) with ASW < 0.05 (poorly separated or heterogeneous): %s\n",
      k, paste(poor_clusters, collapse = ", ")
    ))
  } else {
    cat(sprintf("  [OK]  k=%d: All clusters have ASW >= 0.05\n", k))
  }
  cat("\n")
  
  ## ----------------------------------------------------------
  ## 9c — Silhouette plot (display + save)
  ## ----------------------------------------------------------
  cat(sprintf("--- STEP 9c: Silhouette plot for k = %d ---\n", k))
  
  .plot_silhouette <- local({
    sil_k <- sil
    k_k   <- k
    function() {
      plot(
        sil_k,
        main    = sprintf("Silhouette Plot — k = %d clusters", k_k),
        border  = NA,
        col     = seq_len(k_k) + 1L
      )
      abline(v = 0.05, lty = 2, col = "red", lwd = 1.2)
    }
  })
  
  ## Display in RStudio viewer
  .plot_silhouette()
  
  ## Save to file
  fname <- file.path(PATH_FIGURES, sprintf("msa_silhouette_k%d.png", k))
  png(fname, width = 10, height = 7, units = "in", res = 300)
  .plot_silhouette()
  dev.off()
  cat(sprintf("Saved: %s\n\n", fname))
}

## ============================================================
## STEP 10 — Chronogram visualisation
## State distribution plots following Emery & Berchtold (2023)
## Built with ggplot2 (approach 10b)
## ============================================================
cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("STEP 10 — Chronogram visualisation\n")
cat(rep("=", 60), "\n\n", sep = "")

## Install / load ggplot2 and scales
for (.pkg in c("ggplot2", "scales")) {
  if (!.pkg %in% installed.packages()[, "Package"])
    install.packages(.pkg, repos = posit_repo, type = "binary")
}
library(ggplot2)

## ----------------------------------------------------------
## Colour and label constants
## ----------------------------------------------------------
channel_present_col <- c(
  g04 = "darkorange",
  g09 = "firebrick",
  g10 = "steelblue",
  g11 = "forestgreen",
  g14 = "purple"
)

## fill_var encodes state x channel so each channel's Present
## bar gets its own colour while Absent is always grey
fill_values <- c(
  "Absent" = "grey85",
  setNames(channel_present_col,
           paste0(names(channel_present_col), "_Present"))
)

fill_legend_labels <- c(
  "Absent"       = "Absent",
  "g04_Present"  = "g04 Present",
  "g09_Present"  = "g09 Present",
  "g10_Present"  = "g10 Present",
  "g11_Present"  = "g11 Present",
  "g14_Present"  = "g14 Present"
)

channel_col_labels <- c(
  g04 = "g04 — Endocrine\n(E00-E90)",
  g09 = "g09 — Circulatory\n(I00-I99)",
  g10 = "g10 — Respiratory\n(J00-J99)",
  g11 = "g11 — Digestive\n(K00-K93)",
  g14 = "g14 — Genitourinary\n(N00-N99)"
)

year_factor_levels <- as.character(5:1)
year_axis_labels   <- c(
  "5" = "5 yrs\nbefore",
  "4" = "4 yrs\nbefore",
  "3" = "3 yrs\nbefore",
  "2" = "2 yrs\nbefore",
  "1" = "1 yr\nbefore"
)

## Ordered factor levels for channel column facets
channel_col_label_levels <- unname(channel_col_labels[
  c("g04", "g09", "g10", "g11", "g14")
])

## ----------------------------------------------------------
## Helper: build long-format chronogram data
## cluster_vec = NULL for overall (all patients pooled)
## ----------------------------------------------------------
build_chrono_long <- function(cluster_vec = NULL) {
  
  dat <- sequence_data_wide[, expected_cols, drop = FALSE]
  if (!is.null(cluster_vec)) dat$cluster_id <- as.integer(cluster_vec)
  
  grp_vars <- if (!is.null(cluster_vec)) c("cluster_id", "channel", "year")
  else                        c("channel", "year")
  
  dat %>%
    pivot_longer(
      cols      = all_of(expected_cols),
      names_to  = "col",
      values_to = "present"
    ) %>%
    mutate(
      channel = sub("_y.*", "", col),
      year    = sub(".*_y", "", col)
    ) %>%
    group_by(across(all_of(grp_vars))) %>%
    summarise(prop_present = mean(present), .groups = "drop") %>%
    mutate(prop_absent = 1 - prop_present) %>%
    pivot_longer(
      cols      = c(prop_absent, prop_present),
      names_to  = "state",
      values_to = "prop"
    ) %>%
    mutate(
      state             = recode(state,
                                 prop_absent  = "Absent",
                                 prop_present = "Present"),
      fill_var          = ifelse(state == "Present",
                                 paste0(channel, "_Present"), "Absent"),
      year_f            = factor(year, levels = year_factor_levels),
      channel_col_label = factor(channel_col_labels[channel],
                                 levels = channel_col_label_levels)
    )
}

## ----------------------------------------------------------
## 10a / 10b / 10c — Per-k chronogram grids
## ----------------------------------------------------------
# patchwork (loaded later in this script) overrides +.gg and conflicts with
# ggplot2 3.5+ S7 internals when the script is re-run in the same session.
# Detach it here so ggplot2's own + operator is restored cleanly.
if ("package:patchwork" %in% search()) detach("package:patchwork", unload = TRUE)
library(ggplot2)

## Shared ggplot2 theme — defined after reload so it is built with the
## correct + operator regardless of session state
chrono_theme <- theme(
  strip.text.x    = element_text(size = 7.5, face = "bold"),
  strip.text.y    = element_text(size = 7.5),
  axis.text.x     = element_text(size = 7, angle = 30, hjust = 1),
  axis.text.y     = element_text(size = 7),
  axis.title      = element_text(size = 9),
  legend.position = "bottom",
  legend.text     = element_text(size = 8),
  legend.title    = element_text(size = 8, face = "bold"),
  plot.title      = element_text(size = 12, face = "bold"),
  panel.spacing   = unit(0.25, "lines")
)

for (k in top3_candidates) {
  
  cat(sprintf("--- STEP 10b/c: Chronogram grid for k = %d ---\n", k))
  
  cl_col    <- paste0("cluster_k", k)
  cl_vec    <- sequence_data_wide[[cl_col]]
  cl_sizes  <- table(cl_vec)
  
  ## Cluster row labels: "Cluster 1\n(n=XXX, XX.X%)"
  cl_label_map <- setNames(
    paste0("Cluster ", names(cl_sizes),
           "\n(n=", as.integer(cl_sizes),
           ", ",    round(as.integer(cl_sizes) / n_patients * 100, 1), "%)"),
    names(cl_sizes)
  )
  
  chrono_k <- build_chrono_long(cl_vec) %>%
    mutate(
      cluster_label = factor(
        cl_label_map[as.character(cluster_id)],
        levels = cl_label_map   # ordered by cluster number
      )
    )
  
  p_k <- ggplot(chrono_k, aes(x = year_f, y = prop, fill = fill_var))
  p_k <- ggplot_add(geom_col(width = 0.88, colour = NA), p_k)
  p_k <- ggplot_add(scale_fill_manual(values = fill_values, labels = fill_legend_labels,
                                      name = "State", breaks = names(fill_values)), p_k)
  p_k <- ggplot_add(scale_x_discrete(labels = year_axis_labels), p_k)
  p_k <- ggplot_add(scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                                       limits = c(0, 1), expand = c(0, 0)), p_k)
  p_k <- ggplot_add(facet_grid(cluster_label ~ channel_col_label), p_k)
  p_k <- ggplot_add(labs(title = sprintf("Chronograms — k = %d clusters", k),
                         x = "Time before index date", y = "Proportion of patients"), p_k)
  p_k <- ggplot_add(theme_bw(), p_k)
  p_k <- ggplot_add(chrono_theme, p_k)
  p_k <- ggplot_add(guides(fill = guide_legend(nrow = 1)), p_k)
  
  ## Save to file
  fname  <- file.path(PATH_FIGURES, sprintf("msa_chronogram_k%d.png", k))
  height <- 4 * k
  
  ggsave(fname, plot = p_k, width = 16, height = height,
         dpi = 300, units = "in", limitsize = FALSE)
  cat(sprintf("Saved: %s (16 x %d in, 300 dpi)\n\n", fname, height))
}

## ----------------------------------------------------------
## 10d — Overall chronogram (all patients, no clustering)
## ----------------------------------------------------------
cat("--- STEP 10d: Overall chronogram (all patients) ---\n")

chrono_all <- build_chrono_long(cluster_vec = NULL)

p_all <- ggplot(chrono_all, aes(x = year_f, y = prop, fill = fill_var))
p_all <- ggplot_add(geom_col(width = 0.88, colour = NA), p_all)
p_all <- ggplot_add(scale_fill_manual(values = fill_values, labels = fill_legend_labels,
                                      name = "State", breaks = names(fill_values)), p_all)
p_all <- ggplot_add(scale_x_discrete(labels = year_axis_labels), p_all)
p_all <- ggplot_add(scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                                       limits = c(0, 1), expand = c(0, 0)), p_all)
p_all <- ggplot_add(facet_wrap(~ channel_col_label, nrow = 1), p_all)
p_all <- ggplot_add(labs(title    = sprintf("Overall state distribution — all patients (n = %d)", n_patients),
                         subtitle = "Proportion absent/present by channel and year before index date",
                         x        = "Time before index date",
                         y        = "Proportion of patients"), p_all)
p_all <- ggplot_add(theme_bw(), p_all)
p_all <- ggplot_add(chrono_theme, p_all)
p_all <- ggplot_add(guides(fill = guide_legend(nrow = 1)), p_all)

ggsave("msa_chronogram_overall.png", plot = p_all,
       width = 16, height = 4, dpi = 300, units = "in")
cat("Saved: msa_chronogram_overall.png (16 x 4 in, 300 dpi)\n\n")








## ============================================================
## STEP 11 — Sequence Index Plots
## One horizontal tile per patient; k-clusters × 5-channels grid
## Following Piccarreta (2017) Figure 4 layout
## Built with ggplot2 + gridExtra
## ============================================================
cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("STEP 11 — Sequence Index Plots\n")
cat(rep("=", 60), "\n\n", sep = "")

## ----------------------------------------------------------
## Package
## ----------------------------------------------------------
if (!"gridExtra" %in% installed.packages()[, "Package"])
  install.packages("gridExtra", repos = posit_repo)
library(gridExtra)

## ----------------------------------------------------------
## Colour and label constants
## ----------------------------------------------------------
idx_channel_colours <- c(
  g04 = "#E69F00",
  g09 = "#CC0000",
  g10 = "#0072B2",
  g11 = "#009E73",
  g14 = "#9400D3"
)

## Updated fill labels — no BNO code ranges
idx_fill_values <- c(
  "Absent" = "#D9D9D9",
  setNames(idx_channel_colours,
           paste0(names(idx_channel_colours), "_Present"))
)
idx_fill_labels <- c(
  "Absent"       = "Absent",
  "g04_Present"  = "Endocrine/metabolic diagnosis",
  "g09_Present"  = "Circulatory diagnosis",
  "g10_Present"  = "Respiratory diagnosis",
  "g11_Present"  = "Digestive diagnosis",
  "g14_Present"  = "Genitourinary diagnosis"
)

## Updated channel headers — no BNO code ranges
idx_channel_headers <- c(
  g04 = "Endocrine/metabolic\nchannel",
  g09 = "Circulatory\nchannel",
  g10 = "Respiratory\nchannel",
  g11 = "Digestive\nchannel",
  g14 = "Genitourinary\nchannel"
)

idx_time_levels <- paste0("t-", 5:1)

## ----------------------------------------------------------
## CKD group colours
## ----------------------------------------------------------
.ckd_vals <- sort(unique(as.character(sequence_data_wide$ckd_group)))
cat("Detected ckd_group values:", paste(.ckd_vals, collapse = ", "), "\n")
ckd_group_colours <- setNames(c("#8B0000", "#003087"),
                              .ckd_vals[seq_len(min(2L, length(.ckd_vals)))])
cat("CKD colour mapping:", paste(names(ckd_group_colours), "=",
                                 ckd_group_colours, collapse = ", "), "\n\n")

## ----------------------------------------------------------
## Patient-level sort variables
## ----------------------------------------------------------
cat("Precomputing patient sort variables...\n")

.bmat  <- as.matrix(sequence_data_wide[, expected_cols])
.yrnum <- as.integer(sub(".*_y", "", expected_cols))

patient_sort_df <- data.frame(
  patient_id    = sequence_data_wide$patient_id,
  ckd_group     = sequence_data_wide$ckd_group,
  total_present = rowSums(.bmat),
  first_onset   = apply(.bmat, 1L, function(r) {
    yrs <- .yrnum[r == 1L]
    if (!length(yrs)) 0L else max(yrs)
  }),
  g09_y1        = sequence_data_wide[["g09_y1"]],
  stringsAsFactors = FALSE
)
cat(sprintf("Sort variables ready for %d patients.\n\n", nrow(patient_sort_df)))

channel_names <- paste0("g", channel_groups)

## ===========================================================
## Main loop
## ===========================================================
for (k in top3_candidates) {
  
  cat(rep("-", 60), "\n", sep = "")
  cat(sprintf("Building sequence index plots for k = %d\n\n", k))
  
  cl_col <- paste0("cluster_k", k)
  cl_vec <- as.integer(sequence_data_wide[[cl_col]])
  
  sort_df <- patient_sort_df %>%
    mutate(cluster = cl_vec) %>%
    arrange(cluster,
            desc(total_present),
            desc(first_onset),
            desc(g09_y1)) %>%
    group_by(cluster) %>%
    mutate(plot_rank = row_number()) %>%
    ungroup()
  
  long_idx <- sequence_data_wide %>%
    dplyr::select(patient_id, all_of(expected_cols)) %>%
    left_join(
      sort_df[, c("patient_id", "cluster", "plot_rank", "ckd_group")],
      by = "patient_id"
    ) %>%
    pivot_longer(
      cols      = all_of(expected_cols),
      names_to  = "col",
      values_to = "state"
    ) %>%
    mutate(
      channel    = sub("_y.*", "", col),
      year_num   = as.integer(sub(".*_y", "", col)),
      time_point = factor(paste0("t-", year_num), levels = idx_time_levels),
      fill_var   = ifelse(state == 1L,
                          paste0(channel, "_Present"), "Absent")
    )
  
  plot_list   <- vector("list", k * 5L)
  panel_count <- 0L
  
  for (cl in seq_len(k)) {
    
    cl_data <- long_idx[long_idx$cluster == cl, ]
    n_cl    <- max(cl_data$plot_rank)
    pct_cl  <- round(n_cl / n_patients * 100, 1)
    
    if (n_cl < 20L) {
      cat(sprintf("  [WARN] Cluster %d (k=%d): only %d patients —",
                  cl, k, n_cl),
          "white reference lines skipped.\n")
      ref_breaks <- integer(0)
    } else {
      ref_breaks <- seq(50L, n_cl, by = 50L)
    }
    
    for (ci in seq_along(channel_names)) {
      
      ch      <- channel_names[ci]
      is_top  <- (cl == 1L)
      is_left <- (ci == 1L)
      
      panel_data <- cl_data[cl_data$channel == ch, ]
      
      p <- ggplot(panel_data,
                  aes(x = time_point, y = plot_rank,
                      fill = factor(state)))
      p <- ggplot_add(geom_tile(height = 0.95, width = 0.95, colour = NA), p)
      p <- ggplot_add(scale_fill_manual(
        values = c("0" = "#D9D9D9",
                   "1" = unname(idx_channel_colours[ch])),
        labels = c("0" = "Absent", "1" = "Present"),
        name   = ch, guide = "none"), p)
      p <- ggplot_add(scale_y_reverse(expand = expansion(add = 0.5)), p)
      p <- ggplot_add(scale_x_discrete(
        labels = c("t-5", "t-4", "t-3", "t-2", "t-1"),
        expand = c(0, 0)), p)
      p <- ggplot_add(theme_void(), p)
      p <- ggplot_add(theme(
        axis.text.x = element_text(size = 15, margin = margin(t = 3)),
        plot.margin = margin(2, 3, 2, 3)), p)
      
      if (length(ref_breaks) > 0L) {
        p <- ggplot_add(
          geom_hline(yintercept = ref_breaks + 0.5,
                     colour = "white", linewidth = 0.25), p)
      }
      
      ## Channel header — no BNO code ranges
      if (is_top) {
        p <- ggplot_add(labs(title = idx_channel_headers[ch]), p)
        p <- ggplot_add(theme(plot.title = element_text(
          size   = 18,
          face   = "bold",
          hjust  = 0.5,
          margin = margin(b = 6))), p)
      }
      
      ## Cluster row label — name only, no n or percent
      if (is_left) {
        cl_row_label <- sprintf("Cluster %d", cl)
        p <- ggplot_add(labs(y = cl_row_label), p)
        p <- ggplot_add(theme(axis.title.y = element_text(
          size   = 18,
          face   = "bold",
          angle  = 90,
          margin = margin(r = 8),
          vjust  = 0.5)), p)
      }
      
      panel_count              <- panel_count + 1L
      plot_list[[panel_count]] <- p
      
    }  # end channel loop
  }  # end cluster loop
  
  ## ---- Legend panel — vertical list on right side --------
  ## Build a tall dummy legend with channels listed vertically
  .leg_df <- data.frame(
    x  = seq_along(idx_fill_values),
    y  = 1L,
    st = factor(names(idx_fill_values), levels = names(idx_fill_values))
  )
  .p_legend <- ggplot(.leg_df, aes(x = x, y = y, fill = st))
  .p_legend <- ggplot_add(geom_tile(width = 0, height = 0), .p_legend)
  .p_legend <- ggplot_add(scale_fill_manual(
    values = idx_fill_values,
    labels = idx_fill_labels,
    breaks = names(idx_fill_values),
    name   = "Channel"), .p_legend)
  .p_legend <- ggplot_add(guides(fill = guide_legend(
    ncol = 1,                          # vertical list
    override.aes = list(width  = 2.8,
                        height = 2.8))), .p_legend)
  .p_legend <- ggplot_add(theme_void(), .p_legend)
  .p_legend <- ggplot_add(theme(
    legend.position  = "right",
    legend.direction = "vertical",
    legend.text      = element_text(size = 24),
    legend.title     = element_text(size = 26, face = "bold",
                                    margin = margin(b = 8)),
    legend.key.size  = unit(1.6, "cm"),
    legend.spacing.y = unit(0.6, "cm")), .p_legend)
  
  ## ---- Layout: k×5 panel grid with legend column on right --
  ## Panels fill columns 1-5, legend fills column 6 spanning all rows
  n_panels <- k * 5L
  panel_ids <- matrix(seq_len(n_panels), nrow = k, ncol = 5L, byrow = TRUE)
  legend_id <- n_panels + 1L
  
  ## legend column spans all k rows on the right
  lay_main <- cbind(panel_ids, rep(legend_id, k))
  
  final_assembled <- gridExtra::arrangeGrob(
    grobs         = c(plot_list, list(.p_legend)),
    layout_matrix = lay_main,
    widths        = grid::unit(c(rep(1, 5), 1.4), "null")
    ## no top title
  )
  
  ## ---- Save ----------------------------------------------
  idx_fname  <- file.path(PATH_FIGURES, sprintf("msa_index_plot_k%d.png", k))
  idx_height <- 3L * k
  
  png(idx_fname, width = 30, height = idx_height,
      units = "in", res = 300)
  grid::grid.draw(final_assembled)
  dev.off()
  cat(sprintf("Saved: %s  (20 x %d in, 300 dpi)\n", idx_fname, idx_height))
  
  ## ---- CKD group plot ------------------------------------
  cat(sprintf("Building CKD group index plot for k = %d...\n", k))
  
  ckd_panels <- vector("list", k)
  
  for (cl in seq_len(k)) {
    
    cl_ckd <- long_idx[
      long_idx$cluster == cl & long_idx$channel == "g09", ]
    
    n_cl_ckd   <- max(cl_ckd$plot_rank)
    pct_cl_ckd <- round(n_cl_ckd / n_patients * 100, 1)
    ref_ckd    <- if (n_cl_ckd >= 20L) seq(50L, n_cl_ckd, by = 50L) else integer(0)
    
    p_ckd <- ggplot(cl_ckd,
                    aes(x = time_point, y = plot_rank,
                        fill = as.character(ckd_group)))
    p_ckd <- ggplot_add(geom_tile(height = 0.95, width = 0.95, colour = NA), p_ckd)
    p_ckd <- ggplot_add(scale_fill_manual(
      values = ckd_group_colours, name = "CKD Group"), p_ckd)
    p_ckd <- ggplot_add(scale_y_reverse(expand = expansion(add = 0.5)), p_ckd)
    p_ckd <- ggplot_add(scale_x_discrete(
      labels = c("t-5", "t-4", "t-3", "t-2", "t-1"),
      expand = c(0, 0)), p_ckd)
    ## Cluster label — name only, no n or percent
    p_ckd <- ggplot_add(labs(title = sprintf("Cluster %d", cl)), p_ckd)
    p_ckd <- ggplot_add(theme_void(), p_ckd)
    p_ckd <- ggplot_add(theme(
      axis.text.x     = element_text(size = 14, margin = margin(t = 3)),
      plot.title      = element_text(size = 12, face = "bold",
                                     hjust = 0.5, margin = margin(b = 4)),
      legend.position = "none"), p_ckd)
    
    if (length(ref_ckd) > 0L)
      p_ckd <- ggplot_add(
        geom_hline(yintercept = ref_ckd + 0.5,
                   colour = "white", linewidth = 0.25), p_ckd)
    
    ckd_panels[[cl]] <- p_ckd
  }
  
  ## CKD legend — vertical on right
  .ckd_leg_df <- data.frame(
    x   = seq_along(ckd_group_colours),
    y   = 1L,
    grp = factor(names(ckd_group_colours),
                 levels = names(ckd_group_colours))
  )
  .p_ckd_legend <- ggplot(.ckd_leg_df, aes(x = x, y = y, fill = grp))
  .p_ckd_legend <- ggplot_add(geom_tile(width = 0, height = 0), .p_ckd_legend)
  .p_ckd_legend <- ggplot_add(scale_fill_manual(
    values = ckd_group_colours, name = "CKD Group"), .p_ckd_legend)
  .p_ckd_legend <- ggplot_add(guides(fill = guide_legend(
    ncol = 1,
    override.aes = list(width = 2.8, height = 2.8))), .p_ckd_legend)
  .p_ckd_legend <- ggplot_add(theme_void(), .p_ckd_legend)
  .p_ckd_legend <- ggplot_add(theme(
    legend.position  = "right",
    legend.direction = "vertical",
    legend.text      = element_text(size = 24),
    legend.title     = element_text(size = 26, face = "bold",
                                    margin = margin(b = 8)),
    legend.key.size  = unit(1.6, "cm"),
    legend.spacing.y = unit(0.8, "cm")), .p_ckd_legend)
  
  ## Layout: k panels in one row + legend column on right
  lay_ckd <- cbind(matrix(seq_len(k), nrow = 1),
                   k + 1L)
  
  final_ckd <- gridExtra::arrangeGrob(
    grobs         = c(ckd_panels, list(.p_ckd_legend)),
    layout_matrix = lay_ckd,
    widths        = grid::unit(c(rep(1, k), 1.4), "null")
    ## no top title
  )
  
  ckd_fname <- file.path(PATH_FIGURES, sprintf("msa_index_ckdgroup_k%d.png", k))
  png(ckd_fname, width = 24, height = 6, units = "in", res = 300)
  grid::grid.draw(final_ckd)
  dev.off()
  cat(sprintf("Saved: %s  (12 x 6 in, 300 dpi)\n", ckd_fname))
  
  cat(sprintf("\n--- Final check: k = %d ---\n", k))
  cat(sprintf(
    "  Panels produced:  %d  (expected: %d clusters x 5 channels = %d)\n",
    panel_count, k, k * 5L))
  cat(sprintf("  Main index plot:  %s\n", idx_fname))
  cat(sprintf("  CKD group plot:   %s\n\n", ckd_fname))
  
}  # end k loop

## ============================================================
## STEP 12 — Shaping Aspect Analysis
## Studer & Ritschard (2016), as cited in Emery & Berchtold (2023)
## Identify whether timing, duration, or sequencing drives clustering
## ============================================================
cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("STEP 12 — Shaping Aspect Analysis\n")
cat("(Studer & Ritschard 2016 via Emery & Berchtold 2023)\n")
cat(rep("=", 60), "\n\n", sep = "")

## ----------------------------------------------------------
## Build patient × channel aspect table (once, before k-loop)
##
## timing   = year number of FIRST onset in chronological order
##            = max(year_num where state == 1)
##            year 5 = 5 yrs before index (earliest in time)
##            year 1 = 1 yr  before index (most recent)
##            NA if the channel was never present for that patient
##
## duration = total number of years (out of 5) where state == 1
## ----------------------------------------------------------
cat("Computing per-patient timing and duration for each channel...\n")

aspect_pat_list <- lapply(channel_names, function(ch) {
  
  ## columns in y1..y5 order; year_nums matches that order
  cols      <- paste0(ch, "_y", 1:5)
  mat       <- as.matrix(sequence_data_wide[, cols])
  year_nums <- 1:5
  
  timing <- apply(mat, 1L, function(r) {
    yrs <- year_nums[r == 1L]
    if (!length(yrs)) NA_real_ else max(yrs)   # highest = chronologically earliest
  })
  
  data.frame(
    patient_id = sequence_data_wide$patient_id,
    channel    = ch,
    timing     = timing,
    duration   = rowSums(mat),          # 0–5 years present
    stringsAsFactors = FALSE
  )
})

aspect_pat_df <- do.call(rbind, aspect_pat_list)
cat(sprintf("Patient-channel aspect table: %d rows x %d cols\n\n",
            nrow(aspect_pat_df), ncol(aspect_pat_df)))

## ----------------------------------------------------------
## Per-k analysis: 11a (timing), 11b (duration), 11c (table),
##                 11d (interpretation)
## ----------------------------------------------------------
aspect_results <- list()

for (k in top3_candidates) {
  
  cat(rep("-", 60), "\n", sep = "")
  cat(sprintf("Shaping aspects — k = %d\n\n", k))
  
  cl_col <- paste0("cluster_k", k)
  cl_map <- data.frame(
    patient_id = sequence_data_wide$patient_id,
    cluster    = as.integer(sequence_data_wide[[cl_col]]),
    stringsAsFactors = FALSE
  )
  
  aspect_k <- merge(aspect_pat_df, cl_map, by = "patient_id")
  
  ## ---- 11a + 11b: mean timing and duration per cluster × channel ----
  aspect_summary <- aspect_k %>%
    group_by(cluster, channel) %>%
    summarise(
      n                = n(),
      pct_ever_present = round(mean(!is.na(timing)) * 100, 1),
      mean_timing      = round(mean(timing,   na.rm = TRUE), 2),
      mean_duration    = round(mean(duration, na.rm = FALSE), 2),
      .groups = "drop"
    ) %>%
    arrange(cluster, channel)
  
  aspect_results[[paste0("k", k)]] <- aspect_summary
  
  ## ---- 11c: print wide-format summary tables ----
  cat("Timing = mean year of first onset (5 = 5 yrs before index =",
      "earliest; 1 = most recent)\n")
  cat("Duration = mean years present out of 5\n\n")
  
  timing_wide <- aspect_summary %>%
    select(cluster, channel, mean_timing) %>%
    pivot_wider(names_from = channel, values_from = mean_timing)
  
  duration_wide <- aspect_summary %>%
    select(cluster, channel, mean_duration) %>%
    pivot_wider(names_from = channel, values_from = mean_duration)
  
  pct_wide <- aspect_summary %>%
    select(cluster, channel, pct_ever_present) %>%
    pivot_wider(names_from = channel, values_from = pct_ever_present)
  
  cat("-- Mean timing of first onset (year number; 5=earliest, 1=most recent) --\n")
  print(as.data.frame(timing_wide), row.names = FALSE)
  
  cat("\n-- Mean duration (years present out of 5) --\n")
  print(as.data.frame(duration_wide), row.names = FALSE)
  
  cat("\n-- % patients ever present in channel (per cluster) --\n")
  print(as.data.frame(pct_wide), row.names = FALSE)
  cat("\n")
  
  ## ---- 11d: interpretation ----
  ## Metric: between-cluster range of cluster-mean timing / duration
  ## A large range in timing means clusters differ in WHEN disease appears.
  ## A large range in duration means clusters differ in HOW LONG it persists.
  ## If both are small but the channel ordering changes, SEQUENCING dominates.
  
  aspect_range <- aspect_summary %>%
    group_by(channel) %>%
    summarise(
      range_timing   = max(mean_timing,   na.rm = TRUE) -
        min(mean_timing,   na.rm = TRUE),
      range_duration = max(mean_duration, na.rm = TRUE) -
        min(mean_duration, na.rm = TRUE),
      .groups = "drop"
    )
  
  mean_range_timing   <- mean(aspect_range$range_timing,   na.rm = TRUE)
  mean_range_duration <- mean(aspect_range$range_duration, na.rm = TRUE)
  
  cat(sprintf("--- Aspect interpretation for k = %d ---\n", k))
  cat(sprintf(
    "  Mean between-cluster range, timing   (across channels): %.3f yrs\n",
    mean_range_timing))
  cat(sprintf(
    "  Mean between-cluster range, duration (across channels): %.3f yrs\n",
    mean_range_duration))
  
  dominant_aspect <- if (mean_range_timing > 1.5 * mean_range_duration) {
    "TIMING — clusters differ primarily in when diseases first appear"
  } else if (mean_range_duration > 1.5 * mean_range_timing) {
    "DURATION — clusters differ primarily in how long diseases persist"
  } else {
    "MIXED — timing and duration contribute comparably"
  }
  cat(sprintf("  >> Primary shaping aspect: %s\n", dominant_aspect))
  
  ## Sequencing check: Spearman correlation of channel timing ranks across
  ## clusters. Low correlation = the ORDER in which channels appear differs
  ## between clusters → sequencing aspect is present.
  timing_rank_wide <- aspect_summary %>%
    group_by(cluster) %>%
    mutate(timing_rank = rank(-mean_timing, na.last = "keep",
                              ties.method = "average")) %>%
    ungroup() %>%
    select(cluster, channel, timing_rank) %>%
    pivot_wider(names_from  = cluster,
                values_from = timing_rank,
                names_prefix = "cl")
  
  rank_mat <- as.matrix(timing_rank_wide[, -1L, drop = FALSE])
  
  if (ncol(rank_mat) >= 2L && sum(complete.cases(rank_mat)) >= 3L) {
    rank_cors    <- cor(rank_mat, method = "spearman", use = "complete.obs")
    mean_rank_cor <- mean(rank_cors[upper.tri(rank_cors)])
    cat(sprintf(
      "  Mean Spearman r (channel timing order across clusters): %.3f\n",
      mean_rank_cor))
    if (mean_rank_cor < 0.70) {
      cat("  >> Channel onset ordering varies across clusters",
          "— SEQUENCING aspect is present\n")
    } else {
      cat("  >> Channel onset ordering is consistent across clusters",
          "— sequencing aspect is minor\n")
    }
  }
  
  cat("\n")
}  # end k loop

cat("Aspect summary stored in: aspect_results\n")
cat("Access via aspect_results[[\"k3\"]], aspect_results[[\"k4\"]], etc.\n\n")

## ============================================================
## STEP 13 — Select and name the final cluster solution
## ============================================================
cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("STEP 13 — Select and name the final cluster solution\n")

cat(rep("=", 60), "\n\n", sep = "")

## ----------------------------------------------------------
## 13a — Comprehensive comparison table across candidate k
## Columns:
##   k, ASW (full data), HC (full data),
##   perm_pass_asw, perm_pass_hc,
##   min_cluster_pct   — smallest cluster as % of n_patients
##   r2_imbalance      — max/min ratio of channel R² values
##   interpretability  — placeholder (fill manually after
##                        reviewing chronograms)
## ----------------------------------------------------------
cat("--- STEP 13a: Comparison table across candidate k ---\n\n")

sel_tbl <- do.call(rbind, lapply(top3_candidates, function(k) {
  
  kc <- as.character(k)
  
  ## ASW and HC from the full-data clustering (stats_df)
  asw_k <- stats_df[kc, "ASW"]
  hc_k  <- stats_df[kc, "HC"]
  
  ## Permutation test pass/fail (from perm_results)
  pass_asw_k <- if (!is.null(perm_results[[kc]])) perm_results[[kc]]$pass_asw else NA
  pass_hc_k  <- if (!is.null(perm_results[[kc]])) perm_results[[kc]]$pass_hc  else NA
  
  ## Minimum cluster size %
  cl_vec  <- cluster_solutions[[paste0("k", k)]]
  cl_tbl  <- table(cl_vec)
  min_pct <- round(min(cl_tbl) / n_patients * 100, 1)
  
  ## R² imbalance: max / min ratio across the 5 channels
  r2_k      <- r2_df[r2_df$k == k, "r_squared"]
  r2_imb    <- if (min(r2_k, na.rm = TRUE) > 0)
    round(max(r2_k, na.rm = TRUE) / min(r2_k, na.rm = TRUE), 2)
  else NA_real_
  
  data.frame(
    k                 = k,
    ASW               = round(asw_k, 4),
    HC                = round(hc_k,  4),
    perm_pass_ASW     = ifelse(is.na(pass_asw_k), "n/a",
                               ifelse(pass_asw_k, "PASS", "FAIL")),
    perm_pass_HC      = ifelse(is.na(pass_hc_k),  "n/a",
                               ifelse(pass_hc_k,  "PASS", "FAIL")),
    min_cluster_pct   = min_pct,
    r2_imbalance      = r2_imb,
    interpretability  = "TBD — fill after reviewing chronograms",
    stringsAsFactors  = FALSE
  )
}))

rownames(sel_tbl) <- NULL
print(sel_tbl, right = FALSE)
cat("\n")
cat("NOTE: 'interpretability' column should be filled manually after\n")
cat("      reviewing msa_chronogram_k*.png and msa_index_plot_k*.png\n\n")

## ----------------------------------------------------------
## 13b — Decision rules to recommend the preferred k
##
##  Rule 1: Eliminate any k that FAILS BOTH perm_ASW AND perm_HC
##  Rule 2: Highest ASW among survivors
##  Rule 3: If ASW values within 0.02, prefer more balanced R²
##          (lower r2_imbalance)
##  Rule 4: If still tied, prefer smaller k (parsimony)
## ----------------------------------------------------------
cat("--- STEP 13b: Decision rules ---\n\n")

## Rule 1 — eliminate k that fails both tests
eligible <- sel_tbl[!(sel_tbl$perm_pass_ASW == "FAIL" &
                        sel_tbl$perm_pass_HC  == "FAIL"), ]

cat("After Rule 1 (eliminate k failing BOTH perm tests):\n")
if (nrow(eligible) == 0L) {
  cat("  [WARN] All candidate k solutions failed both permutation tests.\n")
  cat("         Falling back to full candidate set for Rules 2-4.\n")
  eligible <- sel_tbl
} else {
  cat("  Remaining candidates: k =", paste(eligible$k, collapse = ", "), "\n")
}

## Rule 2 — highest ASW
if (any(!is.na(eligible$ASW))) {
  max_asw     <- max(eligible$ASW, na.rm = TRUE)
  rule2_cands <- eligible[!is.na(eligible$ASW) & eligible$ASW >= max_asw - 0.02, ]
  cat("\nAfter Rule 2 (ASW within 0.02 of maximum =", round(max_asw, 4), "):\n")
  cat("  Remaining candidates: k =", paste(rule2_cands$k, collapse = ", "), "\n")
} else {
  rule2_cands <- eligible
  cat("\nRule 2 skipped: ASW is NA for all candidates. Using all eligible k.\n")
  cat("  Remaining candidates: k =", paste(rule2_cands$k, collapse = ", "), "\n")
}
if (nrow(rule2_cands) == 0L) {
  cat("  [WARN] Rule 2 produced no candidates; falling back to eligible set.\n")
  rule2_cands <- eligible
}

## Rule 3 — if >1 remain, prefer lower r2_imbalance
if (nrow(rule2_cands) > 1L && any(!is.na(rule2_cands$r2_imbalance))) {
  min_imb     <- min(rule2_cands$r2_imbalance, na.rm = TRUE)
  rule3_cands <- rule2_cands[
    !is.na(rule2_cands$r2_imbalance) &
      rule2_cands$r2_imbalance <= min_imb * 1.1, ]   # 10% tolerance
  cat("\nAfter Rule 3 (most balanced R², imbalance ≤",
      round(min_imb * 1.1, 2), "):\n")
  cat("  Remaining candidates: k =", paste(rule3_cands$k, collapse = ", "), "\n")
} else {
  rule3_cands <- rule2_cands
  if (nrow(rule2_cands) > 1L)
    cat("\nRule 3 skipped: r2_imbalance is NA for all candidates.\n")
}
if (nrow(rule3_cands) == 0L) {
  cat("  [WARN] Rule 3 produced no candidates; falling back to Rule 2 candidates.\n")
  rule3_cands <- rule2_cands
}

## Rule 4 — parsimony: smallest k
recommended_k <- as.integer(min(rule3_cands$k, na.rm = TRUE))
cat("\nAfter Rule 4 (parsimony — smallest k among tied solutions):\n")
if (is.na(recommended_k)) {
  cat("  [ERROR] Could not determine recommended k — all candidate k values are NA.\n")
  cat("          Please inspect sel_tbl, eligible, rule2_cands, rule3_cands.\n")
} else {
  cat(sprintf("  >> RECOMMENDED SOLUTION: k = %d\n\n", recommended_k))
}

## ----------------------------------------------------------
## 13c — Add cluster_k8 to sequence_data_wide
##       Factor with labels "Cluster 1", "Cluster 2", ...
## ----------------------------------------------------------
cat("--- STEP 13c: Adding cluster_k8 to sequence_data_wide ---\n\n")

cl_final_raw <- as.integer(cluster_solutions[[paste0("k", recommended_k)]])
cl_final_levels <- seq_len(recommended_k)
cl_final_labels <- paste0("Cluster ", cl_final_levels)

sequence_data_wide[["cluster_k8"]] <- factor(
  cl_final_raw,
  levels = cl_final_levels,
  labels = cl_final_labels
)

cat(sprintf("  cluster_k8 added as factor with %d levels:\n", recommended_k))
cat("  Labels:", paste(cl_final_labels, collapse = ", "), "\n")
cat("  Distribution:\n")
print(table(sequence_data_wide[["cluster_k8"]]))
cat("\n")
cat("  NOTE: Rename factor levels clinically after interpreting\n")
cat("        the chronograms, e.g.:\n")
cat("  levels(sequence_data_wide$cluster_k8) <-\n")
cat("    c(\"Low comorbidity\", \"Cardiovascular dominant\", ...)\n\n")

## ----------------------------------------------------------
## 13d — Final summary of the recommended solution
## ----------------------------------------------------------
cat("--- STEP 13d: Final solution summary ---\n\n")

kc_rec <- as.character(recommended_k)
rec_row <- sel_tbl[sel_tbl$k == recommended_k, ]

## Cluster sizes
cl_final_tbl  <- table(sequence_data_wide[["cluster_k8"]])
cl_final_pct  <- round(as.numeric(cl_final_tbl) / n_patients * 100, 1)

cat(rep("-", 55), "\n", sep = "")
cat(sprintf("FINAL SOLUTION: k = %d\n", recommended_k))
cat(rep("-", 55), "\n", sep = "")

cat("\nCluster sizes:\n")
for (i in seq_along(cl_final_tbl)) {
  cat(sprintf("  %s: n = %d (%.1f%%)\n",
              names(cl_final_tbl)[i], cl_final_tbl[i], cl_final_pct[i]))
}

cat(sprintf("\nOverall ASW : %.4f\n", rec_row$ASW))
cat(sprintf("Overall HC  : %.4f\n", rec_row$HC))

cat(sprintf("\nPermutation test — ASW: %s  |  HC: %s\n",
            rec_row$perm_pass_ASW, rec_row$perm_pass_HC))

cat("\nChannel R² values:\n")
r2_final <- r2_df[r2_df$k == recommended_k, c("channel", "channel_label", "r_squared")]
rownames(r2_final) <- NULL
print(r2_final)

cat(sprintf("\nR² imbalance (max/min ratio): %.2f\n", rec_row$r2_imbalance))
cat(sprintf("Minimum cluster size: %.1f%%\n", rec_row$min_cluster_pct))

if (!is.null(aspect_results[[paste0("k", recommended_k)]])) {
  cat("\nShaping aspect analysis (mean timing / duration):\n")
  asp <- aspect_results[[paste0("k", recommended_k)]]
  asp_wide_t <- asp %>%
    select(cluster, channel, mean_timing) %>%
    pivot_wider(names_from = channel, values_from = mean_timing)
  asp_wide_d <- asp %>%
    select(cluster, channel, mean_duration) %>%
    pivot_wider(names_from = channel, values_from = mean_duration)
  cat("  Timing:\n")
  print(as.data.frame(asp_wide_t), row.names = FALSE)
  cat("  Duration:\n")
  print(as.data.frame(asp_wide_d), row.names = FALSE)
}

cat("\nChronogram plots to review:\n")
cat(sprintf("  msa_chronogram_k%d.png\n",  recommended_k))
cat(sprintf("  msa_index_plot_k%d.png\n",  recommended_k))
cat(sprintf("  msa_index_ckdgroup_k%d.png\n", recommended_k))

cat(rep("-", 55), "\n", sep = "")
cat("ACTION: Review chronograms and update interpretability flag\n")
cat("        in sel_tbl, then rename cluster_k8 factor levels\n")
cat("        clinically before proceeding to regression analysis.\n")
cat(rep("-", 55), "\n\n", sep = "")

## ============================================================
## FINAL OUTPUT CHECKLIST
## ============================================================
cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("FINAL OUTPUT CHECKLIST\n")
cat(rep("=", 60), "\n", sep = "")

checklist <- list(
  "5 sequence objects created and summarised" =
    all(c("seq_g04", "seq_g09", "seq_g10", "seq_g11", "seq_g14") %in% ls()),
  
  "Cronbach's alpha computed and printed" =
    exists("alpha_result"),
  
  "PCA computed and printed with interpretation" =
    exists("pca_result"),
  
  "Multichannel distance matrix computed (dist_mc)" =
    exists("dist_mc"),
  
  "Dendrogram plotted and saved (msa_dendrogram.png)" =
    file.exists("msa_dendrogram.png"),
  
  "ASW and HC plotted and saved (msa_cluster_quality.png)" =
    file.exists("msa_cluster_quality.png"),
  
  "Candidate cluster solutions identified and printed" =
    exists("top3_candidates"),
  
  "Cluster assignments added to sequence_data_wide" =
    all(paste0("cluster_k", top3_candidates) %in% names(sequence_data_wide)),
  
  "Cluster profiles printed for top candidate solutions" =
    TRUE,
  
  "Channel-specific R² computed and printed (Step 7)" =
    exists("r2_df"),
  
  "Channel R² plot saved (msa_r2_channels.png)" =
    file.exists("msa_r2_channels.png"),
  
  "Permutation test run (null_asw, null_hc computed)" =
    exists("null_asw") && exists("null_hc"),
  
  "Permutation test plots saved (msa_permtest_k*.png)" =
    all(file.exists(sprintf("msa_permtest_k%d.png", top3_candidates))),
  
  "Chronogram grids saved (msa_chronogram_k*.png)" =
    all(file.exists(sprintf("msa_chronogram_k%d.png", top3_candidates))),
  
  "Overall chronogram saved (msa_chronogram_overall.png)" =
    file.exists("msa_chronogram_overall.png"),
  
  "Sequence index plots saved (msa_index_plot_k*.png)" =
    all(file.exists(sprintf("msa_index_plot_k%d.png", top3_candidates))),
  
  "CKD group index plots saved (msa_index_ckdgroup_k*.png)" =
    all(file.exists(sprintf("msa_index_ckdgroup_k%d.png", top3_candidates))),
  
  "Silhouette plots saved (msa_silhouette_k*.png)" =
    all(file.exists(sprintf("msa_silhouette_k%d.png", top3_candidates))),
  
  "Shaping aspect analysis run (aspect_results)" =
    exists("aspect_results") && length(aspect_results) > 0L,
  
  "Final cluster solution selected (recommended_k)" =
    exists("recommended_k"),
  
  "cluster_k8 added to sequence_data_wide" =
    "cluster_k8" %in% names(sequence_data_wide)
)

for (item in names(checklist)) {
  status <- if (isTRUE(checklist[[item]])) "[OK]" else "[MISSING]"
  cat(sprintf("  %s  %s\n", status, item))
}
cat("\n")

write.csv(sequence_data_wide, file.path(PATH_TABLES, "sequence_data_wide.csv"), row.names = FALSE)
write.csv(patient_info, file.path(PATH_TABLES, "patient_info.csv"), row.names = FALSE)
write.csv(final_data, file.path(PATH_TABLES, "final_data.csv"), row.names = FALSE)
write.csv(analysis_table_5yr, file.path(PATH_TABLES, "analysis_table_5yr.csv"), row.names = FALSE)
write.csv(demog_full_cohort, file.path(PATH_TABLES, "demog_full_cohort.csv"), row.names = FALSE)










































# =============================================================================
# manuscript_outputs.R
# Generate all numerical and tabular outputs needed to update the manuscript
# following the carry-forward methodology change in the MSA.
#
# Assumes the following objects exist in the R environment after running
# Analysis3_MSA_updated.R with the carry-forward transformation:
#   - sequence_data_wide   : patient-level wide table with 25 binary cols,
#                            cluster_final, and all outcome variables
#   - analysis_table_5yr   : full patient-level table
#   - sel_tbl              : cluster quality table (ASW, HC, k = 2-15)
#   - r2_df                : channel-specific R2 by k
#   - perm_results         : permutation test results per candidate k
#   - null_asw, null_hc    : permutation null distributions
#   - aspect_results       : shaping aspect analysis results
#   - recommended_k        : selected k (expected = 5)
#   - cluster_solutions    : data.frame of cluster assignments k2..k15
#   - alpha_result         : Cronbach's alpha object (psych package)
#   - pca_result           : PCA object (prcomp)
#
# Outputs written to ./manuscript_outputs/ directory:
#   Tables (CSV): ready to paste into Word
#   Numbers (TXT): all in-text statistics, one per line, labelled
#
# COLUMN NAME ASSUMPTIONS (adjust to match your actual data):
#   expected_slope      : PBST eGFR trajectory slope
#   pred_mean_egfr_last : model-estimated eGFR at index date
#   nadir_egfr          : confirmed nadir eGFR
#   baseline_egfr       : mean eGFR in first 6 months of window
#   age_baseline        : age at baseline
#   sex                 : factor with levels "F" / "M"
#   ckd_stage           : CKD stage (1-5)
#   ckd_group           : "CKD" or "No CKD"
#   cluster_final       : factor, levels "Cluster 1" .. "Cluster k"
# =============================================================================

library(dplyr)
library(tidyr)
library(lmtest)
library(sandwich)

dir.create(PATH_TABLES, showWarnings = FALSE)

# =============================================================================
# CLINICAL OVERRIDE
# recommended_k is set to 10 by the automated selection rule, but k=8 is
# preferred on clinical interpretability grounds. Override here so that all
# downstream sections reference k=8 consistently.
# cluster_final is re-assigned from cluster_k8 to ensure alignment.
# =============================================================================
recommended_k <- 8L
sequence_data_wide$cluster_final <- factor(sequence_data_wide$cluster_k8)

cat("Clinical override applied: recommended_k =", recommended_k, "\n")
cat("cluster_final levels:", nlevels(sequence_data_wide$cluster_final), "\n")
cat("cluster_final distribution:\n")
print(table(sequence_data_wide$cluster_final))


# ----- helpers ----------------------------------------------------------------
r2  <- function(x) round(x, 2)
r3  <- function(x) round(x, 3)
r4  <- function(x) round(x, 4)
pct <- function(x) paste0(round(x * 100, 1), "%")

write_stats <- function(stats_list, filename) {
  lines <- mapply(function(val, nm) paste0(nm, ": ", val),
                  stats_list, names(stats_list))
  writeLines(lines, file.path(PATH_TABLES, filename))
  cat("Written:", filename, "\n")
}

fmt_coef <- function(coefci, ci, varname) {
  if (!varname %in% rownames(coefci)) return("—")
  b     <- r3(coefci[varname, "Estimate"])
  lo    <- r3(ci[varname, 1])
  hi    <- r3(ci[varname, 2])
  p     <- coefci[varname, "Pr(>|t|)"]
  stars <- ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                                           ifelse(p < 0.05, "*", "")))
  paste0(b, stars, " [", lo, ", ", hi, "]")
}

fit_robust <- function(formula, data) {
  mod  <- lm(formula, data = data)
  bp   <- bptest(mod)
  vcv  <- if (bp$p.value < 0.05) vcovHC(mod, type = "HC3") else vcov(mod)
  list(
    mod    = mod,
    coefci = coeftest(mod, vcov = vcv),
    ci     = coefci(mod, vcov = vcv),
    bp_p   = bp$p.value,
    r2     = summary(mod)$r.squared,
    adj_r2 = summary(mod)$adj.r.squared
  )
}

ch_labels <- c(
  g04 = "Endocrine/metabolic (g04)",
  g09 = "Circulatory (g09)",
  g10 = "Respiratory (g10)",
  g11 = "Digestive (g11)",
  g14 = "Genitourinary (g14)"
)
channels   <- paste0("g", c("04", "09", "10", "11", "14"))
time_steps <- paste0("y", 5:1)

expected_cols <- paste0(
  rep(channels, each = 5),
  "_", time_steps
)

n_total <- nrow(sequence_data_wide)

# =============================================================================
# 01 — Cohort and cluster sizes
# =============================================================================
cat("\n--- 01: Cohort and cluster sizes ---\n")

cl_tbl <- table(sequence_data_wide$cluster_final)
cl_pct <- round(prop.table(cl_tbl) * 100, 1)

s1 <- list(n_total = n_total)
for (cl in names(cl_tbl)) {
  s1[[paste0(cl, "_n")]]   <- as.integer(cl_tbl[cl])
  s1[[paste0(cl, "_pct")]] <- paste0(cl_pct[cl], "%")
}
write_stats(s1, "01_cohort_cluster_sizes.txt")

# =============================================================================
# 02 — Mean annual channel prevalence by cluster (Table 6)
# =============================================================================
cat("\n--- 02: Channel prevalence by cluster ---\n")

for (ch in channels) {
  cols <- paste0(ch, "_", time_steps)
  sequence_data_wide[[paste0(ch, "_mean_prev")]] <-
    rowMeans(sequence_data_wide[, cols, drop = FALSE])
}

ch_prev_by_cluster <- sequence_data_wide %>%
  group_by(cluster_final) %>%
  summarise(n = n(),
            across(paste0(channels, "_mean_prev"),
                   ~ paste0(round(mean(.x) * 100, 1), "%"),
                   .names = "{.col}"),
            .groups = "drop")

write.csv(ch_prev_by_cluster,
          file.path(PATH_TABLES,
                    "02_channel_prevalence_by_cluster.csv"),
          row.names = FALSE)
cat("Written: 02_channel_prevalence_by_cluster.csv\n")

# =============================================================================
# 03 — Outcome descriptives by cluster (Table 8)
# =============================================================================
cat("\n--- 03: Outcome descriptives by cluster ---\n")

outcome_by_cluster <- sequence_data_wide %>%
  group_by(cluster_final) %>%
  summarise(
    n                    = n(),
    mean_slope           = r2(mean(expected_slope,       na.rm = TRUE)),
    sd_slope             = r2(sd(expected_slope,         na.rm = TRUE)),
    median_slope         = r2(median(expected_slope,     na.rm = TRUE)),
    q25_slope            = r2(quantile(expected_slope, 0.25, na.rm = TRUE)),
    q75_slope            = r2(quantile(expected_slope, 0.75, na.rm = TRUE)),
    mean_nadir           = r2(mean(nadir_egfr,           na.rm = TRUE)),
    sd_nadir             = r2(sd(nadir_egfr,             na.rm = TRUE)),
    mean_pred_egfr       = r2(mean(pred_mean_egfr_last,  na.rm = TRUE)),
    sd_pred_egfr         = r2(sd(pred_mean_egfr_last,    na.rm = TRUE)),
    mean_age             = r2(mean(age_baseline,          na.rm = TRUE)),
    sd_age               = r2(sd(age_baseline,            na.rm = TRUE)),
    pct_female           = pct(mean(sex == "F",           na.rm = TRUE)),
    pct_ckd_confirmed    = pct(mean(ckd_group == "CKD",  na.rm = TRUE)),
    .groups              = "drop"
  )

write.csv(outcome_by_cluster,
          file.path(PATH_TABLES, "03_outcomes_by_cluster.csv"),
          row.names = FALSE)
cat("Written: 03_outcomes_by_cluster.csv\n")

# Kruskal-Wallis on eGFR slope
kw_slope  <- kruskal.test(expected_slope ~ cluster_final,
                          data = sequence_data_wide)
eps2_slope <- (kw_slope$statistic - recommended_k + 1) /
  (n_total - recommended_k)

write_stats(list(
  KW_H_slope      = round(kw_slope$statistic, 1),
  KW_df_slope     = kw_slope$parameter,
  KW_p_slope      = format.pval(kw_slope$p.value, digits = 3),
  epsilon2_slope  = r4(eps2_slope)
), "03b_kruskal_wallis_slope.txt")

# Kruskal-Wallis on nadir eGFR
kw_nadir <- kruskal.test(nadir_egfr ~ cluster_final,
                         data = sequence_data_wide)
write_stats(list(
  KW_H_nadir  = round(kw_nadir$statistic, 1),
  KW_df_nadir = kw_nadir$parameter,
  KW_p_nadir  = format.pval(kw_nadir$p.value, digits = 3)
), "03c_kruskal_wallis_nadir.txt")

# =============================================================================
# 04 — Cluster quality table (Table 4)
# =============================================================================
cat("\n--- 04: Cluster quality table ---\n")

# Diagnose sel_tbl structure so we can extract ASW and HC safely
cat("sel_tbl column names:", paste(names(sel_tbl), collapse = ", "), "\n")
cat("sel_tbl k values:", paste(sel_tbl$k, collapse = ", "), "\n")

# Identify the correct ASW and HC column names (case-insensitive)
asw_col <- names(sel_tbl)[grepl("^asw$", names(sel_tbl), ignore.case = TRUE)]
hc_col  <- names(sel_tbl)[grepl("^hc$",  names(sel_tbl), ignore.case = TRUE)]
if (length(asw_col) == 0) {
  # Fall back: look for any column containing "asw" or "silhouette"
  asw_col <- names(sel_tbl)[grepl("asw|silhouette", names(sel_tbl),
                                  ignore.case = TRUE)][1]
}
if (length(hc_col) == 0) {
  hc_col  <- names(sel_tbl)[grepl("^hc|hubert", names(sel_tbl),
                                  ignore.case = TRUE)][1]
}
cat("Using ASW column:", asw_col, "\n")
cat("Using HC column: ", hc_col,  "\n")

# Ensure k is the same type in sel_tbl and k_range
sel_tbl$k <- as.integer(sel_tbl$k)

# Build quality table for all k in cluster_solutions (k=2..15).
# ASW and HC are joined from sel_tbl only where available (your top candidates).
# For k values not in sel_tbl the ASW/HC cells will show NA — this is correct
# because sel_tbl only stores the evaluated candidate solutions.
k_all <- as.integer(sub("k", "", names(cluster_solutions)))
k_all <- sort(k_all)

quality_rows <- lapply(k_all, function(k) {
  kc   <- paste0("k", k)
  cl_k <- cluster_solutions[[kc]]
  
  # Cluster sizes
  sizes    <- sort(table(cl_k), decreasing = TRUE)
  size_str <- paste(
    paste0(as.integer(sizes), " (",
           round(as.numeric(sizes) / n_total * 100, 1), "%)"),
    collapse = " / ")
  
  # Join ASW and HC from sel_tbl where available; NA otherwise
  row_idx <- which(sel_tbl$k == k)
  asw_val <- if (length(row_idx) == 1) sel_tbl[[asw_col]][row_idx] else NA_real_
  hc_val  <- if (length(row_idx) == 1) sel_tbl[[hc_col]][row_idx]  else NA_real_
  
  # Mark the selected solution
  selected <- if (k == recommended_k) "<<< SELECTED" else ""
  
  data.frame(k = k, ASW = r4(asw_val), HC = r4(hc_val),
             Cluster_sizes = size_str, Selected = selected,
             stringsAsFactors = FALSE)
})
quality_tbl <- do.call(rbind, quality_rows)

write.csv(quality_tbl,
          file.path(PATH_TABLES, "04_cluster_quality_table.csv"),
          row.names = FALSE)
cat("Written: 04_cluster_quality_table.csv\n")

get_stat <- function(k_val, col) {
  idx <- which(sel_tbl$k == as.integer(k_val))
  if (length(idx) == 1) r4(sel_tbl[[col]][idx]) else NA_real_
}

# Report stats for all k values actually present in sel_tbl
key_stats <- list(recommended_k = recommended_k)
for (kv in sort(unique(as.integer(sel_tbl$k)))) {
  key_stats[[paste0("ASW_k", kv)]] <- get_stat(kv, asw_col)
  key_stats[[paste0("HC_k",  kv)]] <- get_stat(kv, hc_col)
  key_stats[[paste0("perm_ASW_k", kv)]] <-
    if ("perm_pass_ASW" %in% names(sel_tbl))
      sel_tbl[sel_tbl$k == kv, "perm_pass_ASW"] else NA
  key_stats[[paste0("perm_HC_k",  kv)]] <-
    if ("perm_pass_HC" %in% names(sel_tbl))
      sel_tbl[sel_tbl$k == kv, "perm_pass_HC"]  else NA
}
write_stats(key_stats, "04b_quality_key_numbers.txt")

# =============================================================================
# 05 — Inter-channel association: Cronbach's alpha + PCA
# =============================================================================
cat("\n--- 05: Inter-channel association ---\n")

overall_alpha  <- r3(alpha_result$total$raw_alpha)
alpha_drop_mat <- round(alpha_result$alpha.drop[, "raw_alpha", drop = FALSE],
                        3)

pca_summary  <- summary(pca_result)
pc1_var      <- pca_summary$importance["Proportion of Variance", "PC1"]
pc2_var      <- pca_summary$importance["Proportion of Variance", "PC2"]
pc1_loadings <- round(pca_result$rotation[, "PC1"], 3)
pc2_loadings <- round(pca_result$rotation[, "PC2"], 3)

pca_tbl <- data.frame(
  Channel      = rownames(pca_result$rotation),
  PC1_loading  = pc1_loadings,
  PC2_loading  = pc2_loadings
)
write.csv(pca_tbl,
          file.path(PATH_TABLES, "05_pca_loadings.csv"),
          row.names = FALSE)

write_stats(c(
  list(
    cronbach_alpha_overall      = overall_alpha,
    PC1_variance_pct           = pct(pc1_var),
    PC1_plus_PC2_variance_pct  = pct(pc1_var + pc2_var)
  ),
  setNames(as.list(alpha_drop_mat[, 1]),
           paste0("alpha_if_", rownames(alpha_drop_mat), "_removed")),
  setNames(as.list(pc1_loadings),
           paste0("PC1_loading_", names(pc1_loadings))),
  setNames(as.list(pc2_loadings),
           paste0("PC2_loading_", names(pc2_loadings)))
), "05_inter_channel_association.txt")

# =============================================================================
# 06 — Permutation test results
# =============================================================================
cat("\n--- 06: Permutation test ---\n")

perm_rows <- lapply(names(perm_results), function(kc) {
  res <- perm_results[[kc]]
  k   <- as.integer(sub("k", "", kc))
  data.frame(
    k            = k,
    emp_ASW      = r4(res$emp_asw),
    null_p95_ASW = r4(res$null_p95_asw),
    ASW_pass     = ifelse(res$emp_asw > res$null_p95_asw, "PASS", "FAIL"),
    emp_HC       = r4(res$emp_hc),
    null_p05_HC  = r4(res$null_p05_hc),
    HC_pass      = ifelse(res$emp_hc < res$null_p05_hc, "PASS", "FAIL"),
    stringsAsFactors = FALSE
  )
})
perm_tbl <- do.call(rbind, perm_rows)

write.csv(perm_tbl,
          file.path(PATH_TABLES,
                    "06_permutation_test_results.csv"),
          row.names = FALSE)
cat("Written: 06_permutation_test_results.csv\n")

# =============================================================================
# 07 — Channel-specific R2 (Figure 2 / Table 5)
# =============================================================================
cat("\n--- 07: Channel-specific R2 ---\n")

r2_wide <- r2_df %>%
  select(k, channel, r_squared) %>%
  mutate(r_squared = r4(r_squared)) %>%
  pivot_wider(names_from = channel, values_from = r_squared)

write.csv(r2_wide,
          file.path(PATH_TABLES, "07_r2_by_channel_k.csv"),
          row.names = FALSE)
cat("Written: 07_r2_by_channel_k.csv\n")

r2_at_k     <- r2_df[r2_df$k == recommended_k, ]
r2_vals     <- r2_at_k$r_squared
r2_imbalance <- r2(max(r2_vals, na.rm = TRUE) / min(r2_vals, na.rm = TRUE))

write_stats(list(
  r2_imbalance_ratio  = r2_imbalance,
  r2_max_channel      = r2_at_k$channel[which.max(r2_vals)],
  r2_max_value        = r4(max(r2_vals, na.rm = TRUE)),
  r2_min_channel      = r2_at_k$channel[which.min(r2_vals)],
  r2_min_value        = r4(min(r2_vals, na.rm = TRUE))
), "07b_r2_imbalance.txt")

# =============================================================================
# 08 — Shaping aspect analysis (Table 7)
# =============================================================================
cat("\n--- 08: Shaping aspect analysis ---\n")

asp <- aspect_results[[paste0("k", recommended_k)]]
write.csv(asp,
          file.path(PATH_TABLES,
                    "08_shaping_aspect_analysis.csv"),
          row.names = FALSE)
cat("Written: 08_shaping_aspect_analysis.csv\n")

# =============================================================================
# 09 — CKD stage distribution by cluster
# =============================================================================
cat("\n--- 09: CKD stage distribution by cluster ---\n")

stage_by_cluster <- sequence_data_wide %>%
  count(cluster_final, ckd_stage) %>%
  group_by(cluster_final) %>%
  mutate(cell = paste0(n, " (", round(n / sum(n) * 100, 1), "%)")) %>%
  ungroup() %>%
  select(cluster_final, ckd_stage, cell) %>%
  pivot_wider(names_from = cluster_final, values_from = cell,
              values_fill = "0 (0.0%)")

write.csv(stage_by_cluster,
          file.path(PATH_TABLES,
                    "09_ckd_stage_by_cluster.csv"),
          row.names = FALSE)
cat("Written: 09_ckd_stage_by_cluster.csv\n")

# =============================================================================
# 10 — Regression models: eGFR slope and nadir (Tables 9 & 10)
# =============================================================================
cat("\n--- 10: Regression models ---\n")

dat_full <- sequence_data_wide %>%
  filter(!is.na(expected_slope), !is.na(age_baseline),
         !is.na(baseline_egfr),  !is.na(cluster_final)) %>%
  mutate(cluster_final = relevel(factor(cluster_final), ref = "Cluster 1"),
         sex = factor(sex))

cl_vars <- paste0("cluster_final", paste0("Cluster ", 2:recommended_k))

# --- eGFR slope ---
slope_models <- list(
  M1 = fit_robust(expected_slope ~ cluster_final, dat_full),
  M2 = fit_robust(expected_slope ~ cluster_final + age_baseline, dat_full),
  M3 = fit_robust(expected_slope ~ cluster_final + age_baseline + sex,
                  dat_full),
  M4 = fit_robust(expected_slope ~ cluster_final + age_baseline + sex +
                    baseline_egfr, dat_full)
)

all_vars <- c(cl_vars, "age_baseline", "sexM", "baseline_egfr")

slope_reg_rows <- do.call(rbind, lapply(names(slope_models), function(mn) {
  m <- slope_models[[mn]]
  rows <- lapply(all_vars, function(v) {
    data.frame(Model = mn, Variable = v,
               Estimate = fmt_coef(m$coefci, m$ci, v),
               stringsAsFactors = FALSE)
  })
  r2row <- data.frame(Model = mn, Variable = "R2 (adj R2)",
                      Estimate = paste0(r3(m$r2), " (", r3(m$adj_r2), ")"),
                      stringsAsFactors = FALSE)
  rbind(do.call(rbind, rows), r2row)
}))

write.csv(slope_reg_rows,
          file.path(PATH_TABLES,
                    "10a_regression_slope_full_cohort.csv"),
          row.names = FALSE)
cat("Written: 10a_regression_slope_full_cohort.csv\n")

# --- Nadir eGFR ---
nadir_models <- list(
  M1 = fit_robust(nadir_egfr ~ cluster_final, dat_full),
  M2 = fit_robust(nadir_egfr ~ cluster_final + age_baseline, dat_full),
  M3 = fit_robust(nadir_egfr ~ cluster_final + age_baseline + sex, dat_full),
  M4 = fit_robust(nadir_egfr ~ cluster_final + age_baseline + sex +
                    baseline_egfr, dat_full)
)

nadir_reg_rows <- do.call(rbind, lapply(names(nadir_models), function(mn) {
  m <- nadir_models[[mn]]
  rows <- lapply(all_vars, function(v) {
    data.frame(Model = mn, Variable = v,
               Estimate = fmt_coef(m$coefci, m$ci, v),
               stringsAsFactors = FALSE)
  })
  r2row <- data.frame(Model = mn, Variable = "R2 (adj R2)",
                      Estimate = paste0(r3(m$r2), " (", r3(m$adj_r2), ")"),
                      stringsAsFactors = FALSE)
  rbind(do.call(rbind, rows), r2row)
}))

write.csv(nadir_reg_rows,
          file.path(PATH_TABLES,
                    "10b_regression_nadir_full_cohort.csv"),
          row.names = FALSE)
cat("Written: 10b_regression_nadir_full_cohort.csv\n")

# --- Predicted eGFR at index date ---
pred_models <- list(
  M1 = fit_robust(pred_mean_egfr_last ~ cluster_final, dat_full),
  M4 = fit_robust(pred_mean_egfr_last ~ cluster_final + age_baseline + sex +
                    baseline_egfr, dat_full)
)

pred_reg_rows <- do.call(rbind, lapply(names(pred_models), function(mn) {
  m <- pred_models[[mn]]
  rows <- lapply(all_vars, function(v) {
    data.frame(Model = mn, Variable = v,
               Estimate = fmt_coef(m$coefci, m$ci, v),
               stringsAsFactors = FALSE)
  })
  r2row <- data.frame(Model = mn, Variable = "R2 (adj R2)",
                      Estimate = paste0(r3(m$r2), " (", r3(m$adj_r2), ")"),
                      stringsAsFactors = FALSE)
  rbind(do.call(rbind, rows), r2row)
}))

write.csv(pred_reg_rows,
          file.path(PATH_TABLES,
                    "10c_regression_pred_egfr_full_cohort.csv"),
          row.names = FALSE)
cat("Written: 10c_regression_pred_egfr_full_cohort.csv\n")

# =============================================================================
# 11 — Carry-forward impact: prevalence before vs after (new methods text)
# =============================================================================
cat("\n--- 11: Carry-forward prevalence impact ---\n")

# y5 = unchanged earliest step; y1 = most recent (maximally impacted by CF)
prev_y5 <- sequence_data_wide %>%
  summarise(across(paste0(channels, "_y5"), mean)) %>%
  pivot_longer(everything(), names_to = "col",
               values_to = "prev_y5") %>%
  mutate(channel = sub("_y5", "", col))

prev_y1 <- sequence_data_wide %>%
  summarise(across(paste0(channels, "_y1"), mean)) %>%
  pivot_longer(everything(), names_to = "col",
               values_to = "prev_y1") %>%
  mutate(channel = sub("_y1", "", col))

cf_impact <- prev_y5 %>%
  left_join(prev_y1 %>% select(channel, prev_y1), by = "channel") %>%
  mutate(
    channel_label = ch_labels[channel],
    prev_y5_pct   = paste0(round(prev_y5 * 100, 1), "%"),
    prev_y1_pct   = paste0(round(prev_y1 * 100, 1), "%"),
    delta_pct_pts = round((prev_y1 - prev_y5) * 100, 1)
  ) %>%
  select(channel, channel_label, prev_y5_pct, prev_y1_pct, delta_pct_pts)

write.csv(cf_impact,
          file.path(PATH_TABLES,
                    "11_carry_forward_impact.csv"),
          row.names = FALSE)
cat("Written: 11_carry_forward_impact.csv\n")

# =============================================================================
# 12 — Sensitivity subcohort (if available)
# =============================================================================
cat("\n--- 12: Sensitivity subcohort ---\n")

if (exists("sequence_data_wide_bp") && nrow(sequence_data_wide_bp) > 0) {
  n_bp     <- nrow(sequence_data_wide_bp)
  cl_bp    <- table(sequence_data_wide_bp$cluster_final)
  pct_bp   <- round(prop.table(cl_bp) * 100, 1)
  
  bp_sizes <- list(
    n_sensitivity_cohort = n_bp,
    pct_of_full_cohort   = pct(n_bp / n_total)
  )
  for (cl in names(cl_bp)) {
    bp_sizes[[paste0(cl, "_n")]]   <- as.integer(cl_bp[cl])
    bp_sizes[[paste0(cl, "_pct")]] <- paste0(pct_bp[cl], "%")
  }
  write_stats(bp_sizes, "12_sensitivity_subcohort_sizes.txt")
  
  # Subcohort regression: eGFR slope (M1–M5 with systolic BP)
  dat_bp <- sequence_data_wide_bp %>%
    filter(!is.na(expected_slope), !is.na(age_baseline),
           !is.na(baseline_egfr),  !is.na(cluster_final),
           !is.na(mean_sbp)) %>%
    mutate(cluster_final = relevel(factor(cluster_final), ref = "Cluster 1"),
           sex = factor(sex))
  
  bp_slope_models <- list(
    M1 = fit_robust(expected_slope ~ cluster_final, dat_bp),
    M2 = fit_robust(expected_slope ~ cluster_final + age_baseline, dat_bp),
    M3 = fit_robust(expected_slope ~ cluster_final + age_baseline + sex,
                    dat_bp),
    M4 = fit_robust(expected_slope ~ cluster_final + age_baseline + sex +
                      baseline_egfr, dat_bp),
    M5 = fit_robust(expected_slope ~ cluster_final + age_baseline + sex +
                      baseline_egfr + mean_sbp, dat_bp)
  )
  
  bp_all_vars <- c(cl_vars, "age_baseline", "sexM",
                   "baseline_egfr", "mean_sbp")
  
  bp_slope_rows <- do.call(rbind, lapply(names(bp_slope_models), function(mn) {
    m <- bp_slope_models[[mn]]
    rows <- lapply(bp_all_vars, function(v) {
      data.frame(Model = mn, Variable = v,
                 Estimate = fmt_coef(m$coefci, m$ci, v),
                 stringsAsFactors = FALSE)
    })
    r2row <- data.frame(Model = mn, Variable = "R2 (adj R2)",
                        Estimate = paste0(r3(m$r2), " (", r3(m$adj_r2), ")"),
                        stringsAsFactors = FALSE)
    rbind(do.call(rbind, rows), r2row)
  }))
  
  write.csv(bp_slope_rows,
            file.path(PATH_TABLES,
                      "12b_regression_slope_subcohort.csv"),
            row.names = FALSE)
  cat("Written: 12b_regression_slope_subcohort.csv\n")
  
} else {
  cat("  sequence_data_wide_bp not found — skipping subcohort section.\n")
  cat("  Re-run the BP subcohort MSA pipeline first.\n")
}

# =============================================================================
# FINAL CHECKLIST
# =============================================================================
cat("\n", rep("=", 65), "\n", sep = "")
cat("ALL OUTPUTS WRITTEN TO:", PATH_TABLES, "\n")
cat(rep("=", 65), "\n\n", sep = "")

files_out <- list.files(PATH_TABLES, full.names = TRUE)
for (f in files_out) {
  sz <- round(file.size(f) / 1024, 1)
  cat(sprintf("  %-58s  %5.1f KB\n", basename(f), sz))
}

cat("\n")
cat("MANUSCRIPT UPDATE CHECKLIST\n")
cat(rep("-", 65), "\n", sep = "")
items <- c(
  "Methods — carry-forward rationale added         <- 11_carry_forward_impact.csv",
  "Table 4 — cluster quality (ASW, HC, sizes)      <- 04_cluster_quality_table.csv",
  "Figure 2 — channel R2 bar chart                 <- 07_r2_by_channel_k.csv",
  "Table 5 — channel R2 by k                       <- 07_r2_by_channel_k.csv",
  "Table 6 — cluster profiles (channel prev)       <- 02 + 03 + 09 combined",
  "Table 7 — shaping aspect analysis               <- 08_shaping_aspect_analysis.csv",
  "Table 8 — outcome descriptives by cluster       <- 03_outcomes_by_cluster.csv",
  "Table 9 — regression slope (full cohort)        <- 10a_regression_slope_full_cohort.csv",
  "Table 9 — regression nadir (full cohort)        <- 10b_regression_nadir_full_cohort.csv",
  "Table 10 — regression slope (BP subcohort)      <- 12b_regression_slope_subcohort.csv",
  "In-text — inter-channel association             <- 05_inter_channel_association.txt",
  "In-text — permutation test results              <- 06_permutation_test_results.csv",
  "In-text — cohort and cluster sizes              <- 01_cohort_cluster_sizes.txt",
  "In-text — KW test eGFR slope                   <- 03b_kruskal_wallis_slope.txt",
  "In-text — KW test nadir eGFR                   <- 03c_kruskal_wallis_nadir.txt",
  "In-text — R2 imbalance                         <- 07b_r2_imbalance.txt",
  "In-text — cluster quality key numbers          <- 04b_quality_key_numbers.txt"
)
for (item in items) cat("  [ ]", item, "\n")
cat("\n")