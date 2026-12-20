## =============================================================================
## 07_revision_analyses.R
##
## Additional analyses requested in peer review (Biomedicines, December 2026).
## Run AFTER scripts 01-05 (needs the objects from the ckpt_after_04_key
## checkpoint; loads it automatically if they are not in memory).
##
## Sections (each can be switched on/off below):
##   S1  Cluster quality indices k = 2..15 (ASW, Hubert's C)     -> Table S4
##   S2  k = 8 vs k = 9 / k = 10 cross-tabulation + profiles      -> stability text
##   S3  Subsampling stability (Jaccard per cluster, ARI)         -> R1 robustness
##   S4  Encoding sensitivity (no carry-forward; chronicity-confirmed)
##   S5  Benchmark: clusters vs comorbidity count / channel indicators
##   S6  Sensitivity: uncensored OLS, raw last eGFR, censoring %  -> table notes
##   S7  Linear mixed-effects model of raw eGFR (cluster x time)
##   S8  Confirmed-CKD subgroup incl. post-index eGFR slope
##   S9  Descriptives by cluster (measurement density, contacts,
##       mortality, medications, data-quality flags)
##   S10 Inverse-probability-of-selection weighting (IPW)
##   S11 Key numbers for the Methods/Results text
##
## All outputs: output/tables/revision/R07_*.csv  and the full console log
##              output/tables/revision/R07_log.txt
## =============================================================================

## ---- Switches -------------------------------------------------------------
RUN_S1_QUALITY    <- TRUE
RUN_S2_CROSSTAB   <- TRUE
RUN_S3_STABILITY  <- TRUE   # slowest section (B hierarchical clusterings)
RUN_S4_ENCODING   <- TRUE   # two extra seqdistmc() runs
RUN_S5_BENCHMARK  <- TRUE
RUN_S6_SENS       <- TRUE
RUN_S7_LMM        <- TRUE
RUN_S8_CKD        <- TRUE
RUN_S9_DESCR      <- TRUE
RUN_S10_IPW       <- TRUE
RUN_S11_NUMBERS   <- TRUE

STAB_B        <- 50     # number of subsamples in S3
STAB_FRAC     <- 0.80   # subsample fraction in S3
K_FINAL       <- 8
TOBIT_UPPER   <- 90

## =============================================================================
## Setup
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

## Packages: install any that are missing (binary repo for Ubuntu noble)
ensure_pkg <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss) > 0) {
    codename <- tryCatch(system("lsb_release -cs", intern = TRUE), error = function(e) "noble")
    old <- options(repos = c(CRAN = paste0("https://p3m.dev/cran/__linux__/", codename, "/latest")))
    on.exit(options(old))
    install.packages(miss)
    miss2 <- miss[!vapply(miss, requireNamespace, logical(1), quietly = TRUE)]
    if (length(miss2) > 0) {
      options(repos = c(CRAN = "https://cloud.r-project.org"))
      install.packages(miss2)
    }
  }
}
ensure_pkg(c("dplyr", "tidyr", "survival", "AER", "lmtest", "sandwich",
             "cluster", "TraMineR", "lme4", "fastcluster"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(survival)
  library(AER)
  library(lmtest)
  library(sandwich)
  library(cluster)
  library(TraMineR)
  library(lme4)
})

## stats::hclust is what script 04 used. fastcluster is much faster but may break
## ties between equal distances differently; it is only used if it reproduces the
## script-04 solution exactly (checked below).
hclust_fast <- stats::hclust
options(width = 200)

msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"),
                                 paste0(..., collapse = "")))
hdr <- function(x) cat("\n", strrep("=", 75), "\n", x, "\n", strrep("=", 75), "\n", sep = "")
wcsv <- function(x, name) {
  f <- file.path(PATH_REV, paste0("R07_", name, ".csv"))
  write.csv(x, f, row.names = FALSE)
  msg("Written: ", f)
}

## Log everything printed to the console into a text file as well
log_file <- file.path(PATH_REV, "R07_log.txt")
sink(log_file, split = TRUE)
msg("07_revision_analyses.R started")

## =============================================================================
## Inputs
## =============================================================================
needed <- c("sequence_data_wide", "cluster_solutions", "seq_list", "seq_filtered",
            "egfr_data_final", "demog_full_cohort", "pbst_outcome_final",
            "analysis_table_5yr")
if (!all(vapply(needed, exists, logical(1)))) {
  ck <- sort(list.files(file.path(REPO_ROOT, "output"), pattern = "^ckpt_after_04_key",
                        full.names = TRUE))
  if (length(ck) == 0) stop("Objects missing and no ckpt_after_04_key checkpoint found.")
  msg("Loading checkpoint ", ck[length(ck)])
  list2env(readRDS(ck[length(ck)]), envir = globalenv())
}
missing_obj <- needed[!vapply(needed, exists, logical(1))]
if (length(missing_obj) > 0) stop("Still missing: ", paste(missing_obj, collapse = ", "))

CHANNELS  <- c("g04", "g09", "g10", "g11", "g14")
CH_LABELS <- c(g04 = "Endocrine/metabolic", g09 = "Circulatory", g10 = "Respiratory",
               g11 = "Digestive", g14 = "Genitourinary")
seq_cols  <- function(ch) paste0(ch, "_y", 5:1)    # oldest -> most recent

## Cluster labels (must match script 05)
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
REF_LABEL <- "No discernible comorbidity trajectory"

## Row alignment check: cluster_solutions rows are in sequence_data_wide order
k8_num <- as.integer(gsub("\\D", "", as.character(sequence_data_wide$cluster_k8)))
stopifnot(nrow(cluster_solutions) == nrow(sequence_data_wide),
          all(k8_num == cluster_solutions$k8))
stopifnot(nrow(seq_list[[1]]) == nrow(sequence_data_wide))

## Patient-level modelling data (identical construction to script 05)
sdw <- sequence_data_wide %>%
  mutate(patient_id = as.character(patient_id),
         k8 = k8_num,
         k9 = cluster_solutions$k9,
         k10 = cluster_solutions$k10)

model_data <- sdw %>%
  mutate(
    cluster = factor(k8, levels = 1:8, labels = unname(cluster_labels)),
    cluster = relevel(cluster, ref = REF_LABEL),
    sex = factor(case_when(sex == "F" ~ "Female", sex == "M" ~ "Male",
                           TRUE ~ NA_character_), levels = c("Male", "Female")),
    ## comorbidity burden measures used in S5
    n_channels_y1 = rowSums(across(all_of(paste0(CHANNELS, "_y1")))),
    channel_years = rowSums(across(all_of(unlist(lapply(CHANNELS, seq_cols)))))
  ) %>%
  filter(!is.na(expected_slope), !is.na(pred_mean_egfr_last), !is.na(age_baseline))

analysis_data <- model_data %>%
  filter(!is.na(cluster), !is.na(age_baseline), !is.na(sex), !is.na(baseline_egfr),
         !is.na(drug_ppi), !is.na(drug_nsaid), !is.na(drug_statin),
         !is.na(drug_metformin), !is.na(drug_ace_arb))

msg(sprintf("model_data: %d patients; analysis_data (complete covariates): %d",
            nrow(model_data), nrow(analysis_data)))
print(table(analysis_data$cluster))

## =============================================================================
## Shared model helpers
## =============================================================================
F_BASE <- "age_baseline + sex + baseline_egfr"

fit_ols <- function(rhs, y, data, weights = NULL) {
  f <- as.formula(paste(y, "~", rhs))
  if (is.null(weights)) lm(f, data = data) else lm(f, data = data, weights = data[[weights]])
}
fit_tobit <- function(rhs, y, data, weights = NULL) {
  f <- as.formula(paste(y, "~", rhs))
  d <- data[!is.na(data[[y]]), , drop = FALSE]
  if (is.null(weights)) {
    tobit(f, right = TOBIT_UPPER, data = d)
  } else {
    d$.w <- d[[weights]]
    tobit(f, right = TOBIT_UPPER, data = d, weights = .w, robust = TRUE)
  }
}
## Tidy coefficients (HC3 for OLS; model-based or robust for Tobit) + Holm on cluster terms
tidy_ols <- function(m, label) {
  ct <- coeftest(m, vcov = vcovHC(m, type = "HC3"))
  data.frame(model = label, term = rownames(ct), estimate = ct[, 1], se = ct[, 2],
             p_value = ct[, 4], ci_low = ct[, 1] - 1.96 * ct[, 2],
             ci_high = ct[, 1] + 1.96 * ct[, 2], n = nobs(m), row.names = NULL)
}
tidy_tobit <- function(m, label) {
  tab <- suppressWarnings(summary(m))$coefficients   # summary.tobit's Wald test warns about "-" in labels
  tab <- tab[rownames(tab) != "Log(scale)", , drop = FALSE]
  data.frame(model = label, term = rownames(tab), estimate = tab[, 1], se = tab[, 2],
             p_value = tab[, ncol(tab)], ci_low = tab[, 1] - 1.96 * tab[, 2],
             ci_high = tab[, 1] + 1.96 * tab[, 2], n = nobs(m), row.names = NULL)
}
add_holm <- function(res) {
  res %>% group_by(model) %>%
    mutate(p_holm = {
      is_cl <- grepl("^cluster", term)
      out <- rep(NA_real_, n())
      out[is_cl] <- p.adjust(p_value[is_cl], method = "holm")
      out
    }) %>% ungroup()
}
show_cluster_terms <- function(res, title) {
  cat("\n--- ", title, " ---\n", sep = "")
  res %>% filter(grepl("^cluster", term)) %>%
    transmute(model, term = sub("^cluster", "", term), estimate = round(estimate, 3),
              ci = sprintf("[%.3f, %.3f]", ci_low, ci_high),
              p = signif(p_value, 3), p_holm = signif(p_holm, 3), n) %>%
    as.data.frame() %>% print(row.names = FALSE)
}
OUTCOMES <- list(
  slope = list(y = "expected_slope",      type = "ols",   label = "eGFR slope"),
  last  = list(y = "pred_mean_egfr_last", type = "tobit", label = "Model-estimated eGFR at last observation"),
  nadir = list(y = "nadir_egfr",          type = "tobit", label = "Nadir eGFR")
)
fit_outcome <- function(o, rhs, data, weights = NULL) {
  if (o$type == "ols") fit_ols(rhs, o$y, data, weights) else fit_tobit(rhs, o$y, data, weights)
}
tidy_outcome <- function(o, m, label) if (o$type == "ols") tidy_ols(m, label) else tidy_tobit(m, label)

## Adjusted Rand index (no extra package needed)
ari <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  sum_comb <- sum(choose(tab, 2))
  a_comb <- sum(choose(rowSums(tab), 2)); b_comb <- sum(choose(colSums(tab), 2))
  expected <- a_comb * b_comb / choose(n, 2)
  maxidx <- (a_comb + b_comb) / 2
  (sum_comb - expected) / (maxidx - expected)
}

## Channel profile of any clustering (mean prevalence per channel, % of years present)
channel_profile <- function(cl, data = sdw) {
  out <- lapply(CHANNELS, function(ch) {
    tapply(rowMeans(data[, seq_cols(ch)]), cl, mean) * 100
  })
  prof <- as.data.frame(do.call(cbind, out))
  names(prof) <- paste0(CHANNELS, "_pct")
  prof$cluster <- rownames(prof)
  prof$n <- as.integer(table(cl)[prof$cluster])
  prof %>% dplyr::select(cluster, n, everything()) %>%
    mutate(across(ends_with("_pct"), ~ round(.x, 1)))
}
## Short automatic description of a profile row (channels with >= 50% prevalence)
describe_profile <- function(prof) {
  apply(prof[, paste0(CHANNELS, "_pct")], 1, function(r) {
    hit <- CH_LABELS[CHANNELS][r >= 50]
    if (length(hit) == 0) "none >= 50%" else paste(hit, collapse = " + ")
  })
}

## Multichannel OM distance, same settings as script 04
mc_dist <- function(channels) {
  seqdistmc(channels = channels, method = "OM", sm = "CONSTANT", indel = 0.5, norm = TRUE)
}
make_seq <- function(df_cols) {
  seqdef(df_cols, alphabet = c(0, 1), states = c("absent", "present"),
         labels = c("Absent", "Present"), xtstep = 1)
}

## Distance matrix for the main analysis (needed by S1, S3)
dist_mc <- NULL
if (RUN_S1_QUALITY || RUN_S3_STABILITY) {
  dm_file <- file.path(REPO_ROOT, "output", "R07_dist_mc.rds")
  if (file.exists(dm_file)) {
    msg("Loading cached distance matrix ", dm_file)
    dist_mc <- readRDS(dm_file)
  } else {
    msg("Computing multichannel distance matrix (same settings as script 04)...")
    dist_mc <- mc_dist(seq_list)
    saveRDS(dist_mc, dm_file, compress = FALSE)
  }
  dist_mc <- as.matrix(dist_mc)
  ## Reproducibility check: Ward + cut at k = 8 must give the published clusters
  hc_chk <- stats::hclust(as.dist(dist_mc), method = "ward.D2")
  agree <- ari(cutree(hc_chk, k = K_FINAL), cluster_solutions$k8)
  msg(sprintf("Reproducibility check: ARI(recomputed k=8, script-04 k=8) = %.4f", agree))
  if (agree < 0.999) warning("Recomputed clustering differs from script 04 - check inputs.")
  if (requireNamespace("fastcluster", quietly = TRUE)) {
    hc_fc <- fastcluster::hclust(as.dist(dist_mc), method = "ward.D2")
    if (ari(cutree(hc_fc, k = K_FINAL), cluster_solutions$k8) > 0.9999) {
      hclust_fast <- fastcluster::hclust
      msg("fastcluster reproduces the script-04 solution: using it for subsampling (faster).")
    } else {
      msg("fastcluster breaks ties differently: using stats::hclust throughout.")
    }
    rm(hc_fc)
  }
  rm(hc_chk); invisible(gc())
}

## =============================================================================
## S1 — Cluster quality indices (ASW, Hubert's C), k = 2..15
## =============================================================================
if (RUN_S1_QUALITY) {
  hdr("S1  Cluster quality indices (Average Silhouette Width, Hubert's C)")
  N <- nrow(dist_mc)
  d_low <- dist_mc[lower.tri(dist_mc)]
  n_pairs <- length(d_low)
  cs <- cumsum(sort(d_low))           # cumulative sums of ascending distances
  total_d <- cs[n_pairs]
  rm(d_low); invisible(gc())

  qual <- lapply(2:15, function(k) {
    cl <- cluster_solutions[[paste0("k", k)]]
    sil <- silhouette(cl, dmatrix = dist_mc)
    asw <- mean(sil[, "sil_width"])
    W <- 0; nw <- 0
    for (g in unique(cl)) {
      idx <- which(cl == g)
      if (length(idx) > 1) {
        W  <- W + sum(dist_mc[idx, idx]) / 2
        nw <- nw + choose(length(idx), 2)
      }
    }
    w_min <- cs[nw]
    w_max <- total_d - cs[n_pairs - nw]
    hc <- (W - w_min) / (w_max - w_min)
    sizes <- sort(table(cl), decreasing = TRUE)
    data.frame(k = k, ASW = round(asw, 4), HC = round(hc, 4),
               smallest_cluster = min(sizes),
               sizes = paste(sizes, collapse = " / "))
  })
  qual <- bind_rows(qual)
  print(qual[, c("k", "ASW", "HC", "smallest_cluster")], row.names = FALSE)
  wcsv(qual, "S1_cluster_quality_k2_15")
  rm(cs); invisible(gc())
}

## =============================================================================
## S2 — k = 8 vs k = 9 and k = 10: where do the clusters split?
## =============================================================================
if (RUN_S2_CROSSTAB) {
  hdr("S2  Cross-tabulation of the k = 8 solution with k = 9 and k = 10")
  for (kk in c(9, 10)) {
    tab <- table(k8 = sdw$k8, kalt = sdw[[paste0("k", kk)]])
    cat(sprintf("\nRows: k = 8 clusters (numbered as in script 04/05); columns: k = %d clusters\n", kk))
    print(tab)
    wcsv(as.data.frame.matrix(tab) %>% mutate(k8_cluster = rownames(.), .before = 1),
         sprintf("S2_crosstab_k8_k%d", kk))
    prof <- channel_profile(sdw[[paste0("k", kk)]])
    prof$description <- describe_profile(prof)
    cat(sprintf("\nChannel profile of the k = %d clusters (%% of the 5 annual steps present):\n", kk))
    print(prof, row.names = FALSE)
    wcsv(prof, sprintf("S2_profile_k%d", kk))
  }
  prof8 <- channel_profile(sdw$k8)
  prof8$label <- cluster_labels[prof8$cluster]
  cat("\nChannel profile of the k = 8 clusters:\n")
  print(prof8, row.names = FALSE)
  wcsv(prof8, "S2_profile_k8")

  ## Which k=8 cluster splits at k=9, and what does the new sub-cluster look like?
  split9 <- as.data.frame(table(k8 = sdw$k8, k9 = sdw$k9)) %>% filter(Freq > 0) %>%
    group_by(k8) %>% filter(n() > 1) %>% ungroup()
  if (nrow(split9) > 0) {
    cat("\nk = 8 cluster(s) split at k = 9:\n"); print(split9, row.names = FALSE)
    for (k8c in unique(split9$k8)) {
      sub <- sdw %>% filter(k8 == as.integer(as.character(k8c)))
      cat(sprintf("\nSub-cluster profiles within k=8 cluster %s (%s):\n", k8c,
                  cluster_labels[as.character(k8c)]))
      p <- channel_profile(sub$k9, data = sub); p$description <- describe_profile(p)
      print(p, row.names = FALSE)
    }
  }
}

## =============================================================================
## S3 — Subsampling stability of the k = 8 solution
##   B subsamples of STAB_FRAC of patients (without replacement); Ward.D2 on the
##   sub-matrix (OM distances between two patients do not depend on the rest of
##   the sample, so the sub-matrix equals a re-computation); cut at k = 8.
##   Per original cluster: Jaccard similarity with the best-matching subsample
##   cluster (Hennig 2007 criterion: >= 0.75 stable, 0.6-0.75 patterns, < 0.5
##   dissolved). Overall: adjusted Rand index vs the full-sample solution.
## =============================================================================
if (RUN_S3_STABILITY) {
  hdr(sprintf("S3  Subsampling stability (B = %d, %.0f%% subsamples)", STAB_B, 100 * STAB_FRAC))
  set.seed(2026)
  N <- nrow(dist_mc)
  full_cl <- cluster_solutions$k8
  jac <- matrix(NA_real_, nrow = STAB_B, ncol = K_FINAL,
                dimnames = list(NULL, cluster_labels[as.character(1:K_FINAL)]))
  ari_b <- numeric(STAB_B)
  t_start <- Sys.time()
  for (b in seq_len(STAB_B)) {
    idx <- sort(sample.int(N, size = round(STAB_FRAC * N)))
    hc_b <- hclust_fast(as.dist(dist_mc[idx, idx]), method = "ward.D2")
    cl_b <- cutree(hc_b, k = K_FINAL)
    cl_f <- full_cl[idx]
    ari_b[b] <- ari(cl_f, cl_b)
    for (g in 1:K_FINAL) {
      A <- cl_f == g
      if (!any(A)) next
      jac[b, g] <- max(vapply(1:K_FINAL, function(h) {
        B <- cl_b == h
        sum(A & B) / sum(A | B)
      }, numeric(1)))
    }
    if (b == 1 || b %% 10 == 0)
      msg(sprintf("  subsample %d/%d done (elapsed %.1f min)", b, STAB_B,
                  as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  }
  stab <- data.frame(
    cluster = colnames(jac),
    n_full = as.integer(table(factor(full_cl, levels = 1:K_FINAL))),
    mean_jaccard = round(colMeans(jac, na.rm = TRUE), 3),
    median_jaccard = round(apply(jac, 2, median, na.rm = TRUE), 3),
    pct_recovered_ge_0.75 = round(100 * colMeans(jac >= 0.75, na.rm = TRUE), 1),
    pct_dissolved_lt_0.5 = round(100 * colMeans(jac < 0.5, na.rm = TRUE), 1)
  )
  print(stab, row.names = FALSE)
  cat(sprintf("\nAdjusted Rand index vs full solution: mean %.3f (range %.3f - %.3f)\n",
              mean(ari_b), min(ari_b), max(ari_b)))
  wcsv(stab, "S3_stability_jaccard")
  wcsv(data.frame(subsample = seq_len(STAB_B), ARI = round(ari_b, 4)), "S3_stability_ari")
}

## =============================================================================
## S4 — Encoding sensitivity
##   (a) No carry-forward: annual indicators as recorded
##   (b) Chronicity-confirmed: a channel is switched on only from the year of
##       its SECOND diagnosis on a separate date within the 5-year window, then
##       carried forward (guards against one-off / rule-out codes)
##   For each: Ward.D2, k = 8, compared with the main solution (ARI, cross-tab,
##   profiles) and M4 refitted with the alternative clusters.
## =============================================================================
if (RUN_S4_ENCODING) {
  hdr("S4  Encoding sensitivity (no carry-forward; chronicity-confirmed)")
  ids <- sdw$patient_id
  sf <- seq_filtered %>%
    mutate(patient_id = as.character(patient_id),
           adm_date = as.Date(admission_datetime),
           ch = paste0("g", bno_group_no)) %>%
    filter(patient_id %in% ids, ch %in% CHANNELS)

  to_wide <- function(long) {   # long: patient_id, ch, year (1..5), present
    w <- long %>% mutate(col = paste0(ch, "_y", year)) %>%
      distinct(patient_id, col) %>% mutate(v = 1L) %>%
      pivot_wider(names_from = col, values_from = v, values_fill = 0L)
    w <- tibble(patient_id = ids) %>% left_join(w, by = "patient_id")
    for (cc in unlist(lapply(CHANNELS, seq_cols))) {
      if (!cc %in% names(w)) w[[cc]] <- 0L
      w[[cc]] <- ifelse(is.na(w[[cc]]), 0L, as.integer(w[[cc]]))
    }
    w
  }
  carry_forward <- function(w) {
    for (ch in CHANNELS) for (yy in 4:1) {
      w[[paste0(ch, "_y", yy)]] <- pmax(w[[paste0(ch, "_y", yy)]], w[[paste0(ch, "_y", yy + 1)]])
    }
    w
  }

  ## (a) no carry-forward
  wide_raw <- to_wide(sf %>% transmute(patient_id, ch, year = years_before_index))
  ## (b) chronicity-confirmed: year of the 2nd distinct diagnosis date per channel
  confirm <- sf %>% distinct(patient_id, ch, adm_date, years_before_index) %>%
    arrange(patient_id, ch, adm_date) %>% group_by(patient_id, ch) %>%
    filter(n() >= 2) %>% slice(2) %>% ungroup() %>%
    transmute(patient_id, ch, year = years_before_index)
  wide_conf <- carry_forward(to_wide(confirm))

  ## Sanity check: rebuilding the MAIN encoding the same way must reproduce sdw
  wide_main_chk <- carry_forward(wide_raw)
  main_cols <- unlist(lapply(CHANNELS, seq_cols))
  mism <- sum(as.matrix(wide_main_chk[, main_cols]) != as.matrix(sdw[, main_cols]))
  msg(sprintf("Check: rebuilt main encoding differs from script-04 encoding in %d cells (expect 0)", mism))

  encodings <- list(no_carry_forward = wide_raw, chronicity_confirmed = wide_conf)
  for (enc in names(encodings)) {
    w <- encodings[[enc]]
    cat(sprintf("\n### Encoding: %s\n", enc))
    prev <- sapply(CHANNELS, function(ch) round(100 * mean(w[[paste0(ch, "_y1")]]), 1))
    cat("Prevalence at year 1 (%):\n"); print(prev)
    chans <- lapply(CHANNELS, function(ch) make_seq(as.data.frame(w[, seq_cols(ch)])))
    names(chans) <- CHANNELS
    msg("  computing distance matrix...")
    dm_alt <- mc_dist(chans)
    hc_alt <- stats::hclust(as.dist(dm_alt), method = "ward.D2")
    rm(dm_alt); invisible(gc())
    cl_alt <- cutree(hc_alt, k = K_FINAL)
    cat(sprintf("ARI vs main k = 8 solution: %.3f\n", ari(cl_alt, sdw$k8)))
    tab <- table(main = cluster_labels[as.character(sdw$k8)], alternative = cl_alt)
    print(tab)
    prof <- channel_profile(cl_alt, data = w %>% as.data.frame())
    prof$description <- describe_profile(prof)
    print(prof, row.names = FALSE)
    wcsv(as.data.frame.matrix(tab) %>% mutate(main_cluster = rownames(.), .before = 1),
         paste0("S4_crosstab_", enc))
    wcsv(prof, paste0("S4_profile_", enc))

    ## M4 with the alternative clusters; reference = cluster with the lowest burden
    ref_alt <- prof$cluster[which.min(rowSums(prof[, paste0(CHANNELS, "_pct")]))]
    alt_lab <- setNames(paste0("A", prof$cluster, ": ", prof$description), prof$cluster)
    d_alt <- analysis_data %>%
      left_join(tibble(patient_id = ids, cl_alt = cl_alt), by = "patient_id") %>%
      mutate(cluster = relevel(factor(alt_lab[as.character(cl_alt)]),
                               ref = alt_lab[ref_alt]))
    res <- bind_rows(lapply(names(OUTCOMES), function(on) {
      o <- OUTCOMES[[on]]
      m <- fit_outcome(o, paste("cluster +", F_BASE), d_alt)
      tidy_outcome(o, m, paste0(o$label, " (M4)"))
    })) %>% add_holm()
    show_cluster_terms(res, paste0("M4 with ", enc, " clusters (reference: ", alt_lab[ref_alt], ")"))
    wcsv(res, paste0("S4_M4_", enc))
  }
}

## =============================================================================
## S5 — Benchmark: do trajectory clusters add information beyond simpler
##      comorbidity summaries?  (all models adjust for age, sex, baseline eGFR)
## =============================================================================
if (RUN_S5_BENCHMARK) {
  hdr("S5  Benchmark against comorbidity count and channel indicators")
  ch_ind <- paste0(CHANNELS, "_y1", collapse = " + ")   # channel present (ever, given carry-forward)
  specs <- list(
    "B0: covariates only"                = F_BASE,
    "B1: + number of channels (0-5)"     = paste(F_BASE, "+ n_channels_y1"),
    "B2: + channel-years (0-25)"         = paste(F_BASE, "+ channel_years"),
    "B3: + 5 channel indicators"         = paste(F_BASE, "+", ch_ind),
    "B4: + cluster (= M4)"               = paste(F_BASE, "+ cluster"),
    "B5: + cluster + number of channels" = paste(F_BASE, "+ cluster + n_channels_y1"),
    "B6: + cluster + 5 channel indicators" = paste(F_BASE, "+ cluster +", ch_ind)
  )
  bench_all <- list(); tests_all <- list()
  for (on in names(OUTCOMES)) {
    o <- OUTCOMES[[on]]
    d <- analysis_data[!is.na(analysis_data[[o$y]]), ]
    mods <- lapply(specs, function(rhs) fit_outcome(o, rhs, d))
    fit_tab <- bind_rows(lapply(names(mods), function(nm) {
      m <- mods[[nm]]
      data.frame(outcome = o$label, model = nm, n = nobs(m),
                 df = attr(logLik(m), "df"), logLik = round(as.numeric(logLik(m)), 2),
                 AIC = round(AIC(m), 1), BIC = round(BIC(m), 1),
                 R2 = if (o$type == "ols") round(summary(m)$r.squared, 4) else NA,
                 adj_R2 = if (o$type == "ols") round(summary(m)$adj.r.squared, 4) else NA)
    })) %>% mutate(delta_AIC_vs_B0 = round(AIC - AIC[1], 1))
    cat(sprintf("\n--- %s ---\n", o$label)); print(fit_tab, row.names = FALSE)
    bench_all[[on]] <- fit_tab

    ## Nested tests: joint contribution of the cluster block
    pairs <- list(c("B0: covariates only", "B4: + cluster (= M4)"),
                  c("B1: + number of channels (0-5)", "B5: + cluster + number of channels"),
                  c("B3: + 5 channel indicators", "B6: + cluster + 5 channel indicators"))
    tests <- bind_rows(lapply(pairs, function(pp) {
      m0 <- mods[[pp[1]]]; m1 <- mods[[pp[2]]]
      if (o$type == "ols") {
        wt <- suppressWarnings(waldtest(m0, m1, vcov = function(x) vcovHC(x, type = "HC3"), test = "F"))
        data.frame(outcome = o$label, reduced = pp[1], full = pp[2], test = "Wald F (HC3)",
                   statistic = round(wt$F[2], 3), df = abs(wt$Df[2]), p_value = signif(wt$`Pr(>F)`[2], 3))
      } else {
        lr <- 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m0)))
        ddf <- attr(logLik(m1), "df") - attr(logLik(m0), "df")
        data.frame(outcome = o$label, reduced = pp[1], full = pp[2], test = "LR chi-square",
                   statistic = round(lr, 3), df = ddf,
                   p_value = signif(pchisq(lr, ddf, lower.tail = FALSE), 3))
      }
    }))
    cat("\nDoes the cluster block add to the reduced model?\n"); print(tests, row.names = FALSE)
    tests_all[[on]] <- tests
  }
  wcsv(bind_rows(bench_all), "S5_benchmark_fit")
  wcsv(bind_rows(tests_all), "S5_benchmark_tests")
}

## =============================================================================
## S6 — Sensitivity analyses for the eGFR-level outcomes
##   (a) uncensored OLS (HC3) instead of Tobit
##   (b) raw last observed eGFR instead of the model-estimated value
##   (c) censoring proportions for the table notes
## =============================================================================
if (RUN_S6_SENS) {
  hdr("S6  Sensitivity: uncensored OLS, raw last eGFR, censoring proportions")
  d6 <- analysis_data %>%
    left_join(pbst_outcome_final %>%
                transmute(patient_id = as.character(patient_id), last_raw_egfr,
                          last_raw_date = as.Date(last_raw_date)),
              by = "patient_id")
  rhs4 <- paste("cluster +", F_BASE)
  res6 <- bind_rows(
    tidy_ols(fit_ols(rhs4, "pred_mean_egfr_last", d6), "eGFR at last obs. — OLS (uncensored)"),
    tidy_tobit(fit_tobit(rhs4, "pred_mean_egfr_last", d6), "eGFR at last obs. — Tobit (main)"),
    tidy_ols(fit_ols(rhs4, "nadir_egfr", d6), "Nadir — OLS (uncensored)"),
    tidy_tobit(fit_tobit(rhs4, "nadir_egfr", d6), "Nadir — Tobit (main)"),
    tidy_tobit(fit_tobit(rhs4, "last_raw_egfr", d6), "Raw last eGFR — Tobit")
  ) %>% add_holm()
  show_cluster_terms(res6, "M4 cluster coefficients across model specifications")
  wcsv(res6, "S6_sensitivity_models")

  cens <- data.frame(
    outcome = c("pred_mean_egfr_last", "nadir_egfr", "last_raw_egfr"),
    n = c(sum(!is.na(d6$pred_mean_egfr_last)), sum(!is.na(d6$nadir_egfr)), sum(!is.na(d6$last_raw_egfr))),
    pct_at_or_above_90 = round(100 * c(mean(d6$pred_mean_egfr_last >= TOBIT_UPPER, na.rm = TRUE),
                                       mean(d6$nadir_egfr >= TOBIT_UPPER, na.rm = TRUE),
                                       mean(d6$last_raw_egfr >= TOBIT_UPPER, na.rm = TRUE)), 1))
  cat("\nCensoring at 90 (for the Tobit table notes):\n"); print(cens, row.names = FALSE)
  wcsv(cens, "S6_censoring")
}

## =============================================================================
## S7 — Linear mixed-effects model of the raw eGFR measurements
##   eGFR_ij = b0 + b1*t + cluster + cluster:t + age + age:t + sex + sex:t
##             + u0i + u1i*t + e_ij
##   t = years since the first measurement of the qualifying series (the same
##   series the PBST slope is estimated from). The cluster:t terms are the
##   cluster differences in annual eGFR change (comparable to the PBST slope).
##   Note: values > 90 are reported by the laboratory as ">90" and enter as 90.
## =============================================================================
if (RUN_S7_LMM) {
  hdr("S7  Linear mixed-effects model of raw eGFR (random intercept + slope)")
  d7 <- egfr_data_final %>%
    mutate(patient_id = as.character(patient_id), date = as.Date(date)) %>%
    inner_join(analysis_data %>% dplyr::select(patient_id, cluster, age_baseline, sex), by = "patient_id") %>%
    group_by(patient_id) %>%
    mutate(t = as.numeric(date - min(date)) / 365.25) %>% ungroup() %>%
    mutate(age10 = (age_baseline - 60) / 10)
  msg(sprintf("LMM data: %d measurements from %d patients", nrow(d7), n_distinct(d7$patient_id)))
  m7 <- lmer(egfr ~ t * (cluster + age10 + sex) + (1 + t | patient_id), data = d7, REML = FALSE,
             control = lmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
  fe <- summary(m7)$coefficients
  res7 <- data.frame(model = "LMM", term = rownames(fe), estimate = fe[, 1], se = fe[, 2],
                     p_value = 2 * pnorm(-abs(fe[, 1] / fe[, 2])),
                     ci_low = fe[, 1] - 1.96 * fe[, 2], ci_high = fe[, 1] + 1.96 * fe[, 2],
                     n = nobs(m7), row.names = NULL)
  ## Holm separately for level (cluster) and slope (t:cluster) terms
  res7 <- res7 %>% mutate(
    block = case_when(grepl("^t:cluster", term) ~ "slope", grepl("^cluster", term) ~ "level", TRUE ~ NA_character_)) %>%
    group_by(block) %>%
    mutate(p_holm = ifelse(is.na(block), NA_real_, p.adjust(p_value, method = "holm"))) %>%
    ungroup()
  cat("\nCluster differences in annual eGFR change (t:cluster terms, mL/min/1.73 m2/year):\n")
  res7 %>% filter(block == "slope") %>%
    transmute(term = sub("^t:cluster", "", term), estimate = round(estimate, 3),
              ci = sprintf("[%.3f, %.3f]", ci_low, ci_high), p = signif(p_value, 3),
              p_holm = signif(p_holm, 3)) %>% print(row.names = FALSE)
  cat("\nCluster differences in eGFR level at the start of the series (cluster terms):\n")
  res7 %>% filter(block == "level") %>%
    transmute(term = sub("^cluster", "", term), estimate = round(estimate, 3),
              ci = sprintf("[%.3f, %.3f]", ci_low, ci_high), p = signif(p_value, 3),
              p_holm = signif(p_holm, 3)) %>% print(row.names = FALSE)
  vc <- as.data.frame(VarCorr(m7))
  cat("\nRandom effects:\n"); print(vc[, c("grp", "var1", "var2", "sdcor")], row.names = FALSE)

  ## Agreement between the patient-level LMM slope (BLUP) and the PBST slope
  re <- ranef(m7)$patient_id
  blup <- data.frame(patient_id = rownames(re), u1 = re[, "t"])
  agree7 <- analysis_data %>% dplyr::select(patient_id, expected_slope) %>% inner_join(blup, by = "patient_id")
  cat(sprintf("\nSpearman correlation, PBST slope vs LMM patient-specific slope deviation: %.3f\n",
              cor(agree7$expected_slope, agree7$u1, method = "spearman")))
  wcsv(res7, "S7_lmm_fixed_effects")
}

## =============================================================================
## S8 — Confirmed-CKD subgroup
##   (a) M4 for the three outcomes within patients with confirmed CKD
##   (b) Post-index eGFR slope: per-patient OLS slope of eGFR measurements from
##       the index date onwards (>= 3 measurements spanning >= 1 year), modelled
##       on cluster + age + sex + eGFR at index. These outcomes are measured
##       strictly AFTER the 5-year comorbidity window (no temporal overlap).
## =============================================================================
if (RUN_S8_CKD) {
  hdr("S8  Confirmed-CKD subgroup")
  d8 <- analysis_data %>% filter(ckd_group == "CKD") %>% droplevels()
  cat(sprintf("Confirmed-CKD patients in the analysis set: %d\n", nrow(d8)))
  print(table(d8$cluster))
  ## (a) M4 within the subgroup
  res8a <- bind_rows(lapply(names(OUTCOMES), function(on) {
    o <- OUTCOMES[[on]]
    tidy_outcome(o, fit_outcome(o, paste("cluster +", F_BASE), d8), paste0(o$label, " (M4, CKD only)"))
  })) %>% add_holm()
  show_cluster_terms(res8a, "M4 within the confirmed-CKD subgroup")
  wcsv(res8a, "S8a_ckd_subgroup_M4")

  ## (b) post-index slope
  post <- egfr_data_final %>%
    mutate(patient_id = as.character(patient_id), date = as.Date(date)) %>%
    inner_join(d8 %>% transmute(patient_id, index_date = as.Date(index_date)), by = "patient_id") %>%
    filter(date >= index_date) %>%
    group_by(patient_id) %>%
    summarise(n_post = n(),
              span_post = as.numeric(max(date) - min(date)) / 365.25,
              egfr_index = egfr[which.min(date)],
              slope_post = {
                tt <- as.numeric(date - min(date)) / 365.25
                if (n() >= 3 && span_post >= 1) cov(tt, egfr) / var(tt) else NA_real_
              },
              .groups = "drop")
  d8b <- d8 %>% inner_join(post, by = "patient_id") %>% filter(!is.na(slope_post))
  cat(sprintf("\nPatients with an estimable post-index slope: %d (median %.1f years, median %d measurements)\n",
              nrow(d8b), median(d8b$span_post), as.integer(median(d8b$n_post))))
  print(table(d8b$cluster))
  print(summary(d8b$slope_post))
  m8b <- lm(slope_post ~ cluster + age_baseline + sex + egfr_index, data = d8b)
  res8b <- tidy_ols(m8b, "Post-index slope (CKD only)") %>% add_holm()
  show_cluster_terms(res8b, "Post-index eGFR slope, confirmed CKD (OLS, HC3)")
  ## Pooled contrast for power: any comorbidity cluster vs no discernible trajectory
  m8c <- lm(slope_post ~ I(cluster != REF_LABEL) + age_baseline + sex + egfr_index, data = d8b)
  print(coeftest(m8c, vcov = vcovHC(m8c, type = "HC3"))[2, , drop = FALSE])
  wcsv(bind_rows(res8b, tidy_ols(m8c, "Post-index slope, any cluster vs reference")), "S8b_post_index_slope")
}

## =============================================================================
## S9 — Descriptives by cluster (information density, mortality, medication,
##      data-quality flags)
## =============================================================================
if (RUN_S9_DESCR) {
  hdr("S9  Descriptive characteristics by cluster")
  meas <- egfr_data_final %>%
    mutate(patient_id = as.character(patient_id), date = as.Date(date)) %>%
    inner_join(analysis_data %>% transmute(patient_id, index_date = as.Date(index_date)), by = "patient_id") %>%
    group_by(patient_id) %>%
    summarise(n_egfr = n(),
              fu_years = as.numeric(max(date) - min(date)) / 365.25,
              n_egfr_pre5 = sum(date < index_date & date >= index_date - 1826),
              last_egfr_date = max(date), .groups = "drop") %>%
    mutate(egfr_per_year = n_egfr / pmax(fu_years, 0.5))
  contacts <- analysis_table_5yr %>%
    mutate(patient_id = as.character(patient_id),
           adm = as.Date(admission_datetime), index_date = as.Date(index_date)) %>%
    filter(!is.na(adm), adm < index_date, adm >= index_date - 1826) %>%
    group_by(patient_id) %>%
    summarise(n_contacts_pre5 = n_distinct(visit_event_id), .groups = "drop")
  deaths <- demog_full_cohort %>%
    transmute(patient_id = as.character(patient_id),
              death_date = suppressWarnings(as.Date(substr(as.character(death_datetime), 1, 10))),
              died_flag = toupper(as.character(death_flag)) %in% c("Y", "I", "1", "TRUE", "YES", "IGEN")) %>%
    distinct(patient_id, .keep_all = TRUE) %>%
    mutate(died = died_flag | !is.na(death_date))

  d9 <- analysis_data %>%
    left_join(meas, by = "patient_id") %>%
    left_join(contacts, by = "patient_id") %>%
    left_join(deaths, by = "patient_id") %>%
    mutate(n_contacts_pre5 = coalesce(n_contacts_pre5, 0L),
           died = coalesce(died, FALSE),
           died_within_1y_last_egfr = died & !is.na(death_date) &
             as.numeric(death_date - last_egfr_date) <= 365)

  msd <- function(x, dg = 1) sprintf(paste0("%.", dg, "f (%.", dg, "f)"), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
  miqr <- function(x, dg = 1) sprintf(paste0("%.", dg, "f [%.", dg, "f, %.", dg, "f]"),
                                      median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
  pct <- function(x) sprintf("%.1f%%", 100 * mean(x, na.rm = TRUE))
  summarise_block <- function(g) {
    g %>% summarise(
      n = as.character(n()),
      age = msd(age_baseline), female = pct(sex == "Female"),
      baseline_egfr = msd(baseline_egfr),
      ckd_confirmed = pct(ckd_group == "CKD"),
      egfr_measurements = miqr(n_egfr, 0),
      egfr_per_year = miqr(egfr_per_year),
      egfr_measurements_pre5y = miqr(n_egfr_pre5, 0),
      followup_years = miqr(fu_years),
      hospital_contacts_pre5y = miqr(n_contacts_pre5, 0),
      died_any = pct(died),
      died_within_1y_of_last_egfr = pct(died_within_1y_last_egfr),
      ppi = pct(drug_ppi == 1), nsaid = pct(drug_nsaid == 1), statin = pct(drug_statin == 1),
      metformin = pct(drug_metformin == 1), ace_arb = pct(drug_ace_arb == 1),
      nadir_confirmed = pct(nadir_confirmed %in% c(TRUE, "TRUE")),
      baseline_6m_mean = pct(baseline_confirmed %in% c(TRUE, "TRUE")),
      .groups = "drop")
  }
  by_cl <- d9 %>% group_by(cluster) %>% summarise_block() %>% mutate(cluster = as.character(cluster))
  overall <- d9 %>% summarise_block() %>% mutate(cluster = "All patients", .before = 1)
  desc9 <- bind_rows(overall, by_cl)
  ## Transpose for a manuscript-style table (rows = characteristics, columns = clusters)
  desc9_t <- as.data.frame(t(desc9[, -1]), stringsAsFactors = FALSE)
  names(desc9_t) <- desc9$cluster
  desc9_t <- cbind(characteristic = rownames(desc9_t), desc9_t)
  print(desc9_t, row.names = FALSE)

  ## Global tests (Kruskal-Wallis / chi-square)
  tests9 <- data.frame(
    variable = c("egfr_per_year", "n_egfr_pre5", "n_contacts_pre5", "fu_years", "died"),
    p_value = c(kruskal.test(egfr_per_year ~ cluster, d9)$p.value,
                kruskal.test(n_egfr_pre5 ~ cluster, d9)$p.value,
                kruskal.test(n_contacts_pre5 ~ cluster, d9)$p.value,
                kruskal.test(fu_years ~ cluster, d9)$p.value,
                suppressWarnings(chisq.test(table(d9$cluster, d9$died))$p.value)))
  print(tests9, row.names = FALSE)

  ## Does measurement intensity explain the slope association? (M4 + log density)
  m9 <- lm(expected_slope ~ cluster + age_baseline + sex + baseline_egfr + log(egfr_per_year), data = d9)
  show_cluster_terms(tidy_ols(m9, "Slope M4 + log(eGFR measurements per year)") %>% add_holm(),
                     "Slope model additionally adjusted for measurement density")
  wcsv(desc9_t, "S9_descriptives_by_cluster")
  wcsv(tests9, "S9_descriptive_tests")
}

## =============================================================================
## S10 — Inverse probability of selection weighting
##   Population: all patients with a valid PBST slope (pbst_outcome_final).
##   Selected: patients in the analysis set (>= 5 years of pre-index eGFR data
##   and complete covariates). Selection model: logistic regression on age, sex,
##   baseline eGFR, CKD group and calendar year of the first eGFR. Stabilised
##   weights, truncated at the 1st/99th percentiles. M4 refitted with weights
##   (OLS: HC3; Tobit: robust sandwich SE).
## =============================================================================
if (RUN_S10_IPW) {
  hdr("S10  Inverse probability of selection weighting")
  first_meas <- egfr_data_final %>%
    mutate(patient_id = as.character(patient_id), date = as.Date(date)) %>%
    group_by(patient_id) %>% summarise(first_year = as.numeric(format(min(date), "%Y")), .groups = "drop")
  pop <- pbst_outcome_final %>%
    transmute(patient_id = as.character(patient_id), ckd_group) %>%
    distinct(patient_id, .keep_all = TRUE) %>%
    left_join(demog_full_cohort %>%
                transmute(patient_id = as.character(patient_id),
                          age = age_baseline, sex = as.character(gender),
                          bl_egfr = as.numeric(baseline_egfr)) %>%
                distinct(patient_id, .keep_all = TRUE), by = "patient_id") %>%
    left_join(first_meas, by = "patient_id") %>%
    mutate(selected = as.integer(patient_id %in% analysis_data$patient_id)) %>%
    filter(!is.na(age), sex %in% c("F", "M"), !is.na(bl_egfr), !is.na(first_year), !is.na(ckd_group))
  cat(sprintf("Selection population: %d patients, of whom %d (%.1f%%) are in the analysis set\n",
              nrow(pop), sum(pop$selected), 100 * mean(pop$selected)))
  sel_m <- glm(selected ~ age + I(age^2) + sex + bl_egfr + ckd_group + first_year + I(first_year^2),
               family = binomial, data = pop)
  pop$ps <- fitted(sel_m)
  ## c-statistic
  r <- rank(pop$ps); n1 <- sum(pop$selected); n0 <- sum(1 - pop$selected)
  auc <- (sum(r[pop$selected == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  pop$sw <- mean(pop$selected) / pop$ps
  q <- quantile(pop$sw[pop$selected == 1], c(.01, .99))
  pop$sw_t <- pmin(pmax(pop$sw, q[1]), q[2])
  cat(sprintf("Selection model c-statistic: %.3f\n", auc))
  cat("Stabilised weights among selected (after truncation):\n")
  print(summary(pop$sw_t[pop$selected == 1]))

  d10 <- analysis_data %>% inner_join(pop %>% dplyr::select(patient_id, sw_t), by = "patient_id")
  res10 <- bind_rows(lapply(names(OUTCOMES), function(on) {
    o <- OUTCOMES[[on]]
    bind_rows(
      tidy_outcome(o, fit_outcome(o, paste("cluster +", F_BASE), d10), paste0(o$label, " — unweighted")),
      tidy_outcome(o, fit_outcome(o, paste("cluster +", F_BASE), d10, weights = "sw_t"), paste0(o$label, " — IPW"))
    )
  })) %>% add_holm()
  show_cluster_terms(res10, "M4 unweighted vs inverse-probability-weighted")
  wcsv(res10, "S10_ipw_models")
  wcsv(data.frame(c_statistic = round(auc, 3), n_population = nrow(pop), n_selected = sum(pop$selected),
                  w_min = min(d10$sw_t), w_median = median(d10$sw_t), w_max = max(d10$sw_t)),
       "S10_ipw_selection_model")
}

## =============================================================================
## S11 — Key numbers for the Methods / Results text
## =============================================================================
if (RUN_S11_NUMBERS) {
  hdr("S11  Key numbers for the manuscript text")
  pb <- pbst_outcome_final %>% mutate(patient_id = as.character(patient_id))
  ad <- analysis_data %>%
    left_join(pb %>% dplyr::select(patient_id, last_raw_egfr, last_raw_date), by = "patient_id") %>%
    left_join(demog_full_cohort %>%
                transmute(patient_id = as.character(patient_id),
                          death_date = suppressWarnings(as.Date(substr(as.character(death_datetime), 1, 10)))) %>%
                distinct(patient_id, .keep_all = TRUE), by = "patient_id") %>%
    mutate(diff_last = pred_mean_egfr_last - last_raw_egfr)
  big <- ad %>% filter(abs(diff_last) > 20)
  nums <- list(
    pbst_cohort = nrow(pb),
    pbst_pred_equals_raw_pct = round(100 * mean(abs(pb$pred_mean_egfr_last - pb$last_raw_egfr) < 1e-6, na.rm = TRUE), 1),
    five_year_cohort = nrow(sequence_data_wide),
    analysis_set = nrow(analysis_data),
    nadir_missing = sum(is.na(model_data$nadir_egfr)),
    confirmed_ckd = sum(analysis_data$ckd_group == "CKD"),
    nadir_confirmed_pct = round(100 * mean(analysis_data$nadir_confirmed %in% c(TRUE, "TRUE")), 1),
    baseline_6m_mean_pct = round(100 * mean(analysis_data$baseline_confirmed %in% c(TRUE, "TRUE")), 1),
    baseline_fallback_pct = round(100 * mean(!(analysis_data$baseline_confirmed %in% c(TRUE, "TRUE"))), 1),
    terminal_diff_gt20_n = nrow(big),
    terminal_diff_gt20_pct = round(100 * nrow(big) / nrow(ad), 1),
    terminal_diff_gt20_crash_below = sum(big$diff_last > 0),   # smoothed above raw = raw value crashed
    terminal_diff_gt20_died_within_90d = sum(!is.na(big$death_date) &
                                              as.numeric(big$death_date - as.Date(big$last_raw_date)) <= 90),
    diff_last_median = round(median(ad$diff_last, na.rm = TRUE), 2),
    diff_last_iqr = paste(round(quantile(ad$diff_last, c(.25, .75), na.rm = TRUE), 2), collapse = " to ")
  )
  nums_df <- data.frame(quantity = names(nums), value = unlist(lapply(nums, as.character)))
  print(nums_df, row.names = FALSE)
  wcsv(nums_df, "S11_key_numbers")
}

msg("07_revision_analyses.R complete. Outputs in ", PATH_REV)
sink()
