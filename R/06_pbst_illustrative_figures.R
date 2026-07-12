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
library(purrr)
library(tidyr)

## ============================================================
## PBST visualisation — 4 patients, one per risk category
## Style: Poh et al. (2017) Figure 6
##   Top panel:    raw eGFR + smooth predicted mean curve mu(t)
##   Bottom panel: expected annual rate of change over time
## ============================================================

pbst_patient_full <- function(d,
                              L_years = 3,
                              S_years = 0.5,
                              sd_years = 0.75,
                              min_pts_per_window = 3,
                              egfr_min = 0,
                              egfr_max = 120) {
  
  d <- d %>%
    arrange(date) %>%
    mutate(date = as.Date(date), egfr = as.numeric(egfr)) %>%
    filter(!is.na(date), !is.na(egfr), is.finite(egfr),
           egfr >= egfr_min, egfr <= egfr_max)
  
  if (nrow(d) < 2) return(NULL)
  
  t0    <- min(d$date)
  d     <- d %>% mutate(t_years = as.numeric(difftime(date, t0, units = "days")) / 365.25)
  t_min <- min(d$t_years)
  t_max <- max(d$t_years)
  
  if ((t_max - t_min) < L_years) return(NULL)
  
  win_starts <- seq(from = t_min, to = (t_max - L_years), by = S_years)
  
  win_models <- map_dfr(win_starts, function(ws) {
    we    <- ws + L_years
    w_mid <- (ws + we) / 2
    dw    <- d %>% filter(t_years >= ws, t_years <= we)
    
    if (nrow(dw) < min_pts_per_window) return(NULL)
    if (as.numeric(max(dw$t_years) - min(dw$t_years)) < 0.5) return(NULL)
    
    dw  <- dw %>% mutate(t_c = t_years - w_mid)
    fit <- lm(egfr ~ t_c, data = dw)
    co  <- coef(fit)
    
    if (abs(unname(co["t_c"])) > 20) return(NULL)
    
    tibble(
      w_start   = ws,
      w_end     = we,
      w_mid     = w_mid,
      alpha_mid = unname(co["(Intercept)"]),
      beta      = unname(co["t_c"])
    )
  })
  
  if (nrow(win_models) == 0) return(NULL)
  
  t_obs <- d$t_years
  
  wmat <- sapply(t_obs, function(ti) {
    w <- dnorm(ti, mean = win_models$w_mid, sd = sd_years)
    w[ti < win_models$w_start | ti > win_models$w_end] <- 0
    if (sum(w) == 0) return(rep(NA_real_, nrow(win_models)))
    w / sum(w)
  })
  wmat <- matrix(wmat, nrow = nrow(win_models))
  
  valid_cols <- apply(wmat, 2, function(w) all(!is.na(w)))
  if (!any(valid_cols)) return(NULL)
  
  slopes_t <- as.numeric(t(win_models$beta) %*% wmat[, valid_cols, drop = FALSE])
  
  mu_t <- numeric(length(t_obs))
  for (j in seq_along(t_obs)) {
    wj <- wmat[, j]
    if (all(is.na(wj))) {
      mu_t[j] <- NA_real_
    } else {
      dt_j    <- t_obs[j] - win_models$w_mid
      mu_w_j  <- win_models$alpha_mid + win_models$beta * dt_j
      mu_t[j] <- sum(mu_w_j * wj, na.rm = FALSE)
    }
  }
  
  last_obs_t <- max(d$t_years)
  t_dense    <- seq(t_min, last_obs_t, length.out = 200)
  mu_dense <- numeric(length(t_dense))
  sl_dense <- numeric(length(t_dense))
  
  for (j in seq_along(t_dense)) {
    ti <- t_dense[j]
    w  <- dnorm(ti, mean = win_models$w_mid, sd = sd_years)
    w[ti < win_models$w_start | ti > win_models$w_end] <- 0
    
    if (sum(w) == 0) {
      dist_ti   <- abs(win_models$w_mid - ti)
      ni        <- which.min(dist_ti)
      if (dist_ti[ni] <= L_years / 2) {
        dt_ni       <- ti - win_models$w_mid[ni]
        mu_dense[j] <- win_models$alpha_mid[ni] + win_models$beta[ni] * dt_ni
        sl_dense[j] <- win_models$beta[ni]
      } else {
        mu_dense[j] <- NA_real_
        sl_dense[j] <- NA_real_
      }
    } else {
      wn          <- w / sum(w)
      dt_j        <- ti - win_models$w_mid
      mu_dense[j] <- sum((win_models$alpha_mid + win_models$beta * dt_j) * wn)
      sl_dense[j] <- sum(win_models$beta * wn)
    }
  }
  
  ## pred_mean_egfr_last: weighted prediction at last observed time point
  w_last <- wmat[, ncol(wmat)]
  if (!all(is.na(w_last))) {
    dt_last          <- t_obs[length(t_obs)] - win_models$w_mid
    mu_last          <- win_models$alpha_mid + win_models$beta * dt_last
    pred_mean_last   <- sum(mu_last * w_last, na.rm = FALSE)
  } else {
    pred_mean_last   <- d$egfr[length(d$egfr)]   # fallback: raw last value
  }
  
  ## Clamp to plausible range
  if (!is.na(pred_mean_last) && (pred_mean_last < 0 | pred_mean_last > 120))
    pred_mean_last <- NA_real_
  
  list(
    d              = d,
    t0             = t0,
    mu_t           = mu_t,
    slopes_t       = slopes_t,
    t_valid        = t_obs[valid_cols],
    t_dense        = t_dense,
    mu_dense       = mu_dense,
    sl_dense       = sl_dense,
    pred_mean_last = pred_mean_last,
    expected_slope = if (all(is.na(slopes_t))) NA_real_
    else mean(slopes_t, na.rm = TRUE)
  )
}


## ============================================================
## Confirmed nadir eGFR — two-stage confirmation algorithm
## (matches Supplementary Methods S3)
##  Stage 1: for each candidate in ascending eGFR order, require a
##           confirming measurement within +/-90 days whose eGFR is
##           within 15 mL/min/1.73m2; confirmed nadir = mean(candidate,
##           closest confirming measurement). Accept first confirmed.
##  Stage 2 (fallback): median of the three lowest observed values.
## Returns value AND the date of the candidate (lowest) measurement,
## so the nadir can be placed at a real time point on the plot.
## ============================================================
confirmed_nadir <- function(d,
                            conf_days      = 90,
                            conf_egfr_diff = 15) {
  d <- d %>%
    arrange(date) %>%
    mutate(date = as.Date(date), egfr = as.numeric(egfr)) %>%
    filter(!is.na(date), !is.na(egfr), is.finite(egfr))
  
  if (nrow(d) == 0) return(list(value = NA_real_, date = as.Date(NA)))
  if (nrow(d) == 1) return(list(value = d$egfr[1], date = d$date[1]))
  
  ## Candidates in ascending eGFR order
  cand_order <- order(d$egfr)
  
  min_raw <- min(d$egfr)
  
  for (ci in cand_order) {
    cand_egfr <- d$egfr[ci]
    cand_date <- d$date[ci]
    
    ## Confirming measurements: within +/-90 days, within 15 eGFR, excluding self
    others <- d[-ci, , drop = FALSE]
    day_diff  <- abs(as.numeric(difftime(others$date, cand_date, units = "days")))
    egfr_diff <- abs(others$egfr - cand_egfr)
    ok <- which(day_diff <= conf_days & egfr_diff <= conf_egfr_diff)
    
    if (length(ok) > 0) {
      ## closest confirming measurement in time
      closest <- ok[which.min(day_diff[ok])]
      nadir_value <- mean(c(cand_egfr, others$egfr[closest]))
      return(list(value = nadir_value, date = cand_date,
                  stage = 1L, min_raw = min_raw, n = nrow(d)))
    }
  }
  
  ## Stage 2 fallback: median of three lowest observed values.
  ## Date = date of the single lowest observation (for plotting).
  lowest3 <- d %>% slice_min(egfr, n = 3, with_ties = FALSE)
  list(value = median(lowest3$egfr),
       date  = d$date[which.min(d$egfr)],
       stage = 2L, min_raw = min_raw, n = nrow(d))
}

## -----------------------------------------------------------
## Patient selection — one per risk category
## -----------------------------------------------------------
risk_levels <- c(
  "Stable / no progression",
  "Slow progression",
  "Moderate progression",
  "Rapid progression"
)

pbst_outcome_final <- pbst_outcome_final %>%
  mutate(patient_id = as.character(patient_id))

egfr_data_final <- egfr_data_final %>%
  mutate(patient_id = as.character(patient_id))

## ============================================================
## Select ONE clean representative patient per risk category.
##
## Strategy: for each category, take a POOL of candidates near the
## category-median slope (the N patients closest to the median), compute
## each candidate's confirmed nadir + diagnostics, then score them so the
## chosen patient displays the three outcomes cleanly:
##   - nadir sits near the patient's visual minimum (small nadir_gap)
##   - nadir is stage-1 confirmed (not a fallback)
##   - enough measurements for a smooth curve
##   - diamond (pred_last) and triangle (nadir) are separable
## The best-scoring candidate per category is chosen.
##
## Tunables:
##   pool_n   = how many near-median candidates to consider per category
##   min_pts  = minimum number of eGFR measurements for a clean curve
## ============================================================
pool_n  <- 15
min_pts <- 8

## ---- BROWSE MODE -------------------------------------------------------
## Set browse_mode <- TRUE to generate the top `n_browse` candidate plots per
## category (each saved to its own file, named by rank + patient_id) so you can
## eyeball several and pick the cleanest by hand. Set browse_mode <- FALSE for
## the final manuscript output: one plot per category (the single best-scoring
## candidate, or a patient you pin manually via `manual_pick` below).
browse_mode <- FALSE     # TRUE = explore many; FALSE = final one-per-category
n_browse    <- 6         # how many top candidates to plot per category in browse mode

## To lock in specific patients after browsing, fill this named list with
## patient_ids (names = risk category). Any category listed here overrides the
## automatic pick in FINAL mode. Leave a category out to keep the auto-pick.
##   e.g. manual_pick <- list("Rapid progression" = "12345",
##                            "Slow progression"  = "67890")
manual_pick <- list(
  "Rapid progression"       = "95344",
  "Slow progression"        = "148581",
  "Moderate progression"    = "33426",
  "Stable / no progression" = "183160"   # note: spaces around the slash, to match risk_levels
)

## In FINAL mode the four panels sit side by side in the manuscript and share an
## identical legend, so it only needs to appear ONCE. Set this to the category
## that should carry the legend; the other three panels omit it. Set to NA to
## draw the legend on every panel. (In browse mode the legend is always drawn.)
legend_on_category <- NA   # NA = draw the legend on every panel
## -----------------------------------------------------------------------

## Helper: score one candidate (lower score = cleaner). Returns NA if unusable.
score_candidate <- function(pid, pred_last) {
  d <- egfr_data_final %>%
    filter(patient_id == pid) %>%
    select(date, egfr) %>%
    arrange(date)
  nad <- confirmed_nadir(d)
  if (is.na(nad$value)) return(NULL)
  
  nadir_gap <- nad$value - nad$min_raw        # >=0; small = nadir near visual min
  sep       <- abs(pred_last - nad$value)     # separation of diamond vs triangle
  
  ## Disqualify clearly unusable candidates
  if (nad$n < min_pts)        return(NULL)    # too few points -> jagged curve
  if (nadir_gap > 8)          return(NULL)    # nadir far above visual min -> looks wrong
  ## Predicted last eGFR must be physiologically plausible. Rapidly declining
  ## patients can have an extrapolated index-date estimate that overshoots
  ## below 0 (or above 120); such patients would show an implausible diamond,
  ## so they are excluded from selection for this illustrative figure.
  if (is.na(pred_last) ||
      pred_last < 0 || pred_last > 120) return(NULL)
  
  ## Composite score (lower is better):
  ##   heavily penalise nadir_gap (the readers' confusion source),
  ##   penalise stage-2 fallback, reward reasonable diamond/triangle separation,
  ##   mildly reward more measurements.
  score <- 3.0 * nadir_gap +
    5.0 * (nad$stage == 2L) +
    1.5 * pmax(0, 5 - sep) +          # penalty only if separation < 5
    0.1 * pmax(0, 20 - nad$n)         # mild penalty if few-ish points
  
  tibble(patient_id = pid,
         nadir_egfr = nad$value,
         nadir_date = nad$date,
         nadir_gap  = nadir_gap,
         stage      = nad$stage,
         n_meas     = nad$n,
         sep        = sep,
         score      = score)
}

selected_patients <- purrr::map_dfr(risk_levels, function(rc) {
  
  ## ---- MANUAL PICK SHORT-CIRCUIT (final mode only) --------------------
  ## If a specific patient_id was named for this category, use it directly and
  ## unconditionally — computing its nadir on the spot — WITHOUT requiring it to
  ## be in the near-median pool or to pass the automatic scoring filters. This
  ## guarantees you get exactly the patient you chose while browsing.
  if (!browse_mode && !is.null(manual_pick[[rc]])) {
    mp_id <- as.character(manual_pick[[rc]])
    mp_row <- pbst_outcome_final %>%
      filter(risk == rc, patient_id == mp_id) %>%
      slice_head(n = 1)
    if (nrow(mp_row) == 0) {
      ## try without the risk filter, in case category assignment differs
      mp_row <- pbst_outcome_final %>% filter(patient_id == mp_id) %>% slice_head(n = 1)
    }
    if (nrow(mp_row) == 0) {
      warning(sprintf("manual_pick id %s for '%s' not found in pbst_outcome_final; skipping.",
                      mp_id, rc))
      return(NULL)
    }
    d_mp <- egfr_data_final %>% filter(patient_id == mp_id) %>%
      select(date, egfr) %>% arrange(date)
    nad_mp <- confirmed_nadir(d_mp)
    return(tibble(
      patient_id          = mp_id,
      risk                = rc,
      expected_slope      = mp_row$expected_slope[1],
      pred_mean_egfr_last = mp_row$pred_mean_egfr_last[1],
      nadir_egfr          = nad_mp$value,
      nadir_date          = nad_mp$date,
      nadir_gap           = if (is.na(nad_mp$value)) NA_real_ else nad_mp$value - nad_mp$min_raw,
      stage               = if (is.null(nad_mp$stage)) NA_integer_ else nad_mp$stage,
      n_meas              = if (is.null(nad_mp$n)) NA_integer_ else nad_mp$n,
      score               = NA_real_,
      rank                = 1L
    ))
  }
  ## --------------------------------------------------------------------
  
  pool <- pbst_outcome_final %>%
    filter(risk == rc, !is.na(expected_slope)) %>%
    mutate(cat_median = median(expected_slope, na.rm = TRUE),
           dist_med   = abs(expected_slope - cat_median)) %>%
    slice_min(dist_med, n = pool_n, with_ties = FALSE) %>%
    select(patient_id, risk, expected_slope, pred_mean_egfr_last)
  
  scored <- purrr::map_dfr(seq_len(nrow(pool)), function(i) {
    sc <- score_candidate(pool$patient_id[i], pool$pred_mean_egfr_last[i])
    if (is.null(sc)) return(NULL)
    sc %>% mutate(risk = pool$risk[i],
                  expected_slope = pool$expected_slope[i],
                  pred_mean_egfr_last = pool$pred_mean_egfr_last[i])
  })
  
  if (nrow(scored) == 0) {
    ## Fallback: if no candidate passes filters, take the near-median patient
    ## with the smallest nadir_gap regardless of thresholds.
    warning(sprintf("No clean candidate for '%s'; relaxing filters.", rc))
    relaxed <- purrr::map_dfr(seq_len(nrow(pool)), function(i) {
      d <- egfr_data_final %>% filter(patient_id == pool$patient_id[i]) %>%
        select(date, egfr) %>% arrange(date)
      nad <- confirmed_nadir(d)
      if (is.na(nad$value)) return(NULL)
      tibble(patient_id = pool$patient_id[i], risk = pool$risk[i],
             expected_slope = pool$expected_slope[i],
             pred_mean_egfr_last = pool$pred_mean_egfr_last[i],
             nadir_egfr = nad$value, nadir_date = nad$date,
             nadir_gap = nad$value - nad$min_raw)
    })
    return(relaxed %>% slice_min(nadir_gap, n = 1) %>%
             mutate(stage = NA_integer_, n_meas = NA_integer_,
                    score = NA_real_, rank = 1L))
  }
  
  ## Rank candidates by score (1 = cleanest). Keep the top `keep_n` for browsing,
  ## or just the best one for final output.
  keep_n <- if (browse_mode) n_browse else 1L
  
  ranked <- scored %>%
    arrange(score) %>%
    mutate(rank = row_number()) %>%
    slice_head(n = keep_n)
  
  ranked %>%
    select(patient_id, risk, expected_slope, pred_mean_egfr_last,
           nadir_egfr, nadir_date, nadir_gap, stage, n_meas, score, rank)
})

cat("Selected clean representative patients:\n")
print(selected_patients %>%
        select(risk, patient_id, expected_slope, pred_mean_egfr_last,
               nadir_egfr, nadir_gap, stage, n_meas))

## -----------------------------------------------------------
## Re-run full PBST for selected patients
## -----------------------------------------------------------
results <- selected_patients %>%
  mutate(
    pbst_full = map(patient_id, function(pid) {
      d <- egfr_data_final %>%
        filter(patient_id == pid) %>%
        select(date, egfr) %>%
        arrange(date)
      pbst_patient_full(d)
    })
  )

## -----------------------------------------------------------
## Risk category colours
## -----------------------------------------------------------
risk_meta <- data.frame(
  risk      = risk_levels,
  label     = c("Stable / no progression",
                "Slow progression",
                "Moderate progression",
                "Rapid progression"),
  col_raw   = c("#2166AC", "#4DAC26", "#E08214", "#D6604D"),
  col_curve = c("#053061", "#1A6B00", "#8C4400", "#67001F"),
  stringsAsFactors = FALSE
)

## -----------------------------------------------------------
## Plot: one PNG per patient
## -----------------------------------------------------------
for (i in seq_len(nrow(results))) {
  
  pid  <- results$patient_id[i]
  rcat <- results$risk[i]
  res  <- results$pbst_full[[i]]
  meta <- risk_meta[risk_meta$risk == rcat, ]
  rnk  <- if ("rank" %in% names(results)) results$rank[i] else 1L
  
  if (is.null(res)) next
  
  safe_rcat <- gsub("_+", "_", gsub("[^A-Za-z0-9]", "_", rcat))
  ## Filename: in browse mode include rank + patient_id so every candidate gets
  ## its own file (nothing overwrites); in final mode keep the clean per-category
  ## name ready for the manuscript.
  file_name <- if (browse_mode) {
    file.path(PATH_FIGURES, sprintf("browse_%s_rank%02d_id%s.png", safe_rcat, rnk, pid))
  } else {
    file.path(PATH_FIGURES, paste0("pbst_", safe_rcat, ".png"))
  }
  
  ## Sized for small side-by-side display in the manuscript. A slightly smaller
  ## canvas with larger relative fonts/markers (par cex.* below) keeps every
  ## element legible once the four panels are shrunk to quarter-width.
  ## Single-panel figure: the eGFR trajectory only. The former lower "annual
  ## change" panel was removed because the chronic slope it displayed is already
  ## given in the title and as the reference line, and its temporal-derivative
  ## detail is not needed for an illustrative figure of the three outcome values.
  ## Removing it lets the trajectory panel fill the height and frees the space
  ## the legend previously fought with.
  png(file_name, width = 6.5, height = 8.0, units = "in", res = 300)
  ## Global sizing: bump base text, axis numbers and axis labels so they survive
  ## downscaling; heavier axis lines for definition at small size.
  par(cex = 1.15, cex.axis = 1.15, cex.lab = 1.25, lwd = 1.2)
  
  d              <- res$d
  t0             <- res$t0
  mu_dense       <- res$mu_dense
  t_dense        <- res$t_dense
  exp_slope      <- round(res$expected_slope, 2)
  ## Pull this candidate's stored outcome values from the current results row
  ## (robust even if a patient appears in more than one category's pool).
  pred_last      <- round(results$pred_mean_egfr_last[i], 1)
  ## Safety net: never plot an implausible predicted last eGFR. If the stored
  ## value overshot outside 0-120 (possible for steep decliners), set it to NA
  ## so the diamond is simply not drawn rather than shown at a nonsensical value.
  if (length(pred_last) == 1 && !is.na(pred_last) &&
      (pred_last < 0 || pred_last > 120)) pred_last <- NA_real_
  nadir_val      <- round(results$nadir_egfr[i], 1)
  nadir_dt       <- results$nadir_date[i]
  dates_dense    <- t0 + t_dense * 365.25
  dates_obs      <- d$date
  
  ## ── SINGLE PANEL: raw eGFR + smooth curve ────────────────
  ## Bottom margin now holds the x-axis (year) since the lower panel is gone.
  par(mar = c(4.5, 4.8, 4.2, 1.5))
  
  ## Raw points kept modest — they are context; the three outcome markers
  ## (curve, diamond, triangle) must visually dominate.
  plot(dates_obs, d$egfr,
       pch  = 16, cex = 1.0,
       col  = meta$col_raw,
       xlim = range(dates_dense, na.rm = TRUE),
       ylim = c(0, 140),   # region extends to 140 for legend headroom...
       xaxt = "n",
       yaxt = "n",          # ...but draw a custom y-axis that stops at 120
       xlab = "",
       ylab = expression(paste("eGFR (mL/min/1.73m"^2, ")")),
       frame.plot = TRUE)
  ## y-axis ticks 0-120 only (region goes higher, but eGFR labels stop at 120).
  axis(2, at = seq(0, 120, by = 20), cex.axis = 1.15)
  
  ## CKD stage reference lines
  abline(h = 60, lty = 2, col = "grey50", lwd = 1.2)
  abline(h = 90, lty = 3, col = "grey50", lwd = 1.2)
  
  ## Smooth predicted mean curve — thick so it reads as the primary trajectory.
  lines(dates_dense, mu_dense, col = meta$col_curve, lwd = 3.5)
  
  ## Open circles on the curve at observed time points
  points(dates_obs, res$mu_t,
         pch = 1, cex = 1.0, col = meta$col_curve, lwd = 1.8)
  
  ## ---- Outcome markers (diamond = predicted last eGFR, triangle = nadir) ----
  ## Both can fall at/near the same date and value, so we detect when they are
  ## close and offset their value-labels in OPPOSITE directions to avoid the
  ## overlap. Labels are bold numbers only (the words live in the legend).
  last_date <- if (!is.na(pred_last)) max(dates_obs, na.rm = TRUE) else NA
  
  ## Are the two markers close enough that default labels would collide?
  x_span <- diff(range(dates_dense, na.rm = TRUE))
  close_markers <- (!is.na(pred_last) && !is.na(nadir_val) && !is.na(nadir_dt) &&
                      abs(pred_last - nadir_val) < 12 &&
                      abs(as.numeric(difftime(last_date, nadir_dt, units = "days"))) <
                      0.15 * as.numeric(x_span))
  
  ## Draw BOTH markers first (so neither label is hidden behind a marker), then
  ## place the two value labels.
  if (!is.na(pred_last)) {
    points(last_date, pred_last, pch = 18, cex = 4.0, col = "white")   # halo
    points(last_date, pred_last, pch = 18, cex = 3.2, col = meta$col_curve)
  }
  if (length(nadir_val) == 1 && !is.na(nadir_val) && !is.na(nadir_dt)) {
    points(nadir_dt, nadir_val, pch = 25, cex = 3.4,
           col = "white", bg = "white")                                # halo
    points(nadir_dt, nadir_val, pch = 25, cex = 2.8,
           col = meta$col_curve, bg = meta$col_curve)
  }
  
  ## ---- Value labels -------------------------------------------------------
  ## Rapid-progression panel ONLY: place the numbers directly at each marker —
  ## nadir value just BELOW its triangle, predicted-last value just ABOVE its
  ## diamond — as plain bold numbers (per manuscript request). All other panels
  ## keep the automatic close/separated placement below.
  if (identical(rcat, "Rapid progression")) {
    if (!is.na(nadir_val) && !is.na(nadir_dt))
      text(nadir_dt, nadir_val, labels = nadir_val,
           pos = 1, offset = 1.4, cex = 1.15, font = 2, col = meta$col_curve)  # below triangle
    if (!is.na(pred_last))
      text(last_date, pred_last, labels = pred_last,
           pos = 3, offset = 1.4, cex = 1.15, font = 2, col = meta$col_curve)  # above diamond
  } else if (close_markers) {
    ## x anchored a little to the LEFT of the marker cluster so text extends
    ## inward, never off the panel.
    lab_x <- min(last_date, nadir_dt) - 0.05 * as.numeric(x_span) * 365.25
    cluster_hi <- max(pred_last, nadir_val)
    cluster_lo <- min(pred_last, nadir_val)
    if (!is.na(pred_last))
      text(lab_x, cluster_lo - 9, labels = paste0("Last: ", pred_last),
           cex = 1.05, font = 2, col = meta$col_curve, adj = 1)
    if (!is.na(nadir_val))
      text(lab_x, cluster_hi + 9, labels = paste0("Nadir: ", nadir_val),
           cex = 1.05, font = 2, col = meta$col_curve, adj = 1)
  } else {
    ## Well separated: simple offsets (diamond label left, nadir label below).
    if (!is.na(pred_last))
      text(last_date, pred_last, labels = pred_last,
           pos = 2, offset = 0.7, cex = 1.15, font = 2, col = meta$col_curve)
    if (!is.na(nadir_val) && !is.na(nadir_dt))
      text(nadir_dt, nadir_val, labels = nadir_val,
           pos = 1, offset = 1.0, cex = 1.15, font = 2, col = meta$col_curve)
  }
  
  ## Clean title — category name and slope only, enlarged for small display.
  title(
    main = paste0(meta$label,
                  "\nExpected slope: ", exp_slope,
                  " mL/min/1.73m\u00b2/yr"),
    cex.main = 1.35,
    font.main = 2
  )
  
  ## In browse mode, stamp rank / score / id / nadir_gap on the panel so you can
  ## compare candidates at a glance and note which patient_id to pin in
  ## `manual_pick`. (Not drawn in final manuscript mode.)
  if (browse_mode) {
    gap_i <- if ("nadir_gap" %in% names(results)) round(results$nadir_gap[i], 1) else NA
    scr_i <- if ("score" %in% names(results)) round(results$score[i], 1) else NA
    mtext(sprintf("browse  |  rank %d  |  id %s  |  score %s  |  nadir_gap %s  |  n=%d",
                  rnk, pid, scr_i, gap_i, results$n_meas[i]),
          side = 3, line = 0.1, cex = 0.75, col = "grey30")
  }
  
  ## Legend — shown on ONE panel in final mode (identical across all four), or
  ## on every panel in browse mode. Glyph characters removed from the label text
  ## (the pch symbols already appear beside each row, and the diamond glyph
  ## \u25C6 does not render in the default device font).
  draw_legend <- browse_mode ||
    is.na(legend_on_category) ||
    identical(rcat, legend_on_category)
  if (draw_legend) {
    legend("topright",
           legend = c("Raw eGFR",
                      expression(paste("Predicted mean ", mu, "(t)")),
                      "Predicted last eGFR",
                      "Confirmed nadir eGFR",
                      "eGFR = 60",
                      "eGFR = 90"),
           pch  = c(16, 1, 18, 25, NA, NA),
           lty  = c(NA, 1, NA, NA, 2, 3),
           lwd  = c(NA, 3.0, NA, NA, 1.8, 1.8),
           col  = c(meta$col_raw, meta$col_curve, meta$col_curve,
                    meta$col_curve, "grey50", "grey50"),
           pt.bg  = c(NA, NA, NA, meta$col_curve, NA, NA),
           pt.cex = c(1.4, 1.3, 1.8, 1.4, NA, NA),
           cex  = 0.95,
           bg   = "white",
           box.col = "grey70",
           inset = 0.01)
  }
  
  ## x-axis (year) for the single panel — larger labels for small display.
  ax_dates <- pretty(range(dates_dense, na.rm = TRUE), n = 5)
  axis.Date(1, at = ax_dates, format = "%Y", cex.axis = 1.15)
  mtext("Year", side = 1, line = 3.0, cex = 1.25)
  
  dev.off()
  cat("Saved:", file_name, "\n")
}

