## =============================================================================
## 06_pbst_illustrative_figures.R   (revised December 2026 — Figure 2)
##
## Four illustrative patients, one per PBST risk category, showing the three
## outcomes exactly as they are defined in the analysis:
##   - curve + diamond: PBST predicted mean mu(t) and the model-estimated eGFR
##     at the LAST observation, computed with the same (corrected) window grid
##     as script 01, so the diamond lies on the curve;
##   - triangle: the confirmed nadir searched ONLY in the 5-year pre-index
##     window [index - 5 y, index), with the same algorithm as script 02;
##   - shaded band: the 5-year pre-index window; dashed line: the index date.
## Patients are drawn from the analysis set (complete-case regression sample).
## Every plotted value is recomputed here and checked against the stored value.
##
## Requires (in memory or in the ckpt_after_04_key checkpoint):
##   egfr_data_final, sequence_data_wide
## Output: output/figures/Figure_2.tif (+ .png) and one PNG per panel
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

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tidyr)
})

## ---- Settings ----------------------------------------------------------------
browse_mode <- FALSE   # TRUE: save the top n_browse candidates per category to browse
n_browse    <- 6
pool_n      <- 60      # candidates closest to the category-median slope
min_pts     <- 8       # minimum eGFR measurements for a readable curve

## Pin specific patients after browsing (names = risk category). A pinned patient
## is used only if it is in the analysis set AND currently in that risk category;
## otherwise the automatic choice is used and a message is printed.
## Pinned patients must still pass every quality check below (no fallback
## diamond, smooth curve, nadir close to the visual minimum, at most 20% of
## values at the ">90" reporting ceiling).
## e.g. manual_pick <- list("Rapid progression" = "12345")
manual_pick <- list()

## ---- Inputs ----------------------------------------------------------------
needed <- c("egfr_data_final", "sequence_data_wide")
if (!all(vapply(needed, exists, logical(1)))) {
  ck <- sort(list.files(file.path(REPO_ROOT, "output"), pattern = "^ckpt_after_04_key", full.names = TRUE))
  if (length(ck) == 0) stop("egfr_data_final / sequence_data_wide not in memory and no checkpoint found.")
  list2env(readRDS(ck[length(ck)])[needed], envir = globalenv())
}

egfr_all <- egfr_data_final %>%
  mutate(patient_id = as.character(patient_id), date = as.Date(date), egfr = as.numeric(egfr))

## Analysis set: same complete-case definition as the regression models (script 05)
cand <- sequence_data_wide %>%
  mutate(patient_id = as.character(patient_id), index_date = as.Date(index_date)) %>%
  filter(!is.na(expected_slope), !is.na(pred_mean_egfr_last), !is.na(age_baseline),
         !is.na(sex), !is.na(baseline_egfr), !is.na(nadir_egfr),
         !is.na(drug_ppi), !is.na(drug_nsaid), !is.na(drug_statin),
         !is.na(drug_metformin), !is.na(drug_ace_arb))
cat(sprintf("Analysis-set patients available for selection: %d\n", nrow(cand)))

## =============================================================================
## PBST — identical to script 01 (including the corrected window grid)
## =============================================================================
PBST_L <- 3; PBST_S <- 0.5; PBST_SD <- 0.75; EPS <- 1e-8

pbst_fit <- function(d, L_years = PBST_L, S_years = PBST_S, sd_years = PBST_SD,
                     min_pts_per_window = 3, egfr_min = 0, egfr_max = 120) {
  d <- d %>% arrange(date) %>%
    filter(!is.na(date), !is.na(egfr), is.finite(egfr), egfr >= egfr_min, egfr <= egfr_max)
  if (nrow(d) < 2) return(NULL)
  t0 <- min(d$date)
  d$t_years <- as.numeric(difftime(d$date, t0, units = "days")) / 365.25
  t_min <- min(d$t_years); t_max <- max(d$t_years)
  if ((t_max - t_min) < L_years) return(NULL)

  win_starts <- seq(from = t_min, to = (t_max - L_years), by = S_years)
  if (t_max - L_years - max(win_starts) > 1e-8) win_starts <- c(win_starts, t_max - L_years)

  win_models <- map_dfr(win_starts, function(ws) {
    we <- ws + L_years; w_mid <- (ws + we) / 2
    dw <- d %>% filter(t_years >= ws - EPS, t_years <= we + EPS)
    if (nrow(dw) < min_pts_per_window) return(NULL)
    if (max(dw$t_years) - min(dw$t_years) < 0.5) return(NULL)
    dw$t_c <- dw$t_years - w_mid
    co <- coef(lm(egfr ~ t_c, data = dw))
    if (abs(unname(co["t_c"])) > 20) return(NULL)
    tibble(w_start = ws, w_end = we, w_mid = w_mid,
           alpha_mid = unname(co["(Intercept)"]), beta = unname(co["t_c"]))
  })
  if (nrow(win_models) == 0) return(NULL)

  weights_at <- function(ti) {
    w <- dnorm(ti, mean = win_models$w_mid, sd = sd_years)
    w[ti < win_models$w_start - EPS | ti > win_models$w_end + EPS] <- 0
    if (sum(w) == 0) return(NULL)
    w / sum(w)
  }
  mu_at <- function(ti) {
    w <- weights_at(ti)
    if (is.null(w)) return(NA_real_)
    sum((win_models$alpha_mid + win_models$beta * (ti - win_models$w_mid)) * w)
  }
  slope_at <- function(ti) {
    w <- weights_at(ti)
    if (is.null(w)) return(NA_real_)
    sum(win_models$beta * w)
  }

  slopes_obs <- vapply(d$t_years, slope_at, numeric(1))
  mu_obs     <- vapply(d$t_years, mu_at, numeric(1))
  last_t     <- d$t_years[nrow(d)]
  pred_last  <- mu_at(last_t)
  fallback   <- is.na(pred_last)
  if (fallback) pred_last <- d$egfr[nrow(d)]          # script 01, case 2
  if (!is.na(pred_last) && (pred_last < 0 || pred_last > 120)) pred_last <- NA_real_

  t_dense  <- seq(t_min, t_max, length.out = 300)
  mu_dense <- vapply(t_dense, mu_at, numeric(1))       # NA where no window covers t

  list(d = d, t0 = t0, mu_obs = mu_obs,
       dates_dense = t0 + t_dense * 365.25, mu_dense = mu_dense,
       pred_last = pred_last, pred_last_fallback = fallback,
       expected_slope = if (all(is.na(slopes_obs))) NA_real_ else mean(slopes_obs, na.rm = TRUE))
}

## =============================================================================
## Confirmed nadir — identical to script 02 (corrected self-exclusion), searched
## in the 5-year pre-index window [index - 5 years, index)
## =============================================================================
nadir_pre_index <- function(d, index_date, window_days = 90, confirm_delta = 15) {
  win_start <- seq(index_date, by = "-5 years", length.out = 2)[2]
  dw <- d %>% filter(date >= win_start, date < index_date)
  out <- list(value = NA_real_, date = as.Date(NA), confirmed = NA, win_start = win_start,
              n = nrow(dw), min_raw = if (nrow(dw) > 0) min(dw$egfr) else NA_real_)
  if (nrow(dw) == 0) return(out)
  dates <- dw$date; egfrs <- dw$egfr
  if (length(egfrs) < 2) {
    out$value <- min(egfrs); out$date <- dates[which.min(egfrs)]; out$confirmed <- FALSE
    return(out)
  }
  ord <- order(egfrs)
  for (i in seq_along(ord)) {
    cand_e <- egfrs[ord[i]]; cand_d <- dates[ord[i]]
    day_diff <- abs(as.numeric(difftime(dates, cand_d, units = "days")))
    in_win <- day_diff <= window_days & seq_along(egfrs) != ord[i]
    if (!any(in_win)) next
    conf_e <- egfrs[in_win]
    if (any(abs(conf_e - cand_e) <= confirm_delta)) {
      closest <- which(in_win)[which.min(abs(conf_e - cand_e))]
      out$value <- round(mean(c(cand_e, egfrs[closest])), 2)
      out$date <- cand_d; out$confirmed <- TRUE
      return(out)
    }
  }
  low <- sort(egfrs)[seq_len(min(3, length(egfrs)))]
  out$value <- round(median(low), 2); out$date <- dates[which.min(egfrs)]; out$confirmed <- FALSE
  out
}

## =============================================================================
## Candidate evaluation: recompute everything and check against stored values
## =============================================================================
evaluate_patient <- function(row) {
  d <- egfr_all %>% filter(patient_id == row$patient_id) %>% dplyr::select(date, egfr) %>% arrange(date)
  fit <- pbst_fit(d)
  if (is.null(fit)) return(NULL)
  nad <- nadir_pre_index(d, row$index_date)
  tibble(
    patient_id = row$patient_id, risk = row$risk, ckd_group = row$ckd_group,
    index_date = row$index_date, n_meas = nrow(d),
    slope_stored = row$expected_slope, slope_recomp = fit$expected_slope,
    last_stored = row$pred_mean_egfr_last, last_recomp = fit$pred_last,
    last_fallback = fit$pred_last_fallback,
    nadir_stored = row$nadir_egfr, nadir_recomp = nad$value,
    nadir_date = nad$date, nadir_confirmed = nad$confirmed,
    nadir_gap = nad$value - nad$min_raw,                       # nadir vs lowest raw value in window
    max_jump = suppressWarnings(max(abs(diff(fit$mu_dense)), na.rm = TRUE)),  # curve discontinuity
    curve_gaps = sum(is.na(fit$mu_dense)),
    ceiling_share = mean(d$egfr >= 90),                        # share of values at the ">90" reporting ceiling
    matches = isTRUE(abs(row$expected_slope - fit$expected_slope) < 0.01) &&
      isTRUE(abs(row$pred_mean_egfr_last - fit$pred_last) < 0.05) &&
      isTRUE(abs(row$nadir_egfr - nad$value) < 0.05),
    fit = list(fit), nadir = list(nad)
  )
}

risk_levels <- c("Stable / no progression", "Slow progression",
                 "Moderate progression", "Rapid progression")

selected <- map_dfr(risk_levels, function(rc) {
  pool <- cand %>% filter(risk == rc)
  pin <- manual_pick[[rc]]
  if (!browse_mode && !is.null(pin)) {
    pr <- pool %>% filter(patient_id == as.character(pin))
    if (nrow(pr) == 1) {
      ev <- evaluate_patient(pr)
      if (!is.null(ev) && ev$matches && !ev$last_fallback && ev$max_jump <= 1.5 &&
          ev$curve_gaps == 0 && isTRUE(ev$nadir_gap <= 8) && ev$ceiling_share <= 0.2) { cat(sprintf("%s: using pinned patient %s\n", rc, pin)); return(ev %>% mutate(score = NA_real_, rank = 1L)) }
      cat(sprintf("%s: pinned patient %s fails a quality check; choosing automatically\n", rc, pin))
    } else {
      cat(sprintf("%s: pinned patient %s is not in the analysis set / this category; choosing automatically\n", rc, pin))
    }
  }
  near <- pool %>% mutate(dist = abs(expected_slope - median(expected_slope))) %>%
    slice_min(dist, n = pool_n, with_ties = FALSE)
  ev <- map_dfr(seq_len(nrow(near)), function(i) evaluate_patient(near[i, ]))
  if (nrow(ev) == 0) { warning("No candidate for ", rc); return(NULL) }
  ev <- ev %>%
    filter(matches, n_meas >= min_pts, !last_fallback,
           curve_gaps == 0,            # curve covers the whole series
           max_jump <= 1.5,            # no visible step in the curve
           nadir_gap <= 8,             # nadir close to the lowest observed value
           ceiling_share <= 0.2) %>%   # curve not flattened by the ">90" ceiling
    mutate(score = 5 * (!nadir_confirmed) +
             ## for progressing categories prefer a confirmed-CKD patient, so the
             ## index date (start of CKD) differs visibly from the last observation
             4 * (rc %in% c("Moderate progression", "Rapid progression") & ckd_group != "CKD") +
             0.1 * pmax(0, 20 - n_meas) +
             2 * (abs(last_recomp - nadir_recomp) < 4) +
             ## markers should be separated in time so neither hides the other
             3 * (abs(as.numeric(index_date - nadir_date)) < 365)) %>%
    arrange(score) %>% mutate(rank = row_number())
  if (nrow(ev) == 0) { warning("No candidate passed the checks for ", rc); return(NULL) }
  slice_head(ev, n = if (browse_mode) n_browse else 1L)
})

cat("\nSelected patients (stored vs recomputed values):\n")
print(selected %>% dplyr::select(risk, patient_id, ckd_group, index_date, n_meas,
                          slope_stored, slope_recomp, last_stored, last_recomp,
                          nadir_stored, nadir_recomp, nadir_confirmed, nadir_gap, max_jump, ceiling_share, matches) %>%
        mutate(across(where(is.numeric), ~ round(.x, 2))) %>% as.data.frame(),
      row.names = FALSE)

## =============================================================================
## Plotting
## =============================================================================
risk_meta <- data.frame(
  risk      = risk_levels,
  col_raw   = c("#2166AC", "#4DAC26", "#E08214", "#D6604D"),
  col_curve = c("#053061", "#1A6B00", "#8C4400", "#67001F"),
  stringsAsFactors = FALSE)

draw_panel <- function(s, show_legend = TRUE, panel_letter = NULL) {
  fit <- s$fit[[1]]; nad <- s$nadir[[1]]
  meta <- risk_meta[risk_meta$risk == s$risk, ]
  d <- fit$d
  last_date <- max(d$date)
  x_rng <- range(c(fit$dates_dense, nad$win_start, s$index_date), na.rm = TRUE)
  x_rng[2] <- x_rng[2] + 0.06 * diff(x_rng)          # room for the value labels

  par(mar = c(4.5, 4.8, 4.6, 1.2))
  plot(NA, xlim = x_rng, ylim = c(0, 150), xaxt = "n", yaxt = "n", xlab = "",
       ylab = expression(paste("eGFR (mL/min/1.73 m"^2, ")")))
  axis(2, at = seq(0, 120, by = 20))

  ## 5-year pre-index window (where the nadir is searched) and index date
  rect(max(nad$win_start, x_rng[1]), 0, s$index_date, 120, col = "grey92", border = NA)
  abline(v = s$index_date, lty = 5, col = "grey25", lwd = 1.6)
  text(s$index_date, 2, "Index date", adj = c(1.08, 0), cex = 0.85, col = "grey25")
  box()

  abline(h = 60, lty = 2, col = "grey50", lwd = 1.1)
  abline(h = 90, lty = 3, col = "grey50", lwd = 1.1)

  points(d$date, d$egfr, pch = 16, cex = 0.95, col = meta$col_raw)
  lines(fit$dates_dense, fit$mu_dense, col = meta$col_curve, lwd = 3.2)
  points(d$date, fit$mu_obs, pch = 1, cex = 0.9, col = meta$col_curve, lwd = 1.5)

  ## Model-estimated eGFR at the last observation (lies on the curve)
  points(last_date, fit$pred_last, pch = 18, cex = 3.8, col = "white")
  points(last_date, fit$pred_last, pch = 18, cex = 3.0, col = meta$col_curve)
  ## Confirmed nadir in the pre-index window
  if (!is.na(nad$value)) {
    points(nad$date, nad$value, pch = 25, cex = 3.0, col = "white", bg = "white")
    points(nad$date, nad$value, pch = 25, cex = 2.4, col = meta$col_curve, bg = meta$col_curve)
    text(nad$date, nad$value, sprintf("%.1f", nad$value), pos = 1, offset = 1.3,
         cex = 1.05, font = 2, col = meta$col_curve)
  }
  text(last_date, fit$pred_last, sprintf("%.1f", fit$pred_last), pos = 3, offset = 1.2,
       cex = 1.05, font = 2, col = meta$col_curve)

  ttl <- if (is.null(panel_letter)) s$risk else paste0(panel_letter, "  ", s$risk)
  title(main = ttl, cex.main = 1.2, font.main = 2, line = 2.0)
  mtext(bquote(bold("Slope: " * .(sprintf("%.2f", s$slope_stored)) * " mL/min/1.73 m"^2 * "/year")),
        side = 3, line = 0.5, cex = 1.0)

  ax <- pretty(x_rng, n = 5)
  axis.Date(1, at = ax, format = "%Y")
  mtext("Year", side = 1, line = 3.0)

  if (show_legend) {
    legend("topleft",
           legend = c("Observed eGFR", expression(paste("PBST predicted mean ", mu, "(t)")),
                      "Model-estimated eGFR at last observation",
                      "Confirmed nadir (pre-index window)",
                      "5-year pre-index window", "Index date", "eGFR 60 / 90"),
           pch = c(16, NA, 18, 25, 15, NA, NA), lty = c(NA, 1, NA, NA, NA, 5, 2),
           lwd = c(NA, 3, NA, NA, NA, 1.6, 1.1),
           col = c(meta$col_raw, meta$col_curve, meta$col_curve, meta$col_curve, "grey85", "grey25", "grey50"),
           pt.bg = c(NA, NA, NA, meta$col_curve, NA, NA, NA),
           pt.cex = c(1.2, NA, 1.8, 1.3, 2.2, NA, NA),
           cex = 0.78, bg = "white", box.col = "grey70", inset = 0.01, ncol = 2)
  }
}

if (browse_mode) {
  for (i in seq_len(nrow(selected))) {
    s <- selected[i, ]
    f <- file.path(PATH_FIGURES, sprintf("browse_%s_rank%02d_id%s.png",
                                         gsub("[^A-Za-z]+", "_", s$risk), s$rank, s$patient_id))
    png(f, width = 6.5, height = 7, units = "in", res = 150)
    draw_panel(s)
    mtext(sprintf("id %s | %s | n=%d | score %.1f", s$patient_id, s$ckd_group, s$n_meas, s$score),
          side = 3, line = 0.1, cex = 0.7, col = "grey30")
    dev.off()
  }
  cat("Browse plots written to", PATH_FIGURES, "\n")
} else {
  selected <- selected[match(risk_levels, selected$risk), ]
  letters4 <- c("(a)", "(b)", "(c)", "(d)")
  ## Individual panels
  for (i in seq_len(nrow(selected))) {
    f <- file.path(PATH_FIGURES, paste0("Figure_2", letters[i], "_", gsub("[^A-Za-z]+", "_", selected$risk[i]), ".png"))
    png(f, width = 6.5, height = 7, units = "in", res = 300)
    par(cex = 1.05)
    draw_panel(selected[i, ], show_legend = TRUE, panel_letter = letters4[i])
    dev.off()
  }
  ## Combined 2 x 2 figure (legend once, in panel a)
  draw_all <- function() {
    par(mfrow = c(2, 2), cex = 0.95)
    for (i in seq_len(nrow(selected)))
      draw_panel(selected[i, ], show_legend = (i == 1), panel_letter = letters4[i])
  }
  tiff(file.path(PATH_FIGURES, "Figure_2.tif"), width = 13, height = 13, units = "in",
       res = 300, compression = "lzw")
  draw_all(); dev.off()
  png(file.path(PATH_FIGURES, "Figure_2.png"), width = 13, height = 13, units = "in", res = 200)
  draw_all(); dev.off()
  cat("Saved Figure_2.tif / Figure_2.png and individual panels to", PATH_FIGURES, "\n")

  ## Values for the figure legend / text
  print(selected %>% transmute(panel = letters4, risk, patient_id, ckd_group, index_date,
                               slope = round(slope_stored, 2),
                               egfr_last = round(last_recomp, 1),
                               nadir = round(nadir_recomp, 1), nadir_date) %>% as.data.frame(),
        row.names = FALSE)
}
