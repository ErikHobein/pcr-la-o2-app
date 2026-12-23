# ===================================================================
# PCr-La-O2 Energy System Calculator (elimination-corrected)
# (revision: optional 'pre' value, optional fixed lactate half-life, lambda sensitivity table,
#  tolerant file import, true phase durations, rest-sample timing option)
#
# Upload breath-by-breath VO2/RER data and enter blood lactate values to
# compute aerobic (WOx), anaerobic alactic (WPCr), and anaerobic lactic
# (WLa) energy contributions for an intermittent-exercise protocol with
# an arbitrary number of work/rest bouts, followed by a post-exercise
# recovery (EPOC) period.
#
# PHASE NAMING CONVENTION (required in the uploaded file's Phase column):
#   Work1, Rest1, Work2, Rest2, ..., WorkN, EPOC
#   (case-insensitive; the number of Work/Rest phases is not fixed -- the
#   app infers it, and each phase's actual duration, directly from the
#   timestamps in your file.)
# ===================================================================

library(shiny)
library(shinythemes)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(plotly)
library(minpack.lm)
library(readxl)
library(zoo)
library(pracma)

# ==== Core functions (VO2 side) ====
bi_exp_function <- function(t, a, b, taua, taub, c) a * exp(-t / taua) + b * exp(-t / taub) + c
mono_exp_function <- function(t, a, taua, c) a * exp(-t / taua) + c

# Centred moving-average smoothing over k samples (default 10 samples = 10 s at 1 Hz; applied before any fitting),
# matching the established PCr-La-O2 pipeline convention.
smooth_signal <- function(df, k = 10) {
  df %>%
    arrange(t) %>%
    mutate(
      VO2 = zoo::rollmean(VO2, k = k, align = "center", fill = NA),
      RER = zoo::rollmean(RER, k = k, align = "center", fill = NA)
    ) %>%
    filter(!is.na(VO2))
}

# Returns list(fit, type, reason). type is "bi", "mono" or "none" (no valid fit).
# reason explains why the bi-exponential fit was not used (NULL if it was used).
# require_bi = TRUE: no mono-exponential fallback; the user decides about such data sets.
# c_fixed (L/s, optional): baseline VO2 fixed by the user; the asymptote is then not fitted.
fit_vo2_model <- function(df, require_bi = FALSE, c_fixed = NULL) {
  fixc <- !is.null(c_fixed) && is.finite(c_fixed)
  min_vo2 <- mean(tail(df$VO2, 30), na.rm = TRUE)
  if (fixc) df$c_fix <- c_fixed
  cget <- function(cf) if (fixc) c_fixed else unname(cf["c"])
  start <- list(a = 0.04, b = 0.01, taua = 50, taub = 450)

  r2_of <- function(pred) 1 - sum((df$VO2 - pred)^2) / sum((df$VO2 - mean(df$VO2))^2)

  bi_fit <- tryCatch(
    if (fixc) {
      nlsLM(VO2 ~ bi_exp_function(t_EPOC, a, b, taua, taub, c_fix), data = df,
            start = start, control = nls.lm.control(maxiter = 500),
            lower = c(a = 0, b = 0, taua = 10, taub = 120),
            upper = c(a = 0.08, b = 0.08, taua = 90, taub = 900))
    } else {
      nlsLM(VO2 ~ bi_exp_function(t_EPOC, a, b, taua, taub, c), data = df,
            start = c(start, list(c = min_vo2)),
            control = nls.lm.control(maxiter = 500),
            lower = c(a = 0, b = 0, taua = 10, taub = 120, c = 0.003),
            upper = c(a = 0.08, b = 0.08, taua = 90, taub = 900, c = 0.05))
    },
    error = function(e) NULL
  )

  bi_valid <- FALSE
  bi_reason <- "bi-exponential fit did not converge"
  if (!is.null(bi_fit)) {
    cf <- coef(bi_fit)
    at_bound <- function(x, lo, hi, tol = 1e-6) abs(x - lo) < tol || abs(x - hi) < tol
    pinned <- at_bound(cf["a"], 0, 0.08) || at_bound(cf["b"], 0, 0.08) ||
      at_bound(cf["taua"], 10, 90) || at_bound(cf["taub"], 120, 900)
    plausible <- cf["b"] > 0 && cf["taub"] > cf["taua"] && cf["taub"] > 100
    r2_bi <- r2_of(bi_exp_function(df$t_EPOC, cf["a"], cf["b"], cf["taua"], cf["taub"], cget(cf)))
    bi_valid <- plausible && !pinned && r2_bi > 0.5
    bi_reason <- if (pinned) "bi-exponential parameters at the fitting bounds"
    else if (!plausible) "implausible bi-exponential parameters (b <= 0 or slow tau not clearly larger than fast tau)"
    else if (r2_bi <= 0.5) "bi-exponential R-squared <= 0.5"
    else NULL
  }

  if (require_bi) {
    if (bi_valid) return(list(fit = bi_fit, type = "bi", reason = NULL))
    return(list(fit = NULL, type = "none", reason = bi_reason))
  }

  mono_fit <- tryCatch(
    if (fixc) {
      nlsLM(VO2 ~ mono_exp_function(t_EPOC, a, taua, c_fix), data = df,
            start = list(a = start$a + start$b, taua = start$taub),
            control = nls.lm.control(maxiter = 500),
            lower = c(a = 0, taua = 10), upper = c(a = 0.08, taua = 90))
    } else {
      nlsLM(VO2 ~ mono_exp_function(t_EPOC, a, taua, c), data = df,
            start = list(a = start$a + start$b, taua = start$taub, c = min_vo2),
            control = nls.lm.control(maxiter = 500),
            lower = c(a = 0, taua = 10, c = 0.003), upper = c(a = 0.08, taua = 90, c = 0.05))
    },
    error = function(e) NULL
  )

  if (bi_valid) {
    if (!is.null(mono_fit)) {
      cfm <- coef(mono_fit)
      r2_mono <- r2_of(mono_exp_function(df$t_EPOC, cfm["a"], cfm["taua"], cget(cfm)))
      cfb <- coef(bi_fit)
      r2_bi <- r2_of(bi_exp_function(df$t_EPOC, cfb["a"], cfb["b"], cfb["taua"], cfb["taub"], cget(cfb)))
      if (r2_bi > r2_mono + 0.01) return(list(fit = bi_fit, type = "bi", reason = NULL))
      bi_reason <- "bi-exponential fit not clearly better than mono-exponential (R-squared gain <= 0.01)"
    } else {
      return(list(fit = bi_fit, type = "bi", reason = NULL))
    }
  }
  if (is.null(mono_fit)) return(list(fit = NULL, type = "none", reason = "neither bi- nor mono-exponential fit converged"))
  list(fit = mono_fit, type = "mono", reason = bi_reason)
}

# ==== Core functions (Lactate side) ====
mono_exp_function_La <- function(t, a, taua, c) a * exp(-t / taua) + c

fit_lactate_model <- function(df, c_fixed) {
  start <- list(a = max(df$Lactate, na.rm = TRUE) - c_fixed, taua = 10)
  tryCatch(
    nlsLM(Lactate ~ mono_exp_function_La(t_rel, a, taua, c_fixed), data = df, start = start,
          control = nls.lm.control(maxiter = 500),
          lower = c(a = 0, taua = 1), upper = c(a = 20, taua = 60)),
    error = function(e) NULL
  )
}

# Peronnet & Massicotte (1991), Table 2: non-protein RER -> caloric
# equivalent of O2 (kJ/L, STPD). Digitized directly from the published
# table; linear interpolation between the tabulated 0.005-RQ increments
# introduces negligible error given the table's fine resolution. Values
# below the table's lower bound (0.7036, pure fat oxidation) or above its
# upper bound (0.996, ~pure carbohydrate oxidation) are clamped to the
# nearest tabulated endpoint -- RER values above ~1.0 during high-intensity
# exercise reflect bicarbonate buffering of lactic acid, not a genuine
# shift in substrate oxidation, so the plateau at the table's upper limit
# is the physiologically appropriate treatment (see accompanying discussion).
.peronnet_rq <- c(0.7036, 0.705, 0.71, 0.715, 0.72, 0.725, 0.73, 0.735, 0.74,
                  0.745, 0.75, 0.755, 0.76, 0.765, 0.77, 0.775, 0.78, 0.785, 0.79,
                  0.795, 0.8, 0.805, 0.81, 0.815, 0.82, 0.825, 0.83, 0.835, 0.84,
                  0.845, 0.85, 0.855, 0.86, 0.865, 0.87, 0.875, 0.88, 0.885, 0.89,
                  0.895, 0.9, 0.905, 0.91, 0.915, 0.92, 0.925, 0.93, 0.935, 0.94,
                  0.945, 0.95, 0.955, 0.96, 0.965, 0.97, 0.975, 0.98, 0.985, 0.99,
                  0.995, 0.996)
.peronnet_kj <- c(20.287, 20.291, 20.316, 20.341, 20.366, 20.387, 20.412, 20.437,
                  20.463, 20.488, 20.509, 20.534, 20.559, 20.584, 20.605, 20.63,
                  20.655, 20.68, 20.705, 20.726, 20.751, 20.776, 20.801, 20.826,
                  20.847, 20.872, 20.897, 20.923, 20.943, 20.969, 20.994, 21.019,
                  21.044, 21.065, 21.09, 21.115, 21.14, 21.161, 21.186, 21.211,
                  21.236, 21.261, 21.282, 21.307, 21.332, 21.357, 21.378, 21.403,
                  21.429, 21.454, 21.479, 21.5, 21.525, 21.55, 21.575, 21.596,
                  21.621, 21.646, 21.671, 21.696, 21.7)
.peronnet_lookup <- approxfun(.peronnet_rq, .peronnet_kj, rule = 2)

# Lusk (1924, 1928): non-protein RQ -> caloric equivalent of O2 (column 5 of the
# original table, kcal/L O2), converted to kJ/L (1 kcal = 4.184 kJ). Tabulated in
# 0.01-RQ steps; linear interpolation, clamped at 0.707 and 1.00.
.lusk_rq   <- c(0.707, seq(0.71, 1.00, by = 0.01))
.lusk_kcal <- c(4.686,
                4.690, 4.702, 4.714, 4.727, 4.739, 4.751, 4.764, 4.776, 4.788, 4.801,
                4.813, 4.825, 4.838, 4.850, 4.862, 4.875, 4.887, 4.899, 4.911, 4.924,
                4.936, 4.948, 4.961, 4.973, 4.985, 4.998, 5.010, 5.022, 5.035, 5.047)
stopifnot(length(.lusk_rq) == length(.lusk_kcal))
.lusk_lookup <- approxfun(.lusk_rq, .lusk_kcal * 4.184, rule = 2)

# table = "peronnet" (default) or "lusk"
rer_to_ce <- function(rer, table = c("peronnet", "lusk")) {
  table <- match.arg(table)
  if (table == "lusk") .lusk_lookup(rer) else .peronnet_lookup(rer)
}

# ==== Phase-timeline inference from the uploaded file ====
# Classifies each distinct Phase value as Work / Rest / EPOC based on a
# name prefix (case-insensitive), and derives each phase's actual
# start/end time (seconds and minutes) directly from the data -- no
# manually entered round/rest durations required.
classify_phase <- function(phase) {
  case_when(
    grepl("^epoc", phase, ignore.case = TRUE) ~ "EPOC",
    grepl("^work", phase, ignore.case = TRUE) ~ "Work",
    grepl("^rest", phase, ignore.case = TRUE) ~ "Rest",
    TRUE ~ NA_character_
  )
}

get_phase_timeline <- function(df) {
  step <- median(diff(sort(unique(df$t))), na.rm = TRUE)   # sampling interval of the time axis (s)
  df %>%
    mutate(PhaseType = classify_phase(Phase)) %>%
    filter(!is.na(PhaseType)) %>%
    group_by(Phase, PhaseType) %>%
    summarise(t_start = min(t), t_end = max(t), .groups = "drop") %>%
    arrange(t_start) %>%
    mutate(dur_s = t_end - t_start + step,                 # first to last sample + one sampling interval
           t_start_min = t_start / 60, t_end_min = t_end / 60)
}

# ===================================================================
# Plot functions (plotly, interactive)
# ===================================================================
col_work <- "#FFB74D"; col_rest <- "#90CAF9"; col_epoc <- "#A5D6A7"
rgba_orange <- "rgba(230,81,0,0.35)"; rgba_blue <- "rgba(21,101,192,0.35)"
vo2_lab <- "V&#775;O<sub>2</sub> (mL&#183;kg<sup>-1</sup>&#183;min<sup>-1</sup>)"

# filled polygon between a curve and a constant/curve baseline
add_area <- function(p, x, y_upper, y_lower, fill, name, group, show) {
  add_trace(p, x = c(x, rev(x)), y = c(y_upper, rev(y_lower)), type = "scatter", mode = "lines",
            fill = "toself", fillcolor = fill, line = list(width = 0), name = name,
            legendgroup = group, showlegend = show, hoverinfo = "skip")
}

plot_vo2_full <- function(r) {
  k <- 60 * 1000 / r$bw                       # L/s -> mL/kg/min
  c_k <- r$c_v * k
  tl <- r$tl %>% mutate(x0 = t_start / 60, x1 = t_end / 60)
  ph_col <- c(Work = col_work, Rest = col_rest, EPOC = col_epoc)

  shapes <- lapply(seq_len(nrow(tl)), function(i)
    list(type = "rect", xref = "x", yref = "paper", x0 = tl$x0[i], x1 = tl$x1[i], y0 = 0, y1 = 1,
         fillcolor = ph_col[[tl$PhaseType[i]]], opacity = 0.2, line = list(width = 0), layer = "below"))
  shapes[[length(shapes) + 1]] <- list(type = "line", xref = "paper", yref = "y", x0 = 0, x1 = 1,
                                       y0 = c_k, y1 = c_k, line = list(color = "black", dash = "dash", width = 1.2))
  annos <- lapply(seq_len(nrow(tl)), function(i)
    list(x = (tl$x0[i] + tl$x1[i]) / 2, y = 1, xref = "x", yref = "paper", text = tl$Phase[i],
         showarrow = FALSE, yanchor = "bottom", font = list(size = 11, color = "#555")))

  p <- plot_ly()

  # WOx areas (above baseline, per Work phase)
  first <- TRUE
  for (ph in r$work_phase_names) {
    d <- r$df %>% filter(Phase == ph) %>% arrange(t)
    if (nrow(d) < 2) next
    p <- add_area(p, d$t / 60, d$VO2 * k, rep(c_k, nrow(d)), rgba_orange,
                  "Aerobic area (WOx)", "wox", first); first <- FALSE
  }

  # WPCr areas: fast component in each Rest phase and in the EPOC
  first <- TRUE
  rests <- r$tl %>% filter(PhaseType == "Rest")
  for (i in seq_len(nrow(rests))) {
    tt <- seq(rests$t_start[i], rests$t_end[i], length.out = 50)
    vf <- (r$a_v * exp(-(tt - rests$t_start[i]) / r$taua_v) + r$c_v) * k
    p <- add_area(p, tt / 60, vf, rep(c_k, length(tt)), rgba_blue,
                  "Fast component area (WPCr)", "wpcr", first); first <- FALSE
    p <- add_trace(p, x = tt / 60, y = vf, type = "scatter", mode = "lines",
                   line = list(color = "#1565C0", width = 2.5), name = "Fast component",
                   legendgroup = "fast", showlegend = (i == 1),
                   hovertemplate = "%{x:.2f} min<br>%{y:.1f}<extra>fast component</extra>")
  }
  e <- r$epoc_df
  p <- add_area(p, e$t / 60, e$VO2_fast * k, rep(c_k, nrow(e)), rgba_blue,
                "Fast component area (WPCr)", "wpcr", FALSE)

  p %>%
    add_trace(x = r$df$t / 60, y = r$df$VO2 * k, type = "scatter", mode = "lines",
              line = list(color = "#555", width = 1), name = "VO2 (smoothed)",
              hovertemplate = "%{x:.2f} min<br>%{y:.1f}<extra>VO2</extra>") %>%
    add_trace(x = e$t / 60, y = e$VO2_fitted * k, type = "scatter", mode = "lines",
              line = list(color = "black", width = 2.5), name = "EPOC fit",
              hovertemplate = "%{x:.2f} min<br>%{y:.1f}<extra>EPOC fit</extra>") %>%
    add_trace(x = e$t / 60, y = e$VO2_fast * k, type = "scatter", mode = "lines",
              line = list(color = "#1565C0", width = 2.5), name = "Fast component",
              legendgroup = "fast", showlegend = (nrow(rests) == 0),
              hovertemplate = "%{x:.2f} min<br>%{y:.1f}<extra>fast component</extra>") %>%
    add_trace(x = range(r$df$t / 60), y = c(c_k, c_k), type = "scatter", mode = "lines",
              line = list(color = "black", dash = "dash", width = 1.2), name = "Baseline c",
              hoverinfo = "skip") %>%
    layout(shapes = shapes, annotations = annos,
           title = list(text = paste0("<b>Complete VO2 profile</b><br><sup>Baseline c = ", round(c_k, 1),
                                      " mL/kg/min | EPOC fit: ", r$vo2_type, "-exponential, R<sup>2</sup> = ",
                                      round(r$r2_vo2, 2), "</sup>"), x = 0.01, xanchor = "left"),
           xaxis = list(title = "Time (min)", zeroline = FALSE),
           yaxis = list(title = vo2_lab, zeroline = FALSE),
           legend = list(orientation = "h", y = -0.2), margin = list(t = 80))
}

plot_epoc <- function(r) {
  k <- 60 * 1000 / r$bw
  e <- r$epoc_df
  plot_ly() %>%
    add_trace(x = e$t, y = e$VO2 * k, type = "scatter", mode = "markers",
              marker = list(color = "rgba(70,70,70,0.55)", size = 5), name = "VO2 (smoothed)") %>%
    add_trace(x = e$t, y = e$VO2_fitted * k, type = "scatter", mode = "lines",
              line = list(color = "black", width = 2.5), name = "EPOC fit") %>%
    add_trace(x = e$t, y = e$VO2_fast * k, type = "scatter", mode = "lines",
              line = list(color = "#1565C0", width = 2.5), name = "Fast component") %>%
    add_trace(x = range(e$t), y = rep(r$c_v * k, 2), type = "scatter", mode = "lines",
              line = list(color = "black", dash = "dash"), name = "Baseline c") %>%
    layout(title = list(text = paste0("<b>VO2 EPOC fit</b><br><sup>", r$vo2_type, "-exponential, R<sup>2</sup> = ",
                                      round(r$r2_vo2, 2), "</sup>"), x = 0.01, xanchor = "left"),
           xaxis = list(title = "Time (s, file time axis)"), yaxis = list(title = vo2_lab),
           legend = list(orientation = "h", y = -0.2), margin = list(t = 70))
}

plot_lactate_fit <- function(r) {
  # fixed half-life: the curve must also be visible with a single post-exercise sample,
  # so it runs at least 15 min beyond the peak
  t_end_curve <- if (r$lambda_mode == "fixed") max(max(r$lac$t_abs), r$t_peak_abs + 15) else max(r$lac$t_abs)
  fit_curve <- tibble(t_abs = seq(r$t_peak_abs, t_end_curve, length.out = 100)) %>%
    mutate(Lactate = mono_exp_function_La(t_abs - r$t_peak_abs, r$a_lac, r$taua_lac, r$la_baseline))
  d <- r$lac %>% filter(label != "Baseline")
  plot_ly() %>%
    add_trace(x = range(c(d$t_abs, fit_curve$t_abs)), y = rep(r$la_baseline, 2), type = "scatter",
              mode = "lines", line = list(color = "grey", dash = "dot"), name = "Baseline (fit asymptote)") %>%
    add_trace(x = d$t_abs, y = d$Lactate, type = "scatter", mode = "markers",
              marker = list(color = "black", size = 9), text = d$label, name = "Lactate samples",
              hovertemplate = "%{text}<br>%{x:.2f} min<br>%{y:.2f} mmol/L<extra></extra>") %>%
    add_trace(x = fit_curve$t_abs, y = fit_curve$Lactate, type = "scatter", mode = "lines",
              line = list(color = "red", width = 2.5, dash = if (r$lambda_mode == "fixed") "dash" else "solid"),
              name = if (r$lambda_mode == "fixed") "Assumed elimination (fixed half-life)" else "Elimination fit") %>%
    layout(title = list(text = if (r$lambda_mode == "fixed")
                                 paste0("<b>Assumed lactate elimination</b><br><sup>fixed half-life = ",
                                        round(r$half_life, 1), " min (no fit)</sup>")
                               else paste0("<b>Lactate elimination fit</b><br><sup>R<sup>2</sup> = ", round(r$r2_lac, 2),
                                           " | half-life = ", round(r$half_life, 1), " min</sup>"),
                        x = 0.01, xanchor = "left"),
           xaxis = list(title = "Time from protocol start (min)", zeroline = FALSE),
           yaxis = list(title = "Lactate (mmol/L)", zeroline = FALSE),
           legend = list(orientation = "h", y = -0.2), margin = list(t = 70))
}

plot_lactate_correction <- function(r) {
  pts <- r$seq_df %>% filter(row_number() != 1) %>%
    mutate(t_prev = t_abs - dt,
           Lactate_remainder = r$la_baseline + E_prev * exp(-r$lambda * dt),
           in_total = label != "pre")

  p <- plot_ly()
  # dashed decay arcs
  for (i in seq_len(nrow(pts))) {
    tt <- seq(pts$t_prev[i], pts$t_abs[i], length.out = 30)
    p <- add_trace(p, x = tt, y = r$la_baseline + pts$E_prev[i] * exp(-r$lambda * (tt - pts$t_prev[i])),
                   type = "scatter", mode = "lines", line = list(color = "#666666", dash = "dash", width = 1.2),
                   name = "Decay of previous excess", legendgroup = "arc", showlegend = (i == 1), hoverinfo = "skip")
  }
  # legend entries for the increments
  p <- p %>%
    add_trace(x = rep(min(r$seq_df$t_abs), 2), y = rep(r$la_baseline, 2), type = "scatter", mode = "lines",
              line = list(color = "red", width = 3), name = "Increment counted in corrected &#916;La", hoverinfo = "skip") %>%
    add_trace(x = rep(min(r$seq_df$t_abs), 2), y = rep(r$la_baseline, 2), type = "scatter", mode = "lines",
              line = list(color = "grey", width = 3), name = "Excluded (warm-up)", hoverinfo = "skip") %>%
    add_trace(x = pts$t_abs, y = pts$Lactate_remainder, type = "scatter", mode = "markers",
              marker = list(symbol = "circle", color = "white", size = 9, line = list(color = "#666666", width = 1.5)),
              name = "Decayed remainder",
              hovertemplate = "remainder<br>%{x:.2f} min<br>%{y:.2f} mmol/L<extra></extra>") %>%
    add_trace(x = r$seq_df$t_abs, y = r$seq_df$Lactate, type = "scatter", mode = "markers+text",
              marker = list(color = "black", size = 10), text = r$seq_df$label, textposition = "top center",
              name = "Measured lactate",
              hovertemplate = "%{text}<br>%{x:.2f} min<br>%{y:.2f} mmol/L<extra></extra>")

  # double-headed arrows = new increment (remainder -> measured)
  arrows <- lapply(seq_len(nrow(pts)), function(i) {
    col <- if (pts$in_total[i]) "red" else "grey"
    list(x = pts$t_abs[i], y = pts$Lactate[i], ax = pts$t_abs[i], ay = pts$Lactate_remainder[i],
         xref = "x", yref = "y", axref = "x", ayref = "y", showarrow = TRUE, text = "",
         arrowhead = 2, arrowsize = 1, arrowwidth = 2.5, arrowcolor = col)
  })
  tmin <- min(r$seq_df$t_abs); tmax <- max(r$seq_df$t_abs)
  p %>% layout(
    annotations = arrows,
    shapes = list(list(type = "line", xref = "x", yref = "y", x0 = tmin, x1 = tmax,
                       y0 = r$la_baseline, y1 = r$la_baseline, line = list(color = "grey", dash = "dot"))),
    title = list(text = paste0("<b>How the elimination correction is applied</b><br><sup>Corrected &#916;La = ",
                               round(r$delta_la_corrected, 2), " mmol/L vs. conventional ",
                               round(r$delta_la_conventional, 2), " mmol/L | &#955; = ",
                               round(r$lambda, 3), " /min</sup>"), x = 0.01, xanchor = "left"),
    xaxis = list(title = "Time from protocol start (min)", zeroline = FALSE),
    yaxis = list(title = "Lactate (mmol/L)", zeroline = FALSE),
    legend = list(orientation = "h", y = -0.25), margin = list(t = 80))
}

# ===================================================================
# UI
# ===================================================================
ui <- fluidPage(
  theme = shinytheme("cosmo"),

  titlePanel(
    title = tagList("PCr-La-O", tags$sub("2"), " method for intermittent exercise"),
    windowTitle = "PCr-La-O2 method for intermittent exercise"  ),
  tags$p("Computes aerobic (W", tags$sub("Ox"), "), anaerobic alactic (W", tags$sub("PCr"),
         ") and anaerobic lactic (W", tags$sub("La"), ") energy contributions for an intermittent-exercise ",
         "protocol with any number of work/rest bouts, followed by a post-exercise recovery (EPOC). ",
         "Continuous exercise (one Work phase, no Rest phases) can also be analysed; W", tags$sub("PCr"),
         " is then derived from the EPOC only, and the two W", tags$sub("PCr"), " variants coincide."),

  sidebarLayout(
    sidebarPanel(
      width = 4,
      h4("1. VO2 data"),
      fileInput("vo2_file", "VO2/RER file (.csv or .xlsx)", accept = c(".csv", ".xlsx")),
      helpText("Required columns: Phase, t (seconds), VO2 (L/min), RER.",
               tags$br(),
               tags$b("Phase naming (case-insensitive): "),
               "Work1, Rest1, Work2, Rest2, ..., WorkN, EPOC -- any number of work/rest bouts. ",
               "Each phase's duration is read directly from its timestamps in your file.",
               tags$br(),
               "Use second-by-second (1 Hz) data; the smoothing window is given in samples. ",
               "Please upload anonymised or pseudonymised data only. Files are processed locally in your browser."),
      downloadButton("dl_template", "Download example template"),
      br(), br(),
      numericInput("smooth_k", "Smoothing window (centred moving average, samples)", value = 10, min = 1),
      radioButtons("c_mode", "Baseline VO2 (c)",
                   choices = c("Fitted (asymptote of the EPOC fit)" = "fit",
                               "Fixed value (not fitted)" = "fixed"), selected = "fit"),
      conditionalPanel(
        "input.c_mode == 'fixed'",
        numericInput("c_rel", "Baseline VO2, c (mL/kg/min)", value = 5, min = 1, max = 20, step = 0.1),
        helpText("c is then fixed in the EPOC fit and used for W", tags$sub("Ox"), " and W", tags$sub("PCr"),
                 ". Use it only if c is known (e.g. a rest measurement); a pre-exercise value after warm-up ",
                 "may be too high. The parameter table (Results tab) shows the fitted c for comparison.")
      ),
      checkboxInput("require_bi", "Require bi-exponential EPOC fit (no result if it is not valid)", value = FALSE),
      helpText("If unticked, a mono-exponential fit is used when the bi-exponential fit is not valid ",
               "(a warning is shown). A mono-exponential fit can include part of the slow EPOC component in W",
               tags$sub("PCr"), "."),

      hr(),
      h4("2. Body mass & caloric equivalent"),
      numericInput("bw", "Body mass (kg)", value = 75, min = 30, max = 200),
      radioButtons("ce_mode", NULL,
                   choices = c("Estimate from RER (mean over all Work phases)" = "auto",
                               "Set manually" = "manual"),
                   selected = "auto"),
      conditionalPanel(
        "input.ce_mode == 'auto'",
        selectInput("ce_table", "Reference table",
                    choices = c("Peronnet & Massicotte (1991)" = "peronnet",
                                "Lusk (1924)" = "lusk"),
                    selected = "peronnet")
      ),
      conditionalPanel(
        "input.ce_mode == 'manual'",
        numericInput("ce_manual", "CE (kJ/L O2)", value = 20.92, step = 0.01)
      ),

      hr(),
      h4("3. Blood lactate (mmol/L)"),
      numericInput("baseline_offset", "Baseline sample: minutes before protocol start", value = 15, min = 0),
      textInput("epoc_timepoints", "Post-exercise (EPOC) sampling times (min, comma-separated)",
                value = "1,3,5,7,9,11,13,15"),
      helpText("0 = sample taken at the end of exercise (start of EPOC), e.g. a finish sample after the last work phase. ",
               "Estimating lambda needs at least 3 samples from the peak onward."),
      selectInput("rest_sample_at", "Rest-phase samples were taken",
                  choices = c("in the middle of the rest phase" = "mid",
                              "at the start of the rest phase (end of the work phase)" = "start"),
                  selected = "mid"),
      radioButtons("lambda_mode", "Lactate elimination rate (lambda)",
                   choices = c("Estimate from the post-peak samples" = "fit",
                               "Fixed half-life (assumption)" = "fixed"),
                   selected = "fit"),
      conditionalPanel(
        "input.lambda_mode == 'fixed'",
        numericInput("half_life_fixed", "Assumed lactate half-life (min)", value = 11.3, min = 1, max = 60, step = 0.1),
        helpText("With a fixed half-life, only the post-exercise peak value is needed: enter just its time above ",
                 "(e.g. 3) and fill that one EPOC field. Further EPOC fields may stay empty; the highest filled value is used as the peak. ",
                 "The result then depends on this assumption; see the sensitivity table in the Results tab.")
      ),
      helpText("Rest-phase sample fields below are generated automatically once a file with the ",
               "expected Phase structure is uploaded.",
               tags$br(),
               tags$b("Optional Excel import: "),
               "put the lactate values on a second sheet of the .xlsx file (sheet named 'Lactate', otherwise ",
               "the second sheet) with the columns Phase and Lactate (mmol/L). Phase labels: Baseline, pre, ",
               "Rest1, Rest2, ..., EPOC1, EPOC2, ... (in time order). An optional column Time (min after ",
               "the end of exercise, EPOC rows only) sets the sampling times above. The fields below are ",
               "then pre-filled and can still be edited."),
      downloadButton("dl_lac_template", "Download lactate sheet template"),
      br(), br(),
      uiOutput("lactate_inputs"),

      hr(),
      actionButton("calc", "Calculate", class = "btn-primary", width = "100%"),
      helpText("The first start can take 1-2 minutes (R is loaded in your browser). ",
               "If no results appear after a few seconds, click Calculate once more.")
    ),

    mainPanel(
      width = 8,
      tabsetPanel(
        tabPanel("Results",
                 br(),
                 uiOutput("fit_warning"),
                 h4("Detected protocol structure"),
                 verbatimTextOutput("phase_summary"),
                 h4("Energy contributions: absolute (kJ)"),
                 tableOutput("results_table"),
                 h4("Energy contributions: relative (%)"),
                 tableOutput("results_rel_table"),
                 br(),
                 h4("Key parameters"),
                 tableOutput("params_table"),
                 br(),
                 h4("Lactate: corrected vs. conventional"),
                 tableOutput("lactate_compare_table"),
                 br(),
                 h4("Sensitivity to the lactate elimination rate"),
                 tableOutput("lambda_sens_table"),
                 helpText("W", tags$sub("La"), " and its share of the total energy if the elimination rate were different ",
                          "(fully corrected variant; W", tags$sub("Ox"), " and W", tags$sub("PCr"), " kept constant).")
        ),
        tabPanel("VO2 overview",
                 br(),
                 plotlyOutput("vo2_full_plot", height = "480px"),
                 helpText("Orange area: aerobic work above baseline (W", tags$sub("Ox"), "). ",
                          "Blue area: fast EPOC component above baseline (W", tags$sub("PCr"),
                          "), fitted in the EPOC and projected into each rest phase. ",
                          "Black curve: EPOC fit. Dashed line: baseline c.")
        ),
        tabPanel("VO2 fit",
                 br(),
                 verbatimTextOutput("vo2_fit_info"),
                 plotlyOutput("vo2_plot", height = "450px")
        ),
        tabPanel("Lactate fit",
                 br(),
                 verbatimTextOutput("lactate_fit_info"),
                 plotlyOutput("lactate_plot", height = "450px")
        ),
        tabPanel("Lactate correction",
                 br(),
                 plotlyOutput("lactate_correction_plot", height = "480px"),
                 helpText("Dashed: decay of the previous excess lactate (over baseline) to the next sample time. ",
                          "White dot: decayed remainder. Arrow: new increment attributable to that interval. ",
                          "Red = counted in the corrected ΔLa; grey = excluded (warm-up).")
        ),
        tabPanel("Notes",
                 br(),
                 tags$ul(
                   tags$li("VO2 and RER are smoothed with a centred moving average (window size set above, ",
                           "default 10 samples) before any fitting."),
                   tags$li("EPOC VO2 is fitted with a bi-exponential model (mono-exponential fallback). ",
                           "c (resting VO2) is estimated freely with a lower bound of 0.003 L/s (180 mL/min)."),
                   tags$li("Peak search for the elimination correction is restricted to the EPOC samples ",
                           "(the post-exercise time points you specify), not the inter-round rests."),
                   tags$li("The elimination fit is anchored to the true resting Baseline value, not the ",
                           "pre-protocol reference."),
                   tags$li("The increase between Baseline and the pre-protocol reference (i.e. attributable ",
                           "to the warm-up) is not counted toward W", tags$sub("La"), ". If no 'pre' value is entered, ",
                           "it is set equal to Baseline; a warm-up increase is then counted as production during the ",
                           "protocol and W", tags$sub("La"), " is slightly overestimated."),
                   tags$li("Lambda is estimated from the post-peak samples. If too few are available, a fixed half-life can ",
                           "be assumed; the result is then assumption-based (see the sensitivity table)."),
                   tags$li("No automatic exclusion is applied for a poor fit -- R² is reported; inspect it manually."),
                   tags$li("Three calculation variants are reported. Fully corrected: W", tags$sub("PCr"),
                           " = fast EPOC component projected into the rests plus EPOC, W", tags$sub("La"),
                           " elimination-corrected. W", tags$sub("PCr"), "-corrected only: same W", tags$sub("PCr"),
                           ", but conventional W", tags$sub("La"), " (peak - pre). Uncorrected (continuous): W",
                           tags$sub("PCr"), " from the EPOC only, conventional W", tags$sub("La"),
                           ". W", tags$sub("Ox"), " is identical in all variants."),
                   tags$li("The VO2 integral (Key parameters) is the area of (VO2 - c) over all rounds, rests and ",
                           "the EPOC, multiplied by CE. It is shown only as a plausibility reference, not as a ",
                           "validation criterion: it uses the same VO2 signal and also contains oxygen uptake not ",
                           "attributed to any energy system (e.g. slow EPOC components)."),
                   tags$li("EPOC fit: a bi-exponential model is used when it is valid (parameters not at the ",
                           "bounds, slow tau > fast tau, R-squared > 0.5) and clearly better than a mono-exponential ",
                           "model; otherwise a mono-exponential fallback is used and a warning is shown. A ",
                           "mono-exponential fit can include part of the slow EPOC component in W", tags$sub("PCr"),
                           ". Tick 'Require bi-exponential EPOC fit' to get no result in such cases."),
                   tags$li("CE is derived from the mean RER over the Work phases using the Peronnet & Massicotte ",
                           "(1991) or the Lusk (1924) table (linear interpolation, clamped at the table limits). ",
                           "RER values above ~1.0 reflect bicarbonate buffering, not true substrate oxidation, so ",
                           "they are treated as equivalent to the table's upper limit. The choice of table affects ",
                           "absolute (kJ), not relative (%) contributions.")
                 )
        ),
        tabPanel("About & Legal",
                 br(),
                 h4("About"),
                 tags$p("This web application implements the PCr-La-O", tags$sub("2"),
                        " method for intermittent exercise, including an elimination-corrected estimate of ",
                        "lactate-based energy contribution (W", tags$sub("La"), ")."),
                 tags$p(tags$b("For research and educational purposes only."),
                        " Results are model-based estimates, not direct measurements, and must not be used for ",
                        "medical or diagnostic decisions. No warranty is given for correctness or fitness for a particular purpose."),
                 h4("Contributors"),
                 tags$ul(
                   tags$li("Erik Hobein")
                 ),
                 h4("Use of AI"),
                 tags$p("The code of this application was written with the assistance of Claude (Anthropic) ",
                        "based on the analysis pipeline of earlier investigations (R scripts by the author). ",
                        "The author specified the methodology, reviewed and tested the code, and takes full ",
                        "responsibility for the application and its content."),
                               h4("Impressum"),
                 tags$p("Angaben gem\u00e4\u00df \u00a7 5 DDG:", tags$br(),
                        "Erik Hobein", tags$br(),
                        "Grüner Weg 29, 58119 Hagen, Deutschland", tags$br(),
                        "erik.hobein@gmail.com"),
                 h4("Datenschutz"),
                 tags$p("Diese Anwendung läuft vollständig im Browser (WebAssembly). Hochgeladene Dateien ",
                        "(VO2-/RER-Daten) und eingegebene Werte (z. B. Laktat, K\u00f6rpermasse) werden ",
                        "ausschließlich lokal in Ihrem Browser verarbeitet und nicht an einen Server ",
                        "übertragen oder gespeichert. Es werden keine Cookies oder Tracking-Dienste durch die ",
                        "Anwendung selbst eingesetzt."),
                 tags$p(tags$b("Hosting: "), "Die Anwendung wird als statische Webseite über GitHub Pages bereitgestellt ",
                        "(GitHub B.V., Prins Bernhardplein 200, 1097 JB Amsterdam, Niederlande, bzw. GitHub Inc., USA). ",
                        "Beim Aufruf der Seite verarbeitet GitHub technisch notwendige Verbindungsdaten (u. a. IP-Adresse, ",
                        "Zeitpunkt, Browserdaten) in Server-Logfiles. Nach Angaben von GitHub wird die IP-Adresse von ",
                        "Besuchern einer GitHub-Pages-Seite zu Sicherheitszwecken protokolliert und gespeichert, unabhängig ",
                        "davon, ob ein GitHub-Konto besteht. Rechtsgrundlage ist Art. 6 Abs. 1 lit. f DSGVO ",
                        "(Bereitstellung und Sicherheit der Seite). ",
                        "Diese Anwendung selbst erhebt keine personenbezogenen Daten."),
                 tags$p(tags$b("Drittlandübermittlung: "), "Dabei kann es zu einer Übermittlung in die USA kommen. ",
                        "GitHub gibt an, am EU-U.S. Data Privacy Framework teilzunehmen und für Übermittlungen zusätzlich ",
                        "Standardvertragsklauseln der EU-Kommission zu nutzen. Weitere Informationen entnehmen Sie der ",
                        "Datenschutzerklärung von GitHub: ",
                        tags$a("docs.github.com/en/site-policy/privacy-policies/github-general-privacy-statement",
                               href = "https://docs.github.com/en/site-policy/privacy-policies/github-general-privacy-statement",
                               target = "_blank", rel = "noopener")),
                 tags$p(tags$b("Speicherung im Browser: "), "Zur Ausführung der Anwendung werden ein Service Worker und ",
                        "der Browser-Cache genutzt, um die benötigten Programmdateien zwischenzuspeichern. Dies ist technisch ",
                        "erforderlich. Ihre hochgeladenen Daten werden darin nicht gespeichert."),
                 tags$p(tags$b("Ihre Rechte: "), "Ihnen stehen die Rechte nach Art. 15 bis 21 DSGVO zu. Zudem können Sie ",
                        "sich bei einer Datenschutzaufsichtsbehörde beschweren."),
                 tags$p("Hinweis: Bitte laden Sie nur anonymisierte bzw. pseudonymisierte Daten hoch. ",
                        "Verantwortlich: siehe Impressum.")
        )
      )
    )
  )
)

# ===================================================================
# Server
# ===================================================================
server <- function(input, output, session) {

  # ---- Example template (continuous time axis, seconds) ----
  output$dl_template <- downloadHandler(
    filename = "vo2_template.csv",
    content = function(file) {
      template <- tibble(
        Phase = c(rep("Work1", 3), rep("Rest1", 2), rep("Work2", 3), rep("Rest2", 2),
                  rep("Work3", 3), rep("EPOC", 3)),
        t   = 0:15,
        VO2 = c(2.5, 2.6, 2.6, 1.4, 1.4, 2.5, 2.7, 2.6, 1.4, 1.4, 2.5, 2.7, 2.6, 2.1, 1.7, 1.5),
        RER = c(1.00, 1.02, 1.05, 0.95, 0.94, 1.00, 1.03, 1.04, 0.95, 0.94, 1.00, 1.03, 1.04, 0.98, 0.92, 0.90)
      )
      write.csv(template, file, row.names = FALSE)
    }
  )

  # ---- Data import ----
  vo2_data_raw <- reactive({
    req(input$vo2_file)
    ext <- tolower(tools::file_ext(input$vo2_file$name))
    df <- if (ext == "csv") read.csv(input$vo2_file$datapath, check.names = FALSE) else read_excel(input$vo2_file$datapath)
    df <- df %>% as_tibble()
    names(df) <- trimws(names(df))                                   # e.g. 'VO2 ' -> 'VO2'
    validate(need(all(c("Phase", "t", "VO2", "RER") %in% names(df)),
                  "File must contain the columns Phase, t, VO2, RER."))
    df <- df %>% mutate(Phase = trimws(as.character(Phase))) %>%     # e.g. ' Rest6' -> 'Rest6'
      filter(!is.na(Phase), Phase != "")
    df %>% mutate(VO2 = VO2 / 60)  # L/min -> L/s, matching the fit bounds & seconds-based time axis
  })

  vo2_data <- reactive({
    smooth_signal(vo2_data_raw(), k = input$smooth_k)
  })

  timeline <- reactive({
    tl <- get_phase_timeline(vo2_data_raw())  # timeline uses raw (unsmoothed) timestamps
    validate(need(nrow(tl) >= 2, "No recognisable Work/Rest/EPOC phases found. Check the Phase column naming."))
    validate(need(sum(tl$PhaseType == "EPOC") == 1, "Exactly one EPOC phase is required."))
    validate(need(sum(tl$PhaseType == "Work") >= 1, "At least one Work phase is required."))
    tl
  })

  output$phase_summary <- renderPrint({
    tl <- timeline()
    cat("Work phases (rounds):", sum(tl$PhaseType == "Work"), "\n")
    cat("Rest phases:", sum(tl$PhaseType == "Rest"), "\n")
    cat("EPOC starts at:", round(tl$t_start_min[tl$PhaseType == "EPOC"], 2), "min\n\n")
    print(as.data.frame(tl %>% select(Phase, PhaseType, t_start_min, t_end_min) %>%
                           mutate(across(where(is.numeric), ~round(., 2)))))
  })

  # ---- Lactate inputs ----
  epoc_timepoints_vec <- reactive({
    vals <- suppressWarnings(as.numeric(str_split(input$epoc_timepoints, ",")[[1]]))
    vals <- vals[!is.na(vals)]
    n_min <- if (identical(input$lambda_mode, "fixed")) 1 else 3
    validate(need(length(vals) >= n_min,
                  paste0("Please provide at least ", n_min, " post-exercise sampling time(s).")))
    sort(vals)
  })

  # ---- Optional lactate import from a second Excel sheet ----
  output$dl_lac_template <- downloadHandler(
    filename = "lactate_sheet_template.csv",
    content = function(file) {
      write.csv(tibble(
        Phase   = c("Baseline", "pre", "Rest1", "Rest2", paste0("EPOC", 1:8)),
        Lactate = c(1.0, 1.5, 4.0, 6.0, 8.5, 9.2, 9.0, 8.4, 7.8, 7.2, 6.6, 6.0),
        Time    = c(NA, NA, NA, NA, 1, 3, 5, 7, 9, 11, 13, 15)
      ), file, row.names = FALSE, na = "")
    }
  )

  lac_import <- reactive({
    req(input$vo2_file)
    if (tolower(tools::file_ext(input$vo2_file$name)) != "xlsx") return(NULL)
    path <- input$vo2_file$datapath
    sheets <- tryCatch(readxl::excel_sheets(path), error = function(e) character(0))
    if (length(sheets) < 2) return(NULL)
    sh <- sheets[tolower(trimws(sheets)) == "lactate"][1]
    if (is.na(sh)) sh <- sheets[2]
    d <- tryCatch(readxl::read_excel(path, sheet = sh), error = function(e) NULL)
    if (is.null(d)) return(list(ok = FALSE, msg = paste0("Could not read sheet '", sh, "'.")))
    nm <- tolower(trimws(names(d)))
    if (!all(c("phase", "lactate") %in% nm))
      return(list(ok = FALSE, msg = paste0("Sheet '", sh, "' needs the columns Phase and Lactate.")))

    ph  <- tolower(trimws(as.character(d[[which(nm == "phase")[1]]])))
    lac <- suppressWarnings(as.numeric(d[[which(nm == "lactate")[1]]]))
    tim <- if ("time" %in% nm) suppressWarnings(as.numeric(d[[which(nm == "time")[1]]])) else rep(NA_real_, length(ph))

    is_rest <- grepl("^rest", ph)
    is_epoc <- grepl("^epoc", ph)
    rest_idx <- suppressWarnings(as.integer(gsub("[^0-9]", "", ph[is_rest])))
    list(ok = TRUE, sheet = sh,
         baseline = lac[grepl("^base", ph)][1],
         pre      = lac[grepl("^pre", ph)][1],
         rest     = setNames(lac[is_rest], rest_idx),
         epoc     = lac[is_epoc],
         epoc_time = tim[is_epoc])
  })

  observeEvent(lac_import(), {
    li <- lac_import()
    if (is.null(li)) return()
    if (!isTRUE(li$ok)) { showNotification(li$msg, type = "warning", duration = 8); return() }
    n_epoc <- length(li$epoc)
    if (n_epoc > 0 && all(!is.na(li$epoc_time))) {
      updateTextInput(session, "epoc_timepoints", value = paste(li$epoc_time, collapse = ","))
      msg <- paste0("Lactate values imported from sheet '", li$sheet, "' (", n_epoc, " EPOC samples).")
    } else {
      n_set <- length(suppressWarnings(as.numeric(str_split(input$epoc_timepoints, ",")[[1]])))
      msg <- paste0("Lactate values imported from sheet '", li$sheet, "'. ",
                    if (n_epoc != n_set) paste0("The sheet has ", n_epoc, " EPOC values but ", n_set,
                                               " sampling times are entered: add a Time column or adjust the sampling times. ")
                    else "")
    }
    showNotification(msg, type = "message", duration = 8)

    # lactate rows without a matching Rest phase (e.g. a finish sample labelled Rest16)
    tl_chk <- tryCatch(timeline(), error = function(e) NULL)
    if (!is.null(tl_chk)) {
      extra <- setdiff(suppressWarnings(as.integer(names(li$rest))), seq_len(sum(tl_chk$PhaseType == "Rest")))
      if (length(extra) > 0)
        showNotification(paste0("Lactate sheet row(s) Rest", paste(extra, collapse = ", Rest"),
                                " have no matching Rest phase in the VO2 file and are ignored. A sample taken at the ",
                                "end of the last Work phase belongs to EPOC (label it EPOC with Time = 0)."),
                         type = "warning", duration = 15)
    }
  })

  output$lactate_inputs <- renderUI({
    tl <- tryCatch(timeline(), error = function(e) NULL)
    if (is.null(tl)) return(tags$p("Upload a VO2 file to generate the lactate input fields.", style = "color:grey;"))

    rest_phases <- tl %>% filter(PhaseType == "Rest") %>% arrange(t_start_min) %>% mutate(idx = row_number())
    epoc_labels <- paste0(epoc_timepoints_vec(), "'")

    li <- tryCatch(lac_import(), error = function(e) NULL)
    if (!isTRUE(li$ok)) li <- NULL
    pick <- function(x) if (is.null(x) || length(x) == 0 || is.na(x)) NA_real_ else unname(x)

    tagList(
      numericInput("La_Baseline", "Baseline", value = pick(li$baseline), step = 0.1),
      numericInput("La_pre", "pre (post-warm-up; empty = use Baseline)", value = pick(li$pre), step = 0.1),
      lapply(seq_len(nrow(rest_phases)), function(i) {
        numericInput(paste0("La_Rest", i), paste0("Rest ", i, " (after Work ", i, ")"),
                     value = pick(li$rest[as.character(i)]), step = 0.1)
      }),
      lapply(seq_along(epoc_labels), function(i) {
        numericInput(paste0("La_EPOC_", i), paste0("EPOC ", epoc_labels[i]),
                     value = pick(li$epoc[i]), step = 0.1)
      })
    )
  })

  lactate_data <- reactive({
    tl <- timeline()
    rest_phases <- tl %>% filter(PhaseType == "Rest") %>% arrange(t_start_min) %>%
      mutate(idx = row_number(),
             t_sample_min = if (identical(input$rest_sample_at, "start")) t_start_min
                            else (t_start_min + t_end_min) / 2)
    epoc_tp <- epoc_timepoints_vec()
    epoc_start_min <- tl$t_start_min[tl$PhaseType == "EPOC"][1]

    pre_val <- input[["La_pre"]]
    pre_missing <- is.null(pre_val) || is.na(pre_val)
    if (pre_missing) pre_val <- input[["La_Baseline"]]       # no warm-up sample: use Baseline

    lac_all <- bind_rows(
      tibble(label = "Baseline", t_abs = -input$baseline_offset,
             Lactate = input[["La_Baseline"]]),
      tibble(label = "pre", t_abs = 0, Lactate = pre_val),
      # no Rest phases (continuous exercise): empty tibble instead of a malformed row
      if (nrow(rest_phases) > 0) {
        tibble(label = paste0("Rest", rest_phases$idx), t_abs = rest_phases$t_sample_min,
               Lactate = vapply(rest_phases$idx, function(i) {
                 v <- input[[paste0("La_Rest", i)]]; if (is.null(v)) NA_real_ else as.numeric(v)
               }, numeric(1)))
      } else {
        tibble(label = character(), t_abs = numeric(), Lactate = numeric())
      },
      tibble(label = paste0("EPOC_", seq_along(epoc_tp)), t_abs = epoc_start_min + epoc_tp,
             Lactate = vapply(seq_along(epoc_tp), function(i) {
               v <- input[[paste0("La_EPOC_", i)]]; if (is.null(v)) NA_real_ else as.numeric(v)
             }, numeric(1)))
    ) %>% mutate(assumed = (label == "pre" & pre_missing))

    # fixed half-life: empty EPOC fields are allowed (only the filled ones are used)
    if (identical(input$lambda_mode, "fixed")) {
      lac_all <- lac_all %>% filter(!(str_starts(label, "EPOC_") & is.na(Lactate)))
      validate(need(any(str_starts(lac_all$label, "EPOC_")),
                    "Please enter at least one post-exercise lactate value."))
    }
    lac_all
  })

  # ---- Main calculation ----
  # numericInput values reach the server with a 250 ms delay. Delay the button
  # trigger a bit longer so the last typed lactate value is always included.
  calc_trigger <- debounce(reactive({ if (isTRUE(input$calc > 0)) input$calc }), 500)

  results <- eventReactive(calc_trigger(), {
    # visible feedback while the fits run (slow in the browser/WebAssembly version)
    showNotification("Calculating ...", id = "calc_msg", duration = NULL, type = "message")
    on.exit(removeNotification("calc_msg"), add = TRUE)
    df <- vo2_data()
    tl <- timeline()
    lac <- lactate_data()

    validate(need(all(!is.na(lac$Lactate)), "Please fill in all lactate fields (only 'pre' and, with a fixed half-life, the EPOC fields after the first may stay empty)."))

    work_phase_names <- tl$Phase[tl$PhaseType == "Work"]
    rest_phase_names <- tl$Phase[tl$PhaseType == "Rest"]

    # ---- RER (always computed and reported) and CE ----
    rer_work <- df %>% filter(Phase %in% work_phase_names) %>% pull(RER)
    validate(need(length(rer_work) > 0, "No RER values found for the Work phases."))
    rer_mean <- mean(rer_work, na.rm = TRUE)
    rer_sd   <- sd(rer_work, na.rm = TRUE)

    ce_clamped <- FALSE
    if (input$ce_mode == "manual") {
      ce <- input$ce_manual
      ce_source <- "manual"
    } else {
      ce <- rer_to_ce(rer_mean, table = input$ce_table)
      ce_source <- if (input$ce_table == "lusk") "Lusk (1924)" else "Peronnet & Massicotte (1991)"
      rng <- if (input$ce_table == "lusk") range(.lusk_rq) else range(.peronnet_rq)
      ce_clamped <- rer_mean < rng[1] || rer_mean > rng[2]     # table limit was used
    }

    # ---- VO2 / EPOC fit ----
    epoc_df <- df %>% filter(Phase %in% tl$Phase[tl$PhaseType == "EPOC"]) %>%
      arrange(t) %>% mutate(t_EPOC = t - first(t))
    validate(need(nrow(epoc_df) >= 5, "Too few EPOC data points for a reliable fit (need >= 5, after smoothing)."))
    c_fixed <- NULL; c_fit_ref <- NA_real_
    if (identical(input$c_mode, "fixed")) {
      validate(need(is.finite(input$c_rel) && input$c_rel > 0, "Please enter a baseline VO2 > 0 mL/kg/min."))
      c_fixed <- input$c_rel * input$bw / 1000 / 60      # mL/kg/min -> L/s
      # reference: asymptote c of the free fit (only for comparison, not used further)
      ref <- tryCatch(fit_vo2_model(epoc_df, require_bi = isTRUE(input$require_bi)), error = function(e) NULL)
      if (!is.null(ref) && !is.null(ref$fit)) c_fit_ref <- unname(coef(ref$fit)["c"])
    }
    vo2_fit_result <- fit_vo2_model(epoc_df, require_bi = isTRUE(input$require_bi), c_fixed = c_fixed)
    validate(need(!is.null(vo2_fit_result$fit),
                  paste0("No valid EPOC fit: ", vo2_fit_result$reason,
                         if (isTRUE(input$require_bi)) ". Untick 'Require bi-exponential EPOC fit' to allow the mono-exponential fallback, or exclude this data set." else ".")))

    cf_vo2 <- coef(vo2_fit_result$fit)
    a_v <- unname(cf_vo2["a"]); taua_v <- unname(cf_vo2["taua"]); c_v <- if (is.null(c_fixed)) unname(cf_vo2["c"]) else c_fixed
    b_v <- if (vo2_fit_result$type == "bi") unname(cf_vo2["b"]) else 0
    taub_v <- if (vo2_fit_result$type == "bi") unname(cf_vo2["taub"]) else NA

    epoc_df <- epoc_df %>%
      mutate(
        VO2_fitted = if (vo2_fit_result$type == "bi") bi_exp_function(t_EPOC, a_v, b_v, taua_v, taub_v, c_v)
        else mono_exp_function(t_EPOC, a_v, taua_v, c_v),
        VO2_fast = a_v * exp(-t_EPOC / taua_v) + c_v
      )
    r2_vo2 <- 1 - sum((epoc_df$VO2 - epoc_df$VO2_fitted)^2) / sum((epoc_df$VO2 - mean(epoc_df$VO2))^2)

    # ---- WOx: integral of baseline-adjusted VO2 over ALL Work phases ----
    work_df <- df %>% filter(Phase %in% work_phase_names) %>% arrange(t) %>%
      mutate(VO2_net = VO2 - c_v, t_cont = row_number() * median(diff(t), na.rm = TRUE))
    aerobic_energy <- pracma::trapz(work_df$t_cont, work_df$VO2_net) * ce

    # ---- WPCr: fast-component integral over ALL Rest phases (analytic) + EPOC (numeric) ----
    rest_durations <- tl %>% filter(PhaseType == "Rest") %>% pull(dur_s)
    alactic_rest <- sum(a_v * taua_v * (1 - exp(-rest_durations / taua_v)))
    alactic_epoc <- epoc_df %>% mutate(VO2_fast_net = VO2_fast - c_v) %>%
    { pracma::trapz(.$t_EPOC, .$VO2_fast_net) }
    alactic_energy <- (alactic_rest + alactic_epoc) * ce
    alactic_epoc_kj <- alactic_epoc * ce   # EPOC-only WPCr (no projection into the rests)

    # ---- WLa (elimination-corrected), generalised to N rounds ----
    la_baseline <- lac$Lactate[lac$label == "Baseline"]
    la_pre <- lac$Lactate[lac$label == "pre"]
    pre_assumed <- any(lac$assumed)

    epoc_lac <- lac %>% filter(str_starts(label, "EPOC_")) %>% arrange(t_abs)
    peak_idx <- which.max(epoc_lac$Lactate)
    t_peak_abs <- epoc_lac$t_abs[peak_idx]

    fit_lac_df <- epoc_lac %>% filter(t_abs >= t_peak_abs) %>% mutate(t_rel = t_abs - first(t_abs))
    lambda_mode <- if (identical(input$lambda_mode, "fixed")) "fixed" else "fit"
    if (lambda_mode == "fixed") {
      hl <- input$half_life_fixed
      validate(need(is.finite(hl) && hl > 0, "The assumed half-life must be > 0."))
      lambda <- log(2) / hl
      r2_lac <- NA_real_
      a_lac <- max(epoc_lac$Lactate) - la_baseline
      taua_lac <- 1 / lambda
    } else {
      validate(need(nrow(fit_lac_df) >= 3,
                    "Too few post-peak lactate samples for a fit (need >= 3). Use a fixed half-life instead."))
      lac_fit <- fit_lactate_model(fit_lac_df, la_baseline)
      validate(need(!is.null(lac_fit), "Lactate elimination fit did not converge. Use a fixed half-life instead."))
      cf_lac <- coef(lac_fit)
      lambda <- unname(1 / cf_lac["taua"])
      pred_lac <- predict(lac_fit)
      r2_lac <- 1 - sum((fit_lac_df$Lactate - pred_lac)^2) / sum((fit_lac_df$Lactate - mean(fit_lac_df$Lactate))^2)
      a_lac <- unname(cf_lac["a"]); taua_lac <- unname(cf_lac["taua"])
    }

    seq_df <- lac %>%
      filter(label %in% c("Baseline", "pre") | str_starts(label, "Rest") | t_abs <= t_peak_abs) %>%
      arrange(t_abs) %>%
      mutate(
        E = Lactate - la_baseline,
        dt = t_abs - lag(t_abs),
        E_prev = lag(E),
        P = if_else(row_number() == 1, NA_real_, E - E_prev * exp(-lambda * dt))
      )

    # corrected increase for any lambda (lambda = 0: no elimination, equals peak - pre)
    delta_la_for <- function(lam) {
      P <- seq_df$E - seq_df$E_prev * exp(-lam * seq_df$dt)
      sum(P[seq_df$label != "pre"], na.rm = TRUE)
    }
    delta_la_corrected <- delta_la_for(lambda)
    delta_la_conventional <- max(epoc_lac$Lactate) - la_pre

    lactic_energy_corrected <- delta_la_corrected * 3 * input$bw * ce / 1000
    lactic_energy_conventional <- delta_la_conventional * 3 * input$bw * ce / 1000

    total_energy <- aerobic_energy + alactic_energy + lactic_energy_corrected

    # ---- Three calculation variants (same WOx; WPCr and WLa differ) ----
    #   Fully corrected      : WPCr incl. rest projection + elimination-corrected WLa
    #   WPCr-corrected only  : WPCr incl. rest projection + conventional WLa (peak - pre)
    #   Uncorrected          : WPCr from EPOC only        + conventional WLa (peak - pre)
    variants <- tibble(
      Variant = c("Fully corrected (WPCr + WLa)", "WPCr-corrected only", "Uncorrected (continuous)"),
      WOx  = aerobic_energy,
      WPCr = c(alactic_energy, alactic_energy, alactic_epoc_kj),
      WLa  = c(lactic_energy_corrected, lactic_energy_conventional, lactic_energy_conventional)
    ) %>% mutate(Total = WOx + WPCr + WLa)

    # ---- Sensitivity of W_La and its share to the elimination rate ----
    to_kJ <- function(dLa) dLa * 3 * input$bw * ce / 1000
    sens_df <- tibble(
      Assumption = c("No elimination (lambda = 0)", "Half-life x 2 (lambda / 2)",
                     "Used in the calculation", "Half-life / 2 (lambda x 2)"),
      lam = c(0, lambda / 2, lambda, lambda * 2)
    ) %>%
      mutate(half_life = ifelse(lam > 0, log(2) / lam, NA_real_),
             dLa = sapply(lam, delta_la_for),
             WLa = to_kJ(dLa),
             share = 100 * WLa / (aerobic_energy + alactic_energy + WLa))

    # ---- Reference: VO2 integral above baseline c over the full protocol ----
    # (all Work, Rest and EPOC samples, actual time axis; plausibility reference only)
    vo2_all <- df %>% filter(Phase %in% tl$Phase) %>% arrange(t)
    vo2_integral_kj <- pracma::trapz(vo2_all$t, vo2_all$VO2 - c_v) * ce

    list(
      variants = variants, vo2_integral_kj = vo2_integral_kj,
      rer_mean = rer_mean, rer_sd = rer_sd, ce = ce, ce_source = ce_source, ce_clamped = ce_clamped, bw = input$bw,
      r2_vo2 = r2_vo2, r2_lac = r2_lac, lambda = lambda, half_life = log(2) / lambda,
      lambda_mode = lambda_mode, pre_assumed = pre_assumed, sens_df = sens_df,
      aerobic_energy = aerobic_energy, alactic_energy = alactic_energy,
      lactic_energy = lactic_energy_corrected, lactic_energy_conv = lactic_energy_conventional,
      total_energy = total_energy,
      delta_la_corrected = delta_la_corrected, delta_la_conventional = delta_la_conventional,
      df = df, tl = tl, work_phase_names = work_phase_names,
      c_fixed = !is.null(c_fixed), c_fit_ref = c_fit_ref, epoc_df = epoc_df, a_v = a_v, taua_v = taua_v, c_v = c_v, vo2_type = vo2_fit_result$type,
      fit_reason = vo2_fit_result$reason,
      lac = lac, seq_df = seq_df, fit_lac_df = fit_lac_df, t_peak_abs = t_peak_abs, la_baseline = la_baseline,
      a_lac = a_lac, taua_lac = taua_lac,
      n_rounds = length(work_phase_names), n_rests = length(rest_phase_names)
    )
  })

  # ---- Tables ----
  output$results_table <- renderTable({
    r <- results()
    v <- r$variants
    tab <- tibble(
      Variant = v$Variant,
      `WOx (kJ)`  = sprintf("%.1f", v$WOx),
      `WPCr (kJ)` = sprintf("%.1f", v$WPCr),
      `WLa (kJ)`  = sprintf("%.1f", v$WLa),
      `Total (kJ)` = sprintf("%.1f", v$Total)
    )
    tab
  }, striped = TRUE, hover = TRUE, spacing = "s", width = "100%")

  output$fit_warning <- renderUI({
    r <- results()
    if (!identical(r$vo2_type, "mono")) return(NULL)
    div(class = "alert alert-warning",
        tags$b("Mono-exponential EPOC fit used. "),
        paste0("Reason: ", r$fit_reason, ". "),
        "W", tags$sub("PCr"), " may include part of the slow EPOC component. Interpret with caution or exclude ",
        "this data set (or tick 'Require bi-exponential EPOC fit').")
  })

  output$results_rel_table <- renderTable({
    v <- results()$variants
    tibble(
      Variant = v$Variant,
      `WOx (%)`  = sprintf("%.1f", v$WOx  / v$Total * 100),
      `WPCr (%)` = sprintf("%.1f", v$WPCr / v$Total * 100),
      `WLa (%)`  = sprintf("%.1f", v$WLa  / v$Total * 100)
    )
  }, striped = TRUE, hover = TRUE, spacing = "s", width = "100%")

  output$params_table <- renderTable({
    r <- results()
    tibble(
      Parameter = c("Mean RER (Work phases)", "Caloric equivalent (kJ/L O2)", "CE source",
                    "Baseline VO2, c (mL/min)", "Baseline VO2, c (mL/kg/min)", "Source of c",
                    "Fitted c for comparison (mL/kg/min)",
                    "EPOC fit type", "EPOC fit R²",
                    "Lactate elimination rate, λ (1/min)", "Lactate half-life (min)", "Lactate fit R²",
                    "Source of λ", "'pre' lactate value",
                    "VO2 integral above c, full protocol (kJ)",
                    "Fully corrected total / VO2 integral (%)"),
      Value = c(sprintf("%.3f ± %.3f", r$rer_mean, r$rer_sd), sprintf("%.3f", r$ce),
                paste0(r$ce_source, if (isTRUE(r$ce_clamped)) " (RER outside table range: limit used)" else ""),
                sprintf("%.0f", r$c_v * 60 * 1000), sprintf("%.2f", r$c_v * 60 * 1000 / r$bw),
                if (isTRUE(r$c_fixed)) "fixed by user (not fitted)" else "fitted (asymptote)",
                if (isTRUE(r$c_fixed) && is.finite(r$c_fit_ref))
                  sprintf("%.2f (fixed value is %+.1f%% from it)", r$c_fit_ref * 60000 / r$bw,
                          100 * (r$c_v / r$c_fit_ref - 1))
                else "-",
                r$vo2_type, sprintf("%.3f", r$r2_vo2),
                sprintf("%.4f", r$lambda), sprintf("%.2f", r$half_life),
                if (is.na(r$r2_lac)) "n/a (fixed)" else sprintf("%.3f", r$r2_lac),
                if (r$lambda_mode == "fixed") "fixed half-life (assumption)" else "fitted to post-peak samples",
                if (r$pre_assumed) "not measured: set equal to Baseline" else "measured",
                sprintf("%.1f", r$vo2_integral_kj),
                sprintf("%.1f", r$variants$Total[1] / r$vo2_integral_kj * 100))
    )
  }, striped = TRUE, hover = TRUE, spacing = "s", width = "100%")

  output$lactate_compare_table <- renderTable({
    r <- results()
    tibble(
      Method = c("Elimination-corrected", "Conventional (peak - pre)"),
      `Delta La (mmol/L)` = sprintf("%.2f", c(r$delta_la_corrected, r$delta_la_conventional)),
      `Energy (kJ)` = sprintf("%.1f", c(r$lactic_energy, r$lactic_energy_conv))
    )
  }, striped = TRUE, hover = TRUE, spacing = "s", width = "100%")

  output$lambda_sens_table <- renderTable({
    r <- results()
    r$sens_df %>% transmute(
      Assumption,
      `Half-life (min)` = ifelse(is.na(half_life), "-", sprintf("%.1f", half_life)),
      `Delta La (mmol/L)` = sprintf("%.2f", dLa),
      `WLa (kJ)` = sprintf("%.1f", WLa),
      `WLa share (%)` = sprintf("%.1f", share)
    )
  }, striped = TRUE, hover = TRUE, spacing = "s", width = "100%")

  output$vo2_fit_info <- renderPrint({
    r <- results()
    cat("Fit type:", r$vo2_type, "\n")
    cat("R^2:", round(r$r2_vo2, 3), "\n")
    cat("Baseline (c):", round(r$c_v * 60, 4), "L/min\n")
    cat("Mean RER (Work phases):", round(r$rer_mean, 3), "\n")
    cat("Caloric equivalent (CE):", round(r$ce, 3), "kJ/L O2 (", r$ce_source, ")\n")
    cat("Rounds detected:", r$n_rounds, " | Rests detected:", r$n_rests, "\n")
  })

  output$lactate_fit_info <- renderPrint({
    r <- results()
    if (r$lambda_mode == "fixed") {
      cat("Lambda FIXED by assumption (no fit)\n")
    } else {
      cat("R^2:", round(r$r2_lac, 3), "\n")
      cat("Post-peak samples used in fit:", nrow(r$fit_lac_df), "\n")
    }
    cat("Lambda:", round(r$lambda, 4), "/min\n")
    cat("Half-life:", round(r$half_life, 2), "min\n")
  })

  # ---- Plots (interactive, plotly) ----
  output$vo2_full_plot          <- renderPlotly(plot_vo2_full(results()))
  output$vo2_plot               <- renderPlotly(plot_epoc(results()))
  output$lactate_plot           <- renderPlotly(plot_lactate_fit(results()))
  output$lactate_correction_plot <- renderPlotly(plot_lactate_correction(results()))
}

shinyApp(ui, server)

