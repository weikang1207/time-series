###############################################################################
# Supplement S1: Climate and fish recruitment in time and frequency (P03)
# Author: Wei Kang
#
# Standalone analysis accompanying P03_report_revised.tex.
# Dependency: astsa plus base/recommended R. No saved workspace is required.
#
# Usage:
#   Save P03_supplement.R beside P03_soi_rec.Rproj, open the project, then run:
#     source("P03_supplement.R")
#   Alternatively:
#     Rscript P03_supplement.R
#
# Paths are resolved relative to this script, or the working directory when
# commands are executed interactively. No personal absolute paths are used.
#
# Report figures (exact filenames used in the submitted LaTeX source):
#   figures/additional/a_data_overview.png
#   figures/additional/b_ccf_months_panel.png
#   figures/additional/b_input_prewhitening.png
#   figures/additional/c_frequency_evidence.png
#   figures/additional/d_common_sample_diagnostics.png
#
# Numerical CSV files, five LaTeX tables, analysis settings, and software
# versions are written to tables/. Existing files with these names are
# regenerated only when this script is run.
#
# The analysis is retrospective and observational. Coefficients, coherence,
# and lagged correlations are interpreted as associations, not causal effects.
###############################################################################

local({
  if (!requireNamespace("astsa", quietly = TRUE)) {
    stop("Package astsa is required. Install it, then rerun this supplement.")
  }
  set.seed(2026)
  # source() records its filename in an evaluation frame. Rscript supplies
  # --file=. Interactive execution falls back to the RStudio project directory.
  source_files <- vapply(sys.frames(), function(frame) {
    file <- frame$ofile
    if (is.character(file) && length(file) == 1L) file else ""
  }, character(1))
  source_files <- source_files[nzchar(source_files)]
  command_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  script_file <- if (length(source_files)) {
    tail(source_files, 1L)
  } else if (length(command_file)) {
    sub("^--file=", "", command_file[1])
  } else {
    character(0)
  }
  project_dir <- if (length(script_file) && file.exists(script_file)) {
    dirname(normalizePath(script_file, winslash = "/", mustWork = TRUE))
  } else {
    normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  }
  fig_dir <- file.path(project_dir, "figures", "additional")
  table_dir <- file.path(project_dir, "tables")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  utils::data(list = c("soi", "rec"), package = "astsa", envir = environment())

  # Analysis choices fixed before comparing the results below.
  leads <- 0:12
  ar_max <- 15L
  smooth_m <- c(4L, 9L)
  climate_lag <- 5L  # fixed after the full-record time-domain analysis
  lb_h <- c(24L, 36L, 48L)
  blue <- "#0072B2"; orange <- "#D55E00"
  colors <- c(blue, orange)
  sample_names <- c("Full", "Drop first 10%", "Drop last 10%")
  sample_tex <- c("Full", "Drop first 10\\%", "Drop last 10\\%")

  # (a) Inspect exact astsa objects before any transformation.
  aligned <- stats::ts.intersect(SOI = soi, Recruitment = rec)
  s <- aligned[, "SOI"]; r <- aligned[, "Recruitment"]
  stopifnot(stats::frequency(s) == 12, !anyNA(aligned), length(s) > 100)
  if (any(!is.finite(aligned))) stop("Nonfinite observations require inspection.")
  audit <- data.frame(
    Series = c("SOI", "Recruitment"), N = c(length(s), length(r)),
    Start = c(stats::start(s)[1], stats::start(r)[1]),
    Start_month = c(stats::start(s)[2], stats::start(r)[2]),
    End = c(stats::end(s)[1], stats::end(r)[1]),
    End_month = c(stats::end(s)[2], stats::end(r)[2]),
    Frequency = c(stats::frequency(s), stats::frequency(r)),
    Missing = c(sum(is.na(s)), sum(is.na(r))),
    Minimum = c(min(s), min(r)), Maximum = c(max(s), max(r)),
    Strictly_positive = c(all(s > 0), all(r > 0)))
  utils::write.csv(audit, file.path(table_dir, "data_audit.csv"), row.names = FALSE)

  # Positive k denotes cor(SOI_t, Rec_{t+k}). Overlap-specific Pearson
  # correlations are used in the numerical tables. Standard CCF ordinates are
  # also exported separately because their normalization is slightly different.
  lead_pearson <- function(a, b) {
    a <- as.numeric(a); b <- as.numeric(b); n <- length(a)
    vapply(leads, function(k) {
      ii <- seq_len(n - k)
      stats::cor(a[ii], b[ii + k], use = "complete.obs")
    }, numeric(1))
  }
  lead_ccf <- function(a, b) {
    a <- as.numeric(a); b <- as.numeric(b)
    ok <- is.finite(a) & is.finite(b)
    fit <- stats::ccf(a[ok], b[ok], lag.max = max(leads), plot = FALSE)
    as.numeric(fit$acf)[match(-leads, as.numeric(fit$lag))]
  }
  prewhiten <- function(a, b) {
    av <- as.numeric(a); bv <- as.numeric(b)
    input_fit <- stats::ar(av, aic = TRUE, order.max = ar_max,
                            method = "yule-walker")
    filt <- c(1, -input_fit$ar)
    list(order = length(input_fit$ar), coefficients = input_fit$ar,
         input = as.numeric(stats::filter(av - input_fit$x.mean, filt, sides = 1)),
         output = as.numeric(stats::filter(bv - mean(bv), filt, sides = 1)))
  }
  ljung_p <- function(e, h, fitdf) {
    e <- as.numeric(e); e <- e[is.finite(e)]
    if (h <= fitdf || h >= length(e)) return(NA_real_)
    unname(stats::Box.test(e, lag = h, type = "Ljung-Box", fitdf = fitdf)$p.value)
  }
  spectrum_pair <- function(a, b, m) {
    astsa::mvspec(cbind(SOI = a, Recruitment = b),
      kernel = stats::kernel("daniell", m),
      taper = 0, pad = 0, fast = TRUE, demean = FALSE, detrend = TRUE,
      plot = FALSE)
  }
  fit_models <- function(a, b) {
    dat <- stats::ts.intersect(Rec = b, Rec_L1 = stats::lag(b, -1),
                               SOI_L5 = stats::lag(a, -climate_lag))
    yy <- as.numeric(dat[, "Rec"])
    xr <- as.matrix(dat[, c("Rec_L1", "SOI_L5")])
    fits <- list(
      # Dependence-only benchmark: recruitment itself follows AR(2).
      baseline = stats::arima(yy, order = c(2, 0, 0), method = "ML"),
      # Dynamic regression with rec lag 1 and SOI lag 5; ERRORS follow AR(1).
      # 'Dynamic regression' is a model class, not a synonym for AR(1).
      climate = stats::arima(yy, order = c(1, 0, 0), xreg = xr, method = "ML"))
    if (any(vapply(fits, function(f) f$code != 0, logical(1)))) {
      warning("A model did not converge; inspect results before interpreting them.")
    }
    list(models = fits, N = length(yy), time = as.numeric(stats::time(dat)))
  }

  # (b) Verify rather than assume R's lag sign; no random simulation is needed.
  artificial_input <- sin(seq_len(600)^2)
  delayed_output <- c(rep(0, 5), artificial_input[1:595])
  sign_check <- stats::ccf(artificial_input, delayed_output,
                            lag.max = 12, plot = FALSE)
  checked_lag <- as.numeric(sign_check$lag[which.max(sign_check$acf)])
  stopifnot(checked_lag == -5)
  cat("Lag check passed: ccf(input, delayed output) peaks at -5.\n")

  n <- length(s); trim <- round(0.10 * n); tt <- stats::time(s)
  samples <- list(
    list(s = s, r = r),
    list(s = stats::window(s, start = tt[trim + 1]),
         r = stats::window(r, start = tt[trim + 1])),
    list(s = stats::window(s, end = tt[n - trim]),
         r = stats::window(r, end = tt[n - trim])))
  results <- lapply(samples, function(d) {
    pw <- prewhiten(d$s, d$r)
    list(s = d$s, r = d$r, pw = pw,
         raw = lead_pearson(d$s, d$r),
         pre = lead_pearson(pw$input, pw$output),
         raw_ccf = lead_ccf(d$s, d$r),
         pre_ccf = lead_ccf(pw$input, pw$output),
         spectra = lapply(smooth_m, function(m) spectrum_pair(d$s, d$r, m)),
         regression = fit_models(d$s, d$r))
  })
  full <- results[[1]]

  # Full-precision numerical evidence for the report and sensitivity analysis.
  whitening_checks <- do.call(rbind, lapply(seq_along(results), function(i) {
    pw <- results[[i]]$pw
    data.frame(Sample = sample_names[i], AR_order = pw$order,
               Lag_months = lb_h,
               Approx_LB_p = vapply(lb_h, function(h) {
                 ljung_p(pw$input, h, pw$order)
               }, numeric(1)))
  }))
  lag_results <- do.call(rbind, lapply(seq_along(results), function(i) {
    a <- results[[i]]
    data.frame(Sample = sample_names[i], SOI_leads_months = leads,
               Raw_Pearson = a$raw, Prewhitened_Pearson = a$pre,
               Raw_CCF = a$raw_ccf, Prewhitened_CCF = a$pre_ccf)
  }))
  model_results <- do.call(rbind, lapply(seq_along(results), function(i) {
    rg <- results[[i]]$regression
    do.call(rbind, lapply(names(rg$models), function(which_model) {
      fit <- rg$models[[which_model]]
      has_soi <- "SOI_L5" %in% names(fit$coef)
      beta <- if (has_soi) unname(fit$coef["SOI_L5"]) else NA_real_
      se <- if (has_soi) sqrt(fit$var.coef["SOI_L5", "SOI_L5"]) else NA_real_
      # Conventional ARMA-error-only adjustment. These are approximate
      # diagnostics for dynamic regression, not exact inferential tests.
      df <- sum(fit$arma[1:2])
      data.frame(Sample = sample_names[i], Model = which_model,
        Model_description = if (has_soi) "SOI regression with AR(1) errors" else "Recruitment-only AR(2)",
        N = rg$N,
        Converged = fit$code == 0, SOI_beta = beta, SOI_SE = se,
        SOI_low = beta - 1.96 * se, SOI_high = beta + 1.96 * se,
        Innovation_variance = fit$sigma2, AIC = stats::AIC(fit), BIC = stats::BIC(fit),
        LB_fitdf = df, LB_p24 = ljung_p(stats::residuals(fit), 24, df),
        LB_p36 = ljung_p(stats::residuals(fit), 36, df))
    }))
  }))
  coefficient_results <- do.call(rbind, lapply(seq_along(results), function(i) {
    rg <- results[[i]]$regression
    do.call(rbind, lapply(names(rg$models), function(nm) {
      fit <- rg$models[[nm]]
      data.frame(Sample = sample_names[i], Model = nm, Term = names(fit$coef),
                 Estimate = unname(fit$coef), SE = sqrt(diag(fit$var.coef)))
    }))
  }))
  spectral_results <- do.call(rbind, lapply(seq_along(results), function(i) {
    a <- results[[i]]
    do.call(rbind, lapply(seq_along(smooth_m), function(j) {
      sp <- a$spectra[[j]]
      ia <- which.min(abs(sp$freq - 1)); il <- which.min(abs(sp$freq - 0.25))
      data.frame(Sample = sample_names[i], N = length(a$s),
        SOI_AR_order = a$pw$order, L = 2 * smooth_m[j] + 1,
        Annual_frequency = sp$freq[ia], Annual_coherence = as.numeric(sp$coh)[ia],
        Low_frequency = sp$freq[il], Low_period_years = 1 / sp$freq[il],
        Low_coherence = as.numeric(sp$coh)[il],
        Bandwidth = sp$bandwidth, Spectral_df = sp$df)
    }))
  }))
  time_sensitivity <- do.call(rbind, lapply(seq_along(results), function(i) {
    a <- results[[i]]; ir <- which.max(abs(a$raw)); ip <- which.max(abs(a$pre))
    cm <- model_results[model_results$Sample == sample_names[i] &
                          model_results$Model == "climate", ]
    data.frame(Sample = sample_names[i], N = length(a$s),
      Raw_peak_months = leads[ir], Raw_peak_cor = a$raw[ir],
      PW_peak_months = leads[ip], PW_peak_cor = a$pre[ip],
      PW_cor_at_5 = a$pre[climate_lag + 1], SOI_beta = cm$SOI_beta,
      SOI_SE = cm$SOI_SE, LB_p24 = cm$LB_p24, LB_p36 = cm$LB_p36)
  }))
  exports <- list(input_prewhitening = whitening_checks, all_lag_results = lag_results,
                  model_comparison = model_results, model_coefficients = coefficient_results,
                  spectral_sensitivity = spectral_results, time_sensitivity = time_sensitivity)
  for (nm in names(exports)) {
    utils::write.csv(exports[[nm]], file.path(table_dir, paste0(nm, ".csv")), row.names = FALSE)
  }

  # Exactly five report figures. Physical sizes and enlarged text are chosen
  # for reproduction at the report's full text width, not console screenshots.
  save_figure <- function(filename, width, height, draw) {
    grDevices::png(file.path(fig_dir, filename), width = width, height = height,
                   units = "in", res = 240, pointsize = 12)
    on.exit(grDevices::dev.off(), add = TRUE)
    graphics::par(cex = 1.05, cex.axis = 0.95, cex.lab = 1.0, cex.main = 1.02)
    draw()
  }
  nonzero_acf <- function(e) {
    e <- as.numeric(e); e <- e[is.finite(e)]
    list(values = as.numeric(stats::acf(e, lag.max = 48, plot = FALSE)$acf)[-1],
         reference = 1.96 / sqrt(length(e)))
  }
  draw_acf <- function(ac, title, ylim = NULL) {
    if (is.null(ylim)) ylim <- range(c(0, ac$values, -ac$reference, ac$reference)) + c(-0.02, 0.02)
    graphics::plot(seq_along(ac$values), ac$values, type = "h", lwd = 1.2,
      ylim = ylim, xaxt = "n", xlab = "Lag (months)", ylab = "ACF", main = title)
    graphics::axis(1, at = seq(0, 48, 12))
    graphics::abline(h = 0, col = "grey50")
    graphics::abline(h = c(-ac$reference, ac$reference), lty = 2, col = blue)
  }

  save_figure("a_data_overview.png", 8.5, 6.1, function() {
    graphics::par(mfrow = c(2, 2), mar = c(4.2, 4.3, 2.5, 1))
    t <- as.numeric(stats::time(aligned))
    for (j in 1:2) {
      y <- as.numeric(aligned[, j])
      graphics::plot(t, y, type = "l", col = colors[j], xlab = "Year",
        ylab = paste(colnames(aligned)[j], "index"),
        main = paste0("(", letters[j], ") ", colnames(aligned)[j]))
      graphics::lines(t, stats::fitted(stats::lm(y ~ t)), lty = 2, col = "grey35")
    }
    for (j in 1:2) {
      stats::acf(as.numeric(aligned[, j]), lag.max = 48, xaxt = "n",
        xlab = "Lag (months)", main = paste0("(", letters[j + 2], ") ", colnames(aligned)[j], " ACF"))
      graphics::axis(1, at = seq(0, 48, 12))
      graphics::abline(v = seq(12, 48, 12), col = "grey80", lty = 3)
    }
  })

  save_figure("b_ccf_months_panel.png", 8.5, 3.35, function() {
    graphics::par(mfrow = c(1, 2), mar = c(4.3, 4.3, 2.5, 1))
    values <- list(full$raw_ccf, full$pre_ccf)
    yl <- range(c(0, unlist(values))) + c(-0.05, 0.05)
    for (j in 1:2) {
      graphics::plot(leads, values[[j]], type = "h", lwd = 2, ylim = yl,
        xaxt = "n", xlab = "Months SOI leads recruitment", ylab = "Cross-correlation",
        main = c("(a) Raw CCF", "(b) Prewhitened CCF")[j])
      graphics::axis(1, at = seq(0, 12, 2))
      graphics::points(leads, values[[j]], pch = 16, cex = 0.6)
      graphics::abline(h = 0, col = "grey50")
    }
  })

  # Figure 3 retains the existing three-row input diagnostic layout.
  save_figure("b_input_prewhitening.png", 8.5, 6.91, function() {
    graphics::par(mfrow = c(3, 1), mar = c(4, 4, 3, 1))
    valid <- is.finite(full$pw$input)
    e <- full$pw$input[valid]
    t <- as.numeric(stats::time(s))[valid]
    graphics::plot(t, e, type = "l", xlab = "Year", ylab = "Filtered SOI",
      main = sprintf("Input prewhitening: AIC-selected AR(%d)", full$pw$order))
    graphics::abline(h = 0, col = "grey60")
    stats::acf(e, lag.max = 48, xlab = "Lag (months)", main = "ACF of filtered SOI")
    check <- whitening_checks[whitening_checks$Sample == "Full", ]
    graphics::plot(check$Lag_months, check$Approx_LB_p, type = "b", pch = 16,
      ylim = c(0, 1), xlab = "Ljung-Box lag (months)", ylab = "Approximate p-value",
      main = sprintf("Input residual check; fitdf = %d", full$pw$order))
    graphics::abline(h = 0.05, lty = 2, col = orange)
  })

  save_figure("c_frequency_evidence.png", 8.5, 6.3, function() {
    graphics::par(mfrow = c(2, 2), mar = c(4.3, 4.4, 2.5, 1))
    key <- c("L = 9", "L = 19")
    for (j in 1:2) {
      y <- unlist(lapply(full$spectra, function(sp) sp$spec[, j]))
      yl <- range(y[is.finite(y) & y > 0])
      graphics::plot(NA, xlim = c(0, 6), ylim = yl, log = "y",
        xlab = "Frequency (cycles/year)", ylab = "Spectral density (log scale)",
        main = paste0("(", letters[j], ") ", colnames(aligned)[j], " spectrum"))
      for (k in 1:2) {
        sp <- full$spectra[[k]]
        graphics::lines(sp$freq, sp$spec[, j], col = colors[k], lty = k, lwd = 1.5)
      }
      graphics::abline(v = c(0.25, 1), col = "grey65", lty = 3)
      graphics::legend("topright", key, col = colors, lty = 1:2, lwd = 1.5, bty = "n", cex = 0.85)
    }
    for (zoom in c(FALSE, TRUE)) {
      graphics::plot(NA, xlim = if (zoom) c(0, 1.5) else c(0, 6), ylim = c(0, 1),
        xlab = "Frequency (cycles/year)", ylab = "Squared coherence",
        main = if (zoom) "(d) Lower-frequency detail" else "(c) Full-range coherence")
      for (k in 1:2) {
        sp <- full$spectra[[k]]
        graphics::lines(sp$freq, as.numeric(sp$coh), col = colors[k], lty = k, lwd = 1.5)
      }
      graphics::abline(v = c(0.25, 1), col = "grey65", lty = 3)
      graphics::legend("topright", key, col = colors, lty = 1:2, lwd = 1.5, bty = "n", cex = 0.85)
    }
  })

  # Figure 5 retains the existing common-sample, four-row/two-column layout.
  # AR(1) identifies the climate regression's error structure; AR(2) identifies
  # the recruitment-only benchmark. These are distinct candidate models.
  save_figure("d_common_sample_diagnostics.png", 8.5, 9.44, function() {
    graphics::par(mfrow = c(4, 2), mar = c(4, 4, 3, 1))
    fits <- full$regression$models
    z <- lapply(fits, function(f) as.numeric(stats::residuals(f)) / sqrt(f$sigma2))
    titles <- c("Recruitment-only AR(2)", "Rec lag 1 + SOI lag 5; AR(1) errors")
    common_ylim <- range(unlist(z), finite = TRUE)
    for (j in 1:2) {
      graphics::plot(full$regression$time, z[[j]], type = "l", ylim = common_ylim,
        xlab = "Year", ylab = "Standardized innovation", main = titles[j])
      graphics::abline(h = 0, col = "grey60")
    }
    ac <- lapply(z, nonzero_acf)
    ac_ylim <- range(c(unlist(lapply(ac, function(a) a$values)),
      vapply(ac, function(a) a$reference, numeric(1)),
      -vapply(ac, function(a) a$reference, numeric(1)))) + c(-0.02, 0.02)
    for (j in 1:2) draw_acf(ac[[j]], "Residual ACF", ac_ylim)
    for (j in 1:2) {
      stats::qqnorm(z[[j]], pch = 1, cex = 0.6, main = "Normal Q-Q plot")
      stats::qqline(z[[j]], col = blue, lwd = 1.2)
    }
    for (j in 1:2) {
      df <- sum(fits[[j]]$arma[1:2])
      h <- 4:36
      p <- vapply(h, function(k) ljung_p(z[[j]], k, df), numeric(1))
      graphics::plot(h, p, type = "b", pch = 16, cex = 0.5, ylim = c(0, 1),
        xlab = "Ljung-Box lag (months)", ylab = "Approximate p-value",
        main = sprintf("Ljung-Box: ARMA-error fitdf = %d", df))
      graphics::abline(h = 0.05, lty = 2, col = orange)
    }
  })

  # Generate native LaTeX tabulars as well as CSVs. The report uses these
  # automatically if present; numerical fallbacks are retained in its source.
  num <- function(x, d = 3) formatC(x, digits = d, format = "f")
  mathnum <- function(x, d = 3) paste0("$", num(x, d), "$")
  ptex <- function(x) {
    if (!is.finite(x)) return("---")
    if (x <= 0) return("$<10^{-16}$")
    if (x >= 0.0001) return(num(x, 5))
    exponent <- floor(log10(x))
    paste0("$", num(x / 10^exponent, 2), "\\times10^{", exponent, "}$")
  }
  write_tabular <- function(filename, header, rows, alignment) {
    body <- apply(as.matrix(rows), 1, function(row) paste(row, collapse = " & "))
    lines <- c(paste0("\\begin{tabular}{", alignment, "}"), "\\toprule",
      paste0(paste(header, collapse = " & "), "\\\\"), "\\midrule",
      paste0(body, "\\\\"), "\\bottomrule", "\\end{tabular}")
    writeLines(lines, file.path(table_dir, filename))
  }
  ccf_rows <- do.call(rbind, lapply(1:7, function(i) {
    left <- c(leads[i], mathnum(full$raw[i]), mathnum(full$pre[i]))
    j <- i + 7
    right <- if (j <= length(leads)) c(leads[j], mathnum(full$raw[j]), mathnum(full$pre[j])) else rep("", 3)
    c(left, right)
  }))
  write_tabular("table01_ccf.tex",
    rep(c("Lead (months)", "Raw", "Prewhitened"), 2), ccf_rows, "rrr@{\\qquad}rrr")

  sp_full <- spectral_results[spectral_results$Sample == "Full", ]
  smoothing_rows <- cbind(paste0("Daniell(", smooth_m, ")"), sp_full$L,
    num(sp_full$Spectral_df, 2), num(sp_full$Bandwidth),
    num(sp_full$Annual_coherence), num(sp_full$Low_coherence))
  write_tabular("table02_smoothing.tex",
    c("Kernel", "$L$", "df", "Bandwidth", "$f=1$", "$f=0.25$"), smoothing_rows, "lrrrrr")

  mr <- model_results[model_results$Sample == "Full", ]
  model_rows <- rbind(c("Response observations", mr$N),
    c("Innovation variance", num(mr$Innovation_variance)),
    c("Total AIC", num(mr$AIC)), c("BIC", num(mr$BIC)),
    c("Ljung--Box $p$, 24 months", vapply(mr$LB_p24, ptex, character(1))),
    c("Ljung--Box $p$, 36 months", vapply(mr$LB_p36, ptex, character(1))))
  write_tabular("table03_models.tex",
    c("Measure", "Recruitment-only AR(2)",
      "\\shortstack{SOI regression\\\\with AR(1) errors}"), model_rows, "lrr")

  robust_rows <- cbind(sample_tex,
    paste0(time_sensitivity$Raw_peak_months, " (", mathnum(time_sensitivity$Raw_peak_cor), ")"),
    paste0(time_sensitivity$PW_peak_months, " (", mathnum(time_sensitivity$PW_peak_cor), ")"),
    paste0(mathnum(time_sensitivity$SOI_beta), " (", num(time_sensitivity$SOI_SE), ")"))
  write_tabular("table04_time_sensitivity.tex",
    c("Sample", "\\shortstack{Raw peak\\\\month ($r$)}",
      "\\shortstack{Prewhitened peak\\\\month ($r$)}", "\\shortstack{SOI coefficient\\\\(SE)}"),
    robust_rows, "lrrr")

  idx <- order(spectral_results$L, match(spectral_results$Sample, sample_names))
  ss <- spectral_results[idx, ]
  freq_rows <- cbind(sample_tex[match(ss$Sample, sample_names)], ss$L,
    num(ss$Annual_coherence), num(ss$Low_coherence), num(ss$Bandwidth))
  write_tabular("table05_frequency_sensitivity.tex",
    c("Sample", "$L$", "Annual coherence", "Four-year coherence", "Bandwidth"), freq_rows, "lrrrr")

  settings <- c(
    "Data: exact astsa::soi and astsa::rec, aligned by common ts times.",
    "Level series for CCF/regression; no log, differencing or seasonal adjustment.",
    "Input prewhitening: AR selected by AIC, Yule-Walker, order.max=15.",
    "The same AR polynomial is applied to both centered series.",
    "Climate leads: prespecified 0:12 months; R CCF sign verified at -5.",
    "Daniell m=4 and m=9; taper=0, pad=0, fast=TRUE, demean=FALSE, detrend=TRUE.",
    "Regression: rec lag 1 + SOI lag 5; AR(1) errors; stats::arima method=ML.",
    "Benchmark: rec-only AR(2), identical response rows within each sample.",
    "Ljung-Box regression diagnostics: fitdf=p+q for ARMA errors; approximate.",
    "Endpoint trims: separately remove round(0.10*n) months at each end.",
    "Smoothing sensitivity uses fixed kernel lengths, not fixed physical bandwidths.",
    "Wald intervals are exploratory and conditional on selected lag/model.",
    "No forecast holdout, causal inference, phase analysis or random resampling.",
    "Seed: 2026. All report graphics and tables generated by P03_supplement.R.")
  writeLines(settings, file.path(table_dir, "analysis_settings.txt"))
  utils::capture.output(utils::sessionInfo(), file = file.path(table_dir, "session_info.txt"))
  cat("\nData audit:\n"); print(audit)
  cat("\nInput prewhitening diagnostics:\n"); print(whitening_checks)
  cat("\nCommon-sample model comparisons (standard total AIC):\n"); print(model_results)
  cat("\nTime-domain endpoint sensitivity:\n"); print(time_sensitivity)
  cat("\nFrequency-domain endpoint sensitivity:\n"); print(spectral_results)
  cat("\nReport figures:", normalizePath(fig_dir, winslash = "/"), "\n")
  cat("Tables and reproducibility records:", normalizePath(table_dir, winslash = "/"), "\n")
  cat("Done. The figure filenames match P03_report_revised.tex.\n")
})
