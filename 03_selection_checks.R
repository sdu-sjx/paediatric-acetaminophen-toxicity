# Additional selection checks, separate from the reported fits.
# Source 02_sarima.R first. None of these functions overwrites a final order.
candidate_order_label <- function(p, d, q, P, D, Q, period = 12) {
  sprintf("ARIMA(%s,%s,%s)(%s,%s,%s)[%s]", p, d, q, P, D, Q, period)
}

# A fitting error excludes the trial rather than terminating the grid.
trial_fit <- function(...) tryCatch(fit_sarima_from_spec(...), error = function(e) NULL)

# Initial adolescent search, not the rule for all age or sex strata.
# Take up to eight d=0, D=1 fits by BIC. Within two BIC units of the
# minimum, add the ranks for BIC, 6- and 12-month holdout RMSE and
# half the complexity rank. A diagnostic-limited fallback is labelled.
# NIS ages 10-12 later used separate transformed specifications: Box-Cox
# (0.25) per resident and log1p per admission. Do not rank across scales.
age_shortlist <- function(baseline) {
  check_rates(baseline, study_dates[pre])
  y <- ts(baseline$rate, start = c(2016,1), frequency = 12)
  infer_include_mean <- function(f) any(c("intercept","mean") %in% names(coef(f)))
  infer_include_drift <- function(f) "drift" %in% names(coef(f))
  candidate_grid <- function(y) {
    grid <- expand.grid(
      p = 0:4, q = 0:4, P = 0:2, Q = 0:2, drift = c(FALSE, TRUE),
      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )
    grid <- grid[grid$p + grid$q <= 4 & grid$P + grid$Q <= 2, , drop = FALSE]
    grid$d <- 0L
    grid$D <- 1L
    grid$include_mean <- FALSE
    grid$period <- 12L
    grid$source <- "expanded_D1_grid"

    auto <- tryCatch(
      forecast::auto.arima(
        y, seasonal = TRUE, stepwise = FALSE, approximation = FALSE,
        allowdrift = TRUE, allowmean = TRUE, max.p = 4, max.q = 4, max.P = 2, max.Q = 2
      ),
      error = function(e) NULL
    )
    if (!is.null(auto)) {
      ord <- forecast::arimaorder(auto)
      if (length(ord) == 3L) ord <- c(ord, 0, 0, 0)
      auto_row <- data.frame(
        p = as.integer(ord[1]), d = as.integer(ord[2]), q = as.integer(ord[3]),
        P = as.integer(ord[4]), D = as.integer(ord[5]), Q = as.integer(ord[6]),
        drift = infer_include_drift(auto), include_mean = infer_include_mean(auto),
        period = 12L, source = "auto_arima", stringsAsFactors = FALSE
      )
      grid <- rbind(grid, auto_row)
    }
    grid$key <- with(grid, paste(p, d, q, P, D, Q, drift, include_mean, sep = "_"))
    grid <- grid[!duplicated(grid$key), , drop = FALSE]
    grid$candidate_id <- with(
      grid,
      sprintf("p%sd%sq%s_P%sD%sQ%s_drift%s_mean%s", p, d, q, P, D, Q, as.integer(drift), as.integer(include_mean))
    )
    grid$model_order <- with(grid, candidate_order_label(p, d, q, P, D, Q, 12))
    grid$model_order[grid$drift] <- paste(grid$model_order[grid$drift], "+ drift")
    grid$model_order[grid$include_mean] <- paste(grid$model_order[grid$include_mean], "+ mean")
    grid$complexity <- with(grid, p + q + P + Q + as.integer(drift) + as.integer(include_mean))
    grid
  }

  coef_flags <- function(fit) {
    coefs <- tryCatch(stats::coef(fit), error = function(e) numeric(0))
    nm <- names(coefs)
    arima <- grepl("^(ar|ma|sar|sma)", nm, ignore.case = TRUE)
    list(
      boundary = any(abs(coefs[arima]) >= 0.99, na.rm = TRUE),
      max_abs = if (any(arima)) max(abs(coefs[arima]), na.rm = TRUE) else NA_real_
    )
  }

  quick_diagnostics <- function(y, fit) {
    fitted <- as.numeric(stats::fitted(fit))
    rmse <- sqrt(mean((as.numeric(y) - fitted)^2, na.rm = TRUE))
    list(
      q12_p = toxicity_lb(fit, 12L),
      q24_p = toxicity_lb(fit, 24L),
      rmse = rmse,
      nrmse_pct = rmse / mean(as.numeric(y), na.rm = TRUE) * 100
    )
  }

  forecast_fit <- function(fit, y, h, bootstrap = FALSE) {
    future_xreg <- NULL
    if (!is.null(fit$xreg) && NCOL(fit$xreg) == 1L) {
      future_xreg <- matrix(seq(length(y) + 1, length(y) + h), ncol = 1, dimnames = list(NULL, colnames(fit$xreg)))
    }
    args <- list(object = fit, h = h, level = 95, bootstrap = FALSE)
    if (!is.null(future_xreg)) args$xreg <- future_xreg
    fc <- tryCatch(do.call(forecast::forecast, args), error = function(e) NULL)
    fc
  }
  evaluate_candidate <- function(spec, y, dates, h) {
    fit <- trial_fit(
      y, c(spec$p, spec$d, spec$q), c(spec$P, spec$D, spec$Q),
      spec$period, spec$drift, spec$include_mean
    )
    empty <- data.frame(
      candidate_id = spec$candidate_id, model_order = spec$model_order, source = spec$source,
      p = spec$p, d = spec$d, q = spec$q, P = spec$P, D = spec$D, Q = spec$Q,
      include_drift = spec$drift, include_mean = spec$include_mean, complexity = spec$complexity,
      fit_status = "FAILED", aic = NA_real_, bic = NA_real_, q12_p = NA_real_, q24_p = NA_real_, cusum_p = NA_real_,
      rmse = NA_real_, nrmse_pct = NA_real_, coef_boundary = NA, max_abs_arima_coef = NA_real_,
      forecast_ok = FALSE, eligible = FALSE, stringsAsFactors = FALSE
    )
    if (is.null(fit)) return(empty)
    diag <- quick_diagnostics(y, fit)
    flags <- coef_flags(fit)
    fc <- forecast_fit(fit, y, h, bootstrap = FALSE)
    forecast_ok <- !is.null(fc) && all(is.finite(as.numeric(fc$mean))) && all(as.numeric(fc$mean) >= 0)
    eligible <- forecast_ok && !flags$boundary && !is.na(diag$q12_p) && !is.na(diag$q24_p) &&
      diag$q12_p > 0.05 && diag$q24_p > 0.05
    data.frame(
      candidate_id = spec$candidate_id, model_order = spec$model_order, source = spec$source,
      p = spec$p, d = spec$d, q = spec$q, P = spec$P, D = spec$D, Q = spec$Q,
      include_drift = spec$drift, include_mean = spec$include_mean, complexity = spec$complexity,
      fit_status = "OK", aic = AIC(fit), bic = BIC(fit), q12_p = diag$q12_p, q24_p = diag$q24_p,
      rmse = diag$rmse, nrmse_pct = diag$nrmse_pct, cusum_p = NA_real_, coef_boundary = flags$boundary,
      max_abs_arima_coef = flags$max_abs, forecast_ok = forecast_ok, eligible = eligible,
      stringsAsFactors = FALSE
    )
  }

  cv_rmse <- function(spec, y, holdout) {
    train <- y[seq_len(length(y) - holdout)]
    test <- y[(length(y) - holdout + 1):length(y)]
    fit <- trial_fit(
      train, c(spec$p, spec$d, spec$q), c(spec$P, spec$D, spec$Q),
      spec$period, spec$include_drift, spec$include_mean
    )
    if (is.null(fit)) return(NA_real_)
    fc <- forecast_fit(fit, train, holdout, bootstrap = FALSE)
    if (is.null(fc)) return(NA_real_)
    sqrt(mean((test - as.numeric(fc$mean))^2))
  }

  select_model <- function(comparison, y) {
    # An auto.arima proposal with a different d is not BIC-comparable.
    d1 <- comparison[comparison$d == 0 & comparison$D == 1 &
                     comparison$fit_status == "OK" & comparison$forecast_ok &
                     is.finite(comparison$bic), , drop = FALSE]
    eligible <- d1[d1$eligible, , drop = FALSE]
    if (nrow(eligible)) {
      pool <- eligible[order(eligible$bic, eligible$nrmse_pct, eligible$complexity), , drop = FALSE]
    } else {
      pool <- d1[!d1$coef_boundary, , drop = FALSE]
      pool <- pool[order(pool$bic, pool$nrmse_pct, pool$complexity), , drop = FALSE]
    }
    if (!nrow(pool)) stop("No usable D=1 model was fitted")
    shortlist <- head(pool, 8)
    shortlist$cv6_rmse <- vapply(seq_len(nrow(shortlist)), function(i) cv_rmse(shortlist[i, ], y, 6L), numeric(1))
    shortlist$cv12_rmse <- vapply(seq_len(nrow(shortlist)), function(i) cv_rmse(shortlist[i, ], y, 12L), numeric(1))
    min_bic <- min(shortlist$bic, na.rm = TRUE)
    close <- shortlist[shortlist$bic <= min_bic + 2, , drop = FALSE]
    if (!nrow(close)) close <- shortlist[1, , drop = FALSE]
    close$bic_rank <- rank(close$bic, ties.method = "min")
    close$cv6_rank <- rank(close$cv6_rmse, ties.method = "min", na.last = "keep")
    close$cv12_rank <- rank(close$cv12_rmse, ties.method = "min", na.last = "keep")
    close$complexity_rank <- rank(close$complexity, ties.method = "min")
    close$selection_score <- close$bic_rank + close$cv6_rank + close$cv12_rank + 0.5 * close$complexity_rank
    selected <- close[order(close$selection_score, close$bic, close$complexity), , drop = FALSE][1, , drop = FALSE]
    # Report how the choice was made, not just how the shortlist was formed.
    # With no complete pair of holdouts the original tie-break is BIC, then
    # complexity. Keep that fallback visible rather than reporting a CV win.
    reason <- if (is.finite(selected$selection_score)) "D1_combined_rank" else
      "D1_BIC_fallback_no_complete_holdouts"
    list(selected = selected, shortlist = shortlist, reason = reason,
         diagnostic_limited = !nrow(eligible), scores = close,
         bic_leader = shortlist[1, , drop = FALSE])
  }
  grid <- candidate_grid(y)
  scores <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i)
    evaluate_candidate(grid[i, ], y, baseline$date, 46L)))
  select_model(scores, y)
}

# Inspect only completed holdouts. Missing errors do not rank ahead of a
# measured error, even if the corresponding model has a lower BIC.
completed_holdouts <- function(shortlist) {
  x <- subset(shortlist, is.finite(cv12_rmse) & is.finite(cv6_rmse))
  x[with(x, order(cv12_rmse, cv6_rmse, complexity, model_order)), , drop = FALSE]
}

# NEDS ages 16-17 per all ED visits: retrospective baseline check.
# The original search recorded one eligible d=0,D=1 candidate, the
# original (0,0,5)(1,1,0)[12] with drift. Several no-drift trials then
# had a fit but no usable forecast. Retaining the training series in
# the fit allows more forecasts here. This is not evidence that those
# alternatives were compared and rejected for parsimony at the time.
# The revision uses the lowest-BIC eligible d=0, D=1 specification in
# the corrected baseline replay: (1,0,0)(1,1,0)[12] without drift.
# Rank BIC within a class; compare holdouts on the original rate scale.
check_neds_16_17 <- function(input) {
  check_rates(input, study_dates[pre])
  pre <- rep(TRUE,50L)
  requested_transforms <- "identity"
  transform_specs <- list(identity=list(forward=function(x)x,inverse=function(x)x,label="Original rate scale"))

  as_scalar <- function(x) {
    if (!length(x)) return(NA_real_)
    as.numeric(x[1])
  }

  forecast_fit <- function(fit, n_train, h) {
    future_xreg <- NULL
    if (!is.null(fit$xreg) && NCOL(fit$xreg) == 1L) {
      future_xreg <- matrix(
        seq.int(n_train + 1L, n_train + h),
        ncol = 1L,
        dimnames = list(NULL, colnames(fit$xreg))
      )
    }
    args <- list(object = fit, h = h, level = 95, bootstrap = FALSE)
    if (!is.null(future_xreg)) args$xreg <- future_xreg
    tryCatch(do.call(forecast::forecast, args), error = function(e) NULL)
  }

  make_grid <- function(d, D) {
    grid <- expand.grid(
      p = 0:5,
      q = 0:5,
      P = 0:2,
      Q = 0:2,
      trend = c("none", "drift"),
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
    grid <- grid[
      grid$p + grid$q <= 5L & grid$P + grid$Q <= 2L,
      ,
      drop = FALSE
    ]
    grid$d <- d
    grid$D <- D
    if (d == 0L && D == 0L) {
      mean_rows <- grid[grid$trend == "none", , drop = FALSE]
      mean_rows$trend <- "mean"
      grid <- rbind(grid, mean_rows)
    }
    if (d == 0L && D == 0L) grid$trend[grid$trend == "drift"] <- "linear"
    grid$include_drift <- grid$trend %in% c("drift", "linear")
    grid$include_mean <- grid$trend %in% c("mean", "linear")
    grid$key <- with(grid, paste(p, d, q, P, D, Q, trend, sep = "_"))
    grid <- grid[!duplicated(grid$key), , drop = FALSE]
    grid$model_order <- with(grid, candidate_order_label(p, d, q, P, D, Q, 12L))
    suffix <- c(none = "", drift = " + drift", mean = " + mean",
                linear = " + intercept + linear trend")
    grid$model_order <- paste0(grid$model_order, suffix[grid$trend])
    grid$complexity <- with(grid, p + q + P + Q + as.integer(include_drift) + as.integer(include_mean))
    grid
  }

  candidate_grid <- rbind(
    make_grid(d = 0L, D = 1L),
    make_grid(d = 0L, D = 0L),
    make_grid(d = 1L, D = 0L)
  )

  coefficient_boundary <- function(fit) {
    coefs <- tryCatch(stats::coef(fit), error = function(e) numeric(0))
    arma <- coefs[grepl("^(ar|ma|sar|sma)", names(coefs), ignore.case = TRUE)]
    any(abs(arma) >= 0.99, na.rm = TRUE)
  }

  diagnostics <- function(fit) {
    residuals <- as.numeric(stats::residuals(fit))
    cusum <- if (requireNamespace("strucchange", quietly = TRUE)) {
      tryCatch(strucchange::sctest(residuals ~ 1, type = "OLS-CUSUM")$p.value, error = function(e) NA_real_)
    } else {
      NA_real_
    }
    list(q12 = toxicity_lb(fit, 12L), q24 = toxicity_lb(fit, 24L), cusum = cusum)
  }

  holdout_rmse <- function(spec, y, inverse, holdout) {
    n <- length(y)
    train <- y[seq_len(n - holdout)]
    test <- inverse(as.numeric(y[(n - holdout + 1L):n]))
    fit <- trial_fit(
      train,
      order_vec = c(spec$p, spec$d, spec$q),
      seasonal_vec = c(spec$P, spec$D, spec$Q),
      period_val = 12L,
      include_drift = spec$include_drift,
      include_mean = spec$include_mean
    )
    if (!usable_fit(fit)) return(NA_real_)
    fc <- forecast_fit(fit, length(train), holdout)
    if (is.null(fc)) return(NA_real_)
    pred <- inverse(as.numeric(fc$mean))
    if (any(!is.finite(pred))) return(NA_real_)
    sqrt(mean((test - pred)^2))
  }

  score_candidate <- function(spec, y, inverse) {
    fit <- trial_fit(
      y,
      order_vec = c(spec$p, spec$d, spec$q),
      seasonal_vec = c(spec$P, spec$D, spec$Q),
      period_val = 12L,
      include_drift = spec$include_drift,
      include_mean = spec$include_mean
    )
    empty <- data.frame(
      model_order = spec$model_order,
      p = spec$p, d = spec$d, q = spec$q, P = spec$P, D = spec$D, Q = spec$Q,
      trend = spec$trend, include_drift = spec$include_drift, include_mean = spec$include_mean,
      complexity = spec$complexity, fit_status = "FAILED",
      aic = NA_real_, bic = NA_real_, nrmse_pct = NA_real_, q12_p = NA_real_,
      q24_p = NA_real_, cusum_p = NA_real_, coef_boundary = NA,
      forecast_ok = FALSE, cv6_rmse = NA_real_, cv12_rmse = NA_real_, eligible = FALSE,
      stringsAsFactors = FALSE
    )
    if (!usable_fit(fit)) {
      if (!is.null(fit)) empty$fit_status <- "INVALID"
      return(empty)
    }
    fc <- forecast_fit(fit, length(y), 46L)
    pred <- if (is.null(fc)) numeric(0) else inverse(as.numeric(fc$mean))
    fit_raw <- inverse(as.numeric(stats::fitted(fit)))
    observed_raw <- inverse(as.numeric(y))
    diag <- diagnostics(fit)
    forecast_ok <- length(pred) == 46L && all(is.finite(pred)) && all(pred >= 0)
    nrmse <- sqrt(mean((observed_raw - fit_raw)^2, na.rm = TRUE)) / mean(observed_raw, na.rm = TRUE) * 100
    eligible <- forecast_ok && !coefficient_boundary(fit) &&
      is.finite(diag$q12) && is.finite(diag$q24) && diag$q12 > 0.05 && diag$q24 > 0.05 &&
      (is.na(diag$cusum) || diag$cusum > 0.05)
    data.frame(
      model_order = spec$model_order,
      p = spec$p, d = spec$d, q = spec$q, P = spec$P, D = spec$D, Q = spec$Q,
      trend = spec$trend, include_drift = spec$include_drift, include_mean = spec$include_mean,
      complexity = spec$complexity, fit_status = "OK",
      aic = as_scalar(AIC(fit)), bic = as_scalar(BIC(fit)), nrmse_pct = nrmse, q12_p = diag$q12,
      q24_p = diag$q24, cusum_p = diag$cusum, coef_boundary = coefficient_boundary(fit),
      forecast_ok = forecast_ok,
      cv6_rmse = NA_real_,
      cv12_rmse = NA_real_,
      eligible = eligible,
      stringsAsFactors = FALSE
    )
  }

  results <- list()
  for (transform_name in requested_transforms) {
    transform_spec <- transform_specs[[transform_name]]
    y <- stats::ts(transform_spec$forward(input$rate[pre]), start = c(2016, 1), frequency = 12)
    scored <- do.call(rbind, lapply(seq_len(nrow(candidate_grid)), function(i) {
      score_candidate(candidate_grid[i, ], y, transform_spec$inverse)
    }))
    scored$transformation <- transform_name
    scored$transformation_label <- transform_spec$label
    results[[transform_name]] <- scored
  }

  comparison <- do.call(rbind, results)
  comparison <- comparison[with(comparison, order(transformation, d, D, -eligible, bic,
                                                   nrmse_pct, complexity)), , drop = FALSE]
  eligible <- subset(comparison, eligible & is.finite(bic) & is.finite(nrmse_pct))
  if (!nrow(eligible)) stop("No eligible baseline candidate.")
  groups <- with(eligible, interaction(transformation, d, D, drop = TRUE))
  shortlist <- do.call(rbind, lapply(split(eligible, groups), function(x) {
    z <- head(x[order(x$bic, x$nrmse_pct, x$complexity), , drop = FALSE], 12L)
    z$rank_within_class <- seq_len(nrow(z))
    z
  }))

  # Compute both errors on the within-class BIC shortlists before ranking.
  for (i in seq_len(nrow(shortlist))) {
    row <- shortlist[i, ]
    transform_spec <- transform_specs[[row$transformation]]
    y <- stats::ts(transform_spec$forward(input$rate[pre]), start = c(2016, 1), frequency = 12)
    shortlist$cv6_rmse[i] <- holdout_rmse(row, y, transform_spec$inverse, 6L)
    shortlist$cv12_rmse[i] <- holdout_rmse(row, y, transform_spec$inverse, 12L)
  }
  recommended <- completed_holdouts(shortlist)
  if (!nrow(recommended)) warning("No shortlisted fit passed both holdouts.")
  # Return the BIC leader independently of CV. Neither replaces the registry.
  leader <- subset(shortlist, d == 0L & D == 1L & rank_within_class == 1L)
  list(grid = comparison, shortlist = shortlist, recommended = head(recommended, 8L),
       annual_bic_leader = leader,
       retained = model_spec("NEDS","Aged 16-17 years","All-encounter"))
}

# NIS population: compare adding/removing drift within each case series.
# This contrast keeps ARIMA orders fixed. Neither the post-onset departure
# nor a comparison of BIC across definitions is used for selection.
# The primary and fixed-specification poisoning-only fits include drift.
# The original, separately selected poisoning-only comparator omitted drift.
# It is a historical comparison, not the BIC winner of this two-model check.
check_nis_drift <- function(primary, poisoning_only) {
  rows <- list()
  for (id in c("primary","poisoning_only")) {
    x <- if (id == "primary") primary else poisoning_only
    check_rates(x, study_dates)
    y <- ts(x$rate[pre], start = c(2016, 1), frequency = 12)
    for (dr in c(TRUE, FALSE)) {
      fit <- forecast::Arima(y, order=c(0,0,0), seasonal=list(order=c(1,1,0),period=12),
                   include.mean=FALSE, include.drift=dr, method="CSS-ML")
      stopifnot(fit$code==0L)
      b <- if(dr) coef(fit)[["drift"]] else NA_real_
      se <- if(dr) sqrt(vcov(fit)["drift","drift"]) else NA_real_
      # Candidate forecasting outcomes are a replay check, not selection criteria.
      E <- sum(forecast::forecast(fit,h=46)$mean)
      O <- sum(x$rate[post])
      pct <- 100 * (O/E-1)
        rows[[length(rows)+1L]] <- data.frame(series=id,drift=dr,AICc=fit$aicc,BIC=BIC(fit),
          convergence=fit$code,sar1=unname(coef(fit)["sar1"]),drift_per_month=b,drift_se=se,
          drift_lower_wald=b-qnorm(.975)*se,drift_upper_wald=b+qnorm(.975)*se,
          observed46=O,expected46=E,departure_pct46=pct)
    }
  }
  s <- do.call(rbind, rows)
  for (metric in c("AICc","BIC")) s[[paste0("delta_",metric)]] <- s[[metric]] -
    ave(s[[metric]],s$series,FUN=min)
  s
}
