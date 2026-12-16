# Reported SARIMA specifications: estimation, not a new model search.
#
# SELECTION AND ESTIMATION ARE SEPARATE
# The four overall paediatric models (two databases x two denominators)
# matched the BIC leaders in their respective eligible d=0, D=1 sets.
# 03_selection.R replays the recorded numerical screen using 50 pre-onset
# months and separately checks convergence, roots and forecast validity.
# auto.arima supplied a candidate specification, not parameter start values.
#
# Some subgroup and adult choices involved manual review. Some retained
# specifications differed from the BIC leader. The initial adolescent
# shortlist used holdouts and complexity; two NIS series used transformations.
# See 03_selection_checks.R for the scope of each check. The registry
# records final decisions, not evidence of prospective registration.
# The four case-definition comparisons refit the corresponding primary
# orders, transformation and drift on the restricted baseline. Historical
# poisoning-only comparators are separately labelled, not primary fits.
#
# HOW TO REPRODUCE THE ESTIMATES
# Use the matching role=final row in locked_models.csv, not a new search.
# NEDS population: (1,0,0)(1,1,0)[12]; all ED: (1,0,0)(0,1,1)[12],
# both without drift.
# NIS population:  (0,0,0)(1,1,0)[12]; all inpatient: (0,0,0)(0,1,1)[12],
# both with drift. Refit on all 50 months; forecast March 2020-December 2023.

if (!requireNamespace("forecast", quietly = TRUE)) stop("Install forecast.")
if (!requireNamespace("strucchange", quietly = TRUE)) stop("Install strucchange.")
study_dates <- seq(as.Date("2016-01-01"), by = "month", length.out = 96L)
pre <- 1:50
post <- 51:96
overall <- "Overall, aged 0-17 years"
if (!file.exists("locked_models.csv"))
    stop("Source this file from the release directory, or use source(path, chdir = TRUE).")
registry <- read.csv("locked_models.csv", stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(!anyDuplicated(registry[c("database", "series", "denominator", "role")]),
          all(registry$period == 12), all(registry$drift %in% 0:1),
          all(registry$transform %in% c("identity", "boxcox_0.25", "log1p")))

model_spec <- function(db, series_name, den, role_name = "final") {
    hit <- with(registry, database == db & series == series_name &
                         denominator == den & role == role_name)
    if (sum(hit) != 1L) stop("No unique registered fit; no fallback model is assigned.")
    registry[hit, , drop = FALSE]
}

check_rates <- function(x, dates) {
    stopifnot(is.data.frame(x), identical(as.Date(x$date), dates),
              is.numeric(x$rate), length(x$rate) == length(dates),
              all(is.finite(x$rate)), all(x$rate >= 0))
}

# Both original routes maximise a likelihood. With a time regressor,
# forecast::Arima uses conditional sum of squares for starting values and
# then ML (CSS-ML on these complete series). Without drift, stats::arima
# uses direct ML with transform.pars = FALSE. Identical numerical
# initialisation or constraints across the routes are not assumed.
fit_sarima_from_spec <- function(y_pre, order_vec, seasonal_vec, period_val = 12L,
                                 include_drift = FALSE, include_mean = FALSE) {
    seasonal <- list(order = seasonal_vec, period = period_val)
    if (include_drift) {
        trend <- seq_along(y_pre)
        # A trend on an undifferenced series needs its own intercept.
        # Differenced models retain the original single drift regressor.
        forecast::Arima(y_pre, order = order_vec, seasonal = seasonal, xreg = trend,
                        include.mean = order_vec[2] == 0L && seasonal_vec[2] == 0L)
    } else {
        f <- stats::arima(y_pre, order = order_vec, seasonal = seasonal,
                          include.mean = include_mean, transform.pars = FALSE, method = "ML")
        # Retain the input explicitly. A missing local y_pre in a saved
        # call can break fitted()/forecast() without invalidating the fit.
        f$x <- y_pre
        f
    }
}

future_trend <- function(fit, n = 50L, horizon = 46L) {
    # forecast handles its own internal drift regressor on the ML retry.
    if (is.null(fit$xreg) || "drift" %in% names(coef(fit))) return(NULL)
    matrix(n + seq_len(horizon), ncol = 1L, dimnames = list(NULL, colnames(fit$xreg)))
}

predict_sarima <- function(fit, n = 50L, horizon = 46L) {
    xr <- future_trend(fit, n, horizon)
    fc <- if (is.null(xr)) forecast::forecast(fit, h = horizon) else
        forecast::forecast(fit, h = horizon, xreg = xr)
    as.numeric(fc$mean)
}

model_scale <- function(v, transform) {
    switch(transform, identity = v, log1p = log1p(v),
           boxcox_0.25 = forecast::BoxCox(pmax(v, .Machine$double.eps), .25),
           stop("Unknown transformation."))
}

original_scale <- function(v, transform) {
    if (transform == "log1p") v[] <- pmax(0, expm1(as.numeric(v)))
    if (transform == "boxcox_0.25") v[] <- pmax(0, forecast::InvBoxCox(as.numeric(v), .25))
    v
}

# phi and theta are the expanded seasonal x non-seasonal polynomials.
# Do not include the deliberate unit roots from ordinary/seasonal differencing.
arma_roots <- function(fit) {
    minimum <- function(x) {
        if (any(!is.finite(x))) return(NA_real_)
        if (!length(x) || !any(x != 0)) return(Inf)
        tryCatch(min(Mod(polyroot(c(1, x)))), error = function(e) NA_real_)
    }
    ar <- minimum(-fit$model$phi)
    ma <- minimum(fit$model$theta)
    # Near-boundary fits warrant review, not a retrospective new selection rule.
    list(min_ar_root = ar, min_ma_root = ma,
         roots_ok = isTRUE(ar > 1 && ma > 1),
         near_unit = isTRUE(min(ar, ma) <= 1.00001))
}

usable_fit <- function(fit) {
    !is.null(fit) && !is.null(fit$model) &&
        (is.null(fit$code) || isTRUE(fit$code == 0L)) &&
        all(is.finite(coef(fit))) && all(is.finite(residuals(fit))) &&
        arma_roots(fit)$roots_ok
}

# Diagnostic P values for toxicity series count all coefficients, including
# a fitted drift/mean. The separate all-cause screen uses ARMA terms only.
toxicity_lb <- function(fit, lag) {
    k <- min(length(coef(fit)), lag - 1L)
    tryCatch(Box.test(residuals(fit), lag = lag, type = "Ljung-Box", fitdf = k)$p.value,
             error = function(err) NA_real_)
}

model_diagnostics <- function(fit, y) {
    e <- residuals(fit)
    cusum <- tryCatch(strucchange::sctest(e ~ 1, type = "OLS-CUSUM")$p.value,
                      error = function(err) NA_real_)
    arma <- coef(fit)[grepl("^(ar|ma|sar|sma)[0-9]+$", names(coef(fit)))]
    rmse <- sqrt(mean((as.numeric(y) - as.numeric(fitted(fit)))^2, na.rm = TRUE))
    data.frame(bic = BIC(fit), nrmse_pct = 100 * rmse / mean(y),
               max_abs_arma = max(c(0, abs(arma))), lb12 = toxicity_lb(fit, 12L),
               lb24 = toxicity_lb(fit, 24L), cusum = cusum,
               convergence = if (is.null(fit$code)) NA_integer_ else fit$code,
               arma_roots(fit))
}

# Exploratory baseline mean shifts only. Not a selection or stability test
# for fitted SARIMA coefficients. Compare BIC across all partitions.
baseline_breaks <- function(y) {
    stopifnot(length(y) == 50L, all(is.finite(y)))
    b <- strucchange::breakpoints(as.numeric(y) ~ 1, h = 12L)
    bic <- summary(b)$RSS["BIC", ]
    stopifnot("0" %in% names(bic), all(is.finite(bic)))
    k <- as.integer(names(bic)[which.min(bic)])
    ix <- if (k == 0L) integer() else strucchange::breakpoints(b, breaks = k)$breakpoints
    list(k = k, end_of_segment = study_dates[ix], delta_BIC = unname(bic["0"] - min(bic)))
}

fit_registered <- function(baseline, spec) {
    check_rates(baseline, study_dates[pre])
    stopifnot(nrow(spec) == 1L)
    y <- ts(model_scale(baseline$rate, spec$transform), start = c(2016, 1), frequency = 12)
    order <- as.integer(unlist(spec[c("p","d","q")]))
    sea <- as.integer(unlist(spec[c("P","D","Q")]))
    drift <- as.logical(spec$drift)
    residual_neds <- spec$database == "NEDS" && spec$series == "Residual intent (separate model)"
    volume <- spec$series == "All-cause encounter volume per population"
    f <- if (!residual_neds && !volume) tryCatch(
        fit_sarima_from_spec(y, order, sea, 12L, drift), error = function(e) NULL)
    # All-cause volume and the revised NEDS residual-intent models use
    # direct ML. Elsewhere this same-order ML route is a numerical safeguard
    # for a failed fit, non-convergence, nonstationary AR or noninvertible MA.
    # Neither route changes orders, drift, transformation or training dates.
    retry <- !usable_fit(f)
    if (retry) {
        f <- forecast::Arima(y, order = order, seasonal = list(order = sea, period = 12L),
                             include.drift = drift, include.mean = FALSE,
                             method = "ML", optim.control = list(maxit = if (volume) 1000L else 2000L))
    }
    if (!usable_fit(f)) {
        roots <- arma_roots(f)
        stop(sprintf("Same-order ML failed for %s / %s / %s: code %s, AR root %.12g, MA root %.12g. Review the fit.",
            spec$database, spec$series, spec$denominator,
            if (is.null(f$code)) "NA" else f$code, roots$min_ar_root, roots$min_ma_root))
    }
    if (is.null(f$x)) f$x <- y
    stopifnot(is.null(f$code) || f$code == 0L, all(is.finite(coef(f))),
              length(residuals(f)) == 50L, all(is.finite(residuals(f))),
              all(f$arma == c(order[1], order[3], sea[1], sea[3], 12L, order[2], sea[2])),
              drift == any(names(coef(f)) %in% c("xreg", "drift", "trend")))
    list(spec = spec, fit = f, diagnostic = model_diagnostics(f, y),
         same_order_ml = retry, n_init = order[2] + 12L * sea[2])
}
