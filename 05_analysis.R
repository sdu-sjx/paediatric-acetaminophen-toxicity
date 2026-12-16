# Main and scenario analyses, from prepared rates and design covariance.
# Run from this directory: source("05_analysis.R")
source("02_sarima.R")
source("04_uncertainty.R")

# Series-specific streams retained from the original simulations. Positions
# in this list index streams, not candidate ranks or order of model choice.
streams <- function(spec, transfer = FALSE) {
    i <- match(spec$database, c("NEDS","NIS"))
    j <- match(spec$denominator, c("Population","All-encounter"))
    s <- spec$series
    g <- match(s, c(overall, "Intentional self-harm", "Unintentional poisoning"))
    seeds <- function(fc, sv, replace = fc + 47L)
        list(forecast = fc, survey = sv, replacement = replace)
    if (!is.na(g)) {
        k <- (i-1L) * 3L + g
        if (transfer) return(seeds(20260720L + k, 20261123L + 10L*k + j-1L))
        r <- if (g == 1L) 20261125L + 10L*(i-1L) + j-1L else 20261126L + i*100L + g*10L + j
        return(seeds(20260720L + k, 20261121L + 10L*(i-1L) + j-1L + 100L*(g-1L), r))
    }
    if (transfer) stop("Use a registered overall or intent series for transfers.")
    child <- c("Aged 0-9 years","Aged 10-12 years","Aged 13-15 years","Aged 16-17 years","Female","Male")
    adult <- c("Aged 18-24 years","Aged 25-44 years","Aged 45-64 years","Aged 65-84 years","Aged 85+ years")
    position <- if (s %in% child) c(12L,22L)[i] + 2L*(match(s,child)-1L) + j else
        if (s %in% adult) c(34L,44L)[i] + 2L*(match(s,adult)-1L) + j else
        if (startsWith(s,"Age-standardised")) 54L+i else NA_integer_
    if (!is.na(position)) return(seeds(20261126L + 100L*position, 20261127L + position))
    if (s %in% c("First-listed poisoning","No other drug poisoning coded")) {
        fc <- 20261126L + 1000L*i + 100L*j + if (s == "First-listed poisoning") 30L else 40L
        return(seeds(fc, fc+20000L, fc+30000L))
    }
    if (s == "Residual intent (separate model)" && i == 1L) {
        fc <- 20261310L + j
    } else {
        k <- match(s, c("Any diagnosis position, X1-X4A",
                        "Self-harm or undetermined; exclude X1", "Self-harm or undetermined; allow X1",
                        "Residual intent (separate model)", "First 5 diagnosis positions, X1-X5A"))
        if (is.na(k)) stop("Use the paired volume analysis or supply explicit stream seeds.")
        fc <- 20261130L + 100L*i + 10L*c(2L,6L,7L,8L,9L)[k] + j
    }
    seeds(fc, fc+1000L)
}

# Supply unrounded monthly rates, not printed table cells. When a previously
# saved monthly point forecast is supplied, verify the refit before aligning.
estimate_series <- function(x, spec, V, population = NULL, windows = periods,
                            seeds = streams(spec), B = 20000L, reference = NULL,
                            sign_reference = NULL, expected = NULL, keep_draws = FALSE,
                            point_method = c("reported", "harmonised")) {
    check_rates(x, study_dates)
    stopifnot(identical(dim(V), c(46L,46L)), B > 1L,
              all(is.finite(unlist(seeds))), length(seeds) == 3L)
    yr <- format(study_dates[post], "%Y")
    stopifnot(all(abs(V[outer(yr,yr,"!=")]) < 1e-9))
    if (!is.null(population)) {
        stopifnot(spec$denominator == "Population", !startsWith(spec$series, "Age-standardised"),
                  length(population) == 96L, all(is.finite(population)), all(population > 0))
    }
    model <- fit_registered(x[pre, , drop = FALSE], spec)
    engine <- check_saved_mean(path_engine(model, match.arg(point_method)), expected)
    O <- x$rate[post]
    F <- forecast_paths(engine, seeds$forecast, seeds$replacement, B)
    obs <- O + survey_errors(V, seeds$survey, B, reference, sign_reference)
    effects <- do.call(rbind, lapply(names(windows), function(name) {
        data.frame(period = name, period_effect(O, engine$E, F, obs, windows[[name]], population[post]))
    }))
    out <- list(spec = spec, coefficients = coef(model$fit), diagnostics = model$diagnostic,
                ml_refit = model$same_order_ml, initial_residuals_excluded = model$n_init,
                monthly = monthly_pi(engine$E,F), cumulative = effects,
                point_correction = engine$point_correction)
    if (keep_draws) out$draws <- list(observed = obs, forecast = F)
    out
}
