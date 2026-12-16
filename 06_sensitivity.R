# Source 05_analysis.R first. Each scenario starts from supplied analytic
# rates, counts, denominators or covariance blocks; no record selection here.

# Calendar-month comparators use the last 12 or 24 pre-onset months.
# No SARIMA fitting or selection. The design CI propagates sampling
# uncertainty in both the reference months and the post-onset rates,
# including their within-year covariance. It is not a forecast interval.
seasonal_benchmarks <- function(x, V) {
    check_rates(x, study_dates)
    stopifnot(is.matrix(V), identical(dim(V), c(96L,96L)), is.numeric(V),
              all(is.finite(V)), isTRUE(isSymmetric(unname(V), tol = 1e-8)))
    m <- as.integer(format(study_dates, "%m"))
    one <- function(n) {
        recent <- tail(pre, n)
        W <- matrix(0, 2L, 96L)
        W[1,post] <- 1
        for (j in 1:12) {
            i <- recent[m[recent] == j]
            W[2,i] <- sum(m[post] == j) / length(i)
        }
        stopifnot(all(rowSums(W) == 46))
        totals <- as.numeric(W %*% x$rate)
        o <- totals[1]; e <- totals[2]
        M <- W %*% V %*% t(W)
        # Invert the Wald test for observed - ratio * benchmark (Fieller).
        z <- qnorm(.975)^2
        a <- e^2 - z*M[2,2]
        b <- o*e - z*M[1,2]
        c0 <- o^2 - z*M[1,1]
        bounded <- a > 0 && b^2 >= a*c0
        ci <- if (bounded) 100*((b + c(-1,1)*sqrt(b^2-a*c0))/a-1) else c(NA,NA)
        data.frame(months = n, observed = o, benchmark = e,
                   departure_pct = if (e > 0) 100*(o/e-1) else NA_real_,
                   bounded = bounded, ci_lower = ci[1], ci_upper = ci[2])
    }
    rbind(one(12L), one(24L))
}

# For calendar 2023, reweight the monthly forecasts by observed exposure.
# Use monthly population and July population, or monthly all-cause totals
# and their sum. The interval here describes forecast variation only.
annual_prediction <- function(E, F, exposure, fixed) {
    stopifnot(length(exposure) == 12L, all(exposure > 0), all(is.finite(exposure)),
              length(E) == 46L, nrow(F) == 46L)
    j <- 35:46
    w <- exposure / (if (fixed) exposure[7] else sum(exposure))
    ci <- q95(as.numeric(crossprod(w, F[j,,drop=FALSE])))
    c(expected = sum(w * E[j]), pi_lower = ci[1], pi_upper = ci[2])
}

# Case definitions: first five positions (X1-X5A), poisoning in any
# position (X1-X4A), first-listed poisoning (X1-X4A in position 1), and
# no other coded drug poisoning. X5A in another position does not veto
# an otherwise eligible first-listed poisoning. Inputs are already coded.
# Refit the restricted baseline under the corresponding primary structure.
# Only the poisoning-only comparator used a separately selected model.
case_comparison <- function(x, db, den, definition, V, population = NULL,
                            historical = FALSE, ...) {
    allowed <- c("First 5 diagnosis positions, X1-X5A","Any diagnosis position, X1-X4A",
                 "First-listed poisoning","No other drug poisoning coded")
    stopifnot(definition %in% allowed)
    spec <- model_spec(db, definition, den,
                       if (historical) "historical comparator" else "final")
    if (!historical) {
        ref <- model_spec(db, overall, den)
        keys <- c("p","d","q","P","D","Q","period","drift","transform")
        stopifnot(all(spec[keys] == ref[keys]))
    }
    estimate_series(x, spec, V, population, periods[c("first_year","total_post")], ...)
}

# Population alternatives share weighted cases, survey-count errors and
# forecast innovation indices. Only refit when the baseline rates change.
population_scenario <- function(x, spec, pop, alternate, survey_error, expected = NULL,
                                windows = c(list(first_5 = 1:5), periods),
                                scenario_rate = NULL, point_method = c("reported", "harmonised")) {
    check_rates(x, study_dates)
    stopifnot(spec$denominator == "Population", spec$role == "final",
              !startsWith(spec$series,"Age-standardised"), length(pop) == 96L,
              length(alternate) == 96L, all(is.finite(c(pop,alternate))),
              all(pop > 0), all(alternate > 0), nrow(survey_error) == 46L,
              all(is.finite(survey_error)))
    w <- pop / alternate
    y <- x
    y$rate <- x$rate * w
    # Use a directly supplied, unrounded rate for exact replay if available.
    # Ensure the numerator agrees with the same series on the original scale.
    if (!is.null(scenario_rate)) {
        stopifnot(length(scenario_rate)==96L, all(is.finite(scenario_rate)),
                  all(scenario_rate>=0), all(abs(scenario_rate-y$rate)<1e-6*pmax(1,y$rate)))
        y$rate <- scenario_rate
    }
    # If the two baselines coincide (e.g., an August instead of an April
    # splice), the baseline fit is identical; the original mean can be reused.
    same <- all(w[pre] == 1) && all(y$rate[pre]==x$rate[pre])
    model <- fit_registered(if (same) x[pre,] else y[pre,], spec)
    engine <- path_engine(model, match.arg(point_method))
    if (same) engine <- check_saved_mean(engine, expected)
    seed <- streams(spec)
    F <- forecast_paths(engine, seed$forecast, seed$replacement, ncol(survey_error))
    O <- y$rate[post]
    obs <- O + survey_error * w[post]
    do.call(rbind,lapply(names(windows), function(p) data.frame(period = p,
        period_effect(O,engine$E,F,obs,windows[[p]],alternate[post]))))
}

# Precomputed NEDS transfer-out and NIS transfer-in exclusion scenarios.
# Retain the primary order and drift but refit each scenario's baseline.
transfer_scenario <- function(x, spec, V, population = NULL, ...) {
    stopifnot(spec$role == "final")
    estimate_series(x, spec, V, population, windows = periods[c("first_year","last_10","total_post")],
                    seeds = streams(spec, transfer = TRUE), ...)
}

# Overall minus the two intent-specific count DIFFERENCES is not the
# independent estimate for the residual group. Allow forecasts not to add.
intent_reconciliation <- function(observed, expected) {
    fields <- c("overall","intentional","unintentional","residual")
    stopifnot(all(fields %in% names(observed)), all(fields %in% names(expected)))
    O <- observed[fields]; E <- expected[fields]
    gap <- function(x) unname(x[1] - x[2] - x[3])
    stopifnot(all(is.finite(c(O,E))), abs(gap(O) - O[4]) < 1e-6 * max(1,O[1]))
    c(implied_expected = gap(E), independently_expected = unname(E[4]),
      implied_difference = gap(O-E), independent_difference = unname(O[4]-E[4]),
      forecast_nonadditivity = unname(gap(E)-E[4]))
}
