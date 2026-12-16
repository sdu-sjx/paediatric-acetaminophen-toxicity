# Optional numerical replay for the four overall paediatric series.
# Source 02_sarima.R first. Only 50 baseline observations enter the grid.
# Forecast checks use no post-onset observations. The registry is read only.

candidate_grid <- function(y) {
    auto <- tryCatch(forecast::auto.arima(y, seasonal = TRUE, stepwise = FALSE,
        approximation = FALSE, allowdrift = TRUE, allowmean = TRUE,
        max.p = 5, max.q = 5, max.P = 2, max.Q = 2), error = function(e) NULL)
    grid <- function(pmax, smax, d, D, mean = FALSE) {
        a <- expand.grid(p = 0:pmax, d = d, q = 0:pmax, P = 0:smax, D = D,
                         Q = 0:smax, drift = if (mean) 0L else 0:1, intercept = as.integer(mean))
        a <- a[a$p + a$q <= pmax & a$P + a$Q <= smax, ]
        a$source <- "grid"
        a
    }
    # The expanded D=1 grid contains the smaller initial D=1 grid.
    d1 <- grid(5, 3, 0, 1)
    first <- grid(3, 2, 1, 0)
    candidates <- rbind(d1, first[first$P <= 1 & first$Q <= 1, ], grid(3, 2, 0, 0, TRUE))
    if (!is.null(auto)) {
        o <- as.integer(forecast::arimaorder(auto))
        if (length(o) == 3L) o <- c(o, 0L, 0L, 0L)  # non-seasonal proposal
        a <- data.frame(p = o[1], d = o[2], q = o[3], P = o[4], D = o[5], Q = o[6],
                        drift = as.integer("drift" %in% names(coef(auto))),
                        intercept = as.integer(any(c("intercept","mean") %in% names(coef(auto)))),
                        source = "auto.arima")
        candidates <- rbind(a, candidates)
    }
    candidates[!duplicated(candidates[1:8]), ]
}

screen_one <- function(y, s) {
    f <- tryCatch(fit_sarima_from_spec(y, c(s$p, s$d, s$q), c(s$P, s$D, s$Q),
            12L, as.logical(s$drift), as.logical(s$intercept)), error = function(e) NULL)
    fail <- data.frame(bic = NA_real_, nrmse_pct = NA_real_, max_abs_arma = NA_real_,
                       lb12 = NA_real_, lb24 = NA_real_, cusum = NA_real_, convergence = NA_integer_,
                       min_ar_root = NA_real_, min_ma_root = NA_real_, roots_ok = FALSE, near_unit = NA,
                       fit_returned = !is.null(f), forecast_returned = FALSE,
                       finite_forecast = FALSE, nonnegative_forecast = FALSE)
    if (is.null(f)) return(fail)
    fc <- tryCatch(predict_sarima(f), error = function(e) NULL)
    m <- tryCatch(model_diagnostics(f, y), error = function(e) NULL)
    if (is.null(m) || nrow(m) != 1L) return(fail)
    m$fit_returned <- TRUE
    m$forecast_returned <- !is.null(fc)
    m$finite_forecast <- length(fc) == 46L && all(is.finite(fc))
    m$nonnegative_forecast <- m$finite_forecast && all(fc >= 0)
    m
}

# Preserve the original screen and its numerical precision. The historical
# fit and forecast status fields recorded returned objects. The additional
# checks below are a separate audit, not retrospective eligibility rules.
screen_baseline <- function(baseline) {
    check_rates(baseline, study_dates[pre])
    y <- ts(baseline$rate, start = c(2016, 1), frequency = 12)
    grid <- candidate_grid(y)
    stats <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) screen_one(y, grid[i, ])))
    x <- cbind(grid, stats)
    x$bic <- round(x$bic, 2)
    x$nrmse_pct <- round(x$nrmse_pct, 2)
    x[c("lb12","lb24","cusum")] <- round(x[c("lb12","lb24","cusum")], 4)
    x$eligible <- with(x, fit_returned & forecast_returned & is.finite(max_abs_arma) &
        max_abs_arma < .99 & is.finite(lb12) & lb12 > .05 & is.finite(lb24) & lb24 > .05 &
        (is.na(cusum) | cusum > .05))
    x$verified <- with(x, eligible & !is.na(convergence) & convergence == 0L &
        roots_ok & finite_forecast & nonnegative_forecast & is.finite(bic) & is.finite(nrmse_pct))
    x
}

# BIC is compared within one series, scale and differencing specification.
# A missing alternative is reported as an empty set, never a D=0 fallback.
rank_annual <- function(x, verified = FALSE) {
    take <- if (verified) x$verified else x$eligible
    pool <- x[which(take & x$d == 0L & x$D == 1L & is.finite(x$bic)), , drop = FALSE]
    pool[order(pool$bic, pool$nrmse_pct), , drop = FALSE]
}

select_overall <- function(baseline, db, den) {
    locked <- model_spec(db, overall, den)
    x <- screen_baseline(baseline)
    pool <- rank_annual(x)
    if (!nrow(pool)) stop("No eligible annual-difference model; review this series.")
    best <- pool[1, ]
    audited <- rank_annual(x, verified = TRUE)
    audit_best <- head(audited, 1L)
    fields <- c("p","d","q","P","D","Q","drift")
    match_locked <- all(unlist(best[fields]) == unlist(locked[fields]))
    audit_match <- nrow(audit_best) == 1L && all(unlist(audit_best[fields]) == unlist(locked[fields]))
    if (!match_locked) warning("Replay differs from the registered fit; no model was changed.")
    if (!audit_match) warning("No matching verified leader. Inspect the search before interpreting it.")
    list(selected = best, eligible_annual = pool, all_candidates = x, matches_registry = match_locked,
         verified_leader = audit_best, verified_matches_registry = audit_match)
}

# Three population-rate subgroups retained eligible alternatives after
# manual review: NIS unintentional poisoning (fit and parsimony), NEDS males and
# NIS females (multiple criteria). The adult NEDS 65-84 all-ED model was
# retained despite a lag-12 Ljung-Box P below 0.05. Neither the overall
# ranking nor the adolescent two-BIC-unit rule describes these decisions.
# Refit the corresponding registered models with 05_analysis.R.
