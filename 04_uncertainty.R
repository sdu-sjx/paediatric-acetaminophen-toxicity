# Source 02_sarima.R first. A column is a complete future trajectory.
# The fitted pre-onset series and coefficients are held fixed. Intervals do
# not include model selection, parameter uncertainty, or a separate refit
# for sampling variation in the baseline. Survey years are independent.
periods <- list(first_year = 1:12, second_year = 13:24, third_year = 25:36,
                last_10 = 37:46, total_post = 1:46)
q95 <- function(v) as.numeric(quantile(v, c(.025,.975), type = 7))

# The same impulse-response calculation is used for all complete paths.
# The check against simulate() avoids a separate recursion for each order.
path_engine <- function(model, point_method = c("reported", "harmonised")) {
    point_method <- match.arg(point_method)
    f <- model$fit
    xr <- future_trend(f)
    sim <- function(z) as.numeric(stats::simulate(f, nsim = 46L, innov = z,
                                                 xreg = xr, future = TRUE))
    zero <- sim(numeric(46L))
    ir <- sim(c(1, numeric(45L))) - zero
    W <- outer(1:46, 1:46, function(i,j) ifelse(i >= j, ir[pmax(1L, i-j+1L)], 0))
    trial <- sin(1:46)
    stopifnot(max(abs(sim(trial) - zero - W %*% trial)) < 1e-6)
    r <- as.numeric(residuals(f))
    tr <- model$spec$transform
    stopifnot(length(r) == 50L, model$n_init >= 0L, model$n_init < 49L)
    correction <- list(method = "identity", months = integer(), draws = 0L)
    if (tr == "identity") {
        mu <- predict_sarima(f)
    } else {
        # Reported NIS 10-12 means predate trimming of the UI innovations.
        # The harmonised audit changes the mean, not just the interval.
        # Use a separate, reproducible stream for this mean in both modes.
        reported <- point_method == "reported"
        keep <- if (reported) 1:50 else seq.int(model$n_init + 1L, 50L)
        N <- if (reported) 10000L else 20000L
        correction <- list(method = point_method, months = keep, draws = N, seed = 73101L)
        set.seed(correction$seed)
        idx <- sample.int(length(keep), 46L * N, replace = TRUE)
        pool <- r[keep]
        mu <- rowMeans(original_scale(zero + W %*% matrix(pool[idx] - mean(pool), 46L), tr))
    }
    stopifnot(length(mu) == 46L, all(is.finite(mu)))
    list(E = mu, W = W, zero = zero, r = r, tr = tr, drop = model$n_init,
         point_correction = correction)
}

# A saved reported mean must not overwrite the harmonised recalculation.
check_saved_mean <- function(engine, expected) {
    if (is.null(expected)) return(engine)
    if (engine$point_correction$method == "harmonised")
        stop("Omit the saved transformed mean when requesting a harmonised calculation.")
    stopifnot(length(expected) == 46L, all(is.finite(expected)), max(abs(engine$E - expected)) < 1e-4)
    engine$E <- expected
    engine
}

align_paths <- function(engine, innovations) {
    stopifnot(is.matrix(innovations), nrow(innovations) == 46L, all(is.finite(innovations)))
    v <- engine$W %*% innovations
    if (engine$tr == "identity") {
        F <- engine$E + sweep(v, 1L, rowMeans(v), "-")
    } else {
        v <- original_scale(engine$zero + v, engine$tr)
        stopifnot(all(rowMeans(v) > 0))
        F <- v * (engine$E / rowMeans(v))
    }
    stopifnot(all(is.finite(F)), max(abs(rowMeans(F) - engine$E)) < 1e-6)
    F
}

# Keep the original random-number streams: replace every draw of a start-up
# residual by a uniform draw from the retained months. This is uniform on
# months d+12D+1 through 50. No observations are removed from model fitting.
forecast_paths <- function(engine, seed, replace_seed = seed + 47L, B = 20000L) {
    keep <- seq.int(engine$drop + 1L, 50L)
    set.seed(seed)
    ix <- matrix(sample.int(50L, 46L * B, replace = TRUE), 46L)
    bad <- ix <= engine$drop
    if (any(bad)) {
        set.seed(replace_seed)
        ix[bad] <- sample(keep, sum(bad), replace = TRUE)
    }
    stopifnot(min(ix) > engine$drop)
    align_paths(engine, matrix(engine$r[ix] - mean(engine$r[keep]), 46L))
}

# Matrix input is already estimated. Supply all 46 months in date order.
# An optional reference basis reproduces the earlier random-number coupling,
# never the variance from a reduced roster. The full V is always the target.
cov_factor <- function(V, reference = NULL, sign_reference = NULL) {
    eig <- function(M) {
        stopifnot(is.matrix(M), is.numeric(M), all(is.finite(M)), nrow(M) == ncol(M),
                  isTRUE(isSymmetric(unname(M), tol = 1e-8)))
        e <- eigen(M, symmetric = TRUE)
        stopifnot(min(e$values) >= -1e-8 * max(1, abs(e$values)))
        e
    }
    e <- eig(V)
    if (!is.null(reference)) {
        stopifnot(identical(dim(reference), dim(V)))
        ref <- eig(reference)$vectors
    } else ref <- e$vectors
    if (!is.null(sign_reference)) {
        stopifnot(identical(dim(sign_reference), dim(V)))
        signs <- sign(colSums(ref * eig(sign_reference)$vectors))
        ref <- sweep(ref, 2L, ifelse(signs == 0, 1, signs), "*")
    }
    if (is.null(reference)) {
        L <- sweep(ref, 2L, sqrt(pmax(0, e$values)), "*")
    } else {
        L <- sweep(e$vectors, 2L, sqrt(pmax(0, e$values)), "*") %*% crossprod(e$vectors, ref)
    }
    stopifnot(max(abs(tcrossprod(L) - V)) <= 1e-7 * max(1, abs(V)))
    L
}

survey_errors <- function(V, seed, B = 20000L, reference = NULL, sign_reference = NULL) {
    L <- cov_factor(V, reference, sign_reference)
    set.seed(seed)
    L %*% matrix(rnorm(nrow(V) * B), nrow(V))
}

# Relative change is a ratio of sums, not an average of monthly percentages.
# Count differences apply to crude population rates only. No summing bounds.
period_effect <- function(O, E, F, obs, ix, population = NULL) {
    stopifnot(length(O) == 46L, length(E) == 46L, identical(dim(F), dim(obs)),
              nrow(F) == 46L, all(ix %in% 1:46), !anyDuplicated(ix), length(ix) > 0)
    sf <- colSums(F[ix, , drop = FALSE])
    so <- colSums(obs[ix, , drop = FALSE])
    eo <- sum(E[ix]); oo <- sum(O[ix])
    pi <- q95(sf); diff <- q95(so - sf)
    safe <- eo > 0 && all(sf > 0) && pi[1] > .10 * eo && all(so > 0)
    ui <- if (safe) q95(100 * (so / sf - 1)) else c(NA_real_, NA_real_)
    n <- NA_real_; n_ui <- c(NA_real_, NA_real_)
    if (!is.null(population)) {
        stopifnot(length(population) == 46L, all(is.finite(population)), all(population > 0))
        scale <- population[ix] / 1e5
        n <- sum((O[ix] - E[ix]) * scale)
        n_ui <- q95(as.numeric(crossprod(scale, obs[ix, , drop = FALSE] - F[ix, , drop = FALSE])))
    }
    data.frame(months = length(ix), observed = oo, expected = eo, expected_pi_lower = pi[1],
        expected_pi_upper = pi[2], observed_monthly = oo / length(ix), expected_monthly = eo / length(ix),
        absolute = oo - eo, absolute_ui_lower = diff[1], absolute_ui_upper = diff[2],
        departure_pct = if (eo > 0) 100 * (oo / eo - 1) else NA_real_,
        joint_ui_lower = ui[1], joint_ui_upper = ui[2], reportable = safe,
        count_difference = n, count_ui_lower = n_ui[1], count_ui_upper = n_ui[2])
}

# Pointwise PIs are for the monthly counterfactual alone. Joint UIs above
# pair forecast and survey draws; they are not obtained from these bands.
monthly_pi <- function(E, F) {
    stopifnot(nrow(F) == 46L, length(E) == 46L)
    limits <- t(apply(F, 1L, q95))
    data.frame(date = study_dates[post], expected = E, pi_lower = limits[,1], pi_upper = limits[,2])
}

# Optional nonnegative display only. Keep the original quantiles available;
# never floor innovations or simulated paths to construct a cumulative UI.
display_monthly_pi <- function(monthly) {
    stopifnot(all(c("pi_lower", "pi_upper") %in% names(monthly)))
    monthly$pi_lower_display <- pmax(0, monthly$pi_lower)
    monthly$pi_upper_display <- pmax(0, monthly$pi_upper)
    monthly
}
