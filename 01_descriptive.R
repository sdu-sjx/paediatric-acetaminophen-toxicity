# Survey statistics for analysis-ready annual totals. These include eligible
# encounters irrespective of valid month. Use unrounded weighted inputs.
# The encounter rate pools totals (volume weighting), unlike a sum of
# unweighted monthly rates from the valid-month SARIMA analysis.
table1_period <- function(unweighted_cases, cases, all_encounters, july_population) {
    stopifnot(length(cases) > 0L, length(cases) == length(unweighted_cases),
        length(cases) == length(all_encounters), length(cases) == length(july_population),
        all(is.finite(c(unweighted_cases,cases,all_encounters,july_population))),
        all(unweighted_cases >= 0 & unweighted_cases == floor(unweighted_cases)),
        all(cases >= 0 & cases <= all_encounters), all(july_population > 0),
        sum(all_encounters) > 0, sum(unweighted_cases) > 10)
    c(weighted_encounters = sum(cases), unweighted_encounters = sum(unweighted_cases),
      mean_annual_per_100000_residents = 1e5 * sum(cases) / sum(july_population),
      per_100000_all_encounters = 1e5 * sum(cases) / sum(all_encounters))
}

# A design CI for a yearly rate is not a joint forecast UI.
annual_rate <- function(cases, denominator, V, df, fixed) {
    stopifnot(is.finite(cases), cases >= 0, is.finite(denominator), denominator > 0,
              is.finite(df), df > 0, is.logical(fixed), length(fixed) == 1L)
    r <- cases / denominator
    # V is the variance of C alone, or the joint covariance in order (C,H).
    J <- if (fixed) 1e5 / denominator else (1e5 / denominator) * c(1, -r)
    V <- as.matrix(V)
    stopifnot(nrow(V) == length(J), ncol(V) == length(J), is.numeric(V),
              all(is.finite(V)), isTRUE(isSymmetric(unname(V), tol = 1e-8)))
    variance <- as.numeric(t(J) %*% V %*% J)
    stopifnot(variance >= -1e-12)
    se <- sqrt(max(0, variance))
    d <- qt(.975, df) * se
    c(rate = r * 1e5, se = se, lower = max(0, r * 1e5 - d), upper = r * 1e5 + d)
}

# Completeness uses unweighted totals, not the mean of the yearly percentages.
month_completeness <- function(valid, eligible) {
    stopifnot(length(valid) == length(eligible), all(is.finite(c(valid,eligible))),
              all(valid >= 0 & valid <= eligible), sum(eligible) > 0)
    100 * sum(valid) / sum(eligible)
}

# Input: mutually exclusive weighted totals in each annual or period column.
# Check against the independently supplied broad-definition totals.
coding_burden <- function(counts, total, population) {
    stopifnot(is.matrix(counts), nrow(counts) == 4L, all(counts >= 0),
              ncol(counts) == length(population), length(total) == length(population),
              all(population > 0), all(total > 0), all(abs(colSums(counts)-total) < .01))
    list(weighted = counts, rate = sweep(counts,2,1e5/population,"*"),
         percent = sweep(counts,2,100/total,"*"))
}

# Full year-specific PSU roster (one row per hospital; zero rows retained).
# Taylor singleton contributions are centred on the mean stratum total.
# This is not an n-1 resampling rule; see the separate A7 requirements.
survey_cov <- function(scores, strata) {
    X <- as.matrix(scores)
    stopifnot(nrow(X) == length(strata), !anyNA(strata), all(is.finite(X)))
    ii <- match(strata, unique(strata))
    nh <- tabulate(ii)
    ctr <- rowsum(X, ii, reorder = FALSE) / nh
    keep <- nh[ii] > 1
    u <- X[keep, , drop = FALSE] - ctr[ii[keep], , drop = FALSE]
    V <- crossprod(u * sqrt(nh[ii[keep]] / (nh[ii[keep]] - 1)))
    if (any(!keep))
        V <- V + crossprod(sweep(X[!keep, , drop = FALSE], 2, colSums(X) / length(nh), "-"))
    V
}

rate_scores <- function(cases, denominator, fixed) {
    stopifnot(is.matrix(cases), all(is.finite(cases)), all(cases >= 0),
              all(is.finite(denominator)))
    if (fixed) {
        stopifnot(is.null(dim(denominator)), length(denominator) == ncol(cases),
                  all(denominator > 0))
        return(sweep(cases, 2, 1e5 / denominator, "*"))
    }
    stopifnot(identical(dim(cases), dim(denominator)), all(denominator >= 0),
              all(cases <= denominator + 1e-7), all(colSums(denominator) > 0))
    H <- colSums(denominator)
    sweep(cases - sweep(denominator, 2, colSums(cases) / H, "*"), 2, 1e5 / H, "*")
}

# Combine the three age strata at hospital level before estimating covariance.
standardise <- function(case_matrices, populations, weights, strata) {
    stopifnot(length(case_matrices) == 3L, nrow(populations) == 3L,
              length(weights) == 3L, all(weights >= 0), abs(sum(weights)-1) < 1e-8,
              all(vapply(case_matrices, function(x)
                  identical(dim(x), c(length(strata),ncol(populations))), TRUE)))
    X <- Reduce("+", lapply(1:3, function(i)
        weights[i] * rate_scores(case_matrices[[i]], populations[i,], TRUE)))
    list(rate = colSums(X), V = survey_cov(X, strata))
}
