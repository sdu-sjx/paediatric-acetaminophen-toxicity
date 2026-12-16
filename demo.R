# Rscript --vanilla demo.R
# Synthetic encounter-rate example only. No HCUP data or study estimates.
source("01_descriptive.R")
source("05_analysis.R")
source("06_sensitivity.R")

seed <- 1L
built_in_rise <- 0.25
set.seed(seed)
strata <- rep(seq_len(20L), each = 6L)
month <- seq_len(96L)
season <- 8 * sin(2 * pi * month / 12)
for (m in 13:96) season[m] <- season[m - 12L] + rnorm(1L, 0, 0.7)   # the yearly cycle drifts a little
true_rate <- (70 + season) * exp(rnorm(96L, 0, 0.02)) *
  ifelse(month >= 51L, 1 + built_in_rise, 1)                  # cases per 100 000 encounters
O <- numeric(96L); V <- matrix(0, 96L, 96L)
for (year in 1:8) {
  ix <- 12L * (year - 1L) + 1:12
  unit_size <- rlnorm(length(strata), log(40000), 0.5)
  all_encounters <- sapply(ix, function(m) rpois(length(strata), unit_size))
  cases <- sapply(seq_along(ix), function(j) rpois(length(strata), all_encounters[, j] * true_rate[ix[j]] / 1e5))
  case_total <- colSums(cases); encounter_total <- colSums(all_encounters)
  O[ix] <- 1e5 * case_total / encounter_total
  scores <- rate_scores(cases, all_encounters, fixed=FALSE)
  V[ix,ix] <- survey_cov(scores, strata)
}

x <- data.frame(date=study_dates,rate=O)
spec <- model_spec("NEDS", overall, "All-encounter")
result <- estimate_series(x,spec,V[post,post])
stopifnot(result$initial_residuals_excluded==12L, nrow(result$monthly)==46L,
          all(result$cumulative$reportable))
cat("Synthetic encounter-based results; not study estimates.\n")
print(result$cumulative[c("period","departure_pct","joint_ui_lower","joint_ui_upper")],
      row.names=FALSE)
cat("No-trend seasonal benchmarks (synthetic).\n")
print(seasonal_benchmarks(x,V),row.names=FALSE)
