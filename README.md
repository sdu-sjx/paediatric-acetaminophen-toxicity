# Paediatric acetaminophen toxicity in the USA, 2016-2023

Statistical code for US emergency department visits (NEDS), hospitalisations
(NIS) and selected clinical outcomes, including 30-day readmission (NRD).

**Start with analysis-ready inputs.** This release excludes HCUP records,
data extraction and cleaning, cohort construction, patient linkage, population
file preparation, figure rendering and manuscript formatting. Keep study
inputs and outputs outside the repository.

The model registry covers five adult age groups, from 18–24 to 85+ years.
We fitted the pooled series for adults aged 18 years or older separately.
See eTable 5 for the pooled model orders. These specifications are outside
the registry. Averaging the five age-specific forecasts cannot reproduce
the pooled forecasts. Sparse counts precluded monthly NIS models at ages 0–9.

## Start here

Run these synthetic examples from the repository directory with R,
`forecast` and `strucchange` installed.

```sh
Rscript --vanilla demo.R
Rscript --vanilla 99_synthetic_smoke_test.R
```

The demo estimates survey covariance, fits a fixed SARIMA model and reports
departures and seasonal benchmarks for an artificial encounter-based series.
The [synthetic checks](99_synthetic_smoke_test.R) cover the numbered R
modules. If Prophet is installed, the test uses `yearly_order = 3L`.
Otherwise it skips that check. Append `--full` to the second command to test the
slower candidate grids. Trial fits may trigger optimiser or invertibility
warnings. Inspect convergence, roots and forecasts for the retained fit
separately. The tests do not reproduce study estimates or historical choices.

The study used R 4.5.1, Stata 18.0 and Python 3.12.14. Tested R packages
include `forecast` 9.0.2, `strucchange` 1.6-0 and optional `prophet` 1.1.7.
The Stata programs specify version 15.1 syntax. The Python module uses NumPy.

## Refit a reported model

[05_analysis.R](05_analysis.R) loads the fitting and interval functions.
This example uses the overall paediatric NEDS rate per 100,000 ED visits.
Supply the matching monthly rates `x` and rate covariance matrix `V`.

```r
source("05_analysis.R")
spec <- model_spec("NEDS", overall, "All-encounter")
ans <- estimate_series(x, spec, V)
ans$diagnostics
ans$monthly
ans$cumulative
```

- `x` contains 96 ordered rows, January 2016 to December 2023. Supply `date`
  (first of month, Date or ISO format) and `rate` (unrounded weighted rate
  per 100,000 residents or all-cause encounters). Months 1–50 form the baseline.
- `V` is the 46 × 46 design covariance of observed **rates** for March 2020
  to December 2023. Retain within-year covariance and zero between-year blocks.
  Include hospitals with zero contributions. Treat populations as fixed and
  account for numerator–denominator covariance for encounter rates.
  The demo passes its full 96 × 96 matrix to `seasonal_benchmarks()` and
  `V[post, post]` to `estimate_series()`.
- `population` takes 96 monthly totals when converting crude population-rate
  differences to counts.

Match `x`, `V` and `spec` by database, series and denominator. Monthly
analysis requires a valid month for cases and all-cause encounters.
Annual descriptive rates include eligible records with missing months.

[locked_models.csv](locked_models.csv) identifies each specification by
database, series, denominator and role. The default role, `final`, covers
87 specifications, including alternative analyses. Four `historical comparator`
rows store independently selected poisoning-only models. Use the listed
orders, drift and transformation together. The code refits coefficients
without running a new search. From another directory, use
`source("path/to/05_analysis.R", chdir = TRUE)`.

## Model selection and diagnostic checks

The registry records the specifications used for refitting. The study
protocol was not publicly preregistered. Running a search leaves the
registry unchanged.

Numerical screening and ranking used only the 50 baseline months
(January 2016 to February 2020). The original candidate reports also
displayed post-onset departures. These values were available during
manual review and were excluded from the numerical scores.

### Four overall paediatric series

[03_selection.R](03_selection.R) combines 560 grid specifications with
the order proposed by a non-stepwise `auto.arima` search, removing duplicates.
The grid includes 420 models with `(d,D) = (0,1)`, 80 with `(1,0)` and 60
with `(0,0)`. Differenced models were fitted with and without drift.
Undifferenced grid models included a mean.

The original screen required both a fit and a forecast. All seasonal and
non-seasonal AR and MA coefficients had to be below 0.99 in absolute value.
Ljung–Box p values had to exceed 0.05 at lags 12 and 24, as did the
residual OLS-CUSUM p value when available. Within each eligible `d=0, D=1` set,
the retained model had the lowest Bayesian information criterion (BIC).
Ties favoured lower normalised baseline root mean squared error (RMSE).
The replay rounds p values to four decimals and BIC and normalised RMSE
to two decimals before applying the recorded rules.

| Overall series | Per resident | Per all-cause encounter | Drift |
| --- | --- | --- | --- |
| NEDS | (1,0,0)(1,1,0)[12] | (1,0,0)(0,1,1)[12] | Neither |
| NIS | (0,0,0)(1,1,0)[12] | (0,0,0)(0,1,1)[12] | Both |

```r
source("05_analysis.R")
source("03_selection.R")
audit <- select_overall(x[pre, c("date", "rate")], "NEDS", "All-encounter")
audit$selected                   # historical numerical screen
audit$matches_registry
audit$verified_leader            # separate stricter check; may be empty
audit$verified_matches_registry
```

The additional `verified` check requires optimiser code zero, admissible
expanded AR and MA roots, finite BIC and normalised RMSE,
and 46 finite nonnegative forecasts. It leaves `selected` unchanged.
For these series the original drift route used a time regressor and CSS-ML.
The no-drift route used direct ML with `transform.pars = FALSE`. See
[02_sarima.R](02_sarima.R) for initialisation and the same-order ML retry.

### Subgroup models

| Series | Selection record |
| --- | --- |
| NIS unintentional poisoning, population rate | The lowest-BIC model had three seasonal AR terms and passed the initial screen. Review of the fit raised concern about proximity to a parameter boundary. We retained the simpler eligible model with two seasonal AR terms (ΔBIC = 0.61). |
| NEDS male patients and NIS female patients, population rates | For each series, we compared the eight eligible models with the lowest BIC. We averaged three ranks with equal weight, one for BIC and two for pre-onset rolling RMSE (one step ahead and across horizons of 1–12 months). The model retained after manual review had the lowest mean rank in each series. |
| Initial adolescent shortlist | `age_shortlist()` takes up to eight fits by BIC within `d=0, D=1`. For fits within two BIC units of the minimum, the score sums the ranks for BIC, 6-month RMSE and 12-month RMSE plus half the complexity rank. Both holdouts end in February 2020. |
| NIS ages 10–12 | Population rates used Box–Cox (λ = 0.25). Rates per all-cause admission used `log(1 + rate)`. BIC comparisons were confined to the same transformation and differencing class. |
| NEDS ages 16–17 per all ED visits | A separate, wider search during revision identified `(1,0,0)(1,1,0)[12]` without drift as the lowest-BIC eligible model with `d=0, D=1`. |
| NEDS ages 65–84 per all ED visits | This adult model was retained despite a lag-12 Ljung–Box p value below 0.05. The screening rule above applies to the four overall paediatric series. |

<details>
<summary>Candidate comparisons for the three population-based subgroup models</summary>

The original records are summarised below using `(p,d,q)(P,D,Q)[12]`.
ΔBIC is the retained model's BIC minus the lowest eligible BIC for that
series. These differences are descriptive. The two-unit cutoff applied
only to the adolescent shortlist.

| Series | Lowest-BIC model | Retained model | ΔBIC |
| --- | --- | --- | ---: |
| NIS, unintentional poisoning | `(0,0,0)(3,1,0)[12]` | `(0,0,0)(2,1,0)[12]` | 0.61 |
| NEDS, male patients | `(0,0,0)(1,1,0)[12] + drift` | `(1,0,0)(1,1,0)[12] + drift` | 1.64 |
| NIS, female patients | `(5,0,0)(1,1,0)[12]` | `(5,0,0)(0,1,1)[12]` | 0.53 |

For each sex-specific series, the table shows two of the eight candidates.
Both rolling evaluations used data from January 2016 to February 2020.
Each mean is the arithmetic mean of the three ranks shown.

| Series | Candidate | BIC rank | One-step RMSE rank | 1–12-month RMSE rank | Mean rank |
| --- | --- | ---: | ---: | ---: | ---: |
| NEDS, male patients | Lowest BIC | 1 | 4 | 3 | 2.67 |
| NEDS, male patients | Retained | 5 | 1 | 1 | 2.33 |
| NIS, female patients | Lowest BIC | 1 | 4 | 2 | 2.33 |
| NIS, female patients | Retained | 2 | 2 | 1 | 1.67 |

This release refits the retained models. It does not include the original
sex-specific rolling validation script or the full candidate rankings.

</details>

### Age-specific checks

[03_selection_checks.R](03_selection_checks.R) provides two checks that
each take the 50 baseline rows.

- `age_shortlist()` returns `bic_leader`, `selected` and `scores`. If the
  eligible pool is empty, `diagnostic_limited` flags relaxation of the
  Ljung–Box criterion. If no scored fit has both holdout errors, `reason`
  records the fallback to BIC and then complexity.
- `check_neds_16_17()` uses a wider grid on the original rate scale.
  The earlier search for this series recorded only `(0,0,5)(1,1,0)[12]`
  with drift as eligible within `d=0, D=1`. This order exceeds the
  `q` limit of `age_shortlist()`. Retaining the training series in fitted
  objects allowed additional no-drift models to generate forecasts
  during revision.

The wider check shortlists up to 12 fits per differencing class by BIC,
normalised RMSE and complexity. Its `annual_bic_leader` within `d=0, D=1`
corresponds to the revised model used for Figure 3 and the appendix.
`recommended` separately ranks complete holdouts by 12-month RMSE,
6-month RMSE and complexity. Use the revised fit for all downstream
calculations and omit means saved from the earlier model.

### Diagnostics for registered fits

Expanded AR and MA roots must have modulus above 1, excluding differencing
roots. The same check applies after an ML retry. A minimum at or below
1.00001 flags a fit for review (`near_unit`). The volume search excludes
flagged fits. Toxicity-series Ljung–Box tests count all fitted coefficients,
including drift or mean, capped at lag minus one. The volume screen counts
only seasonal and non-seasonal AR and MA terms. `baseline_breaks()` describes
mean shifts in segments of at least 12 months. It does not test SARIMA
parameter stability.

## Sensitivity analyses and related comparisons

Prepare the cases, denominators and covariance for each comparison before fitting.

| Comparison | How to reproduce it |
| --- | --- |
| Seasonal benchmarks (eTable 6) | Pass the full 96-month series and covariance to `seasonal_benchmarks()`. It repeats the last pre-onset value for each calendar month or averages the last two values for that month. |
| Four case restrictions (eTable 7A) | Use `case_comparison()` with its default `historical = FALSE`. Refit the coefficients on each restricted baseline, keeping the corresponding overall orders, drift and transformation fixed. The 0.99 screening cutoff is not reapplied to these fixed-order refits. |
| Poisoning-only models (eTable 7B) | Use `definition = "Any diagnosis position, X1-X4A"` for both fits. Compare the fixed refit with the independently selected specification obtained with `historical = TRUE`. |
| Expanded self-harm definition (eTable 8B) | Use `Self-harm or undetermined; exclude X1` for T39.1X2A or T39.1X4A without T39.1X1A. The `allow X1` rows correspond to a different case definition. |
| Residual intent (eTable 9) | `intent_reconciliation()` compares the residual expectation implied by subtraction with the separate residual-series forecast. |
| Age standardisation (eTable 10) | Use `standardise()` with 2000 US standard population weights for ages 0–12, 13–15 and 16–17 years, then fit the age-standardised series. |
| All-cause volume and birth exclusion (eTable 11) | Use `encounter_volume()` for the paired count decomposition and the separate NIS rate excluding in-hospital live births from both cases and admissions. |
| Alternative populations (eTable 12) | Supply the original and alternative monthly populations to `population_scenario()` with the matching survey errors. Keep weighted case counts fixed. |
| Transfer exclusions (eTable 13) | Use `transfer_scenario()` with the matching overall or intent-specific specification. Exclude outgoing ED transfers to other short-term hospitals in NEDS and incoming acute-care transfers in NIS from cases and all-cause encounters. Resident populations stay fixed. |

`check_nis_drift(primary, poisoning_only)` is a separate fixed-order check.
It takes two 96-month population-rate frames and compares BIC with and
without drift **within** each definition, using CSS-ML on the first
50 months. Only the departure calculation uses post-onset observations.

`check_volume_selection()` evaluates low-order models after 32, 38 and 44
baseline months, pooling errors over the next 12, 12 and 6 months,
respectively. It requires a lag-12 Ljung–Box p value of at least 0.05.
Among eligible fits within 5% of the minimum RMSE, it favours lower
complexity and then lower RMSE.

## Analysis modules

Source additional R modules after `05_analysis.R`. Run the Stata and
Python routines in their respective environments.

| File | Analysis and inputs |
| --- | --- |
| [01_survey_estimation.do](01_survey_estimation.do) | Run once to define survey totals, joint covariance, ratios and clinical percentage-point contrasts. Supply prepared indicators, positive weights, strata and PSU identifiers. Account for survey year in pooled identifiers. For NRD, supply the index domain and readmission indicator. |
| [01_descriptive.R](01_descriptive.R) | Period and annual rates, month completeness, coding groups, age standardisation and survey scores. |
| [survey_covariance.py](survey_covariance.py) | Use annual weighted PSU contributions and numeric strata. For precomputed count covariance, pass only the case block for fixed populations or the joint block ordered cases then encounters for survey denominators. |
| [04_uncertainty.R](04_uncertainty.R) | Monthly forecast prediction intervals and cumulative uncertainty intervals. Loaded by `05_analysis.R`. |
| [06_sensitivity.R](06_sensitivity.R) | Seasonal benchmarks, calendar-year 2023 expected rates, case refits, intent reconciliation, population scenarios and transfer exclusions. |
| [07_encounter_volume.R](07_encounter_volume.R) | Supply annual covariance blocks ordered by series then month to `volume_errors()`, or paired counts for the decomposition alone. |
| [08_age_contrasts.R](08_age_contrasts.R) | Also source `01_descriptive.R`. Supply a named list with `x`, `spec` and, for population series, `population`. Combine annual `age_clusters()` lists chronologically, preserving series order. The two columns of the `pairs` matrix name numerator and reference series. |
| [09_prophet.R](09_prophet.R) | Alternative additive forecasts and pointwise bands. Supply a 96-month frame and a seed. |

### Output fields for eTables 4B, 4C and 11B

| Appendix panel | Returned object | Fields and interpretation |
| --- | --- | --- |
| eTable 4B, age-specific counts | `age_contrasts()` → `$burden` | For population-based series, `observed` and `expected` are encounter counts. `difference` is observed minus expected, with limits `lower` and `upper`. The overall 0–17 row comes from Table 2. Age-specific forecasts are fitted separately and need not sum to the overall forecast. |
| eTable 4C, paired age comparisons | `age_contrasts()` → `$contrasts` | `ratio_of_OE` divides the cumulative observed-to-expected rate ratio for `numerator` by that for `reference` within the same `denominator`. The paired interval limits are `lower` and `upper`. |
| eTable 11B, pooled proportions | `encounter_volume()` → `[[period]]$decomposition` | Select the `group` and `component` rows. `numerator_pp` and `denominator_pp` are contributions in percentage points to the relative departure. `reconstructed_pct` is the pooled departure in percent. Each row returns `estimate`, `ui_lower` and `ui_upper`. |
| eTable 11B, directly modelled rates | `estimate_series()` → `$cumulative` | Use the matching encounter-based series and period from Table 2. Read `departure_pct`, `joint_ui_lower` and `joint_ui_upper`. |

For eTable 11B, `period` is `"first_year"`, `"last_10"` or `"total_post"`.
For example, `vol$total_post$decomposition` gives the 46-month decomposition
when `vol` holds the result of `encounter_volume()`.

## Estimates and uncertainty

The direct relative departure is `100 * (sum(O) / sum(E) - 1)` for monthly
observed and expected rates O and E. Each month receives equal weight.
For the 12-month equivalents in eTable 3B, multiply `observed_monthly` and
`expected_monthly` in the cumulative output by 12. Table 1 pools annual
totals. The Das Gupta decomposition pools monthly counts before dividing
by all-cause counts.
The resulting departures can differ from the direct SARIMA
estimates because the pooled shares weight months by volume and use
separately modelled counts.

Joint 95% uncertainty intervals (UIs) pair 20,000 complete forecast paths
with independent design-based draws of post-onset rates. They condition
on the 50 baseline rates, selected model and fitted coefficients, including
drift. They exclude baseline survey variation, model-selection uncertainty
and coefficient-estimation uncertainty.

For the 12- and 24-month seasonal benchmarks, `seasonal_benchmarks()`
uses the full 96 × 96 design covariance matrix of monthly rates to
calculate Fieller 95% confidence intervals. The calculation accounts for
repeated use of the same baseline months and retains within-year
covariance, including covariance between January–February and
March–December 2020. Survey years are treated as independent.

Single-series intervals exclude the first `d + 12D` initialisation
residuals. Paired age contrasts share innovations from months 14–50 and
within-stratum hospital resamples. Rao–Wu resampling requires at least two
hospitals per annual stratum. Check the full roster before running it.
The volume decomposition shares innovations from months 13–50.

### Transformed NIS rates at ages 10–12

Both models use all 50 observations for fitting. The reported point
forecasts retained the original residual pool when the interval calculation
was revised. The optional `harmonised` calculation uses the same trimmed
residual months for both the back-transformed mean and the single-series
interval as an audit check (runnable with the example below).

| `point_method` | Mean after back-transformation | Single-series UI innovations |
| --- | --- | --- |
| `"reported"` (default, manuscript replay) | 10,000 paths, all 50 centred residuals | 20,000 paths by default, initial residuals excluded |
| `"harmonised"` (audit) | 20,000 paths, initial residuals excluded | Same eligible months as the mean |

Single-series intervals and harmonised means use residuals from months
13–50 for Box–Cox and 2–50 for the log model. Mean estimation uses a
separate stream (seed 73101). Paths are back-transformed and floored at
zero. At each horizon, interval paths are rescaled to the chosen mean.
Untransformed forecasts are unchanged.

For these two models, `estimate_series()` returns `diagnostics$nrmse_pct`
on the transformed scale. Forecast means and intervals are on the original
rate scale. Paired age contrasts use months 14–50 in both modes. Pass the
same `point_method` to `population_scenario()` and `age_contrasts()`. In
harmonised mode, omit saved transformed means, including `series[[k]]$expected`.

Replace the earlier NEDS inputs with the NIS population-rate series for
ages 10–12 and its matching covariance before running this example.

```r
# x and V must be the matching age- and denominator-specific inputs.
s <- model_spec("NIS", "Aged 10-12 years", "Population")
reported <- estimate_series(x, s, V)
audit <- estimate_series(x, s, V, point_method = "harmonised")
reported$point_correction
cols <- c("period","departure_pct","joint_ui_lower","joint_ui_upper")
rbind(data.frame(method = "reported", reported$cumulative[cols]),
      data.frame(method = "harmonised", audit$cumulative[cols]))
```

### Prediction intervals and reporting

Monthly SARIMA prediction intervals (PIs) use forecast paths alone.
Raw lower bounds may be negative for additive errors.
`display_monthly_pi(ans$monthly)` adds separate nonnegative display columns
without changing the paths, raw limits or cumulative estimates.

Prophet uses nonnegative display bands. The reported analysis used
`yearly_order = NULL`, which gives additive yearly seasonality with
Fourier order 10 in Prophet 1.1.7. It used 25 candidate trend changepoints
and disabled daily and weekly seasonality. With one observation per month,
higher annual harmonics can be difficult to distinguish. To check sensitivity
to a simpler seasonal pattern, set `yearly_order = 3L` or `4L` in
`prophet_sensitivity()`. These lower orders are optional checks.

For cumulative relative departures, `period_effect()` reports a UI only
when the point expected total and every simulated observed and expected
total are positive, and the 2.5th percentile of simulated expected totals
exceeds 10% of the point expected total. Otherwise `reportable` is false
and the relative UI limits are missing. Absolute intervals are calculated
separately.

## Numerical reproducibility

Optional `reference` and `sign_reference` matrices align simulations with
earlier draws while preserving covariance. The maximum absolute difference between
a saved `expected` series and the refitted means must be below 1e-4. These
private inputs are outside the release. R checks covariance symmetry with
tolerance 1e-8.

BLAS/LAPACK differences in eigenvectors can change simulated draws and
quantiles even with the same seed. Record the environment with
`sessionInfo()` and `extSoftVersion()`. Apply disclosure checks before
distributing estimates.
