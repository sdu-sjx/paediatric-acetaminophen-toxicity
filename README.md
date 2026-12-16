# Paediatric acetaminophen toxicity in the USA, 2016-2023

Statistical analysis code for survey-weighted emergency department visits (NEDS),
hospitalisations (NIS) and selected clinical outcomes, including readmission (NRD).
This release starts with **analysis-ready inputs**. It does not contain HCUP
records, extraction, cohort construction, cleaning, population-file preparation,
figure rendering or manuscript formatting. The model registry is a specification
file, not patient data. Keep all research inputs and outputs outside this checkout.

Scope of this analysis snapshot: the adult reference fits are for five
separate age bands. It does not implement the later pooled 18+ extension or
the later annualised table presentation. Do not average age-specific rate
forecasts to construct a pooled adult model.

## Start here

Run from the directory containing this README. The examples require R with
`forecast` and `strucchange`. They do not read or write study data.

```sh
Rscript --vanilla demo.R
Rscript --vanilla 99_synthetic_smoke_test.R
```

The example generates an artificial encounter-based series, estimates its survey
covariance, fits one fixed SARIMA model and reports cumulative departures and
seasonal benchmarks. It illustrates the computation, not the study results.
The [synthetic checks](99_synthetic_smoke_test.R) exercise all numbered R
modules, including transformed forecasts, survey draws, paired comparisons
and input rejection. Prophet is tested if installed; otherwise a skip is
printed. Append `--full` for the slower pre-onset candidate grids. This
tests the calculation, not recovery of any real estimate or manual decision.
The optional grids include unsuccessful trials. Optimiser and invertibility
warnings can occur during the search; a test pass does not certify every
candidate. Review fit status, convergence, roots and forecast validity for
the retained model separately. A failed assertion is not a passing test.
The Stata and Python routines are separate from this R test.

The R analyses were checked with R 4.5.1, forecast 9.0.2 and strucchange 1.6-0.
Prophet is optional (`prophet` 1.1.7). The optional Python covariance module
uses NumPy. The Stata programs use Stata 15.1 syntax. No automatic downloads.

## Refit a reported model

The entry point is [05_analysis.R](05_analysis.R). It loads the fitting and
interval functions. Neither loading it nor estimating a series launches a search.
For example, given a prepared data frame `x` and matrix `V`:

```r
source("05_analysis.R")
spec <- model_spec("NEDS", overall, "All-encounter")
ans <- estimate_series(x, spec, V)
ans$diagnostics
ans$monthly
ans$cumulative
```

- `x`: 96 ordered rows, January 2016 to December 2023. Columns: `date`
  (first of month, Date or ISO format) and `rate` (unrounded weighted rate per
  100,000 residents or all-cause encounters). Months 1-50 are the baseline.
- `V`: 46 by 46 design covariance of observed **rates**, not counts or standard
  errors, in March 2020 to December 2023 order. Keep within-year covariances;
  the analysis assumes independent survey years. Use the full annual hospital
  roster, including zero contributions. Treat populations as fixed. Account for
  case/all-encounter covariance when the denominator is survey-estimated.
- `population`: optional 96 monthly population totals for converting crude
  population-rate differences to encounter counts. Annual descriptive rates
  use all eligible records, including those without a valid month. Monthly
  analyses require a valid month for both cases and encounter denominators.

[locked_models.csv](locked_models.csv) keys each fit by database, series,
denominator and role. The default is `final` (87 specifications). Four
`historical comparator` rows are separately selected poisoning-only models.
Use the orders, drift and transformation together; the coefficients are refitted.
This is an analysis implementation, not a raw-to-publication pipeline.
Use `source("path/to/05_analysis.R", chdir = TRUE)` when calling from another
directory. Do not replace the registry with the output of a search.

## Model selection versus reproduction

[locked_models.csv](locked_models.csv) records the reported specifications.
It is not a prospective protocol. The code below separates numerical
replay from additional checks. None of the searches writes a model into
the registry. Pass **only January 2016-February 2020** to the searches:
no subsequent observed rates enter the rankings. The original candidate
reports also contained post-onset summaries. These were not inputs to the
numerical ranking; replay cannot establish historical blinding.

### Four overall paediatric series

A non-stepwise `auto.arima` proposal contributed an order to an explicit
grid, not starting parameter values. Each retained model matched the
lowest BIC within its eligible d=0, D=1 pool (period 12), breaking ties
by lower normalised baseline RMSE. Both forecast and fit objects had to
be returned. The original screen checked individual AR and MA coefficient
magnitudes, including seasonal terms (<0.99), Ljung-Box P at lags 12 and
24 (>0.05) and residual OLS-CUSUM P (>0.05 when available). The replay
uses the archived precision: four decimals for P and two for BIC and
normalised RMSE. This rule is not applied to all subgroups.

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

The historical screen did not require an explicit zero optimiser code.
The additional `verified` check requires code zero, admissible expanded
AR and MA roots, finite BIC and normalised RMSE, and 46 finite,
nonnegative forecasts. It does not change `selected`. The original drift
route uses a time regressor with CSS-ML on the complete baseline; the
no-drift route uses direct ML with `transform.pars = FALSE`. Their starting
values and parameter constraints need not agree. See [02_sarima.R](02_sarima.R).

### Subgroup and sensitivity decisions

| Series or comparison | Scope of the decision |
| --- | --- |
| Original adolescent shortlist | Among up to eight eligible d=0, D=1 fits by BIC, score those within two BIC units of the minimum. Add the BIC, 6- and 12-month holdout RMSE ranks and half the complexity rank. A diagnostic-limited fallback is flagged. This was not a general subgroup rule. |
| NIS ages 10-12 | Separate Box-Cox (0.25) per resident and log(1+rate) per admission specifications. No cross-scale BIC comparison. |
| NIS unintentional poisoning, NEDS males and NIS females (per resident) | Manual review retained eligible alternatives to the lowest BIC. The first review considered fit and parsimony; the other two used multiple criteria. The records do not establish one common numerical cut-off for these decisions. |
| NEDS ages 16-17 per all ED visits | The initial search recorded only (0,0,5)(1,1,0)[12] with drift as eligible with d=0, D=1. Restoring the training series to fitted objects allowed additional no-drift forecasts in the revision. The revised registry uses (1,0,0)(1,1,0)[12] without drift, the lowest-BIC eligible model in the same differencing class in the pre-onset replay. |
| NEDS ages 65-84 per all ED visits | A simpler model was retained despite lag-12 Ljung-Box P below 0.05; it is an exception to the overall screen. |
| Case definitions and transfers | Re-estimate coefficients on the restricted baseline with the matching primary orders, drift and scale. The separately selected poisoning-only specifications are historical comparators. |
| All-cause volume | A separate low-order search uses pre-onset holdouts, favouring lower complexity among fits within 5% of the minimum eligible CV RMSE. |

[03_selection_checks.R](03_selection_checks.R) provides `age_shortlist()`
and `check_neds_16_17()`, both taking only the 50 baseline rows.
`age_shortlist()` distinguishes `bic_leader` from `selected`; see
`scores` for the rank components, `diagnostic_limited` for an empty
eligible pool, and `reason` for a fallback without complete holdouts.

The focused 16-17 check shortlists up to 12 fits **within** each scale and (d,D) class
by BIC, normalised RMSE and complexity. It calculates both holdouts
before sorting. `recommended` compares complete 12- then 6-month RMSEs
on the original scale, followed by complexity. `annual_bic_leader` is
the lowest-BIC eligible d=0, D=1 fit, not the holdout leader. This is
the specification used in the revised appendix and Figure 3. The search
does not modify the registry. When updating from the former specification,
recompute the monthly forecasts, uncertainty intervals, age contrast
and annual expectation; do not supply the former saved point forecasts.
Undifferenced linear trends include an intercept.

`check_nis_drift(primary, poisoning_only)` is a distinct fixed-order
comparison of two 96-month population-rate frames, not a search. BIC
is compared **within** each definition using a common CSS-ML method.
Only the subsequent departure calculation uses the 46 observed months.
Exploratory search outputs and individual records are not included.

For registered fits both expanded AR and MA polynomials are checked before
use and after any same-order ML retry. Intentional differencing roots are
not included. A minimum modulus at or below 1 fails; no terms means an
infinite minimum. The `near_unit` flag (minimum at most 1.00001) calls for
review, not an automatic new order. These checks are distinct from the
historical individual-coefficient screen. The original all-cause search
retains its stricter margin. Toxicity-series Ljung-Box checks count all
fitted coefficients (including a drift or mean), capped at lag minus one;
the all-cause screen counts only AR and MA terms, including seasonal terms.

## Other analyses

Source the required module after `05_analysis.R`. All results are returned in
memory. Use the unit, series and period definitions in the manuscript.

| File | Analysis and inputs |
| --- | --- |
| [01_survey_estimation.do](01_survey_estimation.do) | Stata survey totals and their joint covariance, ratios, and clinical percentage-point contrasts. Run once to define programs. Supply prepared indicators, positive weights, strata and PSU identifiers, with survey year accounted for in pooled identifiers. |
| [01_descriptive.R](01_descriptive.R) | Period counts and rates, annual rates, month completeness, mutually exclusive coding groups, age standardisation and survey scores. |
| [survey_covariance.py](survey_covariance.py) | Optional covariance calculations only. Supply weighted PSU-by-month contributions and numeric strata, or joint count covariance ordered cases then all encounters. |
| [04_uncertainty.R](04_uncertainty.R) | Monthly forecast prediction intervals and paired cumulative uncertainty intervals. |
| [06_sensitivity.R](06_sensitivity.R) | No-trend benchmarks (96-month covariance), 2023 expected rate, coding definitions, intent reconciliation, alternative supplied populations and prepared transfer exclusions. |
| [07_encounter_volume.R](07_encounter_volume.R) | All-cause volume, paired count-based Das Gupta decomposition and separate birth exclusion. Supply aligned annual covariance blocks or paired cumulative counts. |
| [08_age_contrasts.R](08_age_contrasts.R) | Age-specific counts and paired comparisons. Also source 01_descriptive.R. Use a named list of series with x, spec and, for population series, population. Combine annual age_clusters() lists in chronological order. The two columns of pairs name the numerator and reference series. |
| [09_prophet.R](09_prophet.R) | Alternative additive forecasts and pointwise bands. Supply a 96-month frame and a seed. |

## What is being estimated

The direct cumulative departure is `100 * (sum(O) / sum(E) - 1)` for
monthly rates O and E. This is a ratio of equally weighted monthly means,
not a mean of monthly percentage changes. Table 1 pools annual totals
(including records without valid months). The Das Gupta calculation pools
monthly counts before dividing by all-cause counts. This weights encounter
proportions by volume and uses separately modelled counts; it need not
reconstruct the direct SARIMA rate departure.

Joint 95% uncertainty intervals use 20,000 complete forecast paths paired
with design-based draws of observed post-onset rates. They condition on the
50 baseline rates, model specification and fitted coefficients, including
drift. They omit baseline survey variation, model-selection uncertainty and
coefficient-estimation uncertainty. In contrast, the 12- and 24-month
no-trend comparisons use design-based Fieller CIs from a 96-by-96 rate
covariance, including covariance between the reference and post-onset
months. They and the drift comparison assess sensitivity, not external
validation or correction of parameter uncertainty.

Single-series paths omit the first d+12D
initialisation residuals. Paired age contrasts use the original shared
months 14-50 and common within-stratum hospital resamples. Rao-Wu
resampling needs at least two hospitals in every annual stratum; check the
complete roster before running it. Taylor singleton centring is not a
substitute for a second hospital. The volume decomposition instead uses
paired innovations from months 13-50.

### Transformed NIS rates at ages 10-12

The retained point estimates were calculated before the correction to the
interval residual pool. Both calculations are available explicitly:

| `point_method` | Mean after back-transformation | Single-series UI innovations |
| --- | --- | --- |
| `"reported"` (default, manuscript replay) | 10,000 paths, all 50 centred residuals | 20,000 paths by default, initial residuals excluded |
| `"harmonised"` (audit) | 20,000 paths, initial residuals excluded | Same eligible months as the mean |

Box-Cox (0.25) per resident excludes months 1-12; log(1+rate) per admission
excludes month 1 only. Fitting always uses all 50 months. Each mean is
estimated on a separate random stream (seed 73101), applying the inverse
transformation and the original zero floor to each path. At each horizon
the transformed-series UI paths are back-transformed and rescaled to the
chosen mean. The two modes do not alter untransformed forecasts. The
paired age analysis retains its common 14-50 innovation window in both
modes. To propagate a changed point method consistently, also specify it
in `population_scenario()` and `age_contrasts()`; omit saved transformed
means in harmonised mode, including `series[[k]]$expected`.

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

Pointwise SARIMA PIs use forecast draws alone. Their raw limits are retained,
including negative lower limits possible with additive errors. For a
nonnegative plot, `display_monthly_pi(ans$monthly)` adds separate display
columns without changing the paths, raw limits or cumulative estimates.
Prophet retains its original nonnegative display bands. It uses monthly
dates only, additive yearly seasonality (order 10 and 25 candidate trend
changepoints in the tested version), and no daily or weekly seasonality.
`yearly_order = 3L` or `4L` is an optional check, not the reported setting.

## Numerical reproducibility

For exact Monte Carlo replay, the optional `reference` and `sign_reference`
matrices align simulated draws with the original random-number streams while
leaving the target covariance unchanged. `expected` can align a previously
saved unrounded mean only after a refit check. These private inputs are not
included. Covariance symmetry is checked in R with tolerance 1e-8.
Different BLAS/LAPACK builds can reverse eigenvector signs or rotate a
repeated eigenspace. With the same seed these changes can alter individual
draws and finite-simulation quantiles without changing the target covariance.
Monte Carlo error generally decreases with the inverse square root of the
number of draws; a last-digit match is not guaranteed. Use `sessionInfo()`
and `extSoftVersion()` to record the local numerical environment. A
non-reportable ratio interval is returned as missing, not as zero. Apply
disclosure checks to all estimates before distribution.
