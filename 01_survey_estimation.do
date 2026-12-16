version 15.1
* Statistical estimators for prepared, in-memory survey data.
* Load this file once. No file discovery, diagnosis recoding or cohort setup.
* All returned counts and results are internal until disclosure review.

* One database and calendar year per call, including zero-contribution units.
* Pass a list of existing numeric domain indicators. Examples: indicators
* for Table 1 characteristics; or 12 case and 12 all-encounter month totals.
* Use r(V) jointly: do not estimate numerator and denominator in separate runs.
capture program drop apap_totals
program define apap_totals, rclass
    version 15.1
    syntax varlist(numeric min=1), PSU(varname numeric) STRATA(varname numeric) WEIGHT(varname numeric)
    assert !missing(`psu', `strata', `weight') & `weight' > 0
    foreach v of local varlist {
        assert !missing(`v')
    }
    quietly svyset `psu' [pweight=`weight'], strata(`strata') singleunit(centered)
    quietly svy: total `varlist'
    tempname b V n
    matrix `b' = e(b)
    matrix `V' = e(V)
    local df = e(df_r)
    local k : word count `varlist'
    matrix `n' = J(1, `k', 0)
    matrix colnames `n' = `varlist'
    local j = 0
    foreach v of local varlist {
        local ++j
        quietly count if `v' == 1
        matrix `n'[1,`j'] = r(N)
    }
    return matrix b = `b'
    return matrix V = `V'
    return matrix n = `n'
    return scalar df = `df'
end

* For a multiyear period add annual b, V and design df independently
* before calling this program. Use scale(100) for a proportion expressed
* as a percentage; scale(100000) for cases per 100,000 encounters.
capture program drop apap_ratio
program define apap_ratio, rclass
    version 15.1
    syntax, TOTALS(name) COV(name) NUM(integer) DEN(integer) DF(real) [SCALE(real 100)]
    tempname C H R V q
    scalar `C' = `totals'[1,`num']
    scalar `H' = `totals'[1,`den']
    if missing(`C', `H', `df') | `H' <= 0 | `df' <= 0 error 498
    scalar `R' = `C' / `H'
    scalar `V' = (`cov'[`num',`num'] + `R'^2 * `cov'[`den',`den'] ///
        - 2 * `R' * `cov'[`num',`den']) / `H'^2
    if `V' < -1e-12 | missing(`V') error 498
    scalar `V' = max(0,`V')
    scalar `q' = invttail(`df',0.025)
    return scalar estimate = `scale' * `R'
    return scalar se = `scale' * sqrt(`V')
    return scalar lower = `scale' * (`R' - `q' * sqrt(`V'))
    return scalar upper = `scale' * (`R' + `q' * sqrt(`V'))
end

* Clinical outcomes: one outcome and one prepared domain per call.
* psu() and strata() are survey-year-specific identifiers. period() is
* 0 in 2016-2019 and the calendar year thereafter. domain() identifies
* eligible encounters with a known outcome; use the index domain for NRD.
* Example outcomes: ED admission/transfer, coded inpatient complications,
* death, and 30-day all-cause readmission. Pass only available target years.
capture program drop apap_clinical
program define apap_clinical, rclass
    version 15.1
    syntax varname(numeric), DOMAIN(varname numeric) PERIOD(varname numeric) ///
        PSU(varname numeric) STRATA(varname numeric) WEIGHT(varname numeric) YEARS(numlist integer)
    assert !missing(`psu', `strata', `weight', `period') & `weight' > 0
    assert inlist(`domain',0,1)
    assert inlist(`varlist',0,1) if `domain' == 1
    quietly svyset `psu' [pweight=`weight'], strata(`strata') singleunit(centered)
    quietly svy, subpop(`domain'): regress `varlist' ib0.`period'
    tempname results
    local k : word count `years'
    matrix `results' = J(`k', 10, .)
    matrix colnames `results' = year base_pct base_lo base_hi target_pct target_lo target_hi diff_pp diff_lo diff_hi
    local j = 0
    foreach t of numlist `years' {
        local ++j
        matrix `results'[`j',1] = `t'
        quietly lincom _cons
        matrix `results'[`j',2] = (100*r(estimate), 100*r(lb), 100*r(ub))
        quietly count if `domain' == 1 & `period' == `t'
        if r(N) > 0 {
            quietly lincom _cons + `t'.`period'
            matrix `results'[`j',5] = (100*r(estimate), 100*r(lb), 100*r(ub))
            quietly lincom `t'.`period'
            matrix `results'[`j',8] = (100*r(estimate), 100*r(lb), 100*r(ub))
        }
    }
    return matrix estimates = `results'
end
