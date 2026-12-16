# Rscript --vanilla 99_synthetic_smoke_test.R [--full]
# Entirely simulated; no writes, network, HCUP data or private centres.
args <- commandArgs(FALSE)
script <- grep("^--file=", args, value = TRUE)
if (length(script)) setwd(dirname(normalizePath(sub("^--file=", "", script[1]))))
full <- "--full" %in% commandArgs(TRUE)
fails <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
same <- function(a, b) isTRUE(all.equal(unname(a), unname(b), tolerance = 1e-8))
# Use the same artificial rate and annual covariance blocks as the quick demo.
invisible(capture.output(source("demo.R")))
source("03_selection.R")
source("03_selection_checks.R")
source("07_encounter_volume.R")
source("08_age_contrasts.R")
source("09_prophet.R")
cat("Synthetic checks only. No study results.\n")
stopifnot(nrow(registry)==91L, sum(registry$role=="final")==87L,
          fails(check_rates(x[1:49,],study_dates[pre])),
          fails(model_spec("NIS","Unregistered","Population")))

# 01: one singleton in Taylor estimation is valid, unlike Rao-Wu below.
toy <- matrix(c(2,4,5,1,3,4),3,2)
st <- c(1,1,2)
independent <- tcrossprod(toy[1,]-toy[2,]) + tcrossprod(toy[3,]-colSums(toy)/2)
pop <- rep(1e6,96)
one <- annual_rate(800,1e6,matrix(40),30,TRUE)
V2 <- diag(c(80,4000)); V2[1,2] <- 1e-10
stopifnot(same(survey_cov(toy,st),independent),one["rate"]==80,
          is.finite(annual_rate(800,1e6,V2,30,FALSE)["se"]),
          month_completeness(c(4,5),c(5,5))==90,
          same(table1_period(c(15,25),c(30,50),c(100,300),pop[1:2])[4],20000),
          same(colSums(coding_burden(matrix(1:8,4),c(10,26),pop[1:2])$percent),c(100,100)))
std <- standardise(list(toy,toy,toy),matrix(1e5,3,2),c(.2,.5,.3),st)
stopifnot(same(std$rate,colSums(toy)),same(std$V,independent))

# 02-03: roots of complete AR and MA polynomials, including a counterexample
# in which all individual coefficient magnitudes are below 0.99.
roots <- function(ar,ma) arma_roots(list(model=list(phi=ar,theta=ma)))
stopifnot(!roots(c(.6,.6),0)$roots_ok, !roots(0,c(-.6,-.6))$roots_ok,
          !roots(1,0)$roots_ok, roots(0,0)$roots_ok, roots(0,.999999)$near_unit)
base <- x[pre,]
m <- fit_registered(base,spec)
y <- ts(base$rate,start=c(2016,1),frequency=12)
lin <- fit_sarima_from_spec(y,c(0,0,0),c(0,0,0),include_drift=TRUE,include_mean=TRUE)
probe <- screen_one(y,transform(spec,intercept=0L))
stopifnot(usable_fit(m$fit), probe$roots_ok, "intercept" %in% names(coef(lin)),
          length(predict_sarima(lin))==46L, baseline_breaks(y)$k>=0L,
          fails(check_neds_16_17(x)), nrow(check_nis_drift(x,x))==4L)

# Separate the historical screen, additional checks and holdout rankings.
mock <- data.frame(id=1:6, d=c(0,1,0,0,0,0), D=c(0,1,1,1,1,1),
                   bic=c(-2,-1,0,1,1,NA), nrmse_pct=c(1,1,1,3,2,1),
                   eligible=TRUE, verified=c(TRUE,TRUE,FALSE,TRUE,TRUE,TRUE))
cv <- data.frame(model_order=letters[1:5], complexity=c(1,1,2,1,1),
                 cv12_rmse=c(NA,1,1,2,0), cv6_rmse=c(0,2,1,1,Inf))
nodrift <- fit_sarima_from_spec(y,c(1,0,0),c(0,1,0))
stopifnot(identical(rank_annual(mock)$id,c(3L,5L,4L)),
          identical(rank_annual(mock,verified=TRUE)$id,c(5L,4L)),
          !nrow(rank_annual(transform(mock, verified=FALSE), verified=TRUE)),
          identical(completed_holdouts(cv)$model_order,c("c","b","d")),
          !nrow(completed_holdouts(transform(cv,cv6_rmse=NA_real_))),
          identical(nodrift$x,y), length(predict_sarima(nodrift))==46L,
          fails(screen_baseline(x)), fails(age_shortlist(x)))

# 04-06: paired intervals, transformed point corrections and scenario checks.
B <- 400L
U <- V[post,post]
L <- cov_factor(U,reference=U,sign_reference=U)
stopifnot(same(tcrossprod(L),U), fails(cov_factor(diag(c(1,-1)))))
bad <- U; bad[1,2] <- bad[1,2]+.5
stopifnot(fails(cov_factor(bad)))
a <- estimate_series(x,spec,U,B=B,keep_draws=TRUE)
F <- a$draws$forecast
stopifnot(same(rowMeans(F),a$monthly$expected),all(a$cumulative$reportable),
          same(tail(a$cumulative$departure_pct,1),100*(sum(O[post])/sum(F)*B-1)),
          same(annual_prediction(rowMeans(F),F,rep(1,12),FALSE)[1],mean(rowMeans(F)[35:46])))
raw <- monthly_pi(rep(1,46),matrix(rep(c(-1,3),each=46),46))
shown <- display_monthly_pi(raw)
stopifnot(all(shown$pi_lower_display==0),all(shown$pi_lower<0))
for (tr in c("boxcox_0.25","log1p")) {
    # Simple synthetic orders isolate the transformation, not a study fit.
    s <- transform(spec,transform=tr,p=0L,q=0L,P=0L,Q=0L,
                   d=as.integer(tr=="log1p"),D=as.integer(tr!="log1p"))
    fit <- fit_registered(base,s)
    orig <- path_engine(fit)
    audit <- path_engine(fit,"harmonised")
    stopifnot(orig$point_correction$draws==10000L, audit$point_correction$draws==20000L,
              identical(audit$point_correction$months,seq.int(fit$n_init+1L,50L)),
              fails(check_saved_mean(audit,orig$E)),
              same(rowMeans(forecast_paths(audit,73L,B=B)),audit$E))
}
s <- model_spec("NEDS",overall,"Population")
stopifnot(nrow(seasonal_benchmarks(x,V))==2L,
          nrow(case_comparison(x,"NEDS","Population","First-listed poisoning",U,B=B)$cumulative)==2L,
          nrow(transfer_scenario(x,s,U,B=B)$cumulative)==3L,
          nrow(population_scenario(x,s,pop,pop,survey_errors(U,9L,B)))==6L)
q <- c(overall=80,intentional=30,unintentional=40,residual=10)
stopifnot(intent_reconciliation(q,q)["forecast_nonadditivity"]==0)

# 07: complete, paired all-cause and case series. Check exact additivity.
blocks <- lapply(c(10L,12L,12L,12L),function(n) diag(4L*n)*.001)
ve <- volume_errors(blocks,"NEDS",B=B)
rates <- list(overall=x,intentional=x,unintentional=x,volume=x)
vol <- encounter_volume("NEDS",rates,pop,ve)
z <- vol$total_post$decomposition
stopifnot(nrow(z)==9L,same(z$estimate[1]+z$estimate[2],z$estimate[3]),
          same(das_gupta(120,100,80,100)[1,3],50))

# 08: the same artificial hospital counts enter both members of the pair.
entry <- list(cases=toy,denominator=rep(1e6,2))
stopifnot(fails(age_clusters(st,list(entry,entry))),fails(resample_clusters(list(matrix(0,1,1)),B,2L)))
clusters <- age_clusters(rep(1,3),list(entry,entry))
pair <- list(x=x,spec=s,population=pop)
ac <- age_contrasts("NEDS",list(a=pair,b=pair),clusters,matrix(c("a","b"),1),B=B)
stopifnot(all(abs(unlist(ac$contrasts[4:6])-1)<1e-8),nrow(ac$burden)==2L)

# 09: Prophet is optional and not downloaded by this test.
if (requireNamespace("prophet",quietly=TRUE)) {
    alt <- prophet_sensitivity(x,101L,yearly_order=3L)
    stopifnot(identical(alt$monthly$date,study_dates[post]),isTRUE(alt$yearly_order==3L))
    cat("09: Prophet passed.\n")
} else cat("09: SKIPPED (optional prophet not installed).\n")
if (full) {
    cat("Running optional pre-onset candidate grids; this can take several minutes.\n")
    grid <- check_neds_16_17(base)
    stopifnot(nrow(grid$grid)==882L, nrow(grid$shortlist)>0L,
              all(grid$shortlist$rank_within_class<=12L),
              all(is.finite(grid$recommended$cv12_rmse)), !is.unsorted(grid$recommended$cv12_rmse),
              nrow(age_shortlist(base)$selected)==1L, nrow(screen_baseline(base))>0L,
              sum(check_volume_selection(base)$grid$selected)==1L)
}
cat("PASS: synthetic R checks. Historical selections and study results are not tested here.\n")
