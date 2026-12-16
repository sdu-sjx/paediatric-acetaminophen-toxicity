# Source 05_analysis.R first. The all-cause population-rate models were
# chosen separately from the toxicity series. This optional pre-onset-only
# search evaluates short holdouts ending by February 2020. Among fits with
# acceptable lag-12 residuals and CV RMSE within 5% of the minimum it favours
# lower complexity, then lower error. The routine analysis uses locked fits.
check_volume_selection <- function(baseline) {
  check_rates(baseline,study_dates[pre])
  v <- baseline$rate
  lb<-function(f)Box.test(residuals(f),lag=12,type="Ljung-Box",fitdf=sum(f$arma[1:4]))$p.value
  # Preserve the original, more conservative all-cause selection margin.
  stable<-function(f) usable_fit(f) && !arma_roots(f)$near_unit
  stopifnot(length(v)==50)
  grid<-expand.grid(p=0:1,q=0:1,P=0:1,Q=0:1,D=0:1,drift=0:1)
  grid<-subset(grid,p+q+P+Q<=2 & (D==1|P+Q>0) & (D==1|drift==0))
  fit<-function(v,r)tryCatch(suppressWarnings(forecast::Arima(ts(v,start=c(2016,1),frequency=12),
    order=c(r$p,0,r$q),seasonal=list(order=c(r$P,r$D,r$Q),period=12),include.mean=r$D==0,
    include.drift=r$drift==1,method="ML",optim.control=list(maxit=1000))),error=function(e)NULL)
  fits<-vector("list",nrow(grid));grid$rmse<-grid$LB12<-grid$aicc<-NA_real_
  for(i in seq_len(nrow(grid))){
    r<-grid[i,];f<-fit(v,r);if(!stable(f)) next
    er<-numeric()
    for(n in c(32L,38L,44L)){
      h<-min(12L,50L-n);ff<-fit(v[seq_len(n)],r)
      if(!stable(ff)){er<-NA_real_;break}
      e<-tryCatch(as.numeric(forecast::forecast(ff,h=h)$mean),error=function(e)NA_real_)
      er<-c(er,e-v[n+seq_len(h)])
    }
    fits[[i]]<-f;grid$rmse[i]<-sqrt(mean(er^2));grid$LB12[i]<-lb(f);grid$aicc[i]<-f$aicc
  }
  ok<-which(is.finite(grid$rmse)&is.finite(grid$LB12)&grid$LB12>=.05)
  stopifnot(length(ok)>0)
  near<-ok[grid$rmse[ok]<=1.05*min(grid$rmse[ok])]
  k<-with(grid[near,],order(p+q+P+Q+drift+(D==0),rmse))[1];i<-near[k]
  grid$selected<-seq_len(nrow(grid))==i;list(f=fits[[i]],grid=grid)
}

# Two-factor Das Gupta decomposition. Inputs are time-pooled counts, not
# monthly rate sums. Contributions in percentage points add exactly to
# the reconstructed departure, not necessarily to the direct SARIMA result.
das_gupta <- function(co, ce, ho, he) {
    stopifnot(length(co) > 0L, length(unique(lengths(list(co,ce,ho,he)))) == 1L,
              all(is.finite(c(co,ce,ho,he))), min(co,ce,ho,he) > 0)
    x <- co/ce; y <- he/ho
    a <- 50*(x-1)*(1+y); b <- 50*(y-1)*(1+x); total <- 100*(x*y-1)
    stopifnot(max(abs(a+b-total)) < 1e-9)
    cbind(numerator_pp = a, denominator_pp = b, reconstructed_pct = total)
}

# Paired draws are never sorted or permuted independently.
decompose_counts <- function(point, draws) {
    nm <- c("C_O","C_E","H_O","H_E")
    stopifnot(all(nm %in% names(point)), all(nm %in% colnames(draws)), nrow(draws)>1L)
    est <- das_gupta(point[["C_O"]], point[["C_E"]], point[["H_O"]], point[["H_E"]])
    d <- das_gupta(draws[,"C_O"], draws[,"C_E"], draws[,"H_O"], draws[,"H_E"])
    ci <- apply(d,2,q95)
    data.frame(component = colnames(est), estimate = unname(est[1,]),
               ui_lower = unname(ci[1,]), ui_upper = unname(ci[2,]))
}

# One covariance block per year, ordered by series then month, with the
# first block covering March-December 2020. Approximate the joint survey
# distribution on the correlation scale for numerical stability.
volume_errors <- function(blocks, db, B = 20000L, reference = NULL) {
    keys <- c("overall","intentional","unintentional","volume",if (db == "NIS") "no_birth")
    stopifnot(length(blocks)==4L, is.null(reference) || length(reference)==4L)
    out <- setNames(lapply(keys, function(k) matrix(0,46L,B)), keys)
    for (i in seq_len(4L)) {
        yr <- 2019L + i
        ix <- which(as.integer(format(study_dates[post],"%Y")) == yr)
        V <- blocks[[i]]
        stopifnot(nrow(V)==length(keys)*length(ix), all(diag(V)>0))
        sd <- sqrt(diag(V))
        # Apply the same scaling to both matrices. Even last-bit changes
        # in the reference can reverse eigenvectors for a fixed seed.
        old <- if (!is.null(reference)) {
            s0 <- sqrt(diag(reference[[i]]))
            reference[[i]] / outer(s0,s0)
        } else NULL
        err <- sd * survey_errors(V/outer(sd,sd), 20261122L + yr + 100L*(db=="NIS"),
                                  B, reference = old)
        for (k in seq_along(keys))
            out[[k]][ix,] <- err[(k-1)*length(ix)+seq_along(ix),,drop=FALSE]
    }
    out
}

# Rates are per resident except for the NIS direct no-birth rate, which
# uses all non-birth admissions. 'errors' must be paired across series.
encounter_volume <- function(db, rates, population, errors) {
    names_map <- c(overall = overall, intentional = "Intentional self-harm",
                   unintentional = "Unintentional poisoning",
                   volume = "All-cause encounter volume per population")
    if (db == "NIS") names_map["no_birth"] <- "Exclude in-hospital live births"
    stopifnot(all(names(names_map) %in% names(rates)), all(names(names_map) %in% names(errors)),
              length(population) == 96L, all(is.finite(population)), all(population > 0))
    B <- ncol(errors$volume)
    set.seed(611221L + as.integer(db=="NIS"))
    idx <- matrix(sample.int(38L, 46L*B, replace=TRUE), 46L)
    F <- O <- E <- obs <- list()
    for (k in names(names_map)) {
        x <- rates[[k]]
        check_rates(x, study_dates)
        den <- if (k == "no_birth") "All-encounter" else "Population"
        spec <- model_spec(db, names_map[[k]], den)
        p <- path_engine(fit_registered(x[pre,], spec))
        stopifnot(p$drop == 12, identical(dim(errors[[k]]),c(46L,B)))
        # Simultaneous innovations preserve dependence between case and
        # all-cause forecasts. The birth exclusion is a separate direct fit.
        r <- p$r[13:50]
        F[[k]] <- if (k == "no_birth") forecast_paths(p,20260724L,B=B) else
            align_paths(p,matrix((r-mean(r))[idx],46L))
        E[[k]] <- p$E
        O[[k]] <- x$rate[post]
        obs[[k]] <- O[[k]] + errors[[k]]
    }
    out <- list()
    for (w in c("first_year","last_10","total_post")) {
        ix <- periods[[w]]
        scale <- population[post][ix]/1e5
        ss <- function(v) sum(v[ix] * scale)
        cs <- function(m) as.numeric(crossprod(scale,m[ix,,drop=FALSE]))
        ho <- ss(O$volume); he <- ss(E$volume)
        hod <- cs(obs$volume); hed <- cs(F$volume)
        seasonal <- rep(tail(rates$volume$rate[pre],12L),length.out=46L)
        vol <- c(observed=ho, expected=he, percentage=100*(ho/he-1),
                 setNames(q95(100*(hod/hed-1)),c("lower","upper")),
                 seasonal_percentage=100*(ho/ss(seasonal)-1))
        components <- lapply(c("overall","intentional","unintentional"), function(g) {
            point <- c(C_O=ss(O[[g]]), C_E=ss(E[[g]]), H_O=ho, H_E=he)
            draws <- cbind(C_O=cs(obs[[g]]), C_E=cs(F[[g]]), H_O=hod, H_E=hed)
            data.frame(group=g, decompose_counts(point,draws))
        })
        birth <- if (db=="NIS") period_effect(O$no_birth,E$no_birth,F$no_birth,obs$no_birth,ix)
        out[[w]] <- list(volume=vol, decomposition=do.call(rbind, components), no_birth=birth)
    }
    out
}
