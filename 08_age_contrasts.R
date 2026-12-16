# Source 01_descriptive.R and 05_analysis.R first. Each annual block is
# aligned across age groups, with rows for the entire PSU roster, including
# hospitals with no cases. Supply post-onset columns only (10, 12, 12, 12).
# Each entry has $cases and $denominator, in the same order as 'series'.
# The study's full annual rosters had no singleton strata in this analysis.
# Unlike Taylor linearisation, Rao-Wu draws n_h - 1 hospitals and rescales
# by n_h/(n_h - 1). Do not silently drop a singleton or invent a partner.
age_clusters <- function(strata, entries) {
    stopifnot(length(entries)>1L, length(strata)>0L, !anyNA(strata))
    if (any(table(as.character(strata)) < 2L))
        stop("Rao-Wu resampling requires at least two PSUs per stratum. Check the full annual roster, including zero-contribution hospitals, and the survey design.")
    fixed <- vapply(entries, function(v) is.null(dim(v$denominator)), TRUE)
    scores <- lapply(seq_along(entries), function(j) {
        v <- entries[[j]]
        stopifnot(is.matrix(v$cases), nrow(v$cases)==length(strata),
                  ncol(v$cases)==ncol(entries[[1]]$cases))
        rowSums(rate_scores(v$cases, v$denominator, fixed[j]))
    })
    counts <- lapply(entries[fixed], function(v) rowSums(v$cases))
    X <- do.call(cbind, c(scores, counts))
    h <- match(strata,unique(strata))
    u <- X - (rowsum(X,h,reorder=FALSE)/tabulate(h))[h,,drop=FALSE]
    # A stratum may be skipped only if its entire centred matrix is zero.
    Filter(function(v) any(v!=0), lapply(split(seq_along(h),h), function(i) u[i,,drop=FALSE]))
}

# Rao-Wu rescaling uses the same hospital multiplicities across columns.
# Input is a list of centred stratum matrices, ordered by year and stratum.
resample_clusters <- function(clusters, B, seed) {
    stopifnot(length(clusters)>0L, B>1L)
    set.seed(seed)
    err <- matrix(0,B,ncol(clusters[[1L]]))
    for (v in clusters) {
        n <- nrow(v)
        if (n < 2L) stop("Rao-Wu resampling cannot use a singleton stratum.")
        stopifnot(ncol(v)==ncol(err), all(is.finite(v)),
                  all(abs(colSums(v)) < 1e-7*pmax(1,colSums(abs(v)))))
        for (b0 in seq(1L,B,by=1000L)) {
            ix <- b0:min(B,b0+999L)
            nb <- length(ix)
            j <- sample.int(n,(n-1L)*nb,replace=TRUE) + rep((seq_len(nb)-1L)*n,each=n-1L)
            w <- matrix(tabulate(j,nb*n),n,nb)
            err[ix,] <- err[ix,,drop=FALSE]+crossprod(w,v)*(n/(n-1L))
        }
    }
    err
}

# Age comparisons are paired ratios of observed-to-expected rate ratios.
# The original paired analysis used a common residual window (months
# 14-50) across all ages. Individual series use their own d+12D cut-off.
age_contrasts <- function(db, series, clusters, pairs, B=20000L,
                          point_method=c("reported", "harmonised")) {
    point_method <- match.arg(point_method)
    id <- match(db,c("NEDS","NIS"))
    stopifnot(!is.na(id),length(series)>1L,!is.null(names(series)),!anyDuplicated(names(series)),
              is.matrix(pairs),ncol(pairs)==2L,all(pairs %in% names(series)))
    K <- length(series)
    den <- vapply(series, function(z) z$spec$denominator, "")
    pop <- which(den=="Population")
    err <- resample_clusters(clusters,B,20261121L+id)
    stopifnot(ncol(err)==K+length(pop))
    set.seed(20261121L+1000L+id)
    draw <- matrix(sample.int(37L,46L*B,replace=TRUE),46L)
    ratio <- matrix(NA_real_,B,K)
    pt <- numeric(K)
    burden <- vector("list",K)
    for (k in seq_len(K)) {
        z <- series[[k]]
        check_rates(z$x,study_dates)
        stopifnot(z$spec$database==db)
        p <- path_engine(fit_registered(z$x[pre,], z$spec), point_method)
        stopifnot(p$drop <= 13L, length(p$r) == 50L)
        p <- check_saved_mean(p, z$expected)
        r <- p$r[14:50]
        F <- align_paths(p,matrix((r-mean(r))[draw],46L))
        O <- z$x$rate[post]
        observed <- sum(O)+err[,k]
        expected <- colSums(F)
        stopifnot(min(observed)>0, min(expected)>0)
        pt[k] <- sum(O)/sum(p$E)
        ratio[,k] <- observed/expected
        if (k %in% pop) {
            stopifnot(length(z$population)==96L,all(is.finite(z$population)),all(z$population>0))
            s <- z$population[post]/1e5
            co <- sum(O*s)
            ce <- sum(p$E*s)
            ci <- q95(co+err[,K+match(k,pop)]-as.numeric(crossprod(s,F)))
            burden[[k]] <- data.frame(series=names(series)[k],observed=co,expected=ce,
                                       difference=co-ce,lower=ci[1],upper=ci[2])
        }
    }
    comparisons <- lapply(seq_len(nrow(pairs)), function(j) {
        k <- match(pairs[j,],names(series))
        stopifnot(k[1]!=k[2],den[k[1]]==den[k[2]])
        ci <- q95(ratio[,k[1]]/ratio[,k[2]])
        data.frame(numerator=pairs[j,1],reference=pairs[j,2],denominator=unname(den[k[1]]),
                   ratio_of_OE=pt[k[1]]/pt[k[2]],lower=ci[1],upper=ci[2])
    })
    list(burden=do.call(rbind,burden), contrasts=do.call(rbind,comparisons))
}
