# Alternative forecasting method, not a SARIMA candidate. Source
# 05_analysis.R first. The original seeds were 20260807 + series index
# (plus 100 for the revised adolescent age groups).
# NULL reproduces the software's yearly default (order 10 in prophet 1.1.7).
# A numeric order is an optional comparison, not a search over observed effects.
prophet_sensitivity <- function(x, seed, windows=periods, yearly_order=NULL) {
    if (!requireNamespace("prophet", quietly=TRUE)) stop("Install prophet.")
    check_rates(x,study_dates)
    if (!is.null(yearly_order))
        stopifnot(is.numeric(yearly_order), length(yearly_order)==1L, is.finite(yearly_order),
                  yearly_order>=1, yearly_order==floor(yearly_order))
    yearly <- if (is.null(yearly_order)) TRUE else yearly_order
    train <- data.frame(ds=study_dates[pre], y=x$rate[pre])
    set.seed(seed)
    model <- prophet::prophet(train, yearly.seasonality=yearly, weekly.seasonality=FALSE,
                              daily.seasonality=FALSE, seasonality.mode="additive",
                              interval.width=0.95)
    future <- prophet::make_future_dataframe(model, periods=46L, freq="month", include_history=TRUE)
    set.seed(seed)
    fc <- predict(model, future)
    m <- match(study_dates[post],as.Date(fc$ds))
    stopifnot(!anyNA(m),all(is.finite(fc$yhat[m])))
    monthly <- data.frame(date=study_dates[post],observed=x$rate[post],expected=fc$yhat[m],
                          pi_lower=pmax(0,fc$yhat_lower[m]), pi_upper=pmax(0,fc$yhat_upper[m]))
    # Do not sum marginal bounds to form a cumulative prediction interval.
    estimates <- lapply(names(windows),function(w) {
        ix <- windows[[w]]
        stopifnot(length(ix)>0,all(ix %in% 1:46), !anyDuplicated(ix))
        obs <- sum(monthly$observed[ix])
        exp <- sum(monthly$expected[ix])
        data.frame(period=w,observed=obs,expected=exp,
                   departure_pct=if (exp>0) 100*(obs/exp-1) else NA_real_)
    })
    list(monthly=monthly,cumulative=do.call(rbind,estimates),
         yearly_order=model$seasonalities$yearly$fourier.order,
         candidate_changepoints=length(model$changepoints))
}
