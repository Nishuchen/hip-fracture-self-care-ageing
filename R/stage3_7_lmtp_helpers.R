prep_lmtp_sub <- function(dt, grp) {
  x <- data.table::copy(dt)
  b0 <- x[k==0L, .(id, sex=as.character(sex), wealth_q=as.character(wealth_q))]
  ids <- switch(grp,
    Q1=b0[wealth_q=="1", id], Q4=b0[wealth_q=="4", id],
    Female=b0[sex=="2", id], Male=b0[sex=="1", id])
  x <- x[id %in% ids]
  # tri_prepare_dt requires complete columns; CHARLS mvpa is non-active and largely missing.
  # Fill mvpa only for validation, then drop mvpa from the lmtp treatment set below.
  if ('mvpa' %in% names(x)) x[is.na(mvpa), mvpa := 0L]
  y <- tri_prepare_dt(x, cohort="sub")
  w <- tri_make_lmtp_wide(y)
  keep <- w$baseline[vapply(w$data[w$baseline], function(z) length(unique(z[!is.na(z)]))>1L, logical(1))]
  w$baseline <- keep
  for (v in w$baseline) if (is.factor(w$data[[v]])) w$data[[v]] <- as.integer(factor(w$data[[v]]))
  # CHARLS has no active MVPA and mvpa is largely missing; drop it from treatment set for that cohort
  if ('mvpa' %in% names(dt) && anyNA(dt$mvpa)) {
    w$trt <- lapply(w$trt, function(v) v[!grepl('^mvpa_', v)])
  }
  w
}
run_lmtp_sub <- function(dt, grp, seed) {
  w <- prep_lmtp_sub(dt, grp)
  fit <- lmtp::lmtp_tmle(
    data=w$data, trt=w$trt, outcome=w$outcomes, baseline=w$baseline,
    time_vary=w$time_vary, cens=w$cens, compete=w$compete,
    shifted=tri_lmtp_shifted(w, "S0"), mtp=TRUE, outcome_type="survival", folds=2L,
    learners_outcome=c("SL.glm","SL.glmnet","SL.ranger"),
    learners_trt=c("SL.glm","SL.glmnet","SL.ranger"),
    control=lmtp::lmtp_control(.info=FALSE))
  tb <- data.table::as.data.table(generics::tidy(fit))
  surv <- as.numeric(tb$estimate[1L]); lo <- as.numeric(tb$conf.low[1L]); hi <- as.numeric(tb$conf.high[1L])
  data.table::data.table(group=grp, risk=1-surv, risk_lo=1-hi, risk_hi=1-lo,
                         se=as.numeric(tb$std.error[1L]), n=nrow(w$data),
                         time_horizon=max(w$follow_k))
}
