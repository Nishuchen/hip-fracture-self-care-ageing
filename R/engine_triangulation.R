triangulation_node_order_default <- function() {
  c("cvd_dm_new", "joint_pain", "fall_prev", "mob_lim", "depress_bin", "mvpa")
}

triangulation_required_columns <- function() {
  c(
    "id", "k", "age_base", "sex", "urban_rural", "edu_lvl", "marital_grp",
    "wealth_q", "grip_base_z", "bmi_base_grp", "comorb_base",
    "cvd_dm_new", "joint_pain", "fall_prev", "mob_lim", "depress_bin", "mvpa",
    "y_comp", "y_hipfx", "d_death", "sample_wt", "imp_id"
  )
}

tri_pick_first <- function(nms, candidates) {
  hit <- intersect(candidates, nms)
  if (!length(hit)) return(NA_character_)
  hit[[1L]]
}

tri_prepare_dt <- function(dt, cohort = "unknown") {
  data.table::setDT(dt)
  miss <- setdiff(triangulation_required_columns(), names(dt))
  if (length(miss)) stop("triangulation 输入缺少列: ", paste(miss, collapse = ", "))

  assert_cdm_valid(dt, cohort = cohort)

  if (uniqueN(dt$imp_id)!=1L || ('cohort' %in% names(dt) && uniqueN(dt$cohort)!=1L))
    stop('Triangulation requires one cohort and one imputation')
  x <- data.table::copy(dt)
  x[, id := as.character(id)]
  x[, k := as.integer(k)]
  data.table::setorder(x, id, k)

  x[, `:=`(
    cvd_dm_new = as.integer(cvd_dm_new),
    joint_pain = as.integer(joint_pain),
    fall_prev = as.integer(fall_prev),
    mob_lim = as.integer(mob_lim),
    depress_bin = as.integer(depress_bin),
    mvpa = as.integer(mvpa),
    y_comp = as.integer(y_comp),
    y_hipfx = as.integer(y_hipfx),
    d_death = as.integer(d_death)
  )]

  x[, lag1_mvpa := data.table::shift(mvpa, n = 1L, type = "lag", fill = 0L), by = id]
  # Align ties with NICE and the IPCW calibration (death first).
  x[, y_comp_work := y_comp * (1L-d_death)]
  x[, d_death_work := d_death]

  x
}

tri_counts <- function(dt) {
  list(
    n = data.table::uniqueN(dt$id),
    n_event = dt[, as.integer(any(y_comp_work == 1L)), by = id][, sum(V1)],
    n_comp = dt[, as.integer(any(d_death_work == 1L)), by = id][, sum(V1)],
    time_horizon = max(dt$k, na.rm = TRUE)
  )
}

tri_standardize_output <- function(x, cohort, imp_id, contrast, engine, note = "") {
  data.table::setDT(x)
  cols <- c(
    "cohort", "imp_id", "strategy", "contrast", "engine",
    "estimate", "estimate_lo", "estimate_hi", "se",
    "rr_vs_S0", "rr_lo", "rr_hi",
    "ard_vs_S0", "ard_lo", "ard_hi",
    "n", "n_event", "n_comp", "time_horizon", "seed", "note"
  )

  for (nm in setdiff(cols, names(x))) {
    if (nm %in% c("cohort", "strategy", "contrast", "engine", "note")) {
      x[, (nm) := ""]
    } else if (nm == "imp_id") {
      x[, (nm) := NA_integer_]
    } else {
      x[, (nm) := NA_real_]
    }
  }

  cohort_val <- as.character(cohort)
  imp_val <- as.integer(imp_id)
  contrast_val <- as.character(contrast)
  engine_val <- as.character(engine)
  note_val <- as.character(note)

  x[, `:=`(
    cohort = cohort_val,
    imp_id = imp_val,
    contrast = contrast_val,
    engine = engine_val,
    note = note_val
  )]

  x[, ..cols]
}

tri_validate_strategy_set <- function(tab, engine) {
  s <- sort(unique(as.character(tab$strategy)))
  need <- c("S0", "S1", "S2", "S3")
  if (nrow(tab)!=4L || !identical(s, need)) {
    stop("engine=", engine, " 缺失策略或策略标签异常: ", paste(s, collapse = ","))
  }
  if (any(!is.finite(tab$estimate) | tab$estimate<0 | tab$estimate>1) ||
      any(!is.finite(tab$rr_vs_S0)) || any(!is.finite(tab$ard_vs_S0)))
    stop('Non-finite or invalid triangulation estimate: ',engine)
  invisible(TRUE)
}

tri_run_fit_nice <- function(dt, nsimul, seed, contrast = c("total_effect", "cde"),
                             cov_order = NULL, round = 0L) {
  contrast <- match.arg(contrast)
  if (!exists("fit_nice", mode = "function")) {
    stop("未找到 fit_nice()，请先 source('R/engine_gformula.R')")
  }

  args <- list(
    dt = dt,
    nsimul = as.integer(nsimul),
    seed = as.integer(seed),
    compevent_cens = identical(contrast, "cde"),
    sim_data_b = FALSE,
    round = as.integer(round)
  )
  if (!is.null(cov_order)) args$cov_order <- cov_order

  out <- do.call(fit_nice, args)
  sm <- data.table::as.data.table(out$summary)
  if (!nrow(sm)) stop("fit_nice 返回空 summary")
  if (!all(c("strategy", "risk", "rr", "ard") %in% names(sm))) {
    stop("fit_nice$summary 缺少 strategy/risk/rr/ard")
  }

  risk_lo_col <- tri_pick_first(names(sm), c("risk_lo", "estimate_lo", "lo"))
  risk_hi_col <- tri_pick_first(names(sm), c("risk_hi", "estimate_hi", "hi"))
  rr_lo_col <- tri_pick_first(names(sm), c("rr_lo", "rr_lcl", "rr_ci_lo"))
  rr_hi_col <- tri_pick_first(names(sm), c("rr_hi", "rr_ucl", "rr_ci_hi"))
  ard_lo_col <- tri_pick_first(names(sm), c("ard_lo", "rd_lo", "ard_lcl"))
  ard_hi_col <- tri_pick_first(names(sm), c("ard_hi", "rd_hi", "ard_ucl"))

  z <- sm[, .(
    strategy = as.character(strategy),
    estimate = as.numeric(risk),
    estimate_lo = if (!is.na(risk_lo_col)) as.numeric(get(risk_lo_col)) else NA_real_,
    estimate_hi = if (!is.na(risk_hi_col)) as.numeric(get(risk_hi_col)) else NA_real_,
    se = if (!is.na(risk_lo_col) && !is.na(risk_hi_col)) {
      (as.numeric(get(risk_hi_col)) - as.numeric(get(risk_lo_col))) / (2 * stats::qnorm(0.975))
    } else {
      NA_real_
    },
    rr_vs_S0 = as.numeric(rr),
    rr_lo = if (!is.na(rr_lo_col)) as.numeric(get(rr_lo_col)) else NA_real_,
    rr_hi = if (!is.na(rr_hi_col)) as.numeric(get(rr_hi_col)) else NA_real_,
    ard_vs_S0 = as.numeric(ard),
    ard_lo = if (!is.na(ard_lo_col)) as.numeric(get(ard_lo_col)) else NA_real_,
    ard_hi = if (!is.na(ard_hi_col)) as.numeric(get(ard_hi_col)) else NA_real_
  )]

  tri_validate_strategy_set(z, "gformula_nice")
  z
}

tri_engine_formula <- function(outcome_var) {
  stats::as.formula(paste0(
    outcome_var,
    " ~ age_base + sex + urban_rural + edu_lvl + marital_grp + wealth_q + ",
    "grip_base_z + bmi_base_grp + comorb_base + cvd_dm_new + joint_pain + ",
    "fall_prev + mob_lim + depress_bin + mvpa + lag1_mvpa"
  ))
}

tri_extract_ice <- function(fit_obj, engine_label) {
  sm <- data.table::as.data.table(summary(fit_obj), keep.rownames = "row_name")
  if (!nrow(sm)) stop("gfoRmulaICE summary 为空")

  rr_lo_col <- grep("^RR .*Lower Bound$", names(sm), value = TRUE)
  rr_hi_col <- grep("^RR .*Upper Bound$", names(sm), value = TRUE)
  rd_lo_col <- grep("^RD .*Lower Bound$", names(sm), value = TRUE)
  rd_hi_col <- grep("^RD .*Upper Bound$", names(sm), value = TRUE)
  risk_lo_col <- grep("ICE Risk .*Lower Bound$", names(sm), value = TRUE)
  risk_hi_col <- grep("ICE Risk .*Upper Bound$", names(sm), value = TRUE)

  risk_col <- {
    cand <- grep("ICE", names(sm), value = TRUE)
    if (length(cand)) cand[[1L]] else names(sm)[3L]
  }
  sm[, strategy := sub("\\s*\\(.*\\)$", "", row_name)]
  sm[strategy == "Natural Course", strategy := "S0"]

  out <- sm[, .(
    strategy = as.character(strategy),
    estimate = as.numeric(get(risk_col)),
    estimate_lo = if (length(risk_lo_col)) as.numeric(get(risk_lo_col[[1L]])) else NA_real_,
    estimate_hi = if (length(risk_hi_col)) as.numeric(get(risk_hi_col[[1L]])) else NA_real_,
    se = if (length(risk_lo_col) && length(risk_hi_col)) {
      (as.numeric(get(risk_hi_col[[1L]])) - as.numeric(get(risk_lo_col[[1L]]))) / (2 * stats::qnorm(0.975))
    } else {
      NA_real_
    },
    rr_vs_S0 = as.numeric(`Risk Ratio`),
    rr_lo = if (length(rr_lo_col)) as.numeric(get(rr_lo_col[[1L]])) else NA_real_,
    rr_hi = if (length(rr_hi_col)) as.numeric(get(rr_hi_col[[1L]])) else NA_real_,
    ard_vs_S0 = as.numeric(`Risk Difference`),
    ard_lo = if (length(rd_lo_col)) as.numeric(get(rd_lo_col[[1L]])) else NA_real_,
    ard_hi = if (length(rd_hi_col)) as.numeric(get(rd_hi_col[[1L]])) else NA_real_
  )]

  out <- out[strategy %in% c("S0", "S1", "S2", "S3")]
  tri_validate_strategy_set(out, engine_label)
  out
}

tri_run_gformulaice <- function(dt, seed,
                                contrast = c("total_effect", "cde"),
                                estimator = c("pool", "strat"),
                                nsamples = 0L,
                                verbose = FALSE) {
  if (!requireNamespace("gfoRmulaICE", quietly = TRUE)) stop("缺少 gfoRmulaICE 包")

  contrast <- match.arg(contrast)
  estimator <- match.arg(estimator)

  dat <- data.table::copy(dt)
  data.table::setorder(dat, id, k)

  if (min(dat$k, na.rm = TRUE) != 0L) stop("gfoRmulaICE 需要 k 从 0 开始")
  kmax <- max(dat$k, na.rm = TRUE)
  comp_eff <- if (identical(contrast, "total_effect")) 1 else 0

  cond <- "joint_pain == 1 | fall_prev == 1 | mob_lim == 1"

  if (identical(estimator, "pool")) {
    fit <- gfoRmulaICE::ice(
      data = as.data.frame(dat),
      time_points = as.integer(kmax + 1L),
      id = "id",
      time_name = "k",
      outcome_name = "y_comp_work",
      compevent_name = "d_death_work",
      comp_effect = comp_eff,
      outcome_model = tri_engine_formula("y_comp_work"),
      competing_model = tri_engine_formula("d_death_work"),
      ref_idx = 0,
      estimator = gfoRmulaICE::pool(hazard = FALSE),
      int_descript = c("S1", "S2", "S3"),
      intervention1.mvpa = list(gfoRmulaICE::static(1)),
      intervention2.mvpa = list(gfoRmulaICE::dynamic(
        condition = "joint_pain == 1 | fall_prev == 1 | mob_lim == 1",
        strategy_before = gfoRmulaICE::natural_course(),
        strategy_after = gfoRmulaICE::static(1),
        absorb = TRUE
      )),
      intervention3.mvpa = list(gfoRmulaICE::dynamic(
        condition = "joint_pain == 1 | fall_prev == 1 | mob_lim == 1",
        strategy_before = gfoRmulaICE::natural_course(),
        strategy_after = gfoRmulaICE::static(1),
        absorb = TRUE
      )),
      intervention3.depress_bin = list(gfoRmulaICE::dynamic(
        condition = "joint_pain == 1 | fall_prev == 1 | mob_lim == 1",
        strategy_before = gfoRmulaICE::natural_course(),
        strategy_after = gfoRmulaICE::static(0),
        absorb = TRUE
      )),
      nsamples = as.integer(nsamples),
      seed = as.integer(seed),
      verbose = isTRUE(verbose)
    )
  } else {
    fit <- gfoRmulaICE::ice(
      data = as.data.frame(dat),
      time_points = as.integer(kmax + 1L),
      id = "id",
      time_name = "k",
      outcome_name = "y_comp_work",
      compevent_name = "d_death_work",
      comp_effect = comp_eff,
      outcome_model = tri_engine_formula("y_comp_work"),
      competing_model = tri_engine_formula("d_death_work"),
      ref_idx = 0,
      estimator = gfoRmulaICE::strat(hazard = FALSE),
      int_descript = c("S1", "S2", "S3"),
      intervention1.mvpa = list(gfoRmulaICE::static(1)),
      intervention2.mvpa = list(gfoRmulaICE::dynamic(
        condition = "joint_pain == 1 | fall_prev == 1 | mob_lim == 1",
        strategy_before = gfoRmulaICE::natural_course(),
        strategy_after = gfoRmulaICE::static(1),
        absorb = TRUE
      )),
      intervention3.mvpa = list(gfoRmulaICE::dynamic(
        condition = "joint_pain == 1 | fall_prev == 1 | mob_lim == 1",
        strategy_before = gfoRmulaICE::natural_course(),
        strategy_after = gfoRmulaICE::static(1),
        absorb = TRUE
      )),
      intervention3.depress_bin = list(gfoRmulaICE::dynamic(
        condition = "joint_pain == 1 | fall_prev == 1 | mob_lim == 1",
        strategy_before = gfoRmulaICE::natural_course(),
        strategy_after = gfoRmulaICE::static(0),
        absorb = TRUE
      )),
      nsamples = as.integer(nsamples),
      seed = as.integer(seed),
      verbose = isTRUE(verbose)
    )
  }

  tri_extract_ice(fit, engine_label = paste0("gformulaICE_", estimator))
}

tri_make_lmtp_wide <- function(dt) {
  x <- data.table::copy(dt)
  data.table::setorder(x, id, k)

  kmax <- max(x$k, na.rm = TRUE)
  if (kmax < 1L) stop("lmtp 至少需要 k>=1")

  baseline_cols <- c(
    "age_base", "sex", "urban_rural", "edu_lvl", "marital_grp",
    "wealth_q", "grip_base_z", "bmi_base_grp", "comorb_base"
  )

  # 先构建逐波删失：k<kmax 时，若无终点且 k+1 未观测则 C_k=0；
  # k==kmax 时，有该波记录或此前已终点则 C_k=1，否则 0。
  x[, C := as.integer(
    k == kmax |
      y_comp_work == 1L |
      d_death_work == 1L |
      !is.na(data.table::shift(k, type = "lead"))
  ), by = id]

  vars <- c("mvpa", "depress_bin", "joint_pain", "fall_prev", "mob_lim", "cvd_dm_new", "C", "d_death_work", "y_comp_work")
  wide <- data.table::dcast(x, id ~ k, value.var = vars)

  base <- unique(x[k == 0L, c("id", baseline_cols), with = FALSE], by = "id")
  wide <- merge(wide, base, by = "id", all.x = TRUE)

  follow_k <- 0:kmax
  for (k in follow_k[follow_k >= 1L]) {
    dcol <- paste0("d_death_work_", k)
    ycol <- paste0("y_comp_work_", k)
    ccol <- paste0("C_", k)

    dprev <- wide[[paste0("d_death_work_", k - 1L)]]
    yprev <- wide[[paste0("y_comp_work_", k - 1L)]]

    idx_d <- !is.na(dprev) & dprev == 1L
    if (any(idx_d)) wide[idx_d, (dcol) := 1L]
    if (any(idx_d)) wide[idx_d, (ycol) := 0L]
    if (any(idx_d)) wide[idx_d, (ccol) := 1L]

    idx_y <- !is.na(yprev) & yprev == 1L
    if (any(idx_y)) wide[idx_y, (dcol) := 0L]
    if (any(idx_y)) wide[idx_y, (ycol) := 1L]
    if (any(idx_y)) wide[idx_y, (ccol) := 1L]

    wide[is.na(get(ccol)), (ccol) := 0L]
  }

  # 保证基线节点存在
  wide[is.na(C_0), C_0 := 0L]
  wide[is.na(y_comp_work_0), y_comp_work_0 := 0L]
  wide[is.na(d_death_work_0), d_death_work_0 := 0L]

  num_cols <- setdiff(names(wide), c("id", baseline_cols))
  wide[, (num_cols) := lapply(.SD, as.numeric), .SDcols = num_cols]

  trt <- lapply(follow_k, function(k) c(paste0("depress_bin_", k), paste0("mvpa_", k)))
  time_vary <- lapply(follow_k, function(k) c(
    paste0("cvd_dm_new_", k), paste0("joint_pain_", k),
    paste0("fall_prev_", k), paste0("mob_lim_", k)
  ))

  list(
    data = as.data.frame(wide),
    follow_k = follow_k,
    baseline = baseline_cols,
    trt = trt,
    time_vary = time_vary,
    outcomes = paste0("y_comp_work_", follow_k),
    compete = paste0("d_death_work_", follow_k),
    cens = paste0("C_", follow_k)
  )
}

tri_lmtp_shifted <- function(wide_obj, strategy = c("S0", "S1", "S2", "S3")) {
  strategy <- match.arg(strategy)
  d <- data.table::as.data.table(wide_obj$data)

  kmax <- max(wide_obj$follow_k)
  ever <- rep(FALSE, nrow(d))

  for (k in 0:kmax) {
    jp <- d[[paste0("joint_pain_", k)]]
    fp <- d[[paste0("fall_prev_", k)]]
    ml <- d[[paste0("mob_lim_", k)]]

    red <- (jp == 1) | (fp == 1) | (ml == 1)
    red[is.na(red)] <- FALSE
    ever <- ever | red

    mv <- paste0("mvpa_", k)
    dp <- paste0("depress_bin_", k)

    if (identical(strategy, "S1")) {
      d[[mv]] <- 1
    } else if (identical(strategy, "S2")) {
      d[[mv]][ever] <- 1
    } else if (identical(strategy, "S3")) {
      d[[mv]][ever] <- 1
      d[[dp]][ever] <- 0
    }
  }

  # check_shifted_data 约束：shifted 中全部 cens 必须为 1
  for (cc in wide_obj$cens) d[[cc]] <- 1

  as.data.frame(d)
}

tri_lmtp_single <- function(wide_obj, estimator = c("tmle", "sdr"), shifted_df,
                            folds = 2L,
                            learners_outcome = c("SL.glm", "SL.glmnet", "SL.ranger"),
                            learners_trt = c("SL.glm", "SL.glmnet", "SL.ranger")) {
  if (!requireNamespace("lmtp", quietly = TRUE)) stop("缺少 lmtp 包")

  estimator <- match.arg(estimator)
  fun <- if (identical(estimator, "tmle")) lmtp::lmtp_tmle else lmtp::lmtp_sdr

  n <- nrow(wide_obj$data)
  folds_use <- max(1L, min(as.integer(folds), n))

  do.call(fun, list(
    data = wide_obj$data,
    trt = wide_obj$trt,
    outcome = wide_obj$outcomes,
    baseline = wide_obj$baseline,
    time_vary = wide_obj$time_vary,
    cens = wide_obj$cens,
    compete = wide_obj$compete,
    shifted = shifted_df,
    mtp = TRUE,
    outcome_type = "survival",
    folds = folds_use,
    learners_outcome = learners_outcome,
    learners_trt = learners_trt,
    control = lmtp::lmtp_control(.info = FALSE)
  ))
}

tri_run_lmtp <- function(dt, estimator = c("tmle", "sdr"), folds = 2L,
                         learners_outcome = c("SL.glm", "SL.glmnet", "SL.ranger"),
                         learners_trt = c("SL.glm", "SL.glmnet", "SL.ranger")) {
  if (!requireNamespace("lmtp", quietly = TRUE)) stop("缺少 lmtp 包")

  estimator <- match.arg(estimator)
  wide <- tri_make_lmtp_wide(dt)

  as_risk_row <- function(tb, strategy) {
    surv <- as.numeric(tb$estimate[1L])
    surv_lo <- as.numeric(tb$conf.low[1L])
    surv_hi <- as.numeric(tb$conf.high[1L])
    data.table::data.table(
      strategy = strategy,
      estimate = 1 - surv,
      estimate_lo = 1 - surv_hi,
      estimate_hi = 1 - surv_lo,
      se = as.numeric(tb$std.error[1L])
    )
  }

  fit_s0 <- tri_lmtp_single(
    wide_obj = wide,
    estimator = estimator,
    shifted_df = tri_lmtp_shifted(wide, "S0"),
    folds = folds,
    learners_outcome = learners_outcome,
    learners_trt = learners_trt
  )
  s0 <- as_risk_row(data.table::as.data.table(generics::tidy(fit_s0)), "S0")

  rows <- list(S0 = s0)

  for (s in c("S1", "S2", "S3")) {
    fit_s <- tri_lmtp_single(
      wide_obj = wide,
      estimator = estimator,
      shifted_df = tri_lmtp_shifted(wide, s),
      folds = folds,
      learners_outcome = learners_outcome,
      learners_trt = learners_trt
    )
    rows[[s]] <- as_risk_row(data.table::as.data.table(generics::tidy(fit_s)), s)
  }

  out <- data.table::rbindlist(rows, use.names = TRUE, fill = FALSE)
  risk0 <- out[strategy == "S0", estimate]
  if (!length(risk0) || !is.finite(risk0)) stop("lmtp 风险尺度 S0 无法计算")

  out[, rr_vs_S0 := if (risk0 > 0) estimate / risk0 else NA_real_]
  out[, ard_vs_S0 := estimate - risk0]
  out[, `:=`(rr_lo = NA_real_, rr_hi = NA_real_, ard_lo = NA_real_, ard_hi = NA_real_)]
  out[strategy == "S0", `:=`(rr_vs_S0 = 1, ard_vs_S0 = 0, rr_lo = 1, rr_hi = 1, ard_lo = 0, ard_hi = 0)]

  tri_validate_strategy_set(out, paste0("lmtp_", estimator))
  out
}

triangulation_main <- function(dt, cohort, imp_id,
                               nsimul = protocol$estimation$mc_size_calibration,
                               seed = protocol$estimation$seed,
                               contrast = c("total_effect", "cde"),
                               engines = c("gformula_nice", "gformulaICE_pool", "lmtp_tmle"),
                               lmtp_folds = 2L,
                               lmtp_learners_outcome = c("SL.glm", "SL.glmnet", "SL.ranger"),
                               lmtp_learners_trt = c("SL.glm", "SL.glmnet", "SL.ranger"),
                               cov_order = NULL,
                               round = 0L,
                               ice_nsamples = 0L) {
  contrast <- match.arg(contrast)
  x <- tri_prepare_dt(dt, cohort = cohort)
  cnt <- tri_counts(x)

  run_one <- function(engine_name) {
    set.seed(as.integer(seed))
    z <- switch(
      engine_name,
      gformula_nice = tri_run_fit_nice(x, nsimul = nsimul, seed = seed, contrast = contrast, cov_order = cov_order, round = round),
      gformulaICE_pool = tri_run_gformulaice(x, seed = seed, contrast = contrast, estimator = "pool", nsamples = ice_nsamples),
      gformulaICE_strat = tri_run_gformulaice(x, seed = seed, contrast = contrast, estimator = "strat", nsamples = ice_nsamples),
      lmtp_tmle = tri_run_lmtp(
        x,
        estimator = "tmle",
        folds = lmtp_folds,
        learners_outcome = lmtp_learners_outcome,
        learners_trt = lmtp_learners_trt
      ),
      lmtp_sdr = tri_run_lmtp(
        x,
        estimator = "sdr",
        folds = lmtp_folds,
        learners_outcome = lmtp_learners_outcome,
        learners_trt = lmtp_learners_trt
      ),
      stop("未知 engine: ", engine_name)
    )

    z[, `:=`(
      n = cnt$n,
      n_event = cnt$n_event,
      n_comp = cnt$n_comp,
      time_horizon = cnt$time_horizon,
      seed = as.integer(seed)
    )]

    tri_standardize_output(
      z,
      cohort = cohort,
      imp_id = imp_id,
      contrast = contrast,
      engine = engine_name
    )
  }

  status_rows <- list()
  result_rows <- list()

  for (eng in engines) {
    one <- tryCatch(
      run_one(eng),
      error = function(e) {
        status_rows[[eng]] <<- data.table::data.table(
          engine = eng,
          ok = FALSE,
          message = conditionMessage(e)
        )
        NULL
      }
    )

    if (!is.null(one)) {
      status_rows[[eng]] <- data.table::data.table(engine = eng, ok = TRUE, message = "")
      result_rows[[eng]] <- one
    }
  }

  status <- data.table::rbindlist(status_rows, fill = TRUE, use.names = TRUE)
  if (!nrow(status)) stop("triangulation_main 未产生任何引擎状态")

  failed <- status[ok == FALSE]
  if (nrow(failed)) {
    msg <- paste(sprintf("%s: %s", failed$engine, failed$message), collapse = " | ")
    stop("主互证失败并阻断：", msg)
  }

  out <- data.table::rbindlist(result_rows, fill = TRUE, use.names = TRUE)
  if (!nrow(out)) stop("主互证结果为空")

  for (eng in engines) {
    tri_validate_strategy_set(out[engine == eng], eng)
  }

  list(table = out, status = status)
}

triangulation_sensitivity <- function(dt, cohort, imp_id,
                                      nsimul = protocol$estimation$mc_size_bootstrap,
                                      seed = protocol$estimation$seed,
                                      round = 0L) {
  x <- tri_prepare_dt(dt, cohort = cohort)

  default_order <- if (exists("NODE_NAMES", inherits = TRUE)) NODE_NAMES else triangulation_node_order_default()
  reorder_order <- default_order[c(1, 3, 2, 4, 5, 6)]

  scenarios <- list(
    list(id = "main_total", label = "Main total effect", contrast = "total_effect", cov_order = default_order),
    list(id = "cde_competing_censor", label = "CDE with competing as censor", contrast = "cde", cov_order = default_order),
    list(id = "cov_order_swap23", label = "Swap node order 2<->3", contrast = "total_effect", cov_order = reorder_order)
  )

  raw <- lapply(scenarios, function(sc) {
    z <- tri_run_fit_nice(
      dt = x,
      nsimul = nsimul,
      seed = as.integer(seed),
      contrast = sc$contrast,
      cov_order = sc$cov_order,
      round = round
    )
    z[, `:=`(scenario_id = sc$id, scenario_label = sc$label)]
    z
  })

  tab <- data.table::rbindlist(raw, use.names = TRUE, fill = FALSE)
  ref <- tab[scenario_id == "main_total", .(strategy, rr_ref = rr_vs_S0, ard_ref = ard_vs_S0)]
  tab <- merge(tab, ref, by = "strategy", all.x = TRUE)

  tab[, `:=`(
    cohort = cohort,
    imp_id = as.integer(imp_id),
    engine = "gformula_nice",
    delta_rr_vs_main = rr_vs_S0 - rr_ref,
    delta_ard_vs_main = ard_vs_S0 - ard_ref,
    seed = as.integer(seed),
    note = ""
  )]

  tab[, .(
    cohort, imp_id, scenario_id, scenario_label, strategy, engine,
    estimate, estimate_lo, estimate_hi,
    rr_vs_S0, ard_vs_S0,
    delta_rr_vs_main, delta_ard_vs_main,
    seed, note
  )]
}

triangulation_subgroup <- function(dt, cohort, imp_id,
                                   subgroup_vars = c("sex", "urban_rural"),
                                   min_n = 40L,
                                   nsimul = protocol$estimation$mc_size_bootstrap,
                                   seed = protocol$estimation$seed,
                                   round = 0L) {
  x <- tri_prepare_dt(dt, cohort = cohort)
  out <- list()

  for (sv in subgroup_vars) {
    if (!sv %in% names(x)) next
    levels <- unique(x[[sv]])
    levels <- levels[!is.na(levels)]

    for (lv in levels) {
      sub <- x[get(sv) == lv]
      if (data.table::uniqueN(sub$id) < min_n) next

      z <- tri_run_fit_nice(
        dt = sub,
        nsimul = nsimul,
        seed = seed,
        contrast = "total_effect",
        round = round
      )
      cnt <- tri_counts(sub)

      z[, `:=`(
        cohort = cohort,
        imp_id = as.integer(imp_id),
        subgroup_var = sv,
        subgroup_level = as.character(lv),
        contrast = "total_effect",
        engine = "gformula_nice",
        n = cnt$n,
        n_event = cnt$n_event,
        seed = as.integer(seed)
      )]

      out[[paste0(sv, "::", lv)]] <- z[, .(
        cohort, imp_id, subgroup_var, subgroup_level,
        strategy, contrast, engine,
        estimate, estimate_lo, estimate_hi,
        rr_vs_S0, ard_vs_S0,
        n, n_event, seed
      )]
    }
  }

  if (!length(out)) return(data.table::data.table())
  data.table::rbindlist(out, use.names = TRUE, fill = TRUE)
}

tri_prepare_nco_dt <- function(dt, nco_var, cohort_tag = "nco") {
  x <- data.table::copy(dt)
  if (anyNA(x[[nco_var]])) stop("NCO 变量存在缺失: ", nco_var)

  if (!is.numeric(x[[nco_var]]) || !all(x[[nco_var]] %in% c(0L,1L))) stop('Expected a binary negative control: ',nco_var)
  x[, y_comp := as.integer(get(nco_var))]
  if (any(x[k==0L,y_comp]==1L)) stop('Prevalent negative control at baseline: ',nco_var)
  x[, y_hipfx := 0L]

  term <- x[(y_comp == 1L | d_death == 1L), .(term_k = min(k)), by = id]
  x <- merge(x, term, by = "id", all.x = TRUE)
  x <- x[is.na(term_k) | k <= term_k]
  x[, term_k := NULL]

  data.table::setorder(x, id, k)
  assert_cdm_valid(x, cohort = cohort_tag)

  x[, y_comp_work := as.integer(y_comp)]
  x[, d_death_work := data.table::fifelse(is.na(d_death), 0L, as.integer(d_death))]
  x
}

triangulation_nco <- function(dt, cohort, imp_id,
                              nco_vars = character(),
                              nsimul = protocol$estimation$mc_size_bootstrap,
                              seed = protocol$estimation$seed,
                              round = 0L) {
  x <- tri_prepare_dt(dt, cohort = cohort)
  nco_vars <- unique(nco_vars)
  nco_vars <- nco_vars[nco_vars %in% names(x)]
  if (!length(nco_vars)) return(data.table::data.table())

  out <- list()
  for (nv in nco_vars) {
    tmp <- tri_prepare_nco_dt(x, nco_var = nv, cohort_tag = paste0(cohort, "_", nv, "_nco"))

    z <- tri_run_fit_nice(
      dt = tmp,
      nsimul = nsimul,
      seed = seed,
      contrast = "total_effect",
      round = round
    )

    z[, `:=`(
      cohort = cohort,
      imp_id = as.integer(imp_id),
      nco_name = nv,
      engine = "gformula_nice",
      p_value = NA_real_,
      seed = as.integer(seed),
      note = ""
    )]

    out[[nv]] <- z[, .(
      cohort, imp_id, nco_name, strategy, engine,
      estimate, estimate_lo, estimate_hi,
      rr_vs_S0, ard_vs_S0, p_value, seed, note
    )]
  }

  data.table::rbindlist(out, use.names = TRUE, fill = TRUE)
}

triangulation_evalue_from_main <- function(strategy_table,
                                           cohort,
                                           seed = protocol$estimation$seed,
                                           true_value = 1) {
  if (!requireNamespace("EValue", quietly = TRUE)) stop("缺少 EValue 包")

  dt <- data.table::as.data.table(strategy_table)
  req <- c("strategy", "rr", "rr_lo", "rr_hi")
  miss <- setdiff(req, names(dt))
  if (length(miss)) stop("策略表缺少 EValue 所需列: ", paste(miss, collapse = ", "))

  dt <- dt[strategy %in% c("S1", "S2", "S3")]
  if (!nrow(dt)) return(data.table::data.table())
  if (any(!is.finite(dt$rr_lo) | !is.finite(dt$rr_hi))) stop("策略表 CI 缺失，无法计算 EValue")

  out <- lapply(seq_len(nrow(dt)), function(i) {
    r <- dt[i]
    ev <- EValue::evalues.RR(est = r$rr, lo = r$rr_lo, hi = r$rr_hi, true = true_value)
    lo_raw <- as.numeric(ev["E-values", "lower"])
    hi_raw <- as.numeric(ev["E-values", "upper"])
    closest <- if (!is.na(lo_raw)) lo_raw else hi_raw

    data.table::data.table(
      cohort = as.character(cohort),
      imp_id = NA_integer_,
      strategy = as.character(r$strategy),
      effect_scale = "RR",
      estimate = as.numeric(r$rr),
      estimate_lo = as.numeric(r$rr_lo),
      estimate_hi = as.numeric(r$rr_hi),
      true_value = as.numeric(true_value),
      evalue_point = as.numeric(ev["E-values", "point"]),
      evalue_lo = lo_raw,
      evalue_hi = hi_raw,
      evalue_ci_closest_null = as.numeric(closest),
      seed = as.integer(seed)
    )
  })

  data.table::rbindlist(out, use.names = TRUE, fill = FALSE)
}

run_triangulation_bundle <- function(dt, cohort, imp_id,
                                     nsimul_main = protocol$estimation$mc_size_calibration,
                                     nsimul_sens = protocol$estimation$mc_size_bootstrap,
                                     seed = protocol$estimation$seed,
                                     engines = c("gformula_nice", "gformulaICE_pool", "lmtp_tmle"),
                                     subgroup_vars = c("sex", "urban_rural"),
                                     nco_vars = character(),
                                     lmtp_folds = 2L,
                                     lmtp_learners_outcome = c("SL.glm", "SL.glmnet", "SL.ranger"),
                                     lmtp_learners_trt = c("SL.glm", "SL.glmnet", "SL.ranger"),
                                     round = 0L,
                                     ice_nsamples = 0L) {
  main_obj <- triangulation_main(
    dt = dt,
    cohort = cohort,
    imp_id = imp_id,
    nsimul = nsimul_main,
    seed = seed,
    contrast = "total_effect",
    engines = engines,
    lmtp_folds = lmtp_folds,
    lmtp_learners_outcome = lmtp_learners_outcome,
    lmtp_learners_trt = lmtp_learners_trt,
    round = round,
    ice_nsamples = ice_nsamples
  )

  sens <- triangulation_sensitivity(
    dt = dt,
    cohort = cohort,
    imp_id = imp_id,
    nsimul = nsimul_sens,
    seed = seed,
    round = round
  )

  subgroup <- triangulation_subgroup(
    dt = dt,
    cohort = cohort,
    imp_id = imp_id,
    subgroup_vars = subgroup_vars,
    nsimul = nsimul_sens,
    seed = seed,
    round = round
  )

  nco <- triangulation_nco(
    dt = dt,
    cohort = cohort,
    imp_id = imp_id,
    nco_vars = nco_vars,
    nsimul = nsimul_sens,
    seed = seed,
    round = round
  )

  list(
    main = main_obj$table,
    engine_status = main_obj$status,
    sensitivity = sens,
    subgroup = subgroup,
    nco = nco
  )
}
