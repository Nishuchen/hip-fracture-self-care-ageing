cdm_required_columns <- function() {
  if (exists("required_cdm_columns", mode = "function")) {
    return(required_cdm_columns())
  }
  c(
    "id", "k", "age_base", "sex", "urban_rural", "edu_lvl", "marital_grp",
    "wealth_q", "grip_base_z", "bmi_base_grp", "comorb_base", "cvd_dm_new",
    "joint_pain", "fall_prev", "mob_lim", "depress_bin", "mvpa", "y_comp",
    "y_hipfx", "d_death", "sample_wt", "imp_id"
  )
}

age_minimum <- function() {
  if (exists("protocol", inherits = TRUE) && !is.null(protocol$eligibility$min_age)) {
    return(as.numeric(protocol$eligibility$min_age))
  }
  60
}

assert_integer_whole <- function(x, col, cohort, imp_id) {
  if (!is.numeric(x) && !is.integer(x)) {
    stop(sprintf("cohort=%s imp_id=%s 列 %s 必须为整数型数值。", cohort, imp_id, col), call. = FALSE)
  }
  bad <- which(!is.na(x) & abs(x - round(x)) > sqrt(.Machine$double.eps))
  if (length(bad) > 0L) {
    stop(sprintf("cohort=%s imp_id=%s 列 %s 存在非整数值。", cohort, imp_id, col), call. = FALSE)
  }
  invisible(TRUE)
}

assert_binary_integer_nonmissing <- function(dt, cols, cohort, imp_id) {
  for (col in cols) {
    x <- dt[[col]]
    if (anyNA(x)) {
      stop(sprintf("cohort=%s imp_id=%s 列 %s 存在缺失。", cohort, imp_id, col), call. = FALSE)
    }
    assert_integer_whole(x, col, cohort, imp_id)
    bad <- unique(x[!(x %in% c(0L, 1L))])
    if (length(bad) > 0L) {
      stop(sprintf(
        "cohort=%s imp_id=%s 列 %s 存在非 0/1 取值。",
        cohort, imp_id, col
      ), call. = FALSE)
    }
  }
  invisible(TRUE)
}

assert_baseline_constant <- function(dt, cohort, imp_id) {
  baseline_cols <- c(
    "age_base", "sex", "urban_rural", "edu_lvl", "marital_grp", "wealth_q",
    "grip_base_z", "bmi_base_grp", "comorb_base"
  )

  for (col in baseline_cols) {
    bad_n <- dt[, .(n_unique = uniqueN(get(col))), by = id][n_unique > 1L, .N]
    if (bad_n > 0L) {
      stop(sprintf(
        "cohort=%s imp_id=%s 基线列 %s 在个体内发生变化（个体数=%s）。",
        cohort, imp_id, col, bad_n
      ), call. = FALSE)
    }
  }

  min_age <- age_minimum()
  bad_age <- dt[k == 0L & (is.na(age_base) | age_base < min_age), .N]
  if (bad_age > 0L) {
    stop(sprintf(
      "cohort=%s imp_id=%s 基线年龄不满足 >= %s（个体数=%s）。",
      cohort, imp_id, min_age, bad_age
    ), call. = FALSE)
  }

  invisible(TRUE)
}

assert_one_imp_cdm <- function(dt_imp, cohort, imp_id,
                               active_nodes = c("cvd_dm_new", "joint_pain", "fall_prev",
                                                "mob_lim", "depress_bin", "mvpa")) {
  data.table::setDT(dt_imp)

  if (nrow(dt_imp) == 0L) {
    stop(sprintf("cohort=%s imp_id=%s 无数据。", cohort, imp_id), call. = FALSE)
  }

  if (!is.character(dt_imp$id)) {
    stop(sprintf("cohort=%s imp_id=%s id 必须为字符型。", cohort, imp_id), call. = FALSE)
  }
  if (anyNA(dt_imp$id) || any(trimws(dt_imp$id) == "")) {
    stop(sprintf("cohort=%s imp_id=%s id 存在空值或空字符串。", cohort, imp_id), call. = FALSE)
  }

  if (anyNA(dt_imp$k)) {
    stop(sprintf("cohort=%s imp_id=%s k 存在缺失。", cohort, imp_id), call. = FALSE)
  }
  assert_integer_whole(dt_imp$k, "k", cohort, imp_id)
  dt_imp[, k := as.integer(k)]
  if (any(!(dt_imp$k %in% 0L:4L))) {
    stop(sprintf("cohort=%s imp_id=%s k 必须在 0..4。", cohort, imp_id), call. = FALSE)
  }

  if (anyNA(dt_imp$imp_id)) {
    stop(sprintf("cohort=%s imp_id=%s imp_id 存在缺失。", cohort, imp_id), call. = FALSE)
  }
  assert_integer_whole(dt_imp$imp_id, "imp_id", cohort, imp_id)
  dt_imp[, imp_id := as.integer(imp_id)]
  if (any(dt_imp$imp_id < 1L)) {
    stop(sprintf("cohort=%s imp_id=%s imp_id 必须 >= 1。", cohort, imp_id), call. = FALSE)
  }
  if (data.table::uniqueN(dt_imp$imp_id) != 1L || unique(dt_imp$imp_id) != as.integer(imp_id)) {
    stop(sprintf("cohort=%s imp_id=%s 分层子集含混杂 imp_id。", cohort, imp_id), call. = FALSE)
  }

  if (!is.numeric(dt_imp$sample_wt)) {
    stop(sprintf("cohort=%s imp_id=%s sample_wt 必须为数值。", cohort, imp_id), call. = FALSE)
  }
  if (anyNA(dt_imp$sample_wt) || any(!is.finite(dt_imp$sample_wt)) || any(dt_imp$sample_wt <= 0)) {
    stop(sprintf("cohort=%s imp_id=%s sample_wt 必须为正且有限，且非缺失。", cohort, imp_id), call. = FALSE)
  }

  dup <- dt_imp[, .N, by = .(id, k)][N > 1L]
  if (nrow(dup) > 0L) {
    stop(sprintf("cohort=%s imp_id=%s (id,k) 存在重复。", cohort, imp_id), call. = FALSE)
  }

  bad_start <- dt_imp[, .(k0 = min(k)), by = id][k0 != 0L, .N]
  if (bad_start > 0L) {
    stop(sprintf("cohort=%s imp_id=%s 存在 min(k) != 0 的个体数=%s。", cohort, imp_id, bad_start), call. = FALSE)
  }

  seq_check <- dt_imp[order(id, k), {
    .(bad = (.N > 1L) && any(diff(k) != 1L))
  }, by = id]
  bad_n <- seq_check[bad == TRUE, .N]
  if (bad_n > 0L) {
    stop(sprintf(
      "cohort=%s imp_id=%s 存在跳波个体数=%s（k 必须按 1 递增）。",
      cohort,
      imp_id,
      bad_n
    ), call. = FALSE)
  }

  assert_binary_integer_nonmissing(
    dt_imp,
    cols = unique(c(active_nodes, "y_comp", "y_hipfx", "d_death")),
    cohort = cohort,
    imp_id = imp_id
  )
  # Inactive auxiliary nodes may be NA for a cohort (e.g., CHARLS MVPA), but if
  # populated they must still obey the 0/1 contract.
  aux <- setdiff(c("cvd_dm_new", "joint_pain", "fall_prev", "mob_lim", "depress_bin", "mvpa"), active_nodes)
  for (v in aux) {
    x <- dt_imp[[v]]
    if (!all(is.na(x))) {
      if (any(!is.na(x) & !(x %in% c(0L, 1L)))) stop(sprintf("cohort=%s imp_id=%s 非活动列 %s 存在非 0/1 取值。", cohort, imp_id, v), call. = FALSE)
    }
  }

  if (dt_imp[y_hipfx == 1L & y_comp != 1L, .N] > 0L) {
    stop(sprintf("cohort=%s imp_id=%s 存在 y_hipfx=1 但 y_comp!=1 的记录。", cohort, imp_id), call. = FALSE)
  }

  absorb_bad <- dt_imp[order(id, k), {
    .(bad = any(diff(cvd_dm_new) < 0L))
  }, by = id][bad == TRUE, .N]
  if (absorb_bad > 0L) {
    stop(sprintf("cohort=%s imp_id=%s cvd_dm_new 非吸收态（个体数=%s）。", cohort, imp_id, absorb_bad), call. = FALSE)
  }

  assert_baseline_constant(dt_imp, cohort, imp_id)

  base_bad <- dt_imp[k == 0L & (y_comp == 1L | d_death == 1L), .N]
  if (base_bad > 0L) {
    stop(sprintf(
      "cohort=%s imp_id=%s 基线(k=0)出现结局/死亡（个体数=%s）。",
      cohort, imp_id, base_bad
    ), call. = FALSE)
  }

  terminal <- dt_imp[(y_comp == 1L | d_death == 1L), .(terminal_k = min(k)), by = id]
  if (nrow(terminal) > 0L) {
    after_terminal <- terminal[dt_imp, on = "id", allow.cartesian = TRUE][k > terminal_k, .N]
    if (after_terminal > 0L) {
      stop(sprintf(
        "cohort=%s imp_id=%s 结局/死亡后仍有后续行（记录数=%s）。请先在适配层按首次终点截断后再验。",
        cohort, imp_id, after_terminal
      ), call. = FALSE)
    }
  }

  overlap <- dt_imp[y_comp == 1L & d_death == 1L, .N]
  summary <- list(
    cohort = cohort,
    imp_id = as.integer(imp_id),
    n_id = data.table::uniqueN(dt_imp$id),
    n_person_period = nrow(dt_imp),
    n_ycomp_death_overlap = overlap
  )

  message(sprintf(
    "[assert_cdm_valid] cohort=%s imp_id=%s n_id=%s person_period=%s overlap=%s",
    summary$cohort,
    summary$imp_id,
    summary$n_id,
    summary$n_person_period,
    summary$n_ycomp_death_overlap
  ))

  summary
}

assert_cdm_valid <- function(dt, cohort = "unknown", by_imp_id = TRUE, active_nodes = NULL) {
  data.table::setDT(dt)
  if (is.null(active_nodes)) active_nodes <- c("cvd_dm_new", "joint_pain", "fall_prev", "mob_lim", "depress_bin", "mvpa")
  stopifnot(all(active_nodes %in% cdm_required_columns()))

  if (!nrow(dt) || anyNA(dt$imp_id) || any(!is.finite(dt$imp_id)) || any(dt$imp_id < 1L | dt$imp_id != as.integer(dt$imp_id))) {
    stop(sprintf("cohort=%s imp_id 非法：空表或存在 NA/非有限/小于1/非整数值。", cohort), call. = FALSE)
  }

  req_cols <- cdm_required_columns()
  missing_cols <- setdiff(req_cols, names(dt))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "cohort=%s 缺少 CDM 必需列: %s",
      cohort,
      paste(missing_cols, collapse = ", ")
    ), call. = FALSE)
  }

  if (by_imp_id) {
    imp_values <- sort(unique(as.integer(dt$imp_id)))
    summaries <- lapply(imp_values, function(imp) {
      assert_one_imp_cdm(dt[imp_id == imp], cohort = cohort, imp_id = imp, active_nodes = active_nodes)
    })
  } else {
    summaries <- list(assert_one_imp_cdm(dt, cohort = cohort, imp_id = 1L, active_nodes = active_nodes))
  }

  invisible(list(
    cohort = cohort,
    by_imp_id = by_imp_id,
    n_imp = length(summaries),
    imp_summaries = summaries
  ))
}
