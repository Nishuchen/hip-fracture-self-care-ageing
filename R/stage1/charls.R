suppressPackageStartupMessages({
  library(data.table)
  library(haven)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

# For a vector of IDs, include NA rows for non-matches without silently dropping them.
# This avoids data.table[i] omitting NA positions and recycling shorter vectors.
match_tbl <- function(tbl, ids, key) {
  pos <- match(ids, tbl[[key]])
  data.table::as.data.table(lapply(tbl, function(col) col[pos]))
}

charls_parse_yesno12 <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 1L
  out[v == 2] <- 0L
  out
}

charls_parse_binary01 <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 1L
  out[v == 0] <- 0L
  out
}

charls_parse_adl_1to4 <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 0L
  out[v %in% c(2, 3, 4)] <- 1L
  out
}

charls_pain_global_yn12 <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 1L
  out[v == 2] <- 0L
  out
}

charls_pain_global_scale15 <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 0L
  out[v %in% c(2, 3, 4, 5)] <- 1L
  out
}

charls_derive_joint_pain <- function(site_dt, global_no = NULL, global_yes = NULL, explicit_zero = FALSE) {
  site_dt <- as.data.table(site_dt)
  if (ncol(site_dt) == 0L) return(rep(NA_integer_, nrow(site_dt)))
  m <- as.matrix(site_dt)
  if (is.null(dim(m))) m <- matrix(m, ncol = 1L)
  joint_codes <- c(11, 12, 13, 14)
  # Keep the row dimension: `%in%` returns a vector, so restore a matrix before rowSums.
  joint_hit <- matrix(m %in% joint_codes, nrow = nrow(m), ncol = ncol(m))
  any_joint <- rowSums(joint_hit, na.rm = TRUE) > 0
  any_obs <- rowSums(!is.na(m)) > 0

  if (explicit_zero) {
    nonjoint_codes <- c(1:10, 15, 16)
    nonjoint_hit <- matrix(m %in% nonjoint_codes, nrow = nrow(m), ncol = ncol(m))
    any_nonjoint <- rowSums(nonjoint_hit, na.rm = TRUE) > 0
    all_zero <- rowSums(m == 0, na.rm = TRUE) == ncol(m) & rowSums(!is.na(m)) == ncol(m)
  } else {
    any_nonjoint <- rowSums(!is.na(m) & !(m %in% joint_codes), na.rm = TRUE) > 0
    all_zero <- rep(FALSE, nrow(m))
  }

  out <- rep(NA_integer_, nrow(m))
  out[any_joint] <- 1L
  out[!any_joint & any_nonjoint] <- 0L
  out[all_zero] <- 0L

  if (!is.null(global_no)) {
    out[is.na(out) & !any_obs & global_no] <- 0L
  }
  if (!is.null(global_yes)) {
    out[is.na(out) & !any_obs & global_yes] <- NA_integer_
  }
  out
}

charls_mvpa_from_yesno <- function(vig, mod) {
  vv <- suppressWarnings(as.numeric(vig))
  mm <- suppressWarnings(as.numeric(mod))
  out <- rep(NA_integer_, length(vv))
  out[vv == 1 | mm == 1] <- 1L
  out[vv == 2 & mm == 2] <- 0L
  out
}

charls_compute_cesd10_w5 <- function(dt, item_vars) {
  stopifnot(all(item_vars %in% names(dt)), length(item_vars) == 10L)
  m <- as.matrix(dt[, ..item_vars])
  storage.mode(m) <- "numeric"
  m[!(m %in% 1:4)] <- NA_real_

  # 正向反分条目：dc020(第5项), dc023(第8项)
  reverse_idx <- c(5L, 8L)
  score <- m
  for (j in seq_len(ncol(score))) {
    if (j %in% reverse_idx) {
      score[, j] <- 4 - score[, j]
    } else {
      score[, j] <- score[, j] - 1
    }
  }

  total <- rowSums(score, na.rm = FALSE)
  out <- rep(NA_integer_, nrow(dt))
  out[!is.na(total) & total >= 10] <- 1L
  out[!is.na(total) & total < 10] <- 0L
  list(score = total, bin = out)
}

charls_absorb_history <- function(x) {
  x <- as.integer(x)
  out <- rep(NA_integer_, length(x))
  ever <- FALSE
  seen_no <- FALSE
  for (i in seq_along(x)) {
    xi <- x[i]
    if (!is.na(xi) && xi == 1L) ever <- TRUE
    if (!is.na(xi) && xi == 0L) seen_no <- TRUE
    if (ever) {
      out[i] <- 1L
    } else if (seen_no) {
      out[i] <- 0L
    } else {
      out[i] <- NA_integer_
    }
  }
  out
}

charls_parse_wave_spec <- function(x) {
  x <- trimws(as.character(x %||% ""))
  if (!nzchar(x)) return(integer(0))
  parts <- strsplit(x, ",", fixed = TRUE)[[1L]]
  out <- integer(0)
  for (p in trimws(parts)) {
    if (!nzchar(p)) next
    if (grepl("-", p, fixed = TRUE)) {
      lr <- trimws(strsplit(p, "-", fixed = TRUE)[[1L]])
      if (length(lr) == 2L && all(grepl("^[0-9]+$", lr))) {
        out <- c(out, seq.int(as.integer(lr[1L]), as.integer(lr[2L])))
      }
    } else if (grepl("^[0-9]+$", p)) {
      out <- c(out, as.integer(p))
    }
  }
  sort(unique(out))
}

charls_get_rows <- function(map_dt, key) {
  map_dt[std_var == key & !is.na(raw_var) & nzchar(raw_var) & !is.na(source_file) & nzchar(source_file)]
}

charls_get_single <- function(map_dt, key) {
  r <- charls_get_rows(map_dt, key)
  if (nrow(r) != 1L) {
    stop(sprintf("映射键 %s 期望唯一1行，当前=%s", key, nrow(r)), call. = FALSE)
  }
  r
}

charls_save_audit_table <- function(dt, path) {
  if (exists("write_table_audited", mode = "function", inherits = TRUE)) {
    write_table_audited(as.data.table(dt), path)
  } else {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    fwrite(as.data.table(dt), path)
  }
}

charls_save_note <- function(path, text) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(enc2utf8(text), path, useBytes = TRUE)
}

build_charls_stage1 <- function(
    map_path = file.path("config", "variable_map", "charls_map.csv"),
    write_audit = TRUE) {
  tag <- "charls"
  cfg <- cohorts$cohorts[[tag]]
  raw_root <- file.path(
    cohorts$phase0$root,
    cohorts$phase0$scan_roots[[tag]],
    cfg$source$raw_subdir
  )

  map_dt <- fread(map_path, na.strings = c("", "NA"), encoding = "UTF-8")
  req_cols <- c("std_var", "raw_var", "default_value", "required", "note", "wave", "source_file", "label", "coding", "evidence")
  miss_cols <- setdiff(req_cols, names(map_dt))
  if (length(miss_cols)) stop("charls_map.csv 缺少列: ", paste(miss_cols, collapse = ", "), call. = FALSE)

  map_dt[, std_var := trimws(as.character(std_var))]
  map_dt[, raw_var := trimws(as.character(raw_var))]
  map_dt[, source_file := trimws(as.character(source_file))]
  map_dt <- map_dt[!grepl("^check_score_", std_var)]

  if (any(grepl("TO_VERIFY", map_dt$raw_var, fixed = TRUE), na.rm = TRUE)) {
    stop("charls_map.csv 仍存在 TO_VERIFY", call. = FALSE)
  }

  blocked_paths <- c("汉化", "Charls单数据", "Working_data", "Temp_data", "Dofiles")
  bad <- map_dt[nzchar(source_file) & Reduce(`|`, lapply(blocked_paths, function(p) grepl(p, source_file, fixed = TRUE)))]
  if (nrow(bad)) stop("映射命中禁用目录: ", paste(unique(bad$source_file), collapse = "; "), call. = FALSE)

  used_keys <- c(
    "id", "id_w1", "age_base", "sex", "urban_rural", "edu_lvl", "marital_grp", "wealth_q", "grip_base_z", "bmi_base_grp", "comorb_base", "cvd_dm_new",
    paste0("iwstat_w", 1:4),
    paste0("adl_bed_w", 1:5), paste0("adl_toilet_w", 1:5), paste0("adl_bath_w", 1:5), paste0("adl_dress_w", 1:5), paste0("adl_eat_w", 1:5),
    paste0("walk100_w", 1:4), paste0("cesd10_w", 1:4),
    "hip_ever_w1", "hip_ever_w2", "hip_ever_w3", "hip_ever_w4", "hip_ever_w5", "hip_inc_w4", "hip_inc_w5",
    "fall_w1", "fall_w2", "fall_w3", "fall_w4", "fall_w5",
    paste0("pain_site_w1_", 11:14), paste0("pain_site_w2_", 11:14), paste0("pain_site_w3_", 11:14), paste0("pain_site_w4_", 11:14), paste0("pain_site_w5_", 11:14),
    "pain_global_w1", "pain_global_w2", "pain_global_w3", "pain_global_w4", "pain_global_w5",
    paste0("mvpa_vig_any_w", 1:5), paste0("mvpa_mod_any_w", 1:5),
    paste0("mvpa_vig_days_w", 1:5), paste0("mvpa_mod_days_w", 1:5),
    "mvpa_walk_any_w1", "mvpa_walk_any_w2", "mvpa_walk_any_w3",
    "mvpa_walk_days_w1", "mvpa_walk_days_w2", "mvpa_walk_days_w3",
    "mvpa_random_w2", "mvpa_random_w3",
    paste0("weight_w", 1:5),
    paste0("cesd_w5_", 1:10),
    "w5_died", "w5_crosssection", "w5_health_id",
    "id_raw_w1", "id_raw_w2", "id_raw_w3", "id_raw_w4", "id_raw_w5", "id_sample_w5", paste0("id_weight_w", 1:5)
  )

  rows_use <- map_dt[std_var %chin% used_keys & nzchar(raw_var) & nzchar(source_file)]

  missing_keys <- setdiff(unique(used_keys), unique(rows_use$std_var))
  if (length(missing_keys)) {
    stop("映射缺少构建键: ", paste(missing_keys, collapse = ", "), call. = FALSE)
  }

  # 唯一键检查
  dup_keys <- rows_use[, .N, by = std_var][N > 1L & !(std_var %chin% c("age_base", "urban_rural", "comorb_base", "cvd_dm_new"))]
  if (nrow(dup_keys)) {
    stop("映射键重复且不应重复: ", paste(dup_keys$std_var, collapse = ", "), call. = FALSE)
  }

  # 仅按映射中的必要列读取
  source_cache <- list()
  for (sf in unique(rows_use$source_file)) {
    vars <- unique(rows_use[source_file == sf, raw_var])
    p <- file.path(raw_root, sf)
    if (!file.exists(p)) stop("缺少源文件: ", p, call. = FALSE)
    d0 <- read_dta(p, n_max = 0)
    miss_var <- setdiff(vars, names(d0))
    if (length(miss_var)) {
      stop(sprintf("文件 %s 缺少映射变量: %s", sf, paste(miss_var, collapse = ", ")), call. = FALSE)
    }
    source_cache[[sf]] <- as.data.table(read_dta(p, col_select = all_of(vars)))
  }

  key_var <- function(key) charls_get_single(rows_use, key)$raw_var
  key_src <- function(key) charls_get_single(rows_use, key)$source_file
  key_col <- function(key) {
    sf <- key_src(key)
    rv <- key_var(key)
    source_cache[[sf]][[rv]]
  }

  # Harmonized 主表
  sf_h <- charls_get_single(rows_use, "id")$source_file
  H <- copy(source_cache[[sf_h]])
  id_var <- key_var("id")
  id_w1_var <- key_var("id_w1")
  H[, id := as.character(get(id_var))]
  H[, id_w1 := as.character(get(id_w1_var))]

  iw1 <- key_var("iwstat_w1")
  base <- H[get(iw1) == 1, .(id, id_w1)]
  if (!nrow(base)) stop("未找到W1基线访谈者", call. = FALSE)

  # 基线协变量
  age_vars <- charls_get_rows(rows_use, "age_base")$raw_var
  urban_vars <- charls_get_rows(rows_use, "urban_rural")$raw_var
  wealth_var <- charls_get_rows(rows_use, "wealth_q")$raw_var[1L]
  grip_var <- charls_get_rows(rows_use, "grip_base_z")$raw_var[1L]
  bmi_var <- charls_get_rows(rows_use, "bmi_base_grp")$raw_var[1L]
  sex_var <- charls_get_rows(rows_use, "sex")$raw_var[1L]
  edu_var <- charls_get_rows(rows_use, "edu_lvl")$raw_var[1L]
  mar_var <- charls_get_rows(rows_use, "marital_grp")$raw_var[1L]
  comorb_vars <- charls_get_rows(rows_use, "comorb_base")$raw_var

  hbase <- match_tbl(H, base$id, "id")
  age_main <- suppressWarnings(as.numeric(hbase[[age_vars[1L]]]))
  age_fb <- suppressWarnings(2011 - as.numeric(hbase[[age_vars[2L]]]))
  age_base <- age_main
  age_base[is.na(age_base)] <- age_fb[is.na(age_base)]

  urban_main <- suppressWarnings(as.numeric(hbase[[urban_vars[1L]]]))
  urban_fb <- suppressWarnings(as.numeric(hbase[[urban_vars[2L]]]))
  urban <- urban_main
  urban[is.na(urban)] <- urban_fb[is.na(urban)]

  wealth_raw <- suppressWarnings(as.numeric(hbase[[wealth_var]]))
  wealth_q <- rep(NA_integer_, length(wealth_raw))
  idx_w <- which(!is.na(wealth_raw))
  if (length(idx_w) > 0L) {
    r <- frank(wealth_raw[idx_w], ties.method = "average", na.last = "keep")
    q <- ceiling(r / max(r, na.rm = TRUE) * 5)
    q[q < 1] <- 1
    q[q > 5] <- 5
    wealth_q[idx_w] <- as.integer(q)
  }

  grip_base <- suppressWarnings(as.numeric(hbase[[grip_var]]))
  grip_base_z <- rep(NA_real_, length(grip_base))
  idx_g <- which(!is.na(grip_base))
  if (length(idx_g) > 1L) {
    grip_base_z[idx_g] <- as.numeric(scale(grip_base[idx_g]))
  }

  bmi <- suppressWarnings(as.numeric(hbase[[bmi_var]]))
  bmi_grp <- rep(NA_integer_, length(bmi))
  bmi_grp[!is.na(bmi) & bmi < 18.5] <- 1L
  bmi_grp[!is.na(bmi) & bmi >= 18.5 & bmi < 24] <- 2L
  bmi_grp[!is.na(bmi) & bmi >= 24 & bmi < 28] <- 3L
  bmi_grp[!is.na(bmi) & bmi >= 28] <- 4L

  comorb_mat <- as.matrix(hbase[, ..comorb_vars])
  storage.mode(comorb_mat) <- "numeric"
  comorb_bin <- ifelse(comorb_mat == 1, 1, ifelse(comorb_mat == 0, 0, NA))
  comorb_base <- rep(NA_integer_, nrow(comorb_bin))
  any_yes <- rowSums(comorb_bin == 1, na.rm = TRUE) > 0
  all_no <- rowSums(comorb_bin == 0, na.rm = TRUE) == ncol(comorb_bin)
  comorb_base[any_yes] <- 1L
  comorb_base[!any_yes & all_no] <- 0L

  base_cov <- data.table(
    id = base$id,
    id_w1 = base$id_w1,
    age_base = age_base,
    sex = suppressWarnings(as.integer(hbase[[sex_var]])),
    urban_rural = suppressWarnings(as.integer(urban)),
    edu_lvl = suppressWarnings(as.integer(hbase[[edu_var]])),
    marital_grp = suppressWarnings(as.integer(hbase[[mar_var]])),
    wealth_q = wealth_q,
    grip_base_z = grip_base_z,
    bmi_base_grp = bmi_grp,
    comorb_base = comorb_base
  )

  # CVD/DM 新发 (W1-4可得，W5缺失)
  cvd_rows <- charls_get_rows(rows_use, "cvd_dm_new")
  cvd_rows[, wave_i := as.integer(wave)]
  cvd_rows <- cvd_rows[!is.na(wave_i) & wave_i %in% 1:4]
  ever <- matrix(NA_integer_, nrow(base_cov), 4)
  for (w in 1:4) {
    vv <- cvd_rows[wave_i == w, raw_var]
    m <- as.matrix(hbase[, ..vv])
    storage.mode(m) <- "numeric"
    mb <- ifelse(m == 1, 1L, ifelse(m == 0, 0L, NA_integer_))
    any_yes_w <- rowSums(mb == 1, na.rm = TRUE) > 0
    all_no_w <- rowSums(mb == 0, na.rm = TRUE) == ncol(mb)
    e <- rep(NA_integer_, nrow(mb))
    e[any_yes_w] <- 1L
    e[!any_yes_w & all_no_w] <- 0L
    ever[, w] <- e
  }

  cvd_new <- matrix(NA_integer_, nrow(base_cov), 5)
  cvd_new[, 1] <- ifelse(!is.na(ever[, 1]), 0L, NA_integer_)
  prev_ever <- ever[, 1]
  for (w in 2:4) {
    curr <- ever[, w]
    nw <- rep(NA_integer_, nrow(base_cov))
    nw[prev_ever == 0 & curr == 1] <- 1L
    nw[prev_ever == 1] <- 0L
    nw[prev_ever == 0 & curr == 0] <- 0L
    cvd_new[, w] <- nw

    p2 <- rep(NA_integer_, nrow(base_cov))
    p2[prev_ever == 1 | curr == 1] <- 1L
    p2[prev_ever == 0 & curr == 0] <- 0L
    prev_ever <- p2
  }
  cvd_new[, 5] <- NA_integer_

  # 波次数据缓存
  sf_w1 <- key_src("id_raw_w1")
  sf_w2 <- key_src("id_raw_w2")
  sf_w3 <- key_src("id_raw_w3")
  sf_w4 <- key_src("id_raw_w4")
  sf_w5 <- key_src("id_raw_w5")
  sf_s5 <- key_src("id_sample_w5")
  sf_wt1 <- key_src("id_weight_w1")
  sf_wt2 <- key_src("id_weight_w2")
  sf_wt3 <- key_src("id_weight_w3")
  sf_wt4 <- key_src("id_weight_w4")
  sf_wt5 <- key_src("id_weight_w5")

  W1 <- copy(source_cache[[sf_w1]])
  W2 <- copy(source_cache[[sf_w2]])
  W3 <- copy(source_cache[[sf_w3]])
  W4 <- copy(source_cache[[sf_w4]])
  W5 <- copy(source_cache[[sf_w5]])
  S5 <- copy(source_cache[[sf_s5]])
  WT1 <- copy(source_cache[[sf_wt1]])
  WT2 <- copy(source_cache[[sf_wt2]])
  WT3 <- copy(source_cache[[sf_wt3]])
  WT4 <- copy(source_cache[[sf_wt4]])
  WT5 <- copy(source_cache[[sf_wt5]])

  W1[, id_w1 := as.character(get(key_var("id_raw_w1")))]
  W2[, id := as.character(get(key_var("id_raw_w2")))]
  W3[, id := as.character(get(key_var("id_raw_w3")))]
  W4[, id := as.character(get(key_var("id_raw_w4")))]
  W5[, id := as.character(get(key_var("id_raw_w5")))]
  S5[, id := as.character(get(key_var("id_sample_w5")))]
  WT1[, id_w1 := as.character(get(key_var("id_weight_w1")))]
  WT2[, id := as.character(get(key_var("id_weight_w2")))]
  WT3[, id := as.character(get(key_var("id_weight_w3")))]
  WT4[, id := as.character(get(key_var("id_weight_w4")))]
  WT5[, id := as.character(get(key_var("id_weight_w5")))]

  # 访谈状态/ADL/MOB/CESD (W1-4 Harmonized)
  Hx <- match_tbl(H, base_cov$id, "id")

  build_wave <- function(w) {
    dt <- copy(base_cov)
    dt[, k := as.integer(w - 1L)]

    if (w <= 4L) {
      iw <- suppressWarnings(as.numeric(Hx[[key_var(sprintf("iwstat_w%d", w))]]))
      dt[, interviewed := as.integer(iw == 1)]
      dt[, death := as.integer(iw %in% c(5, 6))]

      dt[, bed := charls_parse_binary01(Hx[[key_var(sprintf("adl_bed_w%d", w))]])]
      dt[, toilet := charls_parse_binary01(Hx[[key_var(sprintf("adl_toilet_w%d", w))]])]
      dt[, bath := charls_parse_binary01(Hx[[key_var(sprintf("adl_bath_w%d", w))]])]
      dt[, dress := charls_parse_binary01(Hx[[key_var(sprintf("adl_dress_w%d", w))]])]
      dt[, eat := charls_parse_binary01(Hx[[key_var(sprintf("adl_eat_w%d", w))]])]
      dt[, mob := charls_parse_binary01(Hx[[key_var(sprintf("walk100_w%d", w))]])]
      dt[, depress_bin := as.integer(ifelse(is.na(Hx[[key_var(sprintf("cesd10_w%d", w))]]), NA, suppressWarnings(as.numeric(Hx[[key_var(sprintf("cesd10_w%d", w))]])) >= 10))]
    } else {
      # W5: health file presence + sample tracking
      w5h <- match_tbl(W5, dt$id, "id")
      s5 <- match_tbl(S5, dt$id, "id")

      died <- suppressWarnings(as.numeric(s5[[key_var("w5_died")]]))
      dt[, interviewed := as.integer(!is.na(w5h$id))]
      # Missing Sample_Infor means no confirmed death in that record, not unknown death.
      dt[, death := as.integer(died %in% 1)]

      dt[, bed := charls_parse_adl_1to4(w5h[[key_var("adl_bed_w5")]])]
      dt[, toilet := charls_parse_adl_1to4(w5h[[key_var("adl_toilet_w5")]])]
      dt[, bath := charls_parse_adl_1to4(w5h[[key_var("adl_bath_w5")]])]
      dt[, dress := charls_parse_adl_1to4(w5h[[key_var("adl_dress_w5")]])]
      dt[, eat := charls_parse_adl_1to4(w5h[[key_var("adl_eat_w5")]])]
      dt[, mob := NA_integer_] # W5无可比100米/跨房间条目

      cesd_items <- paste0("cesd_w5_", 1:10)
      cesd_vars <- vapply(cesd_items, key_var, character(1))
      cesd <- charls_compute_cesd10_w5(w5h, cesd_vars)
      dt[, depress_bin := cesd$bin]
    }

    # walk across room：W1-W5不具备统一可比字段，置NA
    dt[, walk := NA_integer_]

    # hip
    if (w == 1L) {
      rw <- match_tbl(W1, dt$id_w1, "id_w1")
      h_ever <- charls_parse_yesno12(rw[[key_var("hip_ever_w1")]])
      dt[, hip_raw := h_ever]
      f_raw <- charls_parse_yesno12(rw[[key_var("fall_w1")]])
      dt[, fall := f_raw]

      pain_vars <- vapply(paste0("pain_site_w1_", 11:14), key_var, character(1))
      pain_sites <- rw[, ..pain_vars]
      pg <- charls_pain_global_yn12(rw[[key_var("pain_global_w1")]])
      dt[, pain := charls_derive_joint_pain(pain_sites, global_no = (pg == 0), global_yes = (pg == 1), explicit_zero = FALSE)]

      mvpa <- charls_mvpa_from_yesno(rw[[key_var("mvpa_vig_any_w1")]], rw[[key_var("mvpa_mod_any_w1")]])
      dt[, mvpa := mvpa]

      wt <- match_tbl(WT1, dt$id_w1, "id_w1")
      dt[, sample_wt := suppressWarnings(as.numeric(wt[[key_var("weight_w1")]]))]

    } else if (w == 2L) {
      rw <- match_tbl(W2, dt$id, "id")
      h_ever <- charls_parse_yesno12(rw[[key_var("hip_ever_w2")]])
      dt[, hip_raw := h_ever]
      dt[, fall := charls_parse_yesno12(rw[[key_var("fall_w2")]])]

      pain_vars <- vapply(paste0("pain_site_w2_", 11:14), key_var, character(1))
      pain_sites <- rw[, ..pain_vars]
      pg <- charls_pain_global_scale15(rw[[key_var("pain_global_w2")]])
      dt[, pain := charls_derive_joint_pain(pain_sites, global_no = (pg == 0), global_yes = (pg == 1), explicit_zero = FALSE)]

      dt[, mvpa := charls_mvpa_from_yesno(rw[[key_var("mvpa_vig_any_w2")]], rw[[key_var("mvpa_mod_any_w2")]])]
      dt[, mvpa_random := suppressWarnings(as.numeric(rw[[key_var("mvpa_random_w2")]]))]

      wt <- match_tbl(WT2, dt$id, "id")
      dt[, sample_wt := suppressWarnings(as.numeric(wt[[key_var("weight_w2")]]))]

    } else if (w == 3L) {
      rw <- match_tbl(W3, dt$id, "id")
      h_ever <- charls_parse_yesno12(rw[[key_var("hip_ever_w3")]])
      dt[, hip_raw := h_ever]
      dt[, fall := charls_parse_yesno12(rw[[key_var("fall_w3")]])]

      pain_vars <- vapply(paste0("pain_site_w3_", 11:14), key_var, character(1))
      pain_sites <- rw[, ..pain_vars]
      pg <- charls_pain_global_yn12(rw[[key_var("pain_global_w3")]])
      dt[, pain := charls_derive_joint_pain(pain_sites, global_no = (pg == 0), global_yes = (pg == 1), explicit_zero = FALSE)]

      dt[, mvpa := charls_mvpa_from_yesno(rw[[key_var("mvpa_vig_any_w3")]], rw[[key_var("mvpa_mod_any_w3")]])]
      dt[, mvpa_random := suppressWarnings(as.numeric(rw[[key_var("mvpa_random_w3")]]))]

      wt <- match_tbl(WT3, dt$id, "id")
      dt[, sample_wt := suppressWarnings(as.numeric(wt[[key_var("weight_w3")]]))]

    } else if (w == 4L) {
      rw <- match_tbl(W4, dt$id, "id")
      h_ever <- charls_parse_yesno12(rw[[key_var("hip_ever_w4")]])
      h_inc <- charls_parse_yesno12(rw[[key_var("hip_inc_w4")]])
      hr <- h_ever
      hr[h_inc == 1L] <- 1L
      dt[, hip_raw := hr]
      dt[, fall := charls_parse_yesno12(rw[[key_var("fall_w4")]])]

      pain_vars <- vapply(paste0("pain_site_w4_", 11:14), key_var, character(1))
      pain_sites <- rw[, ..pain_vars]
      pg <- charls_pain_global_scale15(rw[[key_var("pain_global_w4")]])
      dt[, pain := charls_derive_joint_pain(pain_sites, global_no = (pg == 0), global_yes = (pg == 1), explicit_zero = TRUE)]

      dt[, mvpa := charls_mvpa_from_yesno(rw[[key_var("mvpa_vig_any_w4")]], rw[[key_var("mvpa_mod_any_w4")]])]
      wt <- match_tbl(WT4, dt$id, "id")
      dt[, sample_wt := suppressWarnings(as.numeric(wt[[key_var("weight_w4")]]))]

    } else {
      rw <- match_tbl(W5, dt$id, "id")
      h_ever <- charls_parse_yesno12(rw[[key_var("hip_ever_w5")]])
      h_inc <- charls_parse_yesno12(rw[[key_var("hip_inc_w5")]])
      hr <- h_ever
      hr[h_inc == 1L] <- 1L
      dt[, hip_raw := hr]
      dt[, fall := charls_parse_yesno12(rw[[key_var("fall_w5")]])]

      pain_vars <- vapply(paste0("pain_site_w5_", 11:14), key_var, character(1))
      pain_sites <- rw[, ..pain_vars]
      pg <- charls_pain_global_scale15(rw[[key_var("pain_global_w5")]])
      dt[, pain := charls_derive_joint_pain(pain_sites, global_no = (pg == 0), global_yes = (pg == 1), explicit_zero = TRUE)]

      dt[, mvpa := charls_mvpa_from_yesno(rw[[key_var("mvpa_vig_any_w5")]], rw[[key_var("mvpa_mod_any_w5")]])]
      wt <- match_tbl(WT5, dt$id, "id")
      dt[, sample_wt := suppressWarnings(as.numeric(wt[[key_var("weight_w5")]]))]
    }

    dt[sample_wt <= 0, sample_wt := NA_real_]
    dt[, cvd_dm_new := cvd_new[, w]]
    dt
  }

  waves <- lapply(1:5, build_wave)
  panel <- rbindlist(waves, fill = TRUE)
  setorder(panel, id, k)

  # hip 吸收态
  panel[, hip := charls_absorb_history(hip_raw), by = id]
  panel[, hip_raw := NULL]

  # 死亡截断：保留 death=1 当波
  panel[, k_death := if (any(death == 1L, na.rm = TRUE)) min(k[death == 1L], na.rm = TRUE) else NA_integer_, by = id]
  panel <- panel[is.na(k_death) | k <= k_death]
  panel[, k_death := NULL]

  # 确保二元列编码
  bin_cols <- c("interviewed", "death", "hip", "walk", "bed", "toilet", "bath", "dress", "eat", "pain", "fall", "mob", "depress_bin", "mvpa", "cvd_dm_new", "comorb_base")
  for (cc in intersect(bin_cols, names(panel))) {
    panel[, (cc) := as.integer(get(cc))]
  }

  panel[, id := as.character(id)]
  panel[, k := as.integer(k)]
  panel[, age := as.numeric(age_base)]

  # 审计输出
  if (isTRUE(write_audit)) {
    out_dir <- file.path("outputs", "audit_logs")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    # MVPA 覆盖：所有受访者（按原始健康文件行）
    mvpa_all <- rbindlist(list(
      data.table(wave = "W1", id = as.character(W1$id_w1), random = NA_real_,
                 mvpa = charls_mvpa_from_yesno(W1[[key_var("mvpa_vig_any_w1")]], W1[[key_var("mvpa_mod_any_w1")]])),
      data.table(wave = "W2", id = as.character(W2$id), random = suppressWarnings(as.numeric(W2[[key_var("mvpa_random_w2")]])),
                 mvpa = charls_mvpa_from_yesno(W2[[key_var("mvpa_vig_any_w2")]], W2[[key_var("mvpa_mod_any_w2")]])),
      data.table(wave = "W3", id = as.character(W3$id), random = suppressWarnings(as.numeric(W3[[key_var("mvpa_random_w3")]])),
                 mvpa = charls_mvpa_from_yesno(W3[[key_var("mvpa_vig_any_w3")]], W3[[key_var("mvpa_mod_any_w3")]])),
      data.table(wave = "W4", id = as.character(W4$id), random = NA_real_,
                 mvpa = charls_mvpa_from_yesno(W4[[key_var("mvpa_vig_any_w4")]], W4[[key_var("mvpa_mod_any_w4")]])),
      data.table(wave = "W5", id = as.character(W5$id), random = NA_real_,
                 mvpa = charls_mvpa_from_yesno(W5[[key_var("mvpa_vig_any_w5")]], W5[[key_var("mvpa_mod_any_w5")]]))
    ), fill = TRUE)

    mvpa_cov_all <- mvpa_all[, .(
      n = .N,
      mvpa_obs = sum(!is.na(mvpa)),
      mvpa_obs_rate = mean(!is.na(mvpa)),
      mvpa_yes = sum(mvpa == 1L, na.rm = TRUE),
      mvpa_yes_rate = mean(mvpa == 1L, na.rm = TRUE)
    ), by = .(wave, random)][order(wave, random)]
    charls_save_audit_table(mvpa_cov_all, file.path(out_dir, "stage1_charls_mvpa_coverage_all_respondents.csv"))

    # MVPA 覆盖：基线队列在访者
    inwave <- panel[interviewed == 1L, .(id, k, mvpa, wave = paste0("W", k + 1L), mvpa_random)]
    mvpa_cov_base <- inwave[, .(
      n = .N,
      mvpa_obs = sum(!is.na(mvpa)),
      mvpa_obs_rate = mean(!is.na(mvpa)),
      mvpa_yes = sum(mvpa == 1L, na.rm = TRUE),
      mvpa_yes_rate = mean(mvpa == 1L, na.rm = TRUE)
    ), by = .(wave, random = mvpa_random)][order(wave, random)]
    charls_save_audit_table(mvpa_cov_base, file.path(out_dir, "stage1_charls_mvpa_coverage_baseline_inwave.csv"))

    # W2/W3 抽样缺失拆分：设计缺失 vs 非应答
    b2 <- panel[k == 1L, .(id, interviewed, mvpa, mvpa_random)]
    b3 <- panel[k == 2L, .(id, interviewed, mvpa, mvpa_random)]

    w2d <- match_tbl(W2, b2$id, "id")
    w3d <- match_tbl(W3, b3$id, "id")
    w2_walk <- as.integer((suppressWarnings(as.numeric(w2d[[key_var("mvpa_walk_any_w2")]])) %in% c(1, 2)) | !is.na(suppressWarnings(as.numeric(w2d[[key_var("mvpa_walk_days_w2")]]))))
    w3_walk <- as.integer((suppressWarnings(as.numeric(w3d[[key_var("mvpa_walk_any_w3")]])) %in% c(1, 2)) | !is.na(suppressWarnings(as.numeric(w3d[[key_var("mvpa_walk_days_w3")]]))))

    # walk_obs is aligned to the full baseline vector, so assign before filtering.
    tmp2 <- b2[, .(interviewed, wave = "W2", random = mvpa_random, mvpa_missing = is.na(mvpa), walk_obs = w2_walk)]
    tmp3 <- b3[, .(interviewed, wave = "W3", random = mvpa_random, mvpa_missing = is.na(mvpa), walk_obs = w3_walk)]
    miss2 <- tmp2[interviewed == 1L, .(wave, random, mvpa_missing, walk_obs)]
    miss3 <- tmp3[interviewed == 1L, .(wave, random, mvpa_missing, walk_obs)]
    miss <- rbindlist(list(miss2, miss3), fill = TRUE)
    miss[, design_missing := as.integer(mvpa_missing & random == 2 & walk_obs == 1L)]
    miss[, nonresponse_missing := as.integer(mvpa_missing & !(random == 2 & walk_obs == 1L))]

    miss_sum <- miss[, .(
      n = .N,
      mvpa_missing = sum(mvpa_missing),
      design_missing = sum(design_missing),
      nonresponse_missing = sum(nonresponse_missing),
      design_share = ifelse(sum(mvpa_missing) > 0, sum(design_missing) / sum(mvpa_missing), NA_real_),
      nonresponse_share = ifelse(sum(mvpa_missing) > 0, sum(nonresponse_missing) / sum(mvpa_missing), NA_real_)
    ), by = .(wave, random)][order(wave, random)]
    charls_save_audit_table(miss_sum, file.path(out_dir, "stage1_charls_mvpa_missing_split_w2w3.csv"))

    # 权重与mice可行性审计（仅审计）
    feas <- panel[interviewed == 1L, .(
      interviewed_n = .N,
      weight_obs = sum(!is.na(sample_wt)),
      weight_obs_rate = mean(!is.na(sample_wt)),
      weight_positive = sum(!is.na(sample_wt) & sample_wt > 0),
      mvpa_missing = sum(is.na(mvpa)),
      predictor_complete = sum(!is.na(age) & !is.na(sex) & !is.na(pain) & !is.na(fall) & !is.na(mob) & !is.na(depress_bin))
    ), by = .(wave = paste0("W", k + 1L))][order(wave)]
    charls_save_audit_table(feas, file.path(out_dir, "stage1_charls_mice_weight_feasibility.csv"))

    # notes
    note <- paste0(
      "# CHARLS Stage1 notes\n\n",
      "- 数据源严格限定为 Raw_data/2011~2020 五波 + Harmonized_CHARLS_D/H_CHARLS_D_Data.dta。\n",
      "- W1 ID(11位) 通过 Harmonized D 的 ID_w1 对接到统一12位ID。\n",
      "- walk(跨房间行走)在W1题项与bed合并，W2-W5无同口径字段，按约定统一置NA，避免替代变量误映射。\n",
      "- mob 优先100米步行困难：W1-W4使用 harmonized r1~r4walk100a；W5未见可比字段，置NA。\n",
      "- 关节痛优先使用部位多选膝/腿/踝/趾条目：W1-W3 da042s11-14，W4 da042_s11-14，W5 da028_s11-14；全身痛筛查(da041/wb16/da041_w4/da027)仅用于无部位信息时判定0或保留NA。\n",
      "- CESD10：W1-W4用harmonized总分；W5用dc016-dc025重算，dc020与dc023做正向反分，阈值>=10。\n",
      "- W5跟踪：interviewed由Health_Status_and_Functioning是否有ID判定；death由Sample_Infor.dta died=1判定；二者并行保留用于死亡截断。\n",
      "- MVPA：W1-W4用da051_1_/da051_2_；W5用da032_1_/da032_2_。W2/W3按da051_random分层输出覆盖与缺失拆分，未做mice插补，仅输出可行性审计。\n",
      "- 权重：sample_wt按各波权重文件读取(ind_weight_ad2/INDV_weight_ad2)；仅做可用性审计，不做加权推断。\n"
    )
    charls_save_note(file.path(out_dir, "stage1_charls_notes.md"), note)
  }

  # 输出列：接口必需 + 附加审计字段
  keep_cols <- c(
    "id", "k", "age", "interviewed", "death", "hip", "walk", "bed", "toilet", "bath", "dress", "eat", "pain", "fall", "mob", "depress_bin", "mvpa",
    "sample_wt", "imp_id", "sex", "urban_rural", "edu_lvl", "marital_grp", "wealth_q", "grip_base_z", "bmi_base_grp", "comorb_base", "cvd_dm_new", "mvpa_random"
  )
  panel[, imp_id := 1L]
  panel <- panel[, intersect(keep_cols, names(panel)), with = FALSE]
  setorder(panel, id, k)
  panel
}
