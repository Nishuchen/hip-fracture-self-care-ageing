suppressPackageStartupMessages({
  library(data.table)
  library(haven)
})

parse_wave_spec <- function(x) {
  if (length(x) == 0L || is.na(x) || !nzchar(trimws(x))) return(integer(0))
  s <- gsub("[Ww]", "", trimws(x))
  parts <- unlist(strsplit(s, ",", fixed = TRUE), use.names = FALSE)
  out <- integer(0)
  for (p in trimws(parts)) {
    if (!nzchar(p)) next
    if (grepl("-", p, fixed = TRUE)) {
      lr <- trimws(unlist(strsplit(p, "-", fixed = TRUE), use.names = FALSE))
      if (length(lr) == 2L && all(grepl("^[0-9]+$", lr))) {
        out <- c(out, seq.int(as.integer(lr[1]), as.integer(lr[2])))
      }
    } else if (grepl("^[0-9]+$", p)) {
      out <- c(out, as.integer(p))
    }
  }
  sort(unique(out))
}

expand_share_map <- function(map_dt) {
  waves_main <- 4:8
  out <- vector("list", nrow(map_dt))
  for (i in seq_len(nrow(map_dt))) {
    r <- map_dt[i]
    wv <- parse_wave_spec(r$wave)
    if (!length(wv)) wv <- waves_main
    dt <- r[rep(1L, length(wv))]
    dt[, wave_num := as.integer(wv)]
    dt[, source_file_resolved := mapply(
      FUN = function(sf, ww) {
        if (is.na(sf) || sf == "") return(sf)
        gsub("\\{wave\\}", as.character(ww), sf)
      },
      source_file,
      wave_num,
      USE.NAMES = FALSE
    )]
    dt[, raw_var_resolved := mapply(
      FUN = function(rv, ww) {
        if (is.na(rv) || rv == "") return(rv)
        gsub("\\{wave\\}", as.character(ww), rv)
      },
      raw_var,
      wave_num,
      USE.NAMES = FALSE
    )]
    out[[i]] <- dt
  }
  rbindlist(out, fill = TRUE)
}

numv <- function(x) suppressWarnings(as.numeric(x))

bin_selected01 <- function(x) {
  v <- numv(x)
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 1L
  out[v == 0] <- 0L
  out
}

bin_yesno_15 <- function(x) {
  v <- numv(x)
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 1L
  out[v == 5] <- 0L
  out
}

bin_yesno_12 <- function(x) {
  v <- numv(x)
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 1L
  out[v == 2] <- 0L
  out
}

bin_yesno_125 <- function(x) {
  v <- numv(x)
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 1L
  out[v %in% c(2, 5)] <- 0L
  out
}

bin_limited_ph005 <- function(x) {
  v <- numv(x)
  out <- rep(NA_integer_, length(v))
  out[v %in% c(1, 2)] <- 1L
  out[v == 3] <- 0L
  out
}

bin_mvpa_code <- function(x) {
  v <- numv(x)
  out <- rep(NA_integer_, length(v))
  out[v %in% c(1, 2)] <- 1L
  out[v %in% c(3, 4)] <- 0L
  out
}

carry_history <- function(x) {
  x <- as.integer(x)
  out <- rep(NA_integer_, length(x))
  ever <- FALSE
  seen <- FALSE
  for (i in seq_along(x)) {
    xi <- x[i]
    if (!is.na(xi)) seen <- TRUE
    if (!is.na(xi) && xi == 1L) ever <- TRUE
    if (ever) {
      out[i] <- 1L
    } else if (!is.na(xi) && xi == 0L) {
      out[i] <- 0L
    } else if (seen) {
      out[i] <- NA_integer_
    } else {
      out[i] <- NA_integer_
    }
  }
  out
}

first_non_na <- function(x) {
  idx <- which(!is.na(x))
  if (length(idx)) x[[idx[1L]]] else x[[1L]]
}

dedupe_mergeid <- function(dt) {
  if (!nrow(dt) || !anyDuplicated(dt$mergeid)) return(dt)

  if ("implicat" %in% names(dt)) {
    imp <- suppressWarnings(as.numeric(dt$implicat))
    if (any(!is.na(imp) & imp == 1)) {
      dt <- dt[!is.na(imp) & imp == 1]
    } else if (any(!is.na(imp))) {
      dt <- dt[!is.na(imp) & imp == min(imp, na.rm = TRUE)]
    }
  }

  if (!anyDuplicated(dt$mergeid)) return(dt)

  val_cols <- setdiff(names(dt), "mergeid")
  dt[, lapply(.SD, first_non_na), by = mergeid, .SDcols = val_cols]
}

build_share_stage1 <- function() {
  tag <- "share"
  cfg <- cohorts$cohorts[[tag]]
  raw_root <- file.path(
    cohorts$phase0$root,
    cohorts$phase0$scan_roots[[tag]],
    cfg$source$raw_subdir
  )

  map_path <- file.path("config", "variable_map", "share_map.csv")
  map_dt <- fread(map_path, na.strings = c("", "NA"), encoding = "UTF-8")
  map_dt <- map_dt[!grepl("^check_score_", std_var)]
  req_cols <- c("std_var", "raw_var", "default_value", "required", "note", "wave", "source_file", "label", "coding", "evidence")
  miss_cols <- setdiff(req_cols, names(map_dt))
  if (length(miss_cols)) stop("share_map.csv 缺少列: ", paste(miss_cols, collapse = ", "), call. = FALSE)
  if (any(grepl("TO_VERIFY", map_dt$raw_var, fixed = TRUE), na.rm = TRUE)) {
    stop("share_map.csv 仍存在 TO_VERIFY。", call. = FALSE)
  }

  mx <- expand_share_map(map_dt)
  read_rows <- mx[!is.na(raw_var_resolved) & nzchar(raw_var_resolved) &
                    !is.na(source_file_resolved) & nzchar(source_file_resolved)]

  by_file <- split(read_rows$raw_var_resolved, read_rows$source_file_resolved)
  source_cache <- vector("list", length(by_file))
  names(source_cache) <- names(by_file)

  for (sf in names(by_file)) {
    vars <- unique(c("mergeid", by_file[[sf]]))
    p <- file.path(raw_root, sf)
    if (!file.exists(p)) stop("缺少原始文件: ", p, call. = FALSE)
    d0 <- read_dta(p, n_max = 0)
    miss_vars <- setdiff(vars, names(d0))
    if (length(miss_vars)) {
      stop("映射字段在原始文件不存在: ", sf, " -> ", paste(miss_vars, collapse = ", "), call. = FALSE)
    }
    dt <- as.data.table(read_dta(p, col_select = dplyr::all_of(vars)))
    dt[, mergeid := as.character(mergeid)]
    dt <- dedupe_mergeid(dt)
    source_cache[[sf]] <- dt
  }

  cover_sf <- unique(mx[std_var == "id" & !is.na(source_file_resolved) & nzchar(source_file_resolved), source_file_resolved])
  if (length(cover_sf) != 1L) stop("映射中 id 对应的 coverscreen 文件不唯一。", call. = FALSE)
  cover_sf <- cover_sf[[1]]

  waves <- 4:8
  wave_panels <- vector("list", length(waves))

  for (wi in seq_along(waves)) {
    w <- waves[[wi]]
    rw <- mx[wave_num == w & !is.na(raw_var_resolved) & nzchar(raw_var_resolved) &
               !is.na(source_file_resolved) & nzchar(source_file_resolved)]

    sf_needed <- unique(rw$source_file_resolved)
    if (!(cover_sf %in% sf_needed)) {
      stop("wave ", w, " 缺少 coverscreen 映射。", call. = FALSE)
    }

    base_cols <- unique(c("mergeid", rw[source_file_resolved == cover_sf, raw_var_resolved]))
    dtw <- copy(source_cache[[cover_sf]][, ..base_cols])

    for (sf in setdiff(sf_needed, cover_sf)) {
      vars <- unique(c("mergeid", rw[source_file_resolved == sf, raw_var_resolved]))
      x <- source_cache[[sf]][, ..vars]
      dtw <- merge(dtw, x, by = "mergeid", all.x = TRUE)
    }

    std_vars <- unique(rw$std_var)
    for (sv in std_vars) {
      rsv <- rw[std_var == sv]
      rvars <- unique(rsv$raw_var_resolved)
      rvars <- rvars[rvars %in% names(dtw)]
      if (!length(rvars)) next
      if (length(rvars) == 1L) {
        dtw[, (sv) := get(rvars)]
      } else {
        vals <- lapply(rvars, function(vn) dtw[[vn]])
        acc <- vals[[1]]
        if (length(vals) > 1L) {
          for (j in 2:length(vals)) {
            idx <- is.na(acc)
            acc[idx] <- vals[[j]][idx]
          }
        }
        dtw[, (sv) := acc]
      }
    }

    needed_std <- c(
      "id", "age", "interview_code", "death_code", "age_cv",
      "hip_prev_broad", "hip_since_last", "hip_since_last_n", "hip_dispute_pre", "hip_dispute_reason", "hip_another",
      "adl_walk", "adl_bed", "adl_toilet", "adl_bath", "adl_dress", "adl_eat",
      "pain_joint_w4", "pain_joint_w58", "pain_any_w58", "pain_joint_w678",
      "pain_hip", "pain_knee", "pain_other", "fall_item_w4", "fall_item_w58",
      "mob_walk100m", "mob_limit_fallback", "eurod_score", "eurod_case", "mvpa_vig", "mvpa_mod",
      "gs_l1", "gs_l2", "gs_r1", "gs_r2", "chronic_cvd", "chronic_htn", "chronic_stroke", "chronic_dm",
      "iv009_area", "isced1997_r", "dn014_mstat", "imp_mstat", "imp_hnetw", "implicat", "bmi_gv", "bmi_imp"
    )
    miss_std <- setdiff(needed_std, names(dtw))
    if (length(miss_std)) {
      for (vv in miss_std) dtw[, (vv) := NA_real_]
    }

    dtw[, id := as.character(id)]
    dtw[, k := as.integer(w - 4L)]

    # SHARE uses negative special codes for out-of-sample / not interviewed age.
    age <- numv(dtw$age)
    age_fb <- numv(dtw$age_cv)
    age[is.na(age)] <- age_fb[is.na(age)]
    age[!is.finite(age) | age < 0 | age > 120] <- NA_real_

    interviewed <- ifelse(numv(dtw$interview_code) == 1, 1L, 0L)
    death <- ifelse(numv(dtw$death_code) == 2, 1L, 0L)

    walk <- bin_selected01(dtw$adl_walk)
    bed <- bin_selected01(dtw$adl_bed)
    toilet <- bin_selected01(dtw$adl_toilet)
    bath <- bin_selected01(dtw$adl_bath)
    dress <- bin_selected01(dtw$adl_dress)
    eat <- bin_selected01(dtw$adl_eat)

    pain <- if (w == 4L) {
      bin_selected01(dtw$pain_joint_w4)
    } else {
      # Site pain: hip, knee or other joints (multi-select). A no-pain screen
      # can set an otherwise skipped site list to 0; no screen stays missing.
      sites <- cbind(
        bin_selected01(dtw$pain_hip),
        bin_selected01(dtw$pain_knee),
        bin_selected01(dtw$pain_other)
      )
      positive <- rowSums(sites == 1L, na.rm = TRUE) > 0L
      observed_no <- rowSums(sites == 0L, na.rm = TRUE) > 0L
      out <- rep(NA_integer_, nrow(dtw))
      out[positive] <- 1L
      out[!positive & observed_no] <- 0L
      no_pain <- bin_yesno_15(dtw$pain_any_w58) == 0L
      out[is.na(out) & no_pain] <- 0L
      out
    }

    fall <- if (w == 4L) {
      bin_selected01(dtw$fall_item_w4)
    } else {
      f1 <- bin_selected01(dtw$fall_item_w58)
      f0 <- bin_selected01(dtw$fall_item_w4)
      f1[is.na(f1)] <- f0[is.na(f1)]
      f1
    }

    walk100m <- bin_selected01(dtw$mob_walk100m)
    mob <- walk100m
    mob[is.na(mob)] <- walk[is.na(mob)]
    mob_fb <- bin_limited_ph005(dtw$mob_limit_fallback)
    mob[is.na(mob)] <- mob_fb[is.na(mob)]

    eurod <- numv(dtw$eurod_score)
    eurod_case <- numv(dtw$eurod_case)
    depress <- rep(NA_integer_, nrow(dtw))
    eurod_valid <- !is.na(eurod) & eurod >= 0 & eurod <= 12
    depress[eurod_valid] <- ifelse(eurod[eurod_valid] >= 4, 1L, 0L)
    use_case <- is.na(depress) & !is.na(eurod_case) & eurod_case %in% c(0, 1)
    depress[use_case] <- as.integer(eurod_case[use_case])

    mvpa_v <- bin_mvpa_code(dtw$mvpa_vig)
    mvpa_m <- bin_mvpa_code(dtw$mvpa_mod)
    mvpa <- rep(NA_integer_, nrow(dtw))
    mvpa[mvpa_v == 1L | mvpa_m == 1L] <- 1L
    mvpa[mvpa_v == 0L & mvpa_m == 0L] <- 0L

    hip_broad_raw <- bin_selected01(dtw$hip_prev_broad)
    hip_inc_yn <- bin_yesno_15(dtw$hip_since_last)
    hip_inc_ct <- ifelse(numv(dtw$hip_since_last_n) %in% c(1, 2, 3), 1L, NA_integer_)
    hip_dispute_pre <- bin_yesno_15(dtw$hip_dispute_pre)
    hip_dispute_reason <- numv(dtw$hip_dispute_reason)
    hip_inc_another <- bin_yesno_12(dtw$hip_another)

    # 间隔新发优先 ph072_4（是/否），ph071_4 和 ph075_4 仅在主变量缺失或冲突时补充
    hip_incident <- rep(NA_integer_, nrow(dtw))
    hip_incident[hip_inc_yn == 1L] <- 1L
    hip_incident[hip_inc_yn == 0L] <- 0L
    hip_incident[is.na(hip_incident) & hip_inc_ct == 1L] <- 1L
    hip_incident[is.na(hip_incident) & hip_inc_another == 1L] <- 1L
    hip_incident[hip_incident == 0L & (hip_inc_ct == 1L | hip_inc_another == 1L)] <- 1L

    # W4-5 路由核查：若核查指向“发生在上次访谈前”或“从未发生/未确诊”，不计本间隔新发
    idx_dispute <- hip_incident == 1L & (
      hip_dispute_pre == 1L | hip_dispute_reason %in% c(1, 3)
    )
    hip_incident[idx_dispute] <- 0L

    # PH006d14 is an ever/current hip-or-femoral-fracture question asked at every
    # wave. When it is 0 it also rules out an interval hip fracture, even when
    # the conditional interval item PH072_4 was skipped (especially W7 SHARELIFE).
    # Keep a discordant interval "yes" when present. Do not equate a missing
    # ever item with no fracture.
    hip_narrow_current <- hip_incident
    hip_narrow_current[hip_broad_raw == 1L] <- 1L
    hip_narrow_current[is.na(hip_narrow_current) & hip_broad_raw == 0L] <- 0L

    hip_broad_current <- rep(NA_integer_, nrow(dtw))
    hip_broad_current[hip_broad_raw == 1L | hip_incident == 1L] <- 1L
    hip_broad_current[is.na(hip_broad_current) & hip_broad_raw == 0L] <- 0L

    gs_vals <- cbind(numv(dtw$gs_l1), numv(dtw$gs_l2), numv(dtw$gs_r1), numv(dtw$gs_r2))
    gs_max <- apply(gs_vals, 1L, function(r) {
      if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE)
    })

    chronic_mat <- cbind(
      bin_selected01(dtw$chronic_cvd),
      bin_selected01(dtw$chronic_htn),
      bin_selected01(dtw$chronic_stroke),
      bin_selected01(dtw$chronic_dm)
    )
    chronic <- rowSums(chronic_mat, na.rm = TRUE)
    chronic[rowSums(!is.na(chronic_mat)) == 0] <- NA_real_

    iv009_area <- numv(dtw$iv009_area)
    iv009_area[iv009_area < 0] <- NA_real_

    edu_isced97 <- numv(dtw$isced1997_r)
    edu_isced97[edu_isced97 < 0] <- NA_real_

    marital_dn <- numv(dtw$dn014_mstat)
    marital_dn[marital_dn < 0] <- NA_real_
    marital_imp <- numv(dtw$imp_mstat)
    marital_imp[marital_imp < 0] <- NA_real_
    marital_status <- marital_dn
    marital_status[is.na(marital_status)] <- marital_imp[is.na(marital_status)]

    wealth_hnetw <- numv(dtw$imp_hnetw)
    bmi_gv <- numv(dtw$bmi_gv)
    bmi_imp <- numv(dtw$bmi_imp)
    bmi <- bmi_gv
    bmi[is.na(bmi)] <- bmi_imp[is.na(bmi)]

    wave_panels[[wi]] <- data.table(
      id = dtw$id,
      k = dtw$k,
      age = age,
      interviewed = interviewed,
      death = death,
      hip_current = hip_narrow_current,
      hip_broad_current = hip_broad_current,
      walk = walk,
      bed = bed,
      toilet = toilet,
      bath = bath,
      dress = dress,
      eat = eat,
      pain = pain,
      fall = fall,
      mob = mob,
      depress_bin = depress,
      mvpa = mvpa,
      gs_max = gs_max,
      chronic_cvd_dm = as.numeric(chronic),
      walk100m = walk100m,
      area_iv009 = iv009_area,
      edu_isced97 = edu_isced97,
      marital_status = marital_status,
      wealth_hnetw = wealth_hnetw,
      bmi = bmi
    )
  }

  panel <- rbindlist(wave_panels, fill = TRUE)
  setorder(panel, id, k)

  base_ids <- panel[k == 0L & interviewed == 1L, unique(id)]
  panel <- panel[id %in% base_ids]

  panel[, hip := carry_history(hip_current), by = id]
  panel[, hip_broad := carry_history(hip_broad_current), by = id]

  death_k <- panel[death == 1L, .(k_death = min(k)), by = id]
  panel <- merge(panel, death_k, by = "id", all.x = TRUE)
  panel <- panel[is.na(k_death) | k <= k_death]
  panel[, k_death := NULL]

  keep <- c(
    "id", "k", "age", "interviewed", "death", "hip", "walk", "bed", "toilet", "bath",
    "dress", "eat", "pain", "fall", "mob", "depress_bin", "mvpa",
    "hip_broad", "gs_max", "chronic_cvd_dm",
    "walk100m", "area_iv009", "edu_isced97", "marital_status", "wealth_hnetw", "bmi"
  )
  panel <- panel[, ..keep]

  bin_cols <- c("interviewed", "death", "hip", "walk", "bed", "toilet", "bath", "dress", "eat", "pain", "fall", "mob", "depress_bin", "mvpa", "hip_broad", "walk100m")
  for (cc in bin_cols) panel[, (cc) := as.integer(get(cc))]
  panel[, k := as.integer(k)]
  panel[, id := as.character(id)]

  setorder(panel, id, k)
  panel
}
