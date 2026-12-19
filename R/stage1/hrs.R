suppressPackageStartupMessages({
  library(data.table)
  library(haven)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

as_num <- function(x) suppressWarnings(as.numeric(x))

id_from_hhidpn <- function(x) {
  v <- as_num(x)
  out <- rep(NA_character_, length(v))
  ok <- !is.na(v)
  out[ok] <- format(round(v[ok]), scientific = FALSE, trim = TRUE)
  out
}

id_from_hhid_pn <- function(hhid, pn) {
  h <- as_num(hhid)
  p <- as_num(pn)
  out <- rep(NA_character_, length(h))
  ok <- !is.na(h) & !is.na(p)
  out[ok] <- format(round(h[ok] * 1000 + p[ok]), scientific = FALSE, trim = TRUE)
  out
}

bin01 <- function(x, yes = 1, no = 0) {
  v <- as_num(x)
  out <- rep(NA_integer_, length(v))
  out[!is.na(v) & v == yes] <- 1L
  out[!is.na(v) & v == no] <- 0L
  out
}

bin_adl <- function(x) {
  v <- as_num(x)
  out <- rep(NA_integer_, length(v))
  out[!is.na(v) & v == 0] <- 0L
  out[!is.na(v) & v %in% c(1, 2)] <- 1L
  out
}

mvpa_from_rand <- function(vg, md) {
  vg <- as_num(vg)
  md <- as_num(md)
  out <- rep(NA_integer_, length(vg))
  out[(vg %in% 1:3) | (md %in% 1:3)] <- 1L
  out[(vg %in% c(4, 5)) & (md %in% c(4, 5))] <- 0L
  out
}

pick_first_non_na <- function(...) {
  xs <- list(...)
  out <- xs[[1L]]
  if (length(xs) == 1L) return(out)
  for (i in 2:length(xs)) {
    idx <- is.na(out)
    out[idx] <- xs[[i]][idx]
  }
  out
}

read_stage1_map <- function(path) {
  map <- fread(path, na.strings = c("", "NA"), encoding = "UTF-8")
  req <- c("std_var", "raw_var", "default_value", "required", "note", "wave", "source_file", "label", "coding", "evidence")
  miss <- setdiff(req, names(map))
  if (length(miss)) stop("hrs_map.csv 缺少列: ", paste(miss, collapse = ", "), call. = FALSE)
  if (any(grepl("TO_VERIFY", map$raw_var, fixed = TRUE), na.rm = TRUE)) {
    stop("hrs_map.csv 仍有 TO_VERIFY。", call. = FALSE)
  }
  map[, std_var := trimws(as.character(std_var))]
  map[, raw_var := trimws(as.character(raw_var))]
  map[, source_file := trimws(as.character(source_file))]

  # 审计专用校验行不参与建模面板读取。
  map <- map[!grepl("^check_(score|time|finder)_", std_var)]

  # 所有非空 raw_var 必须给出相对 Raw_data 的精确 source_file。
  bad <- map[!is.na(raw_var) & nzchar(raw_var) & (is.na(source_file) | !nzchar(source_file))]
  if (nrow(bad)) {
    stop("hrs_map.csv 存在 raw_var 非空但 source_file 为空的行: ",
         paste(unique(bad$std_var), collapse = ", "), call. = FALSE)
  }
  map[]
}

map_raw <- function(map_dt, std_key) {
  v <- unique(map_dt[std_var == std_key & !is.na(raw_var) & nzchar(raw_var), raw_var])
  if (length(v) != 1L) stop("映射项不唯一或缺失: ", std_key, call. = FALSE)
  v[[1L]]
}

map_raw_vec <- function(map_dt, std_keys) {
  vapply(std_keys, function(sv) map_raw(map_dt, sv), FUN.VALUE = character(1))
}

read_source_by_map <- function(raw_root, map_dt, source_file_rel, required_std_vars = character()) {
  rows <- map_dt[source_file == source_file_rel & !is.na(raw_var) & nzchar(raw_var)]
  if (length(required_std_vars)) {
    miss <- setdiff(required_std_vars, rows$std_var)
    if (length(miss)) stop("映射缺少 source_file=", source_file_rel, " 的 std_var: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  vars <- unique(rows$raw_var)
  if (!length(vars)) stop("映射未指定读取列: ", source_file_rel, call. = FALSE)
  abs <- file.path(raw_root, source_file_rel)
  if (!file.exists(abs)) stop("缺少原始文件: ", abs, call. = FALSE)

  d0 <- read_dta(abs, n_max = 0)
  miss_var <- setdiff(vars, names(d0))
  if (length(miss_var)) stop("原始文件缺少映射列 [", source_file_rel, "]: ", paste(miss_var, collapse = ", "), call. = FALSE)

  as.data.table(read_dta(abs, col_select = tidyselect::all_of(vars)))
}

compute_death_wave <- function(iw_mat, alive_mat, death_year, waves, years) {
  iw <- apply(iw_mat, 2L, as_num)
  al <- apply(alive_mat, 2L, as_num)
  if (!is.matrix(iw)) iw <- matrix(iw, ncol = length(waves))
  if (!is.matrix(al)) al <- matrix(al, ncol = length(waves))

  n <- nrow(iw)
  max_year <- max(years)

  row_first_idx <- function(mat, vals) {
    hit <- matrix(mat %in% vals, nrow = nrow(mat), ncol = ncol(mat))
    apply(hit, 1L, function(z) {
      w <- which(z)
      if (length(w)) as.integer(w[[1L]]) else NA_integer_
    })
  }
  row_last_idx <- function(mat, vals) {
    hit <- matrix(mat %in% vals, nrow = nrow(mat), ncol = ncol(mat))
    apply(hit, 1L, function(z) {
      w <- which(z)
      if (length(w)) as.integer(w[[length(w)]]) else NA_integer_
    })
  }
  row_min_na <- function(...) {
    m <- cbind(...)
    apply(m, 1L, function(v) {
      u <- v[!is.na(v)]
      if (length(u)) as.integer(min(u)) else NA_integer_
    })
  }

  idx_iw56 <- row_first_idx(iw, c(5, 6))
  idx_al56 <- row_first_idx(al, c(5, 6))  # xALIVE==2 is presumed alive, excluded

  idx_post <- row_first_idx(iw, c(2, 3))
  idx_post <- ifelse(!is.na(idx_post) & idx_post < length(waves), idx_post + 1L, NA_integer_)

  # 状态证据优先：iwstat 5/6、xALIVE 5/6、以及 iwstat 2/3 的下一波（仅在窗口内）
  idx_status <- row_min_na(idx_iw56, idx_al56, idx_post)

  # 避免把当波本人访谈（iwstat==1）误截断
  idx_ok <- which(!is.na(idx_status))
  if (length(idx_ok)) {
    iw_at_status <- iw[cbind(idx_ok, idx_status[idx_ok])]
    idx_status[idx_ok[iw_at_status == 1]] <- NA_integer_
  }

  # 日历年仅用于“无状态证据”且晚于最后已确认访谈年份，且必须在 W10-W14 年份窗口内
  last_iv_idx <- row_last_idx(iw, c(1, 2, 3))
  last_iv_year <- rep(NA_real_, n)
  ok_iv <- which(!is.na(last_iv_idx))
  if (length(ok_iv)) last_iv_year[ok_iv] <- years[last_iv_idx[ok_iv]]

  idx_year <- rep(NA_integer_, n)
  use_year <- is.na(idx_status) & !is.na(death_year) & death_year <= max_year &
    (is.na(last_iv_year) | death_year > last_iv_year)
  if (any(use_year)) {
    tmp <- findInterval(death_year[use_year] - 1e-9, years) + 1L
    tmp[tmp < 1L | tmp > length(waves)] <- NA_integer_
    idx_year[use_year] <- tmp

    # 日历年映射后再次保护本人访谈波次
    u_idx <- which(use_year)
    ok2 <- which(!is.na(idx_year[use_year]))
    if (length(ok2)) {
      row_sel <- u_idx[ok2]
      col_sel <- idx_year[row_sel]
      iw_at_year <- iw[cbind(row_sel, col_sel)]
      idx_year[row_sel[iw_at_year == 1]] <- NA_integer_
    }
  }

  idx_death <- ifelse(!is.na(idx_status), idx_status, idx_year)
  out <- rep(NA_integer_, n)
  ok <- which(!is.na(idx_death))
  if (length(ok)) out[ok] <- as.integer(waves[idx_death[ok]])
  out
}

write_stage1_table <- function(dt, path) {
  if (exists("write_table_audited", mode = "function", inherits = TRUE)) {
    write_table_audited(dt, path)
  } else {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    fwrite(dt, path)
  }
}

build_hrs_stage1 <- function() {
  tag <- "hrs"
  cfg <- cohorts$cohorts[[tag]]
  raw_root <- file.path(
    cohorts$phase0$root,
    cohorts$phase0$scan_roots[[tag]],
    cfg$source$raw_subdir
  )

  map_path <- file.path("config", "variable_map", "hrs_map.csv")
  map_dt <- read_stage1_map(map_path)

  rand_sf <- "RAND HRS Longitudinal File 2020/randhrs1992_2020v2.dta"
  harm_sf <- "Gateway Harmonized HRS/H_HRS_d.dta"
  trk_sf  <- "Cross-Wave Tracker File/trk2020tr_r.dta"
  eol_sf  <- "Gateway Harmonized HRS End of Life/H_HRS_EOL_a.dta"
  h10c_sf <- "2010 HRS/H10C_R.dta"

  waves <- as.integer(cfg$waves_main)
  years <- as.integer(cfg$survey_years_main)
  stopifnot(length(waves) == length(years), identical(waves, 10:14))

  rand_needed <- c(
    "rand_hhidpn",
    as.vector(sapply(waves, function(w) c(
      sprintf("rand_r%siwstat", w),
      sprintf("rand_r%sagey_b", w),
      sprintf("rand_r%swalkra", w),
      sprintf("rand_r%sbeda", w),
      sprintf("rand_r%stoilta", w),
      sprintf("rand_r%sbatha", w),
      sprintf("rand_r%sdressa", w),
      sprintf("rand_r%seata", w),
      sprintf("rand_r%scesd", w),
      sprintf("rand_r%svgactx", w),
      sprintf("rand_r%smdactx", w)
    )))
  )

  harm_needed <- c(
    "harm_hhidpn",
    as.vector(sapply(c(9, waves), function(w) c(
      sprintf("harm_r%sfall", w),
      sprintf("harm_r%shipe", w),
      sprintf("harm_r%spaina", w),
      sprintf("harm_r%smobilseva", w),
      sprintf("harm_r%sgripsum", w),
      sprintf("harm_r%smbmi", w),
      sprintf("harm_inw%spm", w)
    )))
  )

  trk_needed <- c(
    "trk_hhid", "trk_pn", "trk_mage",
    "trk_malive", "trk_nalive", "trk_oalive", "trk_palive", "trk_qalive",
    "trk_miwwave", "trk_niwwave", "trk_oiwwave", "trk_piwwave", "trk_qiwwave",
    "trk_knowndeceasedyr", "trk_knowndeceasedmo", "trk_knowndeceasedsource",
    "trk_exdeathyr", "trk_exdeathmo", "trk_exdodsource"
  )

  eol_needed <- c("eol_hhidpn", "eol_raxyear", "eol_raxmonth")
  h10c_needed <- c("h10c_hhid", "h10c_pn", "h10c_mc079", "h10c_mc082")

  rand <- read_source_by_map(raw_root, map_dt, rand_sf, rand_needed)
  harm <- read_source_by_map(raw_root, map_dt, harm_sf, harm_needed)
  trk  <- read_source_by_map(raw_root, map_dt, trk_sf, trk_needed)
  eol  <- read_source_by_map(raw_root, map_dt, eol_sf, eol_needed)
  h10c <- read_source_by_map(raw_root, map_dt, h10c_sf, h10c_needed)

  rand[, id := id_from_hhidpn(get(map_raw(map_dt, "rand_hhidpn")))]
  harm[, id := id_from_hhidpn(get(map_raw(map_dt, "harm_hhidpn")))]
  trk[, id := id_from_hhid_pn(get(map_raw(map_dt, "trk_hhid")), get(map_raw(map_dt, "trk_pn")))]
  eol[, id := id_from_hhidpn(get(map_raw(map_dt, "eol_hhidpn")))]
  h10c[, id := id_from_hhid_pn(get(map_raw(map_dt, "h10c_hhid")), get(map_raw(map_dt, "h10c_pn")))]

  rand <- rand[!is.na(id) & nzchar(id)]
  harm <- harm[!is.na(id) & nzchar(id)]
  trk <- trk[!is.na(id) & nzchar(id)]
  eol <- eol[!is.na(id) & nzchar(id)]
  h10c <- h10c[!is.na(id) & nzchar(id)]

  setkey(rand, id)
  setkey(harm, id)
  setkey(trk, id)
  setkey(eol, id)
  setkey(h10c, id)

  master <- merge(rand, harm, by = "id", all = TRUE)
  master <- merge(master, trk, by = "id", all.x = TRUE)
  master <- merge(master, eol, by = "id", all.x = TRUE)

  # baseline age from RAND W10, fallback to tracker MAGE
  age_w10 <- as_num(master[[map_raw(map_dt, "rand_r10agey_b")]])
  age_fallback <- as_num(master[[map_raw(map_dt, "trk_mage")]])
  age_base <- pick_first_non_na(age_w10, age_fallback)

  long <- vector("list", length(waves))
  for (i in seq_along(waves)) {
    w <- waves[i]

    iw <- as_num(master[[map_raw(map_dt, sprintf("rand_r%siwstat", w))]])
    interviewed <- ifelse(!is.na(iw), as.integer(iw %in% c(1, 2, 3)), 0L)

    long[[i]] <- data.table(
      id = master$id,
      k = as.integer(i - 1L),
      wave = as.integer(w),
      year = as.integer(years[i]),
      age = age_base,
      iwstat = iw,
      interviewed = interviewed,
      hip = bin01(master[[map_raw(map_dt, sprintf("harm_r%shipe", w))]], yes = 1, no = 0),
      walk = bin_adl(master[[map_raw(map_dt, sprintf("rand_r%swalkra", w))]]),
      bed = bin_adl(master[[map_raw(map_dt, sprintf("rand_r%sbeda", w))]]),
      toilet = bin_adl(master[[map_raw(map_dt, sprintf("rand_r%stoilta", w))]]),
      bath = bin_adl(master[[map_raw(map_dt, sprintf("rand_r%sbatha", w))]]),
      dress = bin_adl(master[[map_raw(map_dt, sprintf("rand_r%sdressa", w))]]),
      eat = bin_adl(master[[map_raw(map_dt, sprintf("rand_r%seata", w))]]),
      pain = bin01(master[[map_raw(map_dt, sprintf("harm_r%spaina", w))]], yes = 1, no = 0),
      fall = bin01(master[[map_raw(map_dt, sprintf("harm_r%sfall", w))]], yes = 1, no = 0),
      mob = bin01(master[[map_raw(map_dt, sprintf("harm_r%smobilseva", w))]], yes = 1, no = 0),
      depress_bin = {
        cesd <- as_num(master[[map_raw(map_dt, sprintf("rand_r%scesd", w))]])
        out <- rep(NA_integer_, length(cesd))
        out[!is.na(cesd)] <- ifelse(cesd[!is.na(cesd)] >= cfg$depression_cutoff, 1L, 0L)
        out
      },
      mvpa = mvpa_from_rand(
        master[[map_raw(map_dt, sprintf("rand_r%svgactx", w))]],
        master[[map_raw(map_dt, sprintf("rand_r%smdactx", w))]]
      )
    )
  }

  panel <- rbindlist(long, use.names = TRUE)
  setorder(panel, id, k)

  # keep all with baseline interview at W10
  base_ids <- panel[k == 0L & interviewed == 1L, unique(id)]
  panel <- panel[id %in% base_ids]

  # death integration
  trk_alive_cols <- map_raw_vec(map_dt, c("trk_malive", "trk_nalive", "trk_oalive", "trk_palive", "trk_qalive"))
  iw_cols <- map_raw_vec(map_dt, sprintf("rand_r%siwstat", waves))

  death_year <- pick_first_non_na(
    as_num(master[[map_raw(map_dt, "trk_knowndeceasedyr")]]),
    as_num(master[[map_raw(map_dt, "trk_exdeathyr")]]),
    as_num(master[[map_raw(map_dt, "eol_raxyear")]])
  )

  iw_mat <- as.matrix(master[, ..iw_cols])
  alive_mat <- as.matrix(master[, ..trk_alive_cols])
  death_wave <- compute_death_wave(
    iw_mat = iw_mat,
    alive_mat = alive_mat,
    death_year = death_year,
    waves = waves,
    years = years
  )

  death_dt <- data.table(id = master$id, death_wave = death_wave)
  panel <- merge(panel, death_dt, by = "id", all.x = TRUE)
  panel[, death := as.integer(!is.na(death_wave) & wave == death_wave)]

  # keep death row for truncation
  panel <- panel[, {
    hit <- which(death == 1L)
    if (length(hit)) .SD[seq_len(hit[1L])] else .SD
  }, by = id]

  # non-interview waves: preserve death/interview only, keep status vars missing
  nonint <- panel$interviewed != 1L
  for (v in c("hip", "walk", "bed", "toilet", "bath", "dress", "eat", "pain", "fall", "mob", "depress_bin", "mvpa")) {
    panel[nonint, (v) := NA_integer_]
  }

  # outputs required by Stage 1 interface
  keep <- c("id", "k", "age", "interviewed", "death", "hip", "walk", "bed", "toilet", "bath", "dress", "eat", "pain", "fall", "mob", "depress_bin", "mvpa", "wave", "year", "iwstat")
  panel <- panel[, ..keep]

  # ---- audits (aggregated, no id) ----
  panel_cov <- panel[, .(
    rows = .N,
    interviewed_n = sum(interviewed == 1L, na.rm = TRUE),
    death_n = sum(death == 1L, na.rm = TRUE),
    hip_non_missing = sum(!is.na(hip)),
    fall_non_missing = sum(!is.na(fall)),
    mvpa_non_missing = sum(!is.na(mvpa))
  ), by = .(k, wave, year)]
  write_stage1_table(panel_cov, file.path("outputs", "audit_logs", "stage1_hrs_panel_coverage.csv"))

  # baseline age-gated fall/hip audit with H10C raw vs harmonized
  base <- merge(
    panel[k == 0L, .(id, age, iwstat)],
    harm[, .(
      id,
      r10fall = get(map_raw(map_dt, "harm_r10fall")),
      r10hipe = get(map_raw(map_dt, "harm_r10hipe"))
    )],
    by = "id", all.x = TRUE
  )
  base <- merge(base, h10c[, .(
    id,
    MC079 = get(map_raw(map_dt, "h10c_mc079")),
    MC082 = get(map_raw(map_dt, "h10c_mc082"))
  )], by = "id", all.x = TRUE)

  base[, age_grp := fifelse(age >= 65, "65plus", fifelse(age >= 60 & age <= 64, "60_64", "lt60"))]
  base <- base[age_grp %in% c("60_64", "65plus")]

  mk_gate <- function(dt, var, source) {
    x <- dt[[var]]
    xn <- as_num(x)
    tg <- ifelse(is.na(x), haven::na_tag(x), NA_character_)
    tmp <- data.table(age_grp = dt$age_grp, xn = xn, tg = tg)
    out <- tmp[, .(
      n = .N,
      non_missing = sum(!is.na(xn)),
      non_missing_pct = round(100 * sum(!is.na(xn)) / pmax(.N, 1), 2),
      positive = sum(xn == 1, na.rm = TRUE),
      positive_pct_non_missing = round(100 * sum(xn == 1, na.rm = TRUE) / pmax(sum(!is.na(xn)), 1), 2),
      tag_a = sum(tg == "a", na.rm = TRUE),
      tag_d = sum(tg == "d", na.rm = TRUE),
      tag_r = sum(tg == "r", na.rm = TRUE),
      tag_s = sum(tg == "s", na.rm = TRUE)
    ), by = .(age_grp)]
    out[, `:=`(source = source, variable = var)]
    setcolorder(out, c("source", "variable", "age_grp", "n", "non_missing", "non_missing_pct", "positive", "positive_pct_non_missing", "tag_a", "tag_d", "tag_r", "tag_s"))
    out
  }

  gate_dt <- rbindlist(list(
    mk_gate(base, "r10fall", "harm"),
    mk_gate(base, "r10hipe", "harm"),
    mk_gate(base, "MC079", "h10c_raw"),
    mk_gate(base, "MC082", "h10c_raw")
  ), use.names = TRUE)
  setorder(gate_dt, source, variable, age_grp)
  write_stage1_table(gate_dt, file.path("outputs", "audit_logs", "stage1_hrs_fall_hip_age_gate.csv"))

  # physical measures W10 and W9 fallback (denominator: baseline interviewed)
  pm <- merge(
    panel[k == 0L, .(id, age)],
    harm[, .(
      id,
      inw9pm = get(map_raw(map_dt, "harm_inw9pm")),
      inw10pm = get(map_raw(map_dt, "harm_inw10pm")),
      r9gripsum = get(map_raw(map_dt, "harm_r9gripsum")),
      r10gripsum = get(map_raw(map_dt, "harm_r10gripsum")),
      r9mbmi = get(map_raw(map_dt, "harm_r9mbmi")),
      r10mbmi = get(map_raw(map_dt, "harm_r10mbmi"))
    )],
    by = "id", all.x = TRUE
  )

  pm[, age_grp := fifelse(age >= 65, "65plus", fifelse(age >= 60 & age <= 64, "60_64", "lt60"))]
  pm <- pm[age >= 60]

  pm[, g10 := as_num(r10gripsum)]
  pm[, b10 := as_num(r10mbmi)]
  pm[, g9 := as_num(r9gripsum)]
  pm[, b9 := as_num(r9mbmi)]

  pm[, g10_ok := !is.na(g10)]
  pm[, b10_ok := !is.na(b10)]
  pm[, g9_ok := !is.na(g9)]
  pm[, b9_ok := !is.na(b9)]

  pm[, g_fill := g10_ok | (!g10_ok & g9_ok)]
  pm[, b_fill := b10_ok | (!b10_ok & b9_ok)]
  pm[, pair_w10 := g10_ok & b10_ok]
  pm[, pair_fill_any := g_fill & b_fill]
  pm[, pair_fill_samewave := (g10_ok & b10_ok) | (!g10_ok & !b10_ok & g9_ok & b9_ok)]

  pm_one <- pm[, .(
    n = .N,
    grip_w10_obs = sum(g10_ok),
    grip_w10_missing = sum(!g10_ok),
    bmi_w10_obs = sum(b10_ok),
    bmi_w10_missing = sum(!b10_ok),
    pair_w10_obs = sum(pair_w10),
    pair_w10_missing = sum(!pair_w10),
    grip_after_w9_fill = sum(g_fill),
    bmi_after_w9_fill = sum(b_fill),
    pair_after_w9_fill_any = sum(pair_fill_any),
    pair_after_w9_fill_samewave = sum(pair_fill_samewave),
    inw10pm_yes = sum(as_num(inw10pm) == 1, na.rm = TRUE),
    inw9pm_yes = sum(as_num(inw9pm) == 1, na.rm = TRUE)
  ), by = .(age_grp)]

  pm_all <- pm[, .(
    n = .N,
    grip_w10_obs = sum(g10_ok),
    grip_w10_missing = sum(!g10_ok),
    bmi_w10_obs = sum(b10_ok),
    bmi_w10_missing = sum(!b10_ok),
    pair_w10_obs = sum(pair_w10),
    pair_w10_missing = sum(!pair_w10),
    grip_after_w9_fill = sum(g_fill),
    bmi_after_w9_fill = sum(b_fill),
    pair_after_w9_fill_any = sum(pair_fill_any),
    pair_after_w9_fill_samewave = sum(pair_fill_samewave),
    inw10pm_yes = sum(as_num(inw10pm) == 1, na.rm = TRUE),
    inw9pm_yes = sum(as_num(inw9pm) == 1, na.rm = TRUE)
  )]
  pm_all[, age_grp := "60plus"]

  pm_cov <- rbindlist(list(pm_one, pm_all), use.names = TRUE)
  for (nm in setdiff(names(pm_cov), c("age_grp", "n"))) {
    pm_cov[, (paste0(nm, "_pct")) := round(100 * get(nm) / pmax(n, 1), 2)]
  }
  pm_cov[, age_grp_order := match(age_grp, c("60_64", "65plus", "60plus"))]
  setorder(pm_cov, age_grp_order)
  pm_cov[, age_grp_order := NULL]
  write_stage1_table(pm_cov, file.path("outputs", "audit_logs", "stage1_hrs_pm_w9_w10_coverage.csv"))

  # non-filtered quality check: keep non-positive values, report anomalies explicitly
  pm_q1 <- pm[, .(
    n = .N,
    grip_w10_non_missing_raw = sum(!is.na(g10)),
    grip_w10_eq0 = sum(g10 == 0, na.rm = TRUE),
    grip_w9_non_missing_raw = sum(!is.na(g9)),
    grip_w9_eq0 = sum(g9 == 0, na.rm = TRUE),
    bmi_w10_non_missing_raw = sum(!is.na(b10)),
    bmi_w10_lt10 = sum(b10 < 10, na.rm = TRUE),
    bmi_w9_non_missing_raw = sum(!is.na(b9)),
    bmi_w9_lt10 = sum(b9 < 10, na.rm = TRUE)
  ), by = .(age_grp)]
  pm_qall <- pm[, .(
    n = .N,
    grip_w10_non_missing_raw = sum(!is.na(g10)),
    grip_w10_eq0 = sum(g10 == 0, na.rm = TRUE),
    grip_w9_non_missing_raw = sum(!is.na(g9)),
    grip_w9_eq0 = sum(g9 == 0, na.rm = TRUE),
    bmi_w10_non_missing_raw = sum(!is.na(b10)),
    bmi_w10_lt10 = sum(b10 < 10, na.rm = TRUE),
    bmi_w9_non_missing_raw = sum(!is.na(b9)),
    bmi_w9_lt10 = sum(b9 < 10, na.rm = TRUE)
  )]
  pm_qall[, age_grp := "60plus"]
  pm_q <- rbindlist(list(pm_q1, pm_qall), use.names = TRUE)
  for (nm in setdiff(names(pm_q), c("age_grp", "n"))) {
    pm_q[, (paste0(nm, "_pct")) := round(100 * get(nm) / pmax(n, 1), 2)]
  }
  pm_q[, age_grp_order := match(age_grp, c("60_64", "65plus", "60plus"))]
  setorder(pm_q, age_grp_order)
  pm_q[, age_grp_order := NULL]
  write_stage1_table(pm_q, file.path("outputs", "audit_logs", "stage1_hrs_pm_raw_quality.csv"))

  # tracker-iwstat consistency + death source completeness
  trk_cross <- merge(
    panel[, .(id, wave, iwstat)],
    trk[, .(
      id,
      MIWWAVE = as_num(get(map_raw(map_dt, "trk_miwwave"))),
      NIWWAVE = as_num(get(map_raw(map_dt, "trk_niwwave"))),
      OIWWAVE = as_num(get(map_raw(map_dt, "trk_oiwwave"))),
      PIWWAVE = as_num(get(map_raw(map_dt, "trk_piwwave"))),
      QIWWAVE = as_num(get(map_raw(map_dt, "trk_qiwwave")))
    )],
    by = "id", all.x = TRUE
  )
  trk_cross[, iwwave := fifelse(wave == 10, MIWWAVE,
                         fifelse(wave == 11, NIWWAVE,
                         fifelse(wave == 12, OIWWAVE,
                         fifelse(wave == 13, PIWWAVE, QIWWAVE))))]
  trk_cross <- trk_cross[, .N, by = .(wave, iwstat = as_num(iwstat), iwwave)]
  setorder(trk_cross, wave, iwstat, iwwave)
  write_stage1_table(trk_cross, file.path("outputs", "audit_logs", "stage1_hrs_tracker_iwstat_cross.csv"))

  death_merge <- merge(
    trk[, .(
      id,
      known_year = as_num(get(map_raw(map_dt, "trk_knowndeceasedyr"))),
      exdeath_year = as_num(get(map_raw(map_dt, "trk_exdeathyr")))
    )],
    eol[, .(
      id,
      eol_raxyear = as_num(get(map_raw(map_dt, "eol_raxyear")))
    )],
    by = "id", all = TRUE
  )
  death_src <- death_merge[, .(
    n = .N,
    known_year = sum(!is.na(known_year)),
    exdeath_year = sum(!is.na(exdeath_year)),
    eol_raxyear = sum(!is.na(eol_raxyear)),
    any_death_year = sum(!is.na(pick_first_non_na(known_year, exdeath_year, eol_raxyear)))
  )]
  write_stage1_table(death_src, file.path("outputs", "audit_logs", "stage1_hrs_death_source.csv"))

  # concise notes
  notes <- c(
    "# HRS Stage1 审计说明（W10–W14）",
    "",
    "- 数据源：RAND 1992-2020 V2；Gateway Harmonized H_HRS_d；Tracker 2020；H_HRS_EOL_a；H10C_R。",
    "- 访谈判定：r*iwstat in {1,2,3} 记 interviewed=1；其中 2/3 为访后死亡或代理访谈死亡，不在当波记作死亡。",
    "- 死亡状态核查：Tracker xALIVE==2 视为 presumed alive，不作为死亡证据；仅 xALIVE 5/6 与 iwstat 5/6 作为状态死亡来源。日历年（KNOWNDECEASED/EXDEATH/EOL raxyear）仅用于无状态证据且晚于最后已确认面访年份。",
    "- 跌倒/髋骨折门控证据：H10C 问卷 C079/C082 存在 A019<65 跳转（见 04hr10C.pdf 抽取页 46–47），60–64 岁组 r10fall/r10hipe 近乎全缺失，按结构缺失保留 NA。",
    "- pain 采用 rW_paina（疼痛干扰日常活动）作为关节痛代理指标，不等同关节部位痛；mob 采用 rW_mobilseva，按字典核实编码 0=无/1=有，特殊码保留 NA。",
    "- MVPA 规则：rW_vgactx 或 rW_mdactx 仅 1/2/3（每天、每周>1次、每周1次）记规律；4（每月1-3次）与5（几乎不）记不规律。",
    "- 体测规则：基线样本不因体测缺失剔除；r10gripsum/r10mbmi 先报 W10 覆盖，再仅用 W9 回补缺项，分别给出单项覆盖、双项覆盖、同波配对覆盖；另独立输出未过滤非缺失率与异常值（W10/W9 grip=0、W9 BMI<10）。"
  )
  dir.create(file.path("outputs", "audit_logs"), recursive = TRUE, showWarnings = FALSE)
  writeLines(notes, file.path("outputs", "audit_logs", "stage1_hrs_notes.md"), useBytes = TRUE)

  setorder(panel, id, k)
  panel[]
}
