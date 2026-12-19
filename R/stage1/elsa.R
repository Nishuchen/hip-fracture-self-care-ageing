# Stage 1 ELSA builder (audit-only)
# - build_elsa_stage1(): 仅按已核实映射 CSV 读取、构建 W4-W8 面板并输出审计

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

as_num <- function(x) suppressWarnings(as.numeric(x))

recode_01 <- function(x, yes = 1, no = 0) {
  v <- as_num(x)
  out <- rep(NA_integer_, length(v))
  out[!is.na(v) & v == yes] <- 1L
  out[!is.na(v) & v == no] <- 0L
  out
}

recode_12_to01 <- function(x) {
  v <- as_num(x)
  out <- rep(NA_integer_, length(v))
  out[!is.na(v) & v == 1] <- 1L
  out[!is.na(v) & v == 2] <- 0L
  out
}

as_year <- function(x) {
  v <- as_num(x)
  v[!is.finite(v) | v < 1900 | v > 2100] <- NA_real_
  v
}

wealth_quintile <- function(x) {
  out <- rep(NA_integer_, length(x))
  idx <- which(is.finite(x))
  if (length(idx) < 5L) return(out)
  r <- data.table::frank(x[idx], ties.method = "average", na.last = "keep")
  out[idx] <- pmax(1L, pmin(5L, as.integer(ceiling(5 * r / max(r, na.rm = TRUE)))))
  out
}

mvpa_from_md_vg <- function(md, vg) {
  mdv <- as_num(md)
  vgv <- as_num(vg)
  out <- rep(NA_integer_, length(mdv))
  out[(mdv %in% c(2, 3)) | (vgv %in% c(2, 3))] <- 1L
  out[(mdv %in% c(4, 5)) & (vgv %in% c(4, 5))] <- 0L
  out
}

elsa_stage1_paths <- function() {
  if (!exists("cohorts", inherits = TRUE)) stop("请先 source('R/common.R')", call. = FALSE)
  cfg <- cohorts$cohorts$elsa
  root <- file.path(
    cohorts$phase0$root,
    cohorts$phase0$scan_roots$elsa,
    cfg$source$raw_subdir,
    cfg$inventory_paths$preferred_tree
  )
  root <- normalizePath(root, mustWork = TRUE)
  rel_prefix <- cfg$inventory_paths$preferred_tree
  rel <- function(x) file.path(rel_prefix, x)

  list(
    raw_root = root,
    rel_prefix = rel_prefix,
    g3 = rel("h_elsa_g3.dta"),
    core4 = rel("wave4/wave_4_elsa_data_v3.dta"),
    core5 = rel("wave5/wave_5_elsa_data_v4.dta"),
    core6 = rel("wave6/wave_6_elsa_data_v2.dta"),
    core7 = rel("wave7/wave_7_elsa_data.dta"),
    core8 = rel("wave8/wave_8_elsa_data_eul_v2.dta"),
    nurse4 = rel("wave4/wave_4_nurse_data.dta"),
    eol_h = rel("h_elsa_eol_a2.dta"),
    eol_w4 = rel("wave4/elsa_eol_w4_archive_v1.dta"),
    eol_w6 = rel("elsa_endoflife_w6archive.dta"),
    g3_doc = "UKDA-5050-stata/mrdoc/pdf/5050_harmonized_elsa_g3_2002-2019.pdf"
  )
}

# ---------- mapping ----------

required_map_cols <- c("std_var", "raw_var", "default_value", "required", "note", "wave", "source_file", "label", "coding", "evidence")

read_elsa_map <- function(map_path = file.path("config", "variable_map", "elsa_map.csv")) {
  if (!file.exists(map_path)) stop("映射文件不存在: ", map_path, call. = FALSE)
  mp <- data.table::fread(map_path, na.strings = c("", "NA"), encoding = "UTF-8")
  miss <- setdiff(required_map_cols, names(mp))
  if (length(miss)) stop("映射文件缺少列: ", paste(miss, collapse = ", "), call. = FALSE)
  mp[, `:=`(
    std_var = trimws(as.character(std_var)),
    raw_var = trimws(as.character(raw_var)),
    wave = trimws(as.character(wave)),
    source_file = trimws(as.character(source_file))
  )]
  mp <- mp[!(grepl("^check_score_", std_var, ignore.case = TRUE))]
  mp
}

normalize_source_rel <- function(source_file, rel_prefix) {
  sf <- gsub("\\\\", "/", source_file)
  pref <- gsub("\\\\", "/", rel_prefix)
  sf <- sub(paste0("^", pref, "/?"), "", sf)
  sf
}

build_file_colspec_from_map <- function(mp, rel_prefix) {
  x <- copy(mp)
  x <- x[nzchar(raw_var) & nzchar(source_file)]
  if (!nrow(x)) stop("映射中没有可读取字段", call. = FALSE)
  x[, rel_in_root := normalize_source_rel(source_file, rel_prefix)]
  spec <- split(x, x$rel_in_root)
  lapply(spec, function(dt) unique(c("idauniq", dt$raw_var)))
}

load_elsa_sources_by_map <- function(paths, mp) {
  colspec <- build_file_colspec_from_map(mp, paths$rel_prefix)
  out <- list()
  for (rel in names(colspec)) {
    abs <- file.path(paths$raw_root, rel)
    if (!file.exists(abs)) stop("映射指定文件不存在: ", abs, call. = FALSE)
    dt <- data.table::as.data.table(haven::read_dta(abs, col_select = tidyselect::all_of(colspec[[rel]])))
    if (!"idauniq" %in% names(dt)) stop("文件缺少 idauniq: ", rel, call. = FALSE)
    dt[, idauniq := as.character(idauniq)]
    out[[rel]] <- dt
  }
  out
}

get_map_var <- function(mp, std_name, wave_name = NULL, source_file_name = NULL, allow_multi = FALSE, required = TRUE) {
  x <- mp[std_var == std_name]
  if (!is.null(wave_name)) x <- x[wave == wave_name]
  if (!is.null(source_file_name)) x <- x[source_file == source_file_name]
  x <- x[nzchar(raw_var)]
  if (!nrow(x)) {
    if (required) stop("映射缺失: std_var=", std_name, if (!is.null(wave_name)) paste0(", wave=", wave_name), call. = FALSE)
    return(character())
  }
  v <- unique(x$raw_var)
  if (!allow_multi && length(v) != 1L) stop("映射不唯一: std_var=", std_name, if (!is.null(wave_name)) paste0(", wave=", wave_name), call. = FALSE)
  v
}

get_source_file <- function(paths, tag) {
  switch(tag,
    g3 = normalize_source_rel(paths$g3, paths$rel_prefix),
    core4 = normalize_source_rel(paths$core4, paths$rel_prefix),
    core5 = normalize_source_rel(paths$core5, paths$rel_prefix),
    core6 = normalize_source_rel(paths$core6, paths$rel_prefix),
    core7 = normalize_source_rel(paths$core7, paths$rel_prefix),
    core8 = normalize_source_rel(paths$core8, paths$rel_prefix),
    nurse4 = normalize_source_rel(paths$nurse4, paths$rel_prefix),
    eol_h = normalize_source_rel(paths$eol_h, paths$rel_prefix),
    eol_w4 = normalize_source_rel(paths$eol_w4, paths$rel_prefix),
    eol_w6 = normalize_source_rel(paths$eol_w6, paths$rel_prefix),
    stop("未知 tag: ", tag, call. = FALSE)
  )
}

# ---------- death fusion ----------

wave_ref_years <- function(g3dt, iwstat_vars, iwyear_vars) {
  refs <- setNames(rep(NA_real_, length(iwstat_vars)), names(iwstat_vars))
  for (nm in names(iwstat_vars)) {
    iw <- as_num(g3dt[[iwstat_vars[[nm]]]])
    yr <- as_year(g3dt[[iwyear_vars[[nm]]]])
    y <- yr[iw == 1]
    refs[nm] <- if (length(y)) stats::median(y, na.rm = TRUE) else NA_real_
  }
  # fallback nominal years
  fb <- c(`4` = 2008, `5` = 2010, `6` = 2012, `7` = 2014, `8` = 2016, `9` = 2018)
  for (w in names(refs)) if (!is.finite(refs[w])) refs[w] <- fb[w]
  refs
}

assign_wave_by_year <- function(death_year, last_iw_wave, ref_years) {
  if (!is.finite(death_year)) return(NA_integer_)
  min_wave <- max(5L, as.integer(last_iw_wave) + 1L)
  cands <- as.integer(names(ref_years))
  cands <- cands[cands >= min_wave]
  if (!length(cands)) return(NA_integer_)
  for (w in cands) {
    if (death_year <= ref_years[as.character(w)]) return(as.integer(w))
  }
  as.integer(max(cands))
}

build_death_registry <- function(g3, eol_h, iwstat_vars, iwyear_vars) {
  ids <- as.character(g3$idauniq)
  n <- length(ids)

  iwstat_mat <- sapply(iwstat_vars, function(v) as_num(g3[[v]]))
  iwyear_mat <- sapply(iwyear_vars, function(v) as_year(g3[[v]]))
  waves <- as.integer(names(iwstat_vars))

  last_iw_wave <- rep(NA_integer_, n)
  last_iw_year <- rep(NA_real_, n)
  iw5_wave <- rep(NA_integer_, n)
  iw6_prev_wave <- rep(NA_integer_, n)

  for (i in seq_len(n)) {
    st <- iwstat_mat[i, ]
    yr <- iwyear_mat[i, ]
    interviewed_w <- waves[st == 1]
    if (length(interviewed_w)) {
      last_iw_wave[i] <- max(interviewed_w, na.rm = TRUE)
      pos <- match(last_iw_wave[i], waves)
      last_iw_year[i] <- yr[pos]
    }
    w5 <- waves[st == 5]
    if (length(w5)) iw5_wave[i] <- min(w5, na.rm = TRUE)
    w6 <- waves[st == 6]
    if (length(w6)) {
      x <- w6 - 1L
      x <- x[x >= 4L]
      if (length(x)) iw6_prev_wave[i] <- min(x, na.rm = TRUE)
    }
  }

  radyear <- as_year(g3$radyear)

  eh <- eol_h[, .(
    idauniq = as.character(idauniq),
    eol_raxyear = as_year(raxyear),
    eol_raxt = as_num(raxt),
    eol_lastcore = as_num(ralstcore)
  )]
  z <- merge(data.table::data.table(id = ids), eh, by.x = "id", by.y = "idauniq", all.x = TRUE)
  z[, radyear := radyear]
  z[, last_iw_wave := last_iw_wave]
  z[, last_iw_year := last_iw_year]
  z[, iw5_wave := iw5_wave]
  z[, iw6_prev_wave := iw6_prev_wave]

  ref_years <- wave_ref_years(g3, iwstat_vars, iwyear_vars)

  z[, objective_wave := as.integer(NA)]
  z[, objective_source := NA_character_]
  z[is.finite(iw5_wave), `:=`(objective_wave = as.integer(iw5_wave), objective_source = "iwstat5")]

  # raxt 作为客观波次补充（仅在未有 iwstat5 时）
  z[is.na(objective_wave) & is.finite(eol_raxt) & eol_raxt %in% 5:9,
    `:=`(objective_wave = as.integer(eol_raxt), objective_source = "eol_raxt")]

  z[, death_year := fifelse(is.finite(radyear), radyear, eol_raxyear)]
  z[, death_year_source := fifelse(is.finite(radyear), "radyear", fifelse(is.finite(eol_raxyear), "eol_raxyear", NA_character_))]
  z[, death_year_valid := as.integer(is.finite(death_year) & (is.na(last_iw_year) | death_year >= last_iw_year))]

  z[, year_wave := mapply(assign_wave_by_year, death_year, fifelse(is.na(last_iw_wave), 4L, last_iw_wave), MoreArgs = list(ref_years = ref_years))]

  # 最终赋波：iwstat=5 优先 > EOL 客观波次 > 年份补洞（且不得早于最后访谈年）
  z[, event_wave := objective_wave]
  z[, event_source := objective_source]
  z[is.na(event_wave) & death_year_valid == 1L & is.finite(year_wave), `:=`(event_wave = as.integer(year_wave), event_source = paste0("year_fill_", death_year_source))]

  z[!(event_wave %in% 4:9), `:=`(event_wave = NA_integer_, event_source = NA_character_)]

  z[, contradiction_objective_vs_year := as.integer(
    is.finite(objective_wave) & death_year_valid == 1L & is.finite(year_wave) & as.integer(objective_wave) != as.integer(year_wave)
  )]

  z[, .(
    id,
    event_wave = as.integer(event_wave),
    event_source,
    objective_wave = as.integer(objective_wave),
    objective_source,
    year_wave = as.integer(year_wave),
    death_year,
    death_year_source,
    death_year_valid = as.integer(death_year_valid),
    contradiction_objective_vs_year,
    last_iw_wave = as.integer(last_iw_wave),
    last_iw_year,
    iw5_wave = as.integer(iw5_wave),
    iw6_prev_wave = as.integer(iw6_prev_wave)
  )]
}

build_death_audit <- function(g3, death_registry, base_ids, iwstat_vars, iwyear_vars) {
  x <- g3[idauniq %in% base_ids]
  dr <- death_registry[id %in% base_ids]

  x <- merge(
    x[, .(
      id = as.character(idauniq),
      age_base = as_num(r4agey),
      radyear = as_year(radyear),
      r4iwstat = as_num(get(iwstat_vars[["4"]])),
      r5iwstat = as_num(get(iwstat_vars[["5"]])),
      r6iwstat = as_num(get(iwstat_vars[["6"]])),
      r7iwstat = as_num(get(iwstat_vars[["7"]])),
      r8iwstat = as_num(get(iwstat_vars[["8"]])),
      r9iwstat = as_num(get(iwstat_vars[["9"]])),
      r4iwindy = as_year(get(iwyear_vars[["4"]])),
      r5iwindy = as_year(get(iwyear_vars[["5"]])),
      r6iwindy = as_year(get(iwyear_vars[["6"]])),
      r7iwindy = as_year(get(iwyear_vars[["7"]])),
      r8iwindy = as_year(get(iwyear_vars[["8"]])),
      r9iwindy = as_year(get(iwyear_vars[["9"]]))
    )],
    dr,
    by = "id",
    all.x = TRUE
  )

  intervals <- data.table::data.table(
    start_wave = 4:8,
    end_wave = 5:9,
    interval = c("W4-W5", "W5-W6", "W6-W7", "W7-W8", "W8-W9")
  )

  groups <- list(
    all = x$id,
    age60 = x[age_base >= 60, id],
    age65 = x[age_base >= 65, id]
  )

  one_group <- function(group_name, ids) {
    dead <- character()
    rows <- vector("list", nrow(intervals))

    for (j in seq_len(nrow(intervals))) {
      sw <- intervals$start_wave[j]
      ew <- intervals$end_wave[j]
      st_col <- paste0("r", sw, "iwstat")
      en_col <- paste0("r", ew, "iwstat")
      sy_col <- paste0("r", sw, "iwindy")
      ey_col <- paste0("r", ew, "iwindy")

      risk_ids <- setdiff(ids, dead)
      r <- x[id %in% risk_ids]
      st <- as_num(r[[st_col]])
      en <- as_num(r[[en_col]])
      sy <- as_year(r[[sy_col]])
      ey <- as_year(r[[ey_col]])

      # 客观新发（仅 iwstat=5）
      g3_new <- r$id[which(!is.na(en) & en == 5)]
      suspicious <- r$id[which(!is.na(en) & en == 6)]
      unknown_lost <- r$id[which(is.na(en) | en %in% c(0, 4, 7, 9))]

      rad_in <- r$id[which(is.finite(r$radyear) & (!is.finite(sy) | r$radyear >= sy) & (!is.finite(ey) | r$radyear <= ey))]

      src <- ifelse(is.na(r$event_source), "", r$event_source)
      idx_dedup <- which(!is.na(r$event_wave) & r$event_wave == ew)
      idx_eol <- which(!is.na(r$event_wave) & r$event_wave == ew & grepl("^eol", src))
      dedup_new <- unique(r$id[idx_dedup])
      eol_new <- unique(r$id[idx_eol])

      prev_ivw_ids <- r$id[which(!is.na(st) & st == 1)]
      dedup_prev <- intersect(dedup_new, prev_ivw_ids)

      rows[[j]] <- data.table::data.table(
        group = group_name,
        interval = intervals$interval[j],
        start_wave = sw,
        end_wave = ew,
        risk_start = nrow(r),
        prev_wave_interviewed_risk = length(prev_ivw_ids),
        iwstat_0 = sum(en == 0, na.rm = TRUE),
        iwstat_1 = sum(en == 1, na.rm = TRUE),
        iwstat_3 = sum(en == 3, na.rm = TRUE),
        iwstat_4 = sum(en == 4, na.rm = TRUE),
        iwstat_5 = sum(en == 5, na.rm = TRUE),
        iwstat_6 = sum(en == 6, na.rm = TRUE),
        iwstat_7 = sum(en == 7, na.rm = TRUE),
        iwstat_9 = sum(en == 9, na.rm = TRUE),
        iwstat_missing = sum(is.na(en)),
        suspicious_death_n = length(suspicious),
        unknown_or_lost_n = length(unknown_lost),
        g3_new_death_n = length(g3_new),
        radyear_in_interval_n = length(rad_in),
        eol_new_death_n = length(eol_new),
        dedup_new_death_n = length(dedup_new),
        dedup_new_death_prev_ivw_n = length(dedup_prev),
        death_rate_risk_pct = ifelse(nrow(r) > 0, round(100 * length(dedup_new) / nrow(r), 4), NA_real_),
        death_rate_prev_ivw_pct = ifelse(length(prev_ivw_ids) > 0, round(100 * length(dedup_prev) / length(prev_ivw_ids), 4), NA_real_)
      )

      dead <- union(dead, dedup_new)
    }

    data.table::rbindlist(rows)
  }

  data.table::rbindlist(lapply(names(groups), function(g) one_group(g, groups[[g]])))
}

# ---------- core pain ----------

build_core_pain_long <- function(tables, paths, mp) {
  out <- vector("list", 5L)
  for (w in 4:8) {
    wave_tag <- paste0("W", w)
    core_rel <- get_source_file(paths, paste0("core", w))
    dt <- tables[[core_rel]]
    if (is.null(dt)) stop("缺少 core 数据: ", core_rel, call. = FALSE)

    v_screen <- get_map_var(mp, "pain_screen", wave = wave_tag, required = TRUE)
    v_hip <- get_map_var(mp, "pain_hip_site", wave = wave_tag, required = TRUE)
    v_knee <- get_map_var(mp, "pain_knee_site", wave = wave_tag, required = TRUE)

    ps <- recode_12_to01(dt[[v_screen]])
    ph <- recode_01(dt[[v_hip]], yes = 1, no = 0)
    pk <- recode_01(dt[[v_knee]], yes = 1, no = 0)

    pain <- rep(NA_integer_, nrow(dt))
    pain[ph == 1L | pk == 1L] <- 1L
    pain[is.na(pain) & ps == 0L] <- 0L
    pain[is.na(pain) & ps == 1L & ph == 0L & pk == 0L] <- 0L

    out[[w - 3L]] <- data.table::data.table(
      id = as.character(dt$idauniq),
      wave = as.integer(w),
      pain = pain,
      pain_screen = ps,
      pain_hip_site = ph,
      pain_knee_site = pk
    )
  }
  data.table::rbindlist(out)
}

# ---------- panel ----------

build_panel_long <- function(g3, mp, paths, death_registry, pain_long, tables) {
  depression_cutoff <- cohorts$cohorts$elsa$depression_cutoff %||% 4

  or_na <- function(a, b) {
    as.integer(ifelse(a == 1L | b == 1L, 1L,
      ifelse(a == 0L & b == 0L, 0L, NA_integer_)
    ))
  }
  threshold3_with_na <- function(a, b, c) {
    m <- cbind(a, b, c)
    pos <- rowSums(m == 1L, na.rm = TRUE)
    unk <- rowSums(is.na(m))
    as.integer(ifelse(pos >= 3L, 1L, ifelse(pos + unk < 3L, 0L, NA_integer_)))
  }
  threshold5_ge3_with_na <- function(a, b, c, d, e) {
    m <- cbind(a, b, c, d, e)
    pos <- rowSums(m == 1L, na.rm = TRUE)
    unk <- rowSums(is.na(m))
    as.integer(ifelse(pos >= 3L, 1L, ifelse(pos + unk < 3L, 0L, NA_integer_)))
  }
  first_event <- function(x) {
    out <- rep(NA_integer_, length(x))
    hit <- FALSE
    for (i in seq_along(x)) {
      if (hit) {
        out[i] <- 0L
      } else if (is.na(x[i])) {
        out[i] <- NA_integer_
      } else if (x[i] == 1L) {
        out[i] <- 1L
        hit <- TRUE
      } else {
        out[i] <- 0L
      }
    }
    out
  }

  iwstat_vars <- setNames(rep(NA_character_, 6L), as.character(4:9))
  iwyear_vars <- setNames(rep(NA_character_, 6L), as.character(4:9))
  for (w in 4:9) {
    iwstat_vars[as.character(w)] <- get_map_var(mp, "iwstat", wave = paste0("W", w), required = TRUE)
    iwyear_vars[as.character(w)] <- get_map_var(mp, "iw_year", wave = paste0("W", w), required = TRUE)
  }

  long <- vector("list", 5L)
  for (w in 4:8) {
    wave_tag <- paste0("W", w)

    v_hip <- get_map_var(mp, "hip", wave = wave_tag, required = TRUE)
    v_walk <- get_map_var(mp, "walk", wave = wave_tag, required = TRUE)
    v_bed <- get_map_var(mp, "bed", wave = wave_tag, required = TRUE)
    v_toilet <- get_map_var(mp, "toilet", wave = wave_tag, required = TRUE)
    v_bath <- get_map_var(mp, "bath", wave = wave_tag, required = TRUE)
    v_dress <- get_map_var(mp, "dress", wave = wave_tag, required = TRUE)
    v_eat <- get_map_var(mp, "eat", wave = wave_tag, required = TRUE)
    v_fall <- get_map_var(mp, "fall", wave = wave_tag, required = TRUE)
    v_mob <- get_map_var(mp, "mob", wave = wave_tag, required = TRUE)
    v_cesd <- get_map_var(mp, "depress_score", wave = wave_tag, required = TRUE)
    v_md <- get_map_var(mp, "mvpa_mod", wave = wave_tag, required = TRUE)
    v_vg <- get_map_var(mp, "mvpa_vig", wave = wave_tag, required = TRUE)

    iwstat <- as_num(g3[[iwstat_vars[as.character(w)]]])
    cesd <- as_num(g3[[v_cesd]])

    cvd_dm_new <- if (w == 4) {
      rep(0L, nrow(g3))
    } else {
      hinc <- recode_01(g3[[get_map_var(mp, "heart_incident", wave = wave_tag, required = TRUE)]], 1, 0)
      dinc <- recode_01(g3[[get_map_var(mp, "diab_incident", wave = wave_tag, required = TRUE)]], 1, 0)
      or_na(hinc, dinc)
    }

    long[[w - 3L]] <- data.table::data.table(
      id = as.character(g3$idauniq),
      k = as.integer(w - 4L),
      wave = as.integer(w),
      age = as_num(g3[[get_map_var(mp, "age", wave = "W4", required = TRUE)]]),
      iwstat = iwstat,
      iw_year = as_year(g3[[iwyear_vars[as.character(w)]]]),
      radyear = as_year(g3[[get_map_var(mp, "radyear", wave = "ALL", required = TRUE)]]),
      hip = recode_01(g3[[v_hip]], yes = 1, no = 0),
      walk = recode_01(g3[[v_walk]], yes = 1, no = 0),
      bed = recode_01(g3[[v_bed]], yes = 1, no = 0),
      toilet = recode_01(g3[[v_toilet]], yes = 1, no = 0),
      bath = recode_01(g3[[v_bath]], yes = 1, no = 0),
      dress = recode_01(g3[[v_dress]], yes = 1, no = 0),
      eat = recode_01(g3[[v_eat]], yes = 1, no = 0),
      fall = recode_01(g3[[v_fall]], yes = 1, no = 0),
      mob = recode_01(g3[[v_mob]], yes = 1, no = 0),
      depress_score = cesd,
      depress_bin = as.integer(ifelse(is.na(cesd), NA, ifelse(cesd >= depression_cutoff, 1L, 0L))),
      mvpa = mvpa_from_md_vg(g3[[v_md]], g3[[v_vg]]),
      cvd_dm_new = cvd_dm_new,
      interviewed = as.integer(iwstat == 1L),
      suspicious_death = as.integer(iwstat == 6L),
      lost_or_unknown = as.integer(is.na(iwstat) | iwstat %in% c(0, 4, 7, 9))
    )
  }

  panel <- data.table::rbindlist(long)
  panel <- merge(panel, pain_long[, .(id, wave, pain, pain_screen, pain_hip_site, pain_knee_site)], by = c("id", "wave"), all.x = TRUE)
  panel[, joint_pain := as.integer(pain)]

  panel <- merge(panel, death_registry[, .(id, event_wave, event_source, death_year, death_year_source)], by = "id", all.x = TRUE)
  panel[, death := as.integer(!is.na(event_wave) & wave == event_wave)]
  panel[, d_death := death]
  panel[, death_confirmed_iwstat := as.integer(iwstat %in% c(3, 5, 6))]

  core4_rel <- get_source_file(paths, "core4")
  nurse4_rel <- get_source_file(paths, "nurse4")
  core4 <- copy(tables[[core4_rel]])
  nurse4 <- copy(tables[[nurse4_rel]])

  v_gor <- get_map_var(mp, "region_base", wave = "W4", required = TRUE)
  core4[, region_base := as.character(get(v_gor))]
  core4[region_base %in% c("-9", "-8", "-4", "-3", "-2", "-1"), region_base := NA_character_]
  core4[!(region_base %in% c("A", "B", "D", "E", "F", "G", "H", "J", "K")), region_base := NA_character_]
  core4 <- core4[, .(id = as.character(idauniq), region_base)]

  grip_vars <- c(
    get_map_var(mp, "grip_d1", wave = "W4", required = TRUE),
    get_map_var(mp, "grip_d2", wave = "W4", required = TRUE),
    get_map_var(mp, "grip_d3", wave = "W4", required = TRUE),
    get_map_var(mp, "grip_n1", wave = "W4", required = TRUE),
    get_map_var(mp, "grip_n2", wave = "W4", required = TRUE),
    get_map_var(mp, "grip_n3", wave = "W4", required = TRUE)
  )
  gm <- as.matrix(nurse4[, ..grip_vars]); storage.mode(gm) <- "numeric"
  grip_base <- apply(gm, 1L, function(v) {
    v <- v[is.finite(v) & v > 0]
    if (!length(v)) return(NA_real_)
    max(v)
  })

  v_bmival <- get_map_var(mp, "bmi_valid", wave = "W4", required = TRUE)
  v_bmi <- get_map_var(mp, "bmi_raw", wave = "W4", required = TRUE)
  v_bmiok <- get_map_var(mp, "bmi_ok", wave = "W4", required = TRUE)
  bmi_primary <- as_num(nurse4[[v_bmival]])
  bmi_fallback <- as_num(nurse4[[v_bmi]])
  bmi_ok <- as_num(nurse4[[v_bmiok]])
  bmi_base <- ifelse(bmi_ok == 1, bmi_primary, bmi_fallback)
  bmi_base[!is.finite(bmi_base) | bmi_base <= 0] <- NA_real_
  bmi_base_grp <- as.integer(ifelse(is.na(bmi_base), NA,
    ifelse(bmi_base < 18.5, 1, ifelse(bmi_base < 25, 2, ifelse(bmi_base < 30, 3, 4)))
  ))

  nurse_base <- data.table::data.table(
    id = as.character(nurse4$idauniq),
    grip_base = grip_base,
    bmi_base = bmi_base,
    bmi_base_grp = bmi_base_grp,
    nurse_w4_observed = as.integer(!is.na(grip_base) | !is.na(bmi_base))
  )
  gmu <- mean(nurse_base$grip_base, na.rm = TRUE)
  gsd <- stats::sd(nurse_base$grip_base, na.rm = TRUE)
  nurse_base[, grip_base_z := if (is.finite(gsd) && gsd > 0) (grip_base - gmu) / gsd else NA_real_]

  v_sex <- get_map_var(mp, "sex", wave = "BASE", required = TRUE)
  v_edu <- get_map_var(mp, "edu_lvl", wave = "BASE", required = TRUE)
  v_mar <- get_map_var(mp, "marital_grp", wave = "W4", required = TRUE)
  v_wealth <- get_map_var(mp, "wealth_base", wave = "W4", required = TRUE)
  v_h_ever <- get_map_var(mp, "heart_ever", wave = "W4", required = TRUE)
  v_d_ever <- get_map_var(mp, "diab_ever", wave = "W4", required = TRUE)
  v_s_ever <- get_map_var(mp, "stroke_ever", wave = "W4", required = TRUE)

  h0 <- recode_01(g3[[v_h_ever]], 1, 0)
  d0 <- recode_01(g3[[v_d_ever]], 1, 0)
  s0 <- recode_01(g3[[v_s_ever]], 1, 0)
  known0 <- (!is.na(h0) | !is.na(d0) | !is.na(s0))
  comorb_cnt <- rowSums(cbind(h0 == 1L, d0 == 1L, s0 == 1L), na.rm = TRUE)
  comorb_cnt[!known0] <- NA_real_

  base <- data.table::data.table(
    id = as.character(g3$idauniq),
    sex = as_num(g3[[v_sex]]),
    edu_lvl = as_num(g3[[v_edu]]),
    marital_grp = as_num(g3[[v_mar]]),
    wealth_base = as_num(g3[[v_wealth]]),
    age_base = as_num(g3[[get_map_var(mp, "age", wave = "W4", required = TRUE)]]),
    comorb_base = as.integer(comorb_cnt)
  )
  base[, wealth_q := wealth_quintile(wealth_base)]

  panel <- merge(panel, base, by = "id", all.x = TRUE)
  panel <- merge(panel, core4, by = "id", all.x = TRUE)
  panel <- merge(panel, nurse_base, by = "id", all.x = TRUE)

  panel[, lower3_adl := threshold3_with_na(bed, toilet, bath)]
  panel[, severe5_ge3 := threshold5_ge3_with_na(dress, eat, bed, toilet, bath)]

  panel[, comp_candidate := as.integer(ifelse(hip == 1L | lower3_adl == 1L, 1L,
    ifelse(hip == 0L & lower3_adl == 0L, 0L, NA_integer_)
  ))]
  panel[, comp5_candidate := as.integer(ifelse(hip == 1L | severe5_ge3 == 1L, 1L,
    ifelse(hip == 0L & severe5_ge3 == 0L, 0L, NA_integer_)
  ))]

  data.table::setorder(panel, id, k)
  panel[, y_comp := first_event(comp_candidate), by = id]
  panel[, y_comp_sens5 := first_event(comp5_candidate), by = id]

  base_ids <- panel[k == 0L & interviewed == 1L, unique(id)]
  panel <- panel[id %in% base_ids]
  panel <- panel[, {
    hit <- which(death == 1L)
    if (length(hit)) .SD[seq_len(hit[1L])] else .SD
  }, by = id]

  int_cols <- c("k", "interviewed", "death", "d_death", "hip", "walk", "bed", "toilet", "bath", "dress", "eat", "pain", "fall", "mob", "depress_bin", "mvpa", "cvd_dm_new", "joint_pain", "y_comp", "y_comp_sens5")
  for (v in int_cols) panel[, (v) := as.integer(get(v))]
  panel[, id := as.character(id)]

  attr(panel, "iwstat_vars") <- iwstat_vars
  attr(panel, "iwyear_vars") <- iwyear_vars
  attr(panel, "base_ids") <- base_ids
  panel
}

summarize_wave_coverage <- function(panel) {
  bin <- c("hip", "walk", "bed", "toilet", "bath", "dress", "eat", "pain", "fall", "mob", "depress_bin", "mvpa")
  cov <- panel[, c(
    list(
      n_rows = .N,
      interviewed_n = sum(interviewed == 1L, na.rm = TRUE),
      death_n = sum(death == 1L, na.rm = TRUE),
      lost_or_unknown_n = sum(lost_or_unknown == 1L & death == 0L, na.rm = TRUE)
    ),
    lapply(.SD, function(v) sum(!is.na(v)))
  ), by = .(k, wave), .SDcols = c(bin, "region_base", "wealth_q", "edu_lvl", "grip_base", "bmi_base")]

  # Baseline covariates are carried across the panel; do not divide them by
  # the shrinking interviewed denominator (which exceeds 100% after W4).
  for (v in bin) {
    cov[, (paste0(v, "_pct")) := ifelse(interviewed_n > 0, round(100 * get(v) / interviewed_n, 2), NA_real_)]
  }
  for (v in c("region_base", "wealth_q", "edu_lvl", "grip_base", "bmi_base")) {
    cov[, (paste0(v, "_pct")) := ifelse(n_rows > 0, round(100 * get(v) / n_rows, 2), NA_real_)]
  }
  cov
}

hip_consistency_audit <- function(g3, core7, core8, base_ids, hip_vars) {
  g <- g3[as.character(idauniq) %in% base_ids]
  z7 <- merge(
    g[, .(id = as.character(idauniq), g3 = recode_01(get(hip_vars[["7"]]), 1, 0), hipe = recode_01(get(hip_vars[["7_ever"]]), 1, 0))],
    core7[, .(id = as.character(idauniq), hefrac = recode_12_to01(get(hip_vars[["7_core"]])))],
    by = "id", all = FALSE
  )
  z8 <- merge(
    g[, .(id = as.character(idauniq), g3 = recode_01(get(hip_vars[["8"]]), 1, 0), hipe = recode_01(get(hip_vars[["8_ever"]]), 1, 0))],
    core8[, .(id = as.character(idauniq), hefrac = recode_12_to01(get(hip_vars[["8_core"]])))],
    by = "id", all = FALSE
  )

  rbindlist(list(
    data.table::data.table(
      check = "W7 HeFrac vs G3 r7hip",
      n_pairs = z7[!is.na(g3) & !is.na(hefrac), .N],
      mismatched = z7[!is.na(g3) & !is.na(hefrac), sum(g3 != hefrac)]
    ),
    data.table::data.table(
      check = "W8 hefrac vs G3 r8hip",
      n_pairs = z8[!is.na(g3) & !is.na(hefrac), .N],
      mismatched = z8[!is.na(g3) & !is.na(hefrac), sum(g3 != hefrac)]
    ),
    data.table::data.table(
      check = "W7 interval hip vs ever hipe",
      n_pairs = z7[!is.na(g3) & !is.na(hipe), .N],
      interval_yes_ever_no = z7[!is.na(g3) & !is.na(hipe), sum(g3 == 1L & hipe == 0L)],
      interval_no_ever_yes = z7[!is.na(g3) & !is.na(hipe), sum(g3 == 0L & hipe == 1L)],
      agree = z7[!is.na(g3) & !is.na(hipe), sum(g3 == hipe)]
    ),
    data.table::data.table(
      check = "W8 interval hip vs ever hipe",
      n_pairs = z8[!is.na(g3) & !is.na(hipe), .N],
      interval_yes_ever_no = z8[!is.na(g3) & !is.na(hipe), sum(g3 == 1L & hipe == 0L)],
      interval_no_ever_yes = z8[!is.na(g3) & !is.na(hipe), sum(g3 == 0L & hipe == 1L)],
      agree = z8[!is.na(g3) & !is.na(hipe), sum(g3 == hipe)]
    )
  ), fill = TRUE)
}

wave_year_summary <- function(g3, base_ids, iwstat_vars, iwyear_vars) {
  x <- g3[as.character(idauniq) %in% base_ids]
  rbindlist(lapply(4:9, function(w) {
    iw <- as_num(x[[iwstat_vars[[as.character(w)]]]])
    yr <- as_year(x[[iwyear_vars[[as.character(w)]]]])
    y <- yr[iw == 1]
    data.table::data.table(
      wave = w,
      interviewed_n = sum(iw == 1, na.rm = TRUE),
      iw_year_min = ifelse(length(y), min(y, na.rm = TRUE), NA_real_),
      iw_year_median = ifelse(length(y), stats::median(y, na.rm = TRUE), NA_real_),
      iw_year_max = ifelse(length(y), max(y, na.rm = TRUE), NA_real_)
    )
  }))
}

write_elsa_notes <- function(paths, panel, death_registry, death_audit, hip_check) {
  note_path <- file.path("outputs", "audit_logs", "stage1_elsa_notes.md")

  gor_valid <- panel[k == 0L, .(
    n = .N,
    nonmissing = sum(!is.na(region_base)),
    valid = sum(region_base %in% c("A", "B", "D", "E", "F", "G", "H", "J", "K"), na.rm = TRUE)
  )]

  nurse_cov <- panel[k == 0L, .(
    baseline_n = .N,
    grip_nonmissing = sum(!is.na(grip_base)),
    bmi_nonmissing = sum(!is.na(bmi_base)),
    nurse_observed = sum(nurse_w4_observed == 1L, na.rm = TRUE)
  )]

  gap <- death_audit[group == "all" & start_wave >= 6]
  contradictory <- death_registry[contradiction_objective_vs_year == 1L, .N]
  year_invalid <- death_registry[death_year_valid == 0L & is.finite(death_year), .N]

  txt <- c(
    "# Stage1 ELSA 说明（audit-only）",
    "",
    "## 数据源与文档",
    paste0("- G3: `", paths$g3, "`"),
    paste0("- W4-W8 Core: `", paths$core4, "` 到 `", paths$core8, "`"),
    paste0("- W4 Nurse: `", paths$nurse4, "`"),
    paste0("- Harmonized EOL A2: `", paths$eol_h, "`；原始 EOL: `", paths$eol_w4, "`, `", paths$eol_w6, "`"),
    paste0("- 证据文档: `", paths$g3_doc, "`（Cross Wave Differences p.42；跌倒回忆窗 p.358）"),
    "",
    "## 核心规则落实",
    "- 髋骨折：基线用 ever(`r4hipe`)，随访用间隔 `r5hip`~`r8hip`；W7/W8 与原始 `HeFrac/hefrac` 一致性核验。",
    "- 疼痛：使用各波 Core 的 `hepawhi` + `hepawkn`（髋/膝部位），并结合 `hepain` 明确无痛跳转（hepain=No -> pain=0）。",
    "- 跌倒：W4 用 `r4fall1y`（1年），W5+ 用 `r*fall`（2年）。",
    "- 死亡：先用 `iwstat=5` 与 `raxt` 客观波次，再用 `radyear/raxyear` 仅补不重叠缺口；死亡年不得早于最后访谈年。",
    "- `iwstat=6`（前波已死）与 `iwstat=3`（W1前已死）不计入当波新发，仅列为可疑/历史状态。",
    "",
    "## GOR 与护士核验",
    paste0("- W4 基线样本 n=", gor_valid$n, "；GOR 非缺失=", gor_valid$nonmissing, "；有效代码(A/B/D/E/F/G/H/J/K)=", gor_valid$valid, "；有效率=", round(100 * gor_valid$valid / gor_valid$n, 2), "%。"),
    paste0("- W4 Nurse: grip 非缺失=", nurse_cov$grip_nonmissing, "，BMI 非缺失=", nurse_cov$bmi_nonmissing, "，任一护士测量可用=", nurse_cov$nurse_observed, "。"),
    "",
    "## 髋骨折一致性（无个体输出）",
    paste0("- W7 HeFrac vs r7hip：配对=", hip_check[check == "W7 HeFrac vs G3 r7hip", n_pairs], "，不一致=", hip_check[check == "W7 HeFrac vs G3 r7hip", mismatched], "。"),
    paste0("- W8 hefrac vs r8hip：配对=", hip_check[check == "W8 hefrac vs G3 r8hip", n_pairs], "，不一致=", hip_check[check == "W8 hefrac vs G3 r8hip", mismatched], "。"),
    "",
    "## 死亡融合核验",
    paste0("- objective 与 year 分配冲突条数: ", contradictory),
    paste0("- 死亡年早于最后访谈年（剔除作补洞）条数: ", year_invalid),
    "- 说明：G3 中 age/death 变量存在有效非缺失，不等同完整死亡追踪；W6后需结合状态断层与补洞审计解释。",
    "",
    "## W6 后漏报断层（all 组）",
    paste(utils::capture.output(print(gap)), collapse = "\n")
  )

  writeLines(txt, note_path, useBytes = TRUE)
  note_path
}

export_stage1_elsa_audits <- function(panel, tables, paths, mp, death_registry) {
  base_ids <- attr(panel, "base_ids")
  iwstat_vars <- attr(panel, "iwstat_vars")
  iwyear_vars <- attr(panel, "iwyear_vars")

  g3 <- tables[[get_source_file(paths, "g3")]]
  core7 <- tables[[get_source_file(paths, "core7")]]
  core8 <- tables[[get_source_file(paths, "core8")]]

  hip_vars <- list(
    `7` = get_map_var(mp, "hip", wave = "W7", required = TRUE),
    `8` = get_map_var(mp, "hip", wave = "W8", required = TRUE),
    `7_ever` = get_map_var(mp, "hip_ever", wave = "W7", required = TRUE),
    `8_ever` = get_map_var(mp, "hip_ever", wave = "W8", required = TRUE),
    `7_core` = get_map_var(mp, "hip_validate", wave = "W7", required = TRUE),
    `8_core` = get_map_var(mp, "hip_validate", wave = "W8", required = TRUE)
  )

  coverage <- summarize_wave_coverage(panel)
  hip_check <- hip_consistency_audit(g3, core7, core8, base_ids, hip_vars)
  death_audit <- build_death_audit(g3, death_registry, base_ids, iwstat_vars, iwyear_vars)
  years <- wave_year_summary(g3, base_ids, iwstat_vars, iwyear_vars)
  post_w6_gap <- death_audit[group == "all" & start_wave >= 6]
  # Aggregate event signatures only; never export a person-level registry row.
  death_reg_summary <- death_registry[id %in% base_ids, .(
    n = .N,
    death_year_min = if (all(is.na(death_year))) NA_real_ else min(death_year, na.rm = TRUE),
    death_year_max = if (all(is.na(death_year))) NA_real_ else max(death_year, na.rm = TRUE),
    mean_last_iw_year = mean(last_iw_year, na.rm = TRUE)
  ), by = .(event_wave, event_source, death_year_source, death_year_valid,
            contradiction_objective_vs_year, last_iw_wave, iw5_wave, iw6_prev_wave)]

  write_table_audited(coverage, file.path("outputs", "audit_logs", "stage1_elsa_wave_coverage.csv"))
  write_table_audited(hip_check, file.path("outputs", "audit_logs", "stage1_elsa_hip_consistency.csv"))
  write_table_audited(death_audit, file.path("outputs", "audit_logs", "stage1_elsa_death_audit.csv"))
  write_table_audited(years, file.path("outputs", "audit_logs", "stage1_elsa_wave_years.csv"))
  write_table_audited(post_w6_gap, file.path("outputs", "audit_logs", "stage1_elsa_post_w6_gap.csv"))
  write_table_audited(death_reg_summary, file.path("outputs", "audit_logs", "stage1_elsa_death_registry.csv"))

  write_elsa_notes(paths, panel, death_registry[id %in% base_ids], death_audit, hip_check)

  invisible(list(
    coverage = coverage,
    hip_check = hip_check,
    death_audit = death_audit,
    years = years,
    death_registry = death_reg_summary
  ))
}

# ---------- main entry ----------

build_elsa_stage1 <- function(map_path = file.path("config", "variable_map", "elsa_map.csv")) {
  paths <- elsa_stage1_paths()
  mp <- read_elsa_map(map_path)
  tables <- load_elsa_sources_by_map(paths, mp)

  g3 <- tables[[get_source_file(paths, "g3")]]
  eol_h <- tables[[get_source_file(paths, "eol_h")]]

  # iwstatus / year var names from mapping
  iwstat_vars <- setNames(sapply(4:9, function(w) get_map_var(mp, "iwstat", wave = paste0("W", w), required = TRUE)), as.character(4:9))
  iwyear_vars <- setNames(sapply(4:9, function(w) get_map_var(mp, "iw_year", wave = paste0("W", w), required = TRUE)), as.character(4:9))

  death_registry <- build_death_registry(g3, eol_h, iwstat_vars, iwyear_vars)
  pain_long <- build_core_pain_long(tables, paths, mp)

  panel <- build_panel_long(g3, mp, paths, death_registry, pain_long, tables)

  required <- c("id", "k", "age", "interviewed", "death", "hip", "walk", "bed", "toilet", "bath", "dress", "eat", "pain", "fall", "mob", "depress_bin", "mvpa")
  miss <- setdiff(required, names(panel))
  if (length(miss)) stop("ELSA stage1 面板缺少列: ", paste(miss, collapse = ", "), call. = FALSE)

  data.table::setorder(panel, id, k)
  panel <- panel[, c(required, setdiff(names(panel), required)), with = FALSE]

  export_stage1_elsa_audits(panel, tables, paths, mp, death_registry)
  panel
}
