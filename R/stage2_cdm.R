# Stage 2 CDM construction from the audited Stage 1/1.5 panels.
# Read-only inputs; aggregate-only audit outputs; no person-level CSV exports.
suppressPackageStartupMessages({ library(data.table); library(haven); library(mice) })

s2_num <- function(x) suppressWarnings(as.numeric(x))

s2_fill_median_sex <- function(v, sex) {
  v <- s2_num(v); sx <- as.character(sex); out <- v
  for (s in unique(sx[!is.na(sx)])) {
    idx <- is.na(out) & sx == s
    m <- stats::median(v[sx == s], na.rm = TRUE)
    if (!is.finite(m)) m <- stats::median(v, na.rm = TRUE)
    out[idx] <- m
  }
  if (anyNA(out)) {
    m <- stats::median(v, na.rm = TRUE); if (!is.finite(m)) m <- 0
    out[is.na(out)] <- m
  }
  out
}

s2_fill_median <- function(v) {
  v <- s2_num(v); out <- v; m <- stats::median(v, na.rm = TRUE)
  if (!is.finite(m)) m <- 0
  out[is.na(out)] <- m
  out
}

s2_quartile <- function(v) {
  v <- s2_num(v); out <- rep(NA_integer_, length(v)); ok <- which(is.finite(v))
  if (length(ok) >= 4L) {
    r <- data.table::frank(v[ok], ties.method = "average")
    out[ok] <- as.integer(pmin(4L, pmax(1L, ceiling(4 * r / length(ok)))))
  }
  out
}

s2_factor_unknown <- function(x, levels = NULL) {
  z <- ifelse(is.na(x), "Unknown", as.character(x))
  if (is.null(levels)) levels <- c(sort(unique(z[z != "Unknown"])), if (any(z == "Unknown")) "Unknown" else character())
  factor(z, levels = levels)
}

s2_locf_prevalence <- function(x, var, seed, fallback = 0.5, use_locf = TRUE) {
  stopifnot(var %in% names(x))
  if (use_locf) x[, (var) := data.table::nafill(as.integer(get(var)), type = "locf"), by = id]
  if (!anyNA(x[[var]])) return(x)
  x[, sex_c := as.character(sex)]
  obs <- x[interviewed == 1L & death == 0L & !is.na(get(var)),
           .(p = mean(get(var)), n = .N), by = .(k, sex_c)]
  x <- merge(x, obs, by = c("k", "sex_c"), all.x = TRUE, sort = FALSE)
  overall <- x[interviewed == 1L & death == 0L & !is.na(get(var)), mean(get(var))]
  if (!is.finite(overall)) overall <- fallback
  idx <- which(is.na(x[[var]]))
  if (length(idx)) {
    set.seed(as.integer(seed))
    p <- ifelse(is.na(x$p[idx]), overall, x$p[idx])
    set(x, i = idx, j = var, value = as.integer(stats::rbinom(length(idx), 1L, p)))
  }
  x[, c("p", "n", "sex_c") := NULL]
  setorder(x, id, k)
  x
}

finalize_stage2_cdm <- function(x, baseline, active_nodes, max_k, seed, label,
                                 extra_cols = character(), fill_mvpa = TRUE) {
  baseline <- copy(baseline)
  stopifnot(!"imp_id" %in% names(baseline), all(baseline$id %in% unique(x$id)))
  drop <- intersect(names(x), setdiff(names(baseline), "id"))
  if (length(drop)) x[, (drop) := NULL]
  x <- merge(x, baseline, by = "id", all.x = TRUE, sort = FALSE)
  stopifnot(!anyNA(x$age_base), !anyNA(x$sex), !anyNA(x$wealth_q))
  setorder(x, id, k)
  x[, `:=`(interviewed = as.integer(interviewed), death = as.integer(death),
           hip = as.integer(hip), lower3 = as.integer(lower3))]
  x[is.na(interviewed), interviewed := 0L]
  x[is.na(death), death := 0L]

  for (v in c("fall_prev", "mob_lim", "depress_bin")) {
    x <- s2_locf_prevalence(x, v, seed = seed + match(v, c("fall_prev", "mob_lim", "depress_bin")), use_locf = TRUE)
  }
  if (isTRUE(fill_mvpa) && "mvpa" %in% active_nodes) {
    x <- s2_locf_prevalence(x, "mvpa", seed = seed + 11L, use_locf = TRUE)
  }
  if ("joint_pain" %in% names(x)) x <- s2_locf_prevalence(x, "joint_pain", seed = seed + 12L, use_locf = TRUE)
  # Severe lower-limb ADL is a state, not carried forward when missing.
  x <- s2_locf_prevalence(x, "lower3", seed = seed + 13L, use_locf = FALSE)
  x[, hip := data.table::nafill(as.integer(hip), type = "locf"), by = id]
  x[is.na(hip), hip := 0L]

  if ("cvd_dm_new" %in% names(x)) {
    x[, cvd_dm_new := data.table::nafill(as.integer(cvd_dm_new), type = "locf"), by = id]
    x[is.na(cvd_dm_new), cvd_dm_new := 0L]
    x[, cvd_dm_new := as.integer(cummax(cvd_dm_new)), by = id]
  } else x[, cvd_dm_new := 0L]

  x[, prev_hip := shift(hip, fill = 0L), by = id]
  x[, y_hipfx := as.integer(hip == 1L & prev_hip == 0L)]
  x[k == 0L, y_hipfx := 0L]
  x[, y_comp := as.integer(y_hipfx == 1L | lower3 == 1L)]
  x[k == 0L, y_comp := 0L]
  x[, d_death := as.integer(death == 1L)]
  x[death == 1L, `:=`(y_hipfx = 0L, y_comp = 0L)]

  x[, term := death == 1L | (interviewed == 1L & y_comp == 1L)]
  sentinel <- as.integer(max_k + 1L)
  x[, term_k := {w <- k[term]; if (length(w)) min(w) else sentinel}, by = id]
  x[, miss_k := {w <- k[interviewed != 1L & death == 0L]; if (length(w)) min(w) else sentinel}, by = id]
  x[, keep := ifelse(term_k < miss_k, k <= term_k, k < miss_k)]
  x <- x[keep == TRUE]
  x[, c("term", "term_k", "miss_k", "keep", "prev_hip") := NULL]
  chk <- x[, .(ok = min(k) == 0L && all(diff(k) == 1L)), by = id]
  if (!all(chk$ok)) stop(label, ": non-contiguous k after trimming")
  if (!setequal(unique(x$k), 0:max_k)) stop(label, ": missing k levels after trimming: ",
      paste(sort(unique(x$k)), collapse = ","), " rows=", nrow(x), " ids=", uniqueN(x$id))

  x[, `:=`(sample_wt = 1, imp_id = 1L)]
  req <- c("id", "k", "age_base", "sex", "urban_rural", "edu_lvl", "marital_grp",
           "wealth_q", "grip_base_z", "bmi_base_grp", "comorb_base", "cvd_dm_new",
           "joint_pain", "fall_prev", "mob_lim", "depress_bin", "mvpa", "y_comp",
           "y_hipfx", "d_death", "sample_wt", "imp_id")
  keep_cols <- unique(c(req, intersect(extra_cols, names(x))))
  x <- x[, ..keep_cols]
  setorder(x, id, k)
  x[]
}

# ---- CHARLS baseline wealth multiple imputation (household level) ----
stage2_charls_wealth_mi <- function(x, ids, m = 5L, seed = 20261217L) {
  root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$charls,
                    cohorts$cohorts$charls$source$raw_subdir)
  ep <- file.path(root, cohorts$cohorts$charls$inventory_paths$harmonized_reference)
  cols <- c("ID", "ID_w1", "hh1atotb", "hh1cperc", "hh1cfood", "hh1cnf1m", "hh1cnf1y", "hh1itot",
            "h1hhres", "h1coresd", "h1lvnear", "h1child", "h1anyfam", "h1kcnt")
  hdr <- haven::read_dta(ep, n_max = 0L, .name_repair = "minimal")
  stopifnot(all(cols %in% names(hdr)))
  H <- as.data.table(haven::read_dta(ep, col_select = tidyselect::all_of(cols)))
  H[, `:=`(id = as.character(ID), id_w1 = as.character(ID_w1))]
  # CHARLS Harmonized ID = 9-digit householdID + 3-digit person suffix (verified
  # against household_roster householdID prefixes; the roster file has one anchor
  # row per household, so a direct ID->roster join misses many household members).
  stopifnot(all(nchar(H$id) == 12L))
  H[, householdID := substr(id, 1L, 9L)]
  H <- H[match(ids, id)]
  stopifnot(nrow(H) == length(ids), !anyNA(H$householdID),
            identical(as.character(H$id), as.character(ids)),
            data.table::uniqueN(H$householdID) == 2846L)
  b <- x[k == 0L][match(ids, id)]
  stopifnot(identical(as.character(b$id), as.character(ids)))
  hh_base <- data.table(id = as.character(H$id), householdID = H$householdID,
    hh1atotb = s2_num(H$hh1atotb), hh1cperc = s2_num(H$hh1cperc),
    hh1cfood = s2_num(H$hh1cfood), hh1cnf1m = s2_num(H$hh1cnf1m),
    hh1cnf1y = s2_num(H$hh1cnf1y), hh1itot = s2_num(H$hh1itot),
    h1hhres = s2_num(H$h1hhres), h1coresd = s2_num(H$h1coresd),
    h1lvnear = s2_num(H$h1lvnear), h1child = s2_num(H$h1child),
    h1anyfam = s2_num(H$h1anyfam), h1kcnt = s2_num(H$h1kcnt),
    age_base = s2_num(b$age), sex = s2_num(b$sex), urban_rural = s2_num(b$urban_rural),
    edu_lvl = s2_num(b$edu_lvl), marital_grp = s2_num(b$marital_grp),
    grip_base_z = s2_num(b$grip_base_z), bmi_base_grp = s2_num(b$bmi_base_grp),
    comorb_base = s2_num(b$comorb_base), depress_bin = s2_num(b$depress_bin),
    fall = s2_num(b$fall), mob = s2_num(b$mob))
  hh <- hh_base[, .(
    hh1atotb = first(hh1atotb), hh1cperc = first(hh1cperc), hh1cfood = first(hh1cfood),
    hh1cnf1m = first(hh1cnf1m), hh1cnf1y = first(hh1cnf1y), hh1itot = first(hh1itot),
    h1hhres = first(h1hhres), h1coresd = first(h1coresd), h1lvnear = first(h1lvnear),
    h1child = first(h1child), h1anyfam = first(h1anyfam), h1kcnt = first(h1kcnt),
    age_mean = mean(age_base, na.rm = TRUE), female_share = mean(sex == 2, na.rm = TRUE),
    urban_share = mean(urban_rural, na.rm = TRUE), edu_mean = mean(edu_lvl, na.rm = TRUE),
    married_share = mean(marital_grp == 1, na.rm = TRUE),
    grip_mean = mean(grip_base_z, na.rm = TRUE), bmi_mean = mean(bmi_base_grp, na.rm = TRUE),
    comorb_mean = mean(comorb_base, na.rm = TRUE), dep_mean = mean(depress_bin, na.rm = TRUE),
    fall_mean = mean(fall, na.rm = TRUE), mob_mean = mean(mob, na.rm = TRUE)
  ), by = householdID]
  preds <- c("hh1cperc", "hh1cfood", "hh1cnf1m", "hh1cnf1y", "hh1itot",
             "h1hhres", "h1coresd", "h1lvnear", "h1child", "h1anyfam", "h1kcnt",
             "age_mean", "female_share", "urban_share", "edu_mean", "married_share",
             "grip_mean", "bmi_mean", "comorb_mean", "dep_mean", "fall_mean", "mob_mean")
  preds <- preds[vapply(preds, function(v) v %in% names(hh) && sum(!is.na(hh[[v]])) > 0L &&
                          data.table::uniqueN(hh[[v]], na.rm = TRUE) > 1L, logical(1))]
  hh <- hh[, c("householdID", "hh1atotb", preds), with = FALSE]
  hh_df <- as.data.frame(hh[, setdiff(names(hh), "householdID"), with = FALSE])
  stopifnot(sum(is.na(hh_df$hh1atotb)) > 0L)
  imp <- mice::mice(hh_df, m = as.integer(m), maxit = 5L, method = "pmm",
                    seed = as.integer(seed), printFlag = FALSE)
  hh_ids <- hh$householdID
  out <- list()
  for (ii in seq_len(as.integer(m))) {
    comp <- as.data.table(mice::complete(imp, ii))
    w <- comp$hh1atotb
    ids_hh <- data.table(id = as.character(H$id), householdID = H$householdID)
    ids_hh[, w := w[match(householdID, hh_ids)]]
    st <- ids_hh[match(ids, id)]
    q <- s2_quartile(st$w)
    out[[ii]] <- data.table(id = ids, wealth_imp = st$w, wealth_q = q)
  }
  list(imps = out, hh_mice = imp, households = nrow(hh),
       missing_households = sum(is.na(hh$hh1atotb)),
       wealth_missing = sum(is.na(hh_base[match(ids, id), hh1atotb])))
}

# ---- cohort-specific baseline tables ----
stage2_baseline_charls <- function(x, wealth_dt) {
  b <- x[k == 0L][match(wealth_dt$id, id)]
  stopifnot(identical(as.character(b$id), as.character(wealth_dt$id)))
  sex <- factor(as.character(b$sex), levels = c("1", "2"))
  data.table(id = as.character(b$id), age_base = s2_num(b$age), sex = sex,
             urban_rural = s2_factor_unknown(b$urban_rural),
             edu_lvl = s2_factor_unknown(b$edu_lvl),
             marital_grp = s2_factor_unknown(b$marital_grp),
             wealth_q = factor(as.character(wealth_dt$wealth_q), levels = as.character(1:4)),
             grip_base_z = s2_fill_median_sex(b$grip_base_z, sex),
             bmi_base_grp = s2_factor_unknown(b$bmi_base_grp),
             comorb_base = s2_fill_median_sex(b$comorb_base, sex),
             wealth_raw = wealth_dt$wealth_imp)
}

stage2_baseline_elsa <- function(x) {
  b <- x[k == 0L]
  sex <- factor(as.character(b$sex), levels = c("1", "2"))
  wealth_raw <- s2_fill_median_sex(b$wealth_base_raw, sex)
  q <- s2_quartile(wealth_raw)
  data.table(id = as.character(b$id), age_base = s2_num(b$age), sex = sex,
             urban_rural = s2_factor_unknown(b$region_base),
             edu_lvl = s2_factor_unknown(b$edu_lvl),
             marital_grp = s2_factor_unknown(b$marital_grp),
             wealth_q = factor(as.character(q), levels = as.character(1:4)),
             grip_base_z = s2_fill_median_sex(b$grip_base_z, sex),
             bmi_base_grp = s2_factor_unknown(b$bmi_base_grp),
             comorb_base = s2_fill_median_sex(b$comorb_base, sex),
             wealth_raw = wealth_raw)
}

stage2_share_bmi <- function(ids) {
  root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$share,
                    cohorts$cohorts$share$source$raw_subdir)
  rel <- gsub("{wave}", 4, sub("{module}", "gv_imputations",
        cohorts$cohorts$share$inventory_paths$regular_template, fixed = TRUE), fixed = TRUE)
  d <- as.data.table(haven::read_dta(file.path(root, rel),
        col_select = tidyselect::all_of(c("mergeid", "bmi", "implicat"))))
  d[, `:=`(id = as.character(mergeid), imp = s2_num(implicat), bmi = s2_num(bmi))]
  d <- d[imp == 1L]
  out <- data.table(id = ids); out[, bmi := d$bmi[match(id, d$id)]]
  stopifnot(!anyNA(out$bmi))
  out
}

stage2_baseline_share <- function(x) {
  b <- x[k == 0L]
  sex <- factor(as.character(b$sex), levels = c("1", "2"))
  bmi_dt <- stage2_share_bmi(as.character(b$id))
  bmi_grp <- cut(bmi_dt$bmi[match(b$id, bmi_dt$id)],
                 breaks = c(-Inf, 18.5, 25, 30, Inf), right = FALSE, labels = FALSE)
  wealth_raw <- s2_num(b$wealth_hnetw)
  q <- s2_quartile(wealth_raw)
  gs <- s2_num(b$gs_max); gs[gs <= 0] <- NA_real_
  grip <- s2_fill_median_sex(gs, sex)
  grip_z <- if (is.finite(sd(gs, na.rm = TRUE)) && sd(gs, na.rm = TRUE) > 0)
    (grip - mean(gs, na.rm = TRUE)) / sd(gs, na.rm = TRUE) else rep(0, length(grip))
  comorb <- s2_fill_median_sex(b$chronic_cvd_dm, sex)
  data.table(id = as.character(b$id), age_base = s2_num(b$age), sex = sex,
             urban_rural = s2_factor_unknown(b$area_iv009),
             edu_lvl = s2_factor_unknown(b$edu_isced97),
             marital_grp = s2_factor_unknown(b$marital_status),
             wealth_q = factor(as.character(q), levels = as.character(1:4)),
             grip_base_z = grip_z,
             bmi_base_grp = factor(as.character(bmi_grp), levels = as.character(1:4)),
             comorb_base = comorb, wealth_raw = wealth_raw)
}

stage2_hrs_extras <- function() {
  root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$hrs,
                    cohorts$cohorts$hrs$source$raw_subdir)
  rpath <- file.path(root, cohorts$cohorts$hrs$files$longitudinal)
  hpath <- file.path(root, cohorts$cohorts$hrs$files$harmonized)
  rcols <- c("hhidpn", "ragender", "r10mstat", "r10agey_b", "h10atotw",
             "r10diabe", "r10hibpe", "r10stroke")
  hcols <- c("hhidpn", "r10gripsum", "r9gripsum", "r10mbmi", "r9mbmi",
             "raeducl", "h10rural", "r10conhrtfe")
  rhdr <- names(haven::read_dta(rpath, n_max = 0L))
  hhdr <- names(haven::read_dta(hpath, n_max = 0L))
  stopifnot(all(rcols %in% rhdr), all(hcols %in% hhdr))
  rd <- as.data.table(haven::read_dta(rpath, col_select = tidyselect::all_of(rcols)))
  hd <- as.data.table(haven::read_dta(hpath, col_select = tidyselect::all_of(hcols)))
  rd[, id := id_hhidpn15(hhidpn)]; hd[, id := id_hhidpn15(hhidpn)]
  hh_extra <- setdiff(intersect(unlist(lapply(10:14, function(w) paste0("r", w, c("conhrtfe", "diabe")))), hhdr), names(hd))
  rr_extra <- setdiff(intersect(unlist(lapply(10:14, function(w) paste0("r", w, c("conhrtfe", "diabe")))), rhdr), names(rd))
  if (length(hh_extra)) {
    hd2 <- as.data.table(haven::read_dta(hpath, col_select = tidyselect::all_of(c("hhidpn", hh_extra))))
    hd2[, id := id_hhidpn15(hhidpn)]; hd <- merge(hd, hd2[, c("id", hh_extra), with = FALSE], by = "id", all.x = TRUE)
  }
  if (length(rr_extra)) {
    rd2 <- as.data.table(haven::read_dta(rpath, col_select = tidyselect::all_of(c("hhidpn", rr_extra))))
    rd2[, id := id_hhidpn15(hhidpn)]; rd <- merge(rd, rd2[, c("id", rr_extra), with = FALSE], by = "id", all.x = TRUE)
  }
  m <- merge(rd, hd, by = "id", all = TRUE)
  g10 <- s2_num(m$r10gripsum); g9 <- s2_num(m$r9gripsum)
  b10 <- s2_num(m$r10mbmi); b9 <- s2_num(m$r9mbmi)
  grip <- ifelse(is.finite(g10) & g10 > 0, g10, ifelse(is.finite(g9) & g9 > 0, g9, NA_real_))
  bmi <- ifelse(is.finite(b10) & b10 >= 10 & b10 <= 80, b10,
         ifelse(is.finite(b9) & b9 >= 10 & b9 <= 80, b9, NA_real_))
  comorb_vars <- c("r10conhrtfe", "r10diabe", "r10hibpe", "r10stroke")
  cm <- as.matrix(m[, ..comorb_vars]); storage.mode(cm) <- "numeric"
  comorb <- rowSums(cm == 1, na.rm = TRUE); comorb[rowSums(!is.na(cm)) == 0L] <- NA_real_
  base <- data.table(id = m$id, age_base = s2_num(m$r10agey_b),
    sex = factor(as.character(s2_num(m$ragender)), levels = c("1", "2")),
    urban_rural = s2_factor_unknown(m$h10rural), edu_lvl = s2_factor_unknown(m$raeducl),
    marital_grp = s2_factor_unknown(m$r10mstat), wealth_raw = s2_num(m$h10atotw),
    grip_raw = grip, bmi_raw = bmi, comorb_raw = comorb)
  clist <- list()
  for (w in 10:14) {
    vv <- intersect(paste0("r", w, c("conhrtfe", "diabe")), names(m))
    if (length(vv)) {
      mat <- as.matrix(m[, ..vv]); storage.mode(mat) <- "numeric"
      val <- as.integer(rowSums(mat == 1, na.rm = TRUE) > 0); val[rowSums(!is.na(mat)) == 0L] <- 0L
    } else val <- rep(0L, nrow(m))
    clist[[as.character(w - 10L)]] <- data.table(id = m$id, k = as.integer(w - 10L), cvd_dm_new = val)
  }
  list(base = base, cvd_long = rbindlist(clist))
}

stage2_baseline_hrs <- function(x, ex = NULL) {
  if (is.null(ex)) ex <- stage2_hrs_extras()
  b <- x[k == 0L]
  eb <- ex$base[match(as.character(b$id), id)]
  stopifnot(!anyNA(eb$id), identical(as.character(eb$id), as.character(b$id)))
  sex <- factor(as.character(s2_num(eb$sex)), levels = c("1", "2"))
  wealth_raw <- s2_fill_median_sex(eb$wealth_raw, sex)
  q <- s2_quartile(wealth_raw)
  grip <- s2_fill_median_sex(eb$grip_raw, sex)
  gsd <- sd(eb$grip_raw, na.rm = TRUE)
  grip_z <- if (is.finite(gsd) && gsd > 0 && sum(!is.na(eb$grip_raw)) > 0)
    (grip - mean(eb$grip_raw, na.rm = TRUE)) / gsd else rep(0, length(grip))
  bmi_grp <- cut(eb$bmi_raw, breaks = c(-Inf, 18.5, 25, 30, Inf), right = FALSE, labels = FALSE)
  comorb <- s2_fill_median_sex(eb$comorb_raw, sex)
  base <- data.table(id = as.character(b$id), age_base = s2_num(b$age), sex = sex,
    urban_rural = eb$urban_rural, edu_lvl = eb$edu_lvl, marital_grp = eb$marital_grp,
    wealth_q = factor(as.character(q), levels = as.character(1:4)),
    grip_base_z = grip_z, bmi_base_grp = s2_factor_unknown(bmi_grp),
    comorb_base = comorb, wealth_raw = wealth_raw)
  list(base = base, cvd_long = ex$cvd_long)
}

stage2_core_panel <- function(tag, x, cvd_long = NULL) {
  z <- copy(x)
  if (tag %in% c("charls", "elsa", "share", "hrs")) {
    z[, `:=`(joint_pain = pain, fall_prev = fall, mob_lim = mob)]
  }
  if (tag == "share") {
    z[, `:=`(joint_pain = pain, fall_prev = fall, mob_lim = mob)]
    z[, chronic_cvd_dm := as.integer(chronic_cvd_dm)]
    z[, chronic_cvd_dm := data.table::nafill(chronic_cvd_dm, type = "locf"), by = id]
    z[is.na(chronic_cvd_dm), chronic_cvd_dm := 0L]
    z[, cvd_dm_new := as.integer(chronic_cvd_dm > 0L)]
  }
  if (tag == "hrs") {
    if ("cvd_dm_new" %in% names(z)) z[, cvd_dm_new := NULL]
    z <- merge(z, cvd_long, by = c("id", "k"), all.x = TRUE, sort = FALSE)
  }
  keep <- c("id", "k", "interviewed", "death", "hip", "lower3",
            "fall_prev", "mob_lim", "depress_bin", "mvpa", "joint_pain", "cvd_dm_new")
  if (!all(keep %in% names(z))) stop(tag, " missing core stage2 columns: ",
                                     paste(setdiff(keep, names(z)), collapse = ", "))
  z <- z[, ..keep]
  setorder(z, id, k)
  z
}
