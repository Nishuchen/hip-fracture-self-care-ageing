# Stage 1.5 descriptive audit helpers. No models, no imputation, no person-level export.
suppressPackageStartupMessages(library(data.table))

as_num15 <- function(x) suppressWarnings(as.numeric(x))

bin15 <- function(x) {
  v <- as_num15(x)
  out <- rep(NA_integer_, length(v))
  out[v == 1] <- 1L
  out[v == 0] <- 0L
  out
}

or3 <- function(a, b) {
  a <- as.integer(a); b <- as.integer(b)
  out <- rep(NA_integer_, length(a))
  out[a %in% 1L | b %in% 1L] <- 1L
  out[is.na(out) & a %in% 0L & b %in% 0L] <- 0L
  out
}

threshold15 <- function(d, items, threshold) {
  x <- as.matrix(d[, ..items]); stopifnot(threshold > 0L, threshold <= ncol(x))
  pos <- rowSums(x == 1L, na.rm = TRUE); unk <- rowSums(is.na(x))
  data.table::fifelse(pos >= threshold, 1L, data.table::fifelse(pos + unk < threshold, 0L, NA_integer_))
}

wealth_quartile15 <- function(x) {
  v <- as_num15(x)
  out <- rep(NA_integer_, length(v))
  ok <- which(is.finite(v))
  if (length(ok) >= 4L) {
    r <- data.table::frank(v[ok], ties.method = "average")
    out[ok] <- as.integer(pmin(4L, pmax(1L, ceiling(4 * r / length(ok)))))
  }
  out
}

id_hhidpn15 <- function(x) {
  v <- as_num15(x)
  out <- rep(NA_character_, length(v)); ok <- !is.na(v)
  out[ok] <- format(round(v[ok]), scientific = FALSE, trim = TRUE)
  out
}

race_eth15 <- function(race, hispanic) {
  r <- as_num15(race); h <- as_num15(hispanic)
  out <- rep(NA_character_, length(r))
  out[h == 1] <- "Hispanic"
  out[h == 0 & r == 1] <- "Non-Hispanic White"
  out[h == 0 & r == 2] <- "Non-Hispanic Black"
  out[h == 0 & r == 3] <- "Other"
  out
}

read_charls_wealth15 <- function() {
  root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$charls,
                    cohorts$cohorts$charls$source$raw_subdir)
  m <- fread("config/variable_map/charls_map.csv", encoding = "UTF-8", colClasses = "character", na.strings = NULL)
  wr <- m[std_var == "wealth_q" & nzchar(raw_var)]
  stopifnot(nrow(wr) == 1L)
  idr <- m[std_var == "id" & nzchar(raw_var) & source_file == wr$source_file[1]][1]
  stopifnot(nrow(idr) == 1L)
  d <- as.data.table(haven::read_dta(file.path(root, wr$source_file[1]),
      col_select = tidyselect::all_of(c(idr$raw_var, wr$raw_var))))
  setnames(d, c("id", "wealth_base_raw"))
  d[, id := as.character(id)]
  d[, wealth_base_raw := as_num15(wealth_base_raw)]
  d <- d[!duplicated(id)]
  d
}

read_elsa_extra15 <- function() {
  ep <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$elsa,
                  cohorts$cohorts$elsa$source$raw_subdir,
                  cohorts$cohorts$elsa$inventory_paths$preferred_tree,
                  cohorts$cohorts$elsa$inventory_paths$harmonized)
  vars <- c("idauniq", paste0("r", 4:8, "walk100a"), paste0("r", 4:8, "lowermob"))
  d <- as.data.table(haven::read_dta(ep, col_select = tidyselect::all_of(vars)))
  d[, id := as.character(idauniq)]
  rbindlist(lapply(4:8, function(w) data.table(
    id = d$id, k = as.integer(w - 4L),
    walk100 = as_num15(d[[paste0("r", w, "walk100a")]]),
    lowermob = as_num15(d[[paste0("r", w, "lowermob")]])
  )))
}

read_hrs_extra15 <- function() {
  root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$hrs,
                    cohorts$cohorts$hrs$source$raw_subdir)
  rpath <- file.path(root, cohorts$cohorts$hrs$files$longitudinal)
  hpath <- file.path(root, cohorts$cohorts$hrs$files$harmonized)

  hdr <- haven::read_dta(hpath, n_max = 0L, .name_repair = "minimal")
  mvars <- paste0("r", 10:14, "mobilsev")
  stopifnot(all(mvars %in% names(hdr)))
  hm <- as.data.table(haven::read_dta(hpath, col_select = tidyselect::all_of(c("hhidpn", mvars))))
  hm[, id := id_hhidpn15(hhidpn)]
  mlong <- rbindlist(lapply(10:14, function(w) {
    v <- as_num15(hm[[paste0("r", w, "mobilsev")]])
    v[!(v %in% 0:7)] <- NA_real_
    data.table(id = hm$id, k = as.integer(w - 10L), mobilsev = v)
  }))

  rvars <- c("hhidpn", "h10atotw", "raracem", "rahispan", "ragender")
  hdr_r <- haven::read_dta(rpath, n_max = 0L, .name_repair = "minimal")
  stopifnot(all(rvars %in% names(hdr_r)))
  rd <- as.data.table(haven::read_dta(rpath, col_select = tidyselect::all_of(rvars)))
  rd[, id := id_hhidpn15(hhidpn)]
  rbase <- rd[, .(
    id, sex = as_num15(ragender),
    wealth_base_raw = as_num15(h10atotw),
    race_eth = race_eth15(raracem, rahispan)
  )][!duplicated(id)]
  list(base = rbase, long = mlong)
}

build_stage15_panel <- function(tag) {
  src <- file.path("R", "stage1", paste0(tag, ".R"))
  scope <- new.env(parent = globalenv())
  sys.source(src, envir = scope)
  make <- get(paste0("build_", tag, "_stage1"), envir = scope, inherits = FALSE)
  x <- as.data.table(make())
  setorder(x, id, k)
  x[, `:=`(
    severe5 = threshold15(x, cohorts$stage1$basic_common, 3L),
    lower3 = threshold15(x, cohorts$stage1$lower_limb_common, 3L)
  )]

  if (tag == "hrs") {
    ex <- read_hrs_extra15()
    x <- merge(x, ex$base, by = "id", all.x = TRUE)
    x <- merge(x, ex$long, by = c("id", "k"), all.x = TRUE)
    x[, mob_strict := fifelse(is.na(mobilsev), NA_integer_, as.integer(mobilsev >= 3L))]
  } else if (tag == "elsa") {
    ex <- read_elsa_extra15()
    x <- merge(x, ex, by = c("id", "k"), all.x = TRUE)
    walk <- bin15(x$walk100)
    low2 <- rep(NA_integer_, nrow(x)); ok <- !is.na(x$lowermob) & x$lowermob %in% 0:4
    low2[ok] <- as.integer(x$lowermob[ok] >= 2)
    x[, wealth_base_raw := as_num15(wealth_base)]
    x[, mob_strict := or3(walk, low2)]
  } else if (tag == "charls") {
    w <- read_charls_wealth15()
    x <- merge(x, w, by = "id", all.x = TRUE)
    x[, lower_adl2 := threshold15(x, c("bed", "toilet", "bath"), 2L)]
    x[, mob_strict := or3(bin15(mob), lower_adl2)]
  } else if (tag == "share") {
    # SHARE Stage 1 panel omits sex; read it from the exact mapped coverscreen field.
    smap <- fread("config/variable_map/share_map.csv", encoding = "UTF-8", colClasses = "character", na.strings = NULL)
    sx <- smap[std_var == "sex" & nzchar(raw_var)][1]
    idr <- smap[std_var == "id" & nzchar(raw_var) & source_file == sx$source_file][1]
    sroot <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$share,
                       cohorts$cohorts$share$source$raw_subdir)
    sd <- as.data.table(haven::read_dta(file.path(sroot, sx$source_file),
          col_select = tidyselect::all_of(c(idr$raw_var, sx$raw_var))))
    setnames(sd, c("id", "sex"))
    sd[, id := as.character(id)]; sd[, sex := as_num15(sex)]
    sd <- sd[!duplicated(id)]
    x <- merge(x, sd, by = "id", all.x = TRUE)
    x[, wealth_base_raw := as_num15(wealth_hnetw)]
    x[, lower_adl2 := threshold15(x, c("bed", "toilet", "bath"), 2L)]
    x[, mob_strict := or3(bin15(mob), lower_adl2)]
  } else stop("Unknown cohort")

  x[, `:=`(
    trig_A = as.integer(fall),
    trig_B = or3(as.integer(fall), mob_strict),
    trig_C = or3(as.integer(fall), as.integer(depress_bin))
  )]
  if (!"race_eth" %in% names(x)) x[, race_eth := NA_character_]
  setorder(x, id, k)
  x[]
}

stage15_eligible_ids <- function(x, age_cut = 65) {
  b <- x[k == 0L & interviewed == 1L & death == 0L & !is.na(age) & age >= age_cut]
  ids <- b[hip %in% 0L & severe5 %in% 0L, id]
  stopifnot(anyDuplicated(ids) == 0L, length(ids) > 0L)
  ids
}

stage15_outcomes <- function(x, ids, max_k) {
  ids <- unique(ids); n <- length(ids)
  base <- x[k == 0L]
  stopifnot(all(ids %in% base$id))
  at_risk <- rep(TRUE, n); hip_risk <- rep(TRUE, n)
  composite <- 0L; hip_independent <- 0L; hip_first <- 0L
  deaths_all <- 0L; deaths_competing <- 0L; lost_any <- rep(FALSE, n)
  for (t in seq_len(max_k)) {
    curr <- x[k == t]; idx <- match(ids, curr$id)
    death <- curr$death[idx] %in% 1L
    seen <- curr$interviewed[idx] %in% 1L & !death
    hip <- curr$hip[idx]; adl <- curr$lower3[idx]
    newhip <- hip %in% 1L; newadl <- adl %in% 1L
    observed <- at_risk & seen
    outcome <- observed & (newhip | newadl)
    uncertain <- observed & !outcome & (is.na(hip) | is.na(adl))
    retained <- observed & !outcome & !uncertain
    hiponly <- hip_risk & seen & newhip
    composite <- composite + sum(outcome)
    hip_independent <- hip_independent + sum(hiponly)
    hip_first <- hip_first + sum(observed & newhip)
    deaths_all <- deaths_all + sum(death)
    deaths_competing <- deaths_competing + sum(at_risk & death)
    lost_any <- lost_any | (at_risk & !seen & !death)
    at_risk <- retained
    hip_risk <- hip_risk & seen & hip %in% 0L
  }
  list(n = n, hip_independent = hip_independent, hip_first = hip_first,
       composite = composite, deaths_all = deaths_all,
       deaths_competing = deaths_competing, lost_any = sum(lost_any),
       indeterminate = 0L)
}

rate15 <- function(v) {
  v <- as.integer(v)
  known <- sum(!is.na(v)); pos <- sum(v == 1L, na.rm = TRUE)
  list(pos = pos, known = known, pct = if (known > 0L) 100 * pos / known else NA_real_)
}

stage15_prevalence <- function(x, ids, max_k) {
  x0 <- x[k == 0L]; b <- x0[match(ids, x0$id)]
  fu <- x[k >= 1L & k <= max_k & id %in% ids & interviewed == 1L & death == 0L]
  r <- function(v, prefix) {
    a <- rate15(v); setNames(list(a$pos, a$known, a$pct),
                            paste0(prefix, c("_pos", "_known", "_pct")))
  }
  c(r(b$depress_bin, "dep_base"), r(fu$depress_bin, "dep_fu"),
    r(b$fall, "fall_base"), r(fu$fall, "fall_fu"),
    r(b$mvpa, "mvpa_base"), r(fu$mvpa, "mvpa_fu"),
    r(b$pain, "pain_base"), r(fu$pain, "pain_fu"))
}

stage15_stratum <- function(x, ids, max_k, cohort, stratum_type, group) {
  o <- stage15_outcomes(x, ids, max_k); p <- stage15_prevalence(x, ids, max_k)
  pct <- function(num, den) if (den > 0L) 100 * num / den else NA_real_
  data.table(
    cohort = cohort, stratum_type = stratum_type, group = group,
    age_cutoff = 65L, max_k = as.integer(max_k), enrolled_n = o$n,
    hip_independent_n = o$hip_independent,
    hip_rate_pct = pct(o$hip_independent, o$n),
    composite_n = o$composite, composite_rate_pct = pct(o$composite, o$n),
    deaths_all_n = o$deaths_all, death_rate_pct = pct(o$deaths_all, o$n),
    dep_base_pos = p$dep_base_pos, dep_base_known = p$dep_base_known, dep_base_pct = p$dep_base_pct,
    dep_fu_pos = p$dep_fu_pos, dep_fu_known = p$dep_fu_known, dep_fu_pct = p$dep_fu_pct,
    fall_base_pos = p$fall_base_pos, fall_base_known = p$fall_base_known, fall_base_pct = p$fall_base_pct,
    fall_fu_pos = p$fall_fu_pos, fall_fu_known = p$fall_fu_known, fall_fu_pct = p$fall_fu_pct,
    mvpa_base_pos = p$mvpa_base_pos, mvpa_base_known = p$mvpa_base_known, mvpa_base_pct = p$mvpa_base_pct,
    mvpa_fu_pos = p$mvpa_fu_pos, mvpa_fu_known = p$mvpa_fu_known, mvpa_fu_pct = p$mvpa_fu_pct,
    pain_base_pos = p$pain_base_pos, pain_base_known = p$pain_base_known, pain_base_pct = p$pain_base_pct,
    pain_fu_pos = p$pain_fu_pos, pain_fu_known = p$pain_fu_known, pain_fu_pct = p$pain_fu_pct
  )
}

stage15_trigger_rates <- function(x, ids, max_k, cohort, window_label) {
  ids <- unique(ids); n <- length(ids)
  x0 <- x[k == 0L]; b <- x0[match(ids, x0$id)]
  defs <- data.table(
    candidate = c("A", "B", "C"),
    definition = c("fall_prev == 1",
                   "fall_prev == 1 OR strict mobility limitation",
                   "fall_prev == 1 OR depression positive")
  )
  rbindlist(lapply(c("A", "B", "C"), function(cand) {
    tc <- paste0("trig_", cand)
    tr0 <- b[[tc]]
    ever <- tr0 %in% 1L
    partial <- is.na(tr0)
    at_risk <- rep(TRUE, n)
    for (t in seq_len(max_k)) {
      curr <- x[k == t]; idx <- match(ids, curr$id)
      death <- curr$death[idx] %in% 1L
      seen <- curr$interviewed[idx] %in% 1L & !death
      hip <- curr$hip[idx]; adl <- curr$lower3[idx]
      outcome <- at_risk & seen & (hip %in% 1L | adl %in% 1L)
      uncertain <- at_risk & seen & !outcome & (is.na(hip) | is.na(adl))
      retained <- at_risk & seen & !outcome & !uncertain
      if (t < max_k) {
        tr <- curr[[tc]][idx]
        ever <- ever | (retained & tr %in% 1L)
        partial <- partial | (retained & is.na(tr))
      }
      at_risk <- retained
    }
    data.table(
      cohort = cohort, window = window_label, max_k = as.integer(max_k),
      candidate = cand,
      baseline_n = n, baseline_positive = sum(tr0 %in% 1L),
      baseline_unknown = sum(is.na(tr0)),
      baseline_pct = 100 * sum(tr0 %in% 1L) / n,
      baseline_upper_pct = 100 * sum(tr0 %in% 1L | is.na(tr0)) / n,
      cum_positive = sum(ever), cum_unknown = sum(!ever & partial),
      cum_pct = 100 * sum(ever) / n,
      cum_upper_pct = 100 * sum(ever | partial) / n,
      baseline_target_20_35 = sum(tr0 %in% 1L) / n >= 0.20 && sum(tr0 %in% 1L) / n <= 0.35,
      cum_target_45_65 = sum(ever) / n >= 0.45 && sum(ever) / n <= 0.65
    )
  }))[, definition := defs$definition[match(candidate, defs$candidate)]]
}

stage15_share_coverage <- function(x, elig_ids) {
  vars <- c(depress_bin = "eurodcat", fall = "fall_prev", mvpa = "mvpa", mob = "mob", pain = "pain", hip = "hip", lower3 = "lower3")
  samples <- list(all_baseline = unique(x[k == 0L & interviewed == 1L, id]), eligible_65 = elig_ids)
  rbindlist(lapply(names(samples), function(sm) {
    ids <- samples[[sm]]
    rbindlist(lapply(4:8, function(w) {
      y <- x[k == (w - 4L) & id %in% ids & interviewed == 1L & death == 0L]
      n <- nrow(y)
      r <- lapply(names(vars), function(v) c(n = sum(!is.na(y[[v]])), pct = if (n > 0L) 100 * sum(!is.na(y[[v]])) / n else NA_real_))
      names(r) <- vars
      out <- data.table(sample = sm, wave = w, interviews = n)
      for (v in names(r)) {
        out[, paste0(v, "_n") := as.integer(r[[v]][["n"]])]
        out[, paste0(v, "_pct") := as.numeric(r[[v]][["pct"]])]
      }
      out
    }))
  }))
}
