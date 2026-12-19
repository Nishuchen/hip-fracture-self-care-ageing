# Stage 2 CDM builder for route 2 (parallel cohorts, age >=65, no bootstrap).
source("R/common.R")
source("R/qc_assertions.R")
source("R/stage1_5_audit.R")
source("R/stage2_cdm.R")

outdir <- file.path("data", "02_cdm_person_period")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
age_cut <- as.integer(cohorts$stage2$age_cutoff)
stopifnot(!isTRUE(cohorts$stage2$allow_real_bootstrap), isTRUE(cohorts$stage2$allow_real_calibration))
seed <- as.integer(protocol$estimation$seed)

stage2_share_routes <- function(ids) {
  root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$share,
                    cohorts$cohorts$share$source$raw_subdir)
  tech <- file.path(root, "Wave 7 Release 9.0.0/sharew7_rel9-0-0_technical_variables.dta")
  stopifnot(file.exists(tech))
  d <- as.data.table(haven::read_dta(tech, col_select = tidyselect::all_of(c("mergeid", "mn103_"))))
  d[, id := as.character(mergeid)]
  d[, mn := s2_num(mn103_)]
  d[, w7_sharelife := fifelse(mn == 1, 1L, fifelse(mn == 0, 0L, NA_integer_))]
  d <- d[!duplicated(id), .(id, w7_sharelife)]
  cs <- cohorts$cohorts$share$inventory_paths$coverscreen
  c <- as.data.table(haven::read_dta(file.path(root, cs),
        col_select = tidyselect::all_of(c("mergeid", "interview_w3"))))
  c[, id := as.character(mergeid)]
  c[, w3_sharelife := as.integer(s2_num(interview_w3) == 1L)]
  c <- c[!duplicated(id), .(id, w3_sharelife)]
  out <- merge(data.table(id = ids), d, by = "id", all.x = TRUE)
  out <- merge(out, c, by = "id", all.x = TRUE)
  out[is.na(w7_sharelife), w7_sharelife := 0L]
  out[is.na(w3_sharelife), w3_sharelife := 0L]
  out
}

share_w7_impute <- function(base, routes, m = 5L, seed = 20261217L) {
  stopifnot(all(c("miss_mvpa_w7", "miss_dep_w7") %in% names(base)))
  base <- copy(base)
  base <- merge(base, routes, by = "id", all.x = TRUE, sort = FALSE)
  base[is.na(w7_sharelife), w7_sharelife := 0L]
  base[is.na(w3_sharelife), w3_sharelife := 0L]
  base[, row_idx := .I]
  w7 <- base[k == 3L & d_death == 0L]
  w6 <- base[k == 2L, .(id, mvpa6 = mvpa, dep6 = depress_bin,
                        fall6 = fall_prev, mob6 = mob_lim)]
  w7 <- merge(w7, w6, by = "id", all.x = TRUE, sort = FALSE)
  stopifnot(!anyNA(w7$mvpa6), !anyNA(w7$dep6), !anyNA(w7$fall6), !anyNA(w7$mob6))
  fit_m <- glm(mvpa ~ mvpa6 + dep6 + fall6 + mob6 + age_base + sex + wealth_q + edu_lvl,
               family = binomial(), data = w7[miss_mvpa_w7 == 0L])
  fit_d <- glm(depress_bin ~ dep6 + mvpa6 + fall6 + mob6 + age_base + sex + wealth_q + edu_lvl,
               family = binomial(), data = w7[miss_dep_w7 == 0L])
  pm_all <- as.numeric(predict(fit_m, newdata = w7, type = "response"))
  pd_all <- as.numeric(predict(fit_d, newdata = w7, type = "response"))
  if (any(!is.finite(pm_all)) || any(!is.finite(pd_all))) stop("SHARE W7 design-MAR model produced non-finite probabilities")
  w7[, `:=`(p_mvpa = pm_all, p_dep = pd_all)]
  p_dep <- w7[match(base$id, id), p_dep]
  # In case an id appears at k==0..3 multiple times, only k==3 rows are changed.
  idx_m <- which(base$k == 3L & base$d_death == 0L & base$miss_mvpa_w7 == 1L)
  idx_d <- which(base$k == 3L & base$d_death == 0L & base$miss_dep_w7 == 1L)
  pm_row <- w7$p_mvpa[match(base$id[idx_m], w7$id)]
  pd_row <- w7$p_dep[match(base$id[idx_d], w7$id)]
  stopifnot(!anyNA(pm_row), !anyNA(pd_row))
  out <- lapply(seq_len(as.integer(m)), function(ii) {
    set.seed(as.integer(seed) + 1000L + ii)
    d <- copy(base)
    d[idx_m, mvpa := as.integer(rbinom(length(idx_m), 1L, pm_row))]
    d[idx_d, depress_bin := as.integer(rbinom(length(idx_d), 1L, pd_row))]
    d[, imp_id := as.integer(ii)]
    d
  })
  ans <- rbindlist(out, use.names = TRUE)
  ans[, c("row_idx", "miss_mvpa_w7", "miss_dep_w7") := NULL]
  setorder(ans, imp_id, id, k)
  ans[]
}

cohorts_stage2 <- list(
  charls = list(active = c("fall_prev", "mob_lim", "depress_bin"), max_k = 4L),
  elsa = list(active = c("fall_prev", "mob_lim", "depress_bin", "mvpa"), max_k = 2L),
  share = list(active = c("fall_prev", "mob_lim", "depress_bin", "mvpa"), max_k = 4L),
  hrs = list(active = c("fall_prev", "mob_lim", "depress_bin", "mvpa"), max_k = 4L)
)

audit_rows <- list()
for (tag in names(cohorts_stage2)) {
  cfg <- cohorts_stage2[[tag]]
  active <- cfg$active; max_k <- cfg$max_k
  cat("Stage2 CDM building", tag, "active:", paste(active, collapse=","), "max_k", max_k, "\n")
  x <- build_stage15_panel(tag)
  ids <- stage15_eligible_ids(x, age_cut)
  x <- x[id %in% ids]
  if (tag == "elsa") x <- x[k <= 2L]

  if (tag == "charls") {
    wmi <- stage2_charls_wealth_mi(x, ids, m = 5L, seed = seed)
    core <- stage2_core_panel(tag, x)
    base1 <- stage2_baseline_charls(x, wmi$imps[[1L]])
    base_cdm <- finalize_stage2_cdm(core, base1, active, max_k, seed = seed + 1L,
                                    label = tag, fill_mvpa = FALSE)
    cdm_list <- lapply(seq_along(wmi$imps), function(ii) {
      d <- copy(base_cdm)
      wq <- wmi$imps[[ii]]$wealth_q[match(d$id, wmi$imps[[ii]]$id)]
      stopifnot(!anyNA(wq))
      d[, wealth_q := factor(as.character(wq), levels = as.character(1:4))]
      d[, imp_id := as.integer(ii)]
      d
    })
    cdm <- rbindlist(cdm_list, use.names = TRUE)
    meta_extra <- list(wealth_imp_m = length(wmi$imps), household_mice_n = wmi$households,
                       household_missing = wmi$missing_households,
                       wealth_missing_original = wmi$wealth_missing)
  } else if (tag == "elsa") {
    base <- stage2_baseline_elsa(x)
    core <- stage2_core_panel(tag, x)
    cdm <- finalize_stage2_cdm(core, base, active, max_k, seed = seed + 2L,
                               label = tag, fill_mvpa = TRUE)
    meta_extra <- list(wealth_imp_m = 1L, note = "W4-W6 hard truncation; single completed baseline")
  } else if (tag == "share") {
    x[, miss_mvpa_w7 := as.integer(k == 3L & interviewed == 1L & is.na(mvpa))]
    x[, miss_dep_w7 := as.integer(k == 3L & interviewed == 1L & is.na(depress_bin))]
    base <- stage2_baseline_share(x)
    core <- stage2_core_panel(tag, x)
    core <- merge(core, x[, .(id, k, miss_mvpa_w7, miss_dep_w7)], by = c("id", "k"), all.x = TRUE, sort = FALSE)
    cdm0 <- finalize_stage2_cdm(core, base, active, max_k, seed = seed + 3L,
                                label = tag, fill_mvpa = TRUE,
                                extra_cols = c("miss_mvpa_w7", "miss_dep_w7"))
    routes <- stage2_share_routes(ids)
    cdm <- share_w7_impute(cdm0, routes, m = 5L, seed = seed + 300L)
    # W4-W6 sensitivity: no W7; all imputations identical in k<=2; retain one imp.
    sh4 <- cdm[imp_id == 1L & k <= 2L]
    sh4[, imp_id := 1L]
    saveRDS(sh4, file.path(outdir, "share_4y_pp.rds"))
    meta_extra <- list(wealth_imp_m = 1L, share_w7_m = 5L,
                       share_w7_design = "mn103_ design-MAR logistic MI; W3 SHARELIFE predictor; W7 route retained")
  } else if (tag == "hrs") {
    ex <- stage2_hrs_extras()
    base <- stage2_baseline_hrs(x, ex = ex)$base
    core <- stage2_core_panel(tag, x, cvd_long = ex$cvd_long)
    cdm <- finalize_stage2_cdm(core, base, active, max_k, seed = seed + 4L,
                               label = tag, fill_mvpa = TRUE)
    meta_extra <- list(wealth_imp_m = 1L, note = "W10 primary + W9 strict fallback; all W10 interviewees retained")
  }

  # Ensure required order and write.
  stopifnot(all(c("id","k","y_comp","y_hipfx","d_death","sample_wt","imp_id") %in% names(cdm)))
  setorder(cdm, imp_id, id, k)
  saveRDS(cdm, file.path(outdir, paste0(tag, "_pp.rds")))
  qc <- assert_cdm_valid(cdm, cohort = tag, by_imp_id = TRUE, active_nodes = active)
  n_id <- uniqueN(cdm$id); n_per_imp <- cdm[, .(n_id = uniqueN(id), rows = .N), by = imp_id]
  cat("  ", tag, "stored rows", nrow(cdm), "ids", n_id, "imputations", uniqueN(cdm$imp_id), "\n")
  audit_rows[[tag]] <- data.table(
    cohort = tag, file = paste0(tag, "_pp.rds"), max_k = max_k,
    active_nodes = paste(active, collapse = ";"),
    n_ids = n_id, n_rows = nrow(cdm), n_imp = uniqueN(cdm$imp_id),
    y_comp_events = cdm[, sum(y_comp)],
    y_hipfx_events = cdm[, sum(y_hipfx)],
    d_death_events = cdm[, sum(d_death)],
    qc_pass = TRUE
  )
  if (tag == "share") {
    qc4 <- assert_cdm_valid(sh4, cohort = "share_4y", by_imp_id = TRUE, active_nodes = active)
    audit_rows[["share_4y"]] <- data.table(
      cohort = "share_4y", file = "share_4y_pp.rds", max_k = 2L,
      active_nodes = paste(active, collapse = ";"),
      n_ids = uniqueN(sh4$id), n_rows = nrow(sh4), n_imp = 1L,
      y_comp_events = sh4[, sum(y_comp)], y_hipfx_events = sh4[, sum(y_hipfx)],
      d_death_events = sh4[, sum(d_death)], qc_pass = TRUE
    )
  }
  rm(x, cdm); invisible(gc())
}

audit_tab <- rbindlist(audit_rows, use.names = TRUE)
write_table_audited(audit_tab, file.path("outputs", "audit_logs", "stage2_cdm_audit.csv"))
audit_write(file.path("outputs", "audit_logs", "stage2_cdm_build.json"), list(
  stage = "2_cdm", route = "route2", age_cutoff = age_cut,
  cohorts = audit_tab, allow_real_bootstrap = FALSE,
  charls_wealth_mi = "household-level mice PMM m=5; quartiles recomputed per imputation",
  share_w7 = "design-aware logistic multiple imputation m=5 using W6/baseline; W7 mn103_ retained; W4-W6 sensitivity single",
  hrs_baseline = "W10 first, strict pre-baseline W9 fallback; all W10 interviewees retained",
  elsa_window = "W4-W6 (k=0..2)"
))
cat("Stage 2 CDM build complete.\n")
