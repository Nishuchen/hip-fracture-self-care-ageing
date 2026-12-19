# Stage 3.5 rebuilt independent NCO: first incident cancer among baseline cancer-free.
source("R/common.R"); source("R/qc_assertions.R")
source("R/engine_stage2.R"); source("R/engine_stage3.R")
source("R/stage3_fast_patch.R")

rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector = TRUE)
model_rounds <- rounds_json$model_rounds
seed0 <- as.integer(protocol$estimation$seed)
nsim_nco <- 20000L
root <- cohorts$phase0$root; rr <- cohorts$phase0$scan_roots
paths <- list(
  charls = file.path(root, rr$charls, cohorts$cohorts$charls$source$raw_subdir, cohorts$cohorts$charls$inventory_paths$harmonized_reference),
  elsa = file.path(root, rr$elsa, cohorts$cohorts$elsa$source$raw_subdir, cohorts$cohorts$elsa$inventory_paths$preferred_tree, cohorts$cohorts$elsa$inventory_paths$harmonized),
  share = file.path(root, rr$share, cohorts$cohorts$share$source$raw_subdir, 'Harmonized SHARE/H_SHARE_f2.dta'),
  hrs = file.path(root, rr$hrs, cohorts$cohorts$hrs$source$raw_subdir, cohorts$cohorts$hrs$files$longitudinal)
)
defs <- list(
  charls = list(file="charls_pp.rds", active=c("fall_prev","mob_lim","depress_bin"), max_k=4L, nco_max_k=3L, idcol="ID", wave_prefix="r1", wave_digits=1L),
  elsa = list(file="elsa_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, nco_max_k=2L, idcol="idauniq", wave_prefix="r4", wave_digits=1L),
  share = list(file="share_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, nco_max_k=4L, idcol="mergeid", wave_prefix="r4", wave_digits=1L),
  hrs = list(file="hrs_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, nco_max_k=4L, idcol="hhidpn", wave_prefix="r10", wave_digits=2L),
  share_4y = list(file="share_4y_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, nco_max_k=2L, idcol="mergeid", wave_prefix="r4", wave_digits=1L)
)
# For SHARE 4y same file has only W4-W6; nco raw cols r4-r6 exist.
rows <- list(); audit_info <- list(); nimp_by_cohort <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]; rmod <- as.integer(model_rounds[[tag]])
  nwaves <- d$nco_max_k + 1L
  if (tag == "hrs") cols <- c(paste0("r", 10:14, "cancre"))
  else if (tag == "charls") cols <- paste0("r", 1:4, "cancre")
  else cols <- paste0("r", 4:8, "cancre")
  if (tag == "share_4y") cols <- paste0("r", 4:6, "cancre")
  raw_path <- if (tag == "share_4y") paths$share else paths[[tag]]
  h <- haven::read_dta(raw_path, col_select = tidyselect::all_of(c(d$idcol, cols)), .name_repair="minimal")
  raw <- as.data.table(h)
  raw[, id := as.character(get(d$idcol))]
  # convert to numeric (drop haven labels)
  cn <- paste0("r", if (tag=="charls") 1:4 else if (tag=="share_4y") 4:6 else if (tag=="elm") 4 else if (tag=="elsa" || tag=="share") 4:8 else 10:14, "cancre")
  # Explicit per-cohort wave columns; mapping to k=0..nco_max_k
  wave_cols <- switch(tag,
    charls = paste0("r",1:4,"cancre"),
    elsa = paste0("r",4:6,"cancre"),
    share = paste0("r",4:8,"cancre"),
    hrs = paste0("r",10:14,"cancre"),
    share_4y = paste0("r",4:6,"cancre")
  )
  for (v in wave_cols) raw[, (v) := as.integer(as.numeric(get(v)) == 1)]
  raw <- raw[, c("id", wave_cols), with=FALSE]
  setnames(raw, wave_cols, paste0("nco_k", seq_along(wave_cols)-1L))
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))
  imps <- sort(unique(dt$imp_id))
  plist <- list(); nbase_vec <- integer(length(imps)); summary_list <- list()
  for (imp in imps) {
    z <- copy(dt[imp_id == imp & k <= d$nco_max_k])
    z <- merge(z, raw, by="id", all.x=TRUE, sort=FALSE)
    # baseline NCO-free and baseline known
    base_nco <- z[k == 0L, .(id, base_nco = nco_k0)]
    keep_ids <- base_nco[!is.na(base_nco) & base_nco == 0L, id]
    nbase_vec[match(imp, imps)] <- length(keep_ids)
    z <- z[id %in% keep_ids]
    # long NCO value by k
    nco_long <- melt(z[, c("id","k",paste0("nco_k",0:d$nco_max_k)), with=FALSE],
                     id.vars=c("id","k"), variable.name="nco_var", value.name="nco_val")
    nco_long[, kv := as.integer(sub("nco_k", "", as.character(nco_var)))]
    nco_long <- nco_long[kv == k, .(id, k, nco_val)]
    z <- merge(z[, !grepl("^nco_k", names(z)), with=FALSE], nco_long, by=c("id","k"), all.x=TRUE, sort=FALSE)
    setorder(z, id, k)
    z[, nco_locf := nco_val]
    z[, nco_locf := {
      v <- nco_locf
      if (.N > 1L) for (ii in 2L:.N) if (is.na(v[ii])) v[ii] <- v[ii - 1L]
      v
    }, by=id]
    z[, prev_nco := shift(nco_locf, fill=0L), by=id]
    z[, nco_event := as.integer(k > 0L & nco_locf == 1L & prev_nco == 0L)]
    # truncate at first NCO event or death (existing d_death row) or available CDM end
    z[, term := nco_event == 1L | d_death == 1L]
    z[, term_k := { w <- k[term]; if (length(w)) min(w) else max(k) + 1L }, by=id]
    z <- z[k <= term_k]
    z[, y_comp := as.integer(nco_event == 1L)]
    z[d_death == 1L, y_comp := 0L]
    z[, y_hipfx := 0L]
    fit <- stage3_fit(z, d$active, d$nco_max_k, rmod, "y_comp", FALSE, specs=NULL,
                      nsimul=nsim_nco, seed=seed0 + 9500L + 17L*imp + match(tag, names(defs))*101L,
                      sim_data_b=TRUE)
    rk <- stage3_group_risk_table(fit$sims, d$nco_max_k, outcome="y_comp")
    e <- stage3_estimands_from_risks(list(y_comp=rk), cohort=tag, imp_id=imp)$layerA
    e <- e[contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")]
    e[, `:=`(imp_id=as.integer(imp), n_base=length(keep_ids), nsimul=nsim_nco)]
    plist[[as.character(imp)]] <- e
    summary_list[[as.character(imp)]] <- data.table(imp_id=imp, n_base=length(keep_ids),
      n_event=sum(z$y_comp==1L, na.rm=TRUE),
      baseline_cancer=sum(base_nco$base_nco==1L, na.rm=TRUE),
      missing_baseline=sum(is.na(base_nco$base_nco)))
    cat(sprintf("NCO %s imp %d n_base %d events %d\n", tag, imp, length(keep_ids), sum(z$y_comp==1L)))
    flush.console(); rm(z); invisible(gc())
  }
  P <- rbindlist(plist, use.names=TRUE)
  keycols <- c("cohort","outcome","contrast")
  numcols <- c("risk_total_disadvantaged","risk_total_advantaged","rd_total","rr_total",
               "risk_direct_disadvantaged","risk_direct_advantaged","rd_direct","rr_direct",
               "rd_survival_selection","rr_survival_selection","risk_total_advantaged",
               "risk_total_disadvantaged")
  numcols <- intersect(unique(numcols), names(P))
  Pm <- P[, c(lapply(.SD, function(x) mean(x, na.rm=TRUE))), by=keycols, .SDcols=numcols]
  nbase_mean <- mean(nbase_vec)
  Pm[, `:=`(nco="first_incident_cancer_baseline_free", n_base=round(nbase_mean),
            n_imp=length(imps), nsimul=nsim_nco,
            dag_note="Cancer is mechanistically independent of falls/hip fracture; wealth/sex gradients expected via smoking, screening, and cancer-type mix (shared confounding, not orthopaedic pathway).")]
  rows[[tag]] <- Pm
  audit_info[[tag]] <- list(n_base_by_imp=nbase_vec,
    events_by_imp=vapply(summary_list, `[[`, numeric(1), "n_event"))
  nimp_by_cohort[[tag]] <- imps
  rm(dt); invisible(gc())
}
out <- rbindlist(rows, use.names=TRUE)
write_table_audited(out, "outputs/tables/stage3_5_nco_rebuilt.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_5_nco_rebuilt.json", list(
  stage="3.5_NCO_rebuilt", nco="first incident cancer (ever-had-cancer Harmonized item), baseline cancer-free",
  source_fields=list(charls="H_CHARLS_D r1-r4 cancre", elsa="h_elsa_g3 r4-r6 cancre",
                     share="H_SHARE_f2 r4-r8 cancre", hrs="randhrs1992 r10-r14 cancre"),
  nsimul=nsim_nco, n_imp_by_cohort=lapply(nimp_by_cohort, length),
  audit=audit_info,
  note="joint_pain proxy is permanently discarded. CHARLS harmonized cancre ends at wave4, so NCO follow-up is k=0..3; other cohorts use full main window."
))
cat("Stage 3.5 NCO rebuilt complete.\n")
