# Stage 3.3 structural sensitivity analyses (excluding E-value, which runs after CI pooling).
source("R/common.R")
source("R/qc_assertions.R")
source("R/engine_stage2.R")
source("R/engine_stage3.R")
source("R/stage1_5_audit.R")
source("R/stage2_cdm.R")

rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector = TRUE)
model_rounds <- rounds_json$model_rounds
seed0 <- as.integer(protocol$estimation$seed)
nsim_sens <- 20000L
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

defs <- list(
  charls = list(file="charls_pp.rds", active=c("fall_prev","mob_lim","depress_bin"), max_k=4L),
  elsa = list(file="elsa_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L),
  share = list(file="share_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L),
  hrs = list(file="hrs_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L),
  share_4y = list(file="share_4y_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L)
)

# ---- 1. Four-year aligned SHARE4y vs ELSA comparison ----
e4 <- fread("outputs/tables/stage3_layerA_elsa.csv")[outcome %in% c("y_comp","y_hipfx") & contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")]
s4 <- fread("outputs/tables/stage3_layerA_share_4y.csv")[outcome %in% c("y_comp","y_hipfx") & contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")]
align <- rbindlist(list(e4[, cohort := "ELSA_W4_W6"], s4[, cohort := "SHARE_W4_W6"]), use.names=TRUE)
write_table_audited(align[, .(cohort, outcome, contrast, risk_total_disadvantaged, risk_total_advantaged,
  rd_total, rr_total, rd_direct, rr_direct, rd_survival_selection, rr_survival_selection)],
  "outputs/tables/stage3_sens_four_year_alignment.csv", seed=seed0)
cat("Four-year alignment saved.\n"); flush.console()

# ---- 2. CHARLS education SES track ----
cat("CHARLS edu sensitivity...\n"); flush.console()
edu_rows <- list()
dtc <- readRDS("data/02_cdm_person_period/charls_pp.rds")
for (imp in sort(unique(dtc$imp_id))) {
  di <- dtc[imp_id == imp]
  p <- stage3_fit(di, defs$charls$active, 4L, as.integer(model_rounds$charls), "y_comp", FALSE,
                  specs=NULL, nsimul=nsim_sens, seed=seed0 + 7000L + imp, sim_data_b=TRUE)
  h <- stage3_fit(di, defs$charls$active, 4L, as.integer(model_rounds$charls), "y_hipfx", FALSE,
                  specs=NULL, nsimul=nsim_sens, seed=seed0 + 7100L + imp, sim_data_b=TRUE)
  for (oc in c("y_comp", "y_hipfx")) {
    sim <- if (oc == "y_comp") p$sims[[1L]] else h$sims[[1L]]
    b <- unique(sim[k == 0L, .(id, edu_lvl)], by = "id")
    edu <- as.character(b$edu_lvl)
    ids_low <- b[edu == "1", id]; ids_high <- b[edu %in% c("2","3"), id]
    rl <- stage3_risk_sim(sim, 4L, ids_low); rh <- stage3_risk_sim(sim, 4L, ids_high)
    edu_rows[[paste(imp, oc)]] <- data.table(
      cohort="CHARLS", imp_id=imp, outcome=oc, contrast="EduLow_vs_EduHigh",
      risk_total_disadvantaged=rl$risk, risk_total_advantaged=rh$risk,
      rd_total=rl$risk-rh$risk, rr_total=rl$risk/rh$risk,
      risk_direct_disadvantaged=rl$direct, risk_direct_advantaged=rh$direct,
      rd_direct=rl$direct-rh$direct, rr_direct=rl$direct/rh$direct,
      rd_survival_selection=(rl$risk-rh$risk)-(rl$direct-rh$direct),
      rr_survival_selection=rl$risk/rh$risk - rl$direct/rh$direct,
      death_cif_disadvantaged=rl$death, death_cif_advantaged=rh$death
    )
  }
}
edu_dt <- rbindlist(edu_rows, use.names=TRUE)
edu_pool <- edu_dt[, c(lapply(.SD, function(z) if (is.numeric(z)) mean(z, na.rm=TRUE) else z[1])),
  by = .(cohort, outcome, contrast), .SDcols = setdiff(names(edu_dt), c("cohort","outcome","contrast","imp_id"))]
edu_pool[, `:=`(n_imp=5L, nsimul=nsim_sens, note="Complete edu_lvl: low=1 vs high=2/3; no wealth imputation")]
write_table_audited(edu_pool, "outputs/tables/stage3_sens_charls_edu.csv", seed=seed0)
rm(dtc); invisible(gc())

# ---- 3. Time-varying same-wave ordering rearrangement ----
cat("Ordering sensitivity...\n"); flush.console()
ord_rows <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]; rr <- as.integer(model_rounds[[tag]])
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))[imp_id == 1L]
  alt <- rev(d$active)
  p <- stage3_fit(dt, alt, d$max_k, rr, "y_comp", FALSE, specs=NULL,
                  nsimul=nsim_sens, seed=seed0 + 7200L + match(tag,names(defs)), sim_data_b=TRUE)
  h <- stage3_fit(dt, alt, d$max_k, rr, "y_hipfx", FALSE, specs=NULL,
                  nsimul=nsim_sens, seed=seed0 + 7300L + match(tag,names(defs)), sim_data_b=TRUE)
  rc <- stage3_group_risk_table(p$sims, d$max_k, outcome="y_comp")
  rh <- stage3_group_risk_table(h$sims, d$max_k, outcome="y_hipfx")
  alt_est <- stage3_estimands_from_risks(list(y_comp=rc, y_hipfx=rh), cohort=tag, imp_id=1L)$layerA
  pt <- readRDS(file.path("outputs/tables", paste0("stage3_point_imp_", tag, ".rds")))$layerA[imp_id == 1L]
  m <- merge(pt, alt_est, by=c("cohort","outcome","contrast"), suffixes=c("_main","_alt"))
  ord_rows[[tag]] <- m[, .(cohort, outcome, contrast,
    main_rd_total=rd_total_main, alt_rd_total=rd_total_alt,
    main_rr_total=rr_total_main, alt_rr_total=rr_total_alt,
    main_rd_direct=rd_direct_main, alt_rd_direct=rd_direct_alt,
    max_abs_diff_rd=max(abs(rd_total_main-rd_total_alt)),
    direction_same=sign(rd_total_main)==sign(rd_total_alt),
    note=paste0("imp1; reversed order: ", paste(alt, collapse=" > ")))]
  cat("  order", tag, "done\n"); flush.console()
  rm(dt); invisible(gc())
}
ord_dt <- rbindlist(ord_rows, use.names=TRUE)
write_table_audited(ord_dt, "outputs/tables/stage3_sens_order_rearrangement.csv", seed=seed0)

# ---- 4. HRS baseline physical measurement sensitivity ----
cat("HRS baseline physical sensitivity...\n"); flush.console()
root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$hrs, cohorts$cohorts$hrs$source$raw_subdir)
hpath <- file.path(root, cohorts$cohorts$hrs$files$harmonized)
hraw <- as.data.table(haven::read_dta(hpath, col_select=tidyselect::all_of(c("hhidpn","r10gripsum","r9gripsum","r10mbmi","r9mbmi"))))
hraw[, id := id_hhidpn15(hhidpn)]
hraw[, `:=`(g10=s2_num(r10gripsum), g9=s2_num(r9gripsum), b10=s2_num(r10mbmi), b9=s2_num(r9mbmi))]
cdm_h <- readRDS("data/02_cdm_person_period/hrs_pp.rds")
ids_h <- sort(unique(cdm_h$id))
hraw <- hraw[match(ids_h, id)]
sex_h <- cdm_h[k == 0L][match(ids_h, id), sex]
g10_ok <- ifelse(is.finite(hraw$g10) & hraw$g10 > 0, hraw$g10, NA_real_)
g10_fill <- s2_fill_median_sex(g10_ok, sex_h)
mean_g10 <- mean(g10_ok, na.rm=TRUE); sd_g10 <- sd(g10_ok, na.rm=TRUE)
z10 <- if (is.finite(sd_g10) && sd_g10 > 0 && sum(!is.na(g10_ok)) > 0) (g10_fill - mean_g10) / sd_g10 else rep(0, length(g10_fill))
b10_ok <- ifelse(is.finite(hraw$b10) & hraw$b10 >= 10 & hraw$b10 <= 80, hraw$b10, NA_real_)
b10_grp <- cut(b10_ok, breaks=c(-Inf,18.5,25,30,Inf), right=FALSE, labels=FALSE)
b10_fac <- s2_factor_unknown(b10_grp)
# anomaly mask: any zero grip or implausible BMI in W10/W9 raw values
bad_anom <- (is.finite(hraw$g10) & hraw$g10 <= 0) | (is.finite(hraw$g9) & hraw$g9 <= 0) |
  (is.finite(hraw$b10) & (hraw$b10 < 10 | hraw$b10 > 80)) |
  (is.finite(hraw$b9) & (hraw$b9 < 10 | hraw$b9 > 80))
alt_map <- data.table(id=ids_h, z10=z10, b10=b10_fac)
cdm_w10 <- copy(cdm_h)
cdm_w10[, grip_base_z := alt_map$z10[match(id, alt_map$id)]]
cdm_w10[, bmi_base_grp := factor(as.character(alt_map$b10[match(id, alt_map$id)]))]
cdm_ex <- copy(cdm_h)[!id %in% ids_h[bad_anom]]
cat("  HRS anomaly-excluded ids:", sum(bad_anom), "remaining:", uniqueN(cdm_ex$id), "\n")
hrs_pts <- readRDS("outputs/tables/stage3_point_imp_hrs.rds")$layerA[imp_id == 1L][, variant := "W9_backfill_main"]
hrs_var_rows <- list(hrs_pts[, .(variant, outcome, contrast, rd_total, rr_total, rd_direct, rr_direct, rd_survival_selection)])
for (vv in c("W10_only", "exclude_anomalies")) {
  dvv <- if (vv == "W10_only") cdm_w10 else cdm_ex
  p <- stage3_fit(dvv, defs$hrs$active, 4L, as.integer(model_rounds$hrs), "y_comp", FALSE,
                  specs=NULL, nsimul=nsim_sens, seed=seed0 + 7400L + match(vv,c("W10_only","exclude_anomalies")), sim_data_b=TRUE)
  h <- stage3_fit(dvv, defs$hrs$active, 4L, as.integer(model_rounds$hrs), "y_hipfx", FALSE,
                  specs=NULL, nsimul=nsim_sens, seed=seed0 + 7500L + match(vv,c("W10_only","exclude_anomalies")), sim_data_b=TRUE)
  rk1 <- stage3_group_risk_table(p$sims, 4L, outcome="y_comp")
  rk2 <- stage3_group_risk_table(h$sims, 4L, outcome="y_hipfx")
  e <- stage3_estimands_from_risks(list(y_comp=rk1,y_hipfx=rk2), cohort="HRS", imp_id=1L)$layerA
  e[, variant := vv]
  hrs_var_rows[[vv]] <- e[, .(variant, outcome, contrast, rd_total, rr_total, rd_direct, rr_direct, rd_survival_selection)]
}
hrs_var <- rbindlist(hrs_var_rows, use.names=TRUE)
hrs_var[, `:=`(nsimul=nsim_sens, n_ids_main=uniqueN(cdm_h$id), n_ids_excl=uniqueN(cdm_ex$id),
  n_anomaly_ids=sum(bad_anom))]
write_table_audited(hrs_var, "outputs/tables/stage3_sens_hrs_baseline.csv", seed=seed0)
rm(cdm_h, cdm_w10, cdm_ex); invisible(gc())

# ---- 5. Negative control outcome proxy: first incident joint pain ----
cat("NCO proxy sensitivity...\n"); flush.console()
nco_rows <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]; rr <- as.integer(model_rounds[[tag]])
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))[imp_id == 1L]
  z <- copy(dt); setorder(z, id, k)
  z[, prev_joint := shift(joint_pain, fill = 0L), by = id]
  z[, nco_event := as.integer(k > 0L & joint_pain == 1L & prev_joint == 0L)]
  base_jp0 <- z[k == 0L & joint_pain == 0L, id]
  z <- z[id %in% base_jp0]
  z[, term := nco_event == 1L | d_death == 1L]
  z[, term_k := {w <- k[term]; if (length(w)) min(w) else max(z$k) + 1L}, by = id]
  z <- z[k <= term_k]
  z[, y_comp := as.integer(nco_event == 1L)]
  z[d_death == 1L, y_comp := 0L]
  z[, y_hipfx := 0L]
  fit <- stage3_fit(z, d$active, d$max_k, rr, "y_comp", FALSE, specs=NULL,
                    nsimul=nsim_sens, seed=seed0 + 7600L + match(tag,names(defs)), sim_data_b=TRUE)
  rk <- stage3_group_risk_table(fit$sims, d$max_k, outcome="y_comp")
  e <- stage3_estimands_from_risks(list(y_comp=rk), cohort=tag, imp_id=1L)$layerA
  e <- e[contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")]
  e[, `:=`(nco="first_incident_joint_pain_baseline_free", n_base=length(base_jp0), nsimul=nsim_sens)]
  nco_rows[[tag]] <- e[, .(cohort, nco, outcome, contrast, n_base, nsimul,
    risk_total_disadvantaged, risk_total_advantaged, rd_total, rr_total)]
  cat("  NCO", tag, "done\n"); flush.console()
  rm(dt, z); invisible(gc())
}
nco_dt <- rbindlist(nco_rows, use.names=TRUE)
write_table_audited(nco_dt, "outputs/tables/stage3_sens_nco.csv", seed=seed0)

audit_write("outputs/audit_logs/stage3_sensitivity_structural.json", list(
  stage="3.3_structural_sensitivities", nsimul=nsim_sens,
  components=c("SHARE4y vs ELSA4y alignment", "CHARLS edu_lvl SES track",
               "time-varying order reversal", "HRS W10-only/W9-backfill/exclude-anomalies",
               "NCO proxy first incident joint pain"),
  note="All outputs aggregate-only; order sensitivity uses imp1; NCO is a proxy because no independent NCO prespecified in Stage 1 mapping."
))
cat("Stage 3.3 structural sensitivities complete.\n")
