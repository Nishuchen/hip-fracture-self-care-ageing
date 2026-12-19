# Stage 3.5: gfoRmulaICE triangulation across all imputations for CHARLS and SHARE.
source("R/common.R"); source("R/qc_assertions.R"); source("R/engine_stage2.R")
rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector = TRUE)
model_rounds <- rounds_json$model_rounds
seed0 <- as.integer(protocol$estimation$seed)
defs <- list(
  charls = list(file="charls_pp.rds", active=c("fall_prev","mob_lim","depress_bin"), max_k=4L),
  elsa = list(file="elsa_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L),
  share = list(file="share_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L),
  hrs = list(file="hrs_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L),
  share_4y = list(file="share_4y_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L)
)
run_ice_subgroup <- function(d, group_label, active, max_k, seed) {
  b0 <- d[k == 0L]
  if (group_label %in% c("Q1","Q4")) {
    w <- as.integer(as.character(b0$wealth_q)); ids <- b0[if (group_label=="Q1") w==1L else w==4L, id]
  } else {
    s <- as.integer(as.character(b0$sex)); ids <- b0[if (group_label=="Female") s==2L else s==1L, id]
  }
  x <- copy(d[id %in% ids]); setorder(x, id, k)
  for (v in intersect(c("sex","urban_rural","edu_lvl","marital_grp","wealth_q","bmi_base_grp","comorb_base"), names(x))) {
    if (is.factor(x[[v]])) x[, (v) := as.integer(as.factor(get(v)))]
  }
  x[, `:=`(y_comp_work = as.integer(y_comp * (1L - d_death)), d_death_work = as.integer(d_death))]
  fml <- as.formula(paste("y_comp_work ~ age_base + sex + urban_rural + edu_lvl + marital_grp + wealth_q + grip_base_z + bmi_base_grp + comorb_base +",
                          paste(active, collapse=" + ")))
  dx <- as.data.frame(x)
  if ("mvpa" %in% active) {
    fit <- gfoRmulaICE::ice(data=dx, time_points=as.integer(max_k+1L), id="id", time_name="k",
      outcome_name="y_comp_work", compevent_name="d_death_work", comp_effect=1,
      outcome_model=fml, competing_model=fml, ref_idx=0,
      estimator=gfoRmulaICE::pool(hazard=FALSE), int_descript=c("M2_ceiling"),
      intervention1.depress_bin=list(gfoRmulaICE::static(0)),
      intervention1.mvpa=list(gfoRmulaICE::static(1)),
      nsamples=0L, seed=as.integer(seed), verbose=FALSE)
  } else {
    fit <- gfoRmulaICE::ice(data=dx, time_points=as.integer(max_k+1L), id="id", time_name="k",
      outcome_name="y_comp_work", compevent_name="d_death_work", comp_effect=1,
      outcome_model=fml, competing_model=fml, ref_idx=0,
      estimator=gfoRmulaICE::pool(hazard=FALSE), int_descript=c("M2_ceiling"),
      intervention1.depress_bin=list(gfoRmulaICE::static(0)),
      nsamples=0L, seed=as.integer(seed), verbose=FALSE)
  }
  sm <- as.data.frame(summary(fit)); rn <- rownames(sm)
  risk_col <- if ("Classical Pooled ICE" %in% names(sm)) "Classical Pooled ICE" else grep("ICE", names(sm), value=TRUE)[1]
  nat_row <- grep("^Natural Course", rn); int_row <- grep("M2_ceiling", rn)
  stopifnot(length(nat_row)==1L, length(int_row)==1L)
  list(group=group_label, n=uniqueN(x$id),
       risk_natural=as.numeric(sm[[risk_col]][nat_row]),
       risk_ceiling=as.numeric(sm[[risk_col]][int_row]))
}
by_imp_rows <- list(); mean_rows <- list(); errs <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]; rr <- as.integer(model_rounds[[tag]])
  dt_all <- readRDS(file.path("data/02_cdm_person_period", d$file))
  imps <- sort(unique(dt_all$imp_id))
  pt <- readRDS(file.path("outputs/tables", paste0("stage3_point_imp_", tag, ".rds")))
  for (imp in imps) {
    dt <- dt_all[imp_id == imp]
    cat("ICE MI", tag, "imp", imp, "\n")
    ice_res <- list()
    for (g in c("Q1","Q4","Female","Male")) {
      t0 <- proc.time()[3]
      z <- tryCatch(run_ice_subgroup(dt, g, d$active, d$max_k,
          seed0 + 900L + match(g,c("Q1","Q4","Female","Male")) + 100L*match(tag,names(defs)) + 7L*imp),
        error=function(e){ errs[[paste(tag,imp,g)]] <<- data.table(cohort=tag, imp_id=imp, group=g, error=conditionMessage(e)); NULL })
      if (!is.null(z)) { ice_res[[g]] <- z
        cat(sprintf("  ICE %s imp %s n=%d nat=%.4f ceil=%.4f elapsed=%.1fs\n", g, imp, z$n, z$risk_natural, z$risk_ceiling, proc.time()[3]-t0)); flush.console()
      } else cat("  ICE FAILED", tag, imp, g, "\n")
    }
    for (ct in c("Q1_vs_Q4","Female_vs_Male")) {
      gp <- if (ct=="Q1_vs_Q4") c("Q1","Q4") else c("Female","Male")
      if (!all(gp %in% names(ice_res))) next
      rd <- ice_res[[gp[1L]]]; ra <- ice_res[[gp[2L]]]
      ice_nat <- rd$risk_natural - ra$risk_natural
      ice_after <- rd$risk_ceiling - ra$risk_natural
      niceA <- pt$layerA[outcome=="y_comp" & contrast==ct & imp_id==imp][1L]
      niceB <- pt$layerB[contrast==ct & strategy=="M2_ceiling" & imp_id==imp][1L]
      by_imp_rows[[paste(tag,imp,ct)]] <- data.table(
        cohort=tag, imp_id=as.integer(imp), contrast=ct,
        n_q1=ice_res[[gp[1L]]]$n, n_adv=ice_res[[gp[2L]]]$n,
        natural_ice_disadv=rd$risk_natural, natural_ice_adv=ra$risk_natural,
        ceiling_ice_disadv=rd$risk_ceiling,
        gap_natural=ice_nat, gap_after_ceiling=ice_after,
        nice_gap_natural=niceA$rd_total, nice_gap_after_ceiling=niceB$gap_after,
        direction_natural_same=sign(ice_nat)==sign(niceA$rd_total),
        direction_ceiling_same=sign(ice_after)==sign(niceB$gap_after))
    }
    rm(dt); invisible(gc())
  }
  rm(dt_all); invisible(gc())
}
by_imp <- rbindlist(by_imp_rows, use.names=TRUE)
write_table_audited(by_imp, "outputs/tables/stage3_5_triangulation_mi_by_imp.csv", seed=seed0)
mean_tab <- by_imp[, .(
  n_imp=.N,
  gap_natural=mean(gap_natural, na.rm=TRUE),
  gap_natural_sd=sd(gap_natural, na.rm=TRUE),
  gap_natural_min=min(gap_natural, na.rm=TRUE),
  gap_natural_max=max(gap_natural, na.rm=TRUE),
  gap_after_ceiling=mean(gap_after_ceiling, na.rm=TRUE),
  gap_after_ceiling_sd=sd(gap_after_ceiling, na.rm=TRUE),
  gap_after_ceiling_min=min(gap_after_ceiling, na.rm=TRUE),
  gap_after_ceiling_max=max(gap_after_ceiling, na.rm=TRUE),
  nice_gap_natural=mean(nice_gap_natural, na.rm=TRUE),
  nice_gap_after_ceiling=mean(nice_gap_after_ceiling, na.rm=TRUE),
  direction_natural_same_all=all(direction_natural_same, na.rm=TRUE),
  direction_ceiling_same_all=all(direction_ceiling_same, na.rm=TRUE)
), by=.(cohort, contrast)]
mean_tab[, `:=`(diff_natural_ice_minus_nice=gap_natural - nice_gap_natural,
                diff_ceiling_ice_minus_nice=gap_after_ceiling - nice_gap_after_ceiling,
                n_imp_charls_share=ifelse(cohort %in% c("charls","share"), 5L, 1L))]
write_table_audited(mean_tab, "outputs/tables/stage3_5_triangulation_mi.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_5_triangulation_mi.json", list(
  stage="3.5_triangulation_MI", cohorts="charls/share all m=1..5; elsa/hrs/share_4y imp1",
  n_by_imp_rows=nrow(by_imp), mean_rows=nrow(mean_tab),
  errors=if (length(errs)) rbindlist(errs, fill=TRUE) else list(),
  note="gfoRmulaICE classical pooled ICE subgroup risks; M2_ceiling static depress=0 (+mvpa=1 for enhanced); averages over imputations and compares with NICE point estimates averaged across same imputations."
))
cat("Stage 3.5 MI triangulation complete.\n")
