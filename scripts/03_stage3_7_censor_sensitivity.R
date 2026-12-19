# Stage 3.7 module 3: explicit gfoRmula censoring model sensitivity for SHARE and ELSA.
source("R/common.R"); source("R/qc_assertions.R")
source("R/engine_stage2.R"); source("R/engine_stage3.R")
rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector=TRUE)
model_rounds <- rounds_json$model_rounds
seed0 <- as.integer(protocol$estimation$seed)
defs <- list(
  elsa = list(file="elsa_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, round=as.integer(model_rounds$elsa)),
  share = list(file="share_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, round=as.integer(model_rounds$share))
)
fit_ipw_sub <- function(d, grp, active, max_k, round, seed) {
  x <- copy(d)
  if (grp == "Q1") x <- x[as.character(wealth_q) == "1"]
  else if (grp == "Q4") x <- x[as.character(wealth_q) == "4"]
  else if (grp == "Female") x <- x[as.character(sex) == "2"]
  else if (grp == "Male") x <- x[as.character(sex) == "1"]
  x <- copy(x); setorder(x, id, k)
  base <- stage2_base_present(x)
  models <- stage2_nice_models(base, active, round, max_k)
  x[, `.stage2_outcome` := as.integer(y_comp)]
  x[, `.stage2_compete` := as.integer(d_death)]
  x[, C := 0L]
  x[, last := k == max(k), by=id]
  # explicit censoring indicator: lost to follow-up before administrative end without event/death
  x[last == TRUE & k < max_k & `.stage2_outcome` == 0L & `.stage2_compete` == 0L, C := 1L]
  xx <- x[, c("id","k", base, active, ".stage2_outcome", ".stage2_compete", "C"), with=FALSE]
  cmod <- as.formula(paste("C ~ factor(k) +", paste(c(base, active, paste0("lag1_", active)), collapse=" + ")))
  fit <- gfoRmula::gformula(
    obs_data=xx, id="id", time_name="k", time_points=as.integer(max_k+1L),
    covnames=active, covtypes=rep("binary",length(active)), covparams=models$covparams,
    basecovs=base, histories=c(gfoRmula::lagged), histvars=list(active),
    outcome_name=".stage2_outcome", outcome_type="survival", ymodel=models$ymodel,
    compevent_name=".stage2_compete", compevent_model=models$dmodel, compevent_cens=FALSE,
    censor_name="C", censor_model=cmod,
    yrestrictions=list(c("k > 0",0)), compevent_restrictions=list(c("k > 0",0)),
    nsimul=1000L, nsamples=0L, seed=as.integer(seed), sim_data_b=FALSE,
    threads=1L, parallel=FALSE, show_progress=FALSE)
  rr <- as.data.table(fit$result)
  rr <- rr[k == max(k)]
  list(ipw=as.numeric(rr[["IP weighted risk"]][1L]), gform=as.numeric(rr[["g-form risk"]][1L]),
       n=nrow(x[k==0L]))
}
rows <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]; dt <- readRDS(file.path("data/02_cdm_person_period", d$file))
  imps <- sort(unique(dt$imp_id))
  # To keep runtime bounded, use all 5 imputations for SHARE and imp1 for ELSA
  if (tag == "elsa") imps <- imps[1L]
  for (imp in imps) {
    dd <- dt[imp_id == imp]
    if (tag == "share" && is.factor(dd$edu_lvl)) {
      lev <- levels(dd$edu_lvl); rare <- intersect(c("95","97"), lev)
      if (length(rare)) dd[, edu_lvl := factor(ifelse(as.character(edu_lvl) %in% rare, "Unknown", as.character(edu_lvl)),
                                              levels=unique(c(setdiff(lev,rare),"Unknown")))]
    }
    for (grp in c("Q1","Q4","Female","Male")) {
      t0 <- proc.time()[3]
      z <- fit_ipw_sub(dd, grp, d$active, d$max_k, d$round,
                       seed0 + 72000L + 31L*imp + match(grp,c("Q1","Q4","Female","Male")) + 100L*match(tag,names(defs)))
      rows[[paste(tag,imp,grp)]] <- data.table(cohort=tag, imp_id=as.integer(imp), group=grp,
        n=z$n, ipw_risk=z$ipw, gform_natural_risk=z$gform)
      cat(sprintf("CENSOR %s imp %d %s n=%d IPW=%.4f gform=%.4f elapsed=%.1fs\n",
                  tag, imp, grp, z$n, z$ipw, z$gform, proc.time()[3]-t0)); flush.console()
    }
    rm(dd); invisible(gc())
  }
  rm(dt); invisible(gc())
}
raw <- rbindlist(rows, use.names=TRUE)
# average across imputations for SHARE, imp1 for ELSA
avg <- raw[, .(n=round(mean(n)), ipw_risk=mean(ipw_risk), gform_natural_risk=mean(gform_natural_risk),
               n_imp=.N), by=.(cohort, group)]
# build gaps for core contrasts using subgroup average risks
gap_rows <- list()
for (tag in unique(avg$cohort)) {
  for (ct in c("Q1_vs_Q4","Female_vs_Male")) {
    gp <- if (ct=="Q1_vs_Q4") c("Q1","Q4") else c("Female","Male")
    dg <- avg[cohort==tag & group==gp[1L]]; ag <- avg[cohort==tag & group==gp[2L]]
    gap_rows[[paste(tag,ct)]] <- data.table(cohort=tag, contrast=ct,
      ipw_gap=100*(dg$ipw_risk - ag$ipw_risk),
      gform_gap=100*(dg$gform_natural_risk - ag$gform_natural_risk),
      ipw_risk_disadv=100*dg$ipw_risk, ipw_risk_adv=100*ag$ipw_risk,
      gform_natural_risk_disadv=100*dg$gform_natural_risk, gform_natural_risk_adv=100*ag$gform_natural_risk)
  }
}
gaps <- rbindlist(gap_rows, use.names=TRUE)
mainA <- fread("outputs/tables/stage3_layerA_ci.csv")[outcome=="y_comp" & metric=="rd_total"]
gaps <- merge(gaps, mainA[, .(cohort, contrast, main_nice_gap=100*point)], by=c("cohort","contrast"), all.x=TRUE)
write_table_audited(raw, "outputs/tables/stage3_7_censor_model_raw.csv", seed=seed0)
write_table_audited(avg, "outputs/tables/stage3_7_censor_model_group_risks.csv", seed=seed0)
write_table_audited(gaps, "outputs/tables/stage3_7_censor_model_gaps.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_7_censor_model.json", list(
  stage="3.7_explicit_censor_model", nsimul=1000L,
  censor_definition="C=1 on the last observed row for individuals lost before administrative max_k without y_comp or death; end-of-study rows C=0",
  censor_model="C ~ factor(k) + baseline covariates + current and lag1 active health nodes",
  note="ELSA imp1 only; SHARE all 5 imputations averaged. IP weighted risk is gfoRmula natural-course IPW estimate; g-form natural risk is the within-fit simulation benchmark."
))
cat("Stage 3.7 censor sensitivity complete.\n")
