# Stage 3.7 module 3: age-standardized Layer A/M2_stoch point estimates and
# wave-by-wave differential attrition table (no bootstrap).
source("R/common.R"); source("R/qc_assertions.R")
source("R/engine_stage2.R"); source("R/engine_stage3.R"); source("R/stage3_fast_patch.R")
rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector=TRUE)
model_rounds <- rounds_json$model_rounds
seed0 <- as.integer(protocol$estimation$seed)
defs <- list(
  charls = list(file="charls_pp.rds", active=c("fall_prev","mob_lim","depress_bin"), max_k=4L, waves=1:5),
  elsa = list(file="elsa_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, waves=4:6),
  share = list(file="share_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, waves=4:8),
  hrs = list(file="hrs_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, waves=10:14),
  share_4y = list(file="share_4y_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, waves=4:6)
)

# ---- 1. wave-by-wave attrition by Sex x Wealth cross strata ----
att_rows <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))[imp_id==1L]
  b0 <- dt[k==0L, .(id, sex=as.character(sex), wealth_q=as.character(wealth_q))]
  b0[, group := fifelse(sex=="2" & wealth_q=="1", "Female_Q1",
                fifelse(sex=="2" & wealth_q=="4", "Female_Q4",
                fifelse(sex=="1" & wealth_q=="1", "Male_Q1",
                fifelse(sex=="1" & wealth_q=="4", "Male_Q4", NA_character_))))]
  b0 <- b0[!is.na(group)]
  for (kk in seq_len(d$max_k)) { # wave k >=1
    prev <- dt[k==(kk-1L), .(id, prev_comp=y_comp, prev_death=d_death)]
    prev <- merge(prev, b0[,.(id,group)], by="id", all.x=FALSE)
    prev_atrisk <- prev[prev_comp==0L & prev_death==0L]
    obs <- unique(dt[k==kk, id])
    prev_atrisk[, observed := id %in% obs]
    z <- prev_atrisk[, .(n_at_risk=.N, n_observed_wave=sum(observed),
      n_attrition=sum(!observed)), by=group]
    z[, `:=`(cohort=tag, k=as.integer(kk), wave_label=paste0("W", d$waves[kk]),
             attrition_pct=100*n_attrition/n_at_risk)]
    att_rows[[paste(tag,kk)]] <- z
  }
}
att <- rbindlist(att_rows, use.names=TRUE)
att[, group := factor(group, levels=c("Female_Q1","Female_Q4","Male_Q1","Male_Q4"))]
setorder(att, cohort, group, k)
write_table_audited(att, "outputs/tables/stage3_7_attrition_wave_by_group.csv", seed=seed0)

# ---- 2. age-standardized point estimates ----
# helper to compute standardized group risk from one simulated dataset
std_group_risk <- function(sim, max_k, ids, weights, bands) {
  s <- copy(sim)[k <= max_k]; setorder(s, id, k)
  s[, `:=`(p_tot=pmin(1,pmax(0,Py+Pd)), p_y=pmin(1,pmax(0,Py)))]
  s[, prior_tot := shift(cumprod(1-p_tot), fill=1), by=id]
  z <- s[, .(risk=sum(prior_tot*Py), death=sum(prior_tot*Pd), direct=1-prod(1-p_y)), by=id]
  b <- unique(sim[k==0L, .(id, age_base)], by="id")
  z <- merge(z, b, by="id", all.x=FALSE)
  z <- z[id %in% ids]
  z[, band := cut(age_base, breaks=c(64.999,70,75,80,Inf), labels=bands, right=FALSE)]
  agg <- z[, .(risk=mean(risk,na.rm=TRUE), direct=mean(direct,na.rm=TRUE), death=mean(death,na.rm=TRUE), n=.N), by=band]
  # cohort overall age weights supplied as named numeric vector
  w <- weights[as.character(agg$band)]
  list(risk=sum(w*agg$risk, na.rm=TRUE), direct=sum(w*agg$direct, na.rm=TRUE),
       death=sum(w*agg$death, na.rm=TRUE), n=sum(agg$n))
}
age_rows <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]; rr <- as.integer(model_rounds[[tag]])
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))
  imps <- sort(unique(dt$imp_id))
  per_imp <- list()
  for (imp in imps) {
    dd <- dt[imp_id==imp]
    specs_all <- stage3_strategy_specs(dd, d$active, contrasts=c("Q1_vs_Q4","Female_vs_Male"))
    # CHARLS has no active MVPA; use M1_stoch as the no-MVPA-equivalent maximum stochastic strategy
    pat_st <- if ("Q1_vs_Q4__M2_stoch" %in% names(specs_all)) "__M2_stoch$" else "__M1_stoch$"
    specs <- specs_all[grepl(pat_st, names(specs_all))]
    fit <- stage3_fit(dd, d$active, d$max_k, rr, "y_comp", FALSE, specs=specs,
                      nsimul=20000L, seed=seed0 + 88000L + 37L*imp + 11L*match(tag,names(defs)),
                      sim_data_b=TRUE)
    # overall cohort age distribution weights from natural simulated baseline
    bnat <- unique(fit$sims[[1L]][k==0L, .(id, age_base, sex, wealth_q)], by="id")
    bands <- c("65-69","70-74","75-79","80+")
    bnat[, band := cut(age_base, breaks=c(64.999,70,75,80,Inf), labels=bands, right=FALSE)]
    wt <- prop.table(table(bnat$band)); names(wt) <- levels(bnat$band)
    # natural group standardized risks
    get_ids <- function(sim, grp) {
      b <- unique(sim[k==0L, .(id, sex=as.character(sex), wealth_q=as.character(wealth_q))], by="id")
      ids <- switch(grp,
        Q1=b[wealth_q=="1", id], Q4=b[wealth_q=="4", id],
        Female=b[sex=="2", id], Male=b[sex=="1", id])
      ids
    }
    nat <- fit$sims[[1L]]
    rQ1 <- std_group_risk(nat, d$max_k, get_ids(nat,"Q1"), wt, bands)
    rQ4 <- std_group_risk(nat, d$max_k, get_ids(nat,"Q4"), wt, bands)
    rF <- std_group_risk(nat, d$max_k, get_ids(nat,"Female"), wt, bands)
    rM <- std_group_risk(nat, d$max_k, get_ids(nat,"Male"), wt, bands)
    rS_Q <- std_group_risk(fit$sims[[2L]], d$max_k, get_ids(fit$sims[[2L]],"Q1"), wt, bands)
    rS_F <- std_group_risk(fit$sims[[3L]], d$max_k, get_ids(fit$sims[[3L]],"Female"), wt, bands)
    per_imp[[as.character(imp)]] <- rbindlist(list(
      data.table(cohort=tag, imp_id=imp, contrast="Q1_vs_Q4",
        rd_total_std=rQ1$risk-rQ4$risk, rd_direct_std=rQ1$direct-rQ4$direct,
        m2_gap_std=rS_Q$risk-rQ4$risk),
      data.table(cohort=tag, imp_id=imp, contrast="Female_vs_Male",
        rd_total_std=rF$risk-rM$risk, rd_direct_std=rF$direct-rM$direct,
        m2_gap_std=rS_F$risk-rM$risk)
    ))
    cat(sprintf("AGE STD %s imp %d done\n", tag, imp)); flush.console()
    rm(dd, fit); invisible(gc())
  }
  pm <- rbindlist(per_imp, use.names=TRUE)[, .(rd_total_std=mean(rd_total_std), rd_direct_std=mean(rd_direct_std),
                                               m2_gap_std=mean(m2_gap_std), n_imp=.N), by=.(cohort,contrast)]
  la <- fread("outputs/tables/stage3_layerA_ci.csv")[outcome=="y_comp" & cohort==tag]
  lb <- fread("outputs/tables/stage3_5_layerB_all_ci_long.csv")[cohort==tag & strategy=="M2_stoch" & metric=="gap_after"]
  for (ii in seq_len(nrow(pm))) {
    ct <- pm$contrast[ii]
    mt <- la[contrast==ct & metric=="rd_total"]$point
    md <- la[contrast==ct & metric=="rd_direct"]$point
    mm <- lb[contrast==ct]$point
    age_rows[[paste(tag,ct)]] <- data.table(
      cohort=tag, contrast=ct,
      metric=c("Layer A total RD","Layer A direct RD","M2_stoch residual gap"),
      main_point_pp=100*c(mt,md,mm),
      age_standardized_pp=100*c(pm$rd_total_std[ii], pm$rd_direct_std[ii], pm$m2_gap_std[ii]),
      diff_pp=100*c(pm$rd_total_std[ii]-mt, pm$rd_direct_std[ii]-md, pm$m2_gap_std[ii]-mm)
    )
  }
  rm(dt); invisible(gc())
}
age_std <- rbindlist(age_rows, use.names=TRUE)
write_table_audited(age_std, "outputs/tables/stage3_7_age_standardized.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_7_age_attrition.json", list(
  stage="3.7_age_standardization_and_attrition", nsim_age=20000L,
  age_bands=c("65-69","70-74","75-79","80+"),
  note="Age-standardized subgroup risks post-stratified to each cohort's overall age-band distribution from natural simulated baseline; attrition computed from Stage 2 CDM imp1 presence/absence by wave among event-free survivors."
))
cat("Stage 3.7 age standardization and attrition table complete.\n")
