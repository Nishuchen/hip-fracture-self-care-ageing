# Stage 3.7 shared helpers: combined targeted stoch + universal strategies in one g-formula fit.
s37_group_risk_table <- function(sims, max_k) {
  grp_defs <- list(
    Q1 = function(b) stage3_target_mask(b, "Q1_vs_Q4"),
    Q4 = function(b) stage3_adv_mask(b, "Q1_vs_Q4"),
    Male = function(b) stage3_adv_mask(b, "Female_vs_Male"),
    Female = function(b) stage3_target_mask(b, "Female_vs_Male"),
    Female_Q1 = function(b) stage3_target_mask(b, "FemaleQ1_vs_MaleQ4"),
    Male_Q4 = function(b) stage3_adv_mask(b, "FemaleQ1_vs_MaleQ4"),
    Male_Q1 = function(b) stage3_target_mask(b, "MaleQ1_vs_MaleQ4")
  )
  get_id_risk <- function(sim) {
    s <- sim[k <= max_k]
    if (!nrow(s)) return(data.table::data.table(id=character(), risk=numeric(), direct=numeric(), death=numeric()))
    data.table::setorder(s, id, k)
    s[, `:=`(p_tot=pmin(1,pmax(0,Py+Pd)), p_y=pmin(1,pmax(0,Py)))]
    s[, prior_tot := data.table::shift(cumprod(1-p_tot), fill=1), by=id]
    s[, .(risk=sum(prior_tot*Py), death=sum(prior_tot*Pd), direct=1-prod(1-p_y)), by=id]
  }
  out <- list()
  for (nm in names(sims)) {
    sim <- sims[[nm]]
    b <- unique(sim[k == 0L, .(id, sex, wealth_q)], by="id")
    z <- get_id_risk(sim)
    for (gn in names(grp_defs)) {
      ids <- b[grp_defs[[gn]](b), id]
      zz <- z[match(ids, z$id)]
      out[[paste(nm, gn)]] <- data.table::data.table(
        strategy=nm, group=gn, risk=mean(zz$risk, na.rm=TRUE),
        direct=mean(zz$direct, na.rm=TRUE), death=mean(zz$death, na.rm=TRUE), n_ids=length(ids))
    }
  }
  data.table::rbindlist(out, use.names=TRUE)
}

s37_fit_all <- function(dt, active_nodes, max_k, round, outcome="y_comp",
                        nsimul=10000L, seed=1L, contrasts=c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")) {
  # targeted M1/M2 stochastic only
  all_specs <- stage3_strategy_specs(dt, active_nodes, contrasts=contrasts)
  st_specs <- all_specs[grepl("__(M1_stoch|M2_stoch)$", names(all_specs))]
  # universal specs (M1 universal + M2 universal for enhanced)
  un_specs <- s37_universal_specs(active_nodes)
  specs <- c(st_specs, un_specs)
  fit <- stage3_fit(dt, active_nodes, max_k, round, outcome=outcome, compevent_cens=FALSE,
                    specs=specs, nsimul=nsimul, seed=seed, sim_data_b=TRUE)
  risks <- s37_group_risk_table(fit$sims, max_k)
  cg <- stage3_contrast_groups()[contrast %in% contrasts]
  core3 <- contrasts
  # Layer A natural total/direct for this outcome
  la <- list()
  nat <- risks[strategy=="Natural"]
  for (ii in seq_len(nrow(cg))) {
    ct <- cg$contrast[ii]; dg <- cg$dis_group[ii]; ag <- cg$adv_group[ii]
    rd <- nat[group==dg]; ra <- nat[group==ag]
    la[[ct]] <- data.table::data.table(
      outcome=outcome, contrast=ct,
      risk_total_disadvantaged=rd$risk, risk_total_advantaged=ra$risk,
      rd_total=rd$risk-ra$risk, rr_total=rd$risk/ra$risk,
      risk_direct_disadvantaged=rd$direct, risk_direct_advantaged=ra$direct,
      rd_direct=rd$direct-ra$direct, rr_direct=rd$direct/ra$direct,
      rd_survival_selection=(rd$risk-ra$risk)-(rd$direct-ra$direct),
      rr_survival_selection=(rd$risk/ra$risk)-(rd$direct/ra$direct),
      death_cif_disadvantaged=if (outcome=="y_comp") rd$death else NA_real_,
      death_cif_advantaged=if (outcome=="y_comp") ra$death else NA_real_,
      death_cif_rd=if (outcome=="y_comp") rd$death-ra$death else NA_real_,
      death_cif_rr=if (outcome=="y_comp") rd$death/ra$death else NA_real_)
  }
  la <- data.table::rbindlist(la, use.names=TRUE)
  # Layer B main: M1/M2 stoch
  lb <- list()
  for (ii in seq_len(nrow(cg))) {
    ct <- cg$contrast[ii]; dg <- cg$dis_group[ii]; ag <- cg$adv_group[ii]
    rd <- nat[group==dg]; ra <- nat[group==ag]; gap0 <- rd$risk-ra$risk
    for (kd in c("M1_stoch","M2_stoch")) {
      lab <- paste0(ct,"__",kd)
      if (!lab %in% risks$strategy) next
      rt <- risks[strategy==lab & group==dg]
      gap1 <- rt$risk - ra$risk
      lb[[paste(ct,kd)]] <- data.table::data.table(
        outcome=outcome, contrast=ct, strategy=kd,
        risk_advantaged_natural=ra$risk, risk_disadvantaged_natural=rd$risk,
        gap_natural=gap0, gap_after=gap1, rd_after=gap1,
        risk_disadvantaged_after=rt$risk, rr_after=rt$risk/ra$risk,
        disparity_reduced_pct=ifelse(abs(gap0)>1e-12,100*(gap0-gap1)/gap0,NA_real_),
        residual_disparity=gap1,
        residual_pct=ifelse(abs(gap0)>1e-12,100*gap1/gap0,NA_real_))
    }
  }
  lb <- data.table::rbindlist(lb, use.names=TRUE)
  # Layer B universal
  lu <- list()
  for (ii in seq_len(nrow(cg))) {
    ct <- cg$contrast[ii]; dg <- cg$dis_group[ii]; ag <- cg$adv_group[ii]
    gap0 <- nat[group==dg]$risk - nat[group==ag]$risk
    for (st in c("M1_clin_universal","M2_clin_universal")) {
      if (!st %in% risks$strategy) next
      rd <- risks[strategy==st & group==dg]; ra <- risks[strategy==st & group==ag]
      gapu <- rd$risk - ra$risk
      lu[[paste(ct,st)]] <- data.table::data.table(
        outcome=outcome, contrast=ct, strategy=st,
        risk_disadvantaged_natural=nat[group==dg]$risk,
        risk_advantaged_natural=nat[group==ag]$risk,
        gap_natural=gap0, risk_disadvantaged_universal=rd$risk,
        risk_advantaged_universal=ra$risk, gap_universal=gapu,
        gap_change=gapu-gap0, gap_reduction=gap0-gapu,
        gap_change_pct=ifelse(abs(gap0)>1e-12,100*(gapu-gap0)/gap0,NA_real_))
    }
  }
  lu <- data.table::rbindlist(lu, use.names=TRUE)
  list(layerA=la, layerB_main=lb, layerB_universal=lu, specs=specs, risks=risks)
}

s37_universal_specs <- function(active_nodes) {
  enhanced <- "mvpa" %in% active_nodes
  s1 <- list(M1_clin_universal = list(
    label="M1_clin_universal", contrast="Universal", kind="M1_clin_universal",
    intvars=c("fall_prev","depress_bin"),
    interventions=list(list(s35_make_fall_thin_all("fall_prev")), list(s35_make_set_all("depress_bin",0L)))))
  if (enhanced) s1$M2_clin_universal <- list(
    label="M2_clin_universal", contrast="Universal", kind="M2_clin_universal",
    intvars=c("fall_prev","depress_bin","mvpa"),
    interventions=list(list(s35_make_fall_thin_all("fall_prev")), list(s35_make_set_all("depress_bin",0L)), list(s35_make_set_all("mvpa",1L))))
  s1
}

s37_bootstrap_one <- function(j, panel, active_nodes, max_k, round, outcome, cohort, imp_id,
                              nsimul, seed, key, folder, contrasts=c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")) {
  data.table::setDTthreads(1L)
  t0 <- proc.time()[3]
  set.seed(as.integer(seed)+as.integer(j), kind="L'Ecuyer-CMRG")
  ids <- sort(unique(panel$id))
  draw <- sample(ids, length(ids), replace=TRUE)
  boot <- stage3_resample_panel(panel, clusters=FALSE, draw=draw)
  z <- s37_fit_all(boot, active_nodes, max_k, round, outcome=outcome,
                   nsimul=as.integer(nsimul), seed=as.integer(seed)+1000000L+as.integer(j), contrasts=contrasts)
  z$layerA[, replicate_id := as.integer(j)]
  z$layerB_main[, replicate_id := as.integer(j)]
  z$layerB_universal[, replicate_id := as.integer(j)]
  rec <- list(key=key, cohort=cohort, imp_id=as.integer(imp_id), outcome=outcome,
              replicate_id=as.integer(j), worker=Sys.getpid(), elapsed=proc.time()[3]-t0,
              layerA=z$layerA, layerB_main=z$layerB_main, layerB_universal=z$layerB_universal)
  atomic_file(file.path(folder, sprintf("rep_%04d.rds", as.integer(j))),
              function(p) saveRDS(rec, p))
  invisible(TRUE)
}

s37_bootstrap_read <- function(j, key, cohort, imp_id, outcome, folder) {
  f <- file.path(folder, sprintf("rep_%04d.rds", as.integer(j)))
  if (!file.exists(f)) return(NULL)
  rec <- tryCatch(readRDS(f), error=function(e) NULL)
  if (!is.list(rec) || !identical(rec$key,key) || !identical(rec$cohort,cohort) ||
      !identical(as.integer(rec$imp_id),as.integer(imp_id)) || !identical(rec$outcome,outcome) ||
      !identical(as.integer(rec$replicate_id),as.integer(j)) ||
      !is.data.frame(rec$layerA) || !is.data.frame(rec$layerB_main) || !is.data.frame(rec$layerB_universal)) return(NULL)
  rec
}
