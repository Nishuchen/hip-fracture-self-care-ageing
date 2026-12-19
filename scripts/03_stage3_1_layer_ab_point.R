# Stage 3.1: Layer A competing-death decomposition and Layer B intervention decomposition (point estimates).
source("R/common.R")
source("R/qc_assertions.R")
source("R/engine_stage2.R")
source("R/engine_stage3.R")

rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector = TRUE)
model_rounds <- rounds_json$model_rounds
nsim_point <- as.integer(Sys.getenv("STAGE3_NSIM_POINT", unset = as.character(cohorts$stage2$stage3$nsimul_point)))
if (is.na(nsim_point)) nsim_point <- 50000L
seed0 <- as.integer(protocol$estimation$seed)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

defs <- list(
  charls = list(file="charls_pp.rds", active=c("fall_prev","mob_lim","depress_bin"), max_k=4L),
  elsa = list(file="elsa_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L),
  share = list(file="share_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L),
  hrs = list(file="hrs_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L),
  share_4y = list(file="share_4y_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L)
)
only <- Sys.getenv("STAGE3_ONLY", unset="")
if (nzchar(only)) defs <- defs[intersect(names(defs), strsplit(only, ",", fixed=TRUE)[[1]])]

pool_mean <- function(dt, keys) {
  dt <- copy(dt)
  num <- setdiff(names(dt)[vapply(dt, is.numeric, logical(1))], c("imp_id"))
  num <- setdiff(num, keys)
  dt[, c(lapply(.SD, function(z) mean(z, na.rm=TRUE))), by = keys, .SDcols = num]
}

for (tag in names(defs)) {
  d <- defs[[tag]]
  rr <- as.integer(model_rounds[[tag]])
  cat("\n=== Stage 3.1 point:", tag, "model round", rr, "nsim", nsim_point, "===\n")
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))
  imps <- sort(unique(dt$imp_id))
  allA <- list(); allB <- list(); allR <- list()
  for (imp in imps) {
    t0 <- proc.time()[3]
    di <- dt[imp_id == imp]
    specs <- stage3_strategy_specs(di, d$active)
    sbase <- seed0 + 1000L * match(tag, names(defs)) + 50L * as.integer(imp)
    pfit <- stage3_fit(di, d$active, d$max_k, rr, outcome="y_comp", compevent_cens=FALSE,
                       specs=specs, nsimul=nsim_point, seed=sbase + 1L, sim_data_b=TRUE)
    hfit <- stage3_fit(di, d$active, d$max_k, rr, outcome="y_hipfx", compevent_cens=FALSE,
                       specs=NULL, nsimul=nsim_point, seed=sbase + 2L, sim_data_b=TRUE)
    rk_comp <- stage3_group_risk_table(pfit$sims, d$max_k, outcome="y_comp")
    rk_hip <- stage3_group_risk_table(hfit$sims, d$max_k, outcome="y_hipfx")
    rk_comp[, cohort := tag]; rk_hip[, cohort := tag]
    est <- stage3_estimands_from_risks(list(y_comp=rk_comp, y_hipfx=rk_hip), cohort=tag, imp_id=imp)
    allA[[as.character(imp)]] <- est$layerA
    allB[[as.character(imp)]] <- est$layerB
    allR[[as.character(imp)]] <- rbindlist(list(rk_comp, rk_hip), use.names=TRUE)
    cat(sprintf("  imp %s elapsed %.1fs | LayerA max RD total=%.3f | LayerB strategies=%d\n",
                imp, proc.time()[3]-t0,
                max(abs(est$layerA[outcome=="y_comp"]$rd_total)),
                uniqueN(est$layerB$strategy)))
    flush.console(); invisible(gc())
  }
  A <- rbindlist(allA, use.names=TRUE)
  B <- rbindlist(allB, use.names=TRUE)
  R <- rbindlist(allR, use.names=TRUE)
  saveRDS(list(cohort=tag, model_round=rr, nsim=nsim_point, n_imp=length(imps),
               layerA=A, layerB=B, risk=R),
          file.path("outputs/tables", paste0("stage3_point_imp_", tag, ".rds")))
  Am <- pool_mean(A, c("cohort","outcome","contrast"))
  Bm <- pool_mean(B, c("cohort","contrast","strategy"))
  Am[, `:=`(n_imp = length(imps), model_round = rr, nsimul = nsim_point)]
  Bm[, `:=`(n_imp = length(imps), model_round = rr, nsimul = nsim_point)]
  write_table_audited(Am, file.path("outputs/tables", paste0("stage3_layerA_", tag, ".csv")), seed=seed0)
  write_table_audited(Bm, file.path("outputs/tables", paste0("stage3_layerB_", tag, ".csv")), seed=seed0)
  # cohort-specific risk component table (imputation-averaged)
  Rm <- R[, c(lapply(.SD, function(z) if (is.numeric(z)) mean(z, na.rm=TRUE) else z[1])),
          by = .(outcome, strategy, contrast, group)]
  Rm[, cohort := tag]
  write_table_audited(Rm, file.path("outputs/tables", paste0("stage3_risk_components_", tag, ".csv")), seed=seed0)
  rm(dt); invisible(gc())
}
cat("Stage 3.1 point estimation complete.\n")
