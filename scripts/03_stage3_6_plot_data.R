# Stage 3.6: assemble figure-specific point/CI support tables from existing outputs
# (no bootstrap reruns; only re-aggregation of existing replicate tables).
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
source("R/common.R"); source("R/qc_assertions.R")
seed0 <- 20261217L
tags <- c("charls","elsa","share","hrs","share_4y")
ct_core <- c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")
L <- fread("outputs/tables/stage3_5_layerB_all_ci_long.csv")
# M2 incremental reduction = gap_after(M1_stoch) - gap_after(M2_stoch); CI from existing replicates
m2_rows <- list()
for (tag in tags) {
  bfs <- list.files("outputs/tables", pattern=paste0("^stage3_bootstrap_",tag,"_imp[0-9]+\\.rds$"), full.names=TRUE)
  bl <- list()
  for (f in bfs) {
    z <- readRDS(f)$layerB
    z <- z[strategy %in% c("M1_stoch","M2_stoch") & contrast %in% ct_core,
           .(cohort, imp_id, replicate_id, contrast, strategy, gap_after)]
    bl[[as.character(unique(z$imp_id)[1])]] <- z
  }
  b <- rbindlist(bl, use.names=TRUE, fill=TRUE)
  if (tag == "charls") {
    for (ct in ct_core) m2_rows[[paste(tag,ct)]] <- data.table(
      cohort=tag, contrast=ct, m2_incremental=0, m2_lo=0, m2_hi=0, m2_note="MVPA NA")
  } else {
    w <- dcast(b, cohort+imp_id+replicate_id+contrast ~ strategy, value.var="gap_after")
    w[, delta_m2 := M1_stoch - M2_stoch]
    for (ct in ct_core) {
      z <- w[contrast == ct]
      q <- as.numeric(stats::quantile(z$delta_m2, c(.025,.975), na.rm=TRUE, names=FALSE))
      pt <- L[cohort==tag & contrast==ct & strategy=="M1_stoch" & metric=="gap_after"]$point -
            L[cohort==tag & contrast==ct & strategy=="M2_stoch" & metric=="gap_after"]$point
      m2_rows[[paste(tag,ct)]] <- data.table(cohort=tag, contrast=ct,
        m2_incremental=pt, m2_lo=q[1], m2_hi=q[2], m2_note="")
    }
  }
}
m2d <- rbindlist(m2_rows, use.names=TRUE)
# observed, M1 reduction, residual from existing long CI
getv <- function(tag,ct,st) L[cohort==tag & contrast==ct & strategy==st]
wrows <- list()
for (tag in tags) for (ct in ct_core) {
  obs <- getv(tag,ct,"M1_stoch")[metric=="gap_natural"]
  red1 <- getv(tag,ct,"M1_stoch")[metric=="delta_rd"]
  res <- getv(tag,ct,"M2_stoch")[metric=="gap_after"]
  mm <- m2d[cohort==tag & contrast==ct]
  # if CHARLS M2 row copied, exists; verify
  wrows[[paste(tag,ct)]] <- data.table(
    cohort=tag, contrast=ct,
    observed=obs$point, obs_lo=obs$lo_percentile, obs_hi=obs$hi_percentile,
    m1_reduction=red1$point, m1_lo=red1$lo_percentile, m1_hi=red1$hi_percentile,
    m2_incremental=mm$m2_incremental, m2_lo=mm$m2_lo, m2_hi=mm$m2_hi,
    residual=res$point, res_lo=res$lo_percentile, res_hi=res$hi_percentile,
    m2_note=mm$m2_note,
    pct_reduced_total=ifelse(abs(obs$point)>1e-12, 100*(obs$point - res$point)/obs$point, NA_real_),
    pct_residual=ifelse(abs(obs$point)>1e-12, 100*res$point/obs$point, NA_real_)
  )
}
W <- rbindlist(wrows, use.names=TRUE)
write_table_audited(W, "outputs/tables/stage3_6_waterfall_data.csv", seed=seed0)

# NCO approximate Poisson CI for Figure 4 butterfly (NCO RR for FemaleQ1 vs MaleQ4 across four main cohorts)
nco <- fread("outputs/tables/stage3_5_nco_rebuilt.csv")[contrast=="FemaleQ1_vs_MaleQ4"]
nco[, alpha_share := risk_total_disadvantaged/(risk_total_disadvantaged + risk_total_advantaged)]
nco[, e_d := n_event * alpha_share]
nco[, e_a := n_event * (1 - alpha_share)]
nco[, se_log := sqrt(1/pmax(e_d,0.5) + 1/pmax(e_a,0.5))]
nco[, `:=`(rr_lo = exp(log(rr_total) - 1.96*se_log), rr_hi = exp(log(rr_total) + 1.96*se_log))]
nco[, ci_method := "approximate Poisson SE from simulation RR and observed total events (illustrative)"]
write_table_audited(nco[, .(cohort, outcome="nco", contrast, n_base, n_event, n_imp,
  risk_disadv=risk_total_disadvantaged, risk_adv=risk_total_advantaged,
  rr=rr_total, rr_lo, rr_hi, ci_method)], "outputs/tables/stage3_6_nco_rr_ci.csv", seed=seed0)
cat("Stage 3.6 plot data written: waterfall rows", nrow(W), "NCO rows", nrow(nco), "\n")
