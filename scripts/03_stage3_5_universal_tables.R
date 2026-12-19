# Stage 3.5: pool B2_universal point/bootstrap and build final universal table.
source("R/common.R"); source("R/qc_assertions.R")
seed0 <- as.integer(protocol$estimation$seed)
tags <- c("charls","elsa","share","hrs","share_4y")
ci_from_imp <- function(point_dt, boot_dt, keys, metrics) {
  out <- list(); group_dt <- unique(point_dt[, ..keys])
  for (ri in seq_len(nrow(group_dt))) {
    keyrow <- group_dt[ri]
    cond_pt <- rep(TRUE,nrow(point_dt)); cond_bt <- rep(TRUE,nrow(boot_dt))
    for (k in keys) { cond_pt <- cond_pt & as.character(point_dt[[k]])==as.character(keyrow[[k]]);
      cond_bt <- cond_bt & as.character(boot_dt[[k]])==as.character(keyrow[[k]]) }
    ptx <- point_dt[cond_pt]; btx <- boot_dt[cond_bt]
    for (m in metrics) {
      if (!m %in% names(point_dt) || !m %in% names(boot_dt)) next
      pv <- as.numeric(ptx[[m]]); bv <- as.numeric(btx[[m]])
      if (all(is.na(pv)) && all(is.na(bv))) next
      point <- mean(pv, na.rm=TRUE); bv_ok <- bv[is.finite(bv)]
      if (!length(bv_ok)) next
      q <- as.numeric(stats::quantile(bv_ok, c(.025,.975), na.rm=TRUE, names=FALSE))
      m_imp <- length(unique(ptx$imp_id))
      if (m_imp > 1L) {
        imps <- sort(unique(ptx$imp_id))
        pv_imp <- vapply(imps, function(ii) mean(as.numeric(ptx[imp_id==ii][[m]]),na.rm=TRUE), numeric(1))
        w_imp <- vapply(imps, function(ii) { z <- as.numeric(btx[imp_id==ii][[m]]); z <- z[is.finite(z)]; if(length(z)>=2L) stats::var(z) else 0 }, numeric(1))
        W <- mean(w_imp,na.rm=TRUE); Bv <- stats::var(pv_imp); if(!is.finite(Bv)) Bv <- 0
        Tvar <- W + (1+1/m_imp)*Bv; if(Tvar<=0) Tvar <- 1e-12
        df <- if (Bv>1e-15 && W>0) (m_imp-1)*(1+(1/m_imp)*W/Bv)^2 else Inf
        se <- sqrt(Tvar); half <- stats::qt(.975,df)*se; lo_r <- point-half; hi_r <- point+half
      } else { se <- if(length(bv_ok)>=2L) stats::sd(bv_ok) else NA_real_; df <- Inf; lo_r <- q[1]; hi_r <- q[2] }
      out[[paste(c(as.character(keyrow),m),collapse="||")]] <- cbind(keyrow, data.table(
        metric=m, point=point, lo_percentile=q[1], hi_percentile=q[2], se_rubin=se, df_rubin=df,
        lo_rubin=lo_r, hi_rubin=hi_r, n_imp=m_imp, n_boot=length(bv_ok),
        ci_method=if(m_imp>1L) "MI_Bootstrap_plus_Rubin" else "percentile"))
    }
  }
  rbindlist(out, use.names=TRUE, fill=TRUE)
}
pall <- list(); ball <- list()
for (tag in tags) {
  pf <- file.path("outputs/tables", paste0("stage3_5_universal_point_imp_", tag, ".rds"))
  if (!file.exists(pf)) stop("Missing ", pf)
  p <- readRDS(pf)$result; pall[[tag]] <- p
  bfs <- list.files("outputs/tables", pattern=paste0("^stage3_5_universal_bootstrap_",tag,"_imp[0-9]+\\.rds$"), full.names=TRUE)
  if (!length(bfs)) stop("Missing universal bootstrap for ", tag)
  bl <- list()
  for (f in bfs) { z <- readRDS(f); bl[[as.character(z$imp_id)]] <- z$result }
  ball[[tag]] <- rbindlist(bl, use.names=TRUE, fill=TRUE)
}
pU <- rbindlist(pall, use.names=TRUE, fill=TRUE)
bU <- rbindlist(ball, use.names=TRUE, fill=TRUE)
# Align natural-course baseline to the main Stage 3 Layer A analysis (same point/bootstrap
# draws) so that B2_universal natural gaps match the locked Layer A table exactly.
pA_list <- list(); bA_list <- list()
for (tag in tags) {
  pt <- readRDS(file.path("outputs/tables", paste0("stage3_point_imp_", tag, ".rds")))$layerA
  pt <- pt[outcome=="y_comp" & contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4"),
           .(cohort, imp_id, contrast, risk_total_disadvantaged, risk_total_advantaged, gap_main=rd_total)]
  pA_list[[tag]] <- pt
  bfs <- list.files("outputs/tables", pattern=paste0("^stage3_bootstrap_",tag,"_imp[0-9]+\\.rds$"), full.names=TRUE)
  bl <- list()
  for (f in bfs) {
    z <- readRDS(f)$layerA
    z <- z[outcome=="y_comp" & contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4"),
           .(cohort, imp_id, replicate_id, contrast, risk_total_disadvantaged, risk_total_advantaged, gap_main=rd_total)]
    bl[[as.character(z$imp_id[1])]] <- z
  }
  bA_list[[tag]] <- rbindlist(bl, use.names=TRUE, fill=TRUE)
}
pA <- rbindlist(pA_list, use.names=TRUE, fill=TRUE)
bA <- rbindlist(bA_list, use.names=TRUE, fill=TRUE)
pU <- merge(pU, pA, by=c("cohort","imp_id","contrast"), all.x=TRUE, sort=FALSE)
bU <- merge(bU, bA, by=c("cohort","imp_id","replicate_id","contrast"), all.x=TRUE, sort=FALSE)
pU[, `:=`(risk_disadvantaged_natural=risk_total_disadvantaged, risk_advantaged_natural=risk_total_advantaged,
          gap_natural=gap_main)]
bU[, `:=`(risk_disadvantaged_natural=risk_total_disadvantaged, risk_advantaged_natural=risk_total_advantaged,
          gap_natural=gap_main)]
for (dt in list(pU, bU)) {
  dt[, gap_change := gap_universal - gap_natural]
  dt[, gap_reduction := gap_natural - gap_universal]
  dt[, gap_change_pct := ifelse(abs(gap_natural)>1e-12, 100*gap_change/gap_natural, NA_real_)]
}
pU[, c("risk_total_disadvantaged","risk_total_advantaged","gap_main") := NULL]
bU[, c("risk_total_disadvantaged","risk_total_advantaged","gap_main") := NULL]
# ensure consistent numeric columns
num_metrics <- c("risk_disadvantaged_natural","risk_advantaged_natural","gap_natural",
  "risk_disadvantaged_universal","risk_advantaged_universal","gap_universal",
  "gap_change","gap_reduction","gap_change_pct")
for (m in num_metrics) { if (!m %in% names(pU)) pU[, (m):=NA_real_]; if (!m %in% names(bU)) bU[, (m):=NA_real_] }
ciU <- ci_from_imp(pU, bU, c("cohort","contrast","strategy"), num_metrics)
ciU[, `:=`(cohort=as.character(cohort), contrast=as.character(contrast), strategy=as.character(strategy))]
# baseline null gap from natural gap (same for both strategies)
base_gap <- ciU[metric=="gap_natural", .(
  gap_point=point[1L], gap_lo=lo_percentile[1L], gap_hi=hi_percentile[1L],
  baseline_gap_null=(lo_percentile[1L]<=0 & hi_percentile[1L]>=0)), by=.(cohort,contrast)]
ciU[, pct_label := NA_character_]
ciU <- merge(ciU, base_gap[,.(cohort,contrast,baseline_gap_null)], by=c("cohort","contrast"), all.x=TRUE)
ciU[metric=="gap_change_pct" & baseline_gap_null==TRUE, `:=`(
  point=NA_real_, lo_percentile=NA_real_, hi_percentile=NA_real_, se_rubin=NA_real_, df_rubin=NA_real_,
  lo_rubin=NA_real_, hi_rubin=NA_real_, pct_label="NE (null baseline gap)")]
ciU[metric=="gap_change_pct", pct_label := ifelse(baseline_gap_null==TRUE, "NE (null baseline gap)", "percent")]
write_table_audited(ciU, "outputs/tables/stage3_5_layerB_universal_ci_long.csv", seed=seed0)

# wide formatted table
fmt <- function(x, mult=100, digits=2) if (nrow(x)==0 || is.na(x$point)) "NA" else sprintf(paste0("%.",digits,"f [%.",digits,"f, %.",digits,"f]"), x$point*mult, x$lo_percentile*mult, x$hi_percentile*mult)
fmt_r <- function(x, mult=100, digits=2) if (nrow(x)==0 || is.na(x$point)) "NA" else sprintf(paste0("%.",digits,"f [%.",digits,"f, %.",digits,"f]"), x$point*mult, x$lo_rubin*mult, x$hi_rubin*mult)
keys <- unique(ciU[,.(cohort,contrast,strategy)])
rows <- list()
for (ii in seq_len(nrow(keys))) {
  k <- keys[ii]; zz <- ciU[cohort==k$cohort & contrast==k$contrast & strategy==k$strategy]
  g <- function(m) zz[metric==m]
  bn <- isTRUE(zz$baseline_gap_null[1L])
  pct_txt <- if (bn) "NE (null baseline gap)" else fmt(g("gap_change_pct"),1,1)
  rows[[ii]] <- data.table(
    cohort=k$cohort, contrast=k$contrast, strategy=k$strategy, intervention_arm="B2_universal",
    baseline_gap_null=bn,
    natural_gap_pct=fmt(g("gap_natural")), natural_gap_rubin=fmt_r(g("gap_natural")),
    gap_universal_pct=fmt(g("gap_universal")), gap_universal_rubin=fmt_r(g("gap_universal")),
    risk_disadv_universal_pct=fmt(g("risk_disadvantaged_universal")),
    risk_adv_universal_pct=fmt(g("risk_advantaged_universal")),
    gap_change_pp_pct=fmt(g("gap_change")), gap_change_pp_rubin=fmt_r(g("gap_change")),
    gap_reduction_pp_pct=fmt(g("gap_reduction")), gap_reduction_pp_rubin=fmt_r(g("gap_reduction")),
    gap_change_pct_pct=pct_txt,
    gap_change_pct_rubin=if (bn) "NE (null baseline gap)" else fmt_r(g("gap_change_pct"),1,1),
    pct_label=if (bn) "NE (null baseline gap)" else "percent",
    note=paste(unique(zz$note[nzchar(zz$note)]), collapse="; ")
  )
}
WU <- rbindlist(rows, use.names=TRUE, fill=TRUE)
write_table_audited(WU, "outputs/tables/stage3_5_layerB_universal.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_5_universal_tables.json", list(
  stage="3.5_B2_universal_tables", rows=nrow(WU), metrics=num_metrics,
  definition="gap = risk_disadv - risk_adv; gap_change = gap_universal - gap_natural (positive = widening); gap_reduction = gap_natural - gap_universal (positive = narrowing); pct = 100*gap_change/gap_natural",
  null_rule="baseline natural gap 95% percentile CI includes 0 -> percent shown as NE (null baseline gap)"
))
cat("Universal tables written rows", nrow(WU), "\n")
