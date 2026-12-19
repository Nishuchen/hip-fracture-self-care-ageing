# Stage 3.5 Layer B main (B1_stoch) and supplementary targeted-only tables.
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
  pt <- readRDS(file.path("outputs/tables", paste0("stage3_point_imp_", tag, ".rds")))
  boot_files <- list.files("outputs/tables", pattern=paste0("^stage3_bootstrap_",tag,"_imp[0-9]+\\.rds$"), full.names=TRUE)
  bB <- list()
  for (f in boot_files) { z <- readRDS(f); bB[[as.character(z$imp_id)]] <- z$layerB }
  b <- rbindlist(bB, use.names=TRUE, fill=TRUE)
  p <- copy(pt$layerB)
  p[, delta_rd := gap_natural - gap_after]
  b[, delta_rd := gap_natural - gap_after]
  pall[[tag]] <- p; ball[[tag]] <- b
}
pB <- rbindlist(pall, use.names=TRUE, fill=TRUE)
bB <- rbindlist(ball, use.names=TRUE, fill=TRUE)
metrics <- c("gap_natural","gap_after","delta_rd","disparity_reduced_pct","residual_disparity",
             "risk_disadvantaged_natural","risk_advantaged_natural",
             "risk_disadvantaged_after_strategy","risk_advantaged_after_strategy")
ciB <- ci_from_imp(pB, bB, c("cohort","contrast","strategy"), metrics)
ciB[, `:=`(cohort=as.character(cohort), contrast=as.character(contrast), strategy=as.character(strategy))]
# add CHARLS M2_stoch as copy of M1_stoch (MVPA inactive) for complete 3-strategy core table
add <- ciB[cohort=="charls" & strategy=="M1_stoch"]
if (nrow(add)) { add[, `:=`(strategy="M2_stoch", note="MVPA inactive; M2_stoch identical to M1_stoch")] }
if (!any(ciB$cohort=="charls" & ciB$strategy=="M2_stoch") && nrow(add)) ciB <- rbindlist(list(ciB, add), use.names=TRUE, fill=TRUE)
ciB[, note := ifelse(is.na(note), "", note)]
# baseline null gap determination from gap_natural CI (percentile 95%)
base_gap <- ciB[metric=="gap_natural", .(
  gap_point=point[1L], gap_lo=lo_percentile[1L], gap_hi=hi_percentile[1L],
  baseline_gap_null=(lo_percentile[1L] <= 0 & hi_percentile[1L] >= 0)), by=.(cohort,contrast)]
# format wide numeric helper
make_wide <- function(spec_strategies, out_file, main_label) {
  z <- ciB[strategy %in% spec_strategies & contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")]
  if (!nrow(z)) return(invisible(NULL))
  # merge baseline null
  z <- merge(z, base_gap[,.(cohort,contrast,baseline_gap_null)], by=c("cohort","contrast"), all.x=TRUE)
  wide_rows <- list()
  keys <- unique(z[,.(cohort,contrast,strategy)])
  for (ii in seq_len(nrow(keys))) {
    k <- keys[ii]; zz <- z[cohort==k$cohort & contrast==k$contrast & strategy==k$strategy]
    get <- function(m) zz[metric==m]
    gn <- get("gap_natural"); ga <- get("gap_after"); dr <- get("delta_rd"); pr <- get("disparity_reduced_pct")
    bn <- zz$baseline_gap_null[1L]
    fmt <- function(x, mult=100, digits=2) if (nrow(x)==0 || is.na(x$point)) "NA" else sprintf(paste0("%.",digits,"f [%.",digits,"f, %.",digits,"f]"), x$point*mult, x$lo_percentile*mult, x$hi_percentile*mult)
    fmt_r <- function(x, mult=100, digits=2) if (nrow(x)==0 || is.na(x$point)) "NA" else sprintf(paste0("%.",digits,"f [%.",digits,"f, %.",digits,"f]"), x$point*mult, x$lo_rubin*mult, x$hi_rubin*mult)
    pct_txt_pct <- if (isTRUE(bn)) "NE (null baseline gap)" else fmt(pr, 1, 1)
    pct_txt_rub <- if (isTRUE(bn)) "NE (null baseline gap)" else fmt_r(pr, 1, 1)
    pct_label <- if (isTRUE(bn)) "NE (null baseline gap)" else "percent"
    wide_rows[[ii]] <- data.table(
      cohort=k$cohort, contrast=k$contrast, strategy=k$strategy, main_label=main_label,
      baseline_gap_null=isTRUE(bn),
      natural_gap_pct=fmt(gn), natural_gap_rubin=fmt_r(gn),
      gap_after_pct=fmt(ga), gap_after_rubin=fmt_r(ga),
      delta_rd_pp_pct=fmt(dr), delta_rd_pp_rubin=fmt_r(dr),
      disparity_reduced_pct_pct=pct_txt_pct, disparity_reduced_pct_rubin=pct_txt_rub,
      pct_label=pct_label,
      note=paste(unique(zz$note[nzchar(zz$note)]), collapse="; ")
    )
  }
  W <- rbindlist(wide_rows, use.names=TRUE, fill=TRUE)
  write_table_audited(W, out_file, seed=seed0)
  W
}
# main B1_stoch table
Wmain <- make_wide(c("M1_stoch","M2_stoch"), "outputs/tables/stage3_5_layerB_main.csv",
                   "B1_stoch distributional alignment (main)")
cat("Main B1 rows", nrow(Wmain), "\n")
# supplementary targeted-only clinical table
Wsupp <- make_wide(c("M1_clin","M2_clin","M2_ceiling"), "outputs/tables/stage3_5_layerB_targeted_supp.csv",
                   "Targeted-only clinical interventions (supplementary)")
cat("Targeted supplement rows", nrow(Wsupp), "\n")
# save long CI for both main and supplement (all strategies) with NE override
ci_out <- copy(ciB)
ci_out[, pct_label := NA_character_]
ci_out <- merge(ci_out, base_gap[,.(cohort,contrast,baseline_gap_null)], by=c("cohort","contrast"), all.x=TRUE)
ci_out[metric=="disparity_reduced_pct" & baseline_gap_null==TRUE, `:=`(
  point=NA_real_, lo_percentile=NA_real_, hi_percentile=NA_real_, se_rubin=NA_real_, df_rubin=NA_real_,
  lo_rubin=NA_real_, hi_rubin=NA_real_, pct_label="NE (null baseline gap)")]
ci_out[metric=="disparity_reduced_pct", pct_label := ifelse(baseline_gap_null==TRUE, "NE (null baseline gap)", "percent")]
write_table_audited(ci_out, "outputs/tables/stage3_5_layerB_all_ci_long.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_5_layerB_tables.json", list(
  stage="3.5_layerB_tables", main_strategies=c("M1_stoch","M2_stoch"),
  supplement_strategies=c("M1_clin","M2_clin","M2_ceiling"),
  delta_rd_definition="gap_natural - gap_after (positive = absolute gap reduction, pp)",
  null_rule="if baseline natural gap 95% percentile CI includes 0, percent reduction marked 'NE (null baseline gap)'",
  charls_m2_stoch_note="CHARLS MVPA inactive; M2_stoch copied from M1_stoch",
  main_rows=nrow(Wmain), supp_rows=nrow(Wsupp)
))
cat("Stage 3.5 B1/supp tables complete.\n")
