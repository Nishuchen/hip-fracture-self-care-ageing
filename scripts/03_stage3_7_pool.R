# Stage 3.7 pool point + bootstrap results for modules 1/2/4.
source("R/common.R"); source("R/qc_assertions.R")
seed0 <- as.integer(protocol$estimation$seed)
tags <- c("hrs_white","share_high","share_south","share_hip","hrs_hip")
only <- Sys.getenv("STAGE37_ONLY", unset="")
if (nzchar(only)) tags <- intersect(tags, strsplit(only, ",", fixed=TRUE)[[1]])
ci_from_imp <- function(point_dt, boot_dt, keys, metrics) {
  out <- list(); group_dt <- unique(point_dt[, ..keys])
  for (ri in seq_len(nrow(group_dt))) {
    keyrow <- group_dt[ri]; cond_pt <- rep(TRUE,nrow(point_dt)); cond_bt <- rep(TRUE,nrow(boot_dt))
    for (k in keys) { cond_pt <- cond_pt & as.character(point_dt[[k]])==as.character(keyrow[[k]])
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
        w_imp <- vapply(imps, function(ii){ z <- as.numeric(btx[imp_id==ii][[m]]); z <- z[is.finite(z)]; if(length(z)>=2L) stats::var(z) else 0 }, numeric(1))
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
A_all <- list(); BM_all <- list(); BU_all <- list()
for (tag in tags) {
  pf <- file.path("outputs/tables", paste0("stage3_7_point_imp_", tag, ".rds"))
  if (!file.exists(pf)) next
  pobj <- readRDS(pf)
  pA <- rbindlist(lapply(pobj$point, `[[`, "layerA"), use.names=TRUE, fill=TRUE)
  pB <- rbindlist(lapply(pobj$point, `[[`, "layerB_main"), use.names=TRUE, fill=TRUE)
  pU <- rbindlist(lapply(pobj$point, `[[`, "layerB_universal"), use.names=TRUE, fill=TRUE)
  bfs <- list.files("outputs/tables", pattern=paste0("^stage3_7_boot_",tag,"_imp[0-9]+\\.rds$"), full.names=TRUE)
  if (!length(bfs)) { cat("No bootstrap for", tag, "\n"); next }
  bA <- list(); bB <- list(); bU <- list()
  for (f in bfs) {
    z <- readRDS(f); imp <- z$imp_id; co <- z$cohort
    a <- copy(z$layerA); a[, `:=`(cohort=co, imp_id=as.integer(imp))]
    b <- copy(z$layerB_main); b[, `:=`(cohort=co, imp_id=as.integer(imp))]
    u <- copy(z$layerB_universal); u[, `:=`(cohort=co, imp_id=as.integer(imp))]
    bA[[as.character(imp)]] <- a; bB[[as.character(imp)]] <- b; bU[[as.character(imp)]] <- u
  }
  bA <- rbindlist(bA, use.names=TRUE, fill=TRUE)
  bB <- rbindlist(bB, use.names=TRUE, fill=TRUE)
  bU <- rbindlist(bU, use.names=TRUE, fill=TRUE)
  numA <- setdiff(names(pA)[vapply(pA,is.numeric,logical(1))], c("imp_id","replicate_id"))
  numB <- setdiff(names(pB)[vapply(pB,is.numeric,logical(1))], c("imp_id","replicate_id"))
  numU <- setdiff(names(pU)[vapply(pU,is.numeric,logical(1))], c("imp_id","replicate_id"))
  cA <- ci_from_imp(pA, bA, c("cohort","outcome","contrast"), numA)
  cB <- ci_from_imp(pB, bB, c("cohort","outcome","contrast","strategy"), numB)
  cU <- ci_from_imp(pU, bU, c("cohort","outcome","contrast","strategy"), numU)
  A_all[[tag]] <- cA; BM_all[[tag]] <- cB; BU_all[[tag]] <- cU
  cat("Pooled", tag, "A/B/U metrics", nrow(cA), nrow(cB), nrow(cU), "\n")
}
if (length(A_all)) write_table_audited(rbindlist(A_all, use.names=TRUE, fill=TRUE), "outputs/tables/stage3_7_layerA_all.csv", seed=seed0)
if (length(BM_all)) write_table_audited(rbindlist(BM_all, use.names=TRUE, fill=TRUE), "outputs/tables/stage3_7_layerB_stoch_all.csv", seed=seed0)
if (length(BU_all)) write_table_audited(rbindlist(BU_all, use.names=TRUE, fill=TRUE), "outputs/tables/stage3_7_layerB_universal_all.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_7_pool.json", list(stage="3.7_pool", tags=tags,
  layerA_rows=if(length(A_all)) sum(vapply(A_all,nrow,integer(1))) else 0L,
  layerB_stoch_rows=if(length(BM_all)) sum(vapply(BM_all,nrow,integer(1))) else 0L,
  layerB_universal_rows=if(length(BU_all)) sum(vapply(BU_all,nrow,integer(1))) else 0L))
cat("Stage 3.7 pooling complete.\n")
