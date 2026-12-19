# Stage 3.2: pool point and bootstrap results (percentile and Rubin CIs).
source("R/common.R")
seed0 <- as.integer(protocol$estimation$seed)

tags <- c("charls","elsa","share","hrs","share_4y")
only <- Sys.getenv("STAGE3_ONLY", unset="")
if (nzchar(only)) tags <- intersect(tags, strsplit(only, ",", fixed=TRUE)[[1]])

ci_from_imp <- function(point_dt, boot_dt, keys, metrics) {
  # point_dt: one row per imp/key; boot_dt: replicate rows per imp/key
  out <- list()
  group_dt <- unique(point_dt[, ..keys])
  for (ri in seq_len(nrow(group_dt))) {
    keyrow <- group_dt[ri]
    cond_pt <- rep(TRUE, nrow(point_dt)); cond_bt <- rep(TRUE, nrow(boot_dt))
    for (k in keys) {
      cond_pt <- cond_pt & as.character(point_dt[[k]]) == as.character(keyrow[[k]])
      cond_bt <- cond_bt & as.character(boot_dt[[k]]) == as.character(keyrow[[k]])
    }
    ptx <- point_dt[cond_pt]; btx <- boot_dt[cond_bt]
    for (m in metrics) {
      if (!m %in% names(point_dt) || !m %in% names(boot_dt)) next
      pv <- as.numeric(ptx[[m]])
      bv <- as.numeric(btx[[m]])
      if (all(is.na(pv)) && all(is.na(bv))) next
      point <- mean(pv, na.rm=TRUE)
      bv_ok <- bv[is.finite(bv)]
      if (!length(bv_ok)) next
      q <- as.numeric(stats::quantile(bv_ok, c(0.025, 0.975), na.rm=TRUE, names=FALSE))
      m_imp <- length(unique(ptx$imp_id))
      if (m_imp > 1L) {
        imps <- sort(unique(ptx$imp_id))
        pv_imp <- vapply(imps, function(ii) mean(as.numeric(ptx[imp_id==ii][[m]]), na.rm=TRUE), numeric(1))
        w_imp <- vapply(imps, function(ii) {
          z <- as.numeric(btx[imp_id==ii][[m]]); z <- z[is.finite(z)]
          if (length(z) >= 2L) stats::var(z) else 0
        }, numeric(1))
        W <- mean(w_imp, na.rm=TRUE)
        Bv <- stats::var(pv_imp)
        if (!is.finite(Bv)) Bv <- 0
        Tvar <- W + (1 + 1/m_imp) * Bv
        if (Tvar <= 0) Tvar <- 1e-12
        if (Bv > 1e-15 && W > 0) {
          df <- (m_imp - 1) * (1 + (1/m_imp) * W / Bv)^2
        } else df <- Inf
        se <- sqrt(Tvar)
        half <- stats::qt(0.975, df) * se
        lo_r <- point - half; hi_r <- point + half
      } else {
        se <- if (length(bv_ok) >= 2L) stats::sd(bv_ok) else NA_real_
        df <- Inf; lo_r <- q[1]; hi_r <- q[2]
      }
      out[[paste(c(as.character(keyrow), m), collapse="||")]] <- cbind(
        keyrow,
        data.table(
          metric = m, point = point,
          lo_percentile = q[1], hi_percentile = q[2],
          se_rubin = se, df_rubin = df, lo_rubin = lo_r, hi_rubin = hi_r,
          n_imp = m_imp, n_boot = length(bv_ok), ci_method = if (m_imp > 1L) "MI_Bootstrap_plus_Rubin" else "percentile"
        )
      )
    }
  }
  rbindlist(out, use.names=TRUE, fill=TRUE)
}

A_all <- list(); B_all <- list()
for (tag in tags) {
  pt <- readRDS(file.path("outputs/tables", paste0("stage3_point_imp_", tag, ".rds")))
  boot_files <- list.files(file.path("outputs/tables"), pattern = paste0("^stage3_bootstrap_", tag, "_imp[0-9]+\\.rds$"), full.names = TRUE)
  if (!length(boot_files)) stop("No bootstrap files for ", tag)
  bA <- list(); bB <- list()
  for (f in boot_files) {
    z <- readRDS(f)
    bA[[as.character(z$imp_id)]] <- z$layerA
    bB[[as.character(z$imp_id)]] <- z$layerB
  }
  bA <- rbindlist(bA, use.names=TRUE, fill=TRUE)
  bB <- rbindlist(bB, use.names=TRUE, fill=TRUE)
  pA <- pt$layerA; pB <- pt$layerB
  keysA <- c("cohort","outcome","contrast")
  keysB <- c("cohort","contrast","strategy")
  numA <- setdiff(names(pA)[vapply(pA, is.numeric, logical(1))], "imp_id")
  numB <- setdiff(names(pB)[vapply(pB, is.numeric, logical(1))], "imp_id")
  cA <- ci_from_imp(pA, bA, keysA, numA)
  cB <- ci_from_imp(pB, bB, keysB, numB)
  A_all[[tag]] <- cA; B_all[[tag]] <- cB
  cat("Pooled CI", tag, "layerA metrics", nrow(cA), "layerB metrics", nrow(cB), "\n")
}
Aci <- rbindlist(A_all, use.names=TRUE, fill=TRUE)
Bci <- rbindlist(B_all, use.names=TRUE, fill=TRUE)
write_table_audited(Aci, "outputs/tables/stage3_layerA_ci.csv", seed=seed0)
write_table_audited(Bci, "outputs/tables/stage3_layerB_ci.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_bootstrap_pool.json", list(
  stage="3.2_pool", tags=tags,
  layerA_rows=nrow(Aci), layerB_rows=nrow(Bci),
  methods=c("percentile pooled over imputations", "Rubin rules: W + (1+1/m)B, Barnard-Rubin df"),
  note="Bootstrap replicates: m=1 500; m=5 100 per imputation (500 total)"
))
cat("Stage 3.2 CI pooling complete.\n")
