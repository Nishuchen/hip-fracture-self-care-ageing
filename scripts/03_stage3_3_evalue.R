# Stage 3.3 E-value sensitivity for core disparity risk ratios.
source("R/common.R")
seed0 <- as.integer(protocol$estimation$seed)
if (!file.exists("outputs/tables/stage3_layerA_ci.csv")) stop("Run Stage 3.2 pooling first")
ci <- fread("outputs/tables/stage3_layerA_ci.csv")
evalue_rr <- function(rr) {
  rr <- as.numeric(rr)
  if (!is.finite(rr) || rr <= 0) return(NA_real_)
  r <- if (rr >= 1) rr else 1 / rr
  r + sqrt(r * (r - 1))
}
z <- ci[metric %in% c("rr_total","rr_direct") &
         contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4","MaleQ1_vs_MaleQ4")]
z[, `:=`(
  evalue_point = vapply(point, evalue_rr, numeric(1)),
  evalue_ci_percentile = vapply(seq_len(.N), function(i) {
    lo <- lo_percentile[i]; hi <- hi_percentile[i]; p <- point[i]
    if (!is.finite(lo) || !is.finite(hi)) return(NA_real_)
    if (lo <= 1 && hi >= 1) return(1)
    evalue_rr(if (p >= 1) lo else hi)
  }, numeric(1)),
  evalue_ci_rubin = vapply(seq_len(.N), function(i) {
    lo <- lo_rubin[i]; hi <- hi_rubin[i]; p <- point[i]
    if (!is.finite(lo) || !is.finite(hi)) return(NA_real_)
    if (lo <= 1 && hi >= 1) return(1)
    evalue_rr(if (p >= 1) lo else hi)
  }, numeric(1))
)]
out <- z[, .(cohort, outcome, contrast, metric, point, lo_percentile, hi_percentile,
             lo_rubin, hi_rubin, evalue_point, evalue_ci_percentile, evalue_ci_rubin)]
write_table_audited(out, "outputs/tables/stage3_sensitivity_evalue.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_sensitivity_evalue.json", list(
  stage="3.3_evalue", rows=nrow(out),
  formula="E-value for RR: R + sqrt(R*(R-1)) with R=max(RR,1/RR); CI uses bound nearest null"
))
cat("E-value sensitivity written.\n")
