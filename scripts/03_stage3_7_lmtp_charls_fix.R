# Stage 3.7 module 5: rerun CHARLS lmtp subgroup risks after mvpa handling fix and merge.
source("R/common.R"); source("R/qc_assertions.R")
source("R/engine_triangulation.R"); source("R/stage3_7_lmtp_helpers.R")
data.table::setDTthreads(1L); options(mc.cores=1L); Sys.setenv(OMP_NUM_THREADS="1")
SL.ranger <- function(Y, X, newX, family, obsWeights, ...) {
  SuperLearner::SL.ranger(Y=Y, X=X, newX=newX, family=family, obsWeights=obsWeights,
                          num.trees=30, num.threads=1, ...)
}
d <- readRDS("data/02_cdm_person_period/charls_pp.rds")[imp_id==1L]
res <- list()
for (grp in c("Q1","Q4","Female","Male")) {
  t0 <- proc.time()[3]
  z <- tryCatch(run_lmtp_sub(d, grp, 123L), error=function(e) data.table::data.table(group=grp,
    risk=NA_real_, risk_lo=NA_real_, risk_hi=NA_real_, se=NA_real_, n=NA_integer_,
    time_horizon=NA_integer_, error=conditionMessage(e)))
  z[, elapsed := proc.time()[3]-t0]
  res[[grp]] <- z
  cat("CHARLS lmtp", grp, "\n"); print(z); flush.console()
}
new <- rbindlist(res, use.names=TRUE, fill=TRUE); new[, cohort := "charls"]
old <- fread("outputs/tables/stage3_7_lmtp_subgroup_risks.csv")
old <- old[cohort != "charls"]
raw <- rbindlist(list(old, new), use.names=TRUE, fill=TRUE)
setcolorder(raw, c("cohort","group","n","time_horizon","risk","risk_lo","risk_hi","se","elapsed","error"))
# ensure no duplicate/missing columns due old error version
if (!"error" %in% names(raw)) raw[, error := NA_character_]
write_table_audited(raw, "outputs/tables/stage3_7_lmtp_subgroup_risks.csv", seed=20261217L)
# recompute triangulation
gap_rows <- list()
for (tag in unique(raw$cohort)) {
  for (ct in c("Q1_vs_Q4","Female_vs_Male")) {
    gp <- if (ct=="Q1_vs_Q4") c("Q1","Q4") else c("Female","Male")
    dg <- raw[cohort==tag & group==gp[1L]]; ag <- raw[cohort==tag & group==gp[2L]]
    gap_rows[[paste(tag,ct)]] <- data.table(cohort=tag, contrast=ct,
      lmtp_gap=100*(dg$risk[1L]-ag$risk[1L]),
      lmtp_lo=100*(dg$risk_lo[1L]-ag$risk_hi[1L]),
      lmtp_hi=100*(dg$risk_hi[1L]-ag$risk_lo[1L]))
  }
}
gaps <- rbindlist(gap_rows, use.names=TRUE)
la <- fread("outputs/tables/stage3_layerA_ci.csv")[outcome=="y_comp" & metric=="rd_total" & contrast %in% c("Q1_vs_Q4","Female_vs_Male")]
tri <- fread("outputs/tables/stage3_5_triangulation_mi.csv")[contrast %in% c("Q1_vs_Q4","Female_vs_Male")]
gaps <- merge(gaps, la[, .(cohort, contrast, nice_gap=100*point)], by=c("cohort","contrast"), all.x=TRUE)
gaps <- merge(gaps, tri[, .(cohort, contrast, ice_gap=100*gap_natural)], by=c("cohort","contrast"), all.x=TRUE)
gaps[, `:=`(dir_lmtp_nice=sign(lmtp_gap)==sign(nice_gap),
            dir_lmtp_ice=sign(lmtp_gap)==sign(ice_gap))]
write_table_audited(gaps, "outputs/tables/stage3_7_lmtp_triangulation.csv", seed=20261217L)
audit_write("outputs/audit_logs/stage3_7_lmtp.json", list(
  stage="3.7_lmtp_triangulation", imputations="imp1 only (runtime bound)", folds=2L,
  learners=c("SL.glm","SL.glmnet","SL.ranger"), ranger_num_trees=30L, ranger_num_threads=1L,
  n_subgroup_fits=nrow(raw), failures=sum(!is.na(raw$error)),
  note="Natural-course S0 lmtp_tmle subgroup risks; CHARLS non-active mvpa dropped after temporary zero fill for validation; gaps compared with NICE Layer A total RD and gfoRmulaICE natural gaps."
))
cat("CHARLS lmtp fix complete.\n")
