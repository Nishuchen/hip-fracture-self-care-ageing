# Stage 3.7 module 5: semiparametric doubly robust lmtp triangulation on imp1.
source("R/common.R"); source("R/qc_assertions.R")
source("R/engine_triangulation.R")
source("R/stage3_7_lmtp_helpers.R")
data.table::setDTthreads(1L); options(mc.cores=1L); Sys.setenv(OMP_NUM_THREADS="1")
# strict single-thread ranger wrapper
SL.ranger <- function(Y, X, newX, family, obsWeights, ...) {
  SuperLearner::SL.ranger(Y=Y, X=X, newX=newX, family=family, obsWeights=obsWeights,
                          num.trees=30, num.threads=1, ...)
}
defs <- list(
  charls = list(file="charls_pp.rds"),
  elsa = list(file="elsa_pp.rds"),
  share = list(file="share_pp.rds"),
  hrs = list(file="hrs_pp.rds")
)
only <- Sys.getenv("STAGE37_ONLY", unset="")
if (nzchar(only)) defs <- defs[intersect(names(defs), strsplit(only, ",", fixed=TRUE)[[1]])]
workers <- as.integer(Sys.getenv("STAGE37_LMTP_WORKERS", unset="4"))
if (is.na(workers)) workers <- 4L
workers <- max(1L, min(workers, 8L))

prep_lmtp_sub <- function(dt, grp) {
  x <- copy(dt)
  b0 <- x[k==0L, .(id, sex=as.character(sex), wealth_q=as.character(wealth_q))]
  ids <- switch(grp,
    Q1=b0[wealth_q=="1", id], Q4=b0[wealth_q=="4", id],
    Female=b0[sex=="2", id], Male=b0[sex=="1", id])
  x <- x[id %in% ids]
  y <- tri_prepare_dt(x, cohort="sub")
  w <- tri_make_lmtp_wide(y)
  keep <- w$baseline[vapply(w$data[w$baseline], function(z) length(unique(z[!is.na(z)]))>1L, logical(1))]
  w$baseline <- keep
  for (v in w$baseline) if (is.factor(w$data[[v]])) w$data[[v]] <- as.integer(factor(w$data[[v]]))
  w
}
run_lmtp_sub <- function(dt, grp, seed) {
  w <- prep_lmtp_sub(dt, grp)
  fit <- lmtp::lmtp_tmle(
    data=w$data, trt=w$trt, outcome=w$outcomes, baseline=w$baseline,
    time_vary=w$time_vary, cens=w$cens, compete=w$compete,
    shifted=tri_lmtp_shifted(w, "S0"), mtp=TRUE, outcome_type="survival", folds=2L,
    learners_outcome=c("SL.glm","SL.glmnet","SL.ranger"),
    learners_trt=c("SL.glm","SL.glmnet","SL.ranger"),
    control=lmtp::lmtp_control(.info=FALSE))
  tb <- as.data.table(generics::tidy(fit))
  surv <- as.numeric(tb$estimate[1L]); lo <- as.numeric(tb$conf.low[1L]); hi <- as.numeric(tb$conf.high[1L])
  data.table::data.table(group=grp, risk=1-surv, risk_lo=1-hi, risk_hi=1-lo,
                         se=as.numeric(tb$std.error[1L]), n=nrow(w$data),
                         time_horizon=max(w$follow_k))
}
jobs <- list()
for (tag in names(defs)) for (grp in c("Q1","Q4","Female","Male")) jobs[[paste(tag,grp)]] <- list(tag=tag, grp=grp)
# prepare task list and parallelize across jobs (each job single-thread)
wd <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
if (workers > 1L) {
  cl <- parallel::makePSOCKcluster(workers)
  parallel::clusterExport(cl, "wd", envir=.GlobalEnv)
  parallel::clusterEvalQ(cl, {
    setwd(wd); data.table::setDTthreads(1L); options(mc.cores=1L); Sys.setenv(OMP_NUM_THREADS="1")
    suppressPackageStartupMessages({ library(data.table); library(lmtp); library(SuperLearner); library(generics); library(jsonlite) })
    sys.source("R/common.R", envir=.GlobalEnv); sys.source("R/qc_assertions.R", envir=.GlobalEnv)
    sys.source("R/engine_triangulation.R", envir=.GlobalEnv)
    sys.source("R/stage3_7_lmtp_helpers.R", envir=.GlobalEnv)
    assign("SL.ranger", function(Y, X, newX, family, obsWeights, ...) SuperLearner::SL.ranger(Y=Y,X=X,newX=newX,family=family,obsWeights=obsWeights,num.trees=30,num.threads=1,...), envir=.GlobalEnv)
    NULL
  })
  parallel::clusterExport(cl, c("run_lmtp_sub","prep_lmtp_sub","SL.ranger"), envir=.GlobalEnv)
}
res <- list()
for (tag in names(defs)) {
  dt <- readRDS(file.path("data/02_cdm_person_period", defs[[tag]]$file))[imp_id==1L]
  cat("LMTP cohort", tag, "imp1\n"); flush.console()
  if (workers > 1L) {
    assign("LMTP_DT", dt, envir=.GlobalEnv); assign("LMTP_TAG", tag, envir=.GlobalEnv)
    parallel::clusterExport(cl, c("LMTP_DT","LMTP_TAG"), envir=.GlobalEnv)
    out <- parallel::parLapplyLB(cl, c("Q1","Q4","Female","Male"), function(grp) {
      d <- .GlobalEnv$LMTP_DT
      t0 <- proc.time()[3]
      z <- tryCatch(.GlobalEnv$run_lmtp_sub(d, grp, 123L), error=function(e) data.table::data.table(group=grp, risk=NA_real_, risk_lo=NA_real_, risk_hi=NA_real_, se=NA_real_, n=NA_integer_, time_horizon=NA_integer_, error=conditionMessage(e)))
      z[, elapsed := proc.time()[3]-t0]
      z
    })
    parallel::clusterEvalQ(cl, { rm(list=intersect(ls(.GlobalEnv), c("LMTP_DT","LMTP_TAG")), envir=.GlobalEnv); gc(); NULL })
    zz <- rbindlist(out, use.names=TRUE, fill=TRUE)
  } else {
    zz <- rbindlist(lapply(c("Q1","Q4","Female","Male"), function(grp) {
      t0 <- proc.time()[3]
      z <- tryCatch(run_lmtp_sub(dt, grp, 123L), error=function(e) data.table::data.table(group=grp, risk=NA_real_, risk_lo=NA_real_, risk_hi=NA_real_, se=NA_real_, n=NA_integer_, time_horizon=NA_integer_, error=conditionMessage(e)))
      z[, elapsed := proc.time()[3]-t0]; z
    }), use.names=TRUE, fill=TRUE)
  }
  zz[, cohort := tag]
  res[[tag]] <- zz
  cat("LMTP done", tag, "\n"); print(zz[, .(group, risk, risk_lo, risk_hi, n, elapsed)]); flush.console()
  rm(dt); invisible(gc())
}
if (workers > 1L) parallel::stopCluster(cl)
raw <- rbindlist(res, use.names=TRUE, fill=TRUE)
setcolorder(raw, c("cohort","group","n","time_horizon","risk","risk_lo","risk_hi","se","elapsed","error"))
write_table_audited(raw, "outputs/tables/stage3_7_lmtp_subgroup_risks.csv", seed=20261217L)
# gaps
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
  learners=c("SL.glm","SL.glmnet","SL.ranger"), ranger_num_threads=1L,
  n_subgroup_fits=nrow(raw), failures=sum(!is.na(raw$error)),
  note="Natural-course S0 lmtp_tmle subgroup risks; gaps compared with NICE Layer A total RD and gfoRmulaICE natural gaps; SL.ranger wrapped with num.threads=1. Scheduled multi-imputation extension remains possible if runtime allows."
))
cat("Stage 3.7 lmtp triangulation complete.\n")
