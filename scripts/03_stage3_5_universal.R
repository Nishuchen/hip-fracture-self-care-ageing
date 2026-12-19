# Stage 3.5 B2_universal point estimates and bootstrap (both groups receive clinical intervention).
source("R/common.R")
source("R/qc_assertions.R")
source("R/engine_stage2.R")
source("R/engine_stage3.R")
source("R/stage3_5_universal.R")

rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector = TRUE)
model_rounds <- rounds_json$model_rounds
seed0 <- as.integer(protocol$estimation$seed)
nsim_point <- as.integer(cohorts$stage2$stage3$nsimul_point); if (is.na(nsim_point)) nsim_point <- 50000L
nsim_boot <- as.integer(cohorts$stage2$stage3$nsimul_bootstrap); if (is.na(nsim_boot)) nsim_boot <- 10000L
B_single <- 500L; B_per_imp <- 100L
nworkers <- as.integer(Sys.getenv("STAGE3_WORKERS", unset="18")); if (is.na(nworkers)) nworkers <- 18L
nworkers <- max(1L, min(nworkers, 18L))
dir.create("outputs/tables", recursive=TRUE, showWarnings=FALSE)
dir.create("outputs/checkpoints/stage3_5_universal", recursive=TRUE, showWarnings=FALSE)

defs <- list(
  charls = list(file="charls_pp.rds", active=c("fall_prev","mob_lim","depress_bin"), max_k=4L, cluster=TRUE),
  elsa = list(file="elsa_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, cluster=FALSE),
  share = list(file="share_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, cluster=FALSE),
  hrs = list(file="hrs_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, cluster=FALSE),
  share_4y = list(file="share_4y_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, cluster=FALSE)
)
only <- Sys.getenv("STAGE3_ONLY", unset="")
if (nzchar(only)) defs <- defs[intersect(names(defs), strsplit(only, ",", fixed=TRUE)[[1]])]

# ---- point estimates ----
for (tag in names(defs)) {
  d <- defs[[tag]]; rr <- as.integer(model_rounds[[tag]])
  cat("\nUniversal point", tag, "round", rr, "nsim", nsim_point, "\n")
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))
  imps <- sort(unique(dt$imp_id))
  plist <- list()
  for (imp in imps) {
    t0 <- proc.time()[3]
    z <- stage35_universal_fit(dt[imp_id==imp], d$active, d$max_k, rr,
                               nsimul=nsim_point,
                               seed=seed0 + 50000L*match(tag,names(defs)) + 100L*imp)
    e <- stage35_universal_estimands(z$risk, cohort=tag, imp_id=imp)
    e[, `:=`(cohort=tag, imp_id=as.integer(imp))]
    plist[[as.character(imp)]] <- e
    cat(sprintf("  imp %s elapsed %.1fs\n", imp, proc.time()[3]-t0)); flush.console()
    invisible(gc())
  }
  P <- rbindlist(plist, use.names=TRUE)
  saveRDS(list(cohort=tag, model_round=rr, nsim=nsim_point, n_imp=length(imps), result=P),
          file.path("outputs/tables", paste0("stage3_5_universal_point_imp_", tag, ".rds")))
  keycols <- c("cohort","contrast","strategy")
  numcols <- setdiff(names(P)[vapply(P,is.numeric,logical(1))], "imp_id")
  Pm <- P[, c(lapply(.SD, function(z) mean(z, na.rm=TRUE))), by=keycols, .SDcols=numcols]
  Pm[, `:=`(n_imp=length(imps), nsimul=nsim_point, model_round=rr)]
  write_table_audited(Pm, file.path("outputs/tables", paste0("stage3_5_universal_point_", tag, ".csv")), seed=seed0)
  rm(dt); invisible(gc())
}

# ---- bootstrap ----
wd <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
cl <- NULL
if (nworkers > 1L) {
  cl <- parallel::makePSOCKcluster(nworkers)
  parallel::clusterExport(cl, "wd", envir=.GlobalEnv)
  parallel::clusterEvalQ(cl, {
    setwd(wd)
    suppressPackageStartupMessages({ library(data.table); library(gfoRmula); library(jsonlite) })
    source("R/common.R"); source("R/qc_assertions.R")
    source("R/engine_stage2.R"); source("R/engine_stage3.R"); source("R/stage3_5_universal.R")
    data.table::setDTthreads(1L); NULL
  })
}
for (tag in names(defs)) {
  d <- defs[[tag]]; rr <- as.integer(model_rounds[[tag]])
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))
  imps <- sort(unique(dt$imp_id))
  B <- if (length(imps) > 1L) B_per_imp else B_single
  cat("\nUniversal bootstrap", tag, "round", rr, "imps", length(imps), "B/imp", B, "\n")
  for (imp in imps) {
    panel <- dt[imp_id == imp]
    if (tag %in% c("share","share_4y") && is.factor(panel$edu_lvl)) {
      lev <- levels(panel$edu_lvl); rare <- intersect(c("95","97"), lev)
      if (length(rare)) {
        panel[, edu_lvl := factor(ifelse(as.character(edu_lvl) %in% rare, "Unknown", as.character(edu_lvl)),
                                  levels=unique(c(setdiff(lev, rare), "Unknown")))]
      }
    }
    key <- digest::digest(list(stage="3.5_universal_bootstrap", cohort=tag, imp_id=as.integer(imp),
      model_round=as.integer(rr), nsimul=as.integer(nsim_boot), B=as.integer(B),
      seed=seed0, cluster=isTRUE(d$cluster),
      file_md5=unname(tools::md5sum(file.path("data/02_cdm_person_period", d$file))),
      engine_md5=tools::md5sum(c("R/engine_stage2.R","R/engine_stage3.R","R/qc_assertions.R","R/common.R","R/stage3_5_universal.R")),
      config_md5=tools::md5sum(c("config/protocol_route2.yaml","config/cohorts.yaml"))), algo="sha256")
    folder <- file.path("outputs/checkpoints/stage3_5_universal", tag, sprintf("imp%d", imp), substr(key,1L,16L))
    dir.create(folder, recursive=TRUE, showWarnings=FALSE)
    jobs <- seq_len(B)
    have <- vapply(jobs, function(j) !is.null(stage35_universal_read(j, key, tag, imp, folder)), logical(1))
    todo <- jobs[!have]
    cat(sprintf("  imp %d: %d/%d existing; running %d jobs\n", imp, sum(have), B, length(todo)))
    flush.console()
    if (length(todo)) {
      args <- list(active_nodes=d$active, max_k=d$max_k, round=as.integer(rr),
                   cohort=tag, imp_id=as.integer(imp), nsimul=as.integer(nsim_boot),
                   seed=as.integer(seed0 + 10000L*as.integer(imp)), key=key, folder=folder,
                   cluster_boot=isTRUE(d$cluster))
      if (!is.null(cl)) {
        assign("BOOT35_PANEL", panel, envir=.GlobalEnv)
        assign("BOOT35_ARGS", args, envir=.GlobalEnv)
        parallel::clusterExport(cl, c("BOOT35_PANEL","BOOT35_ARGS"), envir=.GlobalEnv)
        parallel::parLapplyLB(cl, todo, function(j) {
          a <- .GlobalEnv$BOOT35_ARGS
          stage35_universal_bootstrap_one(j=as.integer(j), panel=.GlobalEnv$BOOT35_PANEL,
            active_nodes=a$active_nodes, max_k=a$max_k, round=a$round, cohort=a$cohort,
            imp_id=a$imp_id, nsimul=a$nsimul, seed=a$seed, key=a$key, folder=a$folder,
            cluster_boot=a$cluster_boot)
        })
        parallel::clusterEvalQ(cl, { rm(list=intersect(ls(.GlobalEnv), c("BOOT35_PANEL","BOOT35_ARGS")), envir=.GlobalEnv); gc(); NULL })
      } else {
        for (j in todo) {
          stage35_universal_bootstrap_one(j=j, panel=panel, active_nodes=args$active_nodes,
            max_k=args$max_k, round=args$round, cohort=args$cohort, imp_id=args$imp_id,
            nsimul=args$nsimul, seed=args$seed, key=args$key, folder=args$folder,
            cluster_boot=args$cluster_boot)
        }
      }
    }
    recs <- lapply(seq_len(B), stage35_universal_read, key=key, cohort=tag, imp_id=imp, folder=folder)
    if (any(vapply(recs, is.null, logical(1)))) stop("Incomplete universal checkpoints for ", tag, " imp ", imp)
    b <- rbindlist(lapply(recs, `[[`, "result"), use.names=TRUE, fill=TRUE)
    b[, `:=`(cohort=tag, imp_id=as.integer(imp))]
    saveRDS(list(cohort=tag, imp_id=imp, key=key, B=B, nsimul=nsim_boot, result=b),
            file.path("outputs/tables", sprintf("stage3_5_universal_bootstrap_%s_imp%d.rds", tag, imp)))
    cat(sprintf("  imp %d complete rows %d\n", imp, nrow(b))); flush.console()
    rm(panel); invisible(gc())
  }
  rm(dt); invisible(gc())
}
if (!is.null(cl)) parallel::stopCluster(cl)
audit_write("outputs/audit_logs/stage3_5_universal_run.json", list(
  stage="3.5_B2_universal", nsim_point=nsim_point, nsim_bootstrap=nsim_boot,
  B_single=B_single, B_per_imp=B_per_imp, nworkers=nworkers,
  note="Universal M1_clin/M2_clin applied to both disadvantaged and advantaged groups; same bootstrap draws as Stage 3; CHARLS M2_universal=M1_universal because MVPA inactive."
))
cat("Stage 3.5 B2_universal complete.\n")
