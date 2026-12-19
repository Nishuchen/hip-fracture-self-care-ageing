# Stage 3.2: outer PSOCK cluster bootstrap with checkpoint/resume and MI pooling.
source("R/common.R")
source("R/qc_assertions.R")
source("R/engine_stage2.R")
source("R/engine_stage3.R")
source("R/stage3_fast_patch.R")

rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector = TRUE)
model_rounds <- rounds_json$model_rounds
seed0 <- as.integer(protocol$estimation$seed)
nsim_boot <- as.integer(cohorts$stage2$stage3$nsimul_bootstrap)
if (is.na(nsim_boot)) nsim_boot <- 10000L
B_single <- as.integer(cohorts$stage2$stage3$n_bootstrap_single_imp)
B_per_imp <- as.integer(cohorts$stage2$stage3$n_bootstrap_per_imp_m5)
if (is.na(B_single)) B_single <- 500L
if (is.na(B_per_imp)) B_per_imp <- 100L
nworkers <- as.integer(cohorts$stage2$stage3$n_workers_max)
if (is.na(nworkers)) nworkers <- 8L
nworkers <- as.integer(Sys.getenv("STAGE3_WORKERS", unset = as.character(nworkers)))
if (is.na(nworkers)) nworkers <- 8L
nworkers <- max(1L, min(nworkers, 18L))
dir.create("outputs/checkpoints/stage3", recursive=TRUE, showWarnings=FALSE)
dir.create("outputs/tables", recursive=TRUE, showWarnings=FALSE)

defs <- list(
  charls = list(file="charls_pp.rds", active=c("fall_prev","mob_lim","depress_bin"), max_k=4L, cluster=FALSE),
  elsa = list(file="elsa_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, cluster=FALSE),
  share = list(file="share_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, cluster=FALSE),
  hrs = list(file="hrs_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, cluster=FALSE),
  share_4y = list(file="share_4y_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, cluster=FALSE)
)
# CHARLS cluster bootstrap: household prefix of 12-digit id; resample households and keep all members.
defs$charls$cluster <- TRUE
only <- Sys.getenv("STAGE3_ONLY", unset="")
if (nzchar(only)) defs <- defs[intersect(names(defs), strsplit(only, ",", fixed=TRUE)[[1]])]

wd <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
cl <- NULL
if (nworkers > 1L) {
  cl <- parallel::makePSOCKcluster(nworkers)
  parallel::clusterExport(cl, "wd", envir = .GlobalEnv)
  parallel::clusterEvalQ(cl, {
    setwd(wd)
    suppressPackageStartupMessages({ library(data.table); library(gfoRmula); library(jsonlite) })
    source("R/common.R"); source("R/qc_assertions.R")
    source("R/engine_stage2.R"); source("R/stage3_calibration.R"); source("R/engine_stage3.R")
    source("R/stage3_fast_patch.R")
    data.table::setDTthreads(1L)
    NULL
  })
}

all_meta <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]
  rr <- as.integer(model_rounds[[tag]])
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))
  imps <- sort(unique(dt$imp_id))
  B <- if (length(imps) > 1L) B_per_imp else B_single
  cat("\n=== Stage 3.2 bootstrap:", tag, "round", rr, "imps", length(imps),
      "B/imp", B, "nsim", nsim_boot, "workers", nworkers, "===\n")
  cat("   cluster unit:", if (isTRUE(d$cluster)) "household (CHARLS id prefix 1-9)" else "individual id", "\n")
  for (imp in imps) {
    panel <- dt[imp_id == imp]
    rare_collapsed <- character()
    if (tag %in% c("share", "share_4y") && is.factor(panel$edu_lvl)) {
      # SHARE ISCED code 95 has only 5 baseline respondents with k>0 rows;
      # a bootstrap sample can omit them while retaining baseline-only level-95
      # rows, producing a glm "new levels" error. Collapse rare codes to Unknown
      # in bootstrap panels only; point estimates retain the original factor.
      lev <- levels(panel$edu_lvl)
      rare <- intersect(c("95", "97"), lev)
      if (length(rare)) {
        rare_collapsed <- rare
        keep_lev <- setdiff(lev, rare)
        panel[, edu_lvl := factor(ifelse(as.character(edu_lvl) %in% rare, "Unknown", as.character(edu_lvl)),
                                  levels = unique(c(keep_lev, "Unknown")))]
      }
    }
    key <- digest::digest(list(stage="3_bootstrap", cohort=tag, imp_id=as.integer(imp),
      model_round=as.integer(rr), nsimul=as.integer(nsim_boot), B=as.integer(B),
      seed=seed0, cluster=isTRUE(d$cluster),
      file_md5=unname(tools::md5sum(file.path("data/02_cdm_person_period", d$file))),
      engine_md5=tools::md5sum(c("R/engine_stage2.R","R/engine_stage3.R","R/qc_assertions.R","R/common.R")),
      config_md5=tools::md5sum(c("config/protocol_route2.yaml","config/cohorts.yaml"))), algo="sha256")
    folder <- file.path("outputs/checkpoints/stage3", tag, sprintf("imp%d", imp), substr(key, 1L, 16L))
    dir.create(folder, recursive=TRUE, showWarnings=FALSE)
    jobs <- seq_len(B)
    have <- vapply(jobs, function(j) !is.null(stage3_bootstrap_read(j, key, tag, imp, folder)), logical(1))
    todo <- jobs[!have]
    cat(sprintf("  imp %d: %d/%d existing; running %d jobs\n", imp, sum(have), B, length(todo)))
    flush.console()
    if (length(todo)) {
      args <- list(active_nodes=d$active, max_k=d$max_k, round=as.integer(rr),
                   cohort=tag, imp_id=as.integer(imp), nsimul=as.integer(nsim_boot),
                   seed=as.integer(seed0 + 10000L*as.integer(imp)), key=key, folder=folder,
                   cluster_boot=isTRUE(d$cluster))
      if (!is.null(cl)) {
        assign("BOOT_PANEL", panel, envir=.GlobalEnv)
        assign("BOOT_ARGS", args, envir=.GlobalEnv)
        parallel::clusterExport(cl, c("BOOT_PANEL","BOOT_ARGS"), envir=.GlobalEnv)
        res <- parallel::parLapplyLB(cl, todo, function(j) {
          a <- .GlobalEnv$BOOT_ARGS
          stage3_bootstrap_one(j=as.integer(j), panel=.GlobalEnv$BOOT_PANEL,
            active_nodes=a$active_nodes, max_k=a$max_k, round=a$round, cohort=a$cohort,
            imp_id=a$imp_id, nsimul=a$nsimul, seed=a$seed, key=a$key, folder=a$folder,
            cluster_boot=a$cluster_boot)
        })
        parallel::clusterEvalQ(cl, { rm(list=intersect(ls(.GlobalEnv), c("BOOT_PANEL","BOOT_ARGS")), envir=.GlobalEnv); gc(); NULL })
      } else {
        for (j in todo) {
          stage3_bootstrap_one(j=j, panel=panel, active_nodes=args$active_nodes,
            max_k=args$max_k, round=args$round, cohort=args$cohort, imp_id=args$imp_id,
            nsimul=args$nsimul, seed=args$seed, key=args$key, folder=args$folder,
            cluster_boot=args$cluster_boot)
        }
      }
    }
    recs <- lapply(seq_len(B), stage3_bootstrap_read, key=key, cohort=tag, imp_id=imp, folder=folder)
    if (any(vapply(recs, is.null, logical(1)))) stop("Incomplete bootstrap checkpoints for ", tag, " imp ", imp)
    bA <- data.table::rbindlist(lapply(recs, `[[`, "layerA"), use.names=TRUE, fill=TRUE)
    bB <- data.table::rbindlist(lapply(recs, `[[`, "layerB"), use.names=TRUE, fill=TRUE)
    bA[, `:=`(cohort=tag, imp_id=as.integer(imp))]
    bB[, `:=`(cohort=tag, imp_id=as.integer(imp))]
    saveRDS(list(cohort=tag, imp_id=imp, key=key, B=B, nsimul=nsim_boot,
                 layerA=bA, layerB=bB),
            file.path("outputs/tables", sprintf("stage3_bootstrap_%s_imp%d.rds", tag, imp)))
    write_table_audited(bA, file.path("outputs/tables", sprintf("stage3_bootstrap_%s_imp%d_layerA.csv", tag, imp)), seed=seed0)
    write_table_audited(bB, file.path("outputs/tables", sprintf("stage3_bootstrap_%s_imp%d_layerB.csv", tag, imp)), seed=seed0)
    cat(sprintf("  imp %d complete: layerA rows %d, layerB rows %d\n", imp, nrow(bA), nrow(bB)))
    flush.console()
    rm(panel); invisible(gc())
  }
  all_meta[[tag]] <- list(cohort=tag, model_round=rr, n_imp=length(imps), B_per_imp=B,
                          total_replicates=length(imps)*B, nsimul=nsim_boot,
                          cluster_unit=if (isTRUE(d$cluster)) "household" else "individual")
}
if (!is.null(cl)) parallel::stopCluster(cl)
audit_write("outputs/audit_logs/stage3_bootstrap_run.json", list(
  stage="3.2_bootstrap", n_workers=nworkers, nsimul_bootstrap=nsim_boot,
  seeds=list(base=seed0), cohorts=all_meta,
  note="PSOCK outer resampling; checkpoints per replicate; CHARLS household-cluster bootstrap; no individual IDs saved"
))
cat("Stage 3.2 bootstrap raw replicates complete.\n")
