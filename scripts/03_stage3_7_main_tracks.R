# Stage 3.7 modules 1, 2, 4: HRS non-Hispanic White, SHARE welfare-regime split,
# and SHARE/HRS hip-fracture Layer B; point + bounded bootstrap with checkpoints.
source("R/common.R"); source("R/qc_assertions.R")
source("R/engine_stage2.R"); source("R/engine_stage3.R")
source("R/stage3_5_universal.R"); source("R/stage3_fast_patch.R"); source("R/stage3_7_utils.R")
rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector=TRUE)
model_rounds <- rounds_json$model_rounds
seed0 <- as.integer(protocol$estimation$seed)
nsim_point <- 30000L; nsim_boot <- 10000L
nworkers <- as.integer(Sys.getenv("STAGE3_WORKERS", unset="18")); if (is.na(nworkers)) nworkers <- 18L
nworkers <- max(1L, min(nworkers, 18L))
dir.create("outputs/checkpoints/stage3_7", recursive=TRUE, showWarnings=FALSE)
dir.create("outputs/tables", recursive=TRUE, showWarnings=FALSE)

# ---- SHARE country audit ----
share_h <- haven::read_dta(file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$share,
  cohorts$cohorts$share$source$raw_subdir, "Harmonized SHARE/H_SHARE_f2.dta"),
  col_select=tidyselect::any_of(c("mergeid","country")))
share_h <- as.data.table(share_h)
share_h[, country_num := as.integer(country)]
share_pp <- readRDS("data/02_cdm_person_period/share_pp.rds")
base_ids <- share_pp[imp_id==1L & k==0L, id]
ev <- share_pp[imp_id==1L, .(ever_comp=as.integer(any(y_comp==1L)), ever_hip=as.integer(any(y_hipfx==1L)),
                             ever_death=as.integer(any(d_death==1L))), by=id]
cmeta <- share_h[mergeid %in% base_ids, .(id=mergeid, country_num)]
cmeta <- merge(cmeta, ev, by="id", all.x=TRUE)
country_lab <- c(`11`="Austria",`12`="Germany",`13`="Sweden",`14`="Netherlands",`15`="Spain",
  `16`="Italy",`17`="France",`18`="Denmark",`19`="Greece",`20`="Switzerland",`23`="Belgium",
  `25`="Israel",`28`="Czech Republic",`29`="Poland",`30`="Ireland",`31`="Luxembourg",
  `32`="Hungary",`33`="Portugal",`34`="Slovenia",`35`="Estonia",`47`="Croatia",`48`="Lithuania",
  `51`="Bulgaria",`53`="Cyprus",`55`="Finland",`57`="Latvia",`59`="Malta",`61`="Romania",`63`="Slovakia")
high_ids <- c(11L,12L,13L,14L,17L,18L,20L,23L) # high-welfare N/W Europe present in SHARE W4-W8 >=65
south_ids <- c(15L,16L,28L,29L,32L,33L,34L,35L) # S/E Europe present
cmeta[, group := fifelse(country_num %in% high_ids, "SHARE_high_welfare",
                       fifelse(country_num %in% south_ids, "SHARE_south_east", "Other"))]
country_tab <- cmeta[, .(country=unname(country_lab[as.character(country_num[1L])]),
  country_code=country_num[1L], welfare_group=group[1L], n=.N,
  y_comp_events=sum(ever_comp,na.rm=TRUE), y_hipfx_events=sum(ever_hip,na.rm=TRUE),
  deaths=sum(ever_death,na.rm=TRUE)), by=country_num][order(-n)]
setcolorder(country_tab, c("country","country_code","welfare_group","n","y_comp_events","y_hipfx_events","deaths"))
write_table_audited(country_tab, "outputs/tables/stage3_7_share_country_counts.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_7_share_country_audit.json", list(
  stage="3.7_SHARE_country_audit", source="H_SHARE_f2.dta country (haven-labelled); baseline >=65 enrolled in Stage 2 SHARE CDM",
  high_welfare=list(countries=country_tab[welfare_group=="SHARE_high_welfare", country],
                    n=sum(country_tab[welfare_group=="SHARE_high_welfare", n]),
                    y_comp_events=sum(country_tab[welfare_group=="SHARE_high_welfare", y_comp_events])),
  south_east=list(countries=country_tab[welfare_group=="SHARE_south_east", country],
                  n=sum(country_tab[welfare_group=="SHARE_south_east", n]),
                  y_comp_events=sum(country_tab[welfare_group=="SHARE_south_east", y_comp_events])),
  note="Greece (19), Israel (25), Ireland (30), Luxembourg (31) etc. had zero eligible baseline observations in the W4-W8 >=65 enrolled CDM and therefore are not in either track; exact observed country lists recorded here."
))
# Stop here when only the inputs for the joint analysis are requested.
if ("--inputs-only" %in% commandArgs(trailingOnly=TRUE)) quit(save="no")

high_share_ids <- cmeta[group=="SHARE_high_welfare", id]
south_share_ids <- cmeta[group=="SHARE_south_east", id]

# ---- HRS non-Hispanic White IDs ----
hrs_rand <- haven::read_dta(file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$hrs,
  cohorts$cohorts$hrs$source$raw_subdir, cohorts$cohorts$hrs$files$longitudinal),
  col_select=tidyselect::any_of(c("hhidpn","raracem","rahispan")))
hrs_rand <- as.data.table(hrs_rand)
white_ids <- as.character(hrs_rand[as.integer(raracem)==1L & as.integer(rahispan)==0L, hhidpn])
hrs_pp <- readRDS("data/02_cdm_person_period/hrs_pp.rds")
white_ids <- intersect(white_ids, unique(hrs_pp[k==0L, id]))
audit_write("outputs/audit_logs/stage3_7_hrs_white_subset.json", list(
  stage="3.7_HRS_white_subset", definition="RAND raracem==1 (White) & rahispan==0 (non-Hispanic)",
  baseline_n=length(white_ids), rows=hrs_pp[id %in% white_ids, .N],
  source_headers=c("raracem","rahispan")
))

# ---- module definitions ----
defs <- list(
  hrs_white = list(module="M1", cohort="HRS non-Hispanic White", file="hrs_pp.rds", ids=white_ids,
    active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, round=as.integer(model_rounds$hrs),
    outcome="y_comp", B_single=200L, B_per_imp=40L),
  share_high = list(module="M2", cohort="SHARE high-welfare", file="share_pp.rds", ids=high_share_ids,
    active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, round=as.integer(model_rounds$share),
    outcome="y_comp", B_single=200L, B_per_imp=40L),
  share_south = list(module="M2", cohort="SHARE south/east", file="share_pp.rds", ids=south_share_ids,
    active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, round=as.integer(model_rounds$share),
    outcome="y_comp", B_single=200L, B_per_imp=40L),
  share_hip = list(module="M4", cohort="SHARE hip fracture", file="share_pp.rds", ids=NULL,
    active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, round=as.integer(model_rounds$share),
    outcome="y_hipfx", B_single=200L, B_per_imp=40L),
  hrs_hip = list(module="M4", cohort="HRS hip fracture", file="hrs_pp.rds", ids=NULL,
    active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, round=as.integer(model_rounds$hrs),
    outcome="y_hipfx", B_single=200L, B_per_imp=40L)
)
only <- Sys.getenv("STAGE37_ONLY", unset="")
if (nzchar(only)) defs <- defs[intersect(names(defs), strsplit(only, ",", fixed=TRUE)[[1]])]

# cache cohort CDMs
cdm_cache <- list()
get_cdm <- function(file) {
  if (!file %in% names(cdm_cache)) cdm_cache[[file]] <<- readRDS(file.path("data/02_cdm_person_period", file))
  cdm_cache[[file]]
}
# ---- point estimates ----
for (tag in names(defs)) {
  d <- defs[[tag]]
  pfile <- file.path("outputs/tables", paste0("stage3_7_point_imp_", tag, ".rds"))
  if (file.exists(pfile)) { cat("point existing", tag, "\n"); next }
  dt <- get_cdm(d$file)
  if (!is.null(d$ids)) dt <- dt[id %in% d$ids]
  imps <- sort(unique(dt$imp_id))
  plist <- list()
  for (imp in imps) {
    dd <- dt[imp_id==imp]
    if (tag %in% c("share_high","share_south","share_hip","share_high")) {
      if (is.factor(dd$edu_lvl)) {
        lev <- levels(dd$edu_lvl); rare <- intersect(c("95","97"), lev)
        if (length(rare)) dd[, edu_lvl := factor(ifelse(as.character(edu_lvl) %in% rare, "Unknown", as.character(edu_lvl)),
                                               levels=unique(c(setdiff(lev,rare),"Unknown")))]
      }
    }
    t0 <- proc.time()[3]
    z <- s37_fit_all(dd, d$active, d$max_k, d$round, d$outcome, nsimul=nsim_point,
                     seed=seed0 + 31000L + 100L*match(tag,names(defs)) + 7L*imp)
    rowsA <- copy(z$layerA)[, `:=`(cohort=d$cohort, imp_id=as.integer(imp), module=d$module)]
    rowsB <- copy(z$layerB_main)[, `:=`(cohort=d$cohort, imp_id=as.integer(imp), module=d$module)]
    rowsU <- copy(z$layerB_universal)[, `:=`(cohort=d$cohort, imp_id=as.integer(imp), module=d$module)]
    plist[[as.character(imp)]] <- list(layerA=rowsA, layerB_main=rowsB, layerB_universal=rowsU)
    cat(sprintf("POINT %s imp %d elapsed %.1fs\n", tag, imp, proc.time()[3]-t0)); flush.console()
    rm(dd); invisible(gc())
  }
  saveRDS(list(tag=tag, cohort=d$cohort, module=d$module, outcome=d$outcome,
               nsim=nsim_point, n_imp=length(imps), point=plist), pfile)
  rm(dt); invisible(gc())
}

# ---- bootstrap ----
wd <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
cl <- NULL
if (nworkers > 1L) {
  cl <- parallel::makePSOCKcluster(nworkers)
  parallel::clusterExport(cl, "wd", envir=.GlobalEnv)
  parallel::clusterEvalQ(cl, {
    setwd(wd); data.table::setDTthreads(1L)
    suppressPackageStartupMessages({ library(data.table); library(gfoRmula); library(jsonlite) })
    source("R/common.R"); source("R/qc_assertions.R"); source("R/engine_stage2.R")
    source("R/engine_stage3.R"); source("R/stage3_5_universal.R"); source("R/stage3_fast_patch.R")
    source("R/stage3_7_utils.R"); NULL
  })
}
for (tag in names(defs)) {
  d <- defs[[tag]]; dt <- get_cdm(d$file); if (!is.null(d$ids)) dt <- dt[id %in% d$ids]
  imps <- sort(unique(dt$imp_id))
  B <- if (length(imps) > 1L) d$B_per_imp else d$B_single
  cat("\nBOOT", tag, "outcome", d$outcome, "imps", length(imps), "B/imp", B, "nsim", nsim_boot, "\n")
  for (imp in imps) {
    panel <- dt[imp_id==imp]
    if (grepl("^share", tag) && is.factor(panel$edu_lvl)) {
      lev <- levels(panel$edu_lvl); rare <- intersect(c("95","97"), lev)
      if (length(rare)) panel[, edu_lvl := factor(ifelse(as.character(edu_lvl) %in% rare, "Unknown", as.character(edu_lvl)),
                                                  levels=unique(c(setdiff(lev,rare),"Unknown")))]
    }
    key <- digest::digest(list(stage="3.7_bootstrap", tag=tag, imp_id=as.integer(imp), outcome=d$outcome,
      round=as.integer(d$round), nsim=as.integer(nsim_boot), B=as.integer(B), seed=seed0,
      ids_hash=digest::digest(sort(unique(panel$id))),
      file_md5=unname(tools::md5sum(file.path("data/02_cdm_person_period", d$file))),
      engine_md5=tools::md5sum(c("R/engine_stage2.R","R/engine_stage3.R","R/qc_assertions.R","R/common.R","R/stage3_5_universal.R","R/stage3_7_utils.R")),
      config_md5=tools::md5sum(c("config/protocol_route2.yaml","config/cohorts.yaml"))), algo="sha256")
    folder <- file.path("outputs/checkpoints/stage3_7", tag, sprintf("imp%d", imp), substr(key,1,16))
    dir.create(folder, recursive=TRUE, showWarnings=FALSE)
    jobs <- seq_len(B)
    have <- vapply(jobs, function(j) !is.null(s37_bootstrap_read(j, key, tag, imp, d$outcome, folder)), logical(1))
    todo <- jobs[!have]
    cat(sprintf("  imp %d: %d/%d existing; running %d\n", imp, sum(have), B, length(todo))); flush.console()
    if (length(todo)) {
      args <- list(active_nodes=d$active, max_k=d$max_k, round=d$round, outcome=d$outcome,
                   cohort=tag, imp_id=as.integer(imp), nsimul=nsim_boot,
                   seed=as.integer(seed0 + 10000L*as.integer(imp)), key=key, folder=folder)
      if (!is.null(cl)) {
        assign("B37_PANEL", panel, envir=.GlobalEnv); assign("B37_ARGS", args, envir=.GlobalEnv)
        parallel::clusterExport(cl, c("B37_PANEL","B37_ARGS"), envir=.GlobalEnv)
        parallel::parLapplyLB(cl, todo, function(j) {
          a <- .GlobalEnv$B37_ARGS
          s37_bootstrap_one(j=as.integer(j), panel=.GlobalEnv$B37_PANEL,
            active_nodes=a$active_nodes, max_k=a$max_k, round=a$round, outcome=a$outcome,
            cohort=a$cohort, imp_id=a$imp_id, nsimul=a$nsimul, seed=a$seed, key=a$key, folder=a$folder)
        })
        parallel::clusterEvalQ(cl, { rm(list=intersect(ls(.GlobalEnv), c("B37_PANEL","B37_ARGS")), envir=.GlobalEnv); gc(); NULL })
      } else {
        for (j in todo) s37_bootstrap_one(j=j, panel=panel, active_nodes=args$active_nodes, max_k=args$max_k,
          round=args$round, outcome=args$outcome, cohort=tag, imp_id=imp, nsimul=args$nsimul,
          seed=args$seed, key=key, folder=folder)
      }
    }
    recs <- lapply(seq_len(B), s37_bootstrap_read, key=key, cohort=tag, imp_id=imp, outcome=d$outcome, folder=folder)
    if (any(vapply(recs, is.null, logical(1)))) stop("Incomplete checkpoints: ", tag, " imp ", imp)
    bA <- rbindlist(lapply(recs, `[[`, "layerA"), use.names=TRUE, fill=TRUE)
    bB <- rbindlist(lapply(recs, `[[`, "layerB_main"), use.names=TRUE, fill=TRUE)
    bU <- rbindlist(lapply(recs, `[[`, "layerB_universal"), use.names=TRUE, fill=TRUE)
    saveRDS(list(tag=tag, cohort=d$cohort, module=d$module, outcome=d$outcome,
                 imp_id=as.integer(imp), key=key, B=B, nsim=nsim_boot,
                 layerA=bA, layerB_main=bB, layerB_universal=bU),
            file.path("outputs/tables", sprintf("stage3_7_boot_%s_imp%d.rds", tag, imp)))
    cat(sprintf("  imp %d complete rows A/B/U %d/%d/%d\n", imp, nrow(bA), nrow(bB), nrow(bU))); flush.console()
    rm(panel); invisible(gc())
  }
  rm(dt); invisible(gc())
}
if (!is.null(cl)) parallel::stopCluster(cl)
audit_write("outputs/audit_logs/stage3_7_main_tracks_run.json", list(
  stage="3.7_main_tracks_bootstrap", nsim_point=nsim_point, nsim_bootstrap=nsim_boot,
  B_single=200L, B_per_imp=40L, nworkers=nworkers,
  tags=names(defs), note="One combined g-formula fit per replicate with M1/M2 stochastic + universal M1/M2 clinical specs; primary Stage 3/3.5 outputs untouched."
))
cat("Stage 3.7 main tracks complete.\n")
