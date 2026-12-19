# All entry points are run from the repository root, never from a data folder.
if (!file.exists('config/cohorts.yaml')) stop('Run from the ortho-tte-engine root')
source('R/library.R')
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
protocol <- yaml::read_yaml('config/protocol_direction1.yaml')
cohorts <- yaml::read_yaml('config/cohorts.yaml')
stopifnot(identical(cohorts$pooling_mode,'parallel_only'),
          protocol$qc_gates$natural_course_max_abs_diff_pp == 2,
          protocol$estimation$bootstrap_resamples == 500L)
selected_cohorts <- function(args=commandArgs(trailingOnly=TRUE)) {
  valid <- names(cohorts$cohorts)
  if (!length(args)) return(valid)
  if (!all(args %in% valid)) stop('Expected one or more of: ',paste(valid,collapse=' '))
  unique(args)
}
for (d in file.path('outputs',c('audit_logs','checkpoints','figures','tables')))
  dir.create(d, recursive=TRUE, showWarnings=FALSE)

atomic_file <- function(path, writer) {
  dir.create(dirname(path), recursive=TRUE, showWarnings=FALSE)
  tmp <- tempfile(pattern='.tte-', tmpdir=dirname(path), fileext='.tmp')
  on.exit(unlink(tmp),add=TRUE)
  writer(tmp)
  if (!file.rename(tmp,path)) stop('Failed publishing ',path)
  invisible(path)
}
audit_write <- function(path, payload, seed=protocol$estimation$seed) {
  metadata <- list(timestamp=format(Sys.time(), '%Y-%m-%dT%H:%M:%SZ', tz='UTC'), seed=as.integer(seed),
                   sessionInfo=capture.output(sessionInfo()),
                   protocol_md5=unname(tools::md5sum('config/protocol_direction1.yaml')))
  if (length(intersect(names(metadata), names(payload)))) stop('Reserved audit metadata key')
  atomic_file(path, function(p) jsonlite::write_json(c(metadata,payload),p,auto_unbox=TRUE,
                    pretty=TRUE, digits=NA, na='null', null='null', dataframe='rows'))
}
write_table_audited <- function(dt,path,seed=protocol$estimation$seed) {
  stopifnot(is.data.frame(dt), !any(c('id','raw_id') %in% names(dt)))
  atomic_file(path, function(p) fwrite(dt,p,na='NA'))
  tag <- tools::file_path_sans_ext(basename(path))
  audit_write(file.path('outputs','audit_logs',paste0(tag,'_table.json')),
              list(file=path,rows=nrow(dt),columns=names(dt),sha256=digest::digest(file=path,algo='sha256')),seed)
}
load_cdm <- function(cohort) {
  stopifnot(length(cohort)==1L,cohort %in% names(cohorts$cohorts))
  dt <- readRDS(file.path('data/02_cdm_person_period',paste0(cohort,'_pp.rds')))
  setDT(dt)
  if (!exists('assert_cdm_valid',mode='function')) source('R/qc_assertions.R')
  assert_cdm_valid(dt)
  if ('cohort' %in% names(dt) && !all(dt[['cohort']]==cohort)) stop('Cohort mismatch')
  dt
}
analysis_fingerprint <- function(cohort,dt) {
  files <- c('R/common.R','R/qc_assertions.R','R/qc_calibration.R','R/engine_gformula.R',
             'R/interventions_dynamic.R','config/cohorts.yaml','config/protocol_direction1.yaml','renv.lock')
  if (!all(file.exists(files))) stop('Incomplete analysis environment')
  digest::digest(list(cohort=cohort, data=lapply(dt,identity), code=tools::md5sum(files)), algo='sha256')
}
gate_path <- function(cohort) file.path('outputs/audit_logs',paste0(cohort,'_cal_gate.json'))
require_gate <- function(cohort,dt) {
  gate <- jsonlite::read_json(gate_path(cohort),simplifyVector=TRUE)
  if (!isTRUE(gate$passed) || !identical(gate$cohort,cohort) ||
      !identical(gate$fingerprint,analysis_fingerprint(cohort,dt)) ||
      !isTRUE(gate$max_abs_diff_pp < protocol$qc_gates$natural_course_max_abs_diff_pp) ||
      !isTRUE(gate$nsimul == protocol$estimation$mc_size_calibration))
    stop('Missing, failed or stale natural course gate for ',cohort,'; rerun stage 02')
  rows <- gate$comparisons
  expected <- c('cvd_dm_new','joint_pain','fall_prev','mob_lim','depress_bin','mvpa','d_death','death_cif','y_comp')
  if (!is.data.frame(rows) || !all(c('metric','k','imp_id','abs_diff_pp','simulated','ipcw_observed') %in% names(rows)) ||
      nrow(rows)!=5L*length(expected)*uniqueN(dt$imp_id) || anyNA(rows) ||
      anyDuplicated(rows[c('imp_id','metric','k')]) || !setequal(rows$metric,expected) ||
      !setequal(rows$imp_id,unique(dt$imp_id)) || !setequal(rows$k,0:4) ||
      !isTRUE(gate$round %in% 0:3) || !isTRUE(gate$threshold_pp==2) ||
      any(!is.finite(rows$abs_diff_pp)) || any(rows$abs_diff_pp>=gate$threshold_pp) ||
      any(abs(rows$abs_diff_pp-100*abs(rows$ipcw_observed-rows$simulated))>1e-9) ||
      abs(max(rows$abs_diff_pp)-gate$max_abs_diff_pp)>1e-9)
    stop('Incomplete or inconsistent calibration audit: ',cohort)
  invisible(gate)
}
require_main <- function(cohort,dt) {
  gate <- require_gate(cohort,dt)
  info <- jsonlite::read_json(file.path('outputs/audit_logs',paste0(cohort,'_bootstrap.json')),simplifyVector=TRUE)
  B <- if (identical(cohort,'synthetic')) 20L else protocol$estimation$bootstrap_resamples
  if (!identical(info$cohort,cohort) || !identical(info$fingerprint,gate$fingerprint) ||
      !isTRUE(info$model_round==gate$round) || !isTRUE(info$completed==B) ||
      !isTRUE(info$requested==B) || !isTRUE(info$nsimul==protocol$estimation$mc_size_bootstrap) ||
      !identical(info$sim_data_b,FALSE)) stop('Missing or stale main analysis for ',cohort)
  for (suffix in c('strategies','cif')) {
    tag <- paste(cohort,suffix,sep='_')
    tab <- file.path('outputs/tables',paste0(tag,'.csv'))
    log <- jsonlite::read_json(file.path('outputs/audit_logs',paste0(tag,'_table.json')))
    hash <- digest::digest(file=tab,algo='sha256')
    if (!identical(hash,log$sha256) || !identical(hash,info$table_hashes[[suffix]]))
      stop('Stale or modified table: ',tab)
  }
  invisible(gate)
}
