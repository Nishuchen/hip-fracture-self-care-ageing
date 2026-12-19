# Non-iterative conditional expectation (NICE), single cohort, single imputation.
NODE_NAMES <- c('cvd_dm_new','joint_pain','fall_prev','mob_lim','depress_bin','mvpa')
NODE_TYPES <- setNames(c('absorbing',rep('binary',5L)),NODE_NAMES)
BASE_NAMES <- c('age_base','sex','urban_rural','edu_lvl','marital_grp','wealth_q',
                'grip_base_z','bmi_base_grp','comorb_base')

nice_models <- function(baseline,order=NODE_NAMES,round=0L) {
  stopifnot(length(order)==6L, setequal(order,NODE_NAMES),tail(order,1L)=='mvpa', round %in% 0:3)
  extras <- character()
  if (round>=1L) extras <- 'lag1_joint_pain:lag1_mvpa'
  if (round>=2L && 'age_base' %in% baseline) baseline[baseline=='age_base'] <- 'splines::ns(age_base, df=3)'
  if (round>=3L) extras <- c(extras,'lag1_mob_lim:lag1_fall_prev','lag1_depress_bin:lag1_mvpa')
  models <- lapply(seq_along(order), function(j) {
    past <- NODE_NAMES
    # Incidence only among not-yet-affected; lag1_cvd_dm_new would be constant there.
    if (order[j]=='cvd_dm_new') past <- setdiff(past,order[j])
    reformulate(c('factor(k)',baseline,paste0('lag1_',past),order[seq_len(j-1L)],extras),
                response=order[j],env=baseenv())
  })
  # k=0 is structurally event-free. Fit only on k>0. gfoRmula predicts before
  # enforcing restrictions, so map the unused k=0 prediction to the first fitted
  # level; this is exactly factor(k) on all fitted follow-up records.
  terms <- c('factor(pmax(k, 1L))',baseline,order,'lag1_mvpa','lag1_depress_bin',extras)
  list(covparams=list(covmodels=models), ymodel=reformulate(terms,'y_comp',env=baseenv()),
       dmodel=reformulate(terms,'d_death',env=baseenv()))
}

fit_nice <- function(dt,nsimul,seed,compevent_cens=FALSE,cov_order=NODE_NAMES,
                     sim_data_b=FALSE,natural_only=FALSE,workers=1L,round=0L) {
  assert_cdm_valid(dt)
  if (uniqueN(dt$imp_id)!=1L || ('cohort' %in% names(dt) && uniqueN(dt$cohort)!=1L))
    stop('NICE requires a single cohort and a single imputation')
  stopifnot(setequal(unique(dt$k),0:4),length(nsimul)==1L,nsimul>0L,workers>=1L)
  fields <- c('id','k',BASE_NAMES,NODE_NAMES,'y_comp','d_death')
  x <- copy(dt[, ..fields]); setorder(x,id,k)
  if (anyNA(x)) stop('NICE input contains missing values')
  # gfoRmula uses Pr(D) then Pr(Y | D=0). Do not count a competing death
  # as a second observed zero in the conditional outcome GLM.
  x[d_death==1L,y_comp:=NA_integer_]
  baseline <- BASE_NAMES[vapply(x[,..BASE_NAMES],uniqueN,integer(1))>1L]
  models <- nice_models(baseline,cov_order,round)
  intvars <- interventions <- labels <- NULL
  if (!natural_only) {
    intvars <- list('mvpa','mvpa',c('depress_bin','mvpa'))
    interventions <- list(list(c(gfoRmula::static,rep(1L,5L))),list(list(int_dynamic_mvpa)),
                          list(list(int_dynamic_depress),list(int_dynamic_mvpa)))
    labels <- c('S1','S2','S3')
  }
  fit <- gfoRmula::gformula(obs_data=x,id='id',time_name='k',time_points=5L,
    covnames=cov_order,covtypes=unname(NODE_TYPES[cov_order]),covparams=models$covparams,
    basecovs=baseline,histories=c(gfoRmula::lagged),histvars=list(NODE_NAMES),
    outcome_name='y_comp',outcome_type='survival',ymodel=models$ymodel,
    compevent_name='d_death',compevent_model=models$dmodel,compevent_cens=compevent_cens,
    yrestrictions=list(c('k > 0',0)),compevent_restrictions=list(c('k > 0',0)),
    intvars=intvars,interventions=interventions,int_descript=labels,
    nsimul=as.integer(nsimul),nsamples=0L,sim_data_b=sim_data_b,
    seed=as.integer(seed),ci_method='percentile',threads=1L,parallel=workers>1L,
    ncores=if (workers>1L) as.integer(workers) else NA_integer_,show_progress=FALSE)
  risk_table <- as.data.table(fit$result)
  cif <- risk_table[,.(k=as.integer(k),strategy=paste0('S',`Interv.`),risk=`g-form risk`)]
  if (any(!is.finite(cif$risk)) || any(cif$risk<0 | cif$risk>1) || any(cif[k==0L,risk]!=0) ||
      any(cif[,any(diff(risk)< -1e-12),by=strategy]$V1)) stop('Invalid fitted cumulative risk')
  s <- risk_table[k==4L,.(strategy=paste0('S',`Interv.`), risk=`g-form risk`,
      ard=`Risk difference`,rr=`Risk ratio`,coverage=`Aver % Intervened On`/100)]
  # Coverage is actual modifications, counting two changes in one wave only once.
  # Planned person-waves per participant divided by cases averted per participant.
  s[,person_waves_per_prevented:=fifelse(ard<0,5*coverage/(-ard),NA_real_)]
  if (any(!is.finite(s$rr)) || any(!is.finite(s$coverage))) stop('Undefined risk ratio or coverage')
  list(summary=s,cif=cif,natural=if (sim_data_b) fit$sim_data[[1L]] else NULL)
}

run_calibration_gate <- function(dt,nsimul=protocol$estimation$mc_size_calibration,
                                 seed=protocol$estimation$seed,round=0L) {
  fit_nice(dt,nsimul=nsimul,seed=seed,sim_data_b=TRUE,natural_only=TRUE,workers=1L,round=round)$natural
}

# Repeated IDs must become new simulated subjects, while preserving full trajectories.
resample_ids <- function(panel,draw) {
  draws <- data.table(id=draw,clone=sprintf('B%09d',seq_along(draw)))
  ans <- panel[draws,on='id',allow.cartesian=TRUE]
  ans[,id:=clone]; ans[,clone:=NULL]; setorder(ans,id,k)
  ans
}
fit_imputations <- function(panels,nsimul,seed,workers,round,draw=NULL) {
  fits <- lapply(panels,function(d) {
    if (!is.null(draw)) d <- resample_ids(d,draw)
    fit_nice(d,nsimul,seed,workers=workers,round=round,sim_data_b=FALSE)
  })
  # Average risks within each resample before computing non-linear contrasts.
  m <- rbindlist(lapply(fits,`[[`,'summary'))[,.(risk=mean(risk),coverage=mean(coverage)),by=strategy]
  nat <- m[strategy=='S0',risk]
  m[,`:=`(ard=risk-nat,rr=risk/nat)]
  m[,person_waves_per_prevented:=fifelse(ard<0,5*coverage/(-ard),NA_real_)]
  cif <- rbindlist(lapply(fits,`[[`,'cif'))[,.(risk=mean(risk)),by=.(k,strategy)]
  list(summary=m,cif=cif)
}

# Always use independent PSOCK processes, never nested parallelism. A checkpoint
# holds only four aggregate rows; its key binds data, models, lock, RNG and MC size.
bootstrap_one <- function(j,panels,ids,seed,nsimul,round,key,folder) {
  setDTthreads(1L)
  set.seed(seed+j,kind="L'Ecuyer-CMRG")
  draw <- sample(ids,length(ids),replace=TRUE)
  m <- fit_imputations(panels,nsimul,seed+100000L+j,workers=1L,round=round,draw=draw)$summary
  m[,replicate_id:=j]
  rec <- list(key=key,index=j,worker=Sys.getpid(),summary=m)
  atomic_file(file.path(folder,sprintf('boot_%04d.rds',j)),function(p) saveRDS(rec,p))
  invisible(TRUE)
}
read_replicate <- function(j,key,folder) {
  file <- file.path(folder,sprintf('boot_%04d.rds',j))
  if (!file.exists(file)) return(NULL)
  rec <- tryCatch(readRDS(file),error=function(e) NULL)
  if (!is.list(rec) || !identical(rec$key,key) || !identical(rec$index,j) ||
      !is.data.table(rec$summary) || nrow(rec$summary)!=4L ||
      !setequal(rec$summary$strategy,paste0('S',0:3)) || !all(rec$summary$replicate_id==j) ||
      any(!is.finite(unlist(rec$summary[,.(risk,ard,rr,coverage)])))) return(NULL)
  rec
}
point_with_fallback <- function(panels,nsimul,seed,workers,round,fun=fit_imputations) {
  compute <- function(w) fun(panels,nsimul,seed,workers=w,round=round)
  tryCatch({
    a <- compute(workers)
    list(point=a,backend=if (workers>1L) 'gfoRmula PSOCK' else 'single',reason=NULL)
  }, error=function(e) {
    msg <- conditionMessage(e)
    # Never retry substantive fit/data errors as parallelism failures.
    if (workers<2L || !grepl('not found|could not find function|export|PSOCK|socket|connection|找不到|没有.*函数|连接|导出',msg,ignore.case=TRUE)) stop(e)
    message('Worker export failed; single-process inner fit + outer multisession: ',msg)
    list(point=compute(1L),backend='single (PSOCK fallback)',reason=msg)
  })
}
run_gformula_strategies <- function(dt,cohort,B=protocol$estimation$bootstrap_resamples,
    nsimul=protocol$estimation$mc_size_bootstrap,seed=protocol$estimation$seed,
    workers=min(4L,parallelly::availableCores()),resume=TRUE) {
  stopifnot(length(cohort)==1L,cohort %in% c('synthetic',names(cohorts$cohorts)),
            B>=2,B==as.integer(B),workers>=1L,workers==as.integer(workers),nsimul>=1L)
  if (cohort!='synthetic' && (B!=protocol$estimation$bootstrap_resamples || nsimul!=protocol$estimation$mc_size_bootstrap))
    stop('Production resampling and MC sizes are protocol-locked')
  assert_cdm_valid(dt,cohort)
  gate <- require_gate(cohort,dt)
  panels <- split(dt,by='imp_id',keep.by=TRUE)
  ids <- sort(unique(panels[[1L]]$id))
  if (!all(vapply(panels,function(p) setequal(ids,p$id),logical(1)))) stop('Imputations do not share the same subjects')
  nworkers <- as.integer(min(workers,B))
  fit <- point_with_fallback(panels,nsimul,seed,min(nworkers,4L),gate$round)
  key <- digest::digest(list(gate$fingerprint,gate$round,seed,nsimul,'cluster-bootstrap-v1'),algo='sha256')
  folder <- file.path('outputs/checkpoints',cohort,substr(key,1L,20L))
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  jobs <- seq_len(B)
  if (resume) jobs <- jobs[vapply(jobs,function(j) is.null(read_replicate(j,key,folder)),logical(1))]
  if (length(jobs)) {
    old <- future::plan(future::multisession,workers=nworkers)
    on.exit(future::plan(old),add=TRUE)
    future.apply::future_lapply(jobs,bootstrap_one,panels=panels,ids=ids,seed=as.integer(seed),
          nsimul=nsimul,round=gate$round,key=key,folder=folder,future.seed=as.integer(seed),
          future.packages=c('data.table','gfoRmula'),future.scheduling=2L)
  }
  records <- lapply(seq_len(B),read_replicate,key=key,folder=folder)
  if (any(vapply(records,is.null,logical(1)))) stop('Missing, stale or incomplete bootstrap checkpoint')
  boot <- rbindlist(lapply(records,`[[`,'summary'))
  stopifnot(nrow(boot)==4L*B,uniqueN(boot,by=c('strategy','replicate_id'))==nrow(boot))
  summary <- copy(fit$point$summary); cif <- copy(fit$point$cif)
  for (v in c('risk','ard','rr','coverage')) {
    limits <- boot[,.(lo=unname(quantile(get(v),.025)),hi=unname(quantile(get(v),.975))),by=strategy]
    setnames(limits,c('lo','hi'),paste0(v,c('_lo','_hi')))
    summary <- merge(summary,limits,by='strategy')
  }
  tag <- cohort
  summary[,cohort:=tag]; cif[,cohort:=tag]
  setcolorder(summary,c('cohort','strategy','risk','ard','rr','coverage','person_waves_per_prevented'))
  setcolorder(cif,c('cohort','k','strategy','risk'))
  write_table_audited(summary,file.path('outputs/tables',paste0(tag,'_strategies.csv')),seed)
  write_table_audited(cif,file.path('outputs/tables',paste0(tag,'_cif.csv')),seed)
  info <- list(cohort=tag,synthetic=identical(cohort,'synthetic'),fingerprint=gate$fingerprint,
      key=key,model_round=gate$round,n_imputations=length(panels),n_subjects=length(ids),
      point_backend=fit$backend,fallback=fit$reason,bootstrap_backend='future.apply multisession PSOCK; cluster=id',
      workers=nworkers,worker_pids=unique(vapply(records,`[[`,integer(1),'worker')),
      nsamples_inner=0L,sim_data_b=FALSE,requested=B,completed=uniqueN(boot$replicate_id),
      reused=B-length(jobs),nsimul=nsimul,ci_method='percentile',checkpoint_dir=folder,
      table_hashes=lapply(list(strategies='strategies',cif='cif'),function(v)
         digest::digest(file=file.path('outputs/tables',paste0(tag,'_',v,'.csv')),algo='sha256')),
      contrast='risk(strategy) - risk(S0); RR = risk(strategy) / risk(S0)',
      coverage='Fraction of simulated person-waves modified; joint intervention counts once',
      efficiency='5 * coverage / (-ARD) when ARD < 0, else NA')
  audit_write(file.path('outputs/audit_logs',paste0(tag,'_bootstrap.json')),info,seed)
  list(summary=summary,cif=cif,bootstrap=boot,audit=info)
}
