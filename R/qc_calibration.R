# Conditional on being at risk just before the current wave. A person who dies
# or has the endpoint at k is still observed at k, not lost to follow-up.
CAL_METRICS <- c(NODE_NAMES,'d_death','death_cif','y_comp')
ipcw_panel <- function(dt) {
  x <- copy(dt); setorder(x,id,k)
  x[,seen_next:=as.integer(!is.na(shift(k,type='lead'))),by=id]
  eligible <- which(x$k<4L & x$y_comp==0L & x$d_death==0L)
  train <- x[eligible]
  x[,p_retain:=1]
  if (any(train$seen_next==0L)) {
    if (!all(train[,sum(seen_next)>0L,by=k]$V1)) stop('No retention support at a wave')
    terms <- c(BASE_NAMES,NODE_NAMES)
    terms <- terms[vapply(train[,..terms],uniqueN,integer(1))>1L]
    model <- glm(reformulate(c('factor(k)',terms),'seen_next'),family=binomial(),data=train)
    pr <- fitted(model)
    if (!isTRUE(model$converged) || length(pr)!=nrow(train) || any(!is.finite(pr)) || any(pr<=0))
      stop('IPCW retention model failed or lacks positivity')
    set(x, i=eligible, j='p_retain',value=unname(pr))
  }
  x[,ipcw:=sample_wt/shift(cumprod(p_retain),fill=1),by=id]
  if (any(!is.finite(x$ipcw) | x$ipcw<=0)) stop('Invalid IPCW')
  x
}
observed_course <- function(dt) {
  x <- ipcw_panel(dt)
  obs <- x[,c(lapply(.SD,weighted.mean,w=ipcw),list(
      d_death=weighted.mean(d_death,ipcw),
      h_y=weighted.mean(y_comp*(1L-d_death),ipcw),
      n_risk=.N,ipcw_max=max(ipcw),ess=sum(ipcw)^2/sum(ipcw^2))),by=k,.SDcols=NODE_NAMES]
  setorder(obs,k)
  obs[,prior:=shift(cumprod(1-h_y-d_death),fill=1)]
  obs[,`:=`(y_comp=cumsum(prior*h_y),death_cif=cumsum(prior*d_death))]
  obs
}
simulated_course <- function(sim) {
  # NICE continues counterfactual covariates beyond simulated failure. Weight by
  # survival to START of wave, not final survival and not simulated row counts.
  setorder(sim,id,k)
  sim[,prior:=fifelse(k==0,1,shift(prodp0*prodd0,fill=1))]
  sc <- sim[,c(lapply(.SD,weighted.mean,w=prior),list(d_death=weighted.mean(Pd,prior),
       death_inc=mean(prior*Pd),y_comp=mean(poprisk))),by=k,.SDcols=NODE_NAMES]
  setorder(sc,k); sc[,death_cif:=cumsum(death_inc)]; sc[,k:=as.integer(k)]
  sc
}
compare_course <- function(dt,sim) {
  obs <- observed_course(dt); sc <- simulated_course(sim)
  stack <- function(x,name) melt(x,id.vars='k',measure.vars=CAL_METRICS,
                                 variable.factor=FALSE,variable.name='metric',value.name=name)
  z <- merge(stack(obs,'ipcw_observed'),stack(sc,'simulated'),by=c('k','metric'),all=TRUE)
  if (nrow(z)!=5L*length(CAL_METRICS) || !setequal(z$k,0:4) || anyNA(z) ||
      any(!is.finite(z$simulated)) || any(!is.finite(z$ipcw_observed))) stop('Incomplete calibration grid')
  z[,abs_diff_pp:=100*abs(simulated-ipcw_observed)]
  list(grid=z,weight_summary=obs[,.(k,n_risk,ipcw_max,ess)])
}
calibration_failures <- function(grid,limit=protocol$qc_gates$natural_course_max_abs_diff_pp) {
  if (!nrow(grid) || any(!is.finite(grid$abs_diff_pp))) stop('Invalid gate data')
  grid[abs_diff_pp>=limit][order(-abs_diff_pp)]
}
plot_calibration <- function(grid,cohort,stem) {
  z <- grid[,.(IPCW=mean(ipcw_observed),NICE=mean(simulated)),by=.(metric,k)]
  z <- melt(z,id.vars=c('metric','k'),variable.name='method',value.name='value')
  labs <- c(cvd_dm_new='CVD / diabetes',joint_pain='Joint pain',fall_prev='Prior fall',mob_lim='Mobility limitation',
            depress_bin='Depression',mvpa='Regular MVPA',d_death='Death hazard',death_cif='Death CIF',y_comp='Composite CIF')
  z[,metric:=factor(labs[metric],levels=unname(labs))]
  p <- ggplot2::ggplot(z,ggplot2::aes(k,100*value,colour=method,shape=method,linetype=method))+
    ggplot2::geom_line(linewidth=.72)+ggplot2::geom_point(size=2)+
    ggplot2::facet_wrap(~metric,scales='free_y',ncol=3)+
    ggplot2::scale_x_continuous(breaks=0:4)+ggplot2::scale_colour_manual(values=c(IPCW='#0B5267',NICE='#BD4C22'))+
    ggplot2::labs(title=paste('Natural course calibration  | ',toupper(cohort)),
      subtitle=sprintf('Maximum absolute gap: %.3f pp   /   gate: < %.1f pp',max(grid$abs_diff_pp),
                        protocol$qc_gates$natural_course_max_abs_diff_pp),
      x='Wave (k)',y='Percent',colour=NULL,shape=NULL,linetype=NULL,
      caption='IPCW: weighted observations     |     NICE: simulated natural course     |     CIF: cumulative incidence')+
    ggplot2::theme_minimal(base_size=11)+ggplot2::theme(legend.position='top',strip.text=ggplot2::element_text(face='bold'),
       plot.title=ggplot2::element_text(face='bold'),panel.grid.minor=ggplot2::element_blank())
  for (ext in c('pdf','png')) ggplot2::ggsave(paste0(stem,'.',ext),plot=p,width=10,height=8,dpi=180,bg='white')
}
qc_calibration <- function(dt,sim,cohort,round=0L,seed=protocol$estimation$seed,stop_on_fail=TRUE) {
  # sim is a table for a single imputation or a list of already reduced grids
  # from calibrate_cohort. Never average away an imputation-specific failure.
  if (is.data.table(sim)) {
    stopifnot(uniqueN(dt$imp_id)==1L)
    bundles <- list(compare_course(dt,sim))
    bundles[[1]]$nsimul <- uniqueN(sim$id)
  } else bundles <- sim
  ids <- sort(unique(dt$imp_id))
  stopifnot(length(ids)==length(bundles),length(ids)>0L)
  combine <- function(name) rbindlist(lapply(seq_along(ids),function(i) copy(bundles[[i]][[name]])[,imp_id:=ids[i]]))
  grid <- combine('grid'); weights <- combine('weight_summary')
  sizes <- unique(vapply(bundles,function(b) as.integer(b$nsimul),integer(1)))
  stopifnot(length(sizes)==1L)
  failures <- calibration_failures(grid)
  passed <- nrow(failures)==0L
  stem <- file.path('outputs/figures',paste0(cohort,'_calibration'))
  plot_calibration(grid,cohort,stem)
  report <- list(cohort=cohort,synthetic=identical(cohort,'synthetic'),passed=passed,
        fingerprint=analysis_fingerprint(cohort,dt),round=round,nsimul=sizes,nsamples=0L,sim_data_b=TRUE,
        threshold_pp=protocol$qc_gates$natural_course_max_abs_diff_pp,max_abs_diff_pp=max(grid$abs_diff_pp),
        comparisons=grid,violations=failures,weights=weights,figure=paste0(stem,'.pdf'))
  audit_write(gate_path(cohort),report,seed)
  audit_write(sub('gate.json$',paste0('round',round,'.json'),gate_path(cohort)),report,seed)
  if (!passed) {
    print(failures)
    if (stop_on_fail) stop('Calibration blocked: ',gate_path(cohort))
  }
  invisible(report)
}
calibrate_cohort <- function(dt,cohort,max_round=3L) {
  assert_cdm_valid(dt,cohort)
  if (!max_round %in% 0:3) stop('Invalid calibration round count')
  for (r in 0:max_round) {
    bundles <- lapply(sort(unique(dt$imp_id)),function(i) {
      d <- dt[imp_id==i]; s <- run_calibration_gate(d,round=r)
      z <- compare_course(d,s); z$nsimul <- uniqueN(s$id); z
    })
    gate <- qc_calibration(dt,bundles,cohort,round=r,stop_on_fail=FALSE)
    if (gate$passed) return(invisible(gate))
  }
  stop('Calibration blocked after ',max_round,' refinements: ',gate_path(cohort))
}
