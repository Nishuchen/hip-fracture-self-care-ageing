source("R/stage5_adl.R")
jobs <- list()
events <- list()
for(co in s5meta$cohort) {
  d <- s5meta[cohort==co]
  for(i in seq_len(d$n_imp)){
    a <- s5args(co,i)
    x <- s5data(a)
    assert_cdm_valid(x,co,active_nodes=a$active)
    if (i==1L) {
      first <- x[,.(id,k,y_comp,y_hipfx,d_death)]
      ev <- x[,.(cohort=co,n=sum(k==0),intervals=max(k),n_imp=d$n_imp,
                 y_comp=sum(y_comp),y_hipfx=sum(y_hipfx),y_adl_nonfx=sum(y_adl_nonfx),
                 deaths=sum(d_death),adl_competitors=sum(competing_adl))]
      ev[, ':='(comp_pct=100*y_comp/n,hip_pct=100*y_hipfx/n,adl_pct=100*y_adl_nonfx/n,
                 hip_share_pct=100*y_hipfx/y_comp,adl_share_pct=100*y_adl_nonfx/y_comp)]
      stopifnot(ev$n==d$n_ids,ev$y_comp*d$n_imp==d$y_comp_events,ev$y_hipfx*d$n_imp==d$y_hipfx_events,
                ev$deaths*d$n_imp==d$d_death_events, ev$y_comp==ev$y_hipfx+ev$y_adl_nonfx)
      events[[co]] <- ev
    } else stopifnot(identical(first,x[,.(id,k,y_comp,y_hipfx,d_death)]))
    files <- c(d$path,"R/stage5_adl.R","R/common.R","R/engine_stage2.R","R/engine_stage3.R",
               "R/stage3_5_universal.R","R/stage3_7_utils.R","R/stage3_fast_patch.R","config/protocol_route2.yaml")
    a$key <- digest::digest(list(args=a,hashes=tools::md5sum(files),gformula=packageVersion("gfoRmula")),algo="sha256")
    a$folder <- file.path("outputs/checkpoints/stage5_adl",co,paste0("imp",i),substr(a$key,1,16))
    dir.create(a$folder,recursive=TRUE,showWarnings=FALSE)
    jobs[[paste(co,i,sep="_")]] <- a
  }
}
ev <- rbindlist(events)
print(ev); s5write(ev,"events")
stopifnot(sum(ev$n)==sum(as.numeric(gsub(",","",unlist(fread("outputs/tables/stage3_5_table1_baseline.csv")[1,.SD,.SDcols=patterns("Overall")])))))
if("counts"%in%commandArgs(TRUE)) quit(save="no")
wd <- normalizePath(getwd(),winslash="/")
run_stage5 <- function(){
  nw <- max(1L,min(18L,as.integer(Sys.getenv("STAGE5_WORKERS","16"))))
  cl <- parallel::makePSOCKcluster(nw)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl,"wd",envir=.GlobalEnv)
  parallel::clusterEvalQ(cl,{setwd(wd);source("R/stage5_adl.R");NULL})
  cal <- rbindlist(parallel::parLapplyLB(cl,jobs,s5calibrate))
  s5write(cal,"calibration")
  print(cal[,.(max_pp=max(abs_diff_pp)),by=cohort])
  stopifnot(all(is.finite(cal$abs_diff_pp)),max(cal$abs_diff_pp)<2)
  parallel::parLapplyLB(cl,jobs,function(a){
    assign("spec",a,envir=.GlobalEnv)
    assign("panel",s5data(a),envir=.GlobalEnv)
    s5run(0L)
  })
  message("Points complete")
  for(a in jobs) {
    message(Sys.time(),"  ",a$co," imp ",a$i,"  B=",a$B)
    parallel::clusterCall(cl,function(v){
      assign("spec",v,envir=.GlobalEnv);assign("panel",s5data(v),envir=.GlobalEnv);invisible(gc());NULL
    },a)
    ok <- parallel::parLapplyLB(cl,seq_len(a$B),s5run,chunk.size=1L)
    stopifnot(all(unlist(ok)))
  }
  audit_write("outputs/audit_logs/stage5_adl_run.json",list(
    stage="5.0",workers=nw,engine="outer Windows PSOCK, single-threaded inner gformula nsamples=0, transient paths for group risks only",
    event="first composite without concurrent hip fracture",competitors="death or fracture",nsim_point=30000L,
    nsim_boot=10000L,nsim_calibration=50000L,units="households in CHARLS, participants elsewhere",jobs=jobs))
}
run_stage5()
