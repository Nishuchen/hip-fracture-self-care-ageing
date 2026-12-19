# Reuse only the Stage 3.7 pooling function, never run the Stage 3.7 entry point.
source("R/stage5_adl.R")
src <- parse(file="scripts/03_stage3_7_pool.R")
isfn <- vapply(src,function(v) is.call(v) && identical(v[[1]],as.name("<-")) && identical(v[[2]],as.name("ci_from_imp")),logical(1))
stopifnot(sum(isfn)==1L); eval(src[[which(isfn)]])
run <- jsonlite::read_json("outputs/audit_logs/stage5_adl_run.json")
stopifnot(length(run$jobs)==12L)
results <- lapply(run$jobs, function(a){
  vals <- lapply(0:a$B,function(j){
    z <- readRDS(file.path(a$folder,sprintf("rep_%04d.rds",j)))
    stopifnot(z$key==a$key,z$rep==j,length(z$values)==3L)
    z$values
  })
  lapply(names(vals[[1]]),function(nm)rbindlist(lapply(vals,"[[",nm)))
})
pool_stage5 <- function(idx) {
  data <- rbindlist(lapply(results,"[[",idx))
  keys <- c("cohort","outcome","contrast",if(idx!=1L)"strategy")
  count <- data[replicate_id>0L,.N,by=keys]
  stopifnot(all(count$N==200L),!anyDuplicated(data,by=c(keys,"imp_id","replicate_id")))
  metrics <- setdiff(names(data),c(keys,"replicate_id","imp_id"))
  out <- ci_from_imp(data[replicate_id==0L],data[replicate_id>0L],keys,metrics)
  out[!is.finite(df_rubin),df_rubin:=NA_real_]
  out[,status:="estimated"]
  if (idx!=1L){
    pad <- copy(out[cohort=="charls"])
    pad[,strategy:=sub("M1","M2",strategy)]
    for (m in setdiff(names(pad),c(keys,"metric","n_imp","status"))) set(pad,j=m,value=NA)
    pad[,status:="NA - MVPA unavailable"]
    out <- rbind(out,pad)
  }
  out
}
A <- pool_stage5(1L); S <- pool_stage5(2L); U <- pool_stage5(3L)
stopifnot(nrow(S[metric=="gap_after" & status=="estimated"])==21L,nrow(A[metric=="rd_total"])==12L,
          nrow(U[metric=="gap_universal" & status=="estimated"])==21L)
s5write(A,"layerA"); s5write(S,"layerB_stoch"); s5write(U,"layerB_universal")
# Re-tabulate paired changes within the frozen hip module. No cross-endpoint paired inference.
hb <- fread("outputs/tables/stage3_7_layerB_stoch_all.csv")[outcome=="y_hipfx"]
hb[,cohort:=tolower(sub(" hip fracture","",cohort))]
changes <- rbindlist(lapply(c("share","hrs"),function(co){
  bfiles <- list.files("outputs/tables",paste0("^stage3_7_boot_",co,"_hip_imp[0-9]+\\.rds$"),full.names=TRUE)
  b <- rbindlist(lapply(bfiles,function(f) {
    o <- readRDS(f);u <- o$layerB_main
    u[, ':='(imp_id=o$imp_id,cohort=co)]
    u
  }))
  p <- readRDS(paste0("outputs/tables/stage3_7_point_imp_",co,"_hip.rds"))
  pt <- rbindlist(lapply(p$point,"[[","layerB_main"))
  pt[,cohort:=co]
  stopifnot(!anyDuplicated(b,by=c("contrast","strategy","imp_id","replicate_id")))
  b[,gap_reduction:=gap_natural-gap_after];pt[,gap_reduction:=gap_natural-gap_after]
  ci_from_imp(pt,b,c("cohort","outcome","contrast","strategy"),c("gap_reduction","gap_after"))
}))
chk <- merge(changes[metric=="gap_after"],hb[metric=="gap_after"],by=c("cohort","contrast","strategy"))
stopifnot(nrow(chk)==12L,max(abs(chk$point.x-chk$point.y))<1e-10,max(abs(chk$lo_percentile.x-chk$lo_percentile.y))<1e-10)
out <- rbindlist(list(S,hb,changes[metric=="gap_reduction"]),fill=TRUE)
compare <- out[cohort%in%c("share","hrs") & strategy=="M2_stoch" & metric%in%c("gap_natural","gap_after","gap_reduction"),
    .(cohort,contrast,outcome,metric,n_boot,estimate_pp=100*point,lower_pp=100*lo_percentile,upper_pp=100*hi_percentile)]
stopifnot(nrow(compare)==36L,all(compare$n_boot==200L),!anyNA(compare))
setorder(compare,contrast,cohort,outcome,metric)
s5write(compare,"vs_hipfx_M2"); print(compare)
audit_write("outputs/audit_logs/stage5_adl_pool.json",list(
  scope="percentile intervals for presentation. Independent runs for the two endpoints, paired pre/post changes within each run",
  nsim_point=run$nsim_point, nsim_boot=run$nsim_boot,bootstrap_per_cohort=200L,
  layerA=nrow(A),layerB_stoch=nrow(S),layerB_universal=nrow(U),
  checks="All four cohorts, three contrasts. 200 unique draws per estimable stratum. CHARLS M2 unavailable.",
  sources=c("outputs/audit_logs/stage5_adl_run.json","scripts/03_stage3_7_pool.R","outputs/tables/stage3_7_layerB_stoch_all.csv",
            list.files("outputs/tables",pattern="stage3_7_.*hip.*rds",full.names=TRUE))))
