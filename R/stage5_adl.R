# Stage 5.0. Use the same formula engine and outcome-independent contrasts as Stage 3.7.
source("R/common.R"); source("R/qc_assertions.R"); source("R/engine_stage2.R")
source("R/engine_stage3.R"); source("R/stage3_5_universal.R")
source("R/stage3_fast_patch.R"); source("R/stage3_7_utils.R")
s5base <- "outputs/tables/stage5_adl_nonfx_"
s5write <- function(z, name) {
  p <- paste0(s5base,name,".csv")
  stopifnot(is.data.frame(z),!any(c("id","raw_id") %in% names(z)))
  atomic_file(p,function(tmp) fwrite(z,tmp,na="NA"))
  # Use the file contents for the digest.
  bytes <- readBin(p,"raw",n=file.size(p))
  stopifnot(length(bytes)==file.size(p))
  audit_write(paste0("outputs/audit_logs/stage5_adl_nonfx_",name,"_table.json"),
              list(file=p,rows=nrow(z),columns=names(z),sha256=digest::digest(bytes,algo="sha256",serialize=FALSE)))
}
s5meta <- fread("outputs/audit_logs/stage2_cdm_audit.csv")[cohort!="share_4y"]
s5meta <- merge(s5meta, fread("outputs/tables/stage3_step30_cross_summary.csv")[,.(cohort,passed,model_round_final)],by="cohort")
stopifnot(nrow(s5meta)==4L,all(s5meta$passed),all(s5meta$qc_pass))
s5meta[, path:=file.path("data/02_cdm_person_period",file)]
s5meta[, idx:=.I]
s5seed <- as.integer(protocol$estimation$seed)
s5args <- function(co,i){
  d <- s5meta[cohort==co]
  list(co=co,i=as.integer(i),active=strsplit(d$active_nodes,";",fixed=TRUE)[[1]],
       k=d$max_k,rr=d$model_round_final,B=as.integer(200L/d$n_imp),
       base=s5seed+2000000L+100000L*d$idx+1000L*i)
}
s5data <- function(a){
  z <- readRDS(s5meta[cohort==a$co,path])[imp_id==a$i]
  setorder(z,id,k)
  if (a$co=="share" && is.factor(z$edu_lvl)) {
    lev <- levels(z$edu_lvl); rare <- intersect(c("95","97"),lev)
    if(length(rare)) z[,edu_lvl:=factor(ifelse(as.character(edu_lvl)%in%rare,"Unknown",as.character(edu_lvl)),
                                         levels=unique(c(setdiff(lev,rare),"Unknown")))]
  }
  z[,y_adl_nonfx:=as.integer(y_comp==1L & y_hipfx==0L)]
  z[,competing_adl:=as.integer(d_death==1L | y_hipfx==1L)]
  stopifnot(all(z$y_adl_nonfx+z$y_hipfx==z$y_comp), all(z$competing_adl+z$y_adl_nonfx<=1L),
            all(z$age_base>=65),!anyDuplicated(z,by=c("id","k")))
  z
}
# Stage 3.7 passes the name through to its returned estimates. Supply the event pair
# to the generic composite branch on a private copy, without altering the frozen engines.
s5fit <- local({
  original <- stage3_fit
  stage3_fit <- function(dt, active_nodes, max_k, round, outcome, ...) {
    stopifnot(identical(outcome,"y_adl_nonfx"))
    x <- copy(dt)
    x[, 'y_comp':=y_adl_nonfx][, 'd_death':=competing_adl]
    original(x,active_nodes,max_k,round,outcome="y_comp",...)
  }
  fn <- s37_fit_all
  environment(fn) <- environment()
  fn
})
s5estimate <- function(panel,a,repno){
  if(repno>0L){
    set.seed(a$base+repno,kind="L'Ecuyer-CMRG")
    panel <- stage3_resample_panel(panel,clusters=(a$co=="charls"))
  }
  f <- s5fit(panel,a$active,a$k,a$rr,"y_adl_nonfx",
             nsimul=if(repno>0L) 10000L else 30000L,seed=a$base+1000000L+repno)
  f$layerB_main[,gap_reduction:=gap_natural-gap_after]
  out <- lapply(f[c("layerA","layerB_main","layerB_universal")],function(t) {
    t[, ':='(cohort=a$co,imp_id=a$i,replicate_id=repno)]
    stopifnot(all(t$outcome=="y_adl_nonfx"),all(is.finite(if("rd_total"%in%names(t)) t$rd_total else t$gap_natural)))
    t
  })
  out
}
s5calibrate <- function(a){
  x <- s5data(a)
  x[, ':='(.stage2_outcome=y_adl_nonfx,.stage2_compete=competing_adl)]
  fit <- fit_stage2_nice(x,a$active,a$k,50000L,a$base+500L,a$rr,"y_adl_nonfx","competing_adl")
  ip <- stage2_ipcw_panel(x,a$active,a$k)
  g <- stage2_subset_grid(ip, fit$sim,a$active,a$k,c(a$active,"d_death","death_cif","y_comp"),"Overall")
  g[metric=="y_comp",metric:="y_adl_nonfx"][metric=="death_cif",metric:="competing_cif"][metric=="d_death",metric:="competing_hazard"]
  g[, ':='(cohort=a$co,imp_id=a$i)]
  g
}
s5run <- function(j){
  a <- .GlobalEnv$spec
  p <- file.path(a$folder,sprintf("rep_%04d.rds",j))
  if(file.exists(p)){
    z <- tryCatch(readRDS(p),error=function(e)NULL)
    if(identical(z$key,a$key) && identical(z$rep,j) && length(z$values)==3L) return(TRUE)
  }
  z <- list(key=a$key,rep=j,values=s5estimate(.GlobalEnv$panel,a,j))
  atomic_file(p,function(q) saveRDS(z,q))
  TRUE
}
