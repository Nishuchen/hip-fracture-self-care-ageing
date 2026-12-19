# Keep the previous reproduction script and its outputs unchanged.
source("scripts/07_follow_panel.R")
threshold_panel7 <- function(co) {
  obj <- panel7(co,dates=FALSE)
  b <- obj$b
  K <- obj$K
  b[,rownum:=.I]
  e <- new.env(parent=globalenv())
  sys.source(paste0("R/stage1/",co,".R"),envir=e)
  e$write_stage1_table <- e$writeLines <- e$export_stage1_elsa_audits <- function(...) invisible(NULL)
  build <- e[[paste0("build_",co,"_stage1")]]
  raw <- if(co=="charls") build(write_audit=FALSE) else build()
  z <- raw[k<=K & id %in% b$id,.(id,k=as.integer(k),interviewed,death,hip,bed,toilet,bath,fall)]
  rm(raw)
  stopifnot(!anyDuplicated(z,by=c("id","k")))
  z <- z[CJ(id=b$id,k=0:K),on=.(id,k)]
  z[,rownum:=match(id,b$id)]
  z[,stop_at:=pmin(b$f[rownum],b$die[rownum],b$lost[rownum],K,na.rm=TRUE)]
  z <- z[k<=stop_at]
  setorder(z,rownum,k)
  z[,status:=fcase(death %in% 1L,"death", !interviewed %in% 1L,"missed",
                   hip %in% 1L,"fracture",hip %in% 0L,"negative",default="unknown")]
  stopifnot(identical(z[k==0,id],b$id), all(z[k==0,status]=="negative"),
    identical(z[status=="fracture",id],b[case==TRUE,id]),
    identical(z[status=="fracture",k],b[case==TRUE,f]),
    all(z[status %in% c("death","missed","fracture"),k==stop_at]),
    all(z$bed %in% c(0L,1L,NA)),all(z$toilet %in% c(0L,1L,NA)),all(z$bath %in% c(0L,1L,NA)))
  z[,next_status:=shift(status,type="lead"),by=rownum]
  z[,complete:=!is.na(bed) & !is.na(toilet) & !is.na(bath)]
  z[,score:=as.integer(bed %in% 1L)+as.integer(toilet %in% 1L)+as.integer(bath %in% 1L)]
  z[,can:=status=="negative" & k<K]
  stopifnot(all(z[can==TRUE,!is.na(next_status)]))
  idx <- z[status %in% c("fracture","negative","unknown") & b$case[rownum],.(id,k)]
  sys.source(paste0("scripts/07_follow_dates_",co,".R"),envir=e)
  dd <- e[[paste0("dates_",co)]](copy(idx))
  stopifnot(identical(idx$id,dd$id),identical(idx$k,dd$k),!anyDuplicated(dd,by=c("id","k")))
  dd[,visit:=ifelse(iy %in% 1995:2030 & im %in% 1:12,12*iy+im,NA_real_)]
  dd[,injury:=ifelse(fy %in% 1995:2030 & fm %in% 1:12,12*fy+fm,NA_real_)]
  z[dd,on=.(id,k),visit:=i.visit]
  at <- function(field,kk) dd[data.table(id=b$id,k=as.integer(kk)),on=.(id,k),get(field)]
  b[,`:=`(fv=at("visit",f),lastv=at("visit",f-1L),injury=at("injury",f),
            interval=case & at("interval",f) %in% TRUE,n_fx=at("fx_count",f))]
  b[,dated:=interval & n_fx %in% 1L & !is.na(injury) & !is.na(lastv) & !is.na(fv) &
                injury>lastv & injury<=fv]
  original <- fread(paste0(path7,"/tables/",co,"_counts.csv"))
  stopifnot(nrow(b)==original$baseline,sum(b$case)==original$first_fractures,
            sum(b$dated)==original$interval_dated_single,sum(b$interval)==original$interval_F)
  list(b=b,z=z,W=obj$wealth,K=K,original=original)
}

signals7 <- function(panel,cut){
  b <- copy(panel$b)
  z <- panel$z
  # A first flag has to be strictly before the fracture, not just earlier
  # in the variable order of a single interview. Exclude the last wave.
  ok <- z$can & z$complete
  use <- ok & z$score>=cut
  first <- function(flag){
    i <- which(flag)
    i[match(b$rownum,z$rownum[i])]
  }
  j <- first(use)
  jf <- first(use & z$k>0L)
  j0 <- first(ok & z$k>0L)
  frow <- first(z$status=="fracture")
  same_score <- z$score[frow]>=cut & z$complete[frow]
  jpartial <- first(z$can & z$score>=cut)
  jbase <- first(z$k==0L)
  b[,`:=`(flag=!is.na(j),first_k=z$k[j],first_date=z$visit[j],has_follow=!is.na(j0),
            follow_flag=!is.na(jf),partial=!is.na(jpartial),
            assess=!is.na(first(ok)),fx_same=case & same_score,
            next_outcome=z$next_status[j],base_complete=z$complete[jbase])]
  b[,`:=`(hit=case & flag,base=first_k %in% 0L,follow_hit=case & follow_flag,
            tie=fx_same & !flag,has_case_visit=assess & case,
            disposition=fcase(!flag,"none",case,"fracture",!is.na(die),"death",!is.na(lost),"missed",default="finish"))]
  b[,`:=`(gap=ifelse(hit & fv>first_date,fv-first_date,NA_real_),
            gap_injury=ifelse(hit & dated & injury>first_date,injury-first_date,NA_real_),
            gap_steps=ifelse(hit,f-first_k,NA_integer_))]
  stopifnot(all(b[hit==TRUE,first_k<f]),all(b[flag==TRUE,first_k<panel$K]),
            all(b[hit==TRUE,base | follow_hit]),all(b[follow_hit==TRUE,hit]),
            all(b[flag==TRUE,partial]),!anyNA(b$tie),all(b[dated & hit, is.finite(gap_injury)]))
  if(cut==3L) stopifnot(identical(b$hit,b$prior),sum(b$base)==0L,
    sum(b$tie)==panel$original$same,sum(b$flag)==panel$original$adlf_scheduled-
      sum(b$afirst & is.na(b$hip_at_a) & b$a<panel$K & !b$flag),
    sum(b$dated & b$hit)==panel$original$dated_prior)
  b
}
