# SHARE-only descriptive split of the first recorded fracture. No re-entry.
source("R/stage5_adl.R")
source("scripts/07_share.R")
source("scripts/07_interval.R")
t <- "outputs/stage7/tables"
ds <- list()
for(i in seq_len(s5meta[cohort=="share",n_imp])){
  a <- s5args("share",i)
  x <- s5data(a)
  if(i==1L) target <- s7_share_base(x[k==0L,id])
  x <- x[id %in% target$id]
  x[, wealth_q := target$wealth_q[match(id,target$id)]]
  setorder(x,id,k)
  hit <- x[y_hipfx==1,.(id,k)]
  if(i==1L){
    cases <- copy(hit)
    since <- s7_interval(hit)
  }
  stopifnot(identical(hit$id,cases$id),all(hit$k==cases$k))
  x[, ':='(.stage2_outcome=y_comp,.stage2_compete=d_death,interval=0L)]
  x[y_hipfx==1L,interval:=as.integer(since)]
  x <- stage2_ipcw_panel(x,a$active,a$k)
  subsets <- list(female=x$sex=="2",male=x$sex=="1",Q1=x$wealth_q=="1",Q4=x$wealth_q=="4")
  for(nm in names(subsets)){
    sub <- x[subsets[[nm]]]
    counts <- sub[,.(n=sum(k==0),fx=sum(y_hipfx),specific=sum(interval),broad_only=sum(y_hipfx-interval))]
    h <- sub[,.(st=weighted.mean(1-y_comp-d_death,ipcw),p=weighted.mean(interval,ipcw),
               q=weighted.mean(y_hipfx-interval,ipcw)),by=k][order(k)]
    h[,prior:=shift(cumprod(st),fill=1)]
    ds[[length(ds)+1L]] <- cbind(data.table(imp=i,group=nm),counts,
       h[,.(interval_rate=sum(prior*p),broad_rate=sum(prior*q))])
  }
}
z<-rbindlist(ds)[,lapply(.SD,mean),by=group,.SDcols=setdiff(names(ds[[1L]]),c("imp","group"))]
cal<-fread(file.path(t,"calibration.csv"))[cohort=="share" & wave==max(wave) & variable=="F",.(risk=mean(ipcw)),by=group]
stopifnot(max(abs(z$interval_rate+z$broad_rate-cal$risk[match(z$group,cal$group)]))<1e-10)
fwrite(z,file.path(t,"fracture_split.csv"))
print(z)
