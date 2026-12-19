# Standalone, post hoc incremental comparison. Uses no future data in scores.
source("scripts/07_threshold_panel.R")
stopifnot(length(commandArgs(TRUE))==1L,commandArgs(TRUE)[1] %in% cohort7)
co <- commandArgs(TRUE)[1]
seed <- seed7+300L+match(co,cohort7)
set.seed(seed)
p <- threshold_panel7(co)
a <- s5data(s5args(co,1L))[k==0L,.(id,sex=as.integer(as.character(sex)),age=age_base)]
v <- p$z[can==TRUE & complete==TRUE & !is.na(fall),.(id,k,rownum,fall,score,next_status)]
ref <- fread(file.path("outputs/stage7_thresholds/tables",paste0(co,"_visits.csv")))[stratum=="fall_known" & threshold==1L]
v[a,on=.(id),`:=`(sex=i.sex,age0=(i.age-75)/10)]
v[,group:=match(p$b$cluster[rownum],unique(p$b$cluster[rownum]))]
v[,`:=`(one=as.integer(score>=1),two=as.integer(score>=2),known=next_status %in% c("fracture","negative"),
          y=as.integer(next_status=="fracture"))]
stopifnot(nrow(v)==ref$n,all(v$sex %in% 1:2),all(is.finite(v$age0)),
    sum(v$y)==ref$fx,sum(v$known)==ref$flag_known+ref$unflag_known,sum(v$one)==ref$flag)
ng <- max(v$group)
folds <- sample(rep(1:5,length.out=ng))
v[,fold:=folds[group]]
stopifnot(v[,max(uniqueN(fold)),by=group][,max(V1)]==1L)
formulae <- list(core=y~age0+I(age0^2)+sex+fall+factor(k),
  add_one=y~age0+I(age0^2)+sex+fall+factor(k)+one,
  add_two=y~age0+I(age0^2)+sex+fall+factor(k)+two)
pred <- matrix(NA_real_,nrow(v),length(formulae),dimnames=list(NULL,names(formulae)))
for(h in seq_len(5L)){
  tr <- v[known==TRUE & fold!=h]
  te <- v[fold==h]
  stopifnot(!length(intersect(tr$group,te$group)),all(unique(te$k) %in% unique(tr$k)))
  for(j in seq_along(formulae)){
    fit <- glm(formulae[[j]],data=tr,family=binomial(),na.action=na.fail)
    stopifnot(fit$converged,all(is.finite(coef(fit))))
    pred[v$fold==h,j] <- predict(fit,newdata=te,type="response")
  }
}
stopifnot(all(is.finite(pred)))
# The same number of assessments for every ranking within each wave.
select_at_budget <- function(s){
  selected <- numeric(length(s))
  for(w in unique(v$k)){
    ix <- which(v$k==w); k <- sum(v$one[ix])
    if(!k) next
    value <- sort(s[ix],decreasing=TRUE)[k]
    at <- s[ix]==value
    better <- s[ix]>value
    selected[ix[better]] <- 1
    selected[ix[at]] <- (k-sum(better))/sum(at)
  }
  stopifnot(abs(sum(selected)-sum(v$one))<1e-6)
  selected
}
selected <- apply(pred,2,select_at_budget)
# Fixed held-out predictions and visit selections. Cluster paired resampling.
ip <- which(v$y==1L)
ineg <- which(v$known & v$y==0L)
ranks <- lapply(seq_len(ncol(pred)),function(j){
  o <- ineg[order(pred[ineg,j])]
  list(o=o,right=findInterval(pred[ip,j],pred[o,j]),left=findInterval(pred[ip,j],pred[o,j],left.open=TRUE))
})
summarise <- function(freq){
  wt <- freq[v$group]
  w <- wt[ip]
  ar <- vapply(ranks,function(t){
    counts <- c(0,cumsum(wt[t$o]))
    sum(w*(counts[t$right+1L]+counts[t$left+1L])/2)/(sum(w)*tail(counts,1L))
  },numeric(1))
  coverage <- 100*colSums(selected[ip,,drop=FALSE]*w)/sum(w)
  cbind(auc=ar,delta_auc=ar-ar[1L],coverage=coverage,delta_pp=coverage-coverage[1L])
}
est <- summarise(rep(1L,ng))
for(j in seq_len(ncol(pred))){
  s <- pred[v$known,j]; y <- v$y[v$known]
  auc <- (sum(rank(s)[y==1L])-sum(y)*(sum(y)+1)/2)/(sum(y)*sum(1-y))
  stopifnot(abs(auc-est[j,"auc"])<1e-10)
}
boot <- replicate(500,summarise(tabulate(sample.int(ng,ng,replace=TRUE),nbins=ng)))
stopifnot(all(is.finite(boot)))
lo <- apply(boot,1:2,quantile,.025)
hi <- apply(boot,1:2,quantile,.975)
d <- data.table(cohort=co,model=colnames(pred),visits=nrow(v),known=sum(v$known),reports=sum(v$y),
    capacity=sum(v$one),one_alone=sum(v$one*v$y),captured=colSums(selected[ip,,drop=FALSE]),
    auc=est[,"auc"],change_auc=est[,"delta_auc"],auc_diff_lo=lo[,"delta_auc"],auc_diff_hi=hi[,"delta_auc"],
    coverage=est[,"coverage"],change_pp=est[,"delta_pp"],change_lo=lo[,"delta_pp"],change_hi=hi[,"delta_pp"])
print(d[,.(cohort,model,reports,capacity,one_alone,captured,auc,change_auc,coverage,change_pp)])
dest <- file.path("outputs/stage7_thresholds/tables",paste0(co,"_value.csv"))
atomic_file(dest,function(tmp) fwrite(d,tmp,na="NA"))
audit_write(paste0("outputs/audit_logs/stage7_thresholds_",co,"_value_table.json"),
  list(file=dest,rows=nrow(d),columns=names(d),sha256=digest::digest(readBin(dest,"raw",n=file.size(dest)),algo="sha256",serialize=FALSE),
    definition="Five-fold held-out next report, fixed workload, resampling with rankings held fixed",
    workflow="scripts/07_threshold_value.R"),seed=seed)
