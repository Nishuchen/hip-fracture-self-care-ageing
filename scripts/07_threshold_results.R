source("scripts/07_threshold_panel.R")
source("scripts/07_threshold_visits.R")
stopifnot(length(commandArgs(TRUE))==1L, commandArgs(TRUE)[1] %in% cohort7)
co <- commandArgs(TRUE)[1]
seed <- seed7+match(co,cohort7)
set.seed(seed)
od <- file.path("outputs","stage7_thresholds","tables")
dir.create(od,recursive=TRUE,showWarnings=FALSE)
save_t <- function(d,key){
  d <- copy(d)
  d[,cohort:=co]
  setcolorder(d,c("cohort",setdiff(names(d),"cohort")))
  stopifnot(!any(names(d)%in%c("id","raw_id","cluster","mergeid")))
  dest <- file.path(od,paste0(co,"_",key,".csv"))
  atomic_file(dest,function(tmp) fwrite(d,tmp,na="NA"))
  audit_write(paste0("outputs/audit_logs/stage7_thresholds_",co,"_",key,"_table.json"),
    list(file=dest,rows=nrow(d),columns=names(d),sha256=digest::digest(readBin(dest,"raw",n=file.size(dest)),algo="sha256",serialize=FALSE),
         definition="Observed ADL thresholds before fracture report, cohort-specific summaries",
         workflow="scripts/07_threshold_results.R"),seed=seed)
}
quant_t <- function(y,p=.5) if(sum(!is.na(y))<3) NA_real_ else as.numeric(quantile(y,p,na.rm=TRUE,names=FALSE))
summ <- function(d){
 d[,.(n=.N,fx=sum(case),base_complete=sum(base_complete),base_flag=sum(base),base_hit=sum(base & case),
     any_eligible=sum(assess),eligible_fx=sum(has_case_visit),flag=sum(flag),hit=sum(hit),tie=sum(tie),
     partial_hit=sum(case & partial),post_fx=sum(case & has_follow),post_hit=sum(follow_hit),
     later_first=sum(hit & !base),first_then_next=sum(hit & gap_steps==1L),
     died=sum(disposition=="death"),missed=sum(disposition=="missed"),end=sum(disposition=="finish"),
     next_dead=sum(next_outcome %in% "death"),next_missed=sum(next_outcome %in% "missed"),
     next_unknown=sum(next_outcome %in% "unknown"),next_negative=sum(next_outcome %in% "negative"),
     paired=sum(is.finite(gap)),q25=quant_t(gap,.25),med=quant_t(gap),q75=quant_t(gap,.75),
     in_interval=sum(interval),hit_interval=sum(interval & hit),dated=sum(dated),hit_dated=sum(dated & hit),
     injury_q25=quant_t(gap_injury,.25),injury_med=quant_t(gap_injury),injury_q75=quant_t(gap_injury,.75),
     injury12=sum(gap_injury>=12,na.rm=TRUE),injury24=sum(gap_injury>=24,na.rm=TRUE))]
}
wilson <- function(x,n){
 z <- qnorm(.975); p <- x/n
 ((p+z*z/(2*n))+c(-1,1)*z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/(1+z*z/n)
}
newcombe <- function(x,n,y,m){
 p <- x/n; q <- y/m; a <- wilson(x,n); h <- wilson(y,m)
 100*c(p-q-sqrt((p-a[1])^2+(h[2]-q)^2),p-q+sqrt((a[2]-p)^2+(q-h[1])^2))
}
differences <- function(d,W){
 d <- copy(d)
 d[,all_people:=TRUE]
 measures <- list(coverage=c("hit","case"),burden=c("flag","all_people"),
     later_report=c("hit","flag"),additional_per_population=c("hit","all_people"),
     post_coverage=c("follow_hit","case"))
 vars <- unique(unlist(measures))
 X <- 1*as.matrix(d[,..vars])
 mat <- do.call(cbind,lapply(seq_len(ncol(W)),function(i)cbind(X*(W[,i]==1L),X*(W[,i]==4L))))
 calc <- function(freq){
    sums <- matrix(as.numeric(crossprod(freq,mat)),nrow=length(vars),dimnames=list(vars,NULL))
    t(vapply(measures,function(pair){
       x <- sums[pair[1],]; n <- sums[pair[2],]
       odds <- 100*x/n
       i <- seq(1L,length(x),2L); j <- i+1L
       c(mean(x[i]),mean(n[i]),mean(x[j]),mean(n[j]),mean(odds[i]),mean(odds[j]),mean(odds[i]-odds[j]))
    },numeric(7)))
 }
 est <- calc(rep(1,nrow(d)))
 if(co=="charls"){
    set.seed(seed) # same household draws for all rules and five wealth completions
    index <- match(d$cluster,unique(d$cluster)); n <- max(index)
    boot <- replicate(500,{w <- tabulate(sample.int(n,n,replace=TRUE),nbins=n);calc(w[index])[,7]})
    stopifnot(all(is.finite(boot)))
    ci <- t(apply(boot,1,quantile,probs=c(.025,.975)))
 } else {
    ci <- t(apply(est,1,function(z)newcombe(z[1],z[2],z[3],z[4])))
 }
 data.table(measure=names(measures),Q1_events=est[,1],Q1_n=est[,2],Q4_events=est[,3],Q4_n=est[,4],
       Q1_pct=est[,5],Q4_pct=est[,6],diff_pp=est[,7],low=ci[,1],high=ci[,2])
}
p <- threshold_panel7(co)
W <- p$W
stopifnot(nrow(W)==nrow(p$b))
vs <- threshold_visits7(p$z[can==TRUE])
save_t(vs,"visits")
out <- vector("list",3L)
for(t in 1:3){
  b <- signals7(p,t)
  if(t>1L)stopifnot(all(!b$flag|prev$flag),all(!b$hit|prev$hit),all(b[flag==TRUE,first_k]>=prev$first_k[b$flag]))
  prev <- b[,.(hit,flag,first_k)]
  s <- summ(b)
  stopifnot(s$hit+s$died+s$missed+s$end==s$flag,s$hit==s$base_hit+s$later_first,
            s$next_dead+s$next_missed+s$next_unknown+s$next_negative+s$first_then_next==s$flag)
  q <- rbindlist(lapply(seq_len(ncol(W)),function(i){
    rbindlist(lapply(1:4,function(j){
      u <- summ(b[W[,i]==j])
      u[,`:=`(completion=i,quartile=j)]
    }))
  }))
  w <- differences(b,W)
  g <- b[!is.na(gap),.(n=.N),by=.(months=gap)][order(months)]
  out[[t]] <- list(counts=s,quartiles=q,wealth=w,gaps=g)
  cat(co,t,"flag",s$flag,"hits",s$hit,"of",s$fx,"baseline",s$base_hit,"median",s$med,"dated",s$hit_dated,"injury median",s$injury_med,"\n")
}
for(key in names(out[[1]])){
  a <- rbindlist(lapply(1:3,function(i){d <- out[[i]][[key]]; d[,threshold:=i];d}))
  save_t(a,key)
}
cat("Complete",co,"\n")
