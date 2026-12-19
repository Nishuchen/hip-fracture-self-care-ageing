# Exploratory observed reports, no models/extrapolation. Run separately per cohort.
source("scripts/07_follow_panel.R")
stopifnot(length(commandArgs(TRUE))==1L, commandArgs(TRUE)[1] %in% cohort7)
co <- commandArgs(TRUE)[1]
obj <- panel7(co)
b <- obj$b
W <- obj$wealth
K <- obj$K
stopifnot(nrow(W)==nrow(b), all(b[prior==TRUE,hip_at_a %in% 0L]),
          all(b$extra==b$prior), sum(b$case)==obj$original$fracture_first+sum(b$prior))
set.seed(seed7+match(co,cohort7))
od <- file.path(path7,"tables")
dir.create(od,recursive=TRUE,showWarnings=FALSE)
save7 <- function(d,key) {
    d <- copy(d)
    d[,cohort:=co]
    setcolorder(d,c("cohort",setdiff(names(d),"cohort")))
    stopifnot(!any(names(d)%in%c("id","raw_id","cluster","mergeid")))
    dest <- file.path(od,paste0(co,"_",key,".csv"))
    atomic_file(dest,function(tmp) fwrite(d,tmp,na="NA"))
    audit_write(paste0("outputs/audit_logs/stage7_follow_",co,"_",key,"_table.json"),
      list(file=dest,rows=nrow(d),columns=names(d),sha256=digest::digest(readBin(dest,"raw",n=file.size(dest)),algo="sha256",serialize=FALSE),
           definition="Stage 7 pre-truncation extension, observed records, no pooling",
           workflow="scripts/07_follow_results.R"),seed=seed7+match(co,cohort7))
}
quant <- function(y,p=.5) if(sum(!is.na(y))<3) NA_real_ else as.numeric(quantile(y,p,na.rm=TRUE,names=FALSE))
describe7 <- function(d){
    d[,.(baseline=.N,old_first=sum(oldF),first_fractures=sum(case),added=sum(extra),
      prior=sum(prior),same=sum(same),other=sum(case & !prior & !same),
      first_followup=sum(case & f==1L),opportunity=sum(opportunity),prior_assessment=sum(assessed),
      earlier_ADL_unknown=sum(incomplete_prior),fx_visit_ADL_unknown=sum(case & is.na(adl_at_f)),
      earlier_hip_unknown=sum(unknown_before),prior_hip_unknown=sum(prior & unknown_before),
      aligned_hip_negative=sum(prior & hip_at_a %in% 0L),
      wave1=sum(n_wave %in% 1L),wave2=sum(n_wave %in% 2L),wave3=sum(n_wave %in% 3L),
      negative_valid=sum(is.finite(lag_negative)),
      repeat_negative=sum(lag_negative>0,na.rm=TRUE),
      negative_12m=sum(lag_negative>=12L,na.rm=TRUE),
      interval_negative_12m=sum(lag_negative>=12L & interval_event,na.rm=TRUE),
      repeat_negative_median=quant(lag_negative[lag_negative>0]),
      report_valid=sum(is.finite(lag_report)),report_p25=quant(lag_report,.25),
      report_median=quant(lag_report),report_p75=quant(lag_report,.75),
      interval_F=sum(interval_event),interval_prior=sum(interval_event & prior),
      interval_same=sum(interval_event & same),interval_old=sum(interval_event & oldF),
      interval_with_date=sum(interval_event & !is.na(injury_month)),
      interval_dated_single=sum(dated),dated_prior=sum(dated & prior),
      dated_same=sum(dated & same),prior_injury_n=sum(is.finite(lag_injury)),
      injury_p25=quant(lag_injury,.25),injury_median=quant(lag_injury),
      injury_p75=quant(lag_injury,.75),injury_6m=sum(lag_injury>=6L,na.rm=TRUE),
      injury_12m=sum(lag_injury>=12L,na.rm=TRUE),injury_24m=sum(lag_injury>=24L,na.rm=TRUE),
      adl_first_original=sum(oldA),adl_direct_first=sum(afirst),
      base_filled_no_direct=sum(oldA & !afirst),adlf_missing_hip=sum(afirst & is.na(hip_at_a)),
      adlf_last=sum(post=="last_wave"),adlf_death=sum(post=="death"),
      adlf_first_miss=sum(post=="missed"),adlf_finish=sum(post=="end_no_report"),
      adlf_later_interview=sum(seen_after),adlf_scheduled=sum(afirst & a<K),
      adlf_fracture=sum(post=="fracture"),
      adlf_next_death=sum(afirst & a<K & die==a+1L,na.rm=TRUE),
      adlf_next_miss=sum(afirst & a<K & lost==a+1L,na.rm=TRUE),
      adlf_same_adl_at_F=sum(prior & adl_at_f %in% 1L),
      prior_pct=100*sum(prior)/sum(case),prior_assessed_pct=100*sum(prior)/sum(assessed),
      prior_in_early_adl_pct=100*sum(prior)/sum(afirst & a<K),
      first_f_pct=100*mean(oldF),any_f_pct=100*mean(case),adl_first_pct=100*mean(afirst),
      both_per1000=1000*mean(prior),adl_without_f_per1000=1000*mean(afirst & !case))]
}
full <- describe7(b)
stopifnot(full$adlf_fracture+full$adlf_death+full$adlf_first_miss+full$adlf_finish+full$adlf_last==full$adl_direct_first,
          full$adlf_later_interview+full$adlf_next_death+full$adlf_next_miss==full$adlf_scheduled,
          full$adlf_fracture==full$prior,full$wave1+full$wave2+full$wave3==full$prior)
save7(full,"counts")
print(full[,.(baseline,first_fractures,prior,same,prior_assessment,report_valid,report_median,interval_F,interval_prior,interval_dated_single,dated_prior,injury_median)])
sub <- rbindlist(lapply(seq_len(ncol(W)),function(i)rbindlist(lapply(1:4,function(qt){
    v <- describe7(b[W[,i]==qt])
    v[,':='(completion=i,quartile=qt)]
    v
}))))
stopifnot(all(sub[,sum(prior),by=completion]$V1==full$prior))
save7(sub,"quartiles")
print(sub[quartile %in% c(1L,4L),.(completion,quartile,first_fractures,prior,prior_pct,prior_assessment,report_median,adlf_death,adlf_scheduled)])
# Only aggregate distributions of visit intervals. No interview dates or keys.
save7(b[prior==TRUE,.(n=.N),by=.(months=lag_report)][order(months)],"gaps")
save7(b[case==TRUE,.(fractures=.N,prior=sum(prior),same=sum(same),assessed=sum(assessed)),
         by=.(followup_number=f)][order(followup_number)],"waves")
# Newcombe's independent score interval for differences, even with empty cells.
wilson <- function(x,n){
    if(n==0) return(c(NA_real_,NA_real_))
    z <- qnorm(.975); p <- x/n
    ((p+z*z/(2*n))+c(-1,1)*z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/(1+z*z/n)
}
newcombe <- function(x,n,y,m){
    p <- x/n; q <- y/m; a <- wilson(x,n); h <- wilson(y,m)
    100*c(p-q-sqrt((p-a[1])^2+(h[2]-q)^2),p-q+sqrt((a[2]-p)^2+(q-h[1])^2))
}
measures <- list(prior_among_fractures=c("prior","case"),prior_among_assessed=c("prior","assessed"),
   fracture_after_ADL=c("prior","early"),fracture_among_baseline=c("case","all"),
   fracture_first_among_baseline=c("oldF","all"),both_among_baseline=c("prior","all"),
   ADL_without_report_among_baseline=c("adl_without","all"))
b[,':='(early=afirst & a<K,all=TRUE,adl_without=afirst & !case)]
vars <- unique(unlist(measures))
X <- 1*as.matrix(b[,..vars])
v <- lapply(seq_len(ncol(W)),function(i)cbind(X*(W[,i]==1L),X*(W[,i]==4L)))
mat <- do.call(cbind,v)
calc <- function(freq){
    sums <- matrix(as.numeric(crossprod(freq,mat)),nrow=length(vars),
                   dimnames=list(vars,NULL))
    stats <- vapply(measures,function(pair){
        x <- sums[pair[1],]; n <- sums[pair[2],]
        odds <- 100*x/n
        i <- seq(1L,length(x),2L); j <- i+1L
        c(mean(x[i]),mean(n[i]),mean(x[j]),mean(n[j]),mean(odds[i]),mean(odds[j]),mean(odds[i]-odds[j]))
    },numeric(7))
    t(stats)
}
est <- calc(rep(1,nrow(b)))
if(co=="charls"){
    # Same sampled households across the five completed wealth assignments.
    index <- match(b$cluster,unique(b$cluster)); n <- max(index)
    boot <- replicate(500,{w <- tabulate(sample.int(n,n,replace=TRUE),nbins=n);calc(w[index])[,7]})
    stopifnot(all(is.finite(boot)))
    ci <- t(apply(boot,1,quantile,probs=c(.025,.975)))
    method <- "500 paired household draws across five completed wealth assignments"
} else {
    ci <- t(apply(est,1,function(z)newcombe(z[1],z[2],z[3],z[4])))
    method <- "Newcombe score difference"
}
contrast <- data.table(measure=names(measures),Q1_events=est[,1],Q1_n=est[,2],Q4_events=est[,3],Q4_n=est[,4],
       Q1_pct=est[,5],Q4_pct=est[,6],diff_pp=est[,7],low=ci[,1],high=ci[,2],method=method)
save7(contrast,"wealth")
print(contrast[,.(measure,Q1_pct,Q4_pct,diff_pp,low,high)])
cat("Complete",co,"\n")
