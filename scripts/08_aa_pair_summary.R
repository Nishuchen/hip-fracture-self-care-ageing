# Verify and combine aggregate outputs only. Run from the project root.
source("scripts/08_aa_pair_input.R")
get8 <- function(co,key){
  name <- paste0(co,"_",key)
  fn <- file.path(folder8,paste0(name,".csv"))
  info <- jsonlite::read_json(paste0("outputs/audit_logs/stage8_contemporaneous_",name,"_table.json"),simplifyVector=TRUE)
  stopifnot(info$sha256==digest::digest(readBin(fn,"raw",n=file.size(fn)),algo="sha256",serialize=FALSE),
            all(info$code_md5==unname(tools::md5sum(info$workflow))))
  t <- fread(fn)
  stopifnot(all(t$cohort==co),nrow(t)==info$rows)
  t
}
one8 <- function(co){
  x <- get8(co,"metrics")
  n <- get8(co,"cells")
  d <- get8(co,"desc")
  f <- get8(co,"flow")
  old <- fread(file.path("outputs/stage7_thresholds/tables",paste0(co,"_counts.csv")))[threshold==1L]
  stopifnot(d$baseline==old$n, d$original_reports==old$fx, sum(f$ever_original)==old$hit,
            d$reports==sum(f$report),d$negative_intervals==sum(f$negative),d$report_adl==sum(f$report_adl),
            all(x$draws==protocol$estimation$bootstrap_resamples),all(x$lo<x$hi),
            !anyDuplicated(x,by=c("analysis","metric")))
  modes <- c("main","history",if(co=="share")"dated")
  stopifnot(setequal(modes,x$analysis))
  rbindlist(lapply(modes,function(j){
    t <- x[analysis==j]
    a <- n[analysis==j]
    out <- data.table(cohort=co,analysis=j,
        reports_all_wealth=if(j=="dated")sum(f$dated_reports) else d$reports,
        ADL_reports_all_wealth=if(j=="history")sum(f$ever_retained) else if(j=="main") d$report_adl else NA_integer_,
        negative_intervals_all_wealth=d$negative_intervals,
        completions=d$wealth_sets,draws=t$draws[1],ci_method=t$ci_method[1])
    for(celltag in c("report_Q1","report_Q4","negative_Q1","negative_Q4")){
      s <- a[category==celltag]
      stopifnot(nrow(s)==d$wealth_sets,abs(100*mean(s$adl/s$intervals)-
        t[metric==paste0("crude_",celltag),estimate])<1e-7)
      out[,(paste0(celltag,"_n")):=mean(s$intervals)]
      out[,(paste0(celltag,"_adl")):=mean(s$adl)]
    }
    for(pre in c("crude_","std_")){
      p <- function(key)t[metric==paste0(pre,key),estimate]
      stopifnot(abs(p("report_Q1")-p("report_Q4")-p("report_gap"))<1e-7,
            abs(p("negative_Q1")-p("negative_Q4")-p("negative_gap"))<1e-7,
            abs(p("report_gap")-p("negative_gap")-p("extra"))<1e-7,
            abs(p("report_minus_negative_Q1")-p("report_minus_negative_Q4")-p("extra"))<1e-7)
    }
    for(nm in c("std_report_gap","std_negative_gap","std_extra","crude_extra","std_report_Q1",
            "std_report_Q4","std_negative_Q1","std_negative_Q4","std_report_minus_negative_Q1",
            "std_report_minus_negative_Q4","crude_report_gap","crude_negative_gap")){
      vals <- t[metric==nm,.(estimate,lo,hi)]
      stopifnot(nrow(vals)==1L)
      out[,(paste0(nm,c("","_lo","_hi"))):=as.list(vals)]
    }
    out
  }))
}
res <- rbindlist(lapply(cohort7,one8))
res <- res[order(match(analysis,c("main","history","dated")),match(cohort,cohort7))]
save8(res,"results",seed7)
print(res[,.(cohort,analysis,report_Q1_n,report_Q4_n,std_report_gap,std_negative_gap,std_extra,std_extra_lo,std_extra_hi)])
print(res[analysis=="main",.(cases=sum(reports_all_wealth),ADL=sum(ADL_reports_all_wealth),controls=sum(negative_intervals_all_wealth))])
