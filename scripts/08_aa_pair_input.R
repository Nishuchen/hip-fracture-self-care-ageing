# Rebuild observed adjacent interviews. No person-level files are saved.
source("scripts/07_threshold_panel.R")
folder8 <- "outputs/stage8_contemporaneous/tables"
dir.create(folder8, recursive=TRUE, showWarnings=FALSE)
save8 <- function(tab, key, seed) {
  stopifnot(is.data.frame(tab), nrow(tab)>0,
            !any(c("id","raw_id","cluster","rownum","mergeid") %in% names(tab)))
  path <- file.path(folder8,paste0(key,".csv"))
  atomic_file(path,function(tmp) fwrite(tab,tmp,na="NA"))
  files <- c("config/stage8_contemporaneous.md","config/stage8_contemporaneous/variable_map/household_map.csv","scripts/08_aa_pair_input.R",
             "scripts/08_aa_pair_model.R","scripts/07_threshold_panel.R",
             "scripts/07_follow_panel.R","scripts/07_share.R")
  files <- files[file.exists(files)]
  audit_write(paste0("outputs/audit_logs/stage8_contemporaneous_",key,"_table.json"),
   list(file=path,rows=nrow(tab),columns=names(tab),sha256=digest::digest(
        readBin(path,"raw",n=file.size(path)),algo="sha256",serialize=FALSE),
        workflow=files,code_md5=unname(tools::md5sum(files)),
        definition="Adjacent observed interviews. Per-cohort aggregate Q1 vs Q4 wealth contrasts before first report vs contemporaneous negatives."),seed=seed)
}
real_charls8 <- function(z){
  # The source builder already maps both lifetime and since-last questions.
  # Retain the pre-absorption vector in a private environment only.
  e <- new.env(parent=globalenv())
  sys.source("R/stage1/charls.R",envir=e)
  e$charls_absorb_history <- function(x) as.integer(x)
  a <- e$build_charls_stage1(write_audit=FALSE)[,.(id,k,answer=hip)]
  stopifnot(!anyDuplicated(a,by=c("id","k")))
  raw <- a[z,on=.(id,k),answer]
  sys.source("scripts/07_follow_dates_charls.R",envir=e)
  js <- which(z$k>=3L & z$status %in% c("negative","fracture","unknown"))
  inc <- e$dates_charls(z[js,.(id,k)])
  stopifnot(identical(inc$id,z$id[js]),identical(inc$k,z$k[js]),
            all(raw[js[inc$interval %in% 1L]] %in% 1L))
  resolved <- js[is.na(raw[js]) & inc$interval %in% 0L]
  raw[resolved] <- 0L
  obs <- z$status %in% c("negative","fracture","unknown")
  stopifnot(all((raw[obs] %in% 1L)==(z$status[obs]=="fracture")),
            all(raw[z$k==0L] %in% 0L))
  list(answer=raw,resolved=seq_along(raw) %in% resolved)
}
house8 <- function(co,b){
  if(co=="charls") return(b$cluster)
  mp <- fread("config/stage8_contemporaneous/variable_map/household_map.csv")[cohort==co]
  key <- fread(paste0("config/variable_map/",co,"_map.csv"),encoding="UTF-8")[
      std_var==mp$key_std & source_file==mp$source_file,unique(raw_var)]
  vars <- c(key,mp$raw_var)
  stopifnot(nrow(mp)==1L,length(vars)==2L,all(nzchar(vars)),!any(grepl("TO_VERIFY",vars)))
  path <- file.path(cohorts$phase0$root,cohorts$phase0$scan_roots[[co]],
                    cohorts$cohorts[[co]]$source$raw_subdir,mp$source_file)
  d <- haven::read_dta(path,col_select=tidyselect::all_of(vars))
  if (!is.na(mp$label) && nzchar(mp$label)) {
    stopifnot(identical(attr(d[[mp$raw_var]],"label"),mp$label))
  }
  ids <- if(co=="hrs") format(round(as.numeric(d[[key]])),scientific=FALSE,trim=TRUE) else as.character(d[[key]])
  h <- d[[mp$raw_var]][match(b$id,ids)]
  stopifnot(!anyDuplicated(ids), !anyNA(h),all(nzchar(trimws(as.character(h)))))
  if(is.numeric(h))stopifnot(all(h>0))
  as.character(h)
}
input8 <- function(co){
  p <- threshold_panel7(co)
  z <- copy(p$z)
  b <- p$b
  base <- s5data(s5args(co,1L))[k==0L,.(id,sex=as.integer(as.character(sex)),age=age_base)]
  if(co=="share"){
    s <- s7_share_base(base$id)
    base <- base[s,on=.(id),.(id,age,sex,country=i.country)]
    stopifnot(all(as.integer(s$wealth_q[match(b$id,s$id)])==p$W[,1L]))
  } else base[,country:=co]
  stopifnot(setequal(base$id,b$id),!anyDuplicated(base$id),!anyNA(base),
            all(base$sex %in% 1:2),all(base$age>=65),nrow(p$W)==nrow(b))
  z[base,on=.(id),`:=`(sex=i.sex,age=i.age,country=i.country)]
  z[,`:=`(at_report=next_status %in% "fracture", next_neg=next_status %in% "negative",
           neg=status=="negative",resolved=FALSE, outcome=as.integer(score>=1L))]
  ref <- fread(file.path("outputs/stage7_thresholds/tables",paste0(co,"_visits.csv")))[
    stratum=="all" & threshold==1L]
  st <- z[can==TRUE & complete==TRUE]
  stopifnot(nrow(st)==ref$n,sum(st$at_report)==ref$fx,
            sum(st$outcome*st$at_report)==ref$hit,
            sum(st$next_neg)==ref$flag_known+ref$unflag_known-ref$fx,
            sum(st$outcome*st$next_neg)==ref$flag_known-ref$hit,
            sum(z$at_report)==sum(b$case),all(z[at_report==TRUE,k+1L==b$f[rownum]]))
  if(co=="charls"){
    r <- real_charls8(z)
    z[,`:=`(neg=status=="negative" & r$answer %in% 0L,resolved=r$resolved)]
    z[,next_neg:=shift(neg,type="lead",fill=FALSE),by=rownum]
  }
  z[,eligible:=neg & complete & k<p$K]
  z[,`:=`(history=cummax(as.integer(eligible & outcome==1L)),
          original_history=cummax(as.integer(can & complete & outcome==1L))),by=rownum]
  prev <- fread(file.path("outputs/stage7_thresholds/tables",paste0(co,"_counts.csv")))[threshold==1L]
  stopifnot(sum(z$original_history*z$at_report)==prev$hit,
            all(z[eligible==TRUE,history>=outcome]),all(z$history<=z$original_history))
  z[,keep:=eligible & (at_report | next_neg)]
  stopifnot(all(z[keep==TRUE,can & complete]),!any(z$at_report & z$next_neg),
            !anyNA(z$keep),!anyDuplicated(z,by=c("rownum","k")),
            all(z[,all(diff(k)==1L),by=rownum]$V1))
  z[,end_status:=fcase(at_report,"report",next_neg,"negative",
                             next_status %in% "death","death",next_status %in% "missed","missed",
                             default="unknown")]
  z[,`:=`(dated=at_report & b$dated[rownum], later_case=next_neg & b$case[rownum])]
  flow <- z[k<p$K & status %in% c("negative","unknown"),.(
    cohort=co,start_visits=.N,original_start=sum(can & complete),
    resolved_start=sum(resolved),unclear_start=sum(!neg),incomplete=sum(neg & !complete),
    eligible_start=sum(eligible),death=sum(eligible & end_status=="death"),
    missed=sum(eligible & end_status=="missed"),unknown=sum(eligible & end_status=="unknown"),
    report=sum(keep & at_report),report_adl=sum(keep & at_report & outcome==1L),
    negative=sum(keep & next_neg),negative_adl=sum(keep & next_neg & outcome==1L),
    subsequent_report_control_visits=sum(keep & later_case),
    dated_reports=sum(keep & dated),original_report=sum(can & complete & at_report),
    original_negative=sum(can & complete & next_status %in% "negative"),
    reports_before_restriction=sum(at_report),ever_original=sum(at_report*original_history),
    ever_retained=sum(keep*at_report*history)),by=k]
  stopifnot(all(flow[,eligible_start==death+missed+unknown+report+negative]),
            all(flow[,start_visits==eligible_start+unclear_start+incomplete]),
            sum(flow$reports_before_restriction)==sum(b$case))
  v <- z[keep==TRUE,.(k,rownum,sex,age,country,outcome,history,fx=as.integer(at_report),dated,later_case)]
  stopifnot(!anyNA(v), !anyDuplicated(v[fx==1L,rownum]), all(v$age==b$age[v$rownum]),
            all(v[fx==1L,k+1L==b$f[rownum]]),
            all(v[later_case==TRUE,k+1L<b$f[rownum]]),
            all(v[,sum(fx==0L)>0 & sum(fx==1L)>0,by=k]$V1))
  hh <- house8(co,b)
  v[,group:=match(hh[rownum],unique(hh))]
  desc <- v[,.(cohort=co,baseline=nrow(b),original_reports=sum(b$case),
               people=uniqueN(rownum),reports=sum(fx),report_adl=sum(outcome*fx),
               negative_intervals=sum(1-fx),negative_adl=sum(outcome*(1-fx)),
               negative_people=uniqueN(rownum[fx==0]),both=uniqueN(rownum[fx==1 & rownum %in% rownum[fx==0]]),
               omitted_reports=sum(b$case)-sum(fx),wealth_sets=ncol(p$W))]
  stopifnot(desc$people==desc$reports+desc$negative_people-desc$both)
  desc[,baseline_households:=uniqueN(hh)]
  list(v=v,W=p$W,flow=flow,desc=desc,ng=uniqueN(hh))
}
if(sys.nframe()==0L){
 for(co in commandArgs(TRUE)){
   obj <- input8(co)
   print(obj$flow); print(obj$desc)
   rm(obj);gc()
 }
}
