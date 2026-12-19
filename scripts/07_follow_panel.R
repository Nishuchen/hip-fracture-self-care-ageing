# Run from the project root. Person-level records stay in memory.
source("R/stage5_adl.R")
source("R/stage1_5_audit.R")
source("scripts/07_share.R")
source("scripts/07_interval.R")
setDTthreads(1L)
base7 <- "outputs/stage7/tables"
path7 <- "outputs/stage7_followup"
seed7 <- 20261219L
cohort7 <- c("share","hrs","charls","elsa")
panel7 <- function(co, dates=TRUE){
    e <- new.env(parent=globalenv())
    sys.source(paste0("R/stage1/",co,".R"),envir=e)
    e$write_stage1_table <- e$writeLines <- e$export_stage1_elsa_audits <- function(...) invisible(NULL)
    build <- e[[paste0("build_",co,"_stage1")]]
    raw <- if(co=="charls") build(write_audit=FALSE) else build()
    raw[,lower3:=threshold15(raw,cohorts$stage1$lower_limb_common,3L)]
    raw[,severe5:=threshold15(raw,cohorts$stage1$basic_common,3L)]
    args <- s5args(co,1L)
    x <- s5data(args)
    K <- args$k
    stopifnot(setequal(stage15_eligible_ids(raw),x[k==0,id]), !anyDuplicated(raw,by=c("id","k")))
    if(co=="share"){
        s <- s7_share_base(x[k==0,id])
        x <- x[id %in% s$id]
        x[,wealth_q:=s$wealth_q[match(id,s$id)]]
    }
    expected <- fread(file.path(base7,"events.csv"))[cohort==co]
    b <- x[k==0,.(id,age=age_base,q=as.integer(as.character(wealth_q)))]
    stopifnot(nrow(b)==expected$n, !anyDuplicated(b$id),all(b$q %in% 1:4),all(b$age>=65))
    wealth <- matrix(b$q,ncol=1L)
    if(co=="charls"){
        wealth <- vapply(seq_len(s5meta[cohort==co,n_imp]),function(i){
            w <- s5data(s5args(co,i))[k==0]
            stopifnot(identical(w$id,b$id))
            as.integer(as.character(w$wealth_q))
        },integer(nrow(b)))
    }
    stopifnot(all(wealth %in% 1:4))
    z <- raw[k<=K & id %in% b$id,.(id,k=as.integer(k),interviewed,death,hip,lower3)]
    rm(raw)
    z <- z[CJ(id=b$id,k=0:K),on=.(id,k)]
    setorder(z,id,k)
    stopifnot(identical(z[k==0,id],b$id),all(z[k==0,hip %in% 0L & !lower3 %in% 1L]))
    z[,stopflag:=fcase(death %in% 1L,2L,!interviewed %in% 1L,1L,default=0L)]
    z[,terminal:=min(c(k[stopflag>0L],K+1L)),by=id]
    z <- z[k<=terminal]
    z[,':='(observed=stopflag==0L,fx=stopflag==0L & k>0L & hip %in% 1L,
              adl=stopflag==0L & k>0L & lower3 %in% 1L)]
    old <- z[x[,.(id,k,y_comp,y_hipfx,y_adl_nonfx,d_death)],on=.(id,k)]
    stopifnot(!anyNA(old$observed), all(old$observed==(old$d_death==0)),
              all(old$fx==(old$y_hipfx==1)),all(old[adl==TRUE,y_comp==1]),
              all(old[y_adl_nonfx==1,adl | is.na(lower3)]),
              sum(old$y_hipfx)==expected$fracture_first,sum(old$y_adl_nonfx)==expected$adl_first,
              sum(old$d_death)==expected$deaths, sum(old$adl & old$fx)==expected$concurrent_observed,
              sum(old$adl & !old$fx)==expected$adl_observed)
    pos <- function(flag) {
        a <- z[flag,.(id,k)]
        a$k[match(b$id,a$id)]
    }
    b[,':='(f=pos(z$fx),a=pos(z$adl),die=pos(z$stopflag==2L),lost=pos(z$stopflag==1L),
             assess=pos(z$observed & z$k>0 & !is.na(z$lower3)),
             missing_adl=pos(z$observed & z$k>0 & is.na(z$lower3)),
             missing_hip=pos(z$observed & z$k>0 & is.na(z$hip)),
             oldF=id %in% old[y_hipfx==1,id],oldA=id %in% old[y_adl_nonfx==1,id])]
    b[,':='(case=!is.na(f),prior=!is.na(a) & !is.na(f) & a<f,
             same=!is.na(a) & !is.na(f) & a==f,
             afirst=!is.na(a) & (is.na(f)|a<f))]
    b[,':='(extra=case & !oldF,opportunity=case & f>=2L,
             n_wave=ifelse(prior,f-a,NA_integer_),
             incomplete_prior=case & !is.na(missing_adl) & missing_adl<f,
             unknown_before=case & !is.na(missing_hip) & missing_hip<f)]
    stopifnot(all(b[extra==TRUE,oldA]),all(b[oldF==TRUE,case & !prior]),
              all(b[prior==TRUE,extra]),all(b[case==TRUE,is.na(lost)|f<lost]),
              all(b[case==TRUE,is.na(die)|f<die]),all(b[case==TRUE,f>=1 & f<=K]))
    at <- function(column,visit) z[data.table(id=b$id,k=as.integer(visit)),on=.(id,k),get(column)]
    b[,':='(hip_at_a=at("hip",b$a),adl_at_f=at("lower3",b$f))]
    b[,assessed:=case & !is.na(assess) & assess<f]
    stopifnot(all(b[prior==TRUE,assessed & opportunity]))
    b[,post:=fcase(!afirst,"not_ADL_first",prior,"fracture",a==K,"last_wave",
          !is.na(die),"death",!is.na(lost),"missed",default="end_no_report")]
    b[,seen_after:=afirst & a<K & (is.na(lost)|lost>a+1L) & (is.na(die)|die>a+1L)]
    b[,cluster:=if(co=="charls") substr(id,1L,9L) else id]
    if(dates) b <- add_dates7(b,z,co,x)
    list(co=co,K=K,b=b,wealth=wealth,original=expected)
}
add_dates7 <- function(b,z,co,x){
    env <- new.env(parent=globalenv())
    sys.source(paste0("scripts/07_follow_dates_",co,".R"), envir=env)
    keys <- z[observed==TRUE & id %in% b[case==TRUE,id],.(id,k)]
    datesfun <- env[[paste0("dates_",co)]]
    dd <- datesfun(copy(keys))
    stopifnot(identical(dd$id,keys$id),all(dd$k==keys$k),nrow(dd)==nrow(keys),
              all(c("iy","im","fy","fm","interval","fx_count") %in% names(dd)))
    dd[,':='(visit=ifelse(iy %in% 1995:2030 & im %in% 1:12,12*iy+im,NA_real_),
              injury=ifelse(fy %in% 1995:2030 & fm %in% 1:12,12*fy+fm,NA_real_))]
    getd <- function(col,wave0) dd[data.table(id=b$id,k=as.integer(wave0)),on=.(id,k),get(col)]
    b[,':='(av=getd("visit",b$a),fv=getd("visit",b$f),lastv=getd("visit",b$f-1L),
             last_hip=at_hip7(z,b$id,b$f-1L),
             injury_month=getd("injury",b$f),fy=getd("fy",b$f),
             evidence=getd("interval",b$f),n_fx=getd("fx_count",b$f))]
    b[,':='(lag_report=ifelse(prior & fv>av,fv-av,NA_real_),
             lag_negative=ifelse(prior & last_hip %in% 0L & lastv>=av & lastv<fv & !unknown_before,lastv-av,NA_real_),
             interval_event=case & evidence %in% TRUE)]
    b[,dated:=interval_event & n_fx %in% 1L & !is.na(injury_month) &
         !is.na(lastv) & !is.na(fv) & injury_month>lastv & injury_month<=fv]
    b[,lag_injury:=ifelse(dated & prior & injury_month>av,injury_month-av,NA_real_)]
    if(co=="share"){
        orig <- s7_interval(x[y_hipfx==1,.(id,k)])
        stopifnot(identical(as.logical(orig),b[oldF==TRUE,interval_event]))
    }
    b
}
at_hip7 <- function(z,person,visit) z[data.table(id=person,k=as.integer(visit)),on=.(id,k),hip]
if(sys.nframe()==0L) {
    for(co in commandArgs(TRUE)){
        obj <- panel7(co,FALSE)
        b <- obj$b
        cat(co,"n",nrow(b),"\n")
        print(b[case==TRUE,.(cases=.N,original=sum(oldF),extra=sum(extra),prior=sum(prior),
              same=sum(same),unknown=sum(incomplete_prior),hip_unknown=sum(unknown_before),
              adl_hip_negative=sum(prior & hip_at_a %in% 0L),eligible_earlier=sum(opportunity))])
        print(b[afirst==TRUE,.N,by=post])
        print(b[prior==TRUE,.N,by=.(n_wave,q)])
        rm(obj,b)
        gc()
    }
}
