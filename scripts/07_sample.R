# Baseline and first-record tables. No participant-level output is written.
source("R/stage5_adl.R")
source("R/stage1_5_audit.R")
source("scripts/07_share.R")
root7 <- "outputs/stage7"
tabdir <- file.path(root7,"tables")
dir.create(tabdir,recursive=TRUE,showWarnings=FALSE)
save_table <- function(d,name) {
    stopifnot(is.data.frame(d),!any(names(d)%in%c("id","raw_id","mergeid")))
    path <- file.path(tabdir,paste0(name,".csv"))
    atomic_file(path,function(p) fwrite(d,p,na="NA"))
    audit_write(paste0("outputs/audit_logs/stage7_",name,"_table.json"),
        list(file=path,rows=nrow(d),columns=names(d),sha256=digest::digest(readBin(path,'raw',n=file.size(path)),algo='sha256',serialize=FALSE),
        workflow="scripts/07_sample.R",definition="13-country SHARE, ages 65+"))
}
source("scripts/07_interval.R")
share_evidence <- function(x) {
    evidence <- s7_evidence(x[y_comp==1L,.(id,k,y_hipfx,y_adl_nonfx,sex)])
    ev <- evidence[y_hipfx==1L]
    stopifnot(nrow(ev)==x[,sum(y_hipfx)],all(ev$broad|ev$interval),!anyDuplicated(evidence$id),
        all(evidence[y_adl_nonfx==1,is.na(lower3)|lower3==1L]))
    src <- ev[,.(n=.N,interval_positive=sum(interval),
        interval_and_broad=sum(interval & broad),interval_only=sum(interval & !broad),
        broad_only=sum(!interval & broad),broad_with_denial=sum(!interval & broad & negative),
        broad_with_dispute=sum(!interval & broad & disputed_history),
        broad_without_interval_reply=sum(!interval & broad & !negative & !direct),
        direct_positive=sum(direct)),
        by=.(wave=k+4L)][order(wave)]
    stopifnot(all(src$n==src$interval_positive+src$broad_only))
    save_table(src,"share_fracture_sources")
    sx <- ev[,.(n=.N,interval_positive=sum(interval),interval_only=sum(interval & !broad),
        interval_and_broad=sum(interval & broad),broad_only=sum(!interval & broad),
        broad_with_denial=sum(!interval & broad & negative),
        broad_with_dispute=sum(!interval & broad & disputed_history),
        broad_without_interval_reply=sum(!interval & broad & !negative & !direct)),
        by=.(sex=fifelse(as.character(sex)=="2","Women","Men"))][order(-sex)]
    save_table(sx,"share_fracture_sex")
    list(bywave=src,bysex=sx,observed=evidence[,sum(y_adl_nonfx==1 & lower3 %in% 1L)],
        concurrent=evidence[,sum(y_hipfx==1 & lower3 %in% 1L)])
}


# Identical definitions and rounding to the original Table 1, recomputed
# from in-memory baseline records and averaged over completed datasets.
summarise_groups <- function(b,co,imp) {
    groups <- list(Overall=rep(TRUE,nrow(b)),Q1=as.character(b$wealth_q)=="1",
        Q4=as.character(b$wealth_q)=="4",Male=as.character(b$sex)=="1",
        Female=as.character(b$sex)=="2")
    pct <- function(x,yes="1",known=NULL){
        v <- as.character(x)
        ok <- if(is.null(known)) !is.na(v) & !v%in%c("Unknown","95","97") else v%in%known
        c(if(any(ok)) 100*mean(v[ok]%in%yes) else NA_real_, NA_real_,sum(ok))
    }
    ms <- function(v) c(mean(v,na.rm=TRUE),sd(v,na.rm=TRUE),sum(!is.na(v)))
    rbindlist(lapply(names(groups),function(gn) {
        g <- b[groups[[gn]]]
        z <- rbind(
            N=c(nrow(g), NA_real_,nrow(g)),
            "Age, years, mean (SD)"=ms(g$age_base),
            "Female, %"=pct(g$sex,"2"),
            "Rural residence, %"=if(co=="elsa") c(NA_real_,NA_real_,0L)
                else pct(g$urban_rural,if(co=="share") "5" else "1"),
            "Low education, %"=if(co=="share") pct(g$edu_lvl,as.character(0:2),as.character(0:6))
                else pct(g$edu_lvl),
            "BMI >=30 kg/m2, %"=pct(g$bmi_base_grp,"4"),
            "Grip strength, z-score, mean (SD)"=ms(g$grip_base_z),
            "Comorbidity count, mean (SD)"=ms(g$comorb_base),
            "Prior fall, %"=pct(g$fall_prev),
            "Mobility limitation, %"=pct(g$mob_lim),
            "Depressive symptoms, %"=pct(g$depress_bin),
            "MVPA, %"=pct(g$mvpa),
            "Joint pain, %"=pct(g$joint_pain))
        data.table(cohort=co,group=gn,imp=imp,characteristic=rownames(z),
            value=z[,1L],sd=z[,2L],n_nonmissing=z[,3L])
    }))
}
flow <- fread("outputs/audit_logs/stage1_age_comparison.csv")[cutoff==65L & definition=="lower3",
    .(cohort,age_screen,baseline_hip,hip_unknown,severe_after_hip_screen,
        adl_unknown_after_hip_screen,eligible)]
stopifnot(all(flow[,age_screen==eligible+baseline_hip+hip_unknown+severe_after_hip_screen+
    adl_unknown_after_hip_screen]))
asc <- fread("outputs/tables/stage5_adl_nonfx_ascertainment.csv")
sets <- c("share","hrs","charls","elsa")
grouped <- list(); evt <- list(); qprops <- list(); survey <- list()
for(co in sets){
    nimp <- s5meta[cohort==co,n_imp]
    for(i in seq_len(nimp)){
        x <- s5data(s5args(co,i))
        stopifnot(x[k==0L,.N]==flow[cohort==co,eligible])
        if(co=="share") {
            if(i==1L) {
                w <- s7_share_base(x[k==0L,id])
                removed <- x[!id %in% w$id, .(n=sum(k==0L),deaths=sum(d_death),composite=sum(y_comp))]
                stopifnot(removed$composite==0L)
            }
            x <- x[id %in% w$id]
            x[,wealth_q:=w$wealth_q[match(id,w$id)]]
        }
        b <- x[k==0L]
        grouped[[paste(co,i)]] <- summarise_groups(b,co,i)
        qprops[[paste(co,i)]] <- b[,.(cohort=co,imp=i,
            p_f_q1=mean(wealth_q[sex=="2"]=="1"),p_m_q1=mean(wealth_q[sex=="1"]=="1"),
            p_f_q4=mean(wealth_q[sex=="2"]=="4"),p_m_q4=mean(wealth_q[sex=="1"]=="4"))]
        if (i==1L){
            if(co=="share"){
                evsrc <- share_evidence(x)
                x[,country:=w$country[match(id,w$id)]]
                countries <- x[,.(n=sum(k==0L),composite=sum(y_comp),fracture_first=sum(y_hipfx),
                    adl_first=sum(y_adl_nonfx),deaths=sum(d_death),
                    no_return=sum(k==0L)-sum(k==1L)),by=country][order(-n)]
                prior <- fread("outputs/tables/stage3_7_share_country_counts.csv")
                chk <- prior[match(countries$country,country)]
                stopifnot(all(countries$n==chk$n),all(countries$deaths==chk$deaths),
                    all(countries$fracture_first==chk$y_hipfx_events),
                    all(countries$composite==chk$y_comp_events))
                save_table(countries,"share_countries")
                stopifnot(asc[cohort=="share",adl_observed]==evsrc$observed,
                    asc[cohort=="share",concurrent_observed]==evsrc$concurrent)
            }
            # Earlier source reconciliation remains valid: excluded countries contributed no events.
            a <- asc[cohort==co]
            obs <- x[,.(cohort=co,n=sum(k==0L),composite=sum(y_comp),adl_first=sum(y_adl_nonfx),
                fracture_first=sum(y_hipfx),deaths=sum(d_death),no_return=sum(k==0L)-sum(k==1L),
                concurrent_observed=a$concurrent_observed,adl_observed=a$adl_observed,adl_filled=a$adl_filled)]
            stopifnot(obs$adl_first==a$adl_first,obs$fracture_first==a$fracture_first,
                obs$composite==obs$adl_first+obs$fracture_first,
                obs$adl_first==obs$adl_observed+obs$adl_filled)
            evt[[co]] <- obs
            # Match all first-event histories across completed datasets, without an individual export.
            sig <- x[,.(id,k,y_comp,y_hipfx,d_death)]
        } else {
            stopifnot(identical(sig,x[,.(id,k,y_comp,y_hipfx,d_death)]))
        }
        survey[[paste(co,i)]] <- rbindlist(lapply(seq_len(max(x$k)),function(kk){
            start <- x[k==kk-1L & y_comp==0L & d_death==0L,.(id,wealth_q,sex)]
            start[,lost:=!id %in% x[k==kk,id]]
            rbindlist(lapply(c("Overall","Q1","Q4","Women","Men"),function(gg) {
                 st <- start[switch(gg,Overall=rep(TRUE,.N),Q1=wealth_q=="1",Q4=wealth_q=="4",
                     Women=sex=="2",Men=sex=="1")]
                 data.table(cohort=co,imp=i,interval=kk,group=gg,at_risk=nrow(st),lost=sum(st$lost))
            }))
        }))
    }
    rm(x,sig,b)
}
events <- rbindlist(evt)
save_table(events,"events")
print(events)
print(evsrc$bysex)
flow <- flow[match(sets,cohort)]
flow[,n:=events$n]
flow[,country_exclusion:=eligible-n]
stopifnot(flow[cohort=="share",country_exclusion]==removed$n)
save_table(flow,"selection")
props <- rbindlist(qprops)[,lapply(.SD,mean),.SDcols=patterns("^p_"),by=cohort]
save_table(props,"wealth_by_sex")
attrition <- rbindlist(survey)[,.(at_risk=mean(at_risk),lost=mean(lost),pct=mean(lost/at_risk)*100),
        by=.(cohort,interval,group)]
save_table(attrition,"follow_up")
means <- rbindlist(grouped)[,.(value=mean(value),sd=mean(sd),n_nonmissing=mean(n_nonmissing),n_imp=.N),
    by=.(cohort,group,characteristic)]
means[,formatted:=fcase(characteristic=="N",formatC(round(value),format="f",digits=0,big.mark=","),
    is.na(value),"NA",!is.na(sd),sprintf("%.2f (%.2f)",value,sd),default=sprintf("%.1f",value))]
means[,formatted:=trimws(formatted)]
means[,cohort_label:=fifelse(cohort=="share","SHARE W4-W8",toupper(cohort))]
means[,col:=paste(cohort_label,group,sep=" | ")]
prior <- fread("outputs/tables/stage3_5_table1_baseline.csv",na.strings=NULL,colClasses="character")
wide <- dcast(means,characteristic~col,value.var="formatted")
wide <- wide[match(prior$characteristic,characteristic)]
setcolorder(wide,names(prior))
for(nm in grep("SHARE",names(prior),value=TRUE,invert=TRUE)) {
    stopifnot(identical(prior[[nm]],wide[[nm]]))
}
save_table(wide,"baseline")
save_table(means,"baseline_long")
