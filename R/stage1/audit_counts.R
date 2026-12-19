# Descriptive counts only. One cohort is held in memory per process. No modelling.
# Three-valued threshold: unknown items may change the verdict, never assume zero.
threshold_flag <- function(d, items, threshold) {
  x <- as.matrix(d[, ..items]); stopifnot(threshold>0L,threshold<=ncol(x))
  pos <- rowSums(x==1L,na.rm=TRUE); unk <- rowSums(is.na(x))
  fifelse(pos>=threshold,1L,fifelse(pos+unk<threshold,0L,NA_integer_))
}
ratio_pct <- function(x,n) ifelse(n>0,100*x/n,NA_real_)
check_audit_panel <- function(x,tag) {
  stopifnot(is.data.table(x),nrow(x)>0L,tag %in% cohorts$stage1$audit_roots)
  bin <- c('interviewed','death','hip','walk','bed','toilet','bath','dress','eat','pain','fall','mob','depress_bin','mvpa')
  need <- c('id','k','age',bin)
  if (length(m <- setdiff(need,names(x)))) stop(tag,': audit fields absent: ',paste(m,collapse=', '))
  if ('cohort' %in% names(x) && !all(x[['cohort']]==tag)) stop('Mixed cohorts')
  stopifnot(is.character(x$id),!anyNA(x$id),!any(!nzchar(trimws(x$id))),
            setequal(unique(x$k),0:4),is.numeric(x$age),!anyDuplicated(x,by=c('id','k')),
            !anyNA(x$interviewed),!anyNA(x$death),any(x$interviewed==1L & x$k==0L),
            all(is.na(x$age) | (is.finite(x$age) & x$age>=0 & x$age<=120)))
  for(v in c(bin,intersect('hip_broad',names(x)))) {
    if(!all(is.na(x[[v]]) | x[[v]] %in% c(0,1))) stop(tag,' unhandled codes in ',v)
    set(x,j=v,value=as.integer(x[[v]]))
  }
  setorder(x,id,k)
  invisible(TRUE)
}
# Keep just the analytic primitives; the six-item cross-room item is not
# universally distinct from transfer. Use five common basic ADLs for entry.
prepare_audit <- function(x,tag) {
  check_audit_panel(x,tag)
  n <- as.integer(cohorts$stage1$adl_threshold)
  x[,severe5:=threshold_flag(x,cohorts$stage1$basic_common,n)]
  x[,lower3:=threshold_flag(x,cohorts$stage1$lower_limb_common,n)]
  x[,lower4:=threshold_flag(x,cohorts$stage1$lower_limb_items,n)]
  x[,red:=threshold_flag(x,c('pain','fall','mob'),1L)]
  x[,.(id,k,age,interviewed,death,hip,walk,bed,toilet,bath,dress,eat,pain,fall,mob,red,
       depress_bin,mvpa,lower3,lower4,severe5)]
}
# k = 0 is the eligibility visit. Prevalent or unknown baseline fracture and
# severe ADL are reported separately. Grip, BMI, MVPA and future visits do not
# define entry. A death tie is counted as death, not a competing outcome.
audit_cut <- function(x,tag,cut,definition='lower3') {
  b <- x[k==0L & interviewed==1L & death==0L & !is.na(age) & age>=cut]
  if(!nrow(b)) stop('No age-eligible interviewees for ',tag)
  base_adl <- b$severe5
  if(definition=='lower4') base_adl <- as.integer(base_adl==1L | b$lower4==1L)
  nohip <- b$hip %in% 0L
  eligible <- nohip & base_adl %in% 0L
  flow <- data.table(cohort=tag,cutoff=cut,definition=definition,age_screen=nrow(b),
      baseline_hip=sum(b$hip %in% 1L),hip_unknown=sum(is.na(b$hip)),
      severe_after_hip_screen=sum(nohip & base_adl %in% 1L),
      adl_unknown_after_hip_screen=sum(nohip & is.na(base_adl)),
      eligible=sum(eligible),baseline_red=sum(eligible & b$red %in% 1L),
      baseline_red_unknown=sum(eligible & is.na(b$red)),baseline_mvpa_observed=sum(eligible & !is.na(b$mvpa)))
  stopifnot(flow[,age_screen==baseline_hip+hip_unknown+severe_after_hip_screen+adl_unknown_after_hip_screen+eligible])
  y <- b[eligible]; n <- nrow(y)
  # Boolean state vectors align by matching to the original baseline IDs, never by row position.
  at_risk <- hip_risk <- rep(TRUE,n)
  ever <- y$red %in% 1L; partial <- is.na(y$red)
  ever_inclusive <- ever
  ever_nonpain <- y$fall %in% 1L | y$mob %in% 1L
  at_least_one <- rep(FALSE,n); result <- vector('list',4L)
  waves <- cohorts$cohorts[[tag]]$waves_main
  for(t in 1:4) {
    curr <- x[k==t]; idx <- match(y$id,curr$id)
    death <- curr$death[idx] %in% 1L
    seen <- curr$interviewed[idx] %in% 1L & !death
    hip <- curr$hip[idx]; adl <- curr[[definition]][idx]; trigger <- curr$red[idx]
    newhip <- hip %in% 1L
    newadl <- adl %in% 1L
    observed <- at_risk & seen
    at_least_one <- at_least_one | observed
    outcome <- observed & (newhip | newadl)
    # If one component is present the composite is positive even when the other is missing.
    uncertain <- observed & !outcome & (is.na(hip) | is.na(adl))
    retained <- observed & !outcome & !uncertain
    hiponly <- hip_risk & seen & newhip
    red_prev <- sum(ever)
    ever_inclusive <- ever_inclusive | (observed & trigger %in% 1L)
    # Prospective trigger: only at untreated decision opportunities k=0..3,
    # while event-free. Do not use the visit that first documents the endpoint.
    if(t<4L) {
      ever <- ever | (retained & trigger %in% 1L)
      ever_nonpain <- ever_nonpain | (retained & (curr$fall[idx] %in% 1L | curr$mob[idx] %in% 1L))
      partial <- partial | (retained & is.na(trigger))
    }
    result[[t]] <- data.table(cohort=tag,cutoff=cut,definition=definition,k=t,
       interval=paste0('W',waves[t],'-W',waves[t+1L]),risk_start=sum(at_risk),
       deaths=sum(at_risk & death),not_seen=sum(at_risk & !seen & !death),
       interviewed=sum(observed),outcome_uncertain=sum(uncertain),
       hip_first=sum(observed & newhip),adl_first=sum(observed & newadl),
       overlap=sum(observed & newhip & newadl),composite=sum(outcome),remain=sum(retained),
       hip_only_start=sum(hip_risk),hip_independent=sum(hiponly),
       known_positive_before=red_prev,death_event_tie=sum(at_risk & death & (newhip | newadl)))
    at_risk <- retained
    # A separate hip-only endpoint does not censor an earlier nonfracture ADL.
    hip_risk <- hip_risk & seen & hip %in% 0L
  }
  intervals <- rbindlist(result)
  stopifnot(all(intervals[,risk_start==deaths+not_seen+outcome_uncertain+composite+remain]),
            all(intervals[,composite==hip_first+adl_first-overlap]),
            all(intervals$risk_start==c(n,head(intervals$remain,-1L))),
            sum(intervals$composite)<=n, sum(intervals$hip_independent)<=n)
  summary <- cbind(flow,intervals[,.(hip_first=sum(hip_first),hip_independent=sum(hip_independent),
            adl_first=sum(adl_first),overlap=sum(overlap),composite=sum(composite),
            deaths=sum(deaths),lost=sum(not_seen),indeterminate=sum(outcome_uncertain),
            no_event_at_end=last(remain))])
  summary[,`:=`(observed_followup=sum(at_least_one),red_ever=sum(ever),red_possible_unknown=sum(!ever & partial),
      red_pct=ratio_pct(sum(ever),n),red_inclusive=sum(ever_inclusive),red_inclusive_pct=ratio_pct(sum(ever_inclusive),n),
      red_without_pain_n=sum(ever_nonpain),red_without_pain_pct=ratio_pct(sum(ever_nonpain),n),
      baseline_red_pct=ratio_pct(baseline_red,n))]
  stopifnot(sum(ever_nonpain)<=sum(ever),sum(ever)<=sum(ever_inclusive))
  list(summary=summary,intervals=intervals)
}
cohort_counts <- function(x,tag) {
  x <- prepare_audit(x,tag)
  coverage <- x[interviewed==1L & death==0L,{
    v <- c('hip','walk','bed','toilet','bath','dress','eat','pain','fall','mob','red','mvpa','depress_bin','lower3','lower4','severe5')
    c(list(interviews=.N),lapply(.SD,function(a) sum(!is.na(a))))
  },by=k,.SDcols=c('hip','walk','bed','toilet','bath','dress','eat','pain','fall','mob','red','mvpa','depress_bin','lower3','lower4','severe5')]
  setorder(coverage,k);coverage[,`:=`(cohort=tag,wave=cohorts$cohorts[[tag]]$waves_main[k+1L])]
  definitions <- c('lower3','severe5')
  if (nrow(coverage)==5L && all(coverage$walk>0L)) definitions <- c(definitions,'lower4')
  pairs <- lapply(definitions,function(d) lapply(cohorts$stage1$thresholds,function(t) audit_cut(x,tag,t,d)))
  pairs <- do.call(c,pairs)
  ans <- list(summary=rbindlist(lapply(pairs,`[[`,'summary')),intervals=rbindlist(lapply(pairs,`[[`,'intervals')),
              coverage=coverage)
  stopifnot(all(ans$summary[,all(diff(eligible)<=0L & diff(composite)<=0L & diff(hip_first)<=0L),by=definition]$V1))
  ans
}
