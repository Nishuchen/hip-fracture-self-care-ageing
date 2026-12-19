# Internal SHARE event adjudication on the key set passed by the caller.
# Source after R/common.R, do not export participant keys.
s7_evidence <- function(x) {
    mp <- fread("config/variable_map/share_map.csv",encoding="UTF-8")
    stopifnot(!any(grepl("TO_VERIFY",mp$raw_var)))
    input <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$share,
        cohorts$cohorts$share$source$raw_subdir)
    fields <- c("raw_key","hip_prev_broad","hip_since_last","hip_since_last_n",
        "adl_toilet","adl_bed","adl_bath")
    disputed <- c("hip_another","hip_dispute_pre","hip_dispute_reason")
    pieces <- lapply(5:8,function(w){
        ff <- c(fields,if(w==5L) disputed)
        source <- unique(mp[wave==w & std_var=="hip_prev_broad",source_file])
        m <- mp[wave==w & std_var %in% ff & source_file %in% source]
        stopifnot(length(source)==1L,nrow(m)==length(ff),setequal(m$std_var,ff),all(nzchar(m$raw_var)))
        d <- as.data.table(haven::read_dta(file.path(input,source),
            col_select=tidyselect::all_of(m$raw_var)))
        setnames(d,m$raw_var,m$std_var)
        stopifnot(!anyDuplicated(d$raw_key))
        d <- d[raw_key %in% x[k==w-4,id]]
        for (f in setdiff(disputed,ff)) d[,(f):=NA_real_]
        d[,id:=as.character(raw_key)]
        for (f in setdiff(c(fields,disputed),"raw_key")) d[,(f):=as.numeric(get(f))]
        for (f in c("adl_toilet","adl_bed","adl_bath")) d[!get(f) %in% c(0,1),(f):=NA_real_]
        d[,lower3:=as.integer(adl_toilet==1L & adl_bed==1L & adl_bath==1L)]
        # Reconstruct the Stage 1 interval evidence separately from the broad diagnostic item.
        d[,direct:=hip_since_last %in% 1L]
        d[,interval:=(direct | hip_since_last_n %in% 1:3 | hip_another %in% 1L) &
              !(hip_dispute_pre %in% 1L | hip_dispute_reason %in% c(1,3))]
        d[,broad:=hip_prev_broad %in% 1L]
        d[,negative:=hip_since_last %in% 5L]
        d[,disputed_history:=hip_dispute_pre %in% 1L | hip_dispute_reason %in% c(1,3)]
        d[,.(id,k=w-4L,lower3,interval,broad,negative,direct,disputed_history)]
    })

    stopifnot(!anyDuplicated(x[,.(id,k)]), all(x$k %in% 1:4))
    e <- rbindlist(pieces)[x,on=.(id,k)]
    stopifnot(identical(e$id,x$id),all(e$k==x$k))
    e[]
}
s7_interval <- function(ids_and_waves) {
    e <- s7_evidence(ids_and_waves[,.(id,k)])
    stopifnot(!anyNA(e$interval), all(e$interval|e$broad))
    e$interval
}
