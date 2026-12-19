# SHARE countries with scheduled interviews at both waves 4 and 5.
# Internal joins only. The retained population includes individual nonrespondents.
# Source after R/common.R. Reuse the exact stage 2 quartile function without loading mice.
s7_quartile <- local({
    f <- Filter(function(e) is.call(e) && identical(e[[1]],quote(`<-`)) &&
        identical(e[[2]],quote(s2_quartile)), as.list(parse('R/stage2_cdm.R')))
    stopifnot(length(f)==1L)
    s2_num <- function(x) suppressWarnings(as.numeric(x))
    eval(f[[1L]][[3L]])
})
s7_share_base <- function(ids){
    tag <- c(EE="Estonia", CZ="Czech Republic", FR="France", F1="France", AT="Austria",
        Bn="Belgium", Bf="Belgium",ES="Spain",IT="Italy",Cg="Switzerland",Cf="Switzerland",
        Ci="Switzerland",NL="Netherlands",SE="Sweden",HU="Hungary",SI="Slovenia",
        DK="Denmark", DE="Germany", PT="Portugal", PL="Poland")
    country_names <- unname(tag[substr(ids,1L,2L)])
    stopifnot(!anyNA(country_names), !anyDuplicated(ids))
    b <- data.table(id=as.character(ids),country=country_names)
    # Freeze country counts against the harmonised country-field audit before exclusion.
    check <- fread("outputs/tables/stage3_7_share_country_counts.csv")
    tab <- b[,.(n=.N),by=country]
    stopifnot(setequal(tab$country,check$country),
        all(tab$n==check$n[match(tab$country,check$country)]))
    b <- b[!country %in% c("Hungary","Poland","Portugal")]
    mp <- fread("config/variable_map/share_map.csv",encoding="UTF-8")
    fields <- c("raw_key","implicat","imp_hnetw")
    m <- mp[wave=="4" & source_file %in% mp[wave=="4" & std_var=="imp_hnetw",source_file] &
        std_var %in% fields]
    stopifnot(nrow(m)==3L, setequal(m$std_var,fields), uniqueN(m$source_file)==1L,
        !any(grepl("TO_VERIFY",m$raw_var)), all(nzchar(m$raw_var)))
    src <- file.path(cohorts$phase0$root,cohorts$phase0$scan_roots$share,
        cohorts$cohorts$share$source$raw_subdir,m$source_file[1L])
    d <- as.data.table(haven::read_dta(src,col_select=tidyselect::all_of(m$raw_var)))
    setnames(d,m$raw_var,m$std_var)
    d <- d[implicat==1L]
    stopifnot(!anyDuplicated(d$raw_key))
    b[,wealth_raw:=as.numeric(d$imp_hnetw[match(id,d$raw_key)])]
    b[,wealth_q:=factor(s7_quartile(wealth_raw),levels=1:4)]
    stopifnot(!anyNA(b),uniqueN(b$country)==13L)
    b[]
}
