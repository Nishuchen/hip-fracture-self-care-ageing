# Reconcile first events to harmonised source items, never exporting identifiers.
source("R/stage5_adl.R"); source("R/stage1_5_audit.R")
source_event_check <- function(co){
  env <- new.env(parent=globalenv())
  sys.source(paste0("R/stage1/",co,".R"),envir=env)
  # Suppress legacy audit side-effects on first-stage files.
  env$write_stage1_table <- env$writeLines <- env$export_stage1_elsa_audits <- function(...) invisible(NULL)
  make <- env[[paste0("build_",co,"_stage1")]]
  z <- if(co=="charls") make(write_audit=FALSE) else make()
  z[,lower3:=threshold15(z,cohorts$stage1$lower_limb_common,3L)]
  z[,severe5:=threshold15(z,cohorts$stage1$basic_common,3L)]
  x <- s5data(s5args(co,1L))
  stopifnot(setequal(stage15_eligible_ids(z),x[k==0,id]),!anyDuplicated(z,by=c("id","k")))
  y <- z[,.(id,k,hip,lower3)][x,on=.(id,k)]
  stopifnot(nrow(x)==nrow(y),all(y[y_adl_nonfx==1, is.na(lower3)|lower3==1]),
            all(y[y_hipfx==1,hip==1]),all(y[y_adl_nonfx==1, is.na(hip)|hip==0]))
  b <- y[,.(cohort=co,n=sum(k==0),n_followup_rows=sum(k>0 & d_death==0),
            adl_missing=sum(k>0 & d_death==0 & is.na(lower3)),
            hip_missing=sum(k>0 & d_death==0 & is.na(hip)),
            adl_first=sum(y_adl_nonfx),adl_observed=sum(y_adl_nonfx==1 & lower3 %in% 1L),
            adl_filled=sum(y_adl_nonfx==1 & is.na(lower3)),adl_lacking_hip=sum(y_adl_nonfx==1 & is.na(hip)),
            adl_both_known=sum(y_adl_nonfx==1 & lower3 %in% 1L & hip %in% 0L),
            fracture_first=sum(y_hipfx),concurrent_observed=sum(y_hipfx==1 & lower3 %in% 1L),
            no_return=sum(k==0)-sum(k==1))]
  stopifnot(b$adl_observed+b$adl_filled==b$adl_first)
  print(b); b
}
pop <- fread("data/00_external_macro/WPP2024_PopulationByAge5GroupSex_Medium.csv",
             select=c("ISO3_code","Variant","Time","AgeGrpStart","PopMale","PopFemale"))
iso <- c("AUT","BEL","CZE","DNK","EST","FRA","DEU","HUN","ITA","NLD","POL","PRT","SVN","ESP","SWE","CHE")
pp <- pop[Variant=="Medium"&Time%in%c(2026,2040)&AgeGrpStart>=65 & ISO3_code%in%iso,
          .(pop16=sum(PopMale+PopFemale)*1000,pop13=sum((PopMale+PopFemale)*(!ISO3_code%in%c("HUN","POL","PRT")))*1000),by=.(year=Time)]
stopifnot(max(abs(pp[order(year),pop16]-fread("outputs/tables/stage3_8_A1_population_inputs.csv")[cohort=="share",total]))<1)
s5write(pp,"denominators")
s5write(rbindlist(lapply(s5meta$cohort,source_event_check)),"ascertainment")
