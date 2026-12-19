# Stage 3.8 module B: exploratory macro-ecological contextualization (SHARE countries + CHN/USA/GBR).
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
dir.create("outputs/tables", recursive=TRUE, showWarnings=FALSE)
dir.create("outputs/audit_logs", recursive=TRUE, showWarnings=FALSE)
# ---- cohort-level observed country/cohort outcomes ----
share <- readRDS("data/02_cdm_person_period/share_pp.rds")[imp_id==1L]
source("R/common.R")
hh <- as.data.table(haven::read_dta(file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$share,
  cohorts$cohorts$share$source$raw_subdir, "Harmonized SHARE/H_SHARE_f2.dta"),
  col_select=tidyselect::any_of(c("mergeid","country"))))
setDT(hh); hh[, iso3 := c(`11`="AUT",`12`="DEU",`13`="SWE",`14`="NLD",`15`="ESP",`16`="ITA",`17`="FRA",`18`="DNK",`20`="CHE",`23`="BEL",`28`="CZE",`29`="POL",`32`="HUN",`33`="PRT",`34`="SVN",`35`="EST")[as.character(as.integer(country))]]
# baseline ids/sex/wealth
b0 <- share[k==0L, .(id, sex=as.character(sex), wealth_q=as.character(wealth_q))]
ev <- share[, .(ever_comp=as.integer(any(y_comp==1L)), ever_hip=as.integer(any(y_hipfx==1L)),
                ever_death=as.integer(any(d_death==1L))), by=id]
d0 <- merge(ev, b0, by="id"); d0 <- merge(d0, hh[, .(id=mergeid, iso3)], by="id", all.x=TRUE)
# country-level observed measures (events >=20)
ctry <- d0[, .(n=.N, y_comp_events=sum(ever_comp), y_hipfx_events=sum(ever_hip), deaths=sum(ever_death),
  female_hip_rate=mean(ever_hip[sex=="2"], na.rm=TRUE), male_hip_rate=mean(ever_hip[sex=="1"], na.rm=TRUE),
  q1_comp_rate=mean(ever_comp[wealth_q=="1"], na.rm=TRUE), q4_comp_rate=mean(ever_comp[wealth_q=="4"], na.rm=TRUE),
  comp_rate=mean(ever_comp), hip_rate=mean(ever_hip)), by=iso3]
ctry <- ctry[!is.na(iso3) & y_comp_events>=20]
ctry[, `:=`(crude_wealth_gap_comp=q1_comp_rate-q4_comp_rate,
            crude_female_hip_excess=female_hip_rate-male_hip_rate)]
# main cohorts observed crude measures
main_map <- c(charls="CHN", elsa="GBR", hrs="USA")
main_rows <- list()
for (co in names(main_map)) {
  dd <- readRDS(file.path("data/02_cdm_person_period", paste0(co, "_pp.rds")))[imp_id==1L]
  bb <- dd[k==0L, .(id, sex=as.character(sex), wealth_q=as.character(wealth_q))]
  ee <- dd[, .(ever_comp=as.integer(any(y_comp==1L)), ever_hip=as.integer(any(y_hipfx==1L)),
               ever_death=as.integer(any(d_death==1L))), by=id]
  z <- merge(ee, bb, by="id")
  main_rows[[co]] <- z[, .(iso3=main_map[co], n=.N, y_comp_events=sum(ever_comp), y_hipfx_events=sum(ever_hip), deaths=sum(ever_death),
    female_hip_rate=mean(ever_hip[sex=="2"], na.rm=TRUE), male_hip_rate=mean(ever_hip[sex=="1"], na.rm=TRUE),
    q1_comp_rate=mean(ever_comp[wealth_q=="1"], na.rm=TRUE), q4_comp_rate=mean(ever_comp[wealth_q=="4"], na.rm=TRUE),
    comp_rate=mean(ever_comp), hip_rate=mean(ever_hip))]
}
main_dt <- rbindlist(main_rows, use.names=TRUE, fill=TRUE)
main_dt[, `:=`(crude_wealth_gap_comp=q1_comp_rate-q4_comp_rate,
               crude_female_hip_excess=female_hip_rate-male_hip_rate)]
allc <- rbindlist(list(ctry, main_dt), use.names=TRUE, fill=TRUE)
# ---- macro covariates ----
gini <- fread("data/00_external_macro/WDI_SI.POV.GINI.csv")
gini[, year := as.integer(year)]; gini <- gini[is.finite(value) & !is.na(value)]
gini_latest <- gini[order(country_iso3, -year)][, .SD[1], by=country_iso3][, .(iso3=country_iso3, gini=value, gini_year=year)]
gii <- fread("data/00_external_macro/UNDP_HDR26_Composite_indices_complete_time_series.csv")
gii_col <- grep("^gii_[0-9]{4}$", names(gii), value=TRUE)
gii_long <- melt(gii[, c("iso3", gii_col), with=FALSE], id.vars="iso3", variable.name="gii_year", value.name="gii", variable.factor=FALSE)
gii_long[, gii_year := as.integer(sub("gii_","",gii_year))]
gii_latest <- gii_long[is.finite(gii)][order(iso3, -gii_year)][, .SD[1], by=iso3][, .(iso3, gii, gii_year)]
ltc <- fread("data/00_external_macro/OECD_LTC_total_pct_GDP.csv")
ltc[, year := as.integer(TIME_PERIOD)]
ltc_latest <- ltc[is.finite(OBS_VALUE)][order(REF_AREA, -year)][, .SD[1], by=REF_AREA][, .(iso3=REF_AREA, ltc_pct_gdp=OBS_VALUE, ltc_year=year)]
# merge macro
allc <- merge(allc, gini_latest, by="iso3", all.x=TRUE)
allc <- merge(allc, gii_latest, by="iso3", all.x=TRUE)
allc <- merge(allc, ltc_latest, by="iso3", all.x=TRUE)
# IOF DXA is only in PDF; record explicit NA + provenance rather than fabricate
allc[, `:=`(dxa_per_million=NA_real_, dxa_source="IOF SCOPE 2021 PDF only; country DXA per-million values are graphical/non-machine-readable and were not extracted")]
allc[, country_lab := c(AUT="Austria",BEL="Belgium",CHE="Switzerland",CHN="China",CZE="Czech Republic",DEU="Germany",DNK="Denmark",
  ESP="Spain",EST="Estonia",FRA="France",GBR="United Kingdom",HUN="Hungary",ITA="Italy",NLD="Netherlands",POL="Poland",
  PRT="Portugal",SVN="Slovenia",SWE="Sweden",USA="United States")[iso3]]
setorder(allc, iso3)
fwrite(allc, "outputs/tables/stage3_8_B_country_macro_dataset.csv")
# ---- Spearman correlations ----
vars <- c("gini","gii","ltc_pct_gdp")
outs <- c("comp_rate","crude_wealth_gap_comp","female_hip_rate","crude_female_hip_excess")
corr <- list()
for (v in vars) for (o in outs) {
  z <- allc[is.finite(get(v)) & is.finite(get(o))]
  if (nrow(z) >= 8 && length(unique(z[[v]])) > 1 && length(unique(z[[o]])) > 1) {
    ct <- suppressWarnings(cor.test(z[[v]], z[[o]], method="spearman"))
    corr[[paste(v,o)]] <- data.table(macro_variable=v, outcome=o, n=nrow(z), spearman_rho=unname(ct$estimate), p_value=ct$p.value,
      interpretation="Exploratory ecological association only; not causal")
  }
}
corr <- rbindlist(corr, use.names=TRUE)
fwrite(corr, "outputs/tables/stage3_8_B_spearman.csv")