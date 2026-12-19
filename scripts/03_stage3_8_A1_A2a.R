# Stage 3.8 A1 population burden and A2a YLD extension (using downloaded official files).
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
dir.create("outputs/tables", recursive=TRUE, showWarnings=FALSE)
dir.create("outputs/audit_logs", recursive=TRUE, showWarnings=FALSE)

# ---------- population inputs ----------
wpp <- fread("data/00_external_macro/WPP2024_PopulationByAge5GroupSex_Medium.csv",
             select=c("ISO3_code","Location","Variant","Time","AgeGrpStart","PopMale","PopFemale"))
wpp <- wpp[Variant=="Medium" & Time %in% c(2026L,2040L) & AgeGrpStart>=65]
share_iso <- c("AUT","BEL","CZE","DNK","EST","FRA","DEU","HUN","ITA","NLD","POL","PRT","SVN","ESP","SWE","CHE")
ons <- fread("data/00_external_macro/ONS_England_2024based_npp_longformat.csv",
             select=c("projection_name","country","sex","age","year","population"))
ons <- ons[country=="en" & year %in% c(2026L,2040L) & age>=65 & grepl("Principal", projection_name, ignore.case=TRUE) & is.finite(population)]
ons_pop <- ons[, .(male=sum(population[sex=="M"], na.rm=TRUE), female=sum(population[sex=="F"], na.rm=TRUE)), by=year]
pop <- rbindlist(list(
  wpp[ISO3_code=="CHN", .(cohort="charls", male=sum(PopMale)*1000, female=sum(PopFemale)*1000), by=.(year=Time)],
  wpp[ISO3_code=="USA", .(cohort="hrs", male=sum(PopMale)*1000, female=sum(PopFemale)*1000), by=.(year=Time)],
  wpp[ISO3_code %in% share_iso, .(cohort="share", male=sum(PopMale)*1000, female=sum(PopFemale)*1000), by=.(year=Time)],
  ons_pop[, .(cohort="elsa", year=as.integer(year), male=male, female=female)]
), use.names=TRUE)
pop[, `:=`(total=male+female)]
# sex x wealth composition from observed baseline CDM
comp <- list()
for (co in c("charls","elsa","share","hrs")) {
  d <- readRDS(file.path("data/02_cdm_person_period", paste0(co, "_pp.rds")))[imp_id==1L & k==0L,
      .(id, sex=as.character(sex), wealth_q=as.character(wealth_q))]
  pr <- d[, .N, by=.(sex, wealth_q)][, prop := N/sum(N), by=sex]
  for (sx in c("1","2")) for (q in c("1","4")) {
    comp[[paste(co,sx,q)]] <- data.table(cohort=co, sex=ifelse(sx=="1","male","female"), wealth_q=q,
      prop=pr[sex==sx & wealth_q==q]$prop[1])
  }
}
comp <- rbindlist(comp)
compw <- dcast(comp, cohort ~ sex + wealth_q, value.var="prop")
setnames(compw, c("male_1","male_4","female_1","female_4"), c("p_m_q1","p_m_q4","p_f_q1","p_f_q4"), skip_absent=TRUE)
pop <- merge(pop, compw, by="cohort", all.x=TRUE)
pop[, `:=`(Q1 = male*p_m_q1 + female*p_f_q1, Q4 = male*p_m_q4 + female*p_f_q4,
           FQ1 = female*p_f_q1, MQ4 = male*p_m_q4)]
fwrite(pop, "outputs/tables/stage3_8_A1_population_inputs.csv")

# Stop here when only the inputs for the joint analysis are requested.
if ("--inputs-only" %in% commandArgs(trailingOnly=TRUE)) quit(save="no")

# ---------- risk draw loader ----------
load_draws <- function(co) {
  af <- list.files("outputs/tables", sprintf("^stage3_bootstrap_%s_imp[0-9]+\\.rds$", co), full.names=TRUE)
  A <- rbindlist(lapply(af, function(f) { z <- readRDS(f); z$layerA[, `:=`(imp_id=z$imp_id, draw=paste(z$imp_id, replicate_id, sep="_"))]; z$layerA }), use.names=TRUE, fill=TRUE)
  B <- rbindlist(lapply(af, function(f) { z <- readRDS(f); z$layerB[, `:=`(imp_id=z$imp_id, draw=paste(z$imp_id, replicate_id, sep="_"))]; z$layerB }), use.names=TRUE, fill=TRUE)
  uf <- list.files("outputs/tables", sprintf("^stage3_5_universal_bootstrap_%s_imp[0-9]+\\.rds$", co), full.names=TRUE)
  U <- rbindlist(lapply(uf, function(f) { z <- readRDS(f); z$result[, `:=`(imp_id=z$imp_id, draw=paste(z$imp_id, replicate_id, sep="_"))]; z$result }), use.names=TRUE, fill=TRUE)
  list(A=A, B=B, U=U)
}
# point helpers
Ac <- fread("outputs/tables/stage3_layerA_ci.csv")
Bc <- fread("outputs/tables/stage3_5_layerB_all_ci_long.csv")
Uc <- fread("outputs/tables/stage3_5_layerB_universal_ci_long.csv")
ptA <- function(co, oc, ct, m) Ac[cohort==co & outcome==oc & contrast==ct & metric==m]$point[1]
ptB <- function(co, ct, st, m) Bc[cohort==co & contrast==ct & strategy==st & metric==m]$point[1]
ptU <- function(co, ct, st, m) Uc[cohort==co & contrast==ct & strategy==st & metric==m]$point[1]
# group-point risks natural and intervention
qfun <- function(Arow, co, oc, ct, side) Arow[cohort==co & outcome==oc & contrast==ct & draw==dr][[side]][1]
# extract per-draw natural risks for Q1/Q4/F/M/FQ1/MQ4
get_nat <- function(A) {
  A1 <- A[outcome=="y_comp" & contrast=="Q1_vs_Q4", .(draw, Q1=risk_total_disadvantaged, Q4=risk_total_advantaged)]
  A2 <- A[outcome=="y_comp" & contrast=="Female_vs_Male", .(draw, F=risk_total_disadvantaged, M=risk_total_advantaged)]
  A3 <- A[outcome=="y_comp" & contrast=="FemaleQ1_vs_MaleQ4", .(draw, FQ1=risk_total_disadvantaged, MQ4=risk_total_advantaged)]
  merge(merge(A1, A2, by="draw"), A3, by="draw")
}
# strategy risks per draw
get_strat <- function(B, co, contrast, strategy) {
  B[cohort==co & contrast==contrast & strategy==strategy,
    .(draw, nat=risk_disadvantaged_natural, aft=risk_disadvantaged_after, advnat=risk_advantaged_natural)]
}
get_univ <- function(U, co, contrast) {
  U[cohort==co & contrast==contrast & strategy=="M2_clin_universal",
    .(draw, nat=risk_disadvantaged_natural, univ=risk_disadvantaged_universal, advnat=risk_advantaged_natural, advuniv=risk_advantaged_universal)]
}
# point group risks
pnat <- function(co, oc) {
  list(Q1=ptA(co,oc,"Q1_vs_Q4","risk_total_disadvantaged"), Q4=ptA(co,oc,"Q1_vs_Q4","risk_total_advantaged"),
       F=ptA(co,oc,"Female_vs_Male","risk_total_disadvantaged"), M=ptA(co,oc,"Female_vs_Male","risk_total_advantaged"),
       FQ1=ptA(co,oc,"FemaleQ1_vs_MaleQ4","risk_total_disadvantaged"), MQ4=ptA(co,oc,"FemaleQ1_vs_MaleQ4","risk_total_advantaged"))
}
# summary helper
summ <- function(vals, point) {
  q <- quantile(vals, c(.025,.975), na.rm=TRUE, names=FALSE)
  list(estimate=point, ui_low=q[1], ui_high=q[2])
}
rows <- list()
cohort_lab <- c(charls="China (CHARLS)", elsa="England (ELSA)", share="Europe (SHARE 16 countries)", hrs="United States (HRS)")
for (co in c("charls","elsa","share","hrs")) {
  cat("A1 processing", co, "\n"); flush.console()
  dr <- load_draws(co)
  A <- dr$A; B <- dr$B; U <- dr$U
  natd <- get_nat(A)
  pn <- pnat(co, "y_comp"); pnh <- pnat(co, "y_hipfx")
  # fill missing universal for CHARLS if present; all main cohorts have U
  for (yr in c(2026L,2040L)) {
    pp <- pop[cohort==co & year==yr]
    tpop <- list(Q1=pp$Q1, Q4=pp$Q4, F=pp$female, M=pp$male, FQ1=pp$FQ1, MQ4=pp$MQ4)
    # natural risk draws + point
    for (metric in c("excess_Q1_vs_Q4","excess_Female_vs_Male","excess_FemaleQ1_vs_MaleQ4")) {
      oc <- if (metric=="excess_Q1_vs_Q4") "Q1_vs_Q4" else if (metric=="excess_Female_vs_Male") "Female_vs_Male" else "FemaleQ1_vs_MaleQ4"
      nm <- if (metric=="excess_Q1_vs_Q4") c("Q1","Q4") else if (metric=="excess_Female_vs_Male") c("F","M") else c("FQ1","MQ4")
      tgt <- if (metric=="excess_Q1_vs_Q4") tpop$Q1 else if (metric=="excess_Female_vs_Male") tpop$F else tpop$FQ1
      # y_comp
      vd <- tgt * (natd[[nm[1]]] - natd[[nm[2]]])
      vp <- tgt * (pn[[nm[1]]] - pn[[nm[2]]])
      s <- summ(vd, vp)
      rows[[paste(co,yr,metric,"y_comp")]] <- data.table(cohort=co, year=yr, outcome="y_comp", contrast=oc, metric=metric,
        estimate=s$estimate, ui_low=s$ui_low, ui_high=s$ui_high, population_base=tgt)
      # y_hipfx
      Ah <- A[outcome=="y_hipfx"]
      A1h <- Ah[contrast=="Q1_vs_Q4", .(draw, Q1=risk_total_disadvantaged, Q4=risk_total_advantaged)]
      A2h <- Ah[contrast=="Female_vs_Male", .(draw, F=risk_total_disadvantaged, M=risk_total_advantaged)]
      A3h <- Ah[contrast=="FemaleQ1_vs_MaleQ4", .(draw, FQ1=risk_total_disadvantaged, MQ4=risk_total_advantaged)]
      nh <- merge(merge(A1h,A2h,by="draw"), A3h, by="draw")
      vdh <- tgt * (nh[[nm[1]]] - nh[[nm[2]]])
      vph <- tgt * (pnh[[nm[1]]] - pnh[[nm[2]]])
      sh <- summ(vdh, vph)
      rows[[paste(co,yr,metric,"y_hipfx")]] <- data.table(cohort=co, year=yr, outcome="y_hipfx", contrast=oc, metric=metric,
        estimate=sh$estimate, ui_low=sh$ui_low, ui_high=sh$ui_high, population_base=tgt)
    }
    for (ct in c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")) {
      nm <- if (ct=="Q1_vs_Q4") c("Q1","Q4") else if (ct=="Female_vs_Male") c("F","M") else c("FQ1","MQ4")
      tgt <- if (ct=="Q1_vs_Q4") tpop$Q1 else if (ct=="Female_vs_Male") tpop$F else tpop$FQ1
      for (st in c("M1_stoch","M2_stoch")) {
        sdr <- get_strat(B, co, ct, st)
        # draws aligned with natural
        vd <- tgt * (sdr$nat - sdr$aft)
        vp <- tgt * (ptB(co,ct,st,"gap_natural") - ptB(co,ct,st,"gap_after"))
        s <- summ(vd, vp)
        rows[[paste(co,yr,ct,st,"averted")]] <- data.table(cohort=co,year=yr,outcome="y_comp",contrast=ct,
          metric=paste0("averted_",st), estimate=s$estimate, ui_low=s$ui_low, ui_high=s$ui_high, population_base=tgt)
        vres <- tgt * (sdr$aft - sdr$advnat)
        vpres <- tgt * ptB(co,ct,st,"gap_after")
        sr <- summ(vres, vpres)
        rows[[paste(co,yr,ct,st,"residual")]] <- data.table(cohort=co,year=yr,outcome="y_comp",contrast=ct,
          metric=paste0("residual_",st), estimate=sr$estimate, ui_low=sr$ui_low, ui_high=sr$ui_high, population_base=tgt)
      }
      udr <- get_univ(U, co, ct)
      vd <- tgt * (udr$nat - udr$univ)
      vp <- tgt * (ptU(co,ct,"M2_clin_universal","risk_disadvantaged_natural") - ptU(co,ct,"M2_clin_universal","risk_disadvantaged_universal"))
      s <- summ(vd, vp)
      rows[[paste(co,yr,ct,"universal_averted")]] <- data.table(cohort=co,year=yr,outcome="y_comp",contrast=ct,
        metric="averted_M2_universal", estimate=s$estimate, ui_low=s$ui_low, ui_high=s$ui_high, population_base=tgt)
      vres <- tgt * (udr$univ - udr$advuniv)
      vpres <- tgt * ptU(co,ct,"M2_clin_universal","gap_universal")
      sr <- summ(vres, vpres)
      rows[[paste(co,yr,ct,"universal_residual")]] <- data.table(cohort=co,year=yr,outcome="y_comp",contrast=ct,
        metric="residual_M2_universal", estimate=sr$estimate, ui_low=sr$ui_low, ui_high=sr$ui_high, population_base=tgt)
    }
  }
}
A1 <- rbindlist(rows, use.names=TRUE)
# add window labels
A1[, window := fifelse(cohort=="elsa", ifelse(year==2026L,"2026-2030","2040-2044"), ifelse(year==2026L,"2026-2034","2040-2048"))]
A1[, cohort_lab := cohort_lab[cohort]]
setcolorder(A1, c("cohort","cohort_lab","year","window","outcome","contrast","metric","population_base","estimate","ui_low","ui_high"))
fwrite(A1, "outputs/tables/stage3_8_A1_population_burden.csv")

# ---------- A2a YLD ----------
# Local GBD 2021 file contains no hip-fracture health state; use verified severe lower-limb weight as documented conservative proxy for hip.
gbd <- fread("data/00_external_macro/IHME_GBD_2021_DISABILITY_WEIGHTS_Y2024M05D13.csv")
sev <- gbd[grepl("Musculoskeletal problems, lower limbs, severe", `Health State Name`, fixed=TRUE)]
dw_sev_mean <- sev$Mean[1]; dw_sev_lo <- sev$Lower[1]; dw_sev_hi <- sev$Upper[1]
# Use same local verified severe mobility weight for both non-fracture and hip-fracture proxy; flag in audit.
A2rows <- A1[metric %in% c("excess_Q1_vs_Q4","excess_Female_vs_Male","excess_FemaleQ1_vs_MaleQ4",
                           "averted_M1_stoch","averted_M2_stoch","averted_M2_universal",
                           "residual_M2_stoch","residual_M2_universal")]
# First-year incident YLD: non-fracture severe limitation 1 year; hip 1 year; conservative proxy weight for both.
A2a <- copy(A2rows)
A2a[, `:=`(dw_mean=dw_sev_mean, dw_lo=dw_sev_lo, dw_hi=dw_sev_hi,
           duration_years=1.0, dw_source="GBD 2021 local CSV Musculoskeletal problems, lower limbs, severe; conservative lower-bound first-year YLD hip proxy because fracture health state absent")]
A2a[, `:=`(yld_estimate=estimate*dw_mean, yld_ui_low=ui_low*dw_lo, yld_ui_high=ui_high*dw_hi)]
# Joint uncertainty: draw DW from uniform-ish triangular? Use triangular quantile draws from lo/mean/hi (approx); combine with case CI conservatively via Monte Carlo
set.seed(20261218); nd <- 20000
dw_draw <- ifelse(runif(nd) < (dw_sev_mean-dw_sev_lo)/(dw_sev_hi-dw_sev_lo),
  dw_sev_lo + sqrt(runif(nd)*(dw_sev_hi-dw_sev_lo)*(dw_sev_mean-dw_sev_lo)),
  dw_sev_hi - sqrt((1-runif(nd))*(dw_sev_hi-dw_sev_lo)*(dw_sev_hi-dw_sev_mean)))
# For each row sample case count uniformly between UI (conservative) and multiply by DW draw; take 2.5/97.5
A2a[, yld_ui_low_joint := {
  case <- runif(nd, min=ui_low, max=ui_high)
  as.numeric(quantile(case*dw_draw, .025, na.rm=TRUE))
}, by=seq_len(nrow(A2a))]
A2a[, yld_ui_high_joint := {
  case <- runif(nd, min=ui_low, max=ui_high)
  as.numeric(quantile(case*dw_draw, .975, na.rm=TRUE))
}, by=seq_len(nrow(A2a))]
setcolorder(A2a, c("cohort","cohort_lab","year","window","outcome","contrast","metric","population_base","estimate","ui_low","ui_high",
                   "dw_mean","dw_lo","dw_hi","duration_years","dw_source","yld_estimate","yld_ui_low","yld_ui_high","yld_ui_low_joint","yld_ui_high_joint"))
fwrite(A2a, "outputs/tables/stage3_8_A2a_YLD_burden.csv")
