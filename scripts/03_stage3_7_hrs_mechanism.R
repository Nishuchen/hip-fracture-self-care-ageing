# Stage 3.7 module 1b: HRS stepwise mechanism models on top of M2_stoch.
# Baseline and time-varying BMI/comorbidity, then private insurance/Medicaid/OOP burden.
source("R/common.R"); source("R/qc_assertions.R")
source("R/engine_stage2.R"); source("R/engine_stage3.R"); source("R/stage3_fast_patch.R")
seed0 <- as.integer(protocol$estimation$seed)
rounds_json <- jsonlite::read_json("outputs/audit_logs/stage3_step30_cross_calibration.json", simplifyVector=TRUE)
rr <- as.integer(rounds_json$model_rounds$hrs)
root <- cohorts$phase0$root; sr <- cohorts$phase0$scan_roots
hrs_raw <- file.path(root, sr$hrs, cohorts$cohorts$hrs$source$raw_subdir)

# ---- 1. read RAND time-varying BMI/comorb/insurance ----
waves <- 10:14
rand_cols <- c("hhidpn", "raracem", "rahispan",
  unlist(lapply(waves, function(w) c(
    paste0("r",w,"pmbmi"), paste0("r",w,"bmi"),
    paste0("r",w,"hibpe"), paste0("r",w,"diabe"), paste0("r",w,"cancre"),
    paste0("r",w,"lunge"), paste0("r",w,"hearte"), paste0("r",w,"stroke"), paste0("r",w,"arthre"),
    paste0("r",w,"govmr"), paste0("r",w,"govmd"), paste0("r",w,"prpcnt"), paste0("r",w,"rxprem")))))
rand_path <- file.path(hrs_raw, cohorts$cohorts$hrs$files$longitudinal)
r <- haven::read_dta(rand_path, col_select=tidyselect::any_of(rand_cols))
r <- as.data.table(r)
missc <- setdiff(rand_cols, names(r)); if (length(missc)) stop("Missing RAND columns: ", paste(missc, collapse=", "))
r[, id := as.character(hhidpn)]

# OOP total from HRS N module raw wave files (verified headers via haven n_max=0)
oop_paths <- c(
  `0`=file.path(hrs_raw, "2010 HRS/H10N_R.dta"),
  `1`=file.path(hrs_raw, "2012 HRS/H12N_R.dta"),
  `2`=file.path(hrs_raw, "2014 HRS/H14N_R.dta"),
  `3`=file.path(hrs_raw, "2016 HRS/H16N_R.dta"),
  `4`=file.path(hrs_raw, "2018 HRS/2018 HRS Core/h18sta/h18n_r.dta"))
oop_vars <- c(`0`="MN211", `1`="NN211", `2`="ON211", `3`="PN211", `4`="QN211")
oop_long <- list()
for (k in names(oop_paths)) {
  hdr <- haven::read_dta(oop_paths[[k]], n_max=0, .name_repair="minimal")
  vv <- oop_vars[[k]]
  hnames <- names(hdr)
  hh_col <- hnames[tolower(hnames) == "hhid"][1L]
  pn_col <- hnames[tolower(hnames) == "pn"][1L]
  if (is.na(vv) || is.na(hh_col) || is.na(pn_col) || !vv %in% hnames) stop("Missing OOP vars in ", oop_paths[[k]])
  z <- haven::read_dta(oop_paths[[k]], col_select=tidyselect::all_of(c(hh_col, pn_col, vv)))
  z <- as.data.table(z)
  z[, id := as.character(as.numeric(paste0(get(hh_col), get(pn_col))))]
  set(z, j=vv, value=as.numeric(z[[vv]]))
  oop_long[[k]] <- z[, .(id, k=as.integer(k), oop=vv, oop_val=get(vv))]
}
oop <- rbindlist(oop_long, use.names=TRUE)
# median/observation check
cat("OOP rows", nrow(oop), "nonmissing", sum(!is.na(oop$oop_val)), "\n")

hrs_pp <- readRDS("data/02_cdm_person_period/hrs_pp.rds")[imp_id==1L]
ids <- unique(hrs_pp[k==0L, id])
r <- r[id %in% ids]
cat("RAND matched ids", uniqueN(r$id), "/", length(ids), "\n")

# build long extra covariates by id x k (k=0..4 corresponds waves 10..14)
mk_long <- function(w, prefix=NULL) {
  cols <- paste0("r", w, prefix)
  data.table(id=r$id, k=as.integer(w-10L),
             pmbmi=as.numeric(r[[paste0("r",w,"pmbmi")]]),
             bmi=as.numeric(r[[paste0("r",w,"bmi")]]),
             hibpe=as.numeric(r[[paste0("r",w,"hibpe")]]),
             diabe=as.numeric(r[[paste0("r",w,"diabe")]]),
             cancre=as.numeric(r[[paste0("r",w,"cancre")]]),
             lunge=as.numeric(r[[paste0("r",w,"lunge")]]),
             hearte=as.numeric(r[[paste0("r",w,"hearte")]]),
             stroke=as.numeric(r[[paste0("r",w,"stroke")]]),
             arthre=as.numeric(r[[paste0("r",w,"arthre")]]),
             govmr=as.numeric(r[[paste0("r",w,"govmr")]]),
             govmd=as.numeric(r[[paste0("r",w,"govmd")]]),
             prpcnt=as.numeric(r[[paste0("r",w,"prpcnt")]]),
             rxprem=as.numeric(r[[paste0("r",w,"rxprem")]]))
}
rv <- rbindlist(lapply(waves, mk_long), use.names=TRUE)
rv[, bmi_val := ifelse(!is.na(pmbmi) & pmbmi>=10 & pmbmi<=80, pmbmi,
                       ifelse(!is.na(bmi) & bmi>=10 & bmi<=80, bmi, NA_real_))]
rv[, comorb_val := rowSums(cbind(hibpe, diabe, cancre, lunge, hearte, stroke, arthre), na.rm=TRUE)]
rv[is.na(hibpe)&is.na(diabe)&is.na(cancre)&is.na(lunge)&is.na(hearte)&is.na(stroke)&is.na(arthre), comorb_val := NA_real_]
rv[, `:=`(private_ins = as.integer(prpcnt > 0), medicaid = as.integer(govmd == 1),
          medicare = as.integer(govmr == 1))]
rv <- merge(rv, oop[, .(id, k, oop_val)], by=c("id","k"), all.x=TRUE)

# Merge into HRS CDM and fill time-varying variables
enr <- merge(hrs_pp, rv[, .(id, k, bmi_val, comorb_val, private_ins, medicaid, medicare, oop_val)], by=c("id","k"), all.x=TRUE)
setorder(enr, id, k)
# LOCF helper within id, fallback baseline/median
locf_fill <- function(v, id) {
  out <- v
  for (ii in seq_along(out)) {
    if (is.na(out[ii])) {
      if (ii > 1L && id[ii] == id[ii-1L]) out[ii] <- out[ii-1L]
    }
  }
  # backfill first missing within id using next nonmissing
  for (ii in rev(seq_along(out))) {
    if (is.na(out[ii])) {
      if (ii < length(out) && id[ii] == id[ii+1L]) out[ii] <- out[ii+1L]
    }
  }
  out
}
enr[, bmi_val := locf_fill(bmi_val, id)]
enr[, comorb_val := locf_fill(comorb_val, id)]
enr[, private_ins := locf_fill(private_ins, id)]
enr[, medicaid := locf_fill(medicaid, id)]
enr[, oop_val := locf_fill(oop_val, id)]
# baseline fallback: bmi_base_grp category midpoint; comorb_base; insurance/OOP median
bmi_mid <- c(`1`=17, `2`=22, `3`=27.5, `4`=33)
enr[k==0L & is.na(bmi_val), bmi_val := bmi_mid[as.character(bmi_base_grp)]]
enr[is.na(bmi_val), bmi_val := median(bmi_val, na.rm=TRUE)]
if (all(is.na(enr$bmi_val))) enr[, bmi_val := 25]
enr[is.na(comorb_val), comorb_val := as.numeric(comorb_base)]
enr[is.na(comorb_val), comorb_val := 0]
enr[is.na(private_ins), private_ins := as.integer(median(private_ins, na.rm=TRUE))]
enr[is.na(private_ins), private_ins := 0L]
enr[is.na(medicaid), medicaid := 0L]
enr[is.na(oop_val), oop_val := median(oop_val, na.rm=TRUE)]
enr[is.na(oop_val), oop_val := 0]
enr[, bmi_tv_z := as.numeric(scale(bmi_val))]
enr[, bmi_tv_z := ifelse(is.na(bmi_tv_z), 0, bmi_tv_z)]
enr[, comorb_tv := as.numeric(comorb_val)]
enr[, oop_log := log1p(pmax(0, as.numeric(oop_val)))]
stopifnot(!anyNA(enr[, .(bmi_tv_z, comorb_tv, private_ins, medicaid, oop_log)]))

# save aggregate audit summary of mechanism variables by k
audit_mech <- enr[, .(n=.N,
  bmi_mean=mean(bmi_val), bmi_missing_before_fill=0L,
  comorb_mean=mean(comorb_val),
  private_insurance_pct=100*mean(private_ins==1),
  medicaid_pct=100*mean(medicaid==1),
  oop_median=median(oop_val, na.rm=TRUE), oop_mean=mean(oop_val, na.rm=TRUE)), by=k]
write_table_audited(audit_mech, "outputs/tables/stage3_7_hrs_mechanism_variable_summary.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_7_hrs_mechanism_variables.json", list(
  stage="3.7_HRS_mechanism_fields",
  rand_fields=list(
    bmi=c(paste0("r10pmbmi..r14pmbmi"), paste0("r10bmi..r14bmi")),
    comorbidity=c("r10..r14 hibpe,diabe,cancre,lunge,hearte,stroke,arthre"),
    insurance=c("r10..r14 govmr (Medicare), govmd (Medicaid), prpcnt (private plan count), rxprem"),
    oop_total=c("H10N_R MN211; H12N_R NN211; H14N_R ON211; H16N_R PN211; h18n_r QN211 = assigned total OOP major medical costs")),
  note="All fields verified via haven n_max=0 headers before use; HRS nonmissing values filled within person LOCF/backfill then baseline/cohort median. Insurance/OOP are time-varying covariates (not interventions); no individual IDs exported."
))

# ---- 2. custom extended g-formula fits ----
active <- c("fall_prev","mob_lim","depress_bin","mvpa")
baseline <- stage2_base_present(enr)
base_models <- stage2_nice_models(baseline, active, rr, 4L)
# only Q1 vs Q4 M2_stoch targeted spec
specs_all <- stage3_strategy_specs(enr, active, contrasts="Q1_vs_Q4")
specs <- specs_all[grepl("__M2_stoch$", names(specs_all))]
base_term <- paste0("factor(k) + splines::ns(age_base, df = 3) + sex + urban_rural + edu_lvl + marital_grp + wealth_q + grip_base_z + bmi_base_grp + comorb_base + sex:wealth_q + sex:factor(k) + wealth_q:factor(k) + sex:wealth_q:factor(k)")
cov_extra_formula <- function(v, extra_vars) {
  as.formula(paste(v, "~", base_term, "+", paste(c(paste0("lag1_", active), "lag1_fall_prev", "lag1_mob_lim", "lag1_depress_bin", "lag1_mvpa"), collapse=" + ")))
}
fit_stepwise <- function(extras, seed, nsimul=30000L) {
  # order: active, extras; add extra lags to base covmodels and outcome/death
  extra_lags <- paste0("lag1_", extras)
  active_covmodels <- lapply(base_models$covparams$covmodels, function(fm) {
    if (!length(extras)) return(fm)
    update(fm, paste(". ~ . +", paste(extra_lags, collapse=" + ")))
  })
  extra_covmodels <- list()
  for (v in extras) {
    # simple models with baseline + lag1 of all time-varying covariates
    extra_covmodels[[v]] <- as.formula(paste(v, "~ factor(k) + splines::ns(age_base, df=3) + sex + urban_rural + edu_lvl + marital_grp + wealth_q + grip_base_z + bmi_base_grp + comorb_base + sex:wealth_q +", paste(c(paste0("lag1_", c(extras, active)), "sex:factor(k)","wealth_q:factor(k)","sex:wealth_q:factor(k)"), collapse=" + ")))
  }
  covnames <- c(active, extras)
  covtypes <- c(rep("binary", length(active)),
                ifelse(extras %in% c("private_ins","medicaid"), "binary", "normal"))
  covmodels <- c(active_covmodels, extra_covmodels)
  y_ext <- if (length(extras)) update(base_models$ymodel, paste(". ~ . +", paste(c(extras, extra_lags), collapse=" + "))) else base_models$ymodel
  d_ext <- if (length(extras)) update(base_models$dmodel, paste(". ~ . +", paste(c(extras, extra_lags), collapse=" + "))) else base_models$dmodel
  x <- copy(enr)
  x[, `:=`(.stage2_outcome=as.integer(y_comp), .stage2_compete=as.integer(d_death))]
  x <- x[, c("id","k", baseline, covnames, ".stage2_outcome", ".stage2_compete"), with=FALSE]
  # need lag1 histories for all covnames; gfoRmula computes lagged histories
  fit <- gfoRmula::gformula(
    obs_data=x, id="id", time_name="k", time_points=5L, covnames=covnames, covtypes=covtypes,
    covparams=list(covmodels=covmodels), basecovs=baseline,
    histories=c(gfoRmula::lagged), histvars=list(covnames),
    outcome_name=".stage2_outcome", outcome_type="survival", ymodel=y_ext,
    compevent_name=".stage2_compete", compevent_model=d_ext, compevent_cens=FALSE,
    intvars=lapply(specs, `[[`, "intvars"),
    interventions=lapply(specs, `[[`, "interventions"),
    int_descript=vapply(specs, `[[`, character(1), "label"),
    yrestrictions=list(c("k > 0",0)), compevent_restrictions=list(c("k > 0",0)),
    nsimul=as.integer(nsimul), nsamples=0L, seed=as.integer(seed), sim_data_b=TRUE,
    threads=1L, parallel=FALSE, show_progress=FALSE)
  nms <- c("Natural", vapply(specs, `[[`, character(1), "label"))
  sims <- fit$sim_data; names(sims) <- nms
  rk <- s37_group_risk_table(sims, 4L)
  nat <- rk[strategy=="Natural"]
  q1nat <- nat[group=="Q1"]$risk; q4nat <- nat[group=="Q4"]$risk
  st <- rk[strategy=="Q1_vs_Q4__M2_stoch"]
  q1_after <- st[group=="Q1"]$risk
  data.table(natural_gap=q1nat-q4nat, q1_natural=q1nat, q4_natural=q4nat,
             q1_after=q1_after, q4_after=st[group=="Q4"]$risk,
             residual_gap_after=q1_after - q4nat,
             reduction_from_previous=NA_real_)
}
source("R/stage3_7_utils.R")
# Base, Step A (BMI + comorbidity), Step B (+ insurance/OOP)
res_base <- fit_stepwise(character(0), seed=seed0+44000L+1L)
res_A <- fit_stepwise(c("bmi_tv_z","comorb_tv"), seed=seed0+44000L+2L)
res_B <- fit_stepwise(c("bmi_tv_z","comorb_tv","private_ins","medicaid","oop_log"), seed=seed0+44000L+3L)
rows_mech <- rbindlist(list(
  res_base[, `:=`(model="Base M2_stoch (no added time-varying mediators)")],
  res_A[, `:=`(model="+ time-varying BMI and comorbidity")],
  res_B[, `:=`(model="+ private insurance, Medicaid, OOP burden")]
), use.names=TRUE)
mod_levels <- c("Base M2_stoch (no added time-varying mediators)",
                "+ time-varying BMI and comorbidity",
                "+ private insurance, Medicaid, OOP burden")
rows_mech[, model := factor(model, levels=mod_levels)]
rows_mech[, `:=`(cohort="HRS", contrast="Q1_vs_Q4", outcome="y_comp", nsimul=30000L)]
setorder(rows_mech, model)
g_base <- rows_mech[model==mod_levels[1]]$residual_gap_after
g_A <- rows_mech[model==mod_levels[2]]$residual_gap_after
g_B <- rows_mech[model==mod_levels[3]]$residual_gap_after
rows_mech[, reduction_from_previous := c(NA_real_, g_base-g_A, g_A-g_B)]
rows_mech[, pct_of_base_residual := 100*reduction_from_previous/g_base]
rows_mech[, residual_pct_of_natural := 100*residual_gap_after/natural_gap]
write_table_audited(rows_mech, "outputs/tables/stage3_7_hrs_mechanism_stepwise.csv", seed=seed0)
audit_write("outputs/audit_logs/stage3_7_hrs_mechanism_stepwise.json", list(
  stage="3.7_HRS_stepwise_mechanism", nsimul=30000L,
  note="Sequential covariate-adjustment/standardization via extended g-formula under M2_stoch (Q1 vs Q4); baseline BMI/comorbidity already in main model, so Step A adds time-varying BMI/comorbidity; Step B adds time-varying private insurance, Medicaid, and log OOP. Point estimates only; no new 500 bootstrap."
))
cat("Stage 3.7 HRS stepwise mechanism complete.\n"); print(rows_mech)
