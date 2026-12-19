# Stage 5 population translation. Run from project root. No fitting or resampling.
# Supersedes the A1 and A2a uncertainty columns only for the listed estimands.
suppressPackageStartupMessages({library(data.table); library(jsonlite); library(digest)})
setDTthreads(1L)
source_paths <- c(
  pop="outputs/tables/stage3_8_A1_population_inputs.csv",
  gbd="data/00_external_macro/IHME_GBD_2021_DISABILITY_WEIGHTS_Y2024M05D13.csv",
  a="outputs/tables/stage3_layerA_ci.csv",
  b="outputs/tables/stage3_5_layerB_all_ci_long.csv",
  u="outputs/tables/stage3_5_layerB_universal_ci_long.csv",
  prior="outputs/tables/stage3_8_A1_population_burden.csv"
)
inputs <- lapply(source_paths, fread)
dw <- unique(inputs$gbd[get("Health State Name")=="Musculoskeletal problems, lower limbs, severe",.(Mean,Lower,Upper)])
stopifnot(nrow(dw)==1L, dw$Lower>0, dw$Upper<1, dw$Mean>dw$Lower, dw$Mean<dw$Upper)
w <- dw$Mean
probs <- c(0.025,0.975)
# Only three public summary values for this disability weight are available.
# Fit the beta precision to the two limits with the mean exactly constrained.
bounds <- function(k) qbeta(probs, w*k, (1-w)*k)
k <- optimize(function(z) sum((bounds(z)-c(dw$Lower,dw$Upper))^2), c(1,1e4))$minimum
dw_quantiles <- qbeta((seq_len(1000)-0.5)/1000, w*k, (1-w)*k)
stopifnot(max(abs(bounds(k)-c(dw$Lower,dw$Upper))) < 0.005)
paths <- unname(source_paths)
results <- list()
check_draws <- function(x) {
  stopifnot(nrow(x)==500L, uniqueN(x, by=c("imp_id","replicate_id"))==500L)
}
pick <- function(z, key) {
  zz <- z[metric==key]
  stopifnot(nrow(zz)==1L, zz$n_boot==500L, is.finite(zz$point))
  zz$point
}
# Project each complete empirical distribution, conditioned on each population.
# Keep negative differences. Percentile limits for risk differences are also
# checked against the independently released Stage 3/3.5 summary CSVs.
project <- function(p, ct, oc, st, what, point, draws, ref=NULL) {
  stopifnot(length(draws)==500L, all(is.finite(draws)))
  limits <- unname(quantile(draws, probs))
  if (!is.null(ref)) {
    stopifnot(nrow(ref)==1L, abs(point-ref$point)<1e-10,
              max(abs(limits-c(ref$lo_percentile,ref$hi_percentile)))<1e-9)
  }
  ylimits <- unname(quantile(outer(draws,dw_quantiles), probs))
  tgt <- p[[switch(ct, Q1_vs_Q4="Q1", Female_vs_Male="female", FemaleQ1_vs_MaleQ4="FQ1")]]
  data.table(cohort=p$cohort, year=p$year, window=paste0(p$year,"-",p$year+ifelse(p$cohort=="elsa",4L,8L)),
    outcome=oc,contrast=ct,strategy=st,quantity=what,population_base=tgt,
    risk_difference=point,estimate=tgt*point,ui_low=tgt*limits[1],ui_high=tgt*limits[2],
    dw_mean=w,dw_lo=dw$Lower,dw_hi=dw$Upper,duration_years=1,
    dw_source="GBD 2021 documented severe lower-limb musculoskeletal proxy",
    yld_estimate=tgt*point*w,yld_ui_low_joint=tgt*ylimits[1],yld_ui_high_joint=tgt*ylimits[2],
    n_boot=length(draws))
}
for (co in c("charls","elsa","share","hrs")) {
  files <- list.files("outputs/tables", paste0("^stage3_bootstrap_",co,"_imp[0-9]+\\.rds$"), full.names=TRUE)
  ufiles <- list.files("outputs/tables", paste0("^stage3_5_universal_bootstrap_",co,"_imp[0-9]+\\.rds$"), full.names=TRUE)
  paths <- c(paths,files,ufiles)
  raw <- lapply(files,readRDS)
  A <- rbindlist(lapply(raw, "[[", "layerA"))
  B <- rbindlist(lapply(raw, "[[", "layerB"))
  U <- rbindlist(lapply(ufiles,function(f) readRDS(f)$result))
  pop <- inputs$pop[cohort==co]
  stopifnot(nrow(pop)==2L,setequal(pop$year,c(2026,2040)))
  for (ct in c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")) {
    for (oc in c("y_comp","y_hipfx")) {
      a <- A[cohort==co & contrast==ct & outcome==oc]
      check_draws(a)
      ref <- inputs$a[cohort==co & contrast==ct & outcome==oc & metric=="rd_total"]
      results[[length(results)+1L]] <- project(pop,ct,oc,"natural","excess",ref$point,a$rd_total,ref)
    }
    # Distinct variable names avoid data.table column shadowing in the previous
    # get_strat and get_univ. No copied CHARLS M2 rows are carried forward.
    for (st in if (co=="charls") "M1_stoch" else c("M1_stoch","M2_stoch")) {
      b <- B[cohort==co & outcome=="y_comp" & contrast==ct & strategy==st]
      check_draws(b)
      ref <- inputs$b[cohort==co & contrast==ct & strategy==st]
      delta <- b$risk_disadvantaged_natural-b$risk_disadvantaged_after
      stopifnot(max(abs(delta-(b$gap_natural-b$gap_after)))<1e-10)
      results[[length(results)+1L]] <- project(pop,ct,"y_comp",st,"averted",
          pick(ref,"delta_rd"),delta,ref[metric=="delta_rd"])
      results[[length(results)+1L]] <- project(pop,ct,"y_comp",st,"residual",
          pick(ref,"gap_after"),b$gap_after,ref[metric=="gap_after"])
    }
    st <- if (co=="charls") "M1_clin_universal" else "M2_clin_universal"
    u <- U[cohort==co & outcome=="y_comp" & contrast==ct & strategy==st]
    check_draws(u)
    ref <- inputs$u[cohort==co & contrast==ct & strategy==st]
    # Averted cases concern the target population only; residual disparity
    # compares the two groups under the universal strategy.
    results[[length(results)+1L]] <- project(pop,ct,"y_comp",st,"averted",
        pick(ref,"risk_disadvantaged_natural")-pick(ref,"risk_disadvantaged_universal"),
        u$risk_disadvantaged_natural-u$risk_disadvantaged_universal)
    results[[length(results)+1L]] <- project(pop,ct,"y_comp",st,"residual",
        pick(ref,"gap_universal"),u$gap_universal,ref[metric=="gap_universal"])
  }
}
all_pop <- rbindlist(results)
stopifnot(!anyDuplicated(all_pop,by=c("cohort","year","contrast","outcome","strategy","quantity")),
          !any(all_pop$cohort=="charls" & grepl("M2",all_pop$strategy)))
q1 <- all_pop[contrast=="Q1_vs_Q4" & outcome=="y_comp"]
main <- merge(
  q1[quantity=="excess",.(cohort,year,window,population_base,excess=estimate,excess_lo=ui_low,excess_hi=ui_high)],
  q1[quantity=="averted" & strategy==ifelse(cohort=="charls","M1_stoch","M2_stoch"),
    .(cohort,year,strategy,averted=estimate,averted_lo=ui_low,averted_hi=ui_high,
      yld=yld_estimate,yld_lo=yld_ui_low_joint,yld_hi=yld_ui_high_joint)],
  by=c("cohort","year"),sort=FALSE)
old <- inputs$prior[contrast=="Q1_vs_Q4" & outcome=="y_comp" &
  metric==ifelse(cohort=="charls","averted_M1_stoch","averted_M2_stoch")]
check <- merge(main,old,by=c("cohort","year"))
stopifnot(nrow(main)==8L, nrow(check)==8L, max(abs(check$estimate-check$averted))<1e-5)
out <- c("outputs/tables/stage5_population_all.csv","outputs/tables/stage5_population_q1.csv")
fwrite(all_pop,out[1]); fwrite(main,out[2])
hash <- function(f) data.frame(path=f,sha256=vapply(f,function(path) digest(readBin(path,"raw",n=file.size(path)),serialize=FALSE,algo="sha256"),""))
write_json(list(timestamp=format(Sys.time(),tz="UTC",usetz=TRUE),sessionInfo=capture.output(sessionInfo()),
  inputs=hash(paths),outputs=hash(out),script=hash("scripts/05_stage5_population.R"),
  correction="Stage 3.8 get_strat/get_univ compared column names to themselves. Stage 5 uses exact cohort, endpoint, contrast and strategy with 500 unique imputation-replicate pairs per estimand. CHARLS uses M1 only.",
  population="Fixed 2026 and 2040 inputs from Stage 3.8 (WPP 2024 medium, ONS England principal, baseline sex x wealth composition).",
  estimands="Excess or residual = target population times gap. Averted = target population times target risk reduction. Universal residual uses both intervention risks. Windows 4 years in ELSA and 8 elsewhere.",
  method="Case UI = empirical 2.5th and 97.5th percentiles. Approximate one-year proxy YLD UI = quantiles of all products of the 500 original risk differences and 1000 independent equal-probability beta mid-quantiles. No new bootstrap, no population uncertainty. Beta precision by least squares to published limits, fixed mean.",
  beta=list(mean=w,precision=k,source_limits=c(dw$Lower,dw$Upper),fitted_limits=bounds(k)),
  old_averted_ui_change=check[,.(cohort,year,old_lo=ui_low,old_hi=ui_high,new_lo=averted_lo,new_hi=averted_hi)]),
  "outputs/audit_logs/stage5_population.json",pretty=TRUE,auto_unbox=TRUE,digits=12)
print(main[, c(list(cohort=cohort, year=year, strategy=strategy), lapply(.SD,function(x)round(x/1000,1))),
    .SDcols=patterns("^(excess|averted|yld)")])
print(bounds(k))


