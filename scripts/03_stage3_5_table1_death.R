# Stage 3.5: publication Table 1 baseline characteristics and Layer A death_cif table.
source("R/common.R"); source("R/qc_assertions.R")
seed0 <- as.integer(protocol$estimation$seed)
defs <- list(
  charls = list(file="charls_pp.rds", label="CHARLS"),
  elsa = list(file="elsa_pp.rds", label="ELSA"),
  share = list(file="share_pp.rds", label="SHARE W4-W8"),
  hrs = list(file="hrs_pp.rds", label="HRS")
)
# long summary data.table per cohort/group/imp
long_rows <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))
  imps <- sort(unique(dt$imp_id))
  for (imp in imps) {
    b <- dt[imp_id == imp & k == 0L]
    groups <- list(
      Overall = rep(TRUE, nrow(b)),
      Q1 = as.character(b$wealth_q) == "1",
      Q4 = as.character(b$wealth_q) == "4",
      Male = as.character(b$sex) == "1",
      Female = as.character(b$sex) == "2"
    )
    for (gn in names(groups)) {
      g <- b[groups[[gn]]]
      n <- nrow(g)
      ms <- function(x) { x <- suppressWarnings(as.numeric(x)); c(mean=mean(x,na.rm=TRUE), sd=sd(x,na.rm=TRUE), n=sum(!is.na(x))) }
      pct <- function(x, val) { x <- as.character(x); ok <- !is.na(x) & x != "Unknown" & x != "95" & x != "97"; c(p=100*mean(x[ok]==val), n=sum(ok)) }
      mk <- function(v=NA_real_, s=NA_real_, nn=0L) c(value=unname(v), sd=unname(s), n=unname(nn))
      vals <- list(
        N = mk(n, NA_real_, n),
        `Age, years, mean (SD)` = { z <- ms(g$age_base); mk(z["mean"], z["sd"], z["n"]) },
        `Female, %` = { z <- pct(g$sex, "2"); mk(z["p"], NA_real_, z["n"]) },
        `Rural residence, %` = {
          if (tag == "elsa") mk(NA_real_, NA_real_, 0L)
          else if (tag == "share") { z <- pct(g$urban_rural, "5"); mk(z["p"], NA_real_, z["n"]) }
          else { z <- pct(g$urban_rural, "1"); mk(z["p"], NA_real_, z["n"]) }
        },
        `Low education, %` = {
          if (tag == "share") { ok <- as.character(g$edu_lvl) %in% c("0","1","2","3","4","5","6"); p <- 100*mean(as.character(g$edu_lvl)[ok] %in% c("0","1","2")); mk(p, NA_real_, sum(ok)) }
          else { z <- pct(g$edu_lvl, "1"); mk(z["p"], NA_real_, z["n"]) }
        },
        `BMI >=30 kg/m2, %` = { z <- pct(g$bmi_base_grp, "4"); mk(z["p"], NA_real_, z["n"]) },
        `Grip strength, z-score, mean (SD)` = { z <- ms(g$grip_base_z); mk(z["mean"], z["sd"], z["n"]) },
        `Comorbidity count, mean (SD)` = { z <- ms(g$comorb_base); mk(z["mean"], z["sd"], z["n"]) },
        `Prior fall, %` = { z <- pct(g$fall_prev, "1"); mk(z["p"], NA_real_, z["n"]) },
        `Mobility limitation, %` = { z <- pct(g$mob_lim, "1"); mk(z["p"], NA_real_, z["n"]) },
        `Depressive symptoms, %` = { z <- pct(g$depress_bin, "1"); mk(z["p"], NA_real_, z["n"]) },
        `MVPA, %` = { z <- pct(g$mvpa, "1"); if (z["n"] == 0) mk(NA_real_, NA_real_, 0L) else mk(z["p"], NA_real_, z["n"]) },
        `Joint pain, %` = { z <- pct(g$joint_pain, "1"); mk(z["p"], NA_real_, z["n"]) }
      )
      for (nm in names(vals)) long_rows[[paste(tag,imp,gn,nm)]] <- data.table(
        cohort=tag, cohort_label=d$label, group=gn, imp_id=imp, characteristic=nm,
        value=unname(vals[[nm]]["value"]), sd=unname(vals[[nm]]["sd"]), n_nonmissing=unname(vals[[nm]]["n"]))
    }
  }
  rm(dt); invisible(gc())
}
L <- rbindlist(long_rows, use.names=TRUE)
# average across imputations within cohort/group/characteristic
S <- L[, .(value=if (all(is.na(value))) NA_real_ else mean(value, na.rm=TRUE),
           sd=if (all(is.na(sd))) NA_real_ else mean(sd, na.rm=TRUE),
           n_nonmissing=round(mean(n_nonmissing, na.rm=TRUE)), n_imp=.N),
       by=.(cohort, cohort_label, group, characteristic)]
# order characteristics
chars <- c("N","Age, years, mean (SD)","Female, %","Rural residence, %","Low education, %",
           "BMI >=30 kg/m2, %","Grip strength, z-score, mean (SD)","Comorbidity count, mean (SD)",
           "Prior fall, %","Mobility limitation, %","Depressive symptoms, %","MVPA, %","Joint pain, %")
S[, characteristic := factor(characteristic, levels=chars)]
setorder(S, characteristic, cohort, group)
# formatted wide table
fmt_val <- function(ch, val, sd, n) {
  if (is.na(val)) return("NA")
  if (ch == "N") return(format(round(val), big.mark=","))
  if (grepl("mean \\(SD\\)", ch)) return(sprintf("%.2f (%.2f)", val, sd))
  if (grepl("%", ch)) return(sprintf("%.1f", val))
  sprintf("%.1f", val)
}
S[, formatted := mapply(fmt_val, as.character(characteristic), value, sd, n_nonmissing)]
S[, col := paste(cohort_label, group, sep=" | ")]
wide <- dcast(S, characteristic ~ col, value.var="formatted", fun.aggregate=function(x) x[1])
# order columns
cols <- c("CHARLS | Overall","CHARLS | Q1","CHARLS | Q4","CHARLS | Male","CHARLS | Female",
          "ELSA | Overall","ELSA | Q1","ELSA | Q4","ELSA | Male","ELSA | Female",
          "SHARE W4-W8 | Overall","SHARE W4-W8 | Q1","SHARE W4-W8 | Q4","SHARE W4-W8 | Male","SHARE W4-W8 | Female",
          "HRS | Overall","HRS | Q1","HRS | Q4","HRS | Male","HRS | Female")
wide <- wide[, c("characteristic", intersect(cols, names(wide))), with=FALSE]
write_table_audited(S[, .(cohort, cohort_label, group, characteristic, value, sd, n_nonmissing, n_imp, formatted)],
                    "outputs/tables/stage3_5_table1_baseline_long.csv", seed=seed0)
write_table_audited(wide, "outputs/tables/stage3_5_table1_baseline.csv", seed=seed0)
cat("Table 1 written rows", nrow(wide), "\n")

# Stop here when only the inputs for the joint analysis are requested.
if ("--inputs-only" %in% commandArgs(trailingOnly=TRUE)) quit(save="no")

# Layer A death_cif table from existing CI table
ciA <- fread("outputs/tables/stage3_layerA_ci.csv")
dc <- ciA[outcome == "y_comp" & metric %in% c("death_cif_disadvantaged","death_cif_advantaged","death_cif_rd","death_cif_rr") &
          contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4","MaleQ1_vs_MaleQ4")]
# pivot each metric
make_cols <- function(d, metric, prefix) {
  z <- d[metric == ..metric]
  z[, .(cohort, contrast,
    c1 = point, c1_lo_pct = lo_percentile, c1_hi_pct = hi_percentile, c1_lo_rubin = lo_rubin, c1_hi_rubin = hi_rubin)]
}
for (m in unique(dc$metric)) {
  nm <- switch(m, death_cif_disadvantaged="death_cif_disadvantaged", death_cif_advantaged="death_cif_advantaged",
               death_cif_rd="death_cif_rd", death_cif_rr="death_cif_rr")
  z <- dc[metric == m]
  # rename dynamically
  setnames(z, c("point","lo_percentile","hi_percentile","lo_rubin","hi_rubin"),
           paste0(nm, c("_point","_lo_pct","_hi_pct","_lo_rubin","_hi_rubin")))
  if (!exists("death_out")) death_out <- z[, c("cohort","contrast", grep(paste0("^",nm,"_"), names(z), value=TRUE)), with=FALSE]
  else death_out <- merge(death_out, z[, c("cohort","contrast", grep(paste0("^",nm,"_"), names(z), value=TRUE)), with=FALSE], by=c("cohort","contrast"), all=TRUE)
}
write_table_audited(death_out, "outputs/tables/stage3_5_layerA_death_cif.csv", seed=seed0)
cat("Death CIF table written rows", nrow(death_out), "\n")
