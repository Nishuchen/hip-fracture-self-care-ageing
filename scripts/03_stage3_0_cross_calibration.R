# Stage 3 Step 3.0: cross-subgroup natural-course calibration check.
source("R/common.R")
source("R/qc_assertions.R")
source("R/engine_stage2.R")
source("R/stage3_calibration.R")

threshold <- as.numeric(cohorts$stage2$calibration_threshold_pp)
nsim <- as.integer(cohorts$stage2$calibration_nsimul)
seed <- as.integer(protocol$estimation$seed)
figdir <- file.path("outputs", "figures"); dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

defs <- list(
  charls = list(file="charls_pp.rds", active=c("fall_prev","mob_lim","depress_bin"), max_k=4L, gate="charls_cal_gate.json"),
  elsa = list(file="elsa_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, gate="elsa_cal_gate.json"),
  share = list(file="share_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, gate="share_cal_gate.json"),
  hrs = list(file="hrs_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=4L, gate="hrs_cal_gate.json"),
  share_4y = list(file="share_4y_pp.rds", active=c("fall_prev","mob_lim","depress_bin","mvpa"), max_k=2L, gate="share_4y_cal_gate.json")
)
only <- Sys.getenv("STAGE3_ONLY", unset="")
if (nzchar(only)) defs <- defs[intersect(names(defs), strsplit(only, ",", fixed=TRUE)[[1]])]

all_grids <- list(); summaries <- list(); final_rounds <- list()
for (tag in names(defs)) {
  d <- defs[[tag]]
  dt <- readRDS(file.path("data/02_cdm_person_period", d$file))
  gate <- jsonlite::read_json(file.path("outputs/audit_logs", d$gate), simplifyVector=TRUE)
  round0 <- as.integer(gate$round)
  imps <- sort(unique(dt$imp_id))
  cat("\n=== Step 3.0 cross calibration:", tag, "initial round", round0,
      "imps", paste(imps, collapse=","), "===\n")
  run_cross <- function(rr) {
    grids <- list()
    for (imp in imps) {
      t0 <- proc.time()[3]
      g <- stage3_cross_calibration(dt[imp_id == imp], d$active, d$max_k, rr,
                                    nsimul=nsim, seed=seed + 37L*as.integer(imp) + 17L*rr + 11L*match(tag, names(defs)))
      g[, cohort := tag]
      grids[[as.character(imp)]] <- g
      sm <- stage3_cross_summary(g, threshold)
      cat(sprintf("  round %s imp %s max_hard=%.3f pp viol=%d elapsed=%.1fs\n",
                  rr, imp, sm$max_hard, sm$n_hard_violations, proc.time()[3]-t0))
      flush.console()
      invisible(gc())
    }
    rbindlist(grids, use.names=TRUE)
  }
  grid <- run_cross(round0)
  prev <- stage3_cross_summary(grid, threshold)
  final_round <- round0
  overridden <- FALSE
  # Step 3.0 automatic check for ELSA/SHARE lacking sex x wealth interaction.
  if (tag %in% c("elsa","share") && prev$n_hard_violations > 0L) {
    cat("  Cross-subgroup hard-outcome violation detected for", tag, "; searching sex x wealth interaction rounds 1..3\n")
    for (rr in 1:3) {
      g2 <- run_cross(rr)
      # Full Stage 2 calibration grid at same round to ensure marginal/overall still passes.
      fgrids <- list()
      for (imp in imps) {
        fg <- stage2_calibration_grid(dt[imp_id==imp], d$active, d$max_k,
                                      nsimul=nsim, seed=seed + 41L*as.integer(imp) + 19L*rr + 5L*match(tag, names(defs)),
                                      round=rr, include_strata=TRUE)$grid
        fg[, `:=`(cohort=tag, imp_id=as.integer(imp), round=as.integer(rr))]
        fgrids[[as.character(imp)]] <- fg
      }
      full_grid <- rbindlist(fgrids, use.names=TRUE)
      full_max <- max(full_grid$abs_diff_pp)
      cs <- stage3_cross_summary(g2, threshold)
      cat(sprintf("  tried round %d: full_max=%.3f cross_hard_max=%.3f\n", rr, full_max, cs$max_hard))
      write_table_audited(full_grid, file.path("outputs/audit_logs", sprintf("stage3_step30_%s_fullcal_round%d.csv", tag, rr)))
      write_table_audited(g2, file.path("outputs/audit_logs", sprintf("stage3_step30_%s_cross_round%d.csv", tag, rr)))
      if (full_max < threshold && cs$n_hard_violations == 0L) {
        grid <- g2; prev <- cs; final_round <- rr; overridden <- TRUE
        # Record recalibration evidence and update model round pointer used by Stage 3.
        audit_write(file.path("outputs/audit_logs", sprintf("stage3_step30_%s_recalibration.json", tag)), list(
          cohort=tag, step="3.0", reason="cross_subgroup_hard_outcome_violation",
          initial_round=round0, final_round=rr, full_calibration_max_abs_diff_pp=full_max,
          cross_hard_max_abs_diff_pp=cs$max_hard, n_hard_violations=cs$n_hard_violations,
          gate_fingerprint=gate$fingerprint, rule="added sex:wealth_q interaction (round 1 design)"
        ))
        break
      }
    }
  }
  final_rounds[[tag]] <- final_round
  all_grids[[tag]] <- grid
  sm <- stage3_cross_summary(grid, threshold)
  summaries[[tag]] <- data.table(
    cohort=tag, model_round_initial=round0, model_round_final=final_round,
    overridden=overridden, n_imp=length(imps), nsimul=nsim,
    max_hard_abs_diff_pp=sm$max_hard, max_all_abs_diff_pp=sm$max_all,
    n_hard_violations=sm$n_hard_violations, passed=sm$n_hard_violations==0L,
    threshold_pp=threshold
  )
  write_table_audited(grid, file.path("outputs/audit_logs", sprintf("stage3_step30_%s_cross_calibration.csv", tag)))
  rm(dt); invisible(gc())
}
summary_tab <- rbindlist(summaries, use.names=TRUE)
grid_tab <- rbindlist(all_grids, use.names=TRUE)
write_table_audited(summary_tab, file.path("outputs/audit_logs", "stage3_step30_cross_summary.csv"))
write_table_audited(grid_tab, file.path("outputs/audit_logs", "stage3_step30_cross_calibration.csv"))
audit_write(file.path("outputs/audit_logs", "stage3_step30_cross_calibration.json"), list(
  step="3.0", threshold_pp=threshold, nsimul=nsim,
  model_rounds=final_rounds, summary=summary_tab,
  rule="hard outcomes y_comp/y_hipfx/d_death/death_cif; four cross strata Male_Q1/Male_Q4/Female_Q1/Female_Q4; ELSA/SHARE auto-refit with sex x wealth interaction if >=2pp"
))
cat("\nStep 3.0 complete. Model rounds:\n"); print(final_rounds)

# The joint-analysis readers use the tables directory.
stopifnot(file.copy("outputs/audit_logs/stage3_step30_cross_summary.csv",
                    "outputs/tables/stage3_step30_cross_summary.csv", overwrite=TRUE))
