# Stage 2 natural-course full-variable / full-wave calibration gate (route 2).
source("R/common.R")
source("R/qc_assertions.R")
source("R/engine_stage2.R")

route2 <- yaml::read_yaml("config/protocol_route2.yaml")
stopifnot(identical(cohorts$stage1$status, "COMPLETED"),
          isTRUE(cohorts$stage1$allow_real_calibration),
          !isTRUE(cohorts$stage1$allow_real_bootstrap),
          !isTRUE(cohorts$stage2$allow_real_bootstrap))
nsim_config <- as.integer(cohorts$stage2$calibration_nsimul)
nsim <- as.integer(Sys.getenv("STAGE2_NSIMUL", unset = as.character(nsim_config)))
if (is.na(nsim)) nsim <- nsim_config
max_rounds <- as.integer(Sys.getenv("STAGE2_MAX_ROUNDS", unset = as.character(cohorts$stage2$calibration_max_rounds)))
threshold <- as.numeric(cohorts$stage2$calibration_threshold_pp)
if (!is.finite(threshold)) threshold <- as.numeric(route2$stage2_calibration_gate$threshold_pp)
seed <- as.integer(protocol$estimation$seed)
figdir <- file.path("outputs", "figures"); dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

cohort_defs <- list(
  charls = list(file = "charls_pp.rds", active = c("fall_prev", "mob_lim", "depress_bin"), max_k = 4L),
  elsa = list(file = "elsa_pp.rds", active = c("fall_prev", "mob_lim", "depress_bin", "mvpa"), max_k = 2L),
  share = list(file = "share_pp.rds", active = c("fall_prev", "mob_lim", "depress_bin", "mvpa"), max_k = 4L),
  hrs = list(file = "hrs_pp.rds", active = c("fall_prev", "mob_lim", "depress_bin", "mvpa"), max_k = 4L),
  share_4y = list(file = "share_4y_pp.rds", active = c("fall_prev", "mob_lim", "depress_bin", "mvpa"), max_k = 2L)
)
only <- Sys.getenv("STAGE2_ONLY", unset = "")
if (nzchar(only)) {
  keep <- strsplit(only, ",", fixed = TRUE)[[1]]
  cohort_defs <- cohort_defs[intersect(names(cohort_defs), keep)]
}

stage2_fingerprint <- function(tag, dt, active, max_k) {
  digest::digest(list(tag = tag, active = active, max_k = max_k,
    cdm_md5 = tools::md5sum(file.path("data", "02_cdm_person_period", cohort_defs[[tag]]$file)),
    protocol_route2 = tools::md5sum("config/protocol_route2.yaml"),
    cohorts_yaml = tools::md5sum("config/cohorts.yaml"),
    engine = tools::md5sum(c("R/engine_stage2.R", "R/stage2_cdm.R", "R/qc_assertions.R")),
    data_digest = digest::digest(dt, algo = "xxhash64")),
    algo = "sha256")
}

write_lines_utf8 <- function(lines, path) {
  con <- file(path, open = "wb"); on.exit(close(con), add = TRUE)
  writeLines(enc2utf8(lines), con, useBytes = TRUE)
}

summary_rows <- list()
for (tag in names(cohort_defs)) {
  def <- cohort_defs[[tag]]
  cat("\n=== Stage 2 calibration:", tag, "nsim=", nsim, "max_rounds=", max_rounds,
      "threshold=", threshold, "pp ===\n")
  dt <- readRDS(file.path("data", "02_cdm_person_period", def$file))
  active <- def$active; max_k <- def$max_k
  imps <- sort(unique(dt$imp_id))
  for (imp in imps) {
    assert_cdm_valid(dt[imp_id == imp], cohort = tag, by_imp_id = TRUE, active_nodes = active)
  }
  fp <- stage2_fingerprint(tag, dt, active, max_k)
  final_grid <- NULL
  final_round <- NA_integer_
  final_pass <- FALSE
  all_round_summary <- list()
  for (r in 0:max_rounds) {
    cat("  round", r, "\n")
    grids <- list(); round_rows <- list(); ok_imp <- logical()
    for (imp in imps) {
      t0 <- proc.time()[3]
      g <- stage2_calibration_grid(
        dt[imp_id == imp], active, max_k,
        nsimul = nsim, seed = seed + 7L * as.integer(imp) + 13L * as.integer(r) + 100L * as.integer(match(tag, names(cohort_defs))),
        round = r, include_strata = TRUE
      )
      z <- g$grid
      z[, `:=`(imp_id = as.integer(imp), cohort = tag, round = as.integer(r))]
      grid_i <- z
      grids[[as.character(imp)]] <- grid_i
      maxd <- max(z$abs_diff_pp); pass_i <- isTRUE(maxd < threshold)
      ok_imp <- c(ok_imp, pass_i)
      worst <- z[which.max(abs_diff_pp)]
      round_rows[[as.character(imp)]] <- data.table(
        cohort = tag, round = as.integer(r), imp_id = as.integer(imp),
        nsimul = nsim, max_abs_diff_pp = maxd, passed = pass_i,
        n_violations = sum(z$abs_diff_pp >= threshold),
        worst_metric = as.character(worst$metric), worst_stratum = as.character(worst$stratum),
        worst_k = as.integer(worst$k), worst_observed = worst$ipcw_observed,
        worst_simulated = worst$simulated
      )
      cat(sprintf("    imp %s: max_abs_diff=%.3f pp pass=%s worst=%s/%s/k%s elapsed=%.1fs\n",
                  imp, maxd, pass_i, worst$metric, worst$stratum, worst$k, proc.time()[3] - t0))
      flush.console()
      invisible(gc())
    }
    grid_all <- rbindlist(grids, use.names = TRUE)
    rsum <- rbindlist(round_rows, use.names = TRUE)
    all_round_summary[[as.character(r)]] <- rsum
    passed_round <- all(ok_imp)
    viol <- grid_all[abs_diff_pp >= threshold][order(-abs_diff_pp)]
    round_log <- list(
      cohort = tag, route = "route2", stage = "2_natural_course_calibration",
      round = as.integer(r), nsimul = nsim, nsamples = 0L, sim_data_b = TRUE,
      threshold_pp = threshold, active_nodes = active, max_k = max_k,
      n_imputations = length(imps), passed = passed_round,
      max_abs_diff_pp = max(grid_all$abs_diff_pp),
      sum_by_imp = rsum,
      violations_top = head(viol, 40L),
      fingerprint = fp
    )
    audit_write(file.path("outputs", "audit_logs", paste0(tag, "_cal_round", r, ".json")), round_log)
    if (passed_round) {
      final_grid <- grid_all; final_round <- r; final_pass <- TRUE
      break
    }
    final_grid <- grid_all; final_round <- r; final_pass <- FALSE
  }
  # If all rounds failed, final_grid is the last round (3); keep that for audit.
  final_summary <- rbindlist(all_round_summary, use.names = TRUE)
  write_table_audited(final_summary, file.path("outputs", "audit_logs",
    paste0("stage2_", tag, "_calibration_rounds.csv")))
  write_table_audited(final_grid, file.path("outputs", "audit_logs",
    paste0("stage2_", tag, "_calibration_comparisons.csv")))

  # Faceted plots: representative first imputation for readable facets.
  rep_imp <- imps[1L]
  stem <- file.path(figdir, paste0(tag, "_calibration"))
  stage2_plot_calibration(final_grid[imp_id == rep_imp], tag, max_k, stem)

  maxd_final <- max(final_grid$abs_diff_pp)
  worst_final <- final_grid[which.max(abs_diff_pp)]
  gate <- list(
    cohort = tag, route = "route2", stage = "2_natural_course_calibration_gate",
    synthetic = FALSE, passed = final_pass, round = as.integer(final_round),
    threshold_pp = threshold, nsimul = nsim, nsamples = 0L, sim_data_b = TRUE,
    active_nodes = active, max_k = max_k, n_imputations = length(imps),
    imputations = imps, max_abs_diff_pp = maxd_final,
    worst = list(imp_id = as.integer(worst_final$imp_id), metric = as.character(worst_final$metric),
      stratum = as.character(worst_final$stratum), k = as.integer(worst_final$k),
      observed = worst_final$ipcw_observed, simulated = worst_final$simulated),
    max_by_stratum = final_grid[, .(max_abs_diff_pp = max(abs_diff_pp)),
      by = .(stratum)][order(stratum)],
    max_by_imp = final_grid[, .(max_abs_diff_pp = max(abs_diff_pp)),
      by = .(imp_id)][order(imp_id)],
    comparisons_n = nrow(final_grid),
    fingerprint = fp,
    protocol_route2_md5 = unname(tools::md5sum("config/protocol_route2.yaml")),
    figures = c(paste0(stem, "_overall.pdf"), paste0(stem, "_strata.pdf"))
  )
  audit_write(file.path("outputs", "audit_logs", paste0(tag, "_cal_gate.json")), gate)
  cat(sprintf("  FINAL %s: passed=%s round=%s max_abs_diff=%.3f pp\n",
              tag, final_pass, final_round, maxd_final))
  summary_rows[[tag]] <- data.table(
    cohort = tag, passed = final_pass, round = final_round,
    n_imputations = length(imps), nsimul = nsim, max_abs_diff_pp = maxd_final,
    worst_metric = as.character(worst_final$metric),
    worst_stratum = as.character(worst_final$stratum),
    worst_k = as.integer(worst_final$k),
    worst_imp = as.integer(worst_final$imp_id),
    threshold_pp = threshold
  )
  rm(dt); invisible(gc())
}

summary_tab <- rbindlist(summary_rows, use.names = TRUE)
write_table_audited(summary_tab, file.path("outputs", "audit_logs",
  "stage2_calibration_summary.csv"))
audit_write(file.path("outputs", "audit_logs", "stage2_calibration_run.json"), list(
  stage = "2_calibration", route = "route2", nsimul = nsim, threshold_pp = threshold,
  max_rounds = max_rounds, allow_real_bootstrap = FALSE,
  summary = summary_tab
))
cat("Stage 2 calibration gate run complete.\n")
