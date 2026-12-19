# Stage 3 Step 3.0 cross-subgroup natural-course calibration helpers.
stage3_cross_ids <- function(d) {
  b <- d[k == 0L]
  sx <- as.integer(as.character(b$sex)); w <- as.integer(as.character(b$wealth_q))
  list(
    Male_Q1 = b[sx == 1L & w == 1L, id],
    Male_Q4 = b[sx == 1L & w == 4L, id],
    Female_Q1 = b[sx == 2L & w == 1L, id],
    Female_Q4 = b[sx == 2L & w == 4L, id]
  )
}

stage3_cross_calibration <- function(dt, active_nodes, max_k, round, nsimul, seed,
                                     hard_only = TRUE) {
  pdat <- copy(dt)
  pdat[, `.stage2_outcome` := as.integer(y_comp)]
  pdat[, `.stage2_compete` := as.integer(d_death)]
  pfit <- fit_stage2_nice(pdat, active_nodes, max_k, nsimul, seed, round,
                          outcome_col = ".stage2_outcome", competing_col = ".stage2_compete")
  pip <- stage2_ipcw_panel(pdat, active_nodes, max_k)
  primary_metrics <- c("d_death", "death_cif", "y_comp")

  hdat <- copy(dt)
  hdat[, `:=`(
    `.stage2_outcome` = as.integer(y_hipfx),
    `.stage2_compete` = as.integer(d_death == 1L | (y_comp == 1L & y_hipfx == 0L))
  )]
  hfit <- fit_stage2_nice(hdat, active_nodes, max_k, nsimul, seed + 101L, round,
                          outcome_col = ".stage2_outcome", competing_col = ".stage2_compete")
  hip_ip <- stage2_ipcw_panel(hdat, active_nodes, max_k)

  oids <- stage3_cross_ids(pip)
  sids <- stage3_cross_ids(pfit$sim)
  hoids <- stage3_cross_ids(hip_ip)
  hsids <- stage3_cross_ids(hfit$sim)
  out <- list()
  for (nm in names(oids)) {
    g1 <- stage2_long_compare(
      stage2_observed_course(pip, active_nodes, oids[[nm]]),
      stage2_simulated_course(pfit$sim, active_nodes, max_k, sids[[nm]]),
      primary_metrics)
    g1[, stratum := nm]
    g2 <- stage2_long_compare(
      stage2_observed_course(hip_ip, active_nodes, hoids[[nm]]),
      stage2_simulated_course(hfit$sim, active_nodes, max_k, hsids[[nm]]),
      "y_hipfx")
    g2[, stratum := nm]
    out[[nm]] <- rbindlist(list(g1, g2), use.names = TRUE)
  }
  res <- rbindlist(out, use.names = TRUE)
  res[, `:=`(round = as.integer(round), imp_id = dt$imp_id[1L])]
  res
}

stage3_cross_summary <- function(grid, threshold = 2.0) {
  grid[, `:=`(
    hard_outcome = metric %in% c("y_comp", "y_hipfx", "d_death", "death_cif"),
    hard_violation = metric %in% c("y_comp", "y_hipfx", "d_death", "death_cif") & abs_diff_pp >= threshold
  )]
  list(
    max_hard = max(grid[hard_outcome == TRUE, abs_diff_pp]),
    max_all = max(grid$abs_diff_pp),
    n_hard_violations = sum(grid$hard_violation),
    violations = grid[hard_violation == TRUE][order(-abs_diff_pp)]
  )
}
