# Stage 2 generalized NICE natural-course engine for route 2.
# Supports 3 or 5 waves, active-node subsets, y_comp / y_hipfx, and stratified calibration.
STAGE2_BASE_NAMES <- c("age_base", "sex", "urban_rural", "edu_lvl", "marital_grp",
                       "wealth_q", "grip_base_z", "bmi_base_grp", "comorb_base")

stage2_base_present <- function(x) {
  STAGE2_BASE_NAMES[vapply(STAGE2_BASE_NAMES, function(v) {
    v %in% names(x) && data.table::uniqueN(x[[v]]) > 1L
  }, logical(1))]
}

stage2_nice_models <- function(baseline, active_nodes, round = 0L, max_k = 4L) {
  stopifnot(round %in% 0:3, length(active_nodes) > 0L, max_k >= 2L)
  base_terms <- baseline
  if (round >= 1L && all(c("sex", "wealth_q") %in% baseline)) {
    base_terms <- c(base_terms, "sex:wealth_q")
  }
  if (round >= 2L && "age_base" %in% baseline) {
    base_terms[base_terms == "age_base"] <- "splines::ns(age_base, df=3)"
  }
  build_cov_formula <- function(node, j) {
    terms <- c("factor(k)", base_terms, paste0("lag1_", active_nodes), active_nodes[seq_len(j - 1L)])
    if (round >= 3L && all(c("sex", "wealth_q") %in% baseline)) {
      terms <- c(terms,
                 "sex:factor(k)", "wealth_q:factor(k)", "sex:wealth_q:factor(k)")
    }
    reformulate(unique(terms), response = node, env = baseenv())
  }
  covmodels <- lapply(seq_along(active_nodes), function(j) build_cov_formula(active_nodes[[j]], j))

  out_terms <- c("factor(pmax(k, 1L))", base_terms, active_nodes, paste0("lag1_", active_nodes))
  if (round >= 3L && all(c("sex", "wealth_q") %in% baseline)) {
    out_terms <- c(out_terms,
      "sex:factor(pmax(k, 1L))", "wealth_q:factor(pmax(k, 1L))",
      "sex:wealth_q:factor(pmax(k, 1L))")
  }
  list(
    covparams = list(covmodels = covmodels),
    ymodel = reformulate(unique(out_terms), response = ".stage2_outcome", env = baseenv()),
    dmodel = reformulate(unique(out_terms), response = ".stage2_compete", env = baseenv())
  )
}

fit_stage2_nice <- function(dt, active_nodes, max_k, nsimul, seed, round = 0L,
                            outcome_col = "y_comp", competing_col = "d_death",
                            sim_data_b = TRUE) {
  stopifnot(data.table::is.data.table(dt), length(active_nodes) > 0L,
            all(c("id", "k", outcome_col, competing_col) %in% names(dt)),
            all(active_nodes %in% names(dt)))
  x <- copy(dt)
  x[, `.stage2_outcome` := as.integer(get(outcome_col))]
  x[, `.stage2_compete` := as.integer(get(competing_col))]
  # Keep factor baseline coding for sex/wealth_q so strata are not forced into
  # a linear trend; round-3 interactions are handled via formula terms.
  stopifnot(!anyNA(x$.stage2_outcome), !anyNA(x$.stage2_compete),
            setequal(unique(x$k), 0:max_k))
  baseline <- stage2_base_present(x)
  x <- x[, c("id", "k", baseline, active_nodes, ".stage2_outcome", ".stage2_compete"), with = FALSE]
  setorder(x, id, k)
  stopifnot(!anyNA(x))
  models <- stage2_nice_models(baseline, active_nodes, round, max_k = max_k)
  fit <- gfoRmula::gformula(
    obs_data = x, id = "id", time_name = "k", time_points = as.integer(max_k + 1L),
    covnames = active_nodes, covtypes = rep("binary", length(active_nodes)),
    covparams = models$covparams, basecovs = baseline,
    histories = c(gfoRmula::lagged), histvars = list(active_nodes),
    outcome_name = ".stage2_outcome", outcome_type = "survival", ymodel = models$ymodel,
    compevent_name = ".stage2_compete", compevent_model = models$dmodel, compevent_cens = FALSE,
    yrestrictions = list(c("k > 0", 0)), compevent_restrictions = list(c("k > 0", 0)),
    intvars = NULL, interventions = NULL, int_descript = NULL,
    nsimul = as.integer(nsimul), nsamples = 0L, sim_data_b = sim_data_b,
    seed = as.integer(seed), ci_method = "percentile", threads = 1L,
    parallel = FALSE, show_progress = FALSE
  )
  sim <- if (isTRUE(sim_data_b)) as.data.table(fit$sim_data[[1L]]) else NULL
  list(fit = fit, sim = sim, baseline = baseline, active_nodes = active_nodes, max_k = max_k)
}

stage2_ipcw_panel <- function(dt, active_nodes, max_k, outcome_col = ".stage2_outcome",
                              competing_col = ".stage2_compete") {
  x <- copy(dt); setorder(x, id, k)
  x[, seen_next := as.integer(!is.na(shift(k, type = "lead"))), by = id]
  eligible <- which(x$k < max_k & x[[outcome_col]] == 0L & x[[competing_col]] == 0L)
  x[, p_retain := 1]
  if (length(eligible) && any(x$seen_next[eligible] == 0L)) {
    train <- x[eligible]
    if (length(unique(train$seen_next)) < 2L) stop("Retention model lacks two outcome classes")
    terms <- c(stage2_base_present(x), active_nodes)
    terms <- terms[vapply(terms, function(v) uniqueN(train[[v]]) > 1L, logical(1))]
    model <- glm(reformulate(c("factor(k)", terms), "seen_next"), family = binomial(), data = train)
    pr <- fitted(model)
    if (!isTRUE(model$converged) || length(pr) != nrow(train) || any(!is.finite(pr)) || any(pr <= 0)) {
      stop("IPCW retention model failed or lacks positivity")
    }
    set(x, i = eligible, j = "p_retain", value = unname(pr))
  }
  x[, ipcw := sample_wt / shift(cumprod(p_retain), fill = 1), by = id]
  if (any(!is.finite(x$ipcw) | x$ipcw <= 0)) stop("Invalid IPCW")
  x
}

stage2_observed_course <- function(x, active_nodes, subset_ids = NULL) {
  d <- if (is.null(subset_ids)) x else x[id %in% subset_ids]
  obs <- d[, c(lapply(.SD, weighted.mean, w = ipcw), list(
    d_death = weighted.mean(.stage2_compete, ipcw),
    h_y = weighted.mean(.stage2_outcome * (1L - .stage2_compete), ipcw),
    n_risk = .N, ipcw_max = max(ipcw), ess = sum(ipcw)^2 / sum(ipcw^2)
  )), by = k, .SDcols = active_nodes]
  setorder(obs, k)
  obs[, prior := shift(cumprod(1 - h_y - d_death), fill = 1)]
  obs[, `:=`(outcome_cif = cumsum(prior * h_y), competing_cif = cumsum(prior * d_death))]
  obs
}

stage2_simulated_course <- function(sim, active_nodes, max_k, subset_ids = NULL) {
  s <- copy(sim)[k <= max_k]; setorder(s, id, k)
  # gfoRmula's poprisk column under compevent_cens=FALSE is not the discrete
  # competing-risk CIF when death is frequent; recompute from individual Py/Pd
  # using the same discrete risk set recursion as the observed IPCW course.
  s[, p_tot := pmin(1, pmax(0, Py + Pd))]
  s[, prior := shift(cumprod(1 - p_tot), fill = 1), by = id]
  if (!is.null(subset_ids)) s <- s[id %in% subset_ids]
  sc <- s[, c(lapply(.SD, weighted.mean, w = prior), list(
    d_death = weighted.mean(Pd, prior),
    death_inc = mean(prior * Pd),
    outcome_inc = mean(prior * Py)
  )), by = k, .SDcols = active_nodes]
  setorder(sc, k)
  sc[, `:=`(competing_cif = cumsum(death_inc), outcome_cif = cumsum(outcome_inc))]
  sc
}

stage2_long_compare <- function(obs, sim, metrics) {
  mk <- function(d, name) {
    z <- copy(d)
    z[, y_comp := outcome_cif][, death_cif := competing_cif]
    z[, y_hipfx := outcome_cif]
    melt(z, id.vars = "k", measure.vars = metrics, variable.factor = FALSE,
         variable.name = "metric", value.name = name)
  }
  z <- merge(mk(obs, "ipcw_observed"), mk(sim, "simulated"), by = c("k", "metric"), all = TRUE)
  if (anyNA(z$ipcw_observed) || anyNA(z$simulated) || any(!is.finite(z$ipcw_observed)) ||
      any(!is.finite(z$simulated))) stop("Incomplete calibration grid")
  z[, abs_diff_pp := 100 * abs(simulated - ipcw_observed)]
  z
}

stage2_strata_ids <- function(d, active_strata = c("Male", "Female", "Wealth_Q1", "Wealth_Q4")) {
  b <- d[k == 0L]
  sexv <- as.integer(as.character(b$sex)); wv <- as.integer(as.character(b$wealth_q))
  out <- list()
  if ("Male" %in% active_strata) out$Male <- b[sexv == 1L, id]
  if ("Female" %in% active_strata) out$Female <- b[sexv == 2L, id]
  if ("Wealth_Q1" %in% active_strata) out$Wealth_Q1 <- b[wv == 1L, id]
  if ("Wealth_Q4" %in% active_strata) out$Wealth_Q4 <- b[wv == 4L, id]
  out
}

stage2_subset_grid <- function(obs_x, sim, active_nodes, max_k, metrics, stratum) {
  z <- stage2_long_compare(
    stage2_observed_course(obs_x, active_nodes),
    stage2_simulated_course(sim, active_nodes, max_k),
    metrics
  )
  z[, stratum := stratum]
  z
}

stage2_calibration_grid <- function(dt, active_nodes, max_k, nsimul, seed, round = 0L,
                                    include_strata = TRUE) {
  # Primary composite endpoint, competing death.
  pdat <- copy(dt)
  pdat[, `.stage2_outcome` := as.integer(y_comp)]
  pdat[, `.stage2_compete` := as.integer(d_death)]
  pfit <- fit_stage2_nice(pdat, active_nodes, max_k, nsimul, seed, round,
                          outcome_col = ".stage2_outcome", competing_col = ".stage2_compete")
  pip <- stage2_ipcw_panel(pdat, active_nodes, max_k)
  primary_metrics <- c(active_nodes, "d_death", "death_cif", "y_comp")
  grid <- stage2_subset_grid(pip, pfit$sim, active_nodes, max_k, primary_metrics, "Overall")

  # Secondary hard endpoint: first-event hip fracture; ADL-only composite event
  # is a competing event for this first-event subtype calibration.
  hdat <- copy(dt)
  hdat[, `:=`(
    `.stage2_outcome` = as.integer(y_hipfx),
    `.stage2_compete` = as.integer(d_death == 1L | (y_comp == 1L & y_hipfx == 0L))
  )]
  hfit <- fit_stage2_nice(hdat, active_nodes, max_k, nsimul, seed + 101L, round,
                          outcome_col = ".stage2_outcome", competing_col = ".stage2_compete")
  hip_ip <- stage2_ipcw_panel(hdat, active_nodes, max_k)
  hip_grid <- stage2_subset_grid(hip_ip, hfit$sim, active_nodes, max_k, "y_hipfx", "Overall")
  grid <- rbindlist(list(grid, hip_grid), use.names = TRUE)

  if (isTRUE(include_strata)) {
    s_obs <- stage2_strata_ids(pip)
    s_sim <- stage2_strata_ids(pfit$sim)
    for (nm in names(s_obs)) {
      g1 <- stage2_long_compare(
        stage2_observed_course(pip, active_nodes, s_obs[[nm]]),
        stage2_simulated_course(pfit$sim, active_nodes, max_k, if (is.null(s_sim[[nm]])) character() else s_sim[[nm]]),
        primary_metrics
      )
      g1[, stratum := nm]
      grid <- rbindlist(list(grid, g1), use.names = TRUE)
    }
    s_obs_h <- stage2_strata_ids(hip_ip)
    s_sim_h <- stage2_strata_ids(hfit$sim)
    for (nm in names(s_obs_h)) {
      g2 <- stage2_long_compare(
        stage2_observed_course(hip_ip, active_nodes, s_obs_h[[nm]]),
        stage2_simulated_course(hfit$sim, active_nodes, max_k, if (is.null(s_sim_h[[nm]])) character() else s_sim_h[[nm]]),
        "y_hipfx"
      )
      g2[, stratum := nm]
      grid <- rbindlist(list(grid, g2), use.names = TRUE)
    }
  }
  grid[, `:=`(cohort = NA_character_, round = as.integer(round))]
  list(grid = grid, primary_fit = pfit, hip_fit = hfit)
}

stage2_plot_calibration <- function(grid, cohort, max_k, stem) {
  z <- copy(grid)
  setorder(z, stratum, metric, k)
  z[, metric := factor(metric, levels = unique(metric))]
  p1 <- ggplot2::ggplot(z[stratum == "Overall"],
      ggplot2::aes(k, 100 * ipcw_observed, colour = "IPCW observed")) +
    ggplot2::geom_line(linewidth = 0.6, linetype = 2) + ggplot2::geom_point(size = 1.6) +
    ggplot2::geom_line(ggplot2::aes(y = 100 * simulated, colour = "NICE natural course"), linewidth = 0.7) +
    ggplot2::geom_point(ggplot2::aes(y = 100 * simulated, colour = "NICE natural course"), size = 1.4) +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 3) +
    ggplot2::scale_x_continuous(breaks = 0:max_k) +
    ggplot2::scale_colour_manual(values = c("IPCW observed" = "#0B5267", "NICE natural course" = "#BD4C22")) +
    ggplot2::labs(title = paste0("Stage 2 natural-course calibration | ", toupper(cohort)),
      subtitle = sprintf("Overall; maximum absolute gap = %.3f pp; gate < 2.0 pp", max(z$abs_diff_pp)),
      x = "Wave k", y = "Percent", colour = NULL) +
    ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "top")
  for (ext in c("pdf", "png")) ggplot2::ggsave(paste0(stem, "_overall.", ext), p1, width = 10, height = 8, dpi = 160, bg = "white")

  p2 <- ggplot2::ggplot(z, ggplot2::aes(k, 100 * ipcw_observed)) +
    ggplot2::geom_line(ggplot2::aes(colour = "IPCW"), linewidth = 0.45) +
    ggplot2::geom_line(ggplot2::aes(y = 100 * simulated, colour = "NICE"), linewidth = 0.6) +
    ggplot2::facet_grid(stratum ~ metric, scales = "free_y") +
    ggplot2::scale_x_continuous(breaks = 0:max_k) +
    ggplot2::scale_colour_manual(values = c(IPCW = "#0B5267", NICE = "#BD4C22")) +
    ggplot2::labs(title = paste0("Stage 2 stratified calibration | ", toupper(cohort)),
      x = "Wave k", y = "Percent", colour = NULL) +
    ggplot2::theme_minimal(base_size = 8) + ggplot2::theme(legend.position = "top", strip.text = ggplot2::element_text(size = 6))
  for (ext in c("pdf", "png")) ggplot2::ggsave(paste0(stem, "_strata.", ext), p2, width = 14, height = 15, dpi = 150, bg = "white")
  invisible(c(paste0(stem, "_overall.pdf"), paste0(stem, "_strata.pdf")))
}

stage2_calibration_failures <- function(grid, limit = 2.0) {
  grid[abs_diff_pp >= limit][order(-abs_diff_pp)]
}
