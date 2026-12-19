# Stage 3 engine: NICE natural course, Layer A competing-death decomposition,
# Layer B stochastic/clinical interventions, and post-stratified group risks.
suppressPackageStartupMessages({ library(data.table); library(gfoRmula) })

s3_age_breaks <- c(-Inf, 70, 75, 80, Inf)
s3_age_band <- function(age) {
  as.integer(cut(as.numeric(age), breaks = s3_age_breaks, right = TRUE, labels = FALSE))
}

stage3_target_mask <- function(d, contrast) {
  s <- as.integer(as.character(d$sex)); w <- as.integer(as.character(d$wealth_q))
  switch(contrast,
    Q1_vs_Q4 = w == 1L,
    Female_vs_Male = s == 2L,
    FemaleQ1_vs_MaleQ4 = s == 2L & w == 1L,
    MaleQ1_vs_MaleQ4 = s == 1L & w == 1L,
    stop("Unknown contrast: ", contrast))
}
stage3_adv_mask <- function(d, contrast) {
  s <- as.integer(as.character(d$sex)); w <- as.integer(as.character(d$wealth_q))
  switch(contrast,
    Q1_vs_Q4 = w == 4L,
    Female_vs_Male = s == 1L,
    FemaleQ1_vs_MaleQ4 = s == 1L & w == 4L,
    MaleQ1_vs_MaleQ4 = s == 1L & w == 4L,
    stop("Unknown contrast: ", contrast))
}

stage3_group_ids <- function(sim, contrast, side = c("target", "adv")) {
  side <- match.arg(side)
  b <- unique(sim[k == 0L, .(id, sex, wealth_q)], by = "id")
  if (side == "target") b[stage3_target_mask(b, contrast), id] else b[stage3_adv_mask(b, contrast), id]
}

stage3_build_prob_mats <- function(dt, active_nodes, contrasts = c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")) {
  base <- unique(dt[k == 0L, .(id, sex, wealth_q, age_base)], by = "id")
  base[, age_band := s3_age_band(age_base)]
  out <- list()
  max_k <- max(dt$k)
  for (ct in contrasts) {
    adv_ids <- base[stage3_adv_mask(base, ct), id]
    d <- merge(dt, base[, .(id, age_band)], by = "id", all.x = TRUE)
    d <- d[id %in% adv_ids]
    pct <- list()
    for (v in intersect(c("fall_prev", "depress_bin", "mvpa"), active_nodes)) {
      mat <- matrix(0.5, nrow = max_k + 1L, ncol = 4L)
      om <- numeric(max_k + 1L)
      for (kk in 0:max_k) {
        z <- d[k == kk]
        if (!nrow(z)) next
        om[kk + 1L] <- mean(z[[v]], na.rm = TRUE)
        for (ab in 1:4) {
          zz <- z[age_band == ab]
          mat[kk + 1L, ab] <- if (nrow(zz) && any(!is.na(zz[[v]]))) mean(zz[[v]], na.rm = TRUE) else om[kk + 1L]
        }
      }
      fv <- mean(d[[v]], na.rm = TRUE); if (!is.finite(fv)) fv <- 0.5
      om[!is.finite(om)] <- fv
      mat[!is.finite(mat)] <- fv
      # fallback empty cells to wave mean
      for (kk in 1:(max_k + 1L)) {
        bad <- !is.finite(mat[kk, ]); if (any(bad)) mat[kk, bad] <- om[kk]
      }
      pct[[v]] <- list(mat = mat, fallback = om)
    }
    out[[ct]] <- pct
  }
  out
}

s3_make_align_fn <- function(var, contrast, pct) {
  force(var); force(contrast); force(pct)
  function(newdf, pool, intvar, intvals = NULL, time_name, t) {
    if (!identical(as.character(intvar), var)) stop("Unexpected intvar: ", intvar)
    idx <- which(stage3_target_mask(newdf, contrast))
    if (length(idx)) {
      tt <- as.integer(t) + 1L
      if (tt >= 1L && tt <= nrow(pct[[var]]$mat)) {
        ab <- s3_age_band(newdf$age_base[idx])
        p <- pct[[var]]$mat[cbind(tt, ab)]
        bad <- !is.finite(p); if (any(bad)) p[bad] <- pct[[var]]$fallback[tt]
        p <- pmin(1, pmax(0, p))
        set(newdf, i = idx, j = intvar, value = as.integer(stats::rbinom(length(idx), 1L, p)))
      }
    }
    invisible(newdf)
  }
}

s3_make_fall_thin_fn <- function(var = "fall_prev", contrast, rr_keep = 0.75) {
  force(var); force(contrast); force(rr_keep)
  function(newdf, pool, intvar, intvals = NULL, time_name, t) {
    if (!identical(as.character(intvar), var)) stop("Unexpected intvar: ", intvar)
    idx <- which(stage3_target_mask(newdf, contrast))
    if (length(idx)) {
      vals <- as.integer(newdf[[intvar]][idx])
      keep <- as.integer(stats::rbinom(length(idx), 1L, rr_keep))
      set(newdf, i = idx, j = intvar, value = as.integer(vals * keep))
    }
    invisible(newdf)
  }
}

s3_make_set_fn <- function(var, value, contrast) {
  force(var); force(value); force(contrast)
  function(newdf, pool, intvar, intvals = NULL, time_name, t) {
    if (!identical(as.character(intvar), var)) stop("Unexpected intvar: ", intvar)
    idx <- which(stage3_target_mask(newdf, contrast))
    if (length(idx)) set(newdf, i = idx, j = intvar, value = as.integer(value))
    invisible(newdf)
  }
}

stage3_strategy_specs <- function(dt, active_nodes,
                                  contrasts = c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")) {
  enhanced <- "mvpa" %in% active_nodes
  pmat <- stage3_build_prob_mats(dt, active_nodes, contrasts)
  specs <- list()
  add <- function(label, contrast, kind) {
    if (kind == "M1_stoch") {
      vars <- intersect(c("fall_prev", "depress_bin"), active_nodes)
      ints <- lapply(vars, function(v) list(s3_make_align_fn(v, contrast, pmat[[contrast]])))
    } else if (kind == "M2_stoch") {
      vars <- intersect(c("fall_prev", "depress_bin", "mvpa"), active_nodes)
      ints <- lapply(vars, function(v) list(s3_make_align_fn(v, contrast, pmat[[contrast]])))
    } else if (kind == "M1_clin") {
      vars <- intersect(c("fall_prev", "depress_bin"), active_nodes)
      ints <- list(list(s3_make_fall_thin_fn("fall_prev", contrast)),
                   list(s3_make_set_fn("depress_bin", 0L, contrast)))
    } else if (kind == "M2_clin") {
      vars <- intersect(c("fall_prev", "depress_bin", "mvpa"), active_nodes)
      ints <- list(list(s3_make_fall_thin_fn("fall_prev", contrast)),
                   list(s3_make_set_fn("depress_bin", 0L, contrast)),
                   list(s3_make_set_fn("mvpa", 1L, contrast)))
    } else if (kind == "M2_ceiling") {
      vars <- intersect(c("depress_bin", "mvpa"), active_nodes)
      ints <- lapply(vars, function(v) list(s3_make_set_fn(v, if (v == "depress_bin") 0L else 1L, contrast)))
    }
    specs[[paste0(contrast, "__", kind)]] <<- list(
      label = paste0(contrast, "__", kind), contrast = contrast, kind = kind,
      intvars = vars, interventions = ints
    )
  }
  kinds <- c("M1_stoch", if (enhanced) "M2_stoch", "M1_clin", if (enhanced) "M2_clin", "M2_ceiling")
  for (ct in contrasts) for (kd in kinds) add(paste0(ct, "__", kd), ct, kd)
  specs
}

stage3_fit <- function(dt, active_nodes, max_k, round, outcome = c("y_comp", "y_hipfx"),
                       compevent_cens = FALSE, specs = NULL, nsimul, seed,
                       sim_data_b = TRUE, age_cut = 65L) {
  outcome <- match.arg(outcome)
  x <- copy(dt)
  if (outcome == "y_comp") {
    x[, `.stage2_outcome` := as.integer(y_comp)]
    x[, `.stage2_compete` := as.integer(d_death)]
  } else {
    x[, `.stage2_outcome` := as.integer(y_hipfx)]
    x[, `.stage2_compete` := as.integer(d_death == 1L | (y_comp == 1L & y_hipfx == 0L))]
  }
  baseline <- stage2_base_present(x)
  models <- stage2_nice_models(baseline, active_nodes, round, max_k)
  x <- x[, c("id", "k", baseline, active_nodes, ".stage2_outcome", ".stage2_compete"), with = FALSE]
  stopifnot(!anyNA(x))
  intvars <- interventions <- int_descript <- NULL
  if (length(specs)) {
    intvars <- lapply(specs, `[[`, "intvars")
    interventions <- lapply(specs, `[[`, "interventions")
    int_descript <- vapply(specs, `[[`, character(1), "label")
  }
  fit <- gfoRmula::gformula(
    obs_data = x, id = "id", time_name = "k", time_points = as.integer(max_k + 1L),
    covnames = active_nodes, covtypes = rep("binary", length(active_nodes)),
    covparams = models$covparams, basecovs = baseline,
    histories = c(gfoRmula::lagged), histvars = list(active_nodes),
    outcome_name = ".stage2_outcome", outcome_type = "survival", ymodel = models$ymodel,
    compevent_name = ".stage2_compete", compevent_model = models$dmodel,
    compevent_cens = compevent_cens,
    yrestrictions = list(c("k > 0", 0)), compevent_restrictions = list(c("k > 0", 0)),
    intvars = intvars, interventions = interventions, int_descript = int_descript,
    nsimul = as.integer(nsimul), nsamples = 0L, sim_data_b = sim_data_b,
    seed = as.integer(seed), ci_method = "percentile", threads = 1L,
    parallel = FALSE, show_progress = FALSE
  )
  nms <- c("Natural", if (length(specs)) vapply(specs, `[[`, character(1), "label") else character())
  sims <- NULL
  if (isTRUE(sim_data_b)) {
    sims <- fit$sim_data
    names(sims) <- nms
  }
  list(fit = fit, sims = sims, result = as.data.table(fit$result), strategy_names = nms)
}

stage3_risk_sim <- function(sim, max_k, ids = NULL) {
  s <- copy(sim)[k <= max_k]; setorder(s, id, k)
  if (!is.null(ids)) s <- s[id %in% ids]
  s[, `:=`(
    p_tot = pmin(1, pmax(0, Py + Pd)),
    p_y = pmin(1, pmax(0, Py))
  )]
  s[, prior_tot := shift(cumprod(1 - p_tot), fill = 1), by = id]
  s[, prior_y := shift(cumprod(1 - p_y), fill = 1), by = id]
  z <- s[, .(
    risk = sum(prior_tot * Py),
    death = sum(prior_tot * Pd),
    direct = 1 - prod(1 - p_y)
  ), by = id]
  list(risk = mean(z$risk), death = mean(z$death), direct = mean(z$direct), n_ids = nrow(z))
}

stage3_group_risk_table <- function(sims, max_k, contrasts = c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4","MaleQ1_vs_MaleQ4"),
                                    outcome = "y_comp") {
  nat <- sims[[1L]]
  # natural risks for all groups used by Layer A
  grp_defs <- list(
    Q1 = function(b) stage3_target_mask(b, "Q1_vs_Q4"),
    Q4 = function(b) stage3_adv_mask(b, "Q1_vs_Q4"),
    Male = function(b) stage3_adv_mask(b, "Female_vs_Male"),
    Female = function(b) stage3_target_mask(b, "Female_vs_Male"),
    Female_Q1 = function(b) stage3_target_mask(b, "FemaleQ1_vs_MaleQ4"),
    Male_Q4 = function(b) stage3_adv_mask(b, "FemaleQ1_vs_MaleQ4"),
    Male_Q1 = function(b) stage3_target_mask(b, "MaleQ1_vs_MaleQ4")
  )
  b <- unique(nat[k == 0L, .(id, sex, wealth_q)], by = "id")
  out <- list()
  for (nm in names(grp_defs)) {
    ids <- b[grp_defs[[nm]](b), id]
    r <- stage3_risk_sim(nat, max_k, ids)
    out[[paste0(outcome, "__natural__", nm)]] <- data.table(
      outcome = outcome, strategy = "Natural", contrast = "Natural", group = nm,
      risk = r$risk, direct = r$direct, death = r$death, n_ids = r$n_ids
    )
  }
  # intervention strategy group risks for target group of each contrast
  if (length(sims) >= 2L) for (si in 2:length(sims)) {
    lab <- names(sims)[si]
    sp <- strsplit(lab, "__", fixed = TRUE)[[1L]]
    ct <- sp[1L]; kind <- sp[2L]
    # target group is defined by contrast
    ids <- stage3_group_ids(sims[[si]], ct, "target")
    r <- stage3_risk_sim(sims[[si]], max_k, ids)
    out[[paste0(outcome, "__", lab)]] <- data.table(
      outcome = outcome, strategy = kind, contrast = ct, group = "Target_Disadvantaged",
      risk = r$risk, direct = r$direct, death = r$death, n_ids = r$n_ids
    )
    # also output advantaged under the same strategy (should equal natural)
    ids_a <- stage3_group_ids(sims[[si]], ct, "adv")
    ra <- stage3_risk_sim(sims[[si]], max_k, ids_a)
    out[[paste0(outcome, "__adv__", lab)]] <- data.table(
      outcome = outcome, strategy = kind, contrast = ct, group = "Target_Advantaged",
      risk = ra$risk, direct = ra$direct, death = ra$death, n_ids = ra$n_ids
    )
  }
  rbindlist(out, use.names = TRUE)
}

stage3_contrast_groups <- function() {
  data.table(
    contrast = c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4","MaleQ1_vs_MaleQ4"),
    dis_group = c("Q1","Female","Female_Q1","Male_Q1"),
    adv_group = c("Q4","Male","Male_Q4","Male_Q4")
  )
}

stage3_estimands_from_risks <- function(risk_list, cohort = "", imp_id = 1L) {
  cg <- stage3_contrast_groups()
  layA <- list()
  for (oc in c("y_comp", "y_hipfx")) {
    rt <- risk_list[[oc]]
    if (is.null(rt)) next
    nat <- rt[outcome == oc & strategy == "Natural"]
    for (ii in seq_len(nrow(cg))) {
      ct <- cg$contrast[ii]; dg <- cg$dis_group[ii]; ag <- cg$adv_group[ii]
      rd <- nat[group == dg]; ra <- nat[group == ag]
      stopifnot(nrow(rd) == 1L, nrow(ra) == 1L)
      rdt <- rd$risk; rat <- ra$risk; rdd <- rd$direct; rad <- ra$direct
      layA[[paste0(oc,"__",ct)]] <- data.table(
        cohort = cohort, imp_id = as.integer(imp_id), outcome = oc, contrast = ct,
        risk_total_disadvantaged = rdt, risk_total_advantaged = rat,
        rd_total = rdt - rat, rr_total = rdt / rat,
        risk_direct_disadvantaged = rdd, risk_direct_advantaged = rad,
        rd_direct = rdd - rad, rr_direct = rdd / rad,
        rd_survival_selection = (rdt - rat) - (rdd - rad),
        rr_survival_selection = (rdt / rat) - (rdd / rad),
        death_cif_disadvantaged = if (oc == "y_comp") rd$death else NA_real_,
        death_cif_advantaged = if (oc == "y_comp") ra$death else NA_real_,
        death_cif_rd = if (oc == "y_comp") rd$death - ra$death else NA_real_,
        death_cif_rr = if (oc == "y_comp") rd$death / ra$death else NA_real_
      )
    }
  }
  layA <- rbindlist(layA, use.names = TRUE)

  layB <- list()
  rt <- risk_list[["y_comp"]]
  if (!is.null(rt)) {
    nat <- rt[outcome == "y_comp" & strategy == "Natural"]
    for (ii in seq_len(nrow(cg))) {
      ct <- cg$contrast[ii]
      if (!ct %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")) next
      dg <- cg$dis_group[ii]; ag <- cg$adv_group[ii]
      rd <- nat[group == dg]; ra <- nat[group == ag]
      gap0 <- rd$risk - ra$risk; rr0 <- rd$risk / ra$risk
      st <- rt[outcome == "y_comp" & contrast == ct & group == "Target_Disadvantaged"]
      st <- st[!is.na(strategy)]
      for (jj in seq_len(nrow(st))) {
        r_after <- st$risk[jj]; kind <- st$strategy[jj]
        ra_after <- rt[outcome == "y_comp" & contrast == ct & group == "Target_Advantaged" & strategy == kind]
        ra_after <- if (nrow(ra_after)) ra_after$risk[1L] else ra$risk
        gap1 <- r_after - ra$risk
        red_pct <- if (abs(gap0) > 1e-12) 100 * (gap0 - gap1) / gap0 else NA_real_
        res_pct <- if (abs(gap0) > 1e-12) 100 * gap1 / gap0 else NA_real_
        layB[[paste0(ct,"__",kind)]] <- data.table(
          cohort = cohort, imp_id = as.integer(imp_id), outcome = "y_comp",
          contrast = ct, strategy = kind,
          risk_advantaged_natural = ra$risk,
          risk_disadvantaged_natural = rd$risk,
          gap_natural = gap0, rr_natural = rr0,
          risk_disadvantaged_after = r_after,
          risk_advantaged_after_strategy = ra_after,
          gap_after = gap1, rd_after = gap1, rr_after = r_after / ra$risk,
          ard_vs_natural_disadvantaged = r_after - rd$risk,
          disparity_reduced_pct = red_pct,
          residual_disparity = gap1,
          residual_pct = res_pct
        )
      }
    }
  }
  layB <- if (length(layB)) rbindlist(layB, use.names = TRUE) else data.table()
  list(layerA = layA, layerB = layB)
}

# Resample clusters or individuals for outer bootstrap. CHARLS uses household
# clusters (first 9 digits of the 12-digit id) consistently across imputations.
stage3_resample_panel <- function(panel, clusters = FALSE, draw = NULL) {
  if (!isTRUE(clusters)) {
    ids <- sort(unique(panel$id))
    if (is.null(draw)) draw <- sample(ids, length(ids), replace = TRUE)
    draws <- data.table(id = draw, clone = sprintf("B%09d", seq_along(draw)))
    ans <- panel[draws, on = "id", allow.cartesian = TRUE]
    ans[, id := clone][, clone := NULL]
    setorder(ans, id, k)
    return(ans)
  }
  hh_map <- unique(panel[k == 0L, .(id, cluster = substr(id, 1L, 9L))])
  hh_ids <- sort(unique(hh_map$cluster))
  if (is.null(draw)) draw <- sample(hh_ids, length(hh_ids), replace = TRUE)
  draws <- data.table(cluster = draw, clone_h = sprintf("H%09d", seq_along(draw)))
  m <- merge(draws, hh_map, by = "cluster", allow.cartesian = TRUE)
  m[, new_id := paste0(clone_h, "_", substr(id, 10L, 12L))]
  ans <- panel[m[, .(id, new_id)], on = "id", allow.cartesian = TRUE]
  ans[, id := new_id][, new_id := NULL]
  setorder(ans, id, k)
  ans
}

stage3_bootstrap_one <- function(j, panel, active_nodes, max_k, round, cohort, imp_id,
                                 nsimul, seed, key, folder, cluster_boot = FALSE) {
  data.table::setDTthreads(1L)
  t0 <- proc.time()[3]
  set.seed(as.integer(seed) + as.integer(j), kind = "L'Ecuyer-CMRG")
  if (isTRUE(cluster_boot)) {
    cl_ids <- sort(unique(substr(panel[k == 0L, id], 1L, 9L)))
    draw <- sample(cl_ids, length(cl_ids), replace = TRUE)
  } else {
    ids <- sort(unique(panel$id))
    draw <- sample(ids, length(ids), replace = TRUE)
  }
  boot <- stage3_resample_panel(panel, clusters = isTRUE(cluster_boot), draw = draw)
  specs <- stage3_strategy_specs(boot, active_nodes)
  pfit <- stage3_fit(boot, active_nodes, max_k, round, outcome = "y_comp",
                     compevent_cens = FALSE, specs = specs,
                     nsimul = nsimul, seed = as.integer(seed) + 1000000L + j,
                     sim_data_b = TRUE)
  hfit <- stage3_fit(boot, active_nodes, max_k, round, outcome = "y_hipfx",
                     compevent_cens = FALSE, specs = NULL,
                     nsimul = nsimul, seed = as.integer(seed) + 2000000L + j,
                     sim_data_b = TRUE)
  rk_comp <- stage3_group_risk_table(pfit$sims, max_k, outcome = "y_comp")
  rk_hip <- stage3_group_risk_table(hfit$sims, max_k, outcome = "y_hipfx")
  est <- stage3_estimands_from_risks(list(y_comp = rk_comp, y_hipfx = rk_hip),
                                     cohort = cohort, imp_id = imp_id)
  est$layerA[, replicate_id := as.integer(j)]
  est$layerB[, replicate_id := as.integer(j)]
  rec <- list(key = key, cohort = cohort, imp_id = as.integer(imp_id),
              replicate_id = as.integer(j), worker = Sys.getpid(),
              elapsed = proc.time()[3] - t0,
              layerA = est$layerA, layerB = est$layerB)
  atomic_file(file.path(folder, sprintf("rep_%04d.rds", as.integer(j))),
              function(p) saveRDS(rec, p))
  invisible(TRUE)
}

stage3_bootstrap_read <- function(j, key, cohort, imp_id, folder) {
  f <- file.path(folder, sprintf("rep_%04d.rds", as.integer(j)))
  if (!file.exists(f)) return(NULL)
  rec <- tryCatch(readRDS(f), error = function(e) NULL)
  if (!is.list(rec) || !identical(rec$key, key) || !identical(rec$cohort, cohort) ||
      !identical(as.integer(rec$imp_id), as.integer(imp_id)) ||
      !identical(as.integer(rec$replicate_id), as.integer(j)) ||
      !is.data.frame(rec$layerA) || !is.data.frame(rec$layerB)) return(NULL)
  rec
}
