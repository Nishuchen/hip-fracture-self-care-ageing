# Stage 3.5: universal (both groups) clinical intervention B2_universal.
s35_make_fall_thin_all <- function(var = "fall_prev", rr_keep = 0.75) {
  force(var); force(rr_keep)
  function(newdf, pool, intvar, intvals = NULL, time_name, t) {
    if (!identical(as.character(intvar), var)) stop("Unexpected intvar: ", intvar)
    vals <- as.integer(newdf[[intvar]])
    keep <- as.integer(stats::rbinom(length(vals), 1L, rr_keep))
    set(newdf, j = intvar, value = as.integer(vals * keep))
    invisible(newdf)
  }
}
s35_make_set_all <- function(var, value) {
  force(var); force(value)
  function(newdf, pool, intvar, intvals = NULL, time_name, t) {
    if (!identical(as.character(intvar), var)) stop("Unexpected intvar: ", intvar)
    set(newdf, j = intvar, value = as.integer(value))
    invisible(newdf)
  }
}

stage35_universal_specs <- function(active_nodes) {
  enhanced <- "mvpa" %in% active_nodes
  specs <- list(
    M1_clin_universal = list(
      label = "M1_clin_universal", contrast = "Universal", kind = "M1_clin_universal",
      intvars = c("fall_prev", "depress_bin"),
      interventions = list(list(s35_make_fall_thin_all("fall_prev")),
                           list(s35_make_set_all("depress_bin", 0L)))
    )
  )
  if (enhanced) {
    specs$M2_clin_universal <- list(
      label = "M2_clin_universal", contrast = "Universal", kind = "M2_clin_universal",
      intvars = c("fall_prev", "depress_bin", "mvpa"),
      interventions = list(list(s35_make_fall_thin_all("fall_prev")),
                           list(s35_make_set_all("depress_bin", 0L)),
                           list(s35_make_set_all("mvpa", 1L)))
    )
  }
  specs
}

s35_id_risks <- function(sim, max_k) {
  s <- sim[k <= max_k]
  if (!nrow(s)) return(data.table(id = character(), risk = numeric(), death = numeric(), direct = numeric()))
  setorder(s, id, k)
  s[, `:=`(p_tot = pmin(1, pmax(0, Py + Pd)), p_y = pmin(1, pmax(0, Py)))]
  s[, prior_tot := shift(cumprod(1 - p_tot), fill = 1), by = id]
  s[, .(risk = sum(prior_tot * Py), death = sum(prior_tot * Pd),
        direct = 1 - prod(1 - p_y)), by = id]
}

s35_group_risk_table <- function(sims, max_k) {
  grp_defs <- list(
    Q1 = function(b) stage3_target_mask(b, "Q1_vs_Q4"),
    Q4 = function(b) stage3_adv_mask(b, "Q1_vs_Q4"),
    Male = function(b) stage3_adv_mask(b, "Female_vs_Male"),
    Female = function(b) stage3_target_mask(b, "Female_vs_Male"),
    Female_Q1 = function(b) stage3_target_mask(b, "FemaleQ1_vs_MaleQ4"),
    Male_Q4 = function(b) stage3_adv_mask(b, "FemaleQ1_vs_MaleQ4"),
    Male_Q1 = function(b) stage3_target_mask(b, "MaleQ1_vs_MaleQ4")
  )
  out <- list()
  for (nm_sim in names(sims)) {
    sim <- sims[[nm_sim]]
    b <- unique(sim[k == 0L, .(id, sex, wealth_q)], by = "id")
    z <- s35_id_risks(sim, max_k)
    for (gn in names(grp_defs)) {
      ids <- b[grp_defs[[gn]](b), id]
      zz <- z[match(ids, z$id)]
      out[[paste(nm_sim, gn)]] <- data.table(
        strategy = nm_sim, group = gn,
        risk = mean(zz$risk, na.rm = TRUE),
        death = mean(zz$death, na.rm = TRUE),
        direct = mean(zz$direct, na.rm = TRUE),
        n_ids = length(ids)
      )
    }
  }
  rbindlist(out, use.names = TRUE)
}

stage35_universal_estimands <- function(risk_tab, cohort = "", imp_id = 1L) {
  cg <- stage3_contrast_groups()
  cg <- cg[contrast %in% c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4")]
  strategies <- unique(risk_tab$strategy)
  strategies <- strategies[strategies != "Natural"]
  out <- list()
  for (ii in seq_len(nrow(cg))) {
    ct <- cg$contrast[ii]; dg <- cg$dis_group[ii]; ag <- cg$adv_group[ii]
    natd <- risk_tab[strategy == "Natural" & group == dg]
    nata <- risk_tab[strategy == "Natural" & group == ag]
    gap_nat <- natd$risk - nata$risk
    for (st in strategies) {
      rd <- risk_tab[strategy == st & group == dg]
      ra <- risk_tab[strategy == st & group == ag]
      gap_u <- rd$risk - ra$risk
      change <- gap_u - gap_nat
      out[[paste(ct, st)]] <- data.table(
        cohort = cohort, imp_id = as.integer(imp_id), outcome = "y_comp",
        contrast = ct, strategy = st,
        risk_disadvantaged_natural = natd$risk,
        risk_advantaged_natural = nata$risk,
        gap_natural = gap_nat,
        risk_disadvantaged_universal = rd$risk,
        risk_advantaged_universal = ra$risk,
        gap_universal = gap_u,
        gap_change = change,
        gap_reduction = gap_nat - gap_u,
        gap_change_pct = if (abs(gap_nat) > 1e-12) 100 * change / gap_nat else NA_real_,
        pct_label = if (abs(gap_nat) > 1e-12) "percent" else "NE (null baseline gap)"
      )
    }
  }
  ans <- rbindlist(out, use.names = TRUE)
  if ("M1_clin_universal" %in% ans$strategy && !"M2_clin_universal" %in% ans$strategy) {
    cp <- copy(ans[strategy == "M1_clin_universal"])
    cp[, `:=`(strategy = "M2_clin_universal",
              pct_label = "NE/identical_no_MVPA (CHARLS)")]
    ans <- rbindlist(list(ans, cp), use.names = TRUE)
  }
  ans[]
}

stage35_universal_fit <- function(dt, active_nodes, max_k, round, nsimul, seed) {
  specs <- stage35_universal_specs(active_nodes)
  fit <- stage3_fit(dt, active_nodes, max_k, round, outcome = "y_comp",
                    compevent_cens = FALSE, specs = specs, nsimul = nsimul,
                    seed = seed, sim_data_b = TRUE)
  list(fit = fit, risk = s35_group_risk_table(fit$sims, max_k))
}

stage35_universal_bootstrap_one <- function(j, panel, active_nodes, max_k, round, cohort, imp_id,
                                            nsimul, seed, key, folder, cluster_boot = FALSE) {
  setDTthreads(1L)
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
  z <- stage35_universal_fit(boot, active_nodes, max_k, round, nsimul,
                             seed = as.integer(seed) + 1000000L + j)
  est <- stage35_universal_estimands(z$risk, cohort = cohort, imp_id = imp_id)
  est[, replicate_id := as.integer(j)]
  rec <- list(key = key, cohort = cohort, imp_id = as.integer(imp_id),
              replicate_id = as.integer(j), worker = Sys.getpid(),
              elapsed = proc.time()[3] - t0, result = est)
  atomic_file(file.path(folder, sprintf("rep_%04d.rds", as.integer(j))),
              function(p) saveRDS(rec, p))
  invisible(TRUE)
}

stage35_universal_read <- function(j, key, cohort, imp_id, folder) {
  f <- file.path(folder, sprintf("rep_%04d.rds", as.integer(j)))
  if (!file.exists(f)) return(NULL)
  rec <- tryCatch(readRDS(f), error = function(e) NULL)
  if (!is.list(rec) || !identical(rec$key, key) || !identical(rec$cohort, cohort) ||
      !identical(as.integer(rec$imp_id), as.integer(imp_id)) ||
      !identical(as.integer(rec$replicate_id), as.integer(j)) ||
      !is.data.frame(rec$result)) return(NULL)
  rec
}
