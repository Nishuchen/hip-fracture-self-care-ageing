# Performance patch for Stage 3 bootstrap: compute per-id risks once per
# simulated strategy instead of repeatedly copying the full simulated panel.
stage3_group_risk_table <- function(sims, max_k,
                                    contrasts = c("Q1_vs_Q4","Female_vs_Male","FemaleQ1_vs_MaleQ4","MaleQ1_vs_MaleQ4"),
                                    outcome = "y_comp") {
  get_id_risk <- function(sim, ids) {
    s <- sim[k <= max_k & id %in% ids]
    if (!nrow(s)) return(data.table(id = character(), risk = numeric(), death = numeric(), direct = numeric()))
    setorder(s, id, k)
    s[, `:=`(p_tot = pmin(1, pmax(0, Py + Pd)), p_y = pmin(1, pmax(0, Py)))]
    s[, prior_tot := shift(cumprod(1 - p_tot), fill = 1), by = id]
    s[, .(risk = sum(prior_tot * Py), death = sum(prior_tot * Pd),
          direct = 1 - prod(1 - p_y)), by = id]
  }
  avg_ids <- function(z, ids) {
    zz <- z[match(ids, z$id)]
    list(risk = mean(zz$risk, na.rm = TRUE), direct = mean(zz$direct, na.rm = TRUE),
         death = mean(zz$death, na.rm = TRUE), n_ids = length(ids))
  }
  nat <- sims[[1L]]
  b <- unique(nat[k == 0L, .(id, sex, wealth_q)], by = "id")
  grp_defs <- list(
    Q1 = function(b) stage3_target_mask(b, "Q1_vs_Q4"),
    Q4 = function(b) stage3_adv_mask(b, "Q1_vs_Q4"),
    Male = function(b) stage3_adv_mask(b, "Female_vs_Male"),
    Female = function(b) stage3_target_mask(b, "Female_vs_Male"),
    Female_Q1 = function(b) stage3_target_mask(b, "FemaleQ1_vs_MaleQ4"),
    Male_Q4 = function(b) stage3_adv_mask(b, "FemaleQ1_vs_MaleQ4"),
    Male_Q1 = function(b) stage3_target_mask(b, "MaleQ1_vs_MaleQ4")
  )
  nat_z <- get_id_risk(nat, unique(b$id))
  out <- list()
  for (nm in names(grp_defs)) {
    ids <- b[grp_defs[[nm]](b), id]
    r <- avg_ids(nat_z, ids)
    out[[paste0(outcome, "__natural__", nm)]] <- data.table(
      outcome = outcome, strategy = "Natural", contrast = "Natural", group = nm,
      risk = r$risk, direct = r$direct, death = r$death, n_ids = r$n_ids)
  }
  if (length(sims) >= 2L) for (si in 2:length(sims)) {
    lab <- names(sims)[si]
    sp <- strsplit(lab, "__", fixed = TRUE)[[1L]]
    ct <- sp[1L]; kind <- sp[2L]
    ids_t <- stage3_group_ids(sims[[si]], ct, "target")
    ids_a <- stage3_group_ids(sims[[si]], ct, "adv")
    z <- get_id_risk(sims[[si]], unique(c(ids_t, ids_a)))
    rt <- avg_ids(z, ids_t); ra <- avg_ids(z, ids_a)
    out[[paste0(outcome, "__", lab)]] <- data.table(
      outcome = outcome, strategy = kind, contrast = ct, group = "Target_Disadvantaged",
      risk = rt$risk, direct = rt$direct, death = rt$death, n_ids = rt$n_ids)
    out[[paste0(outcome, "__adv__", lab)]] <- data.table(
      outcome = outcome, strategy = kind, contrast = ct, group = "Target_Advantaged",
      risk = ra$risk, direct = ra$direct, death = ra$death, n_ids = ra$n_ids)
  }
  rbindlist(out, use.names = TRUE)
}
