# Each record is an eligible decision visit. Count visits, not unique people.
# All rules use complete ADL items. Only fall_known compares the fall rule
# (threshold 0) and the three ADL rules on exactly the same visits.
threshold_visits7 <- function(v) {
  items <- c("bed", "toilet", "bath", "fall")
  statuses <- c("fracture", "negative", "death", "missed", "unknown")
  stopifnot(data.table::is.data.table(v),
            all(c("id", "k", items, "next_status") %in% names(v)),
            all(v$next_status %in% statuses))
  for (nm in items) {
    x <- v[[nm]]
    if (!all(is.na(x) | x %in% 0:1)) stop(nm, " must contain only 0, 1 or NA")
  }

  score <- v$bed + v$toilet + v$bath
  complete <- !is.na(score)
  observed <- complete & !is.na(v$fall)
  strata <- list(all = which(complete), fall_known = which(observed),
                 no_fall = which(observed & v$fall == 0L))

  rows <- list()
  for (s in names(strata)) {
    i <- strata[[s]]
    status <- as.character(v$next_status[i])
    rules <- if (s == "fall_known") c(1:3, 0L) else 1:3
    for (cut in rules) {
      positive <- if (cut == 0L) v$fall[i] == 1L else score[i] >= cut
      # Include zero-count status cells even in an empty stratum.
      pos <- tabulate(match(status[positive], statuses), nbins = length(statuses))
      neg <- tabulate(match(status[!positive], statuses), nbins = length(statuses))
      names(pos) <- names(neg) <- statuses
      stopifnot(sum(pos) + sum(neg) == length(i))
      rows[[length(rows) + 1L]] <- data.table::data.table(
        stratum = s, threshold = cut, n = length(i), flag = sum(pos),
        fx = pos[["fracture"]] + neg[["fracture"]], hit = pos[["fracture"]],
        flag_known = pos[["fracture"]] + pos[["negative"]],
        unflag_known = neg[["fracture"]] + neg[["negative"]],
        flag_death = pos[["death"]], unflag_death = neg[["death"]],
        flag_missed = pos[["missed"]], unflag_missed = neg[["missed"]],
        flag_unknown = pos[["unknown"]], unflag_unknown = neg[["unknown"]],
        unflag = sum(neg), unflag_fx = neg[["fracture"]]
      )
    }
  }
  data.table::rbindlist(rows, use.names = TRUE)
}
