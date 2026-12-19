# Create the aggregate screening input used by the first-event analysis.
# Use the original survey builders and cohort_counts, one cohort at a time.
source("R/common.R")
source("R/stage1/audit_counts.R")
stopifnot(isTRUE(cohorts$phase0$read_only))
stage1_summary <- function(tag) {
  env <- new.env(parent = globalenv())
  sys.source(file.path("R", "stage1", paste0(tag, ".R")), envir = env)
  build <- get(paste0("build_", tag, "_stage1"), envir = env, inherits = FALSE)
  cohort_counts(build(), tag)$summary
}
counts <- rbindlist(lapply(cohorts$stage1$audit_roots, stage1_summary), use.names = TRUE)
stopifnot(nrow(counts[definition == "lower3"]) == 8L,
          all(counts[,eligible == deaths + lost + indeterminate + composite + no_event_at_end]))
write_table_audited(counts, "outputs/audit_logs/stage1_age_comparison.csv")
