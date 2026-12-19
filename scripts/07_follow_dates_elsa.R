# Source after R/stage5_adl.R. Use only respondent interview months from G.3.
# The harmonised "since last IW" field supplies additional interval evidence.
# Stage 7 first reports continue to use the original last-two-years items.
dates_elsa <- function(keys) {
  stopifnot(is.data.table(keys), is.character(keys$id), is.integer(keys$k),
            !anyNA(keys$id), all(keys$k %in% 0:2))
  unknown <- rep(NA_integer_, nrow(keys))
  out <- data.table(id = keys$id, k = keys$k, iy = unknown, im = unknown,
                    fy = unknown, fm = unknown, interval = unknown, fx_count = unknown)
  if (!nrow(out)) return(out)
  root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$elsa,
                    cohorts$cohorts$elsa$source$raw_subdir)
  base <- fread("config/variable_map/elsa_map.csv", encoding = "UTF-8")
  extra <- fread("config/stage7_followup/variable_map/elsa_map.csv", encoding = "UTF-8")
  original <- base[std_var == "id" | (std_var %in% c("iwstat", "iw_year") & wave %in% paste0("W", 4:6))]
  original[std_var != "id", std_var := paste0(std_var, "_", tolower(wave))]
  map <- rbindlist(list(original, extra))
  stopifnot(uniqueN(map$source_file) == 1L, !anyDuplicated(map$std_var),
            !anyDuplicated(map$raw_var), !anyNA(map$raw_var), all(nzchar(map$raw_var)))
  d <- as.data.table(haven::read_dta(file.path(root, map$source_file[1L]),
                                     col_select = tidyselect::all_of(map$raw_var)))
  for (j in seq_len(nrow(map))) {
    if (!is.na(map$label[j]) && nzchar(map$label[j])) {
      stopifnot(identical(attr(d[[map$raw_var[j]]], "label"), map$label[j]))
    }
  }
  setnames(d, map$raw_var, map$std_var)
  stopifnot(!anyDuplicated(d$id))
  pos <- match(keys$id, as.character(d$id))
  for (k0 in sort(unique(keys$k))) {
    w <- k0 + 4L
    rows <- which(keys$k == k0)
    val <- function(field, wave = w) {
      name <- paste0(field, "_w", wave)
      stopifnot(name %in% names(d))
      as.numeric(d[[name]][pos[rows]])
    }
    seen <- val("iwstat") %in% 1L
    iy <- val("iw_year")
    im <- val("im")
    flag <- val("flag")
    # 1 marks a missing month. 2 marks a missing month and year.
    set(out, rows, "iy", fifelse(seen & flag %in% 0:1 & iy %in% 2008:2014, as.integer(iy), NA_integer_))
    set(out, rows, "im", fifelse(seen & flag %in% 0L & im %in% 1:12, as.integer(im), NA_integer_))
    if (k0 == 0L) next
    hip <- val("interval")
    known <- seen & val("iwstat", w - 1L) %in% 1L & hip %in% 0:1
    set(out, rows, "interval", fifelse(known, as.integer(hip), NA_integer_))
  }
  # Neither the interview date nor a positive response dates or counts injuries.
  out[]
}
