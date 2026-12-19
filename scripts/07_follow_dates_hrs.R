# Source after R/stage5_adl.R. Tracker dates are the beginning of the
# respondent's core interview. Never substitute an exit interview or injury date.
dates_hrs <- function(keys) {
  stopifnot(is.data.table(keys), is.character(keys$id), is.integer(keys$k),
            !anyNA(keys$id), all(keys$k %in% 0:4))
  unknown <- rep(NA_integer_, nrow(keys))
  out <- data.table(id = keys$id, k = keys$k, iy = unknown, im = unknown,
                    fy = unknown, fm = unknown, interval = unknown, fx_count = unknown)
  if (!nrow(out)) return(out)
  root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$hrs,
                    cohorts$cohorts$hrs$source$raw_subdir)
  base <- fread("config/variable_map/hrs_map.csv", encoding = "UTF-8")
  extra <- fread("config/stage7_followup/variable_map/hrs_map.csv", encoding = "UTF-8")
  fields <- rbindlist(list(base[std_var %in% c("trk_hhid", "trk_pn")], extra))
  stopifnot(!anyDuplicated(fields$std_var))
  read_source <- function(code) {
    map <- fields[std_var %in% code]
    stopifnot(nrow(map) == length(code), uniqueN(map$source_file) == 1L,
              !anyNA(map$raw_var), all(nzchar(map$raw_var)), !anyDuplicated(map$raw_var))
    d <- as.data.table(haven::read_dta(file.path(root, map$source_file[1L]),
                                       col_select = tidyselect::all_of(map$raw_var)))
    for (j in seq_len(nrow(map))) {
      if (!is.na(map$label[j]) && nzchar(map$label[j])) {
        stopifnot(identical(attr(d[[map$raw_var[j]]], "label"), map$label[j]))
      }
    }
    setnames(d, map$raw_var, map$std_var)
    # Match the Stage 1 HHID * 1000 + PN conversion.
    value <- as.numeric(d[[code[1L]]]) * 1000 + as.numeric(d[[code[2L]]])
    stopifnot(!anyNA(value), !anyDuplicated(value))
    d[, id := format(round(value), scientific = FALSE, trim = TRUE)]
    d
  }
  tracker <- read_source(c("trk_hhid", "trk_pn",
                           unlist(lapply(10:14, function(w) paste0(c("iy", "im", "type", "proxy"), "_w", w)))))
  pos <- match(keys$id, tracker$id)
  for (k0 in sort(unique(keys$k))) {
    w <- k0 + 10L
    rows <- which(keys$k == k0)
    tr <- function(field, wave = w) as.numeric(tracker[[paste0(field, "_w", wave)]][pos[rows]])
    core <- tr("type") %in% 1L
    iy <- tr("iy")
    im <- tr("im")
    set(out, rows, "iy", fifelse(core & iy %in% 2010:2020, as.integer(iy), NA_integer_))
    set(out, rows, "im", fifelse(core & im %in% 1:12, as.integer(im), NA_integer_))
    if (k0 == 0L) next

    # Core section C asks about a lifetime fracture for new interviews or
    # changed reporters. Restrict interval evidence to verified reinterviews
    # with consecutive self reports or an explicitly matched returning proxy.
    # C185 is generally blank for self reports. A blank alone proves nothing.
    health <- read_source(paste0(c("c_hhid", "c_pn", "hip", "changed"), "_w", w))
    pre <- read_source(paste0(c("pr_hhid", "pr_pn", "repeat"), "_w", w))
    ix <- match(keys$id[rows], health$id)
    ip <- match(keys$id[rows], pre$id)
    hip <- as.numeric(health[[paste0("hip_w", w)]][ix])
    changed <- as.numeric(health[[paste0("changed_w", w)]][ix])
    revisit <- as.numeric(pre[[paste0("repeat_w", w)]][ip]) %in% 1L
    same_self <- tr("proxy") %in% 5L & tr("proxy", w - 1L) %in% 5L &
                 (is.na(changed) | changed %in% 5L)
    same_proxy <- tr("proxy") %in% 1:2 & tr("proxy", w - 1L) %in% 1:2 & changed %in% 5L
    known <- core & tr("type", w - 1L) %in% 1L & revisit & (same_self | same_proxy)
    set(out, rows, "interval", fifelse(known & hip %in% c(1L, 5L), as.integer(hip == 1L), NA_integer_))
  }
  # C082 has no fracture date or count. C080 is the number of falls.
  out[]
}
