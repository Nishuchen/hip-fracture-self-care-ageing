# Source after R/stage5_adl.R. Interview months are not dates of injury.
# In CHARLS only W4 and W5 ask directly about hip fracture since the last visit.
# The lifetime items do not identify the interval, event month, or fracture count.
dates_charls <- function(keys) {
  stopifnot(data.table::is.data.table(keys), is.character(keys$id),
            is.integer(keys$k), !anyNA(keys$id), all(keys$k %in% 0:4))
  out <- data.table(id = keys$id, k = keys$k, iy = rep(NA_integer_, nrow(keys)),
                    im = rep(NA_integer_, nrow(keys)), fy = rep(NA_integer_, nrow(keys)),
                    fm = rep(NA_integer_, nrow(keys)), interval = rep(NA_integer_, nrow(keys)),
                    fx_count = rep(NA_integer_, nrow(keys)))
  if (!nrow(out)) return(out)
  original <- fread("config/variable_map/charls_map.csv", encoding = "UTF-8")
  extra <- fread("config/stage7_followup/variable_map/charls_map.csv", encoding = "UTF-8")
  stopifnot(!anyDuplicated(extra$std_var), !any(extra$std_var %in% original$std_var))
  fields <- rbindlist(list(original, extra), use.names = TRUE)
  root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$charls,
                    cohorts$cohorts$charls$source$raw_subdir)
  read_fields <- function(code) {
    mp <- fields[std_var %in% code]
    stopifnot(nrow(mp) == length(code), !anyDuplicated(mp$std_var),
              !anyDuplicated(mp$raw_var), uniqueN(mp$source_file) == 1L,
              all(nzchar(mp$source_file)), !anyNA(mp$raw_var),
              all(nzchar(mp$raw_var)), !any(grepl("TO_VERIFY", mp$raw_var)))
    path <- file.path(root, mp$source_file[1L])
    header <- haven::read_dta(path, n_max = 0L)
    stopifnot(all(mp$raw_var %in% names(header)))
    for (i in which(mp$std_var %in% extra$std_var)) {
      if (!is.na(mp$label[i]) && nzchar(mp$label[i])) {
        stopifnot(identical(attr(header[[mp$raw_var[i]]], "label"), mp$label[i]))
      }
    }
    d <- as.data.table(haven::read_dta(path, col_select = tidyselect::all_of(mp$raw_var)))
    setnames(d, mp$raw_var, mp$std_var)
    stopifnot(is.character(d[[code[1L]]]), !anyDuplicated(d[[code[1L]]]))
    d
  }
  parse_date_part <- function(x, allowed) {
    if (is.character(x)) x <- trimws(x)
    z <- suppressWarnings(as.numeric(x))
    z[!z %in% allowed] <- NA_real_
    as.integer(z)
  }
  waves <- sort(unique(keys$k)) + 1L
  early <- waves[waves <= 4L]
  if (length(early)) {
    h <- read_fields(c("id", paste0("iwstat_w", early), paste0("iy_w", early),
                       paste0("im_w", early)))
  }
  for (w in waves) {
    rows <- which(keys$k == w - 1L)
    ids <- keys$id[rows]
    if (w >= 4L) {
      fx <- read_fields(c(paste0("id_raw_w", w), paste0("hip_inc_w", w)))
      fxpos <- match(ids, fx[[paste0("id_raw_w", w)]])
    }
    if (w <= 4L) {
      pos <- match(ids, h$id)
      seen <- h[[paste0("iwstat_w", w)]][pos] %in% 1
      yr <- h[[paste0("iy_w", w)]][pos]
      mo <- h[[paste0("im_w", w)]][pos]
    } else {
      sample5 <- read_fields(c("id_sample_w5", "w5_died", "iy_w5", "im_w5"))
      pos <- match(ids, sample5$id_sample_w5)
      # Same W5 interview criterion and death priority as Stage 7.
      seen <- !is.na(fxpos) & !(sample5$w5_died[pos] %in% 1)
      yr <- sample5$iy_w5[pos]
      mo <- sample5$im_w5[pos]
    }
    use <- rows[seen]
    if (!length(use)) next
    set(out, i = use, j = "iy", value = parse_date_part(yr[seen], 2011:2022))
    set(out, i = use, j = "im", value = parse_date_part(mo[seen], 1:12))
    if (w >= 4L) {
      response <- as.numeric(fx[[paste0("hip_inc_w", w)]][fxpos[seen]])
      set(out, i = use, j = "interval",
          value = fifelse(response %in% c(1, 2), as.integer(response == 1), NA_integer_))
    }
  }
  out
}
