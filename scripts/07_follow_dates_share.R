# Source after R/stage5_adl.R and scripts/07_interval.R. Read the untrimmed
# regular SHARE waves. A prior broad diagnosis never ends this lookup.
dates_share <- function(keys) {
    stopifnot(is.data.table(keys), setequal(names(keys), c("id", "k")),
              is.character(keys$id), is.integer(keys$k), !anyNA(keys$id),
              all(keys$k %in% 0:4))
    if (!nrow(keys)) {
        return(data.table(id=character(), k=integer(), iy=integer(), im=integer(),
                          fy=integer(), fm=integer(), interval=logical(), fx_count=integer()))
    }
    # Keep the caller's keys free of secondary indices created by data.table.
    keys <- copy(keys)
    base <- fread("config/variable_map/share_map.csv", encoding="UTF-8")
    dates <- fread("config/stage7_followup/variable_map/share_map.csv", encoding="UTF-8")
    root <- file.path(cohorts$phase0$root, cohorts$phase0$scan_roots$share,
                      cohorts$cohorts$share$source$raw_subdir)
    waves <- sort(unique(keys$k)) + 4L
    dm <- dates[wave %in% waves]
    stopifnot(!anyDuplicated(dm, by=c("wave", "std_var")),
              nrow(dm) == 4L * length(waves),
              setequal(dm$std_var, c("iy", "im", "fy", "fm")))
    read_cols <- function(map) {
        stopifnot(uniqueN(map$source_file) == 1L, all(nzchar(map$raw_var)),
                  !any(grepl("TO_VERIFY", map$raw_var)))
        cols <- unique(map$raw_var)
        d <- as.data.table(haven::read_dta(file.path(root, map$source_file[1L]),
                                           col_select=tidyselect::all_of(cols)))
        key <- unique(map[std_var == "raw_key", raw_var])
        stopifnot(length(key) == 1L, !anyDuplicated(d[[key]]))
        d
    }

    # The all-wave file also contains end-of-life and COVID-19 interviews.
    # Only dates of regular respondent interviews can bound the PH interval.
    cv_date <- dm[std_var %in% c("iy", "im")]
    cover <- rbindlist(list(cv_date, base[wave %in% waves &
        source_file %in% cv_date$source_file & std_var %in% c("raw_key", "interview_code")]))
    cv <- read_cols(cover)
    pieces <- lapply(waves, function(w) {
        cm <- cover[wave == w]
        stopifnot(nrow(cm) == 4L, !anyDuplicated(cm$std_var))
        cvars <- setNames(cm$raw_var, cm$std_var)
        z <- unique(keys[k == w - 4L, .(id, k)])
        idx <- match(z$id, cv[[cvars[["raw_key"]]]])
        get_cv <- function(nm) as.integer(cv[[cvars[[nm]]]][idx])
        regular <- get_cv("interview_code") %in% 1L
        iy <- get_cv("iy")
        im <- get_cv("im")
        iy[!regular | !(iy %in% 1900:2100)] <- NA_integer_
        im[!regular | !(im %in% 1:12)] <- NA_integer_

        pd <- dm[wave == w & std_var %in% c("fy", "fm")]
        fields <- c("raw_key", "hip_since_last", "hip_since_last_n")
        if (w <= 5L) fields <- c(fields, "hip_another", "hip_dispute_pre", "hip_dispute_reason")
        pm <- rbindlist(list(pd, base[wave == w & std_var %in% fields &
                                     source_file %in% pd$source_file]))
        stopifnot(nrow(pm) == length(fields) + 2L, !anyDuplicated(pm$std_var),
                  setequal(pm$std_var, c(fields, "fy", "fm")))
        ph <- read_cols(pm)
        setnames(ph, pm$raw_var, pm$std_var)
        ix <- match(z$id, ph$raw_key)
        get_ph <- function(nm) as.integer(ph[[nm]][ix])
        yn <- get_ph("hip_since_last")
        n <- get_ph("hip_since_last_n")
        n[!(n %in% 1:3)] <- NA_integer_   # 3 is the published 3+ category.
        positive <- (yn %in% 1L) | !is.na(n)
        rejected <- rep(FALSE, nrow(z))
        if (w <= 5L) {
            positive <- positive | (get_ph("hip_another") %in% 1L)
            rejected <- (get_ph("hip_dispute_pre") %in% 1L) |
                        (get_ph("hip_dispute_reason") %in% c(1L, 3L))
        }
        # Positive evidence follows s7_evidence(). Keep routing skips distinct
        # from explicit negatives. W4 refers to the pre-baseline interval.
        interval <- rep(NA, nrow(z))
        interval[(yn %in% 5L) | rejected] <- FALSE
        interval[positive & !rejected] <- TRUE
        interval[!regular] <- NA
        valid <- interval %in% TRUE
        n[!valid] <- NA_integer_

        # PH076_4 and PH077_4 date the MOST RECENT fracture. With multiple
        # reports the first date is unknown. Do not silently move discordant
        # dates into the interview interval or impute an unknown month.
        fy <- get_ph("fy")
        fm <- get_ph("fm")
        code <- pd[std_var == "fy", coding]
        if (code == "year_code_2005_plus_1_12") {
            stopifnot(all(is.na(fy) | fy <= 0L | fy %in% 1:12))
            fy[!(fy %in% 1:12)] <- NA_integer_
            fy <- fy + 2005L
        } else {
            # W8 retained the old labels, but actual values are calendar years.
            stopifnot(code == "calendar_year", all(is.na(fy) | fy <= 0L | fy %in% 1900:2100))
            fy[!(fy %in% 1900:2100)] <- NA_integer_
        }
        today <- fm %in% 13L
        fm[today] <- im[today]
        fy[today] <- iy[today]
        fy[!valid] <- NA_integer_
        fm[!valid | !(fm %in% 1:12)] <- NA_integer_
        data.table(id=z$id, k=z$k, iy=iy, im=im, fy=fy, fm=fm,
                   interval=interval, fx_count=n)
    })
    ans <- rbindlist(pieces)[keys, on=.(id, k)]
    stopifnot(identical(ans$id, keys$id), identical(ans$k, keys$k))
    ans[]
}
