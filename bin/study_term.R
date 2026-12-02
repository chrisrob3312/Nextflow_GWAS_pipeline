# ============================================================================
# study_term.R: the study term of the survival (Cox) models (decided 1 Dec 2026)
# ============================================================================
# Why. The cohort pools children of several treatment studies (study_group: COG_P9900, COG_AALL0232_0331,
# SJ_TXV, REDIAL). Their event rates differ by protocol and era, and the share of each ancestry differs by
# study, so every survival model carries a study term (COX_STUDY_TERM). It works inside one analysis; the
# ANCESTRY strata of STRATA_LIST (EUR, AFR, LAT1, ..., POOLED) are another thing:
#   strata     the main model: coxph(Surv(time, event) ~ SNP + covariates + strata(study group)): one SNP
#              hazard ratio from all children, each study group with its own baseline hazard
#   covariate  the study group as a factor covariate (0/1 indicators, reference the largest group): assumes
#              the hazard ratio between two study groups is the same at every follow-up time
#   none       no study term
# The form not chosen is fitted for the lead SNPs as the sensitivity analysis, on the same samples and the
# same (merged) study groups. Binary and quantitative traits have no study term.
#
# Small study groups (MIN_EVENTS_PER_STUDY, default 10). Within one analysis (ancestry stratum x trait, on the
# samples it actually analyses: after the unrelated set, the subsets, the landmark and the complete cases), a
# study group with fewer events is merged with a neighbouring study period, repeatedly, until every group has
# at least that many events (or one group is left):
#   1. the group with the fewest events goes first; tie: the shorter enrolment period; then the name (byte order)
#   2. it is merged into the group whose enrolment period overlaps its own the most, measured by
#      STUDY_MERGE_OVERLAP: share (the default, 2 Dec 2026) = the overlap as a share of the two periods' combined
#      span (first start to last end); years = the overlap in years. If it overlaps none, into the nearest in
#      time (the smallest gap between the periods), either way
#   3. remaining ties: the closer period midpoint, then the group with fewer events, then the name
#   4. the merged group's period is the span of both; its events and samples are the sums
# Why a share by default: a long-running cohort overlaps a shorter study for the shorter study's whole period, so
# in years of overlap it takes every small study, whatever its era. With this study's periods
# (config/study_periods.tsv), SJ_TXV (2000-06 to 2007-10) overlaps REDIAL (2000 to 2024) by 7.4 years and
# COG_P9900 (2000-03 to 2005-04) by 4.9, so in years it would join REDIAL; as a share of the combined span
# COG_P9900 is the closest (0.64; REDIAL 0.30), the trial of the same era.
# The periods come from STUDY_PERIODS (tab-separated: study_group, enrol_start, enrol_end; a year, a year and
# month or an ISO date; both ends included, so 2000-2004 is five years; config/study_periods.template.tsv).
# They are read only when a merge is needed. A merge without the table, or without a row for a study group of
# the analysis, is refused, naming what is missing: the groups are never merged by another rule.
#
# Sourced by tractor_genesis_adapter.R (after qc_assert.R, for expand_factor_covariates, and sumstats_io.R) and
# by tests/test_tractor_model.R.
#   parse_period(x, end)              "2004" / "2004-06" / "2004-06-30" -> decimal years: the start of the first
#                                     day it covers, or (end = TRUE) the end of the last one
#   read_study_periods(path)          the STUDY_PERIODS table -> data.frame(study_group, start, end, start_txt, end_txt, line)
#   merge_study_groups(events, n, periods, min_events, overlap)   the rule above -> list(map, groups, log, needed)
#   study_groups_for(study, event, min_events, periods_path, overlap)   one analysis: events per study group among
#                                     its samples, the periods read when a merge is needed, the merge; + level (per sample)
#   study_term_design(level, form, col, cox_strata)   one form's Cox strata and / or 0/1 indicator columns
#   study_groups_line(st), study_term_line(...)       the '## study_groups=' / '## study_term=' values
#   write_study_tables(prefix, st, stratum, trait, form)   <prefix>.study_groups.tsv and <prefix>.study_merges.tsv
#   study_side_by_side(main, sens, main_form, assoc_model) the lead SNPs under both forms, side by side
# ============================================================================

STUDY_TERM_FORMS <- c("strata", "covariate")
STUDY_MERGE_OVERLAPS <- c("share", "years")  # how step 2 measures the overlap (STUDY_MERGE_OVERLAP); the first is the default
STUDY_FORM_SUFFIX <- c(strata = "_STUDY_STRATA", covariate = "_STUDY_COVARIATE")   # column suffixes of the side-by-side table
.study_tol <- 1e-9                         # years: closer than this counts as a tie
`%||%` <- function(a, b) if (is.null(a)) b else a

# parse_period(x, end): a year (2004), a year and month (2004-06) or an ISO date (2004-06-30) as a decimal year.
# Start (end = FALSE): the beginning of the first day it covers; end (end = TRUE): the end of the last day, so
# both ends of a period are included (2000 to 2004 is 5 years; a date d of a year with D days is
# Y + (day of year - 1) / D, its end Y + day of year / D). NA when x is none of these or not a real date.
parse_period <- function(x, end = FALSE) {
    x <- trimws(as.character(x))
    vapply(x, function(v) {
        if (is.na(v)) return(NA_real_)
        if (grepl("^[0-9]{4}$", v)) return(as.numeric(v) + end)
        if (grepl("^[0-9]{4}-[0-9]{2}$", v)) {
            y <- as.numeric(substr(v, 1, 4)); m <- as.numeric(substr(v, 6, 7))
            return(if (m >= 1 && m <= 12) y + (m - 1 + end) / 12 else NA_real_)
        }
        if (grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", v)) {
            d <- suppressWarnings(as.Date(v, format = "%Y-%m-%d"))
            if (is.na(d) || format(d, "%Y-%m-%d") != v) return(NA_real_)
            y <- as.numeric(format(d, "%Y")); doy <- as.numeric(format(d, "%j"))
            diy <- if ((y %% 4 == 0 && y %% 100 != 0) || y %% 400 == 0) 366 else 365
            return(y + (doy - 1 + end) / diy)
        }
        NA_real_
    }, 0, USE.NAMES = FALSE)
}

# read_study_periods(path): the STUDY_PERIODS table. Tab-separated with a header naming study_group,
# enrol_start and enrol_end (other columns are ignored); blank lines and lines starting with '#' are skipped.
# Stops, naming the file and the line, when the file is missing, a column is missing, it lists no study group,
# a study group is blank or listed twice, a value is not a year / year-month / ISO date, or a period ends
# before it starts.
read_study_periods <- function(path) {
    what <- "STUDY_PERIODS (--study_periods)"
    if (is.null(path) || !nzchar(path)) stop(what, " is not set", call. = FALSE)
    if (!file.exists(path)) stop(what, " ", path, " does not exist", call. = FALSE)
    lines <- sub("\r$", "", readLines(path, warn = FALSE))
    use <- which(nzchar(trimws(lines)) & !startsWith(trimws(lines), "#"))
    need <- c("study_group", "enrol_start", "enrol_end")
    if (!length(use)) stop(what, " ", path, " has no header line (tab-separated: ", paste(need, collapse = ", "), ")", call. = FALSE)
    hdr <- trimws(strsplit(lines[use[1]], "\t", fixed = TRUE)[[1]])
    miss <- setdiff(need, hdr)
    if (length(miss)) stop(what, " ", path, " line ", use[1], ": no column ", paste(miss, collapse = ", "),
                           " (a tab-separated header with ", paste(need, collapse = ", "), "; config/study_periods.template.tsv)", call. = FALSE)
    rows <- use[-1]
    if (!length(rows)) stop(what, " ", path, " lists no study group (a header only, as the template has)", call. = FALSE)
    idx <- match(need, hdr)
    f <- lapply(rows, function(li) { x <- trimws(strsplit(lines[li], "\t", fixed = TRUE)[[1]]); x[idx] })
    out <- data.frame(study_group = vapply(f, `[`, "", 1), start_txt = vapply(f, `[`, "", 2), end_txt = vapply(f, `[`, "", 3),
                      line = rows, stringsAsFactors = FALSE)
    out$start <- parse_period(out$start_txt); out$end <- parse_period(out$end_txt, end = TRUE)
    bad <- character()
    for (r in seq_len(nrow(out))) {
        at <- paste0("line ", out$line[r])
        if (is.na(out$study_group[r]) || !nzchar(out$study_group[r])) bad <- c(bad, paste0(at, ": no study_group"))
        for (k in c("start", "end")) if (is.na(out[[k]][r]))
            bad <- c(bad, sprintf("%s: enrol_%s '%s' is not a year (2004), a year and month (2004-06) or an ISO date (2004-06-30)",
                                  at, k, out[[paste0(k, "_txt")]][r] %||% ""))
        if (!is.na(out$start[r]) && !is.na(out$end[r]) && out$end[r] <= out$start[r])
            bad <- c(bad, sprintf("%s: %s ends (%s) before it starts (%s)", at, out$study_group[r], out$end_txt[r], out$start_txt[r]))
    }
    dup <- unique(out$study_group[duplicated(out$study_group) & nzchar(out$study_group)])
    for (d in dup) bad <- c(bad, sprintf("%s is listed twice (lines %s)", d, paste(out$line[out$study_group == d], collapse = ", ")))
    if (length(bad)) stop(what, " ", path, ": ", paste(bad, collapse = "; "), call. = FALSE)
    out[, c("study_group", "start", "end", "start_txt", "end_txt", "line")]
}

.period_txt <- function(s, e) if (is.na(s) && is.na(e)) NA_character_ else paste0(s, " to ", e)
.yrs <- function(x) if (is.na(x)) NA_real_ else round(x, 2)
.yrs_txt <- function(x) { v <- .yrs(x); paste0(format(v), if (isTRUE(v == 1)) " year" else " years") }

# merge_study_groups(events, n, periods, min_events, overlap): the merge rule (header above). events, n: per study
# group present in the analysis (named; n may be NULL); periods: read_study_periods()'s table, needed only when a
# merge is (it must then have a row for every study group); overlap: share or years (STUDY_MERGE_OVERLAP). Value:
#   map     study group -> its group's label (a merged group's label joins its members with '+', in order of
#           enrolment start, then name)
#   groups  data.frame(group, n, events, start, end, start_txt, end_txt), the final groups
#   log     one row per merge: step, merged, merged_events, merged_period, into, into_events, into_period,
#           overlap_years and overlap_share (the overlap in years and as a share of the two periods' combined
#           span; NA when the two periods do not overlap), gap_years (NA when they do), rule (why that group went
#           first and why into that one), new_group, new_events, new_period
#   needed  whether any merge was needed; overlap: the measure used
merge_study_groups <- function(events, n = NULL, periods = NULL, min_events = 10, overlap = STUDY_MERGE_OVERLAPS[1]) {
    if (!is.character(overlap) || length(overlap) != 1 || !overlap %in% STUDY_MERGE_OVERLAPS)
        stop("merge_study_groups: overlap must be ", paste(STUDY_MERGE_OVERLAPS, collapse = " or "), " (STUDY_MERGE_OVERLAP)", call. = FALSE)
    st <- names(events)
    if (is.null(st) || anyNA(st) || anyDuplicated(st)) stop("merge_study_groups: events must be named, one per study group", call. = FALSE)
    events <- setNames(as.integer(events), st)
    n <- if (is.null(n)) setNames(rep(NA_integer_, length(st)), st) else setNames(as.integer(n[st]), st)
    needed <- length(st) > 1 && any(events < min_events)
    per <- data.frame(study_group = st, start = NA_real_, end = NA_real_, start_txt = NA_character_, end_txt = NA_character_, stringsAsFactors = FALSE)
    if (needed) {
        if (is.null(periods)) stop("merge_study_groups: a merge is needed and no enrolment periods were given", call. = FALSE)
        miss <- setdiff(st, periods$study_group)
        if (length(miss)) stop("merge_study_groups: no enrolment period for ", paste(miss, collapse = ", "), call. = FALSE)
        m <- match(st, periods$study_group)
        per[, c("start", "end", "start_txt", "end_txt")] <- periods[m, c("start", "end", "start_txt", "end_txt")]
    }
    # one entry per current group; members in order of enrolment start, then name
    member_order <- function(mem) mem[order(per$start[match(mem, st)], mem, method = "radix")]
    g <- lapply(seq_along(st), function(i) list(members = st[i], events = events[[i]], n = n[[i]], start = per$start[i], end = per$end[i],
                                                start_txt = per$start_txt[i], end_txt = per$end_txt[i]))
    lab <- function(x) paste(x$members, collapse = "+")
    log <- list(); step <- 0L
    while (length(g) > 1) {
        ev <- vapply(g, function(x) x$events, 0L)
        if (all(ev >= min_events)) break
        labs <- vapply(g, lab, "")
        len <- vapply(g, function(x) x$end - x$start, 0)
        # 1. the group with the fewest events; tie: the shorter period; then the name (byte order)
        i <- order(ev, round(len, 9), labs, method = "radix")[1]
        first_why <- sprintf("fewest events (%d)", ev[i])
        tied <- which(ev == ev[i])
        if (length(tied) > 1) {
            same_len <- tied[abs(len[tied] - len[i]) < .study_tol]
            first_why <- paste0(first_why, "; tied with ", paste(setdiff(labs[tied], labs[i]), collapse = ", "), ": then ",
                                if (length(same_len) < length(tied)) "the shorter period" else "", if (length(same_len) < length(tied) && length(same_len) > 1) ", then " else "",
                                if (length(same_len) > 1) "the name" else "")
        }
        a <- g[[i]]; j <- setdiff(seq_along(g), i)
        s <- vapply(g[j], function(x) x$start, 0); e <- vapply(g[j], function(x) x$end, 0)
        ov <- pmax(0, pmin(a$end, e) - pmax(a$start, s))
        span <- pmax(a$end, e) - pmin(a$start, s)                 # first start to last end of the two periods
        sh <- ifelse(span > 0, ov / span, 0)
        gap <- pmax(0, s - a$end, a$start - e)
        # 2. the most overlap (as a share of the combined span, or in years); none: the smallest gap
        if (max(ov) > .study_tol) {
            sc <- if (overlap == "share") sh else ov
            cand <- j[sc >= max(sc) - .study_tol]
            into_why <- if (overlap == "share") sprintf("overlaps it the most as a share of their combined span (%s)", format(round(max(sh), 2), nsmall = 2))
                        else sprintf("overlaps it the most (%s)", .yrs_txt(max(ov)))
        }
        else { cand <- j[gap <= min(gap) + .study_tol]; into_why <- sprintf("no overlap: the nearest in time (gap %s)", .yrs_txt(min(gap))) }
        # 3. ties: the closer midpoint, then fewer events, then the name; the rule names the tie-breaks that decided
        if (length(cand) > 1) {
            tied_with <- labs[cand]; decided <- character()
            mid_a <- (a$start + a$end) / 2
            d <- vapply(g[cand], function(x) abs((x$start + x$end) / 2 - mid_a), 0)
            nxt <- cand[d <= min(d) + .study_tol]
            if (length(nxt) < length(cand)) decided <- c(decided, "the closer midpoint")
            cand <- nxt
            if (length(cand) > 1) {
                evc <- vapply(g[cand], function(x) x$events, 0L)
                nxt <- cand[evc == min(evc)]
                if (length(nxt) < length(cand)) decided <- c(decided, "fewer events")
                cand <- nxt
            }
            if (length(cand) > 1) { cand <- cand[order(labs[cand], method = "radix")]; decided <- c(decided, "the name") }
            into_why <- paste0(into_why, "; tied with ", paste(setdiff(tied_with, labs[cand[1]]), collapse = ", "), ": then ", paste(decided, collapse = ", then "))
        }
        t <- cand[1]; b <- g[[t]]
        k <- match(t, j)
        new <- list(members = member_order(c(b$members, a$members)), events = a$events + b$events, n = a$n + b$n,
                    start = min(a$start, b$start), end = max(a$end, b$end),
                    start_txt = if (a$start < b$start) a$start_txt else b$start_txt, end_txt = if (a$end > b$end) a$end_txt else b$end_txt)
        step <- step + 1L
        log[[step]] <- data.frame(step = step, merged = lab(a), merged_events = a$events, merged_period = .period_txt(a$start_txt, a$end_txt),
                                  into = lab(b), into_events = b$events, into_period = .period_txt(b$start_txt, b$end_txt),
                                  overlap_years = if (ov[k] > .study_tol) .yrs(ov[k]) else NA_real_,
                                  overlap_share = if (ov[k] > .study_tol) round(sh[k], 3) else NA_real_,
                                  gap_years = if (ov[k] > .study_tol) NA_real_ else .yrs(gap[k]),
                                  rule = paste0("merged first: ", first_why, "; into ", lab(b), ": ", into_why),
                                  new_group = lab(new), new_events = new$events, new_period = .period_txt(new$start_txt, new$end_txt),
                                  stringsAsFactors = FALSE)
        g[[t]] <- new; g[[i]] <- NULL
    }
    labs <- vapply(g, lab, "")
    map <- setNames(rep(NA_character_, length(st)), st)
    for (x in seq_along(g)) map[g[[x]]$members] <- labs[x]
    groups <- data.frame(group = labs, n = vapply(g, function(x) x$n, 0L), events = vapply(g, function(x) x$events, 0L),
                         start = vapply(g, function(x) x$start, 0), end = vapply(g, function(x) x$end, 0),
                         start_txt = vapply(g, function(x) x$start_txt, ""), end_txt = vapply(g, function(x) x$end_txt, ""), stringsAsFactors = FALSE)
    groups <- groups[order(groups$start, groups$group, method = "radix"), , drop = FALSE]; rownames(groups) <- NULL
    log <- if (length(log)) do.call(rbind, log) else
        data.frame(step = integer(), merged = character(), merged_events = integer(), merged_period = character(), into = character(),
                   into_events = integer(), into_period = character(), overlap_years = numeric(), overlap_share = numeric(), gap_years = numeric(),
                   rule = character(), new_group = character(), new_events = integer(), new_period = character(), stringsAsFactors = FALSE)
    list(map = map, groups = groups, log = log, needed = needed, min_events = min_events, overlap = overlap)
}

# study_groups_for(study, event, min_events, periods_path, overlap): one analysis's study groups. study: the study column of
# the analysed samples (no NA: the complete-case filter dropped those); event: their 0/1 event indicator. Counts
# the samples and events per study group, reads the periods only when a merge is needed, and merges. Stops, with
# the reason (no table, an unreadable table, a study group without a row), when a merge is needed and cannot be
# made by the rule. Value: merge_study_groups()'s, plus level (each sample's group), study_n, study_events (per
# study group as given), periods (the table read, or NULL) and periods_path.
study_groups_for <- function(study, event, min_events = 10, periods_path = NULL, overlap = STUDY_MERGE_OVERLAPS[1]) {
    if (!is.character(overlap) || length(overlap) != 1 || !overlap %in% STUDY_MERGE_OVERLAPS)
        stop("study_groups_for: overlap must be ", paste(STUDY_MERGE_OVERLAPS, collapse = " or "), " (STUDY_MERGE_OVERLAP)", call. = FALSE)
    study <- as.character(study)
    if (anyNA(study) || any(!nzchar(study))) stop("study_groups_for: a missing study group among the analysed samples (a bug: the complete-case filter drops them)", call. = FALSE)
    lev <- sort(unique(study), method = "radix")
    ev <- vapply(lev, function(s) sum(event[study == s] == 1, na.rm = TRUE), 0L)
    nn <- vapply(lev, function(s) sum(study == s), 0L)
    names(ev) <- names(nn) <- lev
    needed <- length(lev) > 1 && any(ev < min_events)
    periods <- NULL
    if (needed) {
        short <- lev[ev < min_events]
        why <- sprintf("the study groups need merging (MIN_EVENTS_PER_STUDY %d: %s)", as.integer(min_events),
                       paste0(short, " has ", ev[short], " event(s)", collapse = ", "))
        tail_msg <- ". The groups are never merged by another rule"
        if (is.null(periods_path) || !nzchar(periods_path))
            stop(why, ", and no enrolment periods were given: set STUDY_PERIODS (--study_periods) to a tab-separated table with columns ",
                 "study_group, enrol_start, enrol_end, one row per study group (config/study_periods.template.tsv)", tail_msg, call. = FALSE)
        periods <- tryCatch(read_study_periods(periods_path), error = function(e) stop(why, ", but ", conditionMessage(e), tail_msg, call. = FALSE))
        miss <- setdiff(lev, periods$study_group)
        if (length(miss)) stop(why, ", but ", periods_path, " (STUDY_PERIODS) has no row for ", paste(miss, collapse = ", "),
                               ": every study group of the analysis needs its enrolment period", tail_msg, call. = FALSE)
    }
    m <- merge_study_groups(ev, nn, periods, min_events, overlap)
    m$level <- unname(m$map[study])
    m$study_n <- nn; m$study_events <- ev; m$periods <- periods; m$periods_path <- if (needed) periods_path else NULL
    m
}

# study_term_design(level, form, col, cox_strata): what one form puts into the Cox model, given each sample's
# (merged) study group. strata: the Cox strata, one baseline hazard per group (crossed with cox_strata, the
# --cox_strata column's values, when given: each MRD level x study group cell its own baseline); covariate: 0/1
# indicator columns <col>_<group> for every group but the reference, the largest (ties: the first by name;
# bin/qc_assert.R, expand_factor_covariates), the Cox strata left as cox_strata. One group: nothing to add.
# Value: list(form, strata, X (indicator matrix or NULL), names, header (the indicators, in words), k)
study_term_design <- function(level, form, col = "study_group", cox_strata = NULL) {
    if (!form %in% STUDY_TERM_FORMS) stop("study_term_design: form must be strata or covariate", call. = FALSE)
    k <- length(unique(level))
    out <- list(form = form, strata = cox_strata, X = NULL, names = character(), header = NA_character_, k = k)
    if (k <= 1) return(out)
    if (form == "strata") {
        out$strata <- if (is.null(cox_strata)) as.character(level) else paste(cox_strata, level, sep = " x ")
        return(out)
    }
    d <- data.frame(x = as.character(level), stringsAsFactors = FALSE); names(d) <- col
    fx <- expand_factor_covariates(d, setNames("@largest", col), "the analysed samples")
    X <- as.matrix(fx$data[, fx$indicators[[col]], drop = FALSE]); storage.mode(X) <- "double"
    lev <- sort(unique(as.character(level))); cnt <- vapply(lev, function(l) sum(level == l), 0)
    out$X <- X; out$names <- colnames(X); out$header <- fx$header
    out$ref <- lev[which(cnt == max(cnt))[1]]          # the reference: the largest group (as expand_factor_covariates chose it)
    out
}

# study_groups_line(st, factor_ref): the '## study_groups=' value: each final group with its samples and events, then
# the merges, and (factor_ref) the reference group when the main model has the study group as a factor covariate.
# Everything that differs between ancestry strata is here; '## study_term=' (the form, in words) is the same in all.
study_groups_line <- function(st, factor_ref = NULL) {
    g <- st$groups
    nm <- nrow(st$log)
    paste0(paste0(g$group, " (n=", g$n, ", events=", g$events, ")", collapse = "; "),
           "; ", if (nm == 0) "no merge" else if (nm == 1) "1 merge" else paste(nm, "merges"), " at MIN_EVENTS_PER_STUDY=", st$min_events,
           if (nm) paste0(" (STUDY_MERGE_OVERLAP=", st$overlap %||% "?", "; enrolment periods from ", basename(st$periods_path %||% "?"),
                          "; each merge in study_merges.tsv)") else "",
           if (!is.null(factor_ref)) paste0("; the factor's reference: ", factor_ref, " (the largest group)") else "")
}

# write_study_tables(prefix, st, stratum, trait, form): the analysis's study groups and merges, next to its results
#   <prefix>.study_groups.tsv   STRATUM TRAIT STUDY_TERM study_group n events enrol_start enrol_end group group_n group_events:
#                               one row per study group of the analysed samples, the group it ended in
#   <prefix>.study_merges.tsv   STRATUM TRAIT and merge_study_groups()'s log: one row per merge (header only when none)
write_study_tables <- function(prefix, st, stratum, trait, form) {
    lev <- names(st$study_events)
    p <- st$periods
    gi <- match(st$map[lev], st$groups$group)
    groups <- data.frame(STRATUM = stratum, TRAIT = trait, STUDY_TERM = form, study_group = lev, n = unname(st$study_n), events = unname(st$study_events),
                         enrol_start = if (is.null(p)) NA_character_ else p$start_txt[match(lev, p$study_group)],
                         enrol_end = if (is.null(p)) NA_character_ else p$end_txt[match(lev, p$study_group)],
                         group = unname(st$map[lev]), group_n = st$groups$n[gi], group_events = st$groups$events[gi], stringsAsFactors = FALSE)
    data.table::fwrite(groups, paste0(prefix, ".study_groups.tsv"), sep = "\t", na = "NA", quote = FALSE)
    log <- cbind(data.frame(STRATUM = rep(stratum, nrow(st$log)), TRAIT = rep(trait, nrow(st$log)), stringsAsFactors = FALSE), st$log)
    data.table::fwrite(log, paste0(prefix, ".study_merges.tsv"), sep = "\t", na = "NA", quote = FALSE)
    invisible(c(paste0(prefix, ".study_groups.tsv"), paste0(prefix, ".study_merges.tsv")))
}

# study_side_by_side(main, sens, main_form, assoc_model): the same variants tested with the main form of the study
# term (main: test_chunk()'s rows) and with the other form (sens), one row each:
#   STRATUM CHR POS ID REF ALT N MAC_STRATUM EAF, BETA_TOTAL / SE_TOTAL / P_TOTAL (and P_JOINT, tractor model) with
#   the suffix _STUDY_STRATA or _STUDY_COVARIATE, the main form's first, SAME_DIRECTION (yes / no / NA: BETA_TOTAL
#   of the same sign, neither 0) and TESTABLE_TOTAL (the validity flag, the same in both)
study_side_by_side <- function(main, sens, main_form, assoc_model = "tractor") {
    sens_form <- setdiff(STUDY_TERM_FORMS, main_form)
    if (!identical(as.character(main$ID), as.character(sens$ID))) stop("study_side_by_side: the two fits list different variants (a bug)", call. = FALSE)
    id_cols <- intersect(c("STRATUM", "CHR", "POS", "ID", "REF", "ALT", "N", "MAC_STRATUM", "EAF"), names(main))
    est <- c("BETA_TOTAL", "SE_TOTAL", "P_TOTAL", if (identical(assoc_model, "tractor")) "P_JOINT")
    out <- as.list(main)[id_cols]
    for (x in est) out[[paste0(x, STUDY_FORM_SUFFIX[[main_form]])]] <- as.numeric(main[[x]])
    for (x in est) out[[paste0(x, STUDY_FORM_SUFFIX[[sens_form]])]] <- as.numeric(sens[[x]])
    bm <- as.numeric(main$BETA_TOTAL); bs <- as.numeric(sens$BETA_TOTAL)
    out$SAME_DIRECTION <- as.character(ifelse(is.na(bm) | is.na(bs) | bm == 0 | bs == 0, NA_character_, ifelse(sign(bm) == sign(bs), "yes", "no")))
    out$TESTABLE_TOTAL <- as.integer(main$TESTABLE_TOTAL %||% rep(NA_integer_, nrow(main)))
    data.table::as.data.table(out)
}

# write_study_sensitivity(file, rows, meta): the side-by-side table, its '##' lines first (bin/sumstats_io.R)
write_study_sensitivity <- function(file, rows, meta) fwrite_sumstats(rows, file, meta)
