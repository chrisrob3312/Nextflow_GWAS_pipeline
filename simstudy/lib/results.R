# simstudy/lib/results.R: the standard long result table (INTERFACES.md section 3.2)

# ss_status("not_installed", "regenie is not on PATH"): what a method function returns INSTEAD of a table when it cannot
# produce one. status: "not_applicable", "not_installed", or "failed" (reason required). The runner records one row.
ss_status <- function(status, reason = NULL) {
    if (!status %in% c("not_applicable", "not_installed", "failed")) ss_stop("ss_status: status must be not_applicable, not_installed or failed")
    if (status == "failed" && (is.null(reason) || !nzchar(reason))) ss_stop("ss_status('failed') needs a reason")
    structure(list(status = if (status == "failed") ss_failed(reason) else status, reason = reason %||% ""), class = "ss_status")
}

# ss_result(...): build what a method function returns. Give vectors of equal length (or length 1); variant_id, test
# and p are required, every other column of SS_METHOD_COLS is optional (NA when left out). status defaults to "ok"
# where p is a number and "failed:no_p" where it is NA; pass status yourself to say why a row has no p
# ("not_applicable" for a variant the method does not test, e.g. below its allele-count gate).
ss_result <- function(variant_id, test, p, ...) {
    d <- data.table::data.table(variant_id = as.character(variant_id), test = as.character(test), p = as.numeric(p), ...)
    extra <- setdiff(names(d), SS_METHOD_COLS)
    if (length(extra)) ss_stop("ss_result: unknown column(s): ", paste(extra, collapse = ", "), " (allowed: ", paste(SS_METHOD_COLS, collapse = ", "), ")")
    .ss_fill_method_cols(d)
}
.ss_fill_method_cols <- function(d) {
    d <- data.table::as.data.table(d)
    miss <- setdiff(SS_METHOD_REQUIRED, names(d)); if (length(miss)) ss_stop("a method result lacks column(s): ", paste(miss, collapse = ", "))
    for (col in setdiff(SS_METHOD_COLS, names(d))) data.table::set(d, j = col, value = if (SS_RESULT_COLS[[col]] == "character") NA_character_ else NA_real_)
    if (all(is.na(d$status))) d[, status := ifelse(is.na(p), "failed:no_p", "ok")]
    d[is.na(status), status := ifelse(is.na(p), "failed:no_p", "ok")]
    d[is.na(stratum), stratum := "ALL"]
    d
}

# ss_finalize(d, keys): add the columns the runner knows (cell_id, block, rep, method_id, trait, mode, analysis,
# runtime_sec), set the column order and types of SS_RESULT_COLS.
ss_finalize <- function(d, keys) {
    d <- .ss_fill_method_cols(d)
    for (k in c("cell_id", "block", "rep", "method_id", "trait", "mode", "analysis", "runtime_sec")) {
        if (is.null(keys[[k]])) ss_stop("ss_finalize: key '", k, "' is missing")
        data.table::set(d, j = k, value = rep(keys[[k]], nrow(d)))
    }
    extra <- setdiff(names(d), names(SS_RESULT_COLS)); if (length(extra)) ss_stop("unknown result column(s): ", paste(extra, collapse = ", "))
    for (col in names(SS_RESULT_COLS)) data.table::set(d, j = col, value = methods::as(d[[col]], SS_RESULT_COLS[[col]]))
    data.table::setcolorder(d, names(SS_RESULT_COLS))
    d[]
}
ss_status_rows <- function(status, keys) ss_finalize(data.table::data.table(variant_id = "*", test = "*", p = NA_real_, status = status), keys)
ss_empty_results <- function() data.table::as.data.table(lapply(SS_RESULT_COLS, function(cl) methods::new(cl)))

# ss_validate_results(d, ds = NULL, registry = NULL): character(0) when d meets the contract, else one line per problem.
# With ds: variant ids, strata, replicate numbers and anc<k> tests are checked against the dataset.
# With registry: the method ids (before any "#tag" or "@upstream") must be registered.
ss_validate_results <- function(d, ds = NULL, registry = NULL) {
    prob <- character(0); add <- function(...) prob <<- c(prob, paste0(...))
    if (!is.data.frame(d)) return("not a table")
    d <- data.table::as.data.table(d)
    if (!identical(names(d), names(SS_RESULT_COLS))) return(paste0("columns must be exactly, in this order: ", paste(names(SS_RESULT_COLS), collapse = " "),
                                                                  " (got: ", paste(names(d), collapse = " "), ")"))
    if (!nrow(d)) return(prob)
    for (col in names(SS_RESULT_COLS)) {
        want <- SS_RESULT_COLS[[col]]; x <- d[[col]]
        ok <- switch(want, character = is.character(x), integer = is.integer(x) || (is.numeric(x) && all(is.na(x) | x == round(x))) || all(is.na(x)),
                     numeric = is.numeric(x) || all(is.na(x)))
        if (!ok) add("column ", col, " must be ", want)
    }
    if (length(prob)) return(prob)
    for (col in c("cell_id", "block", "rep", "method_id", "trait", "mode", "analysis", "stratum", "variant_id", "test", "status", "runtime_sec"))
        if (anyNA(d[[col]])) add("column ", col, " has missing values")
    if (length(prob)) return(prob)
    if (!all(d$trait %in% names(SS_TRAITS))) add("trait must be one of ", paste(names(SS_TRAITS), collapse = ", "))
    if (!all(d$mode %in% SS_MODES)) add("mode must be A or B")
    if (!all(d$analysis %in% SS_ANALYSES)) add("analysis must be one of ", paste(SS_ANALYSES, collapse = ", "))
    if (any(d$mode == "B" & d$analysis != "la") || any(d$mode == "A" & d$analysis == "la")) add("analysis 'la' goes with mode B, and only with it")
    if (!all(grepl(SS_TEST_REGEX, d$test))) add("unknown test name(s): ", paste(head(unique(d$test[!grepl(SS_TEST_REGEX, d$test)]), 5), collapse = ", "))
    if (!all(grepl(SS_STATUS_REGEX, d$status))) add("bad status value(s): ", paste(head(unique(d$status[!grepl(SS_STATUS_REGEX, d$status)]), 5), collapse = ", "))
    ok <- d$status == "ok"
    if (any(ok & (is.na(d$p) | d$p < 0 | d$p > 1))) add(sum(ok & (is.na(d$p) | d$p < 0 | d$p > 1)), " row(s) with status ok lack a p in [0, 1]")
    if (any(!ok & !is.na(d$p))) add(sum(!ok & !is.na(d$p)), " row(s) whose status is not ok carry a p (a p that must not be used must be NA)")
    if (any(!is.na(d$p_base) & (d$p_base < 0 | d$p_base > 1))) add("p_base must be in [0, 1]")
    if (any(!is.na(d$se) & d$se < 0)) add("se must be >= 0")
    if (any(d$runtime_sec < 0)) add("runtime_sec must be >= 0")
    if (any((d$variant_id == "*") != (d$test == "*"))) add("variant_id '*' and test '*' go together (the row of a call without variant rows)")
    if (any(d$variant_id == "*" & ok)) add("a '*' row cannot have status ok")
    for (col in c("rule_spa", "rule_firth", "rule_refit")) if (!all(is.na(d[[col]]) | d[[col]] %in% 0:1)) add(col, " must be 0, 1 or NA")
    ro <- d$rule_other[!is.na(d$rule_other)]
    if (length(ro) && !all(grepl("^[A-Za-z0-9_.]+=[^;=\t]*(;[A-Za-z0-9_.]+=[^;=\t]*)*$", ro))) add("rule_other must be key=value;key=value")
    dup <- anyDuplicated(d[, .(cell_id, block, rep, method_id, trait, analysis, stratum, variant_id, test)])
    if (dup) add("duplicated row key (cell_id, block, rep, method_id, trait, analysis, stratum, variant_id, test), first at row ", dup)
    if (!is.null(registry)) { base <- ss_base_method(d$method_id); if (!all(base %in% registry$method_id)) add("method id(s) not in the registry: ", paste(head(setdiff(base, registry$method_id), 5), collapse = ", ")) }
    if (!is.null(ds)) {
        if (!all(d$variant_id %in% c("*", ds$variants$variant_id))) add("variant id(s) not in the dataset")
        if (!all(d$stratum %in% c("ALL", ds$groups))) add("stratum must be ALL or one of the dataset's groups")
        if (any(d$rep < 1 | d$rep > ds$reps)) add("rep outside 1..", ds$reps)
        k <- suppressWarnings(as.integer(sub("^anc", "", d$test[grepl("^anc[1-7]$", d$test)]))); if (length(k) && max(k) > ds$K) add("test anc<k> with k above the dataset's K = ", ds$K)
        if (any(d$cell_id != ds$cell_id) || any(d$block != ds$block)) add("cell_id / block differ from the dataset's")
    }
    prob
}
# ss_write_results(d, path): validate, then write tab-separated (gzip when the name ends in .gz), atomically
ss_write_results <- function(d, path, ds = NULL, registry = NULL) {
    prob <- ss_validate_results(d, ds, registry)
    if (length(prob)) ss_stop("result table for ", path, " breaks the contract:\n  ", paste(prob, collapse = "\n  "))
    ss_fwrite(d, path)
}
ss_read_results <- function(path) {
    if (!file.exists(path)) ss_stop("missing result table: ", path)
    d <- data.table::fread(path, sep = "\t", header = TRUE, na.strings = "NA", quote = "", colClasses = SS_RESULT_COLS)
    if (!identical(names(d), names(SS_RESULT_COLS))) ss_stop(path, ": not a result table (columns differ from the contract)")
    for (col in names(SS_RESULT_COLS)) if (!methods::is(d[[col]], SS_RESULT_COLS[[col]])) data.table::set(d, j = col, value = methods::as(d[[col]], SS_RESULT_COLS[[col]]))
    d[]
}

# --- summaries ------------------------------------------------------------------------------------------------------------
# ss_binom_ci(x, n): exact (Clopper-Pearson) 95 % interval of a proportion, vectorised: the interval of every rate in
# the summary tables (type I error, power).
ss_binom_ci <- function(x, n, level = 0.95) {
    a <- (1 - level) / 2
    data.table::data.table(lo = ifelse(x == 0, 0, stats::qbeta(a, x, n - x + 1)), hi = ifelse(x == n, 1, stats::qbeta(1 - a, x + 1, n - x)))
}
# ss_lambda(p, q): genomic-control lambda at quantile q of the p-values (q = 0.5: the median; 0.01: the 1 % tail)
ss_lambda <- function(p, q = 0.5) {
    p <- p[!is.na(p)]; if (!length(p)) return(NA_real_)
    stats::qchisq(stats::quantile(p, q, names = FALSE, type = 7), 1, lower.tail = FALSE) / stats::qchisq(q, 1, lower.tail = FALSE)
}
# ss_validate_summary_dir(dir): every table of SS_SUMMARY_SPECS present with its columns, rates inside [0, 1]
ss_validate_summary_dir <- function(dir) {
    prob <- character(0); add <- function(...) prob <<- c(prob, paste0(...))
    for (nm in names(SS_SUMMARY_SPECS)) {
        f <- file.path(dir, paste0(nm, ".tsv"))
        if (!file.exists(f)) { add("missing summary table: ", nm, ".tsv"); next }
        d <- data.table::fread(f, sep = "\t", header = TRUE, na.strings = "NA", quote = "")
        if (!identical(names(d), SS_SUMMARY_SPECS[[nm]])) { add(nm, ".tsv: columns must be ", paste(SS_SUMMARY_SPECS[[nm]], collapse = " ")); next }
        for (col in intersect(c("rate", "power", "ci_lo", "ci_hi", "coverage95"), names(d))) if (any(!is.na(d[[col]]) & (d[[col]] < 0 | d[[col]] > 1))) add(nm, ".tsv: ", col, " outside [0, 1]")
        if ("n_reject" %in% names(d) && any(d$n_reject > d$n_tests)) add(nm, ".tsv: n_reject above n_tests")
        if (nm == "rules" && nrow(d) && (!all(d$rule %in% SS_RULES) || !all(d$band %in% SS_RULE_BANDS))) add("rules.tsv: unknown rule or band")
    }
    prob
}
