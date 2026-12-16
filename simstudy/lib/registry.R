# simstudy/lib/registry.R: the method registry and the one runner (INTERFACES.md section 3)
SS_REGISTRY_COLS <- c("method_id", "family", "method_group", "mode", "analysis", "traits", "k_min", "k_max", "relatives",
                      "requires", "needs", "file", "fn", "args", "note")
SS_METHOD_GROUPS <- c("engine_A", "engine_B", "cmp_r", "cmp_ext", "meta")

ss_registry <- function(path = file.path(SS_ROOT, "lib", "registry.tsv")) {
    r <- data.table::fread(path, sep = "\t", header = TRUE, na.strings = "NA", quote = "", colClasses = "character")
    if (!identical(names(r), SS_REGISTRY_COLS)) ss_stop(path, ": columns must be ", paste(SS_REGISTRY_COLS, collapse = " "))
    r[, `:=`(k_min = as.integer(k_min), k_max = as.integer(k_max))]
    for (col in c("requires", "needs", "args", "note")) r[is.na(get(col)), (col) := ""]
    bad <- character(0)
    if (anyDuplicated(r$method_id)) bad <- c(bad, "duplicated method_id")
    if (any(grepl("@", r$method_id))) bad <- c(bad, "a method_id may not contain @")
    if (!all(r$family %in% c("engine", "meta", "comparator", "reference"))) bad <- c(bad, "family must be engine, meta, comparator or reference")
    if (!all(r$method_group %in% SS_METHOD_GROUPS)) bad <- c(bad, "unknown method_group")
    if (!all(r$mode %in% SS_MODES) || !all(r$analysis %in% SS_ANALYSES)) bad <- c(bad, "bad mode or analysis")
    if (!all(unlist(strsplit(r$traits, ",")) %in% names(SS_TRAITS))) bad <- c(bad, "unknown trait in traits")
    if (!all(r$relatives %in% c("model", "sparse", "none", "inherits"))) bad <- c(bad, "relatives must be model, sparse, none or inherits")
    if (!all(r$needs %in% c("", "strat", "strat+mega"))) bad <- c(bad, "needs must be empty, strat or strat+mega")
    if (any(r$k_min < 2 | r$k_max > 7 | r$k_min > r$k_max)) bad <- c(bad, "k_min..k_max must lie in 2..7")
    if (length(bad)) ss_stop(path, ": ", paste(bad, collapse = "; "))
    r[]
}
# ss_applicable(row, trait, K): "ok", or "not_applicable" (the trait, or the number of backgrounds, is outside what the
# registry row declares). A method function may still return ss_status("not_applicable", why) for finer reasons.
ss_applicable <- function(row, trait, K) {
    if (!trait %in% strsplit(row$traits, ",", fixed = TRUE)[[1]]) return(SS_STATUS_NA)
    if (K < row$k_min || K > row$k_max) return(SS_STATUS_NA)
    SS_STATUS_OK
}
# the applicability matrix: method x trait, values ok / not_applicable / not_installed (on THIS machine)
ss_applicability_matrix <- function(registry = ss_registry(), K = 3L) {
    out <- data.table::rbindlist(lapply(seq_len(nrow(registry)), function(i) { row <- registry[i]
        st <- vapply(names(SS_TRAITS), function(t) { a <- ss_applicable(row, t, K); if (a == "ok" && length(ss_missing_requirements(row$requires))) SS_STATUS_NOT_INSTALLED else a }, "")
        data.table::data.table(method_id = row$method_id, mode = row$mode, analysis = row$analysis, relatives = row$relatives, t(st)) }))
    out[]
}
.ss_load_method <- function(row) {
    if (exists(row$fn, mode = "function", envir = globalenv())) return(get(row$fn, mode = "function", envir = globalenv()))
    f <- file.path(SS_ROOT, row$file)
    if (!file.exists(f)) return(NULL)
    sys.source(f, envir = globalenv())
    if (exists(row$fn, mode = "function", envir = globalenv())) get(row$fn, mode = "function", envir = globalenv()) else NULL
}

# ss_run_method(method_id, ds, trait, rep, args, upstream, registry): run ONE method on ONE trait and replicate of a
# dataset and return list(results = the finished rows (SS_RESULT_COLS), call = one row of SS_CALL_COLS).
# It never throws for a method's own failure: applicability, missing software, a missing implementation, an error and
# a malformed return value each become ONE '*' row whose status says which. That row is how a non-applicable or
# not-installed cell stays in the tables instead of vanishing.
#   args      a named list; merged over the registry row's args (the caller wins). The runner adds: rep, seed,
#             method_id, analysis, tmpdir (a fresh folder, removed afterwards), threads (default 1).
#   upstream  for a registry row with needs = "strat": the stratum-level rows (SS_RESULT_COLS) of ONE stratified method
#             for the same cell, block, replicate and trait; "strat+mega": list(strat = , mega = ). The recorded
#             method_id is then "<method_id>@<upstream method_id>".
#   tag       a settings sweep (lib/sweeps.tsv): the same method with other args (e.g. another saddlepoint cutoff);
#             the caller passes the sweep's args in args, and the recorded method_id is "<method_id>#<tag>".
ss_run_method <- function(method_id, ds, trait, rep, args = list(), upstream = NULL, registry = ss_registry(), tag = NULL) {
    ..method_id <- method_id                                   # (inside [.data.table a bare method_id would be the column)
    row <- registry[which(registry[["method_id"]] == ..method_id)]
    if (nrow(row) != 1L) ss_stop("method '", method_id, "' is not in the registry")
    if (!is.null(tag) && !grepl("^[A-Za-z0-9_.]+$", tag)) ss_stop("a sweep tag may hold letters, digits, _ and . only: '", tag, "'")
    rec_id <- paste0(method_id, if (!is.null(tag)) paste0("#", tag))
    if (nzchar(row$needs)) {
        up <- if (row$needs == "strat") upstream else upstream$strat
        if (is.null(up) || !nrow(up)) ss_stop("method '", method_id, "' needs upstream stratum-level results (needs = ", row$needs, ")")
        if (row$needs == "strat+mega" && (is.null(upstream$mega) || !nrow(upstream$mega))) ss_stop("method '", method_id, "' needs upstream mega results too")
        if (length(unique(up$method_id)) != 1L) ss_stop("upstream rows must come from one method")
        rec_id <- paste0(rec_id, "@", up$method_id[1])
    }
    seed <- ss_seed(ds$seed, 0L, 0L, 3L + 1000L * as.integer(rep))
    keys <- list(cell_id = ds$cell_id, block = ds$block, rep = as.integer(rep), method_id = rec_id, trait = trait, mode = row$mode, analysis = row$analysis, runtime_sec = 0)
    started <- Sys.time()
    finish <- function(res) {
        list(results = res, call = data.table::data.table(cell_id = ds$cell_id, block = ds$block, rep = as.integer(rep), method_id = rec_id, trait = trait, mode = row$mode,
             analysis = row$analysis, status = if (all(res$variant_id == "*")) res$status[1] else "ok", n_rows = sum(res$variant_id != "*"), n_ok = sum(res$status == "ok"),
             runtime_sec = res$runtime_sec[1], seed = seed, started = format(started, "%F %T"), node = Sys.info()[["nodename"]]))
    }
    appl <- ss_applicable(row, trait, ds$K)
    if (appl != "ok") return(finish(ss_status_rows(appl, keys)))
    if (length(ss_missing_requirements(row$requires))) return(finish(ss_status_rows(SS_STATUS_NOT_INSTALLED, keys)))
    fn <- tryCatch(.ss_load_method(row), error = function(e) e)
    if (inherits(fn, "error")) return(finish(ss_status_rows(ss_failed(paste0("source_error: ", conditionMessage(fn))), keys)))
    if (is.null(fn)) return(finish(ss_status_rows(ss_failed("not_implemented"), keys)))
    a <- utils::modifyList(ss_kv(row$args), args)
    tmp <- tempfile(paste0("ss_", gsub("[^A-Za-z0-9]", "_", method_id), "_")); dir.create(tmp, recursive = TRUE); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    a <- utils::modifyList(list(threads = 1L), a)
    a$rep <- as.integer(rep); a$seed <- seed; a$method_id <- rec_id; a$analysis <- row$analysis; a$tmpdir <- tmp
    if (!is.null(upstream)) a$upstream <- upstream
    t0 <- proc.time()[["elapsed"]]
    out <- tryCatch({ set.seed(seed); fn(ds, trait, row$mode, a) }, error = function(e) ss_status("failed", conditionMessage(e)))
    keys$runtime_sec <- round(proc.time()[["elapsed"]] - t0, 4)
    if (inherits(out, "ss_status")) return(finish(ss_status_rows(out$status, keys)))
    if (!is.data.frame(out) || !nrow(out)) return(finish(ss_status_rows(ss_failed("returned no rows and no ss_status"), keys)))
    res <- tryCatch(ss_finalize(out, keys), error = function(e) e)
    if (inherits(res, "error")) return(finish(ss_status_rows(ss_failed(paste0("bad_return: ", conditionMessage(res))), keys)))
    prob <- ss_validate_results(res, ds)
    if (length(prob)) return(finish(ss_status_rows(ss_failed(paste0("contract: ", prob[1])), keys)))
    finish(res)
}
# the registered id of a recorded method id: "meta.re2#x@eng.strat.melded#c1.5" -> "meta.re2"
ss_base_method <- function(method_id) sub("[#@].*$", "", method_id)
ss_sweeps <- function(path = file.path(SS_ROOT, "lib", "sweeps.tsv")) {
    s <- data.table::fread(path, sep = "\t", header = TRUE, quote = "", colClasses = "character")
    if (!identical(names(s), c("tag", "rule", "methods", "args", "what")) || anyDuplicated(s$tag) || !all(grepl("^[A-Za-z0-9_.]+$", s$tag))) ss_stop(path, ": columns tag rule methods args what; tags unique, letters / digits / _ / . only")
    invisible(lapply(s$args, ss_kv)); s[]
}
# ss_run_methods(method_ids, ds, traits, reps, args): every method x trait x replicate (methods without "needs");
# list(results, calls). A driver writes results with ss_write_results() and calls with ss_fwrite().
ss_run_methods <- function(method_ids, ds, traits = names(SS_TRAITS), reps = seq_len(ds$reps), args = list(), registry = ss_registry()) {
    res <- list(); calls <- list()
    for (m in method_ids) for (t in traits) for (r in reps) {
        o <- ss_run_method(m, ds, t, r, args, registry = registry)
        res[[length(res) + 1L]] <- o$results; calls[[length(calls) + 1L]] <- o$call
        if (o$call$status != "ok") ss_log(sprintf("%s %s rep %d: %s", m, t, r, o$call$status), level = "NOTE")
    }
    list(results = data.table::rbindlist(res), calls = data.table::rbindlist(calls))
}
