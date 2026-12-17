#!/usr/bin/env Rscript
# ============================================================================
# simstudy/chain/run_meta.R: the meta layer of one dataset (cell x block)
# ============================================================================
#   Rscript simstudy/chain/run_meta.R --run_dir <run> --cell_id c00012 --block 3
# Reads the stratum-level and mega rows the analyse tasks of this block wrote (<group>.results.tsv.gz) and, for every
# stratified method found there, every trait and every replicate, runs the meta methods of lib/registry.tsv
# (method_group "meta") through ss_run_method():
#   needs = strat        upstream = the method's stratum rows                     (meta.fe, meta.re2, meta.mrmega)
#   needs = strat+mega   upstream = list(strat = , mega = the rows of the same method's pooled analysis)   (meta.megare2)
# The pooled partner of "<x>.strat<...>" is "<x>.mega<...>" (eng.strat.melded -> eng.mega.melded, cmp.regenie.strat ->
# cmp.regenie.mega). Rows are recorded as <meta id>@<upstream id>. Writes meta.results.tsv.gz and meta.calls.tsv in the
# block's results folder, then the done marker (with the fingerprint of the result files it read: chain_lib.R
# ch_meta_upstream_fp, so a result file written again later makes this task pending).
# Nothing is dropped silently: an upstream call that produced no rows (not applicable, not installed, failed) gives ONE
# row per meta method with status not_applicable / not_installed (passed on) or failed:upstream_<...>; a missing pooled
# partner gives failed:no_mega_partner. A method group whose result file is missing is an error unless --allow_missing.
# With keep_data = no the block's haplotype files are deleted here once every analyse task of the block is done.
# ============================================================================
SS_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "chain", "chain_lib.R"))
suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(
    make_option("--run_dir", type = "character", help = "the run directory"),
    make_option("--cell_id", type = "character", help = "cell id, e.g. c00012"),
    make_option("--block", type = "integer", help = "replicate block"),
    make_option("--allow_missing", action = "store_true", default = FALSE, help = "go on when a method group's result file is missing (recorded in the log and the calls table)"),
    make_option("--sweeps", action = "store_true", default = FALSE, help = "also meta-analyse the rule-cutoff sweep rows (<id>#<tag>) [no]"),
    make_option("--threads", type = "integer", default = as.integer(Sys.getenv("SS_THREADS", "1")), help = "threads a method may use [SS_THREADS, else 1]"),
    make_option("--force", action = "store_true", default = FALSE, help = "run even when the task is already done")),
    "Run the meta-analysis layer on the stratum-level rows of one dataset (see the header of this file).", required = c("run_dir", "cell_id", "block"))
run <- opt$run_dir; cfg <- ch_config(run); key <- ss_task_key(opt$cell_id, opt$block)
tasks <- ch_tasks(run, "meta"); row <- tasks[tasks$task_key == key]
if (nrow(row) != 1L) ss_stop("task ", key, " is not in ", file.path(run, "tasks", "meta.tsv"))
if (!opt$force && ch_task_done(run, "meta", key, row$input_hash)) { ss_log(key, ": already done"); quit(status = 0) }
reg <- ss_registry(); rdir <- ss_results_dir(run, opt$cell_id, opt$block)
groups <- ch_csv(cfg$method_groups)
an <- ch_tasks(run, "analyse"); an <- an[an$block_row == row$block_row]
an_done <- ch_tasks_done(run, "analyse", an)
if (!all(an_done) && !opt$allow_missing) ss_stop("meta ", key, ": the analyse task(s) ", paste(an$task_key[!an_done], collapse = ", "), " are not done (use --allow_missing to go on without them)")
if (!all(an_done)) ss_warn("meta ", key, ": going on WITHOUT ", paste(an$task_key[!an_done], collapse = ", "))

# the fingerprint of the result files read below, taken BEFORE reading them: a file written again while this task runs
# then leaves a marker that no longer matches, and --resume runs the meta task again
upstream_fp <- ch_meta_upstream_fp(run, key, groups)
# the upstream rows: stratum and mega analyses of mode A, from every group that is there
up <- rbindlist(lapply(an$method_group[an_done], function(g) { d <- ss_read_results(file.path(rdir, paste0(g, ".results.tsv.gz"))); d[d$analysis %in% c("stratum", "mega")] }))
if (!opt$sweeps) up <- up[!grepl("#", up$method_id, fixed = TRUE)]
meta_ids <- reg$method_id[reg$method_group == "meta" & reg$needs != ""]
msel <- cfg$methods; if (!is.null(msel) && !is.na(msel) && nzchar(msel)) { keep <- Reduce(`|`, lapply(ch_csv(msel), function(p) grepl(paste0("^(", p, ")$"), meta_ids))); if (any(keep)) meta_ids <- meta_ids[keep] }
ddir <- ss_data_dir(run, opt$cell_id, opt$block)
# the dataset's small tables are enough for the meta layer (no haplotypes are read), so a released dataset still opens
ds <- ss_open_dataset(ddir)
res <- list(); calls <- list()
status_only <- function(id, up_id, trait, rep, mode, analysis, status) {
    keys <- list(cell_id = ds$cell_id, block = ds$block, rep = as.integer(rep), method_id = paste0(id, "@", up_id), trait = trait, mode = mode, analysis = analysis, runtime_sec = 0)
    list(results = ss_status_rows(status, keys),
         call = data.table(cell_id = ds$cell_id, block = ds$block, rep = as.integer(rep), method_id = keys$method_id, trait = trait, mode = mode, analysis = analysis, status = status,
                           n_rows = 0L, n_ok = 0L, runtime_sec = 0, seed = NA_integer_, started = format(Sys.time(), "%F %T"), node = Sys.info()[["nodename"]]))
}
if (nrow(up)) {
    strat <- up[up$analysis == "stratum"]; mega <- up[up$analysis == "mega"]
    data.table::setkeyv(mega, c("method_id", "trait", "rep"))
    parts <- split(strat, by = c("method_id", "trait", "rep"), keep.by = TRUE)
    ss_log(sprintf("meta %s: %d stratified method x trait x replicate set(s), %d meta method(s)", key, length(parts), length(meta_ids)))
    for (p in parts) {
        up_id <- p$method_id[1]; tr <- p$trait[1]; r <- p$rep[1]
        up_ok <- any(p$variant_id != "*")
        partner <- sub("\\.strat", ".mega", up_id)
        mg <- if (partner != up_id) mega[list(partner, tr, r), nomatch = NULL] else mega[0]
        for (id in meta_ids) {
            mrow <- reg[which(reg[["method_id"]] == id)]
            o <- if (!up_ok) { s <- p$status[1]; status_only(id, up_id, tr, r, mrow$mode, mrow$analysis, if (s %in% c(SS_STATUS_NA, SS_STATUS_NOT_INSTALLED)) s else ss_failed(paste0("upstream_", s))) }
                 else if (mrow$needs == "strat+mega" && (!nrow(mg) || all(mg$variant_id == "*")))
                     status_only(id, up_id, tr, r, mrow$mode, mrow$analysis, if (!nrow(mg)) ss_failed("no_mega_partner") else if (mg$status[1] %in% c(SS_STATUS_NA, SS_STATUS_NOT_INSTALLED)) mg$status[1] else ss_failed(paste0("upstream_mega_", mg$status[1])))
                 else ss_run_method(id, ds, tr, r, list(threads = opt$threads), upstream = if (mrow$needs == "strat") p else list(strat = p, mega = mg), registry = reg)
            res[[length(res) + 1L]] <- o$results; calls[[length(calls) + 1L]] <- o$call
        }
    }
}
if (!length(res)) {            # no stratified method ran in this block: say so in one row per meta method instead of writing nothing
    ss_warn("meta ", key, ": no stratum-level rows upstream")
    for (id in meta_ids) for (tr in intersect(ch_csv(cfg$traits), ds$traits)) { mrow <- reg[which(reg[["method_id"]] == id)]
        o <- status_only(id, "none", tr, 1L, mrow$mode, mrow$analysis, ss_failed("no_upstream_stratum_rows")); res[[length(res) + 1L]] <- o$results; calls[[length(calls) + 1L]] <- o$call }
}
res <- rbindlist(res); calls <- rbindlist(calls); data.table::setcolorder(calls, SS_CALL_COLS)
out_res <- file.path(rdir, "meta.results.tsv.gz"); out_calls <- file.path(rdir, "meta.calls.tsv")
ss_write_results(res, out_res, ds); ss_fwrite(calls, out_calls)
tab <- table(sub(":.*$", "", calls$status))
ss_log(sprintf("meta %s: %d calls (%s), %d rows -> %s", key, nrow(calls), paste(names(tab), tab, sep = " ", collapse = ", "), nrow(res), out_res))
ss_mark_done(run, "meta", key, c(out_res, out_calls), list(input_hash = row$input_hash, upstream_fp = upstream_fp, n_calls = nrow(calls), n_ok = sum(calls$status == "ok"), groups_missing = paste(an$method_group[!an_done], collapse = ",")))

# the engine's disk null-model cache of this block is not needed once every analyse task is done
nc <- ch_null_cache_dir(run, opt$cell_id, opt$block)
if (all(an_done) && dir.exists(nc) && identical(normalizePath(dirname(dirname(nc))), normalizePath(file.path(run, "cache")))) {
    f <- list.files(nc, full.names = TRUE, all.files = TRUE, no.. = TRUE)
    if (all(grepl("^engnull_[0-9a-f]+\\.rds(\\.[0-9]+\\.tmp)?$", basename(f)))) {
        bytes <- sum(file.size(f)); unlink(f)
        # the empty block folder, then the cell folder once no other block uses it (file.remove = rmdir: an empty folder only)
        for (d in c(nc, dirname(nc))) if (!length(list.files(d, all.files = TRUE, no.. = TRUE))) suppressWarnings(file.remove(d))
        ss_log(sprintf("removed the engine null cache of %s (%d file(s), %s)", key, length(f), format(structure(bytes, class = "object_size"), units = "auto")))
    } else ss_log("WARN  the engine null cache of ", key, " holds other files; left in place: ", nc)
}

# keep_data = no: release the haplotype files of a block whose every analysis is done (the dataset can be simulated again)
if (cfg$keep_data == "no" && all(an_done)) {
    hap <- file.path(ddir, c("hap_true.bin", "hap_obs.bin", "hapdose_obs.bin")); hap <- hap[file.exists(hap)]
    sim <- ch_tasks(run, "simulate"); srow <- sim[sim$task_key == key]
    if (length(hap) && nrow(srow) == 1L && normalizePath(dirname(hap[1])) == normalizePath(ddir)) {
        bytes <- sum(file.size(hap)); unlink(hap)
        ss_write_kv(list(task_key = key, input_hash = srow$input_hash, released = format(Sys.time(), "%F %T"), bytes = bytes, files = paste(basename(hap), collapse = ",")), ch_released_path(run, key))
        ss_log(sprintf("released %s of haplotype files of %s (keep_data = no)", format(structure(bytes, class = "object_size"), units = "auto"), key))
    }
}
