#!/usr/bin/env Rscript
# ============================================================================
# simstudy/chain/run_analyse.R: one analyse task = one dataset (cell x block) x one method group
# ============================================================================
#   Rscript simstudy/chain/run_analyse.R --run_dir <run> --cell_id c00012 --block 3 --method_group engine_B
# Opens the dataset ONCE and runs every method of the group (lib/registry.tsv, column method_group) on every trait and
# replicate through the one runner ss_run_method(); on the cells whose design is listed in the run's "sweeps" setting it
# also runs the rule-cutoff sweeps of lib/sweeps.tsv (recorded as <method>#<tag>). Writes
#   <run>/results/<cell>/b<BBB>/<group>.results.tsv.gz    the long result table (INTERFACES.md section 3.2)
#   <run>/results/<cell>/b<BBB>/<group>.calls.tsv         one row per method call, the calls that produced no rows too
# and, last, the done marker. A method that is not applicable, not installed, not implemented or that fails is ONE row
# with that status, never a missing row; this script fails only when the dataset or the run directory is broken.
# Rows are written method call by method call (memory stays at one call's rows), then compressed and renamed.
# The methods, traits and sweeps come from <run>/config.tsv; --methods / --traits / --reps narrow them for a test by
# hand (the done marker is then NOT written: the output is not the task's full output).
# ============================================================================
SS_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "chain", "chain_lib.R"))
suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(
    make_option("--run_dir", type = "character", help = "the run directory"),
    make_option("--cell_id", type = "character", help = "cell id, e.g. c00012"),
    make_option("--block", type = "integer", help = "replicate block, 1..n_blocks"),
    make_option("--method_group", type = "character", help = paste(CH_ANALYSE_GROUPS, collapse = " | ")),
    make_option("--methods", type = "character", default = NA, help = "only these method ids (comma-separated, regular expressions allowed) [the run's setting]"),
    make_option("--traits", type = "character", default = NA, help = "only these traits [the run's setting]"),
    make_option("--reps", type = "character", default = NA, help = "only these replicates, e.g. 1,2 [all]"),
    make_option("--threads", type = "integer", default = as.integer(Sys.getenv("SS_THREADS", "1")), help = "threads a method may use (args$threads) [SS_THREADS, else 1]"),
    make_option("--force", action = "store_true", default = FALSE, help = "run even when the task is already done")),
    "Run every method of one method group on one simulated dataset and write the result table (see the header of this file).",
    required = c("run_dir", "cell_id", "block", "method_group"))
run <- opt$run_dir; cfg <- ch_config(run)
if (!opt$method_group %in% CH_ANALYSE_GROUPS) ss_stop("--method_group must be one of ", paste(CH_ANALYSE_GROUPS, collapse = ", "))
key <- ss_task_key(opt$cell_id, opt$block, opt$method_group)
tasks <- ch_tasks(run, "analyse"); row <- tasks[tasks$task_key == key]
if (nrow(row) != 1L) ss_stop("task ", key, " is not in ", file.path(run, "tasks", "analyse.tsv"))
partial <- !is.na(opt$methods) || !is.na(opt$traits) || !is.na(opt$reps)
if (!opt$force && !partial && ch_task_done(run, "analyse", key, row$input_hash)) { ss_log(key, ": already done"); quit(status = 0) }

ddir <- ss_data_dir(run, opt$cell_id, opt$block)
if (!file.exists(file.path(ddir, "_DONE"))) ss_stop("the dataset of ", key, " is not there (", ddir, "/_DONE): the simulate task did not finish",
                                                    if (file.exists(ch_released_path(run, ss_task_key(opt$cell_id, opt$block)))) "; its haplotype files were released (keep_data = no): run the simulate stage again" else "")
ds <- ss_open_dataset(ddir)
# engine groups: the disk null-model cache of this dataset, shared with the other engine group (chain_lib.R ch_null_cache_dir)
if (opt$method_group %in% c("engine_A", "engine_B")) {
    nc <- ch_null_cache_setting(run, opt$cell_id, opt$block)
    if (nzchar(nc)) dir.create(nc, recursive = TRUE, showWarnings = FALSE)
    Sys.setenv(SS_ENGINE_CACHE_DIR = nc); ss_log(key, ": engine null cache ", if (nzchar(nc)) nc else "in memory only")
}
reg <- ss_registry(); ..g <- opt$method_group
ids <- reg$method_id[reg$method_group == ..g & reg$needs == ""]
msel <- if (!is.na(opt$methods)) opt$methods else cfg$methods
if (!is.null(msel) && !is.na(msel) && nzchar(msel)) ids <- ids[Reduce(`|`, lapply(ch_csv(msel), function(p) grepl(paste0("^(", p, ")$"), ids)))]
traits <- ch_csv(if (!is.na(opt$traits)) opt$traits else cfg$traits)
bad <- setdiff(traits, names(SS_TRAITS)); if (length(bad)) ss_stop("unknown trait(s): ", paste(bad, collapse = ", "))
traits <- intersect(traits, ds$traits)
reps <- if (!is.na(opt$reps)) as.integer(ch_csv(opt$reps)) else seq_len(ds$reps)
if (anyNA(reps) || any(reps < 1 | reps > ds$reps)) ss_stop("--reps must be in 1..", ds$reps)
grid <- ss_read_grid(file.path(run, "grid.tsv")); cell <- grid[grid$cell_id == opt$cell_id]
sweeps <- if (nrow(cell) == 1L && cell$design %in% setdiff(ch_csv(cfg$sweeps), "none")) ss_sweeps() else NULL

rdir <- ss_results_dir(run, opt$cell_id, opt$block); dir.create(rdir, recursive = TRUE, showWarnings = FALSE)
out_res <- file.path(rdir, paste0(opt$method_group, ".results.tsv.gz")); out_calls <- file.path(rdir, paste0(opt$method_group, ".calls.tsv"))
tmp_res <- file.path(rdir, sprintf(".tmp%d.%s.results.tsv", Sys.getpid(), opt$method_group)); unlink(tmp_res)
# on.exit() does nothing at the top level of an Rscript, so the temporary files are removed by an exit finalizer
# (runs at the end of the R process, after an error stop too)
.ss_cleanup <- new.env(); .ss_cleanup$paths <- c(tmp_res, paste0(tmp_res, ".gz"))
reg.finalizer(.ss_cleanup, function(e) unlink(e$paths, recursive = TRUE), onexit = TRUE)
scratch <- file.path(Sys.getenv("TMPDIR", tempdir()), sprintf("ss_%s_%d", key, Sys.getpid())); dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
.ss_cleanup$paths <- c(.ss_cleanup$paths, scratch)
args <- list(threads = opt$threads)
if (grepl("^cmp_", opt$method_group)) args$cache_dir <- file.path(scratch, "cmp_cache")   # the comparators' converted inputs, once per dataset

ss_log(sprintf("%s: %d method(s) x %d trait(s) x %d replicate(s)%s; dataset n %d, K %d, %d tested variants; threads %d", key, length(ids), length(traits), length(reps),
               if (!is.null(sweeps)) sprintf(" + %d sweep setting(s)", nrow(sweeps)) else "", ds$n, ds$K, length(ds$idx$null) + length(ds$idx$causal), opt$threads))
calls <- list(); n_rows <- 0L; first <- TRUE
emit <- function(o) {
    data.table::fwrite(o$results, tmp_res, sep = "\t", quote = FALSE, na = "NA", append = !first, col.names = first); first <<- FALSE
    n_rows <<- n_rows + nrow(o$results); calls[[length(calls) + 1L]] <<- o$call
}
for (m in ids) {
    t0 <- proc.time()[["elapsed"]]
    for (tr in traits) for (r in reps) emit(ss_run_method(m, ds, tr, r, args, registry = reg))
    if (!is.null(sweeps)) for (i in seq_len(nrow(sweeps))) if (grepl(sweeps$methods[i], m))
        for (tr in traits) for (r in reps) emit(ss_run_method(m, ds, tr, r, utils::modifyList(args, ss_kv(sweeps$args[i])), registry = reg, tag = sweeps$tag[i]))
    ss_log(sprintf("  %-22s %.1f s", m, proc.time()[["elapsed"]] - t0))
}
calls <- if (length(calls)) data.table::rbindlist(calls) else ss_stop("no method of group ", opt$method_group, " was selected (", key, "): nothing to run")
data.table::setcolorder(calls, SS_CALL_COLS)

# compress, check what was written against the contract (the header and a sample of rows), rename
gz <- paste0(tmp_res, ".gz")
if (nzchar(Sys.which("gzip"))) { if (system2("gzip", c("-f", shQuote(tmp_res))) != 0L) ss_stop("gzip failed on ", tmp_res) } else {
    con_in <- file(tmp_res, "rb"); con_out <- gzfile(gz, "wb")
    while (length(buf <- readBin(con_in, "raw", 16e6))) writeBin(buf, con_out)
    close(con_in); close(con_out); unlink(tmp_res)
}
head_rows <- data.table::fread(gz, sep = "\t", header = TRUE, na.strings = "NA", quote = "", colClasses = SS_RESULT_COLS, nrows = 20000L)
if (!identical(names(head_rows), names(SS_RESULT_COLS))) ss_stop("the result table of ", key, " does not have the contract's columns")
prob <- ss_validate_results(head_rows, ds, reg)
if (length(prob)) ss_stop("the result table of ", key, " breaks the contract:\n  ", paste(prob, collapse = "\n  "))
if (!file.rename(gz, out_res)) ss_stop("could not rename ", gz, " to ", out_res)
ss_fwrite(calls, out_calls)
tab <- table(sub(":.*$", "", calls$status))
ss_log(sprintf("%s: %d calls (%s), %d rows -> %s", key, nrow(calls), paste(names(tab), tab, sep = " ", collapse = ", "), n_rows, out_res))
if (partial) ss_log("a narrowed run (--methods / --traits / --reps): no done marker written", level = "NOTE") else
    ss_mark_done(run, "analyse", key, c(out_res, out_calls), list(input_hash = row$input_hash, n_calls = nrow(calls), n_ok = sum(calls$status == "ok"), n_rows = n_rows))
