# simstudy/lib/util.R: logging, argument parsing, atomic writes, seeds, tool lookup, done markers

# --- logging: one line to stderr, "[time] LEVEL message" ---------------------------------------------------------------
ss_log <- function(..., level = "INFO") {
    message(sprintf("[%s] %-5s %s", format(Sys.time(), "%F %T"), level, paste0(..., collapse = "")))
    invisible(NULL)
}
ss_warn <- function(...) ss_log(..., level = "WARN")
# ss_stop: the one way a script fails: message on stderr, non-zero exit (interactive: an error)
ss_stop <- function(...) { msg <- paste0(..., collapse = ""); ss_log(msg, level = "ERROR"); stop(msg, call. = FALSE) }

# --- arguments ------------------------------------------------------------------------------------------------------------
# Convention (INTERFACES.md section 0): long options with underscores (--run_dir), every script answers --help, an
# unknown option or a stray positional argument is an error, a missing required option is an error naming it.
# The same names are the arguments of the R functions, so a script is a thin wrapper around a function.
#   opt <- ss_parse_args(list(make_option("--run_dir", type = "character", help = "...")), "what the script does",
#                        required = "run_dir")
ss_parse_args <- function(option_list, description, required = character(0), args = commandArgs(TRUE)) {
    if (!requireNamespace("optparse", quietly = TRUE)) ss_stop("the R package optparse is needed for the command line")
    p <- optparse::OptionParser(option_list = option_list, description = paste0("\n", description))
    r <- tryCatch(optparse::parse_args(p, args = args, positional_arguments = TRUE),
                  error = function(e) ss_stop("bad command line: ", conditionMessage(e), " (see --help)"))
    if (length(r$args)) ss_stop("unexpected argument(s): ", paste(r$args, collapse = " "), " (see --help)")
    miss <- required[vapply(required, function(k) is.null(r$options[[k]]) || is.na(r$options[[k]]), NA)]
    if (length(miss)) ss_stop("missing required option(s): ", paste0("--", miss, collapse = ", "), " (see --help)")
    r$options
}
# "a=1;b=x" -> list(a = "1", b = "x") (the registry's args column; values stay character unless numeric-looking)
ss_kv <- function(s) {
    if (is.null(s) || is.na(s) || !nzchar(s)) return(list())
    kv <- strsplit(strsplit(s, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
    bad <- vapply(kv, length, 1L) != 2
    if (any(bad)) ss_stop("not key=value;key=value: '", s, "'")
    out <- lapply(kv, function(x) { v <- x[2]; n <- suppressWarnings(as.numeric(v)); if (!is.na(n) && grepl("^[-+0-9.eE]+$", v)) n else v })
    setNames(out, vapply(kv, `[`, "", 1))
}

# --- files ----------------------------------------------------------------------------------------------------------------
# Every output is written under a temporary name and renamed: a killed task leaves no half-written file that a later
# "is it done?" check would take for a whole one (as tests/sim/sim_tte_grid.R save_atomic()).
ss_atomic <- function(path, writer) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    ext <- regmatches(basename(path), regexpr("(\\.[A-Za-z0-9]+){1,2}$", basename(path)))
    tmp <- file.path(dirname(path), sprintf(".tmp%d.%s%s", Sys.getpid(), sub("\\..*$", "", basename(path)), if (length(ext)) ext else ""))
    on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
    writer(tmp)
    if (!file.exists(tmp)) ss_stop("ss_atomic: the writer wrote nothing for ", path)
    if (!file.rename(tmp, path)) ss_stop("could not rename ", tmp, " to ", path)
    invisible(path)
}
ss_fwrite <- function(dt, path, ...) ss_atomic(path, function(tmp) data.table::fwrite(dt, tmp, sep = "\t", quote = FALSE, na = "NA", ...))
ss_fread <- function(path, ...) {
    if (!file.exists(path)) ss_stop("missing file: ", path)
    data.table::fread(path, sep = "\t", header = TRUE, na.strings = "NA", quote = "", ...)
}
# key / value files (dataset.meta.tsv, config.tsv, record/run.tsv): two columns, key and value
# (data.table() has an argument called key, so a column of that name is made through .ss_kv_table())
.ss_kv_table <- function(keys, values) data.table::setnames(data.table::data.table(k = as.character(keys), value = as.character(values)), "k", "key")
ss_write_kv <- function(x, path) ss_fwrite(.ss_kv_table(names(x), vapply(x, function(v) paste(format(v, digits = 15, trim = TRUE), collapse = ","), "")), path)
ss_read_kv <- function(path) { d <- ss_fread(path, colClasses = "character"); as.list(setNames(d$value, d$key)) }

# --- seeds ----------------------------------------------------------------------------------------------------------------
# One integer seed per (run seed, cell number, block, stream); every random draw of the study starts from one of them.
# cell_index = the row number of the cell in grid.tsv (1-based). Streams: 1 samples + genotypes, 2 phenotypes,
# 3 analysis methods that draw (add 1000 * rep for a per-replicate stream), 4+ free.
ss_seed <- function(base, cell_index, block, stream = 1L) {
    x <- (as.numeric(base) %% 2147483647 + as.numeric(cell_index) * 1000003 + as.numeric(block) * 10007 + as.numeric(stream) * 101) %% 2147483647
    as.integer(x)
}

# --- software ---------------------------------------------------------------------------------------------------------------
# ss_find_tool("regenie"): the program's path, or NA. Looked up as the environment variable SS_TOOL_<NAME> (upper case,
# non-alphanumerics as _), then on PATH. Never guesses a site path. ss_has_pkg("GENESIS"): an R package.
ss_find_tool <- function(name) {
    v <- Sys.getenv(paste0("SS_TOOL_", toupper(gsub("[^A-Za-z0-9]", "_", name))), "")
    if (nzchar(v)) return(if (file.exists(v)) normalizePath(v) else NA_character_)
    p <- Sys.which(name)[[1]]
    if (nzchar(p)) p else NA_character_
}
ss_has_pkg <- function(pkg) requireNamespace(pkg, quietly = TRUE)
# requirement string of the registry: "R:GENESIS,bin:regenie" -> character(0) when all present, else the missing ones
ss_missing_requirements <- function(req) {
    if (is.null(req) || is.na(req) || !nzchar(req)) return(character(0))
    r <- strsplit(req, ",", fixed = TRUE)[[1]]
    ok <- vapply(r, function(x) { kind <- sub(":.*$", "", x); what <- sub("^[^:]*:", "", x)
        if (kind == "R") ss_has_pkg(what) else if (kind == "bin") !is.na(ss_find_tool(what)) else ss_stop("registry: requirement '", x, "' is neither R:<package> nor bin:<program>") }, NA)
    r[!ok]
}
ss_software_table <- function(req_all) {
    r <- unique(unlist(strsplit(req_all[!is.na(req_all) & nzchar(req_all)], ",", fixed = TRUE)))
    rbindlist(lapply(sort(r), function(x) { kind <- sub(":.*$", "", x); what <- sub("^[^:]*:", "", x)
        if (kind == "R") data.table(kind, name = what, status = if (ss_has_pkg(what)) "installed" else "not_installed",
                                    version = if (ss_has_pkg(what)) as.character(utils::packageVersion(what)) else NA_character_, path = NA_character_)
        else { p <- ss_find_tool(what); data.table(kind, name = what, status = if (is.na(p)) "not_installed" else "installed", version = NA_character_, path = p) } }))
}

# --- checkpoints ------------------------------------------------------------------------------------------------------------
# <run>/done/<stage>/<task_key>.done is written LAST by a task, atomically, and lists the files the task produced with
# their sizes. A task whose marker exists and whose files are all there with those sizes is not run again.
ss_done_path <- function(run_dir, stage, task_key) file.path(run_dir, "done", stage, paste0(task_key, ".done"))
ss_mark_done <- function(run_dir, stage, task_key, files, info = list()) {
    files <- normalizePath(files, mustWork = TRUE)
    rel <- sub(paste0("^", gsub("([.\\\\+*?^$()|\\[\\]{}])", "\\\\\\1", normalizePath(run_dir), perl = TRUE), "/?"), "", files)
    d <- .ss_kv_table(c("stage", "task_key", "finished", names(info), paste0("file:", rel)),
                      c(stage, task_key, format(Sys.time(), "%F %T"), vapply(info, function(v) as.character(v)[1], ""), as.character(file.size(files))))
    ss_fwrite(d, ss_done_path(run_dir, stage, task_key))
}
ss_is_done <- function(run_dir, stage, task_key) {
    f <- ss_done_path(run_dir, stage, task_key)
    if (!file.exists(f)) return(FALSE)
    d <- tryCatch(ss_fread(f, colClasses = "character"), error = function(e) NULL)
    if (is.null(d)) return(FALSE)
    fl <- d[grepl("^file:", key)]
    all(file.exists(file.path(run_dir, sub("^file:", "", fl$key)))) && all(file.size(file.path(run_dir, sub("^file:", "", fl$key))) == as.numeric(fl$value))
}
# task keys and paths (INTERFACES.md section 5): cell "c00012", block 3 -> "c00012.b003"; with a method group "c00012.b003.engine_B"
ss_block_tag <- function(block) sprintf("b%03d", as.integer(block))
ss_task_key <- function(cell_id, block, method_group = NULL) paste(c(cell_id, ss_block_tag(block), method_group), collapse = ".")
ss_data_dir <- function(run_dir, cell_id, block) file.path(run_dir, "data", cell_id, ss_block_tag(block))
ss_results_dir <- function(run_dir, cell_id, block) file.path(run_dir, "results", cell_id, ss_block_tag(block))
