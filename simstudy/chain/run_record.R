#!/usr/bin/env Rscript
# ============================================================================
# simstudy/chain/run_record.R: the run record, the checkpoints and the status of a run
# ============================================================================
#   --action begin    --run_dir R --stage S --task N      before a task: exit 3 when it is already done (nothing to run),
#                                                         else write record/tasks/<stage>/<task_key>.tsv (state running), exit 0
#   --action finish   --run_dir R --stage S --task N --exit RC --started EPOCH [--time_file F] [--env E]
#                                                         after a task: the final record (wall, CPU, peak memory, exit) and,
#                                                         for the stages whose program does not write it, the done marker
#   --action status   --run_dir R [--live_jobs a,b]       counts per stage: done / running / failed / pending, CPU-hours left
#   --action collect  --run_dir R                         record/failures.tsv, record/timing.tsv, record/status.tsv; the
#                                                         contract check of grid and summary tables. Exit 0 even with failures
#                                                         (it is the job that reports them); exit 1 only if it cannot run
#   --action software --run_dir R --tag T                 record/software.<T>.tsv: what THIS environment has installed
# Task states: done (valid marker with the task's input hash); running (a record that says so, and its job is still in
# --live_jobs or, without Slurm, its process is alive on this host); failed (a record with a non-zero exit, or a running
# record whose job or process is gone); pending (anything else).
# ============================================================================
SS_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "chain", "chain_lib.R"))
suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(
    make_option("--action", type = "character", help = "begin | finish | status | collect | software"),
    make_option("--run_dir", type = "character", help = "the run directory"),
    make_option("--stage", type = "character", default = NA, help = paste(CH_STAGES, collapse = " | ")),
    make_option("--task", type = "integer", default = NA, help = "task number (row of tasks/<stage>.tsv)"),
    make_option("--exit", type = "integer", default = NA, help = "finish: the exit status of the task's program"),
    make_option("--started", type = "double", default = NA, help = "finish: start time, seconds since 1970"),
    make_option("--time_file", type = "character", default = "", help = "finish: the output of /usr/bin/time -v (or of chain/rusage.py)"),
    make_option("--env", type = "character", default = "", help = "begin / finish: the environment the task ran in (recorded)"),
    make_option("--live_jobs", type = "character", default = NA, help = "status / collect: Slurm job ids still queued or running (comma-separated; empty = none; leave out when there is no Slurm)"),
    make_option("--tag", type = "character", default = "job", help = "software: name of the table [%default]")),
    "Run record, checkpoints and status of a simulation-study run (see the header of this file).", required = c("action", "run_dir"))
run <- opt$run_dir
rec_path <- function(stage, key) file.path(run, "record", "tasks", stage, paste0(key, ".tsv"))
need_task <- function() { if (is.na(opt$stage) || is.na(opt$task)) ss_stop("--action ", opt$action, " needs --stage and --task"); if (!opt$stage %in% CH_STAGES) ss_stop("unknown stage '", opt$stage, "'") }
slurm_id <- function() { a <- Sys.getenv("SLURM_ARRAY_JOB_ID", ""); if (nzchar(a)) a else Sys.getenv("SLURM_JOB_ID", "") }
grid_row <- function(cell_id) { g <- ss_read_grid(file.path(run, "grid.tsv")); i <- match(cell_id, g$cell_id); if (is.na(i)) ss_stop("cell ", cell_id, " is not in grid.tsv"); list(g = g[i], index = i) }

# what each stage must have produced: the done marker lists these files (analyse and meta write their own marker)
stage_files <- function(stage, row) {
    switch(stage,
        simulate = { d <- ss_data_dir(run, row$cell_id, row$block)
            if (!file.exists(file.path(d, "_DONE"))) ss_stop("the simulator ended without ", file.path(d, "_DONE"), " (simulate_block.R --out_dir is the dataset folder, INTERFACES.md section 1)")
            list.files(d, full.names = TRUE, all.files = TRUE, no.. = TRUE) },
        smoke = file.path(run, "record", "smoke.tsv"),
        summarise = { f <- file.path(run, "summary", paste0(names(SS_SUMMARY_SPECS), ".tsv")); miss <- f[!file.exists(f)]
            if (length(miss)) ss_stop("report/summarise.R ended without ", paste(basename(miss), collapse = ", "), " in ", file.path(run, "summary")); f },
        report = { f <- file.path(run, "report", "REPORT.md"); if (!file.exists(f)) ss_stop("report/report.R ended without ", f); f },
        collect = file.path(run, "record", "status.tsv"),
        ss_stop("stage_files: ", stage))
}
parse_time_file <- function(f) {
    out <- list(max_rss_kb = NA_real_, cpu_sec = NA_real_)
    if (!nzchar(f) || !file.exists(f)) return(out)
    x <- readLines(f, warn = FALSE)
    g <- function(pat) { l <- grep(pat, x, value = TRUE); if (length(l)) suppressWarnings(as.numeric(sub(".*: *", "", l[length(l)]))) else NA_real_ }
    out$max_rss_kb <- g("Maximum resident set size"); out$cpu_sec <- sum(g("User time \\(seconds\\)"), g("System time \\(seconds\\)"))
    out
}
read_rec <- function(f) if (!file.exists(f)) NULL else tryCatch(ss_read_kv(f), error = function(e) NULL)

# ---- states of every task of a stage -------------------------------------------------------------------------------------
stage_states <- function(stage, live) {
    t <- ch_tasks(run, stage); done <- ch_tasks_done(run, stage, t)
    cfg <- ch_config(run)
    if (stage == "simulate" && cfg$keep_data == "no") for (i in which(!done)) if (ch_simulate_released_ok(run, t[i])) done[i] <- TRUE
    state <- ifelse(done, "done", "pending"); exit <- rep(NA_integer_, nrow(t)); job <- rep(NA_character_, nrow(t)); wall <- rep(NA_real_, nrow(t))
    for (i in which(!done)) {
        r <- read_rec(rec_path(stage, t$task_key[i])); if (is.null(r)) next
        job[i] <- r$job_id %||% NA_character_; wall[i] <- suppressWarnings(as.numeric(r$wall_sec %||% NA))
        if (identical(r$state, "running")) {
            alive <- if (!is.null(live) && nzchar(job[i]) && !is.na(job[i])) job[i] %in% live
                     else if (identical(r$node, Sys.info()[["nodename"]]) && !is.null(r$pid)) file.exists(file.path("/proc", r$pid))
                     else NA
            state[i] <- if (isTRUE(alive)) "running" else if (is.na(alive)) "running" else "failed"; if (state[i] == "failed") exit[i] <- NA_integer_
        } else { exit[i] <- suppressWarnings(as.integer(r$exit %||% NA)); state[i] <- if (!is.na(exit[i]) && exit[i] == 0L) "pending" else "failed" }
    }
    cbind(t, state = state, exit = exit, job_id = job, wall_sec = wall)
}
live_jobs <- function() if (is.na(opt$live_jobs)) NULL else ch_csv(opt$live_jobs)
status_table <- function() {
    live <- live_jobs()
    rbindlist(lapply(CH_STAGES, function(st) { s <- stage_states(st, live)
        data.table(stage = st, tasks = nrow(s), done = sum(s$state == "done"), running = sum(s$state == "running"), failed = sum(s$state == "failed"), pending = sum(s$state == "pending"),
                   cpu_hours_left = round(sum(s$est_sec[s$state != "done"] * s$cpus[s$state != "done"]) / 3600, 2)) }))
}

# ------------------------------------------------------------------------------------------------------------------------
if (opt$action == "begin") {
    need_task(); row <- ch_task_row(run, opt$stage, opt$task)
    rerun_always <- opt$stage %in% c("summarise", "report", "collect")
    if (!rerun_always) {
        done <- ch_task_done(run, opt$stage, row$task_key, row$input_hash)
        if (!done && opt$stage == "simulate" && ch_config(run)$keep_data == "no") done <- ch_simulate_released_ok(run, row)
        if (done) { ss_log(opt$stage, " ", row$task_key, ": already done, nothing to run"); quit(status = 3) }
    }
    seed <- if (!is.na(row$cell_id)) { gr <- grid_row(row$cell_id); ss_seed(gr$g$seed, gr$index, row$block, 1L) } else NA
    ss_write_kv(list(stage = opt$stage, task_key = row$task_key, task = row$task, state = "running", node = Sys.info()[["nodename"]], pid = Sys.getenv("SS_STAGE_PID", as.character(Sys.getpid())),
                     job_id = slurm_id(), array_task = Sys.getenv("SLURM_ARRAY_TASK_ID", ""), started = format(Sys.time(), "%F %T"), seed = seed, input_hash = row$input_hash,
                     cpus = Sys.getenv("SS_THREADS", "1"), env = opt$env, R_version = as.character(getRversion())), rec_path(opt$stage, row$task_key))
    quit(status = 0)
}

if (opt$action == "finish") {
    need_task(); if (is.na(opt$exit) || is.na(opt$started)) ss_stop("finish needs --exit and --started")
    row <- ch_task_row(run, opt$stage, opt$task); rc <- opt$exit; note <- ""
    if (rc == 0L && !opt$stage %in% c("analyse", "meta")) {
        m <- tryCatch({ ss_mark_done(run, opt$stage, row$task_key, stage_files(opt$stage, row), list(input_hash = row$input_hash)); "" }, error = function(e) conditionMessage(e))
        if (nzchar(m)) { rc <- 1L; note <- m }
    }
    if (rc == 0L && opt$stage %in% c("analyse", "meta") && !ch_task_done(run, opt$stage, row$task_key, row$input_hash)) { rc <- 1L; note <- "the program exited 0 but wrote no valid done marker" }
    old <- read_rec(rec_path(opt$stage, row$task_key)) %||% list()
    tf <- parse_time_file(opt$time_file); now <- as.numeric(Sys.time())
    rec <- utils::modifyList(old, list(stage = opt$stage, task_key = row$task_key, task = row$task, state = if (rc == 0L) "done" else "failed", ended = format(Sys.time(), "%F %T"),
                                       wall_sec = round(now - opt$started, 1), cpu_sec = tf$cpu_sec, max_rss_kb = tf$max_rss_kb, exit = rc, note = gsub("[\t\n]+", " ", note)))
    if (nzchar(opt$env)) rec$env <- opt$env
    ss_write_kv(rec, rec_path(opt$stage, row$task_key))
    if (nzchar(note)) ss_log(opt$stage, " ", row$task_key, ": ", note, level = "ERROR")
    quit(status = if (rc == 0L) 0L else 1L)
}

if (opt$action == "status") {
    s <- status_table()
    cat(sprintf("Run %s (%s, %s cells, %s datasets)\n", normalizePath(run), ch_config(run)$preset, ch_config(run)$cells, ch_config(run)$blocks))
    cat(sprintf("%-10s %7s %7s %8s %7s %8s %15s\n", "stage", "tasks", "done", "running", "failed", "pending", "CPU-hours left"))
    for (i in seq_len(nrow(s))) cat(sprintf("%-10s %7d %7d %8d %7d %8d %15.1f\n", s$stage[i], s$tasks[i], s$done[i], s$running[i], s$failed[i], s$pending[i], s$cpu_hours_left[i]))
    cat(sprintf("%-10s %7d %7d %8d %7d %8d %15.1f\n", "all", sum(s$tasks), sum(s$done), sum(s$running), sum(s$failed), sum(s$pending), sum(s$cpu_hours_left)))
    if (is.na(opt$live_jobs)) cat("(no Slurm queue was read: a task counts as running while its record says so and, on this host, its process is alive)\n")
    quit(status = 0)
}

if (opt$action == "collect") {
    live <- live_jobs(); g <- ss_read_grid(file.path(run, "grid.tsv"))
    st <- rbindlist(lapply(setdiff(CH_STAGES, "collect"), function(s) cbind(stage = s, stage_states(s, live))))
    # failures: everything that is not done, with what is known about why
    bad <- st[st$state != "done"]
    last_line <- function(stage, key) { f <- file.path(run, "logs", stage, paste0(key, ".err")); if (!file.exists(f)) return(NA_character_)
        x <- readLines(f, warn = FALSE); x <- x[nzchar(trimws(x))]
        y <- x[!grepl("^FAILED: stage .* exit [0-9]+ after|^Execution halted|^=====|^Calls: ", x)]; if (length(y)) x <- y   # the cause, not the wrapper's own last line
        if (!length(x)) "" else substr(gsub("\t", " ", x[length(x)]), 1, 300) }
    fail <- data.table(stage = bad$stage, task = bad$task, task_key = bad$task_key, cell_id = bad$cell_id, block = bad$block, method_group = bad$method_group, state = bad$state,
                       exit = bad$exit, job_id = bad$job_id,
                       reason = if (nrow(bad)) mapply(function(s, k, state) { r <- read_rec(rec_path(s, k))
                           if (!is.null(r) && !is.null(r$note) && nzchar(r$note) && r$note != "NA") r$note else if (state == "pending") "never started (a task it waits for failed, or it was not submitted)" else last_line(s, k) %||% NA_character_ },
                           bad$stage, bad$task_key, bad$state) else character(0),
                       log = if (nrow(bad)) file.path("logs", bad$stage, paste0(bad$task_key, ".err")) else character(0))
    ss_fwrite(fail, file.path(run, "record", "failures.tsv"))
    # timings of every task that has a record (what a later run's --timing reads)
    recs <- rbindlist(lapply(seq_len(nrow(st)), function(i) { r <- read_rec(rec_path(st$stage[i], st$task_key[i])); if (is.null(r) || is.null(r$exit)) return(NULL)
        data.table(stage = st$stage[i], method_group = st$method_group[i], task_key = st$task_key[i], cell_id = st$cell_id[i], block = st$block[i], cpus = suppressWarnings(as.integer(r$cpus %||% NA)),
                   wall_sec = suppressWarnings(as.numeric(r$wall_sec)), cpu_sec = suppressWarnings(as.numeric(r$cpu_sec %||% NA)), max_rss_kb = suppressWarnings(as.numeric(r$max_rss_kb %||% NA)),
                   exit = suppressWarnings(as.integer(r$exit)), node = r$node %||% NA_character_, env = r$env %||% NA_character_) }), fill = TRUE)
    if (nrow(recs)) {
        i <- match(recs$cell_id, g$cell_id)
        recs[, `:=`(n = g$n[i], k_anc = g$k_anc[i], m_all = g$m_null[i] + g$n_causal[i] + g$m_bg[i], m_tested = g$m_null[i] + g$n_causal[i], reps = g$reps_per_block[i])]
        data.table::setcolorder(recs, c(CH_TIMING_COLS, setdiff(names(recs), CH_TIMING_COLS)))
    } else recs <- data.table::as.data.table(setNames(replicate(length(CH_TIMING_COLS), character(0), simplify = FALSE), CH_TIMING_COLS))
    ss_fwrite(recs, file.path(run, "record", "timing.tsv"))
    # the contract check of the grid and the summary tables (results and datasets: contract_test.R --run_dir, by hand)
    ct <- file.path(SS_ROOT, "tests", "contract_test.R"); chk <- "not run"
    if (file.exists(ct)) { a <- c(ct, "--grid", file.path(run, "grid.tsv"), if (dir.exists(file.path(run, "summary"))) c("--summary_dir", file.path(run, "summary")))
        o <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(a), stdout = TRUE, stderr = TRUE)); writeLines(o, file.path(run, "record", "contract_check.txt"))
        chk <- trimws(o[length(o)]) }
    s <- rbindlist(lapply(setdiff(CH_STAGES, "collect"), function(x) { d <- st[st$stage == x]
        data.table(stage = x, tasks = nrow(d), done = sum(d$state == "done"), running = sum(d$state == "running"), failed = sum(d$state == "failed"), pending = sum(d$state == "pending"),
                   cpu_hours_left = round(sum(d$est_sec[d$state != "done"] * d$cpus[d$state != "done"]) / 3600, 2)) }))
    ss_fwrite(s, file.path(run, "record", "status.tsv"))
    ss_log(sprintf("collect: %d of %d tasks done, %d not done (record/failures.tsv); contract check of grid and summary: %s", sum(s$done), sum(s$tasks), nrow(fail), chk))
    if (nrow(fail)) { cat("NOT DONE, by stage and reason:\n"); print(fail[, .N, by = .(stage, state, reason = substr(reason, 1, 100))][order(stage, -N)], row.names = FALSE) }
    quit(status = 0)
}

if (opt$action == "software") {
    if (!grepl("^[A-Za-z0-9_.-]+$", opt$tag)) ss_stop("--tag: letters, digits, _ . - only")
    reg <- ss_registry(); sw <- ss_software_table(reg$requires)
    base <- data.table(kind = "R", name = c("R", "data.table", "Matrix", "survival", "optparse", "coxme", "GENESIS", "ggplot2"), status = NA_character_, version = NA_character_, path = NA_character_)
    base[, `:=`(status = ifelse(name == "R" | vapply(name, ss_has_pkg, NA), "installed", "not_installed"))]
    base[, version := vapply(name, function(p) if (p == "R") as.character(getRversion()) else if (ss_has_pkg(p)) as.character(utils::packageVersion(p)) else NA_character_, "")]
    base[name == "R", path := R.home()]
    out <- unique(rbind(base, sw), by = c("kind", "name"))
    ss_fwrite(cbind(tag = opt$tag, env = Sys.getenv("GWAS_ENV", Sys.getenv("SS_ENV_USED", "")), out), file.path(run, "record", paste0("software.", opt$tag, ".tsv")))
    cat(sprintf("software (%s): %d installed, %d not installed: %s\n", opt$tag, sum(out$status == "installed"), sum(out$status != "installed"), paste(out$name[out$status != "installed"], collapse = ", ")))
    quit(status = 0)
}
ss_stop("--action must be begin, finish, status, collect or software")
