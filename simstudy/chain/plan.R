#!/usr/bin/env Rscript
# ============================================================================
# simstudy/chain/plan.R: plan a run (the grid, the task lists, the run record) and say what is still to do
# ============================================================================
# Called by chain/submit.sh; can be run by hand to look at a plan.
#   Rscript plan.R --action init    --run_dir <run> --preset stage1 [--timing <timing.tsv>] [...]
#       writes <run>/grid.tsv, config.tsv, tasks/<stage>.tsv, record/run.tsv, software.tsv, applicability.tsv
#   Rscript plan.R --action pending --run_dir <run> --stamp <id> [--stages a,b] [--max_tasks N] [--array_max N]
#       writes <run>/tasks/pending/<id>.arrays.tsv (one row per job or array to start: stage, method group, chunk, rows
#       file, tasks, cpus, memory, time) and the rows files (one task number per line). Reads the done markers, so
#       after a failure it lists only what is missing.
#
# Block size from measured times (--timing, the record/timing.tsv of a smoke run): for every cell the replicates per
# dataset (reps_per_block) are set so that the slowest analysis task of the cell lasts about --target_min minutes, and
# n_blocks follows so that the cell keeps at least as many replicates as the design asked for. --min_blocks keeps
# several independent genotype draws per cell. A cell that also runs the rule-cutoff sweeps is counted longer by
# (method calls + sweep calls) / method calls of each method group: the timing run measures cells without sweeps. Without --timing the design's own block size and the default times of
# chain/resources.tsv are used.
# ============================================================================
SS_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "chain", "chain_lib.R"))
suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(
    make_option("--action", type = "character", help = "init | pending"),
    make_option("--run_dir", type = "character", help = "the run directory"),
    make_option("--preset", type = "character", default = NA, help = "init: a design of chain/designs/"),
    make_option("--design", type = "character", default = NA, help = "init: instead of --preset, a design file"),
    make_option("--grid", type = "character", default = NA, help = "init: instead of a design, a finished grid.tsv (the design then only gives sweeps / keep_data)"),
    make_option("--seed", type = "integer", default = NA, help = "init: run seed [the design's]"),
    make_option("--backend", type = "character", default = "slurm", help = "init: slurm | local (recorded) [%default]"),
    make_option("--method_groups", type = "character", default = paste(CH_ANALYSE_GROUPS, collapse = ","), help = "init: analyse arrays to plan [%default]"),
    make_option("--methods", type = "character", default = "", help = "init: only these method ids (comma-separated; regular expressions allowed) [all of each group]"),
    make_option("--traits", type = "character", default = paste(names(SS_TRAITS), collapse = ","), help = "init: traits to analyse [%default]"),
    make_option("--timing", type = "character", default = "", help = "init: a timing table (record/timing.tsv of a smoke run) for task times and the block size"),
    make_option("--target_min", type = "double", default = 30, help = "init, with --timing: minutes one analysis task should last [%default]"),
    make_option("--min_blocks", type = "integer", default = 5L, help = "init, with --timing: fewest datasets per cell [%default]"),
    make_option("--keep_data", type = "character", default = "", help = "init: yes | no [the design's]"),
    make_option("--code_version", type = "character", default = "", help = "init: the file that records the code snapshot's commit (code/VERSION)"),
    make_option("--stamp", type = "character", default = NA, help = "pending: a name for this submission's files"),
    make_option("--stages", type = "character", default = paste(CH_STAGES, collapse = ","), help = "pending: stages to submit [%default]"),
    make_option("--max_tasks", type = "integer", default = 0L, help = "pending: at most this many array tasks now, whole blocks only (0 = no limit) [%default]"),
    make_option("--array_max", type = "integer", default = 1000L, help = "pending: largest array (the site's MaxArraySize - 1) [%default]"),
    make_option("--force", action = "store_true", default = FALSE, help = "pending: list every task, done or not")),
    "Plan a simulation-study run: grid, task lists, run record; or list what is still to do (see the header of this file).",
    required = c("action", "run_dir"))
run <- opt$run_dir
sp <- ch_csv

# ------------------------------------------------------------------------------------------------------------------------
if (opt$action == "init") {
    if (file.exists(file.path(run, "config.tsv"))) ss_stop(run, " already holds a run (config.tsv); use --resume, or another --out")
    n_src <- sum(!is.na(c(opt$preset, opt$design)))
    if (n_src != 1L) ss_stop("init: give exactly one of --preset and --design")
    if (!opt$backend %in% c("slurm", "local")) ss_stop("--backend must be slurm or local")
    groups <- sp(opt$method_groups); bad <- setdiff(groups, CH_ANALYSE_GROUPS)
    if (length(bad) || !length(groups)) ss_stop("--method_groups: ", paste(bad, collapse = ", "), " is not one of ", paste(CH_ANALYSE_GROUPS, collapse = ", "))
    traits <- sp(opt$traits); bad <- setdiff(traits, names(SS_TRAITS))
    if (length(bad) || !length(traits)) ss_stop("--traits: ", paste(bad, collapse = ", "), " is not one of ", paste(names(SS_TRAITS), collapse = ", "))
    design <- ch_read_design(if (!is.na(opt$design)) opt$design else ch_design_path(opt$preset))
    keep_data <- if (nzchar(opt$keep_data)) opt$keep_data else design$keep_data
    if (!keep_data %in% c("yes", "no")) ss_stop("--keep_data must be yes or no")
    reg <- ss_registry()
    if (nzchar(opt$methods)) {
        pat <- sp(opt$methods); hit <- vapply(pat, function(p) any(grepl(paste0("^(", p, ")$"), reg$method_id)), NA)
        if (!all(hit)) ss_stop("--methods: no registered method matches ", paste(pat[!hit], collapse = ", "))
    }
    dir.create(file.path(run, "tasks"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(run, "record"), recursive = TRUE, showWarnings = FALSE)

    # the grid
    if (!is.na(opt$grid)) { g <- ss_read_grid(opt$grid); g <- g[, lapply(.SD, as.character)] } else g <- ch_make_grid(design, opt$seed)
    f <- ss_grid_factors()
    num <- function(col) as.numeric(g[[col]])
    m_tested <- num("m_null") + num("n_causal"); m_all <- m_tested + num("m_bg")

    # cells that also run the rule-cutoff sweeps take longer: (method calls + sweep calls) / method calls, per method group
    sweep_designs <- setdiff(sp(design$sweeps), "none")
    sweep_fac <- vapply(setNames(nm = groups), function(gr) ch_sweep_factor(reg, ss_sweeps(), gr, opt$methods), 0)
    cell_fac <- function(gr, ci) ifelse(g$design[ci] %in% sweep_designs, sweep_fac[[gr]], 1)
    # block size from measured times
    timing <- if (nzchar(opt$timing)) ch_read_timing(opt$timing) else NULL
    sizing <- NULL
    if (!is.null(timing) && is.na(opt$grid)) {
        if (opt$target_min <= 0 || opt$min_blocks < 1) ss_stop("--target_min must be > 0 and --min_blocks >= 1")
        total <- num("n_blocks") * num("reps_per_block")
        per_rep <- vapply(seq_len(nrow(g)), function(i) { e <- vapply(groups, function(gr) ch_estimate(timing, "analyse", gr, num("n")[i], num("k_anc")[i], m_tested[i], 1)$sec * cell_fac(gr, i), 0)
            if (all(is.na(e))) NA_real_ else max(e, na.rm = TRUE) }, 0)
        if (anyNA(per_rep)) ss_stop(opt$timing, " has no analyse task of the planned method groups (", paste(groups, collapse = ", "), "): it cannot size the blocks")
        reps_new <- pmax(1, pmin(floor(opt$target_min * 60 / per_rep), floor(total / pmin(opt$min_blocks, total))))
        blocks_new <- ceiling(total / reps_new)
        sizing <- data.table(cell_id = g$cell_id, sec_per_replicate = round(per_rep, 1), reps_per_block_design = num("reps_per_block"), n_blocks_design = num("n_blocks"),
                             reps_per_block = reps_new, n_blocks = blocks_new, replicates = reps_new * blocks_new, est_task_min = round(per_rep * reps_new / 60, 1))
        g[, `:=`(reps_per_block = as.character(reps_new), n_blocks = as.character(blocks_new))]
        ss_fwrite(sizing, file.path(run, "record", "block_sizing.tsv"))
        ss_log(sprintf("block size from %s: replicates per dataset %s (median %g), %d datasets in all; slowest task about %.0f min", opt$timing,
                       paste(range(reps_new), collapse = ".."), stats::median(reps_new), sum(blocks_new), max(sizing$est_task_min)))
    }
    ss_fwrite(g, file.path(run, "grid.tsv")); gt <- ss_read_grid(file.path(run, "grid.tsv"))
    ss_log(sprintf("grid: %d cells, %d datasets", nrow(gt), sum(gt$n_blocks)))

    # the task lists
    res <- ch_resources()
    reg_md5 <- ch_md5_file(file.path(SS_ROOT, "lib", "registry.tsv")); sw_md5 <- ch_md5_file(file.path(SS_ROOT, "lib", "sweeps.tsv"))
    cell_key <- do.call(paste, c(gt[, f$factor, with = FALSE], sep = "|"))
    sim_hash <- ch_md5(paste("simulate", cell_key))
    blocks <- gt[, .(block = seq_len(n_blocks)), by = .(cell_id)]
    blocks[, `:=`(ci = match(cell_id, gt$cell_id), block_row = .I)]
    blocks[, task_key := paste(cell_id, ss_block_tag(block), sep = ".")]
    est <- function(stage, group, ci) {
        r <- ch_stage_resources(stage, group, res)
        fac <- if (stage == "analyse") cell_fac(group, ci) else rep(1, length(ci))
        if (is.null(timing)) return(list(sec = r$est_sec * fac, mem = rep(NA_real_, length(ci)), cpus = r$cpus))
        u <- unique(ci); e <- lapply(u, function(i) ch_estimate(timing, stage, group, gt$n[i], gt$k_anc[i], if (stage == "simulate") m_all[i] else m_tested[i], gt$reps_per_block[i]))
        sec <- vapply(e, `[[`, 0, "sec"); mem <- vapply(e, `[[`, 0, "mem_mb")
        sec[is.na(sec)] <- r$est_sec
        list(sec = sec[match(ci, u)] * fac, mem = mem[match(ci, u)], cpus = r$cpus)
    }
    mk <- function(stage, group, hash) { e <- est(stage, group, blocks$ci)
        data.table(task = NA_integer_, task_key = if (is.na(group)) blocks$task_key else paste(blocks$task_key, group, sep = "."), cell_id = blocks$cell_id, block = blocks$block,
                   method_group = group, est_sec = round(e$sec), block_row = blocks$block_row, cpus = e$cpus, est_mem_mb = round(e$mem), input_hash = hash[blocks$ci]) }
    t_sim <- mk("simulate", NA_character_, sim_hash); t_sim[, task := .I]
    sweeps_on <- gt$design %in% sweep_designs
    an <- lapply(groups, function(gr) mk("analyse", gr, ch_md5(paste("analyse", gr, sim_hash, opt$methods, paste(traits, collapse = ","), reg_md5, ifelse(sweeps_on, sw_md5, "no_sweeps")))))
    t_an <- rbindlist(an); t_an[, task := .I]
    an_hash <- vapply(seq_len(nrow(gt)), function(i) paste(vapply(an, function(a) a$input_hash[match(i, blocks$ci)], ""), collapse = "+"), "")
    t_meta <- mk("meta", NA_character_, ch_md5(paste("meta", an_hash, reg_md5))); t_meta[, task := .I]
    single <- function(stage) { r <- ch_stage_resources(stage, NA_character_, res)
        data.table(task = 1L, task_key = stage, cell_id = NA_character_, block = NA_integer_, method_group = NA_character_, est_sec = r$est_sec, block_row = NA_integer_,
                   cpus = r$cpus, est_mem_mb = NA_real_, input_hash = ch_md5(paste(stage, ch_md5_file(file.path(run, "grid.tsv"))))) }
    tl <- list(smoke = single("smoke"), simulate = t_sim, analyse = t_an, meta = t_meta, summarise = single("summarise"), report = single("report"), collect = single("collect"))
    for (st in names(tl)) { data.table::setcolorder(tl[[st]], CH_TASK_COLS); ss_fwrite(tl[[st]], file.path(run, "tasks", paste0(st, ".tsv"))) }

    # config and run record
    ver <- if (nzchar(opt$code_version) && file.exists(opt$code_version)) readLines(opt$code_version, warn = FALSE) else character(0)
    commit <- if (length(ver)) sub("^commit ([^ ]+).*$", "\\1", ver[1]) else "unknown"
    changed <- ver[-1]; changed <- changed[nzchar(trimws(changed)) & !grepl("^uncommitted changes at copy time:|^TEST STUBS", changed)]
    dirty <- if (!length(ver)) "unknown" else if (length(changed)) "yes" else "no"
    stubs <- if (any(grepl("^TEST STUBS", ver))) "yes" else "no"
    cfg <- list(run_dir = normalizePath(run), preset = if (!is.na(opt$preset)) opt$preset else "custom", design = design$path, design_what = design$what, backend = opt$backend,
                method_groups = paste(groups, collapse = ","), methods = opt$methods, traits = paste(traits, collapse = ","), sweeps = design$sweeps, keep_data = keep_data,
                smoke_tiny = design$smoke_tiny, seed = gt$seed[1], timing = opt$timing, target_min = opt$target_min, min_blocks = opt$min_blocks,
                cells = nrow(gt), blocks = nrow(blocks), tasks_simulate = nrow(t_sim), tasks_analyse = nrow(t_an), tasks_meta = nrow(t_meta))
    ss_write_kv(cfg, file.path(run, "config.tsv"))
    ss_write_kv(list(run_id = paste0(basename(normalizePath(run)), "_", format(Sys.time(), "%Y%m%d_%H%M%S")), code_commit = commit, code_dirty = dirty, test_stubs = stubs,
                     grid_md5 = ch_md5_file(file.path(run, "grid.tsv")), registry_md5 = reg_md5, sweeps_md5 = sw_md5, seed = gt$seed[1], preset = cfg$preset,
                     backend = opt$backend, submitted = format(Sys.time(), "%F %T"), R_version = as.character(getRversion()), host = Sys.info()[["nodename"]]),
                file.path(run, "record", "run.tsv"))
    ss_fwrite(ss_software_table(reg$requires), file.path(run, "record", "software.tsv"))
    ss_fwrite(rbindlist(lapply(sort(unique(gt$k_anc)), function(k) cbind(K = k, ss_applicability_matrix(reg, K = k)))), file.path(run, "record", "applicability.tsv"))
    cpu_h <- sum(t_sim$est_sec * t_sim$cpus, t_an$est_sec * t_an$cpus, t_meta$est_sec * t_meta$cpus) / 3600
    ss_log(sprintf("tasks: simulate %d, analyse %d (%s), meta %d; about %.0f CPU-hours (%s)", nrow(t_sim), nrow(t_an), paste(groups, collapse = ", "), nrow(t_meta), cpu_h,
                   if (is.null(timing)) "DEFAULT times of chain/resources.tsv, not measured" else paste("scaled from", opt$timing)))
    quit(status = 0)
}

# ------------------------------------------------------------------------------------------------------------------------
if (opt$action == "pending") {
    if (is.na(opt$stamp) || !grepl("^[A-Za-z0-9_]+$", opt$stamp)) ss_stop("pending: --stamp must hold letters, digits and _ only")
    cfg <- ch_config(run); res <- ch_resources()
    # the task lists, their input hashes and every done marker were made from grid.tsv as it was planned: a grid edited
    # since then would be run under the old plan (O4), so it stops here instead
    rr <- file.path(run, "record", "run.tsv")
    if (file.exists(rr)) {
        want <- ss_read_kv(rr)$grid_md5; now <- ch_md5_file(file.path(run, "grid.tsv"))
        if (!is.null(want) && !identical(as.character(want), now))
            ss_stop("grid.tsv of ", run, " is not the grid this run was planned with (md5 ", now, ", record/run.tsv says ", want, "). The task lists ",
                    "and done markers belong to the planned grid, so nothing was submitted. Put the planned grid.tsv back to resume this run, ",
                    "or start a new run with the change (submit.sh --design <a design file with it> --out <a new directory>).")
    }
    stages <- sp(opt$stages); bad <- setdiff(stages, CH_STAGES); if (length(bad) || !length(stages)) ss_stop("--stages: ", paste(bad, collapse = ", "), " is not one of ", paste(CH_STAGES, collapse = ", "))
    if (opt$array_max < 1) ss_stop("--array_max must be >= 1")
    pdir <- file.path(run, "tasks", "pending"); dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
    tl <- lapply(setNames(nm = CH_STAGES), function(st) ch_tasks(run, st))
    todo <- lapply(setNames(nm = CH_STAGES), function(st) if (!st %in% stages) rep(FALSE, nrow(tl[[st]])) else if (opt$force) rep(TRUE, nrow(tl[[st]])) else !ch_tasks_done(run, st, tl[[st]]))
    # a simulate task whose data were released on purpose is not pending while its block's analyses are done
    if ("simulate" %in% stages && cfg$keep_data == "no" && !opt$force)
        for (i in which(todo$simulate)) if (ch_simulate_released_ok(run, tl$simulate[i])) todo$simulate[i] <- FALSE
    # block rows with anything to do in a block stage: the SAME list for every array, so task i of each array is block i
    # (--dependency=aftercorr pairs them). A task of that list that is already done exits at once.
    brow <- as.integer(sort(unique(unlist(lapply(intersect(CH_BLOCK_STAGES, stages), function(st) tl[[st]]$block_row[todo[[st]]])))))   # integer(0), not NULL, when no block stage is asked for
    groups <- sp(cfg$method_groups)
    per_block <- sum(c("simulate", "meta") %in% stages) + if ("analyse" %in% stages) length(groups) else 0L
    n_all <- length(brow); held <- 0L
    if (opt$max_tasks > 0 && per_block > 0 && n_all * per_block > opt$max_tasks) {
        keep <- opt$max_tasks %/% per_block
        if (keep < 1) ss_stop("--max_tasks ", opt$max_tasks, " is smaller than the ", per_block, " array tasks one dataset needs (simulate + analyses + meta)")
        held <- n_all - keep; brow <- brow[seq_len(keep)]
    }
    chunks <- split(brow, ceiling(seq_along(brow) / opt$array_max))
    rows <- list(); add <- function(...) rows[[length(rows) + 1L]] <<- data.table(...)
    limits <- function(stage, group, tasks) {            # cpus, memory (MB), time (min) of one job or array
        r <- ch_stage_resources(stage, group, res)
        est <- suppressWarnings(max(tasks$est_sec, na.rm = TRUE)); mem <- suppressWarnings(max(tasks$est_mem_mb, na.rm = TRUE))
        measured <- nzchar(cfg$timing) && stage %in% CH_BLOCK_STAGES
        time_min <- if (r$time_fixed || !measured || !is.finite(est)) r$time_min else max(20L, as.integer(ceiling((2 * est + 600) / 60)))
        mem_mb <- if (r$mem_fixed || !measured || !is.finite(mem)) r$mem_mb else max(2000L, as.integer(ceiling(1.5 * mem / 500) * 500))
        list(cpus = r$cpus, mem_mb = mem_mb, time_min = time_min)
    }
    # smoke runs once per run; summarise, report and collect run again whenever they are submitted (their inputs grew)
    one <- function(stage) if (stage %in% stages && (stage != "smoke" || todo[[stage]][1])) { l <- limits(stage, NA_character_, tl[[stage]])
        add(stage = stage, method_group = NA_character_, chunk = 0L, rows_file = NA_character_, n_tasks = 1L, cpus = l$cpus, mem_mb = l$mem_mb, time_min = l$time_min, est_sec_max = tl[[stage]]$est_sec[1]) }
    one("smoke")
    for (ci in seq_along(chunks)) {
        br <- chunks[[ci]]
        wr <- function(stage, group) {
            t <- tl[[stage]]; if (!is.na(group)) t <- t[t$method_group == group]
            t <- t[match(br, t$block_row)]
            rf <- file.path(pdir, sprintf("%s.%s%s.%d.rows", opt$stamp, stage, if (is.na(group)) "" else paste0(".", group), ci))
            writeLines(as.character(t$task), rf); l <- limits(stage, group, t)
            add(stage = stage, method_group = group, chunk = ci, rows_file = rf, n_tasks = nrow(t), cpus = l$cpus, mem_mb = l$mem_mb, time_min = l$time_min, est_sec_max = max(t$est_sec))
        }
        if ("simulate" %in% stages) wr("simulate", NA_character_)
        if ("analyse" %in% stages) for (gr in groups) wr("analyse", gr)
        if ("meta" %in% stages) wr("meta", NA_character_)
    }
    for (st in c("summarise", "report", "collect")) one(st)
    out <- if (length(rows)) rbindlist(rows) else data.table(stage = character(0), method_group = character(0), chunk = integer(0), rows_file = character(0), n_tasks = integer(0),
                                                             cpus = integer(0), mem_mb = integer(0), time_min = integer(0), est_sec_max = numeric(0))
    ss_fwrite(out, file.path(pdir, paste0(opt$stamp, ".arrays.tsv")))
    n_tasks <- sum(out$n_tasks[out$stage %in% CH_BLOCK_STAGES])
    not_done <- vapply(CH_BLOCK_STAGES, function(st) sum(todo[[st]]), 0L)
    ss_log(sprintf("to do: simulate %d, analyse %d, meta %d task(s) in %d dataset(s); this submission: %d dataset(s) = %d array task(s) in %d array(s)%s", not_done[["simulate"]],
                   not_done[["analyse"]], not_done[["meta"]], n_all, length(brow), n_tasks, sum(out$stage %in% CH_BLOCK_STAGES),
                   if (held) sprintf("; %d dataset(s) held back by --max_tasks (submit them later with --resume)", held) else ""))
    cat(sprintf("PENDING\tblocks_all=%d\tblocks_now=%d\tarray_tasks=%d\tjobs=%d\theld=%d\n", n_all, length(brow), n_tasks, nrow(out), held))
    quit(status = 0)
}
ss_stop("--action must be init or pending")
