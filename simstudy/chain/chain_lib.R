# ============================================================================
# simstudy/chain/chain_lib.R: what the chain's R scripts share (source after lib/ss_lib.R)
# ============================================================================
#   design -> grid        ch_read_design(), ch_make_grid()
#   run directory         ch_config(), ch_tasks(), ch_resources(), ch_stage_resources()
#   checkpoints           ch_md5(), ch_task_done(), ch_released_path()
#   timings               ch_read_timing(), ch_scaling(), ch_estimate(), ch_fit_limits()
# Nothing here fits a model or draws a random number.
# ============================================================================
CH_DIR <- file.path(SS_ROOT, "chain")
CH_STAGES <- c("smoke", "simulate", "analyse", "meta", "summarise", "report", "collect")
CH_BLOCK_STAGES <- c("simulate", "analyse", "meta")          # one task per cell x block (x method group)
CH_ANALYSE_GROUPS <- setdiff(SS_METHOD_GROUPS, "meta")       # engine_A engine_B cmp_r cmp_ext
CH_SCALE_FACTORS <- c("n", "m_null", "m_bg", "n_blocks", "reps_per_block", "seed")   # what a preset may rescale
CH_TASK_COLS <- c("task", "task_key", "cell_id", "block", "method_group", "est_sec", "block_row", "cpus", "est_mem_mb", "input_hash", "est_cpu_sec")
# est_sec is the WALL estimate (what --time is made from); est_cpu_sec the CPU estimate of the whole task, all its cores
# together (user + system, as getrusage counts it: what CPU-hours are summed from, not multiplied by cpus again).
# Task lists written before est_cpu_sec existed are read with est_cpu_sec = est_sec x cpus.

# --- hashing ----------------------------------------------------------------------------------------------------------
# md5 of each string (vectorised). digest when installed; otherwise one small file per string and tools::md5sum.
ch_md5 <- function(x) {
    x <- as.character(x)
    if (!length(x)) return(character(0))
    if (requireNamespace("digest", quietly = TRUE)) return(vapply(x, function(s) digest::digest(s, algo = "md5", serialize = FALSE), "", USE.NAMES = FALSE))
    d <- tempfile("ch_md5_"); dir.create(d); on.exit(unlink(d, recursive = TRUE))
    f <- file.path(d, seq_along(x)); for (i in seq_along(x)) writeBin(charToRaw(x[i]), f[i])
    unname(tools::md5sum(f))
}
ch_md5_file <- function(path) if (file.exists(path)) unname(tools::md5sum(path)) else NA_character_

# --- designs ----------------------------------------------------------------------------------------------------------
# A design is a key / value table (chain/designs/<name>.tsv, columns key value what):
#   what            one line saying what the design is for
#   set.<factor>    a new centre value. Only the size factors (n, m_null, m_bg, n_blocks, reps_per_block) and seed:
#                   a design rescales the study and picks cells, it never moves the centre of a scientific factor
#   oat             all | none | factor[:step|step],factor...    the one-factor-at-a-time cells
#   interactions    all | none | stage1 | only:stage2 | id,id    rows of chain/interactions.tsv
#   specials        all | none | stage1 | only:stage2 | id,id    rows of chain/specials.tsv
#   sweeps          none | centre,special,...   the designs (grid column "design") whose cells also run lib/sweeps.tsv
#   keep_data       yes | no     no: a block's haplotype files are deleted once it is analysed
#   smoke_tiny      yes | no     yes: the smoke job also runs the tiny design end to end
#   size_blocks     yes | no     yes (default): --timing resets replicates per dataset to --target_min; no: the design's
#                                block size is kept (a partition limit can still split it)
#   timing          none | <file of chain/>   a timing table (record/timing.tsv format) for the time / memory / CPU-hour
#                                estimates when no --timing is given (the smoke design: chain/timing_reference.tsv)
# "stage1" picks the rows tagged stage1; "all" picks stage1 and stage2; "only:stage2" the rows tagged stage2 alone.
# A row tagged "test" belongs to no stage: it is picked by its id only.
ch_design_path <- function(preset) file.path(CH_DIR, "designs", paste0(preset, ".tsv"))
ch_presets <- function() sub("\\.tsv$", "", list.files(file.path(CH_DIR, "designs"), pattern = "\\.tsv$"))
ch_read_design <- function(path) {
    if (!file.exists(path)) ss_stop("design file not found: ", path, " (presets: ", paste(ch_presets(), collapse = ", "), ")")
    d <- data.table::fread(path, sep = "\t", header = TRUE, quote = "", colClasses = "character", na.strings = NULL, fill = TRUE)
    if (!identical(names(d)[1:2], c("key", "value"))) ss_stop(path, ": the first two columns must be key and value")
    if (anyDuplicated(d$key)) ss_stop(path, ": duplicated key ", paste(unique(d$key[duplicated(d$key)]), collapse = ", "))
    kv <- as.list(setNames(trimws(d$value), d$key))
    known <- c("what", "oat", "interactions", "specials", "sweeps", "keep_data", "smoke_tiny", "size_blocks", "timing")
    bad <- setdiff(names(kv)[!grepl("^set\\.", names(kv))], known)
    if (length(bad)) ss_stop(path, ": unknown key(s) ", paste(bad, collapse = ", "), " (known: ", paste(known, collapse = ", "), ", set.<factor>)")
    set <- kv[grepl("^set\\.", names(kv))]; names(set) <- sub("^set\\.", "", names(set))
    bad <- setdiff(names(set), CH_SCALE_FACTORS)
    if (length(bad)) ss_stop(path, ": set.", bad[1], " is not allowed: a design may only rescale ", paste(CH_SCALE_FACTORS, collapse = ", "),
                             " (INTERFACES.md section 2); put other settings in chain/specials.tsv")
    def <- list(what = "", oat = "none", interactions = "none", specials = "none", sweeps = "none", keep_data = "yes", smoke_tiny = "yes", size_blocks = "yes", timing = "none")
    kv <- utils::modifyList(def, kv[names(kv) %in% known])
    for (k in c("keep_data", "smoke_tiny", "size_blocks")) if (!kv[[k]] %in% c("yes", "no")) ss_stop(path, ": ", k, " must be yes or no")
    if (kv$timing != "none" && !file.exists(file.path(CH_DIR, kv$timing))) ss_stop(path, ": timing names ", kv$timing, ", which is not a file of chain/")
    sw <- setdiff(strsplit(kv$sweeps, ",", fixed = TRUE)[[1]], "none")
    if (!all(sw %in% SS_GRID_DESIGNS)) ss_stop(path, ": sweeps must be none or a list of ", paste(SS_GRID_DESIGNS, collapse = ", "))
    c(kv, list(set = set, path = path))
}
.ch_pick_rows <- function(sel, tab, file) {
    if (sel == "none" || !nzchar(sel)) return(tab[0])
    if (sel == "all") return(tab[tab$stage != "test"])        # rows tagged test are picked by id only (the tiny5 design)
    if (sel == "stage1") return(tab[tab$stage == "stage1"])
    if (grepl("^only:", sel)) { st <- sub("^only:", "", sel); if (!st %in% tab$stage) ss_stop(file, ": no row tagged ", st); return(tab[tab$stage == st]) }
    ids <- strsplit(sel, ",", fixed = TRUE)[[1]]
    miss <- setdiff(ids, tab$id); if (length(miss)) ss_stop(file, " has no row with id ", paste(miss, collapse = ", "))
    tab[match(ids, tab$id)]
}
.ch_read_tab <- function(path, cols) {
    t <- data.table::fread(path, sep = "\t", header = TRUE, quote = "", colClasses = "character", na.strings = NULL)
    if (!identical(names(t), cols)) ss_stop(path, ": columns must be ", paste(cols, collapse = " "))
    if (anyDuplicated(t$id)) ss_stop(path, ": duplicated id")
    if (!all(t$stage %in% c("stage1", "stage2", "test"))) ss_stop(path, ": stage must be stage1, stage2 or test")
    t
}
# same value? numbers are compared as numbers ("0.50" is "0.5"), text as text
.ch_same <- function(a, b, type) if (type == "chr") a == b else isTRUE(all.equal(as.numeric(a), as.numeric(b)))
.ch_norm <- function(v, type) if (type == "chr") v else format(as.numeric(v), digits = 15, trim = TRUE, scientific = FALSE, drop0trailing = TRUE)

# ch_make_grid(design, seed): the grid of a design, a data.table with the columns of ss_grid_cols(), validated.
# Order: the centre, the one-factor cells in the order of lib/grid_factors.tsv, the interactions in the order of
# chain/interactions.tsv, the special cells in the order of chain/specials.tsv. Two rows with the same factor values
# are one cell (the first is kept), so an interaction's edge that is already a one-factor cell is not simulated twice.
ch_make_grid <- function(design, seed = NULL, interactions = file.path(CH_DIR, "interactions.tsv"), specials = file.path(CH_DIR, "specials.tsv"),
                         factors = ss_grid_factors()) {
    f <- factors; type <- setNames(f$type, f$factor)
    centre <- setNames(as.list(f$centre), f$factor)
    for (k in names(design$set)) centre[[k]] <- design$set[[k]]
    if (!is.null(seed) && !is.na(seed)) centre$seed <- as.character(as.integer(seed))
    check_step <- function(fac, step, where) {
        if (!fac %in% f$factor) ss_stop(where, ": '", fac, "' is not a factor of lib/grid_factors.tsv")
        if (type[[fac]] != "chr" && is.na(suppressWarnings(as.numeric(step)))) ss_stop(where, ": '", step, "' is not a number (factor ", fac, ")")
        if (type[[fac]] == "int" && as.numeric(step) != round(as.numeric(step))) ss_stop(where, ": ", fac, " must be a whole number, got ", step)
    }
    rows <- list(); add <- function(cell, design_name) {
        diff <- names(centre)[!mapply(.ch_same, cell[names(centre)], centre, type[names(centre)])]
        rows[[length(rows) + 1L]] <<- c(list(design = if (!length(diff)) "centre" else design_name, stepped = if (!length(diff)) "none" else paste(diff, collapse = "+")), cell[names(centre)])
    }
    add(centre, "centre")
    # one factor at a time
    oat <- design$oat
    if (oat != "none" && nzchar(oat)) {
        want <- if (oat == "all") lapply(setNames(nm = f$factor[nzchar(f$steps)]), function(x) NULL) else {
            parts <- strsplit(strsplit(oat, ",", fixed = TRUE)[[1]], ":", fixed = TRUE)
            setNames(lapply(parts, function(p) if (length(p) > 1) strsplit(p[2], "|", fixed = TRUE)[[1]] else NULL), vapply(parts, `[`, "", 1))
        }
        for (fac in f$factor[f$factor %in% names(want)]) {
            steps <- want[[fac]] %||% ss_factor_steps(f, fac)
            if (!length(steps)) ss_stop(design$path, ": oat names ", fac, ", which has no steps in lib/grid_factors.tsv")
            for (s in steps) { check_step(fac, s, design$path); cell <- centre; cell[[fac]] <- s; add(cell, "oat") }
        }
        miss <- setdiff(names(want), f$factor); if (length(miss)) ss_stop(design$path, ": oat names unknown factor(s) ", paste(miss, collapse = ", "))
    }
    # interactions: every combination of the listed steps of two factors
    it <- .ch_pick_rows(design$interactions, .ch_read_tab(interactions, c("id", "factor_a", "steps_a", "factor_b", "steps_b", "stage", "what")), interactions)
    for (i in seq_len(nrow(it))) for (a in strsplit(it$steps_a[i], "|", fixed = TRUE)[[1]]) for (b in strsplit(it$steps_b[i], "|", fixed = TRUE)[[1]]) {
        check_step(it$factor_a[i], a, paste0(interactions, " row ", it$id[i])); check_step(it$factor_b[i], b, paste0(interactions, " row ", it$id[i]))
        cell <- centre; cell[[it$factor_a[i]]] <- a; cell[[it$factor_b[i]]] <- b; add(cell, "interaction")
    }
    # special cells
    sp <- .ch_pick_rows(design$specials, .ch_read_tab(specials, c("id", "stage", "settings", "what")), specials)
    for (i in seq_len(nrow(sp))) {
        kv <- strsplit(strsplit(sp$settings[i], ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
        if (any(vapply(kv, length, 1L) != 2L)) ss_stop(specials, " row ", sp$id[i], ": settings must be factor=value;factor=value")
        cell <- centre; for (p in kv) { check_step(p[1], p[2], paste0(specials, " row ", sp$id[i])); cell[[p[1]]] <- p[2] }
        add(cell, "special")
    }
    g <- data.table::rbindlist(lapply(rows, function(r) data.table::as.data.table(lapply(r, as.character))))
    for (fac in f$factor) data.table::set(g, j = fac, value = vapply(g[[fac]], .ch_norm, "", type = type[[fac]], USE.NAMES = FALSE))
    # a cell that differs from the centre in ONE factor is a one-factor cell whatever list it came from
    g[design != "centre" & !grepl("+", stepped, fixed = TRUE) & design == "interaction", design := "oat"]
    key <- do.call(paste, c(g[, f$factor, with = FALSE], sep = "\r"))
    # ... and a cell that is ALSO a special cell is labelled special (the controls keep their name and their sweeps)
    g[key %in% key[design == "special"] & design != "centre", design := "special"]
    n_dup <- sum(duplicated(key)); g <- g[!duplicated(key)]
    g <- cbind(data.table::data.table(cell_id = ss_cell_id(seq_len(nrow(g)))), g)
    data.table::setcolorder(g, ss_grid_cols(f))
    typed <- data.table::copy(g)
    for (i in seq_len(nrow(f))) data.table::set(typed, j = f$factor[i], value = switch(f$type[i], int = as.integer, num = as.numeric, chr = as.character)(typed[[f$factor[i]]]))
    prob <- ss_validate_grid(typed, f)
    if (length(prob)) ss_stop("the design ", design$path, " does not give a valid grid:\n  ", paste(prob, collapse = "\n  "))
    attr(g, "n_duplicates_dropped") <- n_dup
    g[]
}

# --- run directory ----------------------------------------------------------------------------------------------------
ch_config <- function(run_dir) {
    f <- file.path(run_dir, "config.tsv"); if (!file.exists(f)) ss_stop(run_dir, " is not a run directory (no config.tsv)")
    ss_read_kv(f)
}
ch_csv <- function(x) if (is.null(x) || is.na(x) || !nzchar(x)) character(0) else strsplit(x, ",", fixed = TRUE)[[1]]
ch_tasks <- function(run_dir, stage) {
    f <- file.path(run_dir, "tasks", paste0(stage, ".tsv"))
    if (!file.exists(f)) ss_stop("no task list for stage '", stage, "' in ", run_dir, " (tasks/", stage, ".tsv)")
    t <- data.table::fread(f, sep = "\t", header = TRUE, quote = "", na.strings = "NA",
                           colClasses = list(character = c("task_key", "cell_id", "method_group", "input_hash")))
    if (identical(names(t), setdiff(CH_TASK_COLS, "est_cpu_sec"))) t[, est_cpu_sec := est_sec * cpus]     # a run planned before est_cpu_sec
    if (!identical(names(t), CH_TASK_COLS)) ss_stop(f, ": columns must be ", paste(CH_TASK_COLS, collapse = " "))
    t[]
}
ch_task_row <- function(run_dir, stage, task) {
    t <- ch_tasks(run_dir, stage); task <- as.integer(task)
    hit <- which(t[["task"]] == task)            # outside the bracket: inside it a bare 'task' would be the column
    r <- t[hit]
    if (nrow(r) != 1L) ss_stop("stage ", stage, " has no task ", task, " (tasks 1..", nrow(t), ")")
    r
}
ch_resources <- function(path = file.path(CH_DIR, "resources.tsv")) {
    r <- data.table::fread(path, sep = "\t", header = TRUE, quote = "", na.strings = "NA", colClasses = list(character = c("stage", "method_group", "env", "path_envs", "why")))
    need <- c("stage", "method_group", "cpus", "mem_mb", "time_min", "est_sec", "n_exp", "m_exp", "mem_mb_per_1k", "env", "path_envs", "why")
    if (!identical(names(r), need)) ss_stop(path, ": columns must be ", paste(need, collapse = " "))
    r[is.na(path_envs), path_envs := ""]
    r[]
}
# the resources of one stage (and method group), after the environment's overrides:
#   SS_CPUS_<GROUP or STAGE>, SS_EXT_THREADS (cmp_ext), SS_MEM_<STAGE> (MB, or with a G / M suffix), SS_TIME_<STAGE> (minutes or H:MM:SS)
ch_stage_resources <- function(stage, method_group = NA_character_, res = ch_resources()) {
    # computed outside the bracket: inside it the bare names stage and method_group would be the table's own columns
    hit <- which(res[["stage"]] == stage & (if (is.na(method_group)) is.na(res[["method_group"]]) else !is.na(res[["method_group"]]) & res[["method_group"]] == method_group))
    r <- res[hit]
    if (nrow(r) != 1L) ss_stop("chain/resources.tsv has no single row for stage ", stage, if (!is.na(method_group)) paste0(" / ", method_group))
    out <- as.list(r)
    env_num <- function(name) { v <- Sys.getenv(name, ""); if (!nzchar(v)) return(NA_real_); n <- suppressWarnings(as.numeric(v)); if (is.na(n) || n < 1) ss_stop(name, "=", v, ": a whole number >= 1"); n }
    v <- env_num(paste0("SS_CPUS_", toupper(if (is.na(method_group)) stage else method_group))); if (!is.na(v)) out$cpus <- as.integer(v)
    if (!is.na(method_group) && method_group == "cmp_ext") { v <- env_num("SS_EXT_THREADS"); if (!is.na(v)) out$cpus <- as.integer(v) }
    m <- Sys.getenv(paste0("SS_MEM_", toupper(stage)), "")
    if (nzchar(m)) { out$mem_mb <- ch_parse_mem(m); out$mem_fixed <- TRUE } else out$mem_fixed <- FALSE
    t <- Sys.getenv(paste0("SS_TIME_", toupper(stage)), "")
    if (nzchar(t)) { out$time_min <- ch_parse_time(t); out$time_fixed <- TRUE } else out$time_fixed <- FALSE
    out
}
ch_parse_mem <- function(x) {
    m <- regmatches(x, regexec("^([0-9.]+)([GgMm]?)[Bb]?$", x))[[1]]
    if (length(m) != 3) ss_stop("memory '", x, "': a number of MB, or with a G or M suffix (8G, 6000M)")
    as.integer(ceiling(as.numeric(m[2]) * if (toupper(m[3]) == "G") 1024 else 1))
}
ch_parse_time <- function(x) {
    if (grepl("^[0-9]+$", x)) return(as.integer(x))
    p <- suppressWarnings(as.numeric(strsplit(x, ":", fixed = TRUE)[[1]]))
    if (length(p) != 3 || anyNA(p)) ss_stop("time '", x, "': minutes, or H:MM:SS")
    as.integer(ceiling(p[1] * 60 + p[2] + p[3] / 60))
}
ch_hms <- function(min) sprintf("%d:%02d:00", as.integer(min) %/% 60L, as.integer(min) %% 60L)

# --- checkpoints ------------------------------------------------------------------------------------------------------
# A task is done when its marker is valid (lib: marker + every listed file at the listed size) AND the marker carries
# the hash of the task's inputs as the task list has it now. Changing a cell's factors, the methods, the traits or the
# sweeps changes the hash, so --resume runs that task again instead of trusting an output made from other inputs.
ch_marker_hash <- function(run_dir, stage, task_key) {
    f <- ss_done_path(run_dir, stage, task_key); if (!file.exists(f)) return(NA_character_)
    d <- tryCatch(ss_read_kv(f), error = function(e) NULL)
    if (is.null(d) || is.null(d$input_hash)) NA_character_ else d$input_hash
}
# The engine's disk null-model cache of one dataset (engine/engine.R, SS_ENGINE_CACHE_DIR): <run>/cache/<cell>/b<BBB>.
# run_analyse.R points the engine groups at it, so engine_A's mega and engine_B's local-ancestry calls share the
# everyone-null of a replicate (each null one engnull_<hash>.rds, written atomically; a race only fits it twice);
# run_meta.R deletes it once every analyse task of the block is done. SS_ENGINE_CACHE_DIR set by hand wins; "off" = memory only.
ch_null_cache_dir <- function(run, cell_id, block) file.path(run, "cache", cell_id, ss_block_tag(block))
ch_null_cache_setting <- function(run, cell_id, block) {
    v <- Sys.getenv("SS_ENGINE_CACHE_DIR", "")
    if (identical(v, "off")) return("")
    if (nzchar(v)) return(v)
    ch_null_cache_dir(run, cell_id, block)
}
ch_released_path <- function(run_dir, task_key) file.path(run_dir, "done", "simulate", paste0(task_key, ".released"))
# A meta task reads the analyse tasks' result files, which can be written again after the meta task ran (a rerun
# analysis, a comparator installed since). Its marker therefore also carries upstream_fp, the fingerprint of those files
# (ch_meta_upstream_fp: name, size and modification time of every method group's <group>.results.tsv.gz, "absent" for a
# missing one); a meta marker whose fingerprint differs from the files there now, or has none, is not done.
ch_task_done <- function(run_dir, stage, task_key, input_hash, groups = NULL) {
    if (!ss_is_done(run_dir, stage, task_key)) return(FALSE)
    h <- ch_marker_hash(run_dir, stage, task_key)
    if (is.na(h) || !identical(h, input_hash)) return(FALSE)
    if (stage == "meta") {
        if (is.null(groups)) groups <- ch_csv(ch_config(run_dir)$method_groups)
        fp <- ch_marker_field(run_dir, stage, task_key, "upstream_fp")
        return(!is.na(fp) && identical(fp, ch_meta_upstream_fp(run_dir, task_key, groups)))
    }
    TRUE
}
ch_marker_field <- function(run_dir, stage, task_key, field) {
    f <- ss_done_path(run_dir, stage, task_key); if (!file.exists(f)) return(NA_character_)
    d <- tryCatch(ss_read_kv(f), error = function(e) NULL)
    if (is.null(d) || is.null(d[[field]])) NA_character_ else as.character(d[[field]])
}
# ch_meta_upstream_fp(run_dir, task_key, groups): the fingerprint of the analyse result files a meta task reads
ch_meta_upstream_fp <- function(run_dir, task_key, groups) {
    cell <- sub("\\.b[0-9]+$", "", task_key); block <- as.integer(sub("^.*\\.b", "", task_key))
    f <- file.path(ss_results_dir(run_dir, cell, block), paste0(sort(groups), ".results.tsv.gz"))
    i <- file.info(f, extra_cols = FALSE)
    ch_md5(paste(ifelse(is.na(i$size), paste0(basename(f), ":absent"), sprintf("%s:%.0f:%.0f", basename(f), i$size, as.numeric(i$mtime))), collapse = "|"))
}
# vectorised over a task table: TRUE where done
ch_tasks_done <- function(run_dir, stage, tasks) {
    if (!nrow(tasks)) return(logical(0))
    has <- file.exists(ss_done_path(run_dir, stage, tasks$task_key))
    out <- has
    groups <- if (stage == "meta" && any(has)) ch_csv(ch_config(run_dir)$method_groups) else NULL
    for (i in which(has)) out[i] <- ch_task_done(run_dir, stage, tasks$task_key[i], tasks$input_hash[i], groups)
    out
}
# a simulate task whose haplotype files were deleted on purpose (keep_data = no) counts as done while every analyse and
# meta task of its block is done; when a new method group needs the data, the dataset is simulated again from its seed
ch_simulate_released_ok <- function(run_dir, row) {
    f <- ch_released_path(run_dir, row$task_key); if (!file.exists(f)) return(FALSE)
    kv <- tryCatch(ss_read_kv(f), error = function(e) NULL)
    if (is.null(kv) || !identical(kv$input_hash, row$input_hash)) return(FALSE)
    for (st in c("analyse", "meta")) {
        if (!file.exists(file.path(run_dir, "tasks", paste0(st, ".tsv")))) next
        t <- ch_tasks(run_dir, st); t <- t[t$block_row == row$block_row]
        if (nrow(t) && !all(ch_tasks_done(run_dir, st, t))) return(FALSE)
    }
    TRUE
}

# --- timings ----------------------------------------------------------------------------------------------------------
CH_TIMING_COLS <- c("stage", "method_group", "task_key", "cell_id", "block", "n", "k_anc", "m_all", "m_tested", "reps", "cpus", "wall_sec", "max_rss_kb", "exit")
ch_read_timing <- function(path) {
    if (!file.exists(path)) ss_stop("timing file not found: ", path)
    t <- data.table::fread(path, sep = "\t", header = TRUE, quote = "", na.strings = "NA", colClasses = list(character = c("stage", "method_group", "task_key", "cell_id")))
    miss <- setdiff(CH_TIMING_COLS, names(t)); if (length(miss)) ss_stop(path, ": not a timing table (missing ", paste(miss, collapse = ", "), ")")
    t <- t[!is.na(t$wall_sec) & !is.na(t$exit) & t$exit == 0 & t$stage %in% CH_BLOCK_STAGES]
    if (!nrow(t)) ss_stop(path, ": no successful simulate / analyse / meta task with a wall time")
    t[]
}
# The cost model (O2). From the measured task of the same stage and group nearest in sample size and number of
# backgrounds (n0, m0, reps0, wall0, cpu0, rss0):
#   seconds     = max(20, wall0) x (n / n0)^n_exp x (m / m0)^m_exp x reps / reps0    (floor 20 s: start-up)
#   CPU seconds = max(20, cpu0)  x the same factors          (cpu0 = cpu_sec, user + system of all the task's threads)
#   memory      = rss0 + mem_mb_per_1k x max(0, n - n0) / 1000                       (MB)
# The wall estimate sets the --time request (a job must not be killed); the CPU estimate is what CPU-hour totals add
# up: on a machine where other work shares the cores, wall runs above CPU (1.9 to 2.5 x in the reference timing), and
# a Slurm job of one core on its own core takes about its CPU time. A timing table without cpu_sec (or a row with it
# NA) gives cpu_sec NA, and the planner then counts wall x cores for that task. Both are linear in replicates: one dataset of 10 replicates costs what 10
# datasets of one replicate cost, except for the 20 s floor and the simulate task each dataset adds.
# m is all variants for simulate, the tested ones for analyse and meta. Memory has a fixed part (R, its packages, the
# measured peak) and a per-person part, and does NOT grow with variants: the simulator, the engine and the meta layer
# stream variants in blocks. The exponents and the per-person memory are read from the timing table where it can say
# (ch_scaling: rows of the stage and group at two or more sample sizes of at least CH_FIT_MIN_N, spanning a factor
# >= 2, as a smoke run's timing has); otherwise they are the stage's defaults in chain/resources.tsv (n_exp, m_exp,
# mem_mb_per_1k). Small sample sizes are not used for the fit, nor as the base of a cell of 1,000 people or more when a
# measurement of that size exists: below about 1,000 people start-up and fixed costs hide how a fit grows with n.
CH_FIT_MIN_N <- 1000
ch_scaling <- function(t, stage, group = NA_character_, res = ch_resources()) {
    r <- ch_stage_resources(stage, group, res)
    def <- function(x, d) if (is.null(x) || is.na(x)) d else as.numeric(x)
    out <- list(n_exp = def(r$n_exp, 1), m_exp = def(r$m_exp, 1), mem_mb_per_1k = def(r$mem_mb_per_1k, 0), n_exp_from = "resources.tsv", mem_from = "resources.tsv")
    big <- t[t$n >= CH_FIT_MIN_N]
    if (nrow(big) && length(unique(big$n)) >= 2L && max(big$n) / min(big$n) >= 2) {
        ms <- if (stage == "simulate") big$m_all else big$m_tested
        y <- log(pmax(20, big$wall_sec) / big$reps) - out$m_exp * log(ms); x <- log(big$n)
        b <- sum((x - mean(x)) * (y - mean(y))) / sum((x - mean(x))^2)
        if (is.finite(b)) { out$n_exp <- min(3, max(0.5, b)); out$n_exp_from <- "timing" }
        if (any(!is.na(big$max_rss_kb))) {
            pk <- big[!is.na(big$max_rss_kb), .(rss = max(max_rss_kb) / 1024), by = .(n)]
            if (nrow(pk) >= 2L) { bm <- sum((pk$n - mean(pk$n)) * (pk$rss - mean(pk$rss))) / sum((pk$n - mean(pk$n))^2) * 1000
                if (is.finite(bm)) { out$mem_mb_per_1k <- max(0, bm); out$mem_from <- "timing" } }
        }
    }
    out
}
# ch_estimate(timing, stage, group, n, k, m, reps): list(sec, cpu_sec, mem_mb, n_exp, n_exp_from) of one task by the model
# above; sec, cpu_sec and mem_mb are NA where the timing table has no task of that stage and group (cpu_sec also where
# the nearest rows have no cpu_sec).
ch_estimate <- function(timing, stage, group, n, k, m, reps, res = ch_resources()) {
    ..s <- stage; t <- timing[timing$stage == ..s]
    if (!is.na(group)) t <- t[!is.na(t$method_group) & t$method_group == group]
    if (!nrow(t)) return(list(sec = NA_real_, cpu_sec = NA_real_, mem_mb = NA_real_, n_exp = NA_real_, n_exp_from = NA_character_))
    sc <- ch_scaling(t, stage, group, res)
    if (n >= CH_FIT_MIN_N && any(t$n >= CH_FIT_MIN_N)) t <- t[t$n >= CH_FIT_MIN_N]   # a large cell is scaled from a large measurement
    ms <- if (stage == "simulate") t$m_all else t$m_tested
    d <- abs(log(n / t$n)) + abs(k - t$k_anc) / 2
    near <- which(d == min(d))
    f <- (n / t$n[near])^sc$n_exp * (m / ms[near])^sc$m_exp * (reps / t$reps[near])
    sec <- max(pmax(20, t$wall_sec[near]) * f)
    c0 <- if ("cpu_sec" %in% names(t)) suppressWarnings(as.numeric(t$cpu_sec[near])) else rep(NA_real_, length(near))
    cpu <- if (all(is.na(c0))) NA_real_ else max(pmax(20, c0) * f, na.rm = TRUE)
    mem <- suppressWarnings(max(t$max_rss_kb[near] / 1024 + sc$mem_mb_per_1k * pmax(0, n - t$n[near]) / 1000, na.rm = TRUE))
    list(sec = max(20, sec), cpu_sec = if (is.na(cpu)) NA_real_ else max(20, cpu), mem_mb = if (is.finite(mem)) mem else NA_real_, n_exp = sc$n_exp, n_exp_from = sc$n_exp_from)
}

# --- partition limits (O1) --------------------------------------------------------------------------------------------
# What a task asks Slurm for, from its estimate: --time = 2 x estimate + 10 min, --mem = 1.5 x estimate (rounded up to
# 500 MB). Under a partition limit (submit.sh reads sinfo / scontrol, or SLURM_MAX_TIME / SLURM_MAX_MEM_MB of the site
# file) the request is lowered to the limit as long as the estimate still has a margin: time x 1.25 + 10 min, memory
# x 1.1. Beyond that the task does not fit and the planner stops before anything is submitted.
CH_TIME_MARGIN_MIN <- 1.25; CH_MEM_MARGIN_MIN <- 1.1
ch_request_time <- function(est_sec) max(20L, as.integer(ceiling((2 * est_sec + 600) / 60)))
ch_request_mem <- function(est_mb) max(2000L, as.integer(ceiling(1.5 * est_mb / 500) * 500))
ch_time_fits <- function(est_sec, max_min) max_min <= 0 | est_sec * CH_TIME_MARGIN_MIN + 600 <= max_min * 60
ch_mem_fits <- function(est_mb, max_mb) max_mb <= 0 | is.na(est_mb) | est_mb * CH_MEM_MARGIN_MIN <= max_mb
# ch_fit_limits(sec_per_rep, mem_mb, reps, max_time_min, max_mem_mb): the replicates per dataset of each cell under the
# limits (fewer where a task of `reps` replicates would ask for more time than the partition gives; memory does not
# depend on replicates) and which cells cannot fit even with one replicate. Vectorised over cells.
ch_fit_limits <- function(sec_per_rep, mem_mb, reps, max_time_min = 0, max_mem_mb = 0) {
    reps <- as.integer(reps)
    if (max_time_min > 0) {
        cap <- floor((max_time_min * 60 - 600) / (2 * sec_per_rep))       # replicates whose request fits in full
        reps <- as.integer(pmax(1L, pmin(reps, cap)))
    }
    list(reps = reps, time_bad = !ch_time_fits(sec_per_rep, max_time_min), mem_bad = !ch_mem_fits(mem_mb, max_mem_mb))
}

# ch_sweep_factor(reg, sweeps, group, methods): how many times longer an analyse task of this method group runs on a cell
# that also runs the rule-cutoff sweeps (lib/sweeps.tsv): (method calls + sweep calls) / method calls. It assumes a sweep
# call costs what the method's own call costs (the timing run measures cells without sweeps). 1 when no method of the
# group is swept. methods: the run's --methods selection ("" = every method of the group).
ch_sweep_factor <- function(reg, sweeps, group, methods = "") {
    ids <- reg$method_id[reg$method_group == group & reg$needs == ""]
    if (!is.null(methods) && !is.na(methods) && nzchar(methods)) ids <- ids[Reduce(`|`, lapply(ch_csv(methods), function(p) grepl(paste0("^(", p, ")$"), ids)))]
    if (!length(ids) || is.null(sweeps) || !nrow(sweeps)) return(1)
    1 + sum(vapply(sweeps$methods, function(pat) sum(grepl(pat, ids)), 0L)) / length(ids)
}
