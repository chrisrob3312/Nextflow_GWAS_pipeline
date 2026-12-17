#!/usr/bin/env Rscript
# ============================================================================
# simstudy/tests/chain/test_chain_lib.R: the grid generator, the planner and the chain's helpers
# ============================================================================
#   Rscript simstudy/tests/chain/test_chain_lib.R
# Prints one line per check and "N passed, M failed"; exit 1 on any failure. Needs no Slurm and none of the other
# builders' code. Temporary files go under TMPDIR and are removed.
# ============================================================================
if (any(commandArgs(TRUE) %in% c("-h", "--help"))) { cat("Rscript simstudy/tests/chain/test_chain_lib.R   (no options): tests of make_grid.R, plan.R and chain_lib.R\n"); quit(status = 0) }
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, "..", ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "chain", "chain_lib.R"))
npass <- 0L; nfail <- 0L
ok <- function(cond, what) { if (isTRUE(cond)) { npass <<- npass + 1L; cat("ok    ", what, "\n") } else { nfail <<- nfail + 1L; cat("FAIL  ", what, "\n") } }
fails <- function(expr) inherits(tryCatch(suppressMessages(expr), error = function(e) e), "error")
tmp <- tempfile("ss_chain_test_"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))
rs <- function(script, args) suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(shQuote(file.path(SS_ROOT, "chain", script)), shQuote(args)), stdout = TRUE, stderr = TRUE))
rc <- function(x) { s <- attr(x, "status"); if (is.null(s)) 0L else s }
f <- ss_grid_factors()

# ---- designs and the grid ------------------------------------------------------------------------------------------------
presets <- ch_presets()
ok(all(c("tiny", "smoke", "stage1", "stage2", "full") %in% presets), "designs shipped: tiny, smoke, stage1, stage2, full")
grids <- lapply(setNames(nm = presets), function(p) suppressMessages(ch_make_grid(ch_read_design(ch_design_path(p)))))
ok(all(vapply(grids, function(g) identical(names(g), ss_grid_cols(f)), NA)), "every preset: the contract's columns in the contract's order")
ok(all(vapply(grids, function(g) identical(g$cell_id, ss_cell_id(seq_len(nrow(g)))) && g$design[1] == "centre" && sum(g$design == "centre") == 1L, NA)), "every preset: cells numbered in row order, the centre first and once")
tiny <- grids$tiny
ok(nrow(tiny) == 4L && identical(tiny$stepped, c("none", "k_anc", "fam_share", tiny$stepped[4])) && tiny$design[4] == "special", "tiny: centre, k_anc 2, fam_share 0, the clean control")
ok(all(tiny$n == "300") && all(tiny$m_null == "30") && all(tiny$n_blocks == "2") && all(tiny$reps_per_block == "2"), "tiny: sizes rescaled by set.<factor>")
ok(all(grids$smoke$m_null == "1000") && all(grids$smoke$n_blocks == "1") && "10000" %in% grids$smoke$n && "7" %in% grids$smoke$k_anc, "smoke: full-size people, one dataset per cell, the costly steps")
s1 <- grids$stage1
n_oat <- sum(vapply(f$factor[nzchar(f$steps)], function(x) sum(!mapply(.ch_same, ss_factor_steps(f, x), f$centre[f$factor == x], f$type[f$factor == x])), 0L))
ok(sum(s1$design == "oat") >= n_oat, sprintf("stage1: at least one cell per non-centre step of every factor (%d steps, %d one-factor cells)", n_oat, sum(s1$design == "oat")))
ok(all(!grepl("+", s1$stepped[s1$design == "oat"], fixed = TRUE)) && all(grepl("+", s1$stepped[s1$design == "interaction"], fixed = TRUE)), "stage1: a one-factor cell steps one factor, an interaction cell two")
key <- function(g) do.call(paste, c(g[, f$factor, with = FALSE], sep = "|"))
ok(!anyDuplicated(key(s1)) && !anyDuplicated(key(grids$full)), "no two cells with the same factor values")
ok(all(key(s1) %in% key(grids$full)) && nrow(grids$full) > nrow(s1), "full holds every stage1 cell and more")
ok(all(key(grids$stage2)[-1] %in% key(grids$full)) && !any(key(grids$stage2)[-1] %in% key(s1)), "stage2 holds only what full adds to stage1 (plus the centre)")
it <- fread(file.path(CH_DIR, "interactions.tsv"), colClasses = "character"); sp <- fread(file.path(CH_DIR, "specials.tsv"), colClasses = "character")
ok(all(c(it$factor_a, it$factor_b) %in% f$factor) && all(it$stage %in% c("stage1", "stage2")), "interactions.tsv names only factors of lib/grid_factors.tsv")
pairs <- paste(it$factor_a, it$factor_b)
ok(all(c("fam_share minority_share", "fst baseline_anc", "maf prevalence", "maf event_rate", "k_anc minority_share") %in% pairs) && all(paste("effect_pattern", c("effect_quant", "effect_binary", "effect_tte")) %in% pairs),
   "interactions.tsv holds the pairs INTERFACES.md section 2 names")
ok(all(c("clean", "felix_design", "small_minority_relatives") %in% sp$id) && sum(grepl("^fault_", sp$id)) >= 3, "specials.tsv: clean control, planted faults, FELIX design, small minority with relatives")
ok(sum(s1$design == "special") == sum(sp$stage == "stage1"), "stage1 holds every special cell tagged stage1")
ok(sum(grids$full$design == "special") == sum(sp$stage != "test") , "full: a special cell that an interaction also produces is still labelled special")
g2 <- suppressMessages(ch_make_grid(ch_read_design(ch_design_path("stage1"))))
ok(identical(g2, s1), "the same design twice gives the same grid")
g3 <- suppressMessages(ch_make_grid(ch_read_design(ch_design_path("tiny")), seed = 7L))
ok(all(g3$seed == "7") && identical(g3[, !"seed"], tiny[, !"seed"]), "--seed changes the seed column only")

wd <- function(lines) { p <- tempfile("design_", tmp, ".tsv"); writeLines(c("key\tvalue\twhat", lines), p); p }
ok(fails(ch_read_design(wd("set.maf\t0.2\t"))), "a design may not move the centre of a scientific factor (set.maf refused)")
ok(fails(ch_read_design(wd("colour\tblue\t"))), "an unknown design key is refused")
ok(fails(ch_read_design(wd(c("oat\tnone\t", "oat\tall\t")))), "a repeated design key is refused")
ok(fails(ch_read_design(wd("keep_data\tmaybe\t"))), "keep_data must be yes or no")
ok(fails(ch_make_grid(ch_read_design(wd("oat\tnot_a_factor:1\t")))), "oat with an unknown factor is refused")
ok(fails(ch_make_grid(ch_read_design(wd("oat\tn:many\t")))), "a step that is not a number is refused")
ok(fails(ch_make_grid(ch_read_design(wd("interactions\tI999\t")))), "an unknown interaction id is refused")
ok(fails(ch_make_grid(ch_read_design(wd("specials\tnope\t")))), "an unknown special id is refused")
bad_int <- file.path(tmp, "bad_int.tsv"); writeLines(c("id\tfactor_a\tsteps_a\tfactor_b\tsteps_b\tstage\twhat", "X\tk_anc\t7\tminority_share\t0.33\tstage1\tinvalid"), bad_int)
ok(fails(ch_make_grid(ch_read_design(wd("interactions\tX\t")), interactions = bad_int)), "an impossible cell (7 backgrounds x 33 % minority) stops the generator")
d1 <- suppressMessages(ch_make_grid(ch_read_design(wd(c("oat\tmaf:0.05|0.20|0.2\t")))))
ok(nrow(d1) == 2L, "a step equal to the centre, or repeated (0.20 and 0.2), does not make another cell")
d2 <- suppressMessages(ch_make_grid(ch_read_design(wd(c("oat\tmaf:0.20\t", "interactions\tI2a\t")))))
ok(sum(d2$design == "interaction") == 4L && attr(d2, "n_duplicates_dropped") == 0L, "interaction I2a (2 x 2 steps): four corner cells")

# ---- the command line of make_grid.R ---------------------------------------------------------------------------------------
o <- rs("make_grid.R", "--help"); ok(rc(o) == 0L && any(grepl("--preset", o)), "make_grid.R --help: exit 0")
o <- rs("make_grid.R", character(0)); ok(rc(o) != 0L, "make_grid.R without options fails")
o <- rs("make_grid.R", c("--preset", "tiny")); ok(rc(o) != 0L && any(grepl("--out", o)), "make_grid.R without --out fails and names it")
o <- rs("make_grid.R", c("--preset", "nope", "--out", file.path(tmp, "x.tsv"))); ok(rc(o) != 0L && !file.exists(file.path(tmp, "x.tsv")), "make_grid.R with an unknown preset fails and writes nothing")
gf <- file.path(tmp, "grid.tsv"); o <- rs("make_grid.R", c("--preset", "stage1", "--out", gf))
ok(rc(o) == 0L && nrow(ss_read_grid(gf)) == nrow(s1), "make_grid.R --preset stage1 writes a grid that ss_read_grid() accepts")
o <- rs("make_grid.R", c("--preset", "stage1", "--list")); ok(rc(o) == 0L && any(grepl(paste0("^cells\t", nrow(s1), "$"), o)), "make_grid.R --list prints the counts")

# ---- helpers ---------------------------------------------------------------------------------------------------------------
ok(ch_parse_mem("8G") == 8192L && ch_parse_mem("6000") == 6000L && ch_parse_mem("500M") == 500L && fails(ch_parse_mem("lots")), "ch_parse_mem: 8G, 6000, 500M; nonsense refused")
ok(ch_parse_time("90") == 90L && ch_parse_time("2:30:00") == 150L && fails(ch_parse_time("soon")), "ch_parse_time: minutes or H:MM:SS")
ok(ch_hms(150) == "2:30:00" && ch_hms(20) == "0:20:00", "ch_hms")
ok(identical(ch_md5(c("a", "b", "a")), ch_md5(c("a", "b", "a"))) && ch_md5("a") != ch_md5("b") && nchar(ch_md5("a")) == 32L && ch_md5("abc") == "900150983cd24fb0d6963f7d28e17f72", "ch_md5: the md5 of the text, vectorised")
r <- ch_stage_resources("analyse", "cmp_ext"); r1 <- ch_stage_resources("analyse", "engine_A"); r0 <- ch_stage_resources("simulate")
ok(r$cpus == 4L && r1$cpus == 1L && r0$cpus == 1L, "resources: one core per task, four for cmp_ext")
Sys.setenv(SS_EXT_THREADS = "8", SS_MEM_ANALYSE = "20G", SS_TIME_SIMULATE = "1:00:00")
ok(ch_stage_resources("analyse", "cmp_ext")$cpus == 8L && ch_stage_resources("analyse", "engine_A")$mem_mb == 20480L && ch_stage_resources("simulate")$time_min == 60L, "resources: SS_EXT_THREADS, SS_MEM_<STAGE>, SS_TIME_<STAGE> override the table")
Sys.unsetenv(c("SS_EXT_THREADS", "SS_MEM_ANALYSE", "SS_TIME_SIMULATE"))
Sys.setenv(SS_CPUS_ENGINE_A = "zero"); ok(fails(ch_stage_resources("analyse", "engine_A")), "resources: a bad override is an error, not ignored"); Sys.unsetenv("SS_CPUS_ENGINE_A")

# ---- timings and block size ------------------------------------------------------------------------------------------------
tm <- data.table(stage = c("simulate", "analyse", "analyse", "analyse", "meta", "analyse"), method_group = c(NA, "engine_A", "engine_A", "cmp_ext", NA, "engine_B"), task_key = "x", cell_id = "c00001", block = 1L,
                 n = c(4000, 4000, 10000, 4000, 4000, 4000), k_anc = 3L, m_all = 3020L, m_tested = 1020L, reps = 2L, cpus = 1L, wall_sec = c(100, 600, 2000, 300, 30, 99999), max_rss_kb = c(1e6, 2e6, 5e6, 3e6, 5e5, 1e6), exit = c(0, 0, 0, 0, 0, 1))
tf <- file.path(tmp, "timing.tsv"); ss_fwrite(tm, tf); tt <- ch_read_timing(tf)
ok(nrow(tt) == 5L, "ch_read_timing keeps successful tasks only (a failed task's time is not a measurement)")
# the cost model (O1, O2): seconds = wall0 (n/n0)^n_exp (m/m0)^m_exp reps/reps0; memory = rss0 + mem_mb_per_1k (n - n0)+ / 1000
b_A <- log(2000 / 600) / log(10000 / 4000); per1k_A <- (5e6 - 2e6) / 1024 / 6
sc <- ch_scaling(tt[tt$method_group %in% "engine_A"], "analyse", "engine_A")
ok(sc$n_exp_from == "timing" && isTRUE(all.equal(sc$n_exp, b_A)) && sc$mem_from == "timing" && isTRUE(all.equal(sc$mem_mb_per_1k, per1k_A)),
   sprintf("ch_scaling: two sample sizes >= %d a factor 2.5 apart -> n exponent (%.2f) and MB per 1,000 people (%.0f) read from the timing table", CH_FIT_MIN_N, b_A, per1k_A))
rs_A <- ch_stage_resources("analyse", "engine_A"); rs_X <- ch_stage_resources("analyse", "cmp_ext")
e <- ch_estimate(tt, "analyse", "engine_A", 4000, 3, 2040, 10)
ok(isTRUE(all.equal(e$sec, 600 * 2^rs_A$m_exp * 5)) && isTRUE(all.equal(e$mem_mb, 2e6 / 1024)), "ch_estimate: time grows with variants^m_exp and replicates; memory does NOT grow with variants (block streaming)")
ok(isTRUE(all.equal(ch_estimate(tt, "analyse", "engine_A", 9000, 3, 1020, 2)$sec, 2000 * 0.9^b_A)), "ch_estimate: scaled from the measured task nearest in sample size, by the fitted exponent")
e <- ch_estimate(tt, "analyse", "engine_A", 20000, 3, 1020, 2)
ok(isTRUE(all.equal(e$sec, 2000 * 2^b_A)) && isTRUE(all.equal(e$mem_mb, 5e6 / 1024 + per1k_A * 10)), "ch_estimate: memory = measured peak + MB per 1,000 people x the extra people")
e <- ch_estimate(tt, "analyse", "cmp_ext", 8000, 3, 1020, 2)
ok(isTRUE(all.equal(e$sec, 300 * 2^rs_X$n_exp)) && isTRUE(all.equal(e$mem_mb, 3e6 / 1024 + rs_X$mem_mb_per_1k * 4)) && e$n_exp_from == "resources.tsv",
   "ch_estimate: one sample size measured -> the stage's defaults of resources.tsv (n_exp, mem_mb_per_1k)")
ok(isTRUE(all.equal(ch_estimate(tt, "analyse", "engine_A", 1e5, 3, 1020, 2)$mem_mb, ch_estimate(tt, "analyse", "engine_A", 1e5, 3, 1e6, 2)$mem_mb)), "ch_estimate: 1,000x the variants, the same memory")
# O2: a tiny timing run extrapolated to the largest cell gives a sane memory request (the old model multiplied the
# peak by n x m: 714 MB x 33 x 20 = 470 GB for engine_B at n 10,000)
tiny <- data.table(stage = c("simulate", "analyse", "analyse", "analyse", "analyse", "meta"), method_group = c(NA, "engine_A", "engine_B", "cmp_r", "cmp_ext", NA), task_key = "x", cell_id = "c00001",
                   block = 1L, n = 300, k_anc = 3L, m_all = 110L, m_tested = 50L, reps = 2L, cpus = 1L, wall_sec = c(6, 190, 200, 11, 21, 9), max_rss_kb = c(225, 320, 714, 680, 230, 298) * 1024, exit = 0)
mem10k <- vapply(seq_len(nrow(tiny)), function(i) ch_estimate(tiny, tiny$stage[i], tiny$method_group[i], 10000, 7, if (tiny$stage[i] == "simulate") 3020 else 1020, 2)$mem_mb, 0)
ok(all(mem10k < 16000) && all(ceiling(1.5 * mem10k / 500) * 500 <= 16000) && mem10k[3] > 714 && mem10k[1] < 2000,
   sprintf("O2: a tiny timing (n 300) scaled to n 10,000: memory %s MB (engine and simulate requests under 16 GB)", paste(round(mem10k), collapse = ", ")))
# O1: requests and partition limits
ok(ch_request_time(1800) == 70L && ch_request_mem(1000) == 2000L && ch_request_mem(3000) == 4500L, "ch_request_time / ch_request_mem: 2 x estimate + 10 min, 1.5 x estimate in 500 MB steps")
fl <- ch_fit_limits(c(1000, 4000, 8000, 20000), c(1000, 1000, 1000, 15000), reps = c(10, 10, 1, 2), max_time_min = 180, max_mem_mb = 16000)
ok(identical(fl$reps, c(5L, 1L, 1L, 1L)) && identical(fl$time_bad, c(FALSE, FALSE, FALSE, TRUE)) && identical(fl$mem_bad, c(FALSE, FALSE, FALSE, TRUE)),
   "ch_fit_limits: 3 h -> 5 and 1 replicates per dataset where 10 do not fit; one replicate of 8000 s fits (x 1.25 + 10 min), of 20000 s does not; 15 GB x 1.1 > 16 GB")
fl0 <- ch_fit_limits(c(1000, 1e6), c(1, 1e6), reps = c(10, 3))
ok(identical(fl0$reps, c(10L, 3L)) && !any(fl0$time_bad) && !any(fl0$mem_bad), "ch_fit_limits without limits changes nothing")
ok(is.na(ch_estimate(tt, "analyse", "cmp_r", 4000, 3, 1020, 2)$sec), "ch_estimate: NA for a method group that was not measured (the planner then uses the default)")
# CPU seconds: scaled by the same factors from cpu_sec; a table without cpu_sec gives CPU = wall
tc <- copy(tt); tc$cpu_sec <- tc$wall_sec / 2; tc$cpu_sec[tc$method_group %in% "cmp_ext"] <- NA
ec <- ch_estimate(tc, "analyse", "engine_A", 9000, 3, 1020, 2); ew <- ch_estimate(tt, "analyse", "engine_A", 9000, 3, 1020, 2)
ok(isTRUE(all.equal(ec$cpu_sec, 1000 * 0.9^b_A)) && isTRUE(all.equal(ec$sec, ew$sec)) && is.na(ew$cpu_sec) &&
   is.na(ch_estimate(tc, "analyse", "cmp_ext", 8000, 3, 1020, 2)$cpu_sec) && !is.na(ch_estimate(tc, "analyse", "cmp_ext", 8000, 3, 1020, 2)$sec),
   "ch_estimate: CPU seconds scale cpu_sec by the wall's factors (half the wall here); without cpu_sec (or NA) cpu_sec is NA (the planner counts wall x cores); the wall estimate is unchanged")
ok(suppressWarnings(fails(ch_read_timing(file.path(tmp, "grid.tsv")))), "a file that is not a timing table is refused")
# the smoke design plans with the reference timing and keeps its own block size
ds <- ch_read_design(ch_design_path("smoke")); dt <- ch_read_design(ch_design_path("tiny")); d1 <- ch_read_design(ch_design_path("stage1"))
ok(ds$timing == "timing_reference.tsv" && ds$size_blocks == "no" && dt$timing == "none" && dt$size_blocks == "yes" && nrow(ch_read_timing(file.path(CH_DIR, ds$timing))) > 0 &&
   d1$timing == "timing_reference.tsv" && d1$size_blocks == "yes",
   "designs: smoke and stage1 have timing = timing_reference.tsv (a valid timing table; smoke keeps its blocks, size_blocks = no); the default is none / yes")
bd <- file.path(tmp, "bad_timing.tsv"); writeLines(c("key\tvalue", "what\tx", "timing\tno_such_file.tsv"), bd)
bs2 <- file.path(tmp, "bad_size.tsv"); writeLines(c("key\tvalue", "what\tx", "size_blocks\tmaybe"), bs2)
ok(fails(ch_read_design(bd)) && fails(ch_read_design(bs2)), "designs: a timing file that is not in chain/, or size_blocks other than yes / no, is refused")
reg0 <- ss_registry(); sw0 <- ss_sweeps(); ea <- reg0$method_id[reg0$method_group == "engine_A" & reg0$needs == ""]
ok(isTRUE(all.equal(ch_sweep_factor(reg0, sw0, "engine_A"), 1 + sum(vapply(sw0$methods, function(p) sum(grepl(p, ea)), 0L)) / length(ea))) && ch_sweep_factor(reg0, sw0, "engine_A") > 1,
   "ch_sweep_factor: (method calls + sweep calls) / method calls of the group")
ok(ch_sweep_factor(reg0, sw0, "cmp_ext") == 1 && ch_sweep_factor(reg0, sw0, "engine_A", "eng\\.mega\\.base") == 1 && ch_sweep_factor(reg0, sw0[0], "engine_A") == 1,
   "ch_sweep_factor: 1 for a group without swept methods, for a selection without them, and without sweeps")
run <- file.path(tmp, "run_sized")
o <- rs("plan.R", c("--action", "init", "--run_dir", run, "--preset", "stage1", "--backend", "local", "--method_groups", "engine_A,cmp_ext", "--timing", tf, "--target_min", "30", "--min_blocks", "5"))
ok(rc(o) == 0L && file.exists(file.path(run, "record", "block_sizing.tsv")), "plan.R init with --timing writes record/block_sizing.tsv")
if (file.exists(file.path(run, "record", "block_sizing.tsv"))) {
    bs <- fread(file.path(run, "record", "block_sizing.tsv")); g <- ss_read_grid(file.path(run, "grid.tsv"))
    ok(all(bs$replicates >= bs$reps_per_block_design * bs$n_blocks_design), "block sizing never lowers a cell's replicates")
    ok(all(bs$n_blocks >= 5L), "block sizing keeps --min_blocks datasets per cell")
    ok(all(bs$est_task_min <= 30 + 1e-9 | bs$reps_per_block == 1L), "block sizing: the slowest analysis task is within the target, or the block is one replicate")
    ok(identical(g$reps_per_block, as.integer(bs$reps_per_block)) && identical(g$n_blocks, as.integer(bs$n_blocks)), "the planned grid carries the new block sizes")
    # stage1 runs the rule-cutoff sweeps on the centre and the special cells: those tasks are counted longer
    fa <- ch_sweep_factor(ss_registry(), ss_sweeps(), "engine_A")
    plain <- which(g$stepped == "admix_spread")[1]; pb <- bs[plain]
    # engine_A of a cell of n 4000 and 2020 tested variants: 600 s x (2020 / 1020)^m_exp / 2 replicates per replicate
    prA <- 600 * (2020 / 1020)^rs_A$m_exp / 2; prX <- 300 * (2020 / 1020)^rs_X$m_exp / 2
    ok(g$n[plain] == 4000 && pb$reps_per_block == floor(1800 / prA) && pb$n_blocks == ceiling(200 / floor(1800 / prA)),
       sprintf("a cell without sweeps: %.0f s per replicate (engine_A, the slowest) -> %d replicates per dataset (got %d, %d datasets)", prA, as.integer(floor(1800 / prA)), pb$reps_per_block, pb$n_blocks))
    ta <- ch_tasks(run, "analyse")
    ok(all(ta$est_sec[ta$cell_id == g$cell_id[plain] & ta$method_group == "engine_A"] == round(prA * pb$reps_per_block)), "tasks/analyse.tsv est_sec comes from the timing table")
    centre <- bs[1]
    ok(isTRUE(all.equal(centre$sec_per_replicate, round(prA * fa, 1), tolerance = 1e-3)) && centre$reps_per_block == 1L && centre$n_blocks == 200L,
       sprintf("the centre cell also runs the sweeps: %.1f x longer per replicate -> 1 replicate per dataset, 200 datasets (got %d, %d)", fa, centre$reps_per_block, centre$n_blocks))
    ok(all(abs(ta$est_sec[ta$cell_id == "c00001" & ta$method_group == "engine_A"] - prA * fa) <= 1) &&
       all(ta$est_sec[ta$cell_id == "c00001" & ta$method_group == "cmp_ext"] == round(prX)), "est_sec of a sweep cell: longer for the swept group, unchanged for a group without swept methods")
}
# ---- the plan of a run -------------------------------------------------------------------------------------------------------
run <- file.path(tmp, "run_plan"); o <- rs("plan.R", c("--action", "init", "--run_dir", run, "--preset", "tiny", "--backend", "local"))
ok(rc(o) == 0L, "plan.R init --preset tiny")
tl <- lapply(setNames(nm = CH_STAGES), function(s) ch_tasks(run, s))
ok(nrow(tl$simulate) == 8L && nrow(tl$analyse) == 32L && nrow(tl$meta) == 8L && all(vapply(tl[c("smoke", "summarise", "report", "collect")], nrow, 0L) == 1L), "task lists: 8 datasets, 4 x 8 analyse tasks, 8 meta tasks, one task for each single stage")
ok(all(vapply(tl, function(t) identical(names(t)[1:6], c("task", "task_key", "cell_id", "block", "method_group", "est_sec")) && identical(t$task, seq_len(nrow(t))), NA)), "task lists start with the contract's six columns; task = row number")
ok(all(vapply(tl, function(t) identical(names(t), CH_TASK_COLS) && all(t$est_cpu_sec > 0), NA)), "task lists carry est_cpu_sec (CPU, for CPU-hours) beside est_sec (wall, for --time)")
old_tl <- file.path(run, "tasks", "meta.tsv"); keep_tl <- readLines(old_tl); ss_fwrite(tl$meta[, setdiff(CH_TASK_COLS, "est_cpu_sec"), with = FALSE], old_tl)
ok(isTRUE(all.equal(ch_tasks(run, "meta")$est_cpu_sec, ch_tasks(run, "meta")$est_sec * ch_tasks(run, "meta")$cpus)), "a task list written before est_cpu_sec is read with est_cpu_sec = est_sec x cpus"); writeLines(keep_tl, old_tl)
cst <- fread(file.path(run, "record", "cost.tsv"))
ok(identical(names(cst), c("stage", "method_group", "tasks", "cpu_hours", "wall_core_hours", "slowest_task_h")) && sum(cst$tasks) == 8L + 32L + 8L && any(grepl("CPU-hours from CPU seconds \\(wall-based: [0-9]+ core-hours\\)", o)),
   "plan.R init writes record/cost.tsv (CPU-hours and wall core-hours per stage and method group) and says the total is from CPU seconds")
ok(identical(tl$simulate$task_key[3], "c00002.b001") && identical(tl$analyse$task_key[9], "c00001.b001.engine_B") && identical(tl$meta$task_key, tl$simulate$task_key), "task keys as ss_task_key() makes them")
ok(all(vapply(CH_ANALYSE_GROUPS, function(g) identical(tl$analyse$block_row[tl$analyse$method_group == g], tl$simulate$block_row), NA)), "every analyse array lists the datasets in the simulate order (what aftercorr pairs)")
ok(!anyDuplicated(tl$analyse$input_hash[tl$analyse$block == 1L]) && length(unique(tl$simulate$input_hash)) == 4L, "input hashes: one per cell and method group, shared by a cell's blocks")
cfg <- ch_config(run); rr <- ss_read_kv(file.path(run, "record", "run.tsv"))
ok(cfg$preset == "tiny" && cfg$keep_data == "yes" && cfg$sweeps == "centre" && cfg$blocks == "8", "config.tsv records the resolved settings")
ok(all(c("run_id", "code_commit", "code_dirty", "grid_md5", "registry_md5", "seed", "preset", "backend", "submitted") %in% names(rr)) && rr$grid_md5 == ch_md5_file(file.path(run, "grid.tsv")), "record/run.tsv has the contract's keys and the grid's md5")
ok(file.exists(file.path(run, "record", "software.tsv")) && file.exists(file.path(run, "record", "applicability.tsv")), "record/software.tsv and applicability.tsv are written at planning time")
o <- rs("plan.R", c("--action", "init", "--run_dir", run, "--preset", "tiny")); ok(rc(o) != 0L, "plan.R init refuses a run directory that already holds a run")
o <- rs("plan.R", c("--action", "init", "--run_dir", file.path(tmp, "r2"), "--preset", "tiny", "--method_groups", "engine_Z")); ok(rc(o) != 0L, "an unknown method group is refused")
o <- rs("plan.R", c("--action", "init", "--run_dir", file.path(tmp, "r3"), "--preset", "tiny", "--methods", "eng\\.nothing\\..*")); ok(rc(o) != 0L, "a --methods pattern that matches no registered method is refused")
o <- rs("plan.R", c("--action", "init", "--run_dir", file.path(tmp, "r4"), "--preset", "tiny", "--traits", "height")); ok(rc(o) != 0L, "an unknown trait is refused")
# pending: array sizes, identical chunks, --max_tasks
pend <- function(stamp, ...) { o <- rs("plan.R", c("--action", "pending", "--run_dir", run, "--stamp", stamp, ...)); list(o = o, a = if (rc(o) == 0L) fread(file.path(run, "tasks", "pending", paste0(stamp, ".arrays.tsv"))) else NULL) }
p <- pend("t1")
ok(rc(p$o) == 0L && nrow(p$a) == 10L && identical(p$a$stage, c("smoke", "simulate", rep("analyse", 4), "meta", "summarise", "report", "collect")) && all(p$a$n_tasks[2:7] == 8L), "pending: 10 jobs for tiny, in dependency order, arrays of 8")
p <- pend("t2", "--array_max", "3")
ch <- p$a[p$a$stage %in% CH_BLOCK_STAGES]
ok(max(ch$chunk) == 3L && all(ch[, .(n = unique(n_tasks)), by = chunk]$n == c(3L, 3L, 2L)) && all(ch[, .N, by = chunk]$N == 6L), "pending --array_max 3: three chunks (3, 3, 2 tasks), six arrays each, split identically across stages")
rows <- function(a, st, grp, chk) { ..st <- st; x <- a[a$stage == ..st & a$chunk == chk]; if (!is.na(grp)) x <- x[x$method_group == grp]; as.integer(readLines(x$rows_file)) }
ok(identical(tl$analyse$block_row[rows(p$a, "analyse", "cmp_r", 2L)], tl$simulate$block_row[rows(p$a, "simulate", NA, 2L)]) && identical(rows(p$a, "meta", NA, 3L), rows(p$a, "simulate", NA, 3L)), "line i of every rows file of a chunk is the same dataset")
p <- pend("t3", "--max_tasks", "13"); ok(sum(p$a$n_tasks[p$a$stage %in% CH_BLOCK_STAGES]) == 12L && any(grepl("held=6", p$o)), "pending --max_tasks 13: two whole datasets (12 array tasks), six held back")
p <- pend("t4", "--max_tasks", "5"); ok(rc(p$o) != 0L, "pending --max_tasks below one dataset's tasks is refused")
p <- pend("t5", "--stages", "analyse"); ok(nrow(p$a) == 4L && all(p$a$stage == "analyse"), "pending --stages analyse: the four analyse arrays only")
p <- pend("bad stamp"); ok(rc(p$o) != 0L, "pending refuses a stamp that is not a plain name")
# done markers and the input hash
r1 <- tl$simulate[1]; d <- ss_data_dir(run, r1$cell_id, r1$block); dir.create(d, recursive = TRUE); writeLines("x", file.path(d, "_DONE"))
ss_mark_done(run, "simulate", r1$task_key, file.path(d, "_DONE"), list(input_hash = r1$input_hash))
ok(ch_task_done(run, "simulate", r1$task_key, r1$input_hash) && !ch_task_done(run, "simulate", r1$task_key, "another_hash"), "a done marker counts only with the task's current input hash")
writeLines("xx", file.path(d, "_DONE")); ok(!ch_task_done(run, "simulate", r1$task_key, r1$input_hash), "a done marker whose file changed size does not count")
writeLines("x", file.path(d, "_DONE"))
p <- pend("t6"); ok(!1L %in% rows(p$a, "simulate", NA, 1L) == FALSE && sum(p$a$n_tasks[p$a$stage == "simulate"]) == 8L, "a dataset with later tasks to do stays in every array (its finished simulate task exits at once)")
ok(identical(ch_tasks_done(run, "simulate", tl$simulate), c(TRUE, rep(FALSE, 7))), "ch_tasks_done is vectorised over a task list")

# the engine's disk null cache of a dataset (run_analyse.R / run_meta.R)
old_nc <- Sys.getenv("SS_ENGINE_CACHE_DIR", NA)
Sys.unsetenv("SS_ENGINE_CACHE_DIR"); a1 <- ch_null_cache_setting(run, "c00002", 3L)
Sys.setenv(SS_ENGINE_CACHE_DIR = "off"); a2 <- ch_null_cache_setting(run, "c00002", 3L)
Sys.setenv(SS_ENGINE_CACHE_DIR = file.path(run, "elsewhere")); a3 <- ch_null_cache_setting(run, "c00002", 3L)
if (is.na(old_nc)) Sys.unsetenv("SS_ENGINE_CACHE_DIR") else Sys.setenv(SS_ENGINE_CACHE_DIR = old_nc)
ok(a1 == file.path(run, "cache", "c00002", "b003") && a2 == "" && a3 == file.path(run, "elsewhere"),
   "engine null cache: <run>/cache/<cell>/b<BBB> by default, 'off' = memory only, a folder set by hand wins")
cat(sprintf("\n%d passed, %d failed\n", npass, nfail))
quit(status = if (nfail) 1L else 0L)
