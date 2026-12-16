#!/usr/bin/env Rscript
# ============================================================================
# simstudy/tests/contract_test.R: does this output meet simstudy/INTERFACES.md?
# ============================================================================
# Every builder runs it on what their code writes; the chain runs it in the smoke stage.
#   Rscript simstudy/tests/contract_test.R --self
#       builds the toy fixture dataset, runs the toy method through the runner, validates everything (no input needed)
#   Rscript simstudy/tests/contract_test.R --dataset <dir>[,<dir>...]
#   Rscript simstudy/tests/contract_test.R --results <file>[,<file>...] [--dataset <dir>]
#       with ONE --dataset, the result tables are also checked against it (variant ids, strata, replicates, K)
#   Rscript simstudy/tests/contract_test.R --grid <grid.tsv>
#   Rscript simstudy/tests/contract_test.R --summary_dir <run>/summary
#   Rscript simstudy/tests/contract_test.R --run_dir <run>
#       everything found under a run directory: grid.tsv, data/*/b*/, results/*/b*/*.results.tsv.gz (each against its
#       dataset when that is still on disk), summary/
# Prints one line per item checked ("ok" or "FAIL" with every problem) and "N passed, M failed"; exit 1 on any failure,
# 2 on a bad command line. Checking nothing is a failure.
# ============================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(here, "fixture.R"))
suppressPackageStartupMessages(library(optparse))
opt <- tryCatch(ss_parse_args(list(
    make_option("--self", action = "store_true", default = FALSE, help = "build the toy fixture and validate it end to end"),
    make_option("--dataset", type = "character", default = "", help = "dataset folder(s), comma-separated"),
    make_option("--results", type = "character", default = "", help = "result table(s), comma-separated"),
    make_option("--grid", type = "character", default = "", help = "a grid.tsv"),
    make_option("--summary_dir", type = "character", default = "", help = "a run's summary/ folder"),
    make_option("--run_dir", type = "character", default = "", help = "a run directory: check everything in it"),
    make_option("--shallow", action = "store_true", default = FALSE, help = "datasets: do not read every haplotype byte")),
    "Validate simulation-study outputs against simstudy/INTERFACES.md (see the header of this file)."),
    error = function(e) quit(status = 2))
sp <- function(x) if (nzchar(x)) strsplit(x, ",", fixed = TRUE)[[1]] else character(0)
npass <- 0L; nfail <- 0L
report <- function(what, prob) {
    if (!length(prob)) { npass <<- npass + 1L; cat("ok    ", what, "\n") }
    else { nfail <<- nfail + 1L; cat("FAIL  ", what, "\n"); cat(paste0("        - ", prob, "\n"), sep = "") }
}
reg <- ss_registry()
check_dataset <- function(d) report(paste("dataset", d), tryCatch(ss_validate_dataset(d, deep = !opt$shallow), error = function(e) conditionMessage(e)))
check_results <- function(f, ds = NULL) report(paste("results", f, if (!is.null(ds)) "(against its dataset)" else ""),
    tryCatch(ss_validate_results(ss_read_results(f), ds, reg), error = function(e) conditionMessage(e)))

if (opt$self) {
    tmp <- tempfile("ss_contract_"); on.exit(unlink(tmp, recursive = TRUE))
    d <- ss_data_dir(tmp, "c00001", 1); ss_make_fixture(d, seed = 20261216)
    check_dataset(d); ds <- ss_open_dataset(d)
    treg <- rbind(reg[0], data.table(method_id = "toy.total", family = "comparator", method_group = "cmp_r", mode = "A", analysis = "mega", traits = "quant,mrd,binary,tte",
                                     k_min = 2L, k_max = 7L, relatives = "none", requires = "", needs = "", file = "tests/fixture.R", fn = "ss_toy_method", args = "", note = "toy"))
    o <- ss_run_methods("toy.total", ds, reps = 1, registry = treg)
    report("toy method through ss_run_methods(): 4 traits, every call ok", c(if (nrow(o$calls) != 4) "expected 4 calls", if (any(o$calls$status != "ok")) paste("status:", unique(o$calls$status))))
    f <- file.path(ss_results_dir(tmp, "c00001", 1), "cmp_r.results.tsv.gz"); ss_write_results(o$results, f, ds)
    report(paste("results", f, "(against its dataset)"), ss_validate_results(ss_read_results(f), ds, treg))
    o2 <- suppressMessages(ss_run_methods(reg$method_id[reg$needs == ""], ds, traits = "quant", reps = 1))
    report(sprintf("every registered method without upstream (%d) yields a recorded status on the fixture", sum(reg$needs == "")),
           c(ss_validate_results(o2$results, ds, reg), if (nrow(o2$calls) != sum(reg$needs == "")) "a call went missing"))
    cat("      statuses now: ", paste(names(table(o2$calls$status)), table(o2$calls$status), sep = " x ", collapse = "; "), "\n")
    f0 <- ss_grid_factors(); g <- as.data.table(c(list(cell_id = "c00001", design = "centre", stepped = "none"), setNames(as.list(f0$centre), f0$factor)))
    gf <- file.path(tmp, "grid.tsv"); ss_fwrite(g, gf); report("the centre cell of grid_factors.tsv is a valid grid", tryCatch({ ss_read_grid(gf); character(0) }, error = function(e) conditionMessage(e)))
}
dsets <- sp(opt$dataset)
for (d in dsets) check_dataset(d)
ds1 <- if (length(dsets) == 1 && dir.exists(dsets) && !length(ss_validate_dataset(dsets, deep = FALSE))) ss_open_dataset(dsets) else NULL
for (f in sp(opt$results)) check_results(f, ds1)
if (nzchar(opt$grid)) report(paste("grid", opt$grid), tryCatch({ ss_read_grid(opt$grid); character(0) }, error = function(e) conditionMessage(e)))
if (nzchar(opt$summary_dir)) report(paste("summary", opt$summary_dir), ss_validate_summary_dir(opt$summary_dir))
if (nzchar(opt$run_dir)) {
    rd <- opt$run_dir; if (!dir.exists(rd)) ss_stop("run directory not found: ", rd)
    if (file.exists(file.path(rd, "grid.tsv"))) report(paste("grid", file.path(rd, "grid.tsv")), tryCatch({ ss_read_grid(file.path(rd, "grid.tsv")); character(0) }, error = function(e) conditionMessage(e)))
    dd <- Sys.glob(file.path(rd, "data", "c*", "b*")); for (d in dd) check_dataset(d)
    for (f in Sys.glob(file.path(rd, "results", "c*", "b*", "*.results.tsv.gz"))) {
        d <- file.path(rd, "data", basename(dirname(dirname(f))), basename(dirname(f)))
        check_results(f, if (file.exists(file.path(d, "_DONE"))) ss_open_dataset(d) else NULL)
    }
    if (dir.exists(file.path(rd, "summary"))) report(paste("summary", file.path(rd, "summary")), ss_validate_summary_dir(file.path(rd, "summary")))
}
cat(sprintf("\n%d passed, %d failed\n", npass, nfail))
if (npass + nfail == 0L) { message("ERROR: nothing was checked (give --self, --dataset, --results, --grid, --summary_dir or --run_dir; see --help)"); quit(status = 2) }
quit(status = if (nfail) 1L else 0L)
