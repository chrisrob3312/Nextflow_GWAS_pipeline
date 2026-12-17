#!/usr/bin/env Rscript
# TEST STUB of simstudy/report/summarise.R (tests/chain only): honours --run_dir and writes the files the chain checks for.
SS_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(make_option("--run_dir", type = "character")), "TEST STUB summarise", required = "run_dir")
what <- "summarise"
if (identical(Sys.getenv("SS_STUB_FAIL_REPORT"), what)) ss_stop("planted failure (SS_STUB_FAIL_REPORT)")
if (what == "summarise") {
    files <- Sys.glob(file.path(opt$run_dir, "results", "c*", "b*", "*.calls.tsv"))
    calls <- if (length(files)) rbindlist(lapply(files, ss_fread)) else NULL
    for (nm in names(SS_SUMMARY_SPECS)) { d <- as.data.table(setNames(replicate(length(SS_SUMMARY_SPECS[[nm]]), character(0), simplify = FALSE), SS_SUMMARY_SPECS[[nm]]))
        if (nm == "status" && !is.null(calls)) d <- calls[, .(n_calls = .N), by = .(cell_id, method_id, trait, mode, analysis, status)]
        ss_fwrite(d, file.path(opt$run_dir, "summary", paste0(nm, ".tsv"))) }
} else if (what == "plots") { dir.create(file.path(opt$run_dir, "plots"), showWarnings = FALSE); writeLines("stub", file.path(opt$run_dir, "plots", "stub.txt"))
} else { dir.create(file.path(opt$run_dir, "report"), showWarnings = FALSE); writeLines(c("# REPORT (test stub)", ""), file.path(opt$run_dir, "report", "REPORT.md")) }
