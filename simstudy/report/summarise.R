#!/usr/bin/env Rscript
# ============================================================================
# simstudy/report/summarise.R: result tables -> summary tables and verdicts (INTERFACES.md section 4)
# ============================================================================
#   Rscript simstudy/report/summarise.R --run_dir <run>                    every cell, then the study tables
#   Rscript simstudy/report/summarise.R --run_dir <run> --workers 8        cells in parallel on one node
#   Rscript simstudy/report/summarise.R --run_dir <run> --cell_id c00012   one cell only (an array task); no study tables
#   Rscript simstudy/report/summarise.R --run_dir <run> --merge_only       the study tables from the cells already summarised
# Reads   <run>/results/<cell>/b<BBB>/*.results.tsv.gz and *.calls.tsv, <run>/data/<cell>/b<BBB>/{variants,truth,samples}.tsv,
#         <run>/grid.tsv, the pass rules and control definitions (pass_rules.tsv, controls.tsv: the run's code snapshot
#         when it has one, else this folder; fixed BEFORE results are read, md5 recorded in summary_info.tsv).
# Writes  <run>/summary/cells/<cell>/ and <run>/summary/ (tables listed at the top of report_lib.R).
# A cell is summarised again only when one of its result tables or the rules file is newer than its summary (--force: always).
# Memory: one chunk of one result table at a time (--chunk_rows lines). Exit 1 on any error; a cell or method without
# results is not an error: it is listed in cells.tsv, status.tsv, scoreboard.tsv and notes.tsv.
# ============================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, "..")); source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(here, "report_lib.R"))
suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(
    make_option("--run_dir", type = "character", help = "the run directory"),
    make_option("--cell_id", type = "character", default = "", help = "summarise only these cells (comma-separated); the study tables are not rebuilt"),
    make_option("--merge_only", action = "store_true", default = FALSE, help = "rebuild the study tables from the cells already summarised"),
    make_option("--workers", type = "integer", default = 1L, help = "cells summarised at once on this node [1]"),
    make_option("--force", action = "store_true", default = FALSE, help = "summarise every cell again"),
    make_option("--pass_rules", type = "character", default = "", help = "pass rules file [the run's code snapshot, else simstudy/report/pass_rules.tsv]"),
    make_option("--controls", type = "character", default = "", help = "control definitions [the run's code snapshot, else simstudy/report/controls.tsv]"),
    make_option("--chunk_rows", type = "double", default = 2e6, help = "result rows held in memory at once [2e6]")),
    "Summaries of the simulation study: type I error, lambda, power (nominal and at matched type I error), effect estimates,\nrule firing, clean-control and planted-fault checks, and the verdict of every pass rule.", required = "run_dir")
if (opt$merge_only && nzchar(opt$cell_id)) ss_stop("--merge_only and --cell_id exclude each other")
if (opt$workers < 1 || opt$chunk_rows < 1000) ss_stop("--workers must be >= 1 and --chunk_rows >= 1000")
cells <- if (nzchar(opt$cell_id)) strsplit(opt$cell_id, ",", fixed = TRUE)[[1]] else NULL
if (opt$merge_only) cells <- character(0)
rp_summarise(opt$run_dir, cells = cells, merge = !nzchar(opt$cell_id), workers = opt$workers, force = opt$force, pass_rules = opt$pass_rules, controls = opt$controls, chunk_rows = opt$chunk_rows)
