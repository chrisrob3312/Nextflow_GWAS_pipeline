#!/usr/bin/env Rscript
# simstudy/comparators/probe.R: which comparator programs can this machine run? One row per tool, with path, version
# and, for a tool that is not installed, the reason. The chain calls it once per job and keeps the table in the run
# record; a wrapper never runs a tool the probe did not find (it returns the status not_installed instead).
#   Rscript simstudy/comparators/probe.R [--out probe.tsv] [--matrix] [--K 3]
suppressPackageStartupMessages(library(optparse))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, "..")); source(file.path(SS_ROOT, "lib", "ss_lib.R"))
opt <- ss_parse_args(list(
    make_option("--out", type = "character", default = "", help = "also write the probe table to this file (tab-separated)"),
    make_option("--matrix", action = "store_true", default = FALSE, help = "also print the applicability matrix of the comparator and meta methods (method x trait: ok / not_applicable / not_installed)"),
    make_option("--K", type = "integer", default = 3L, help = "number of local-ancestry backgrounds for --matrix [default %default]")),
    "Availability of the comparator programs (simstudy/comparators/) and MR-MEGA on this machine.\nPrograms are looked up on PATH or through SS_TOOL_<NAME> (e.g. SS_TOOL_REGENIE, SS_TOOL_RUN_TRACTOR_PY, SS_TOOL_FELIXLA).")
sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())
pt <- ss_cmp_probe_table()
pt[, checked := format(Sys.time(), "%F %T")]; pt[, node := Sys.info()[["nodename"]]]
print(pt[, .(tool, status, version, path, detail)], nrows = 100)
if (nzchar(opt$out)) { ss_fwrite(pt, opt$out); cat("written:", opt$out, "\n") }
if (isTRUE(opt$matrix)) { reg <- ss_registry(); m <- ss_applicability_matrix(reg[family %in% c("comparator", "meta")], K = opt$K); print(m, nrows = 200) }
cat(sprintf("%d of %d installed\n", sum(pt$status == "installed"), nrow(pt)))
