# ============================================================================
# simstudy/lib/ss_lib.R: the shared helpers of the simulation study (source this one file)
# ============================================================================
# Every script and every builder's code starts with
#     source(file.path(SS_ROOT, "lib", "ss_lib.R"))        # SS_ROOT = the simstudy/ folder
# or, from a script, the two lines of simstudy/INTERFACES.md section 0. It loads, in order:
#   constants.R   status values, trait ids, test names, result-table columns
#   util.R        logging, argument parsing, atomic writes, seeds, tool lookup, done markers
#   dataset.R     the simulated dataset on disk: writer pieces, reader, validator
#   results.R     the standard long result table: constructor, validator, writer, reader
#   registry.R    the method registry (registry.tsv), applicability, the one runner ss_run_method()
#   grid.R        the cell grid: factor table (grid_factors.tsv), validator
# Needs data.table and Matrix; optparse only for ss_parse_args(). Nothing here fits a model.
# ============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
if (!exists("SS_ROOT")) SS_ROOT <- local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    env <- Sys.getenv("SS_ROOT", "")
    if (nzchar(env)) normalizePath(env) else if (length(f)) {
        d <- dirname(normalizePath(f[1])); while (!file.exists(file.path(d, "lib", "ss_lib.R")) && dirname(d) != d) d <- dirname(d)
        if (!file.exists(file.path(d, "lib", "ss_lib.R"))) stop("ss_lib.R: cannot find the simstudy/ folder above ", f[1], "; set SS_ROOT")
        d
    } else stop("ss_lib.R: set SS_ROOT (the simstudy/ folder) before sourcing it")
})
SS_REPO <- normalizePath(file.path(SS_ROOT, ".."))          # the repository (bin/ lives here)
for (.f in c("constants.R", "util.R", "dataset.R", "results.R", "registry.R", "grid.R")) source(file.path(SS_ROOT, "lib", .f))
rm(.f)
