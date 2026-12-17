#!/usr/bin/env Rscript
# ============================================================================
# simstudy/engine/run_gwas.R: the integrated engine from the command line (one dataset, one trait, one replicate)
# ============================================================================
#   Rscript simstudy/engine/run_gwas.R --dataset <dir> --trait quant|mrd|binary|tte --mode stratified|mega|local \
#       [--features melded] [--rep 1] [--out results.tsv.gz] [--settings file.tsv] [rule cutoffs]
# The same thing as the R function run_gwas() in engine.R (which the simulation driver calls through the registry);
# every option is an argument of that function. Writes the method-level result table (INTERFACES.md section 3.2 columns
# of a method function) as a tab-separated file; prints a short count of statuses. Exit 1 on any error.
# ============================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R"))
suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(
    make_option("--dataset", type = "character", default = "", help = "dataset folder (INTERFACES.md section 1)"),
    make_option("--trait", type = "character", default = "", help = "quant, mrd, binary or tte"),
    make_option("--mode", type = "character", default = "local", help = "stratified (one analysis per group), mega (everyone, total dose) or local (local-ancestry model) [%default]"),
    make_option("--features", type = "character", default = "melded", help = "base, spa, spamix, spamixlocal, spagrm, gatevar, groupvar, robust, firth, acat, melded, double (the negative control) or lagakos (test option) [%default]"),
    make_option("--rep", type = "integer", default = 1L, help = "phenotype replicate [%default]"),
    make_option("--out", type = "character", default = "", help = "output file (.tsv or .tsv.gz); default: no file, counts only"),
    make_option("--settings", type = "character", default = "", help = "optional key / value file (columns key, value) for arguments not given here"),
    make_option("--spa_cutoff", type = "double", default = NULL, help = "rule R1: saddlepoint when |z| is above this [2]"),
    make_option("--spa_skew_eps", type = "double", default = NULL, help = "rule R1: also when the skewness term of the tail is above this [off]"),
    make_option("--firth_events", type = "double", default = NULL, help = "rule R2: Firth refit when the carrier events are below this [10]"),
    make_option("--refit_p", type = "double", default = NULL, help = "rule R3: exact refit when a scan p is below this; 0 = no refit [1e-4]"),
    make_option("--bg_min_count", type = "double", default = NULL, help = "rule R5: a background with fewer minor-allele copies has no test of its own [10]"),
    make_option("--mac_min", type = "double", default = NULL, help = "variants below this minor allele count are not tested [10]"),
    make_option("--groupvar_p", type = "double", default = NULL, help = "rule R6 (melded, quantitative): per-group residual variance when the Brown-Forsythe p of equal spread is below this [0.01]"),
    make_option("--dosage", action = "store_true", default = FALSE, help = "read haplotype dosages instead of hard calls"),
    make_option("--null_backend", type = "character", default = "auto", help = "auto, fallback or coxme [%default]")),
    "Run the integrated engine on one simulated dataset (see the header of this file and simstudy/engine/README.md).", required = c("dataset", "trait"))
source(file.path(SS_ROOT, "engine", "engine.R"))
a <- list(dataset = opt$dataset, trait = opt$trait, rep = opt$rep, mode = opt$mode, features = opt$features, dosage = isTRUE(opt$dosage), null_backend = opt$null_backend)
for (k in c("spa_cutoff", "spa_skew_eps", "firth_events", "refit_p", "bg_min_count", "mac_min", "groupvar_p")) if (!is.null(opt[[k]])) a[[k]] <- opt[[k]]
if (nzchar(opt$settings)) a$settings <- opt$settings
res <- do.call(run_gwas, a)
if (inherits(res, "ss_status")) { cat("status:", res$status, res$reason, "\n"); quit(status = 0) }
if (nzchar(opt$out)) ss_fwrite(res, opt$out)
print(res[, .N, by = .(stratum, test, status)][order(stratum, test, status)])
ss_log("run_gwas: ", nrow(res), " rows", if (nzchar(opt$out)) paste0(" -> ", opt$out))
