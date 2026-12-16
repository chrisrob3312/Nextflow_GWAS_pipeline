#!/usr/bin/env Rscript
# sim_run_engine.R - run the REAL analysis engine (bin/tractor_genesis_adapter.R) on a
# simulated cohort written by simulate_admixed_cohort.py / sim_evaluate_methods.py --write-files,
# score it against the truth, and compare its p-values with the independent Python
# implementation (variant_results) when present.
#
#   bin/sim_run_engine.R --prefix results/simulations/het_amr10.rep1 --trait TRAIT --model binary \
#       --ancestries EUR,AFR,AMR --out results/simulations/engine/het_amr10
#
# Outputs
#   <out>.kinship.rds              dense pedigree kinship for the engine
#   <out>.phenotypes.tsv           phenotype file with sample_id and PC columns
#   <out>.tractor_genesis.tsv.gz   engine output (plus its usual side files)
#   <out>.engine_metrics.tsv       power / type-I error / lambda / per-ancestry bias of the engine
#   <out>.engine_vs_python.tsv     concordance of -log10 P between engine and Python evaluator
suppressPackageStartupMessages({
    library(optparse)
    library(data.table)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--prefix", type = "character", help = "simulated cohort prefix (…rep1)"),
    make_option("--trait", type = "character", default = "TRAIT"),
    make_option("--model", type = "character", default = "binary", help = "binary|quantitative|survival"),
    make_option("--ancestries", type = "character", default = "EUR,AFR,AMR"),
    make_option("--covariates", type = "character", default = "age,sex"),
    make_option("--n_pcs", type = "integer", default = 10),
    make_option("--mac_min", type = "integer", default = 10),
    make_option("--no_kinship", action = "store_true", default = FALSE, help = "run the engine without kinship (the 'ignore' handling)"),
    make_option("--python_results", type = "character", default = NULL,
                help = "variant_results file from sim_evaluate_methods.py (default: <prefix-without-.rep1>.variant_results.mixed.tsv.gz)"),
    make_option("--out", type = "character", help = "output prefix")
)))
if (is.null(opt$prefix) || is.null(opt$out)) stop("--prefix and --out are required")
dir.create(dirname(opt$out), showWarnings = FALSE, recursive = TRUE)
ancestries <- strsplit(opt$ancestries, ",")[[1]]

# ---- phenotype with sample_id and PCs ------------------------------------------------
pheno <- fread(paste0(opt$prefix, ".phenotypes.tsv"))
setnames(pheno, "IID", "sample_id")
dose <- NULL
for (anc in ancestries) {
    d <- fread(paste0(opt$prefix, ".ancdose.", anc, ".tsv.gz"))
    m <- as.matrix(d[, -(1:5)])
    dose <- if (is.null(dose)) m else dose + m
}
G <- t(dose)                                   # samples x variants (total dosage)
G <- G[match(pheno$sample_id, rownames(G)), , drop = FALSE]
p <- colMeans(G) / 2
keep <- p > 0.01 & p < 0.99
Z <- scale(G[, keep], center = TRUE, scale = sqrt(2 * p[keep] * (1 - p[keep])))
Z[is.na(Z)] <- 0
pcs <- prcomp(Z, center = FALSE, rank. = opt$n_pcs)$x
colnames(pcs) <- paste0("PC", seq_len(ncol(pcs)))
pheno <- cbind(pheno, pcs)
pheno_file <- paste0(opt$out, ".phenotypes.tsv")
fwrite(pheno, pheno_file, sep = "\t")

# ---- kinship -------------------------------------------------------------------------
kin_file <- NULL
if (!opt$no_kinship) {
    kt <- fread(paste0(opt$prefix, ".kinship.tsv"))
    ids <- pheno$sample_id
    K <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
    i <- match(kt$ID1, ids); j <- match(kt$ID2, ids)
    ok <- !is.na(i) & !is.na(j)
    K[cbind(i[ok], j[ok])] <- kt$kinship[ok]
    K[cbind(j[ok], i[ok])] <- kt$kinship[ok]
    diag(K) <- 0.5
    kin_file <- paste0(opt$out, ".kinship.rds")
    saveRDS(K, kin_file)
}

# ---- run the engine --------------------------------------------------------------------
engine <- Sys.which("tractor_genesis_adapter.R")
if (engine == "") engine <- file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))), "tractor_genesis_adapter.R")
model <- switch(opt$model, binary = "binary", quantitative = "quantitative", survival = "survival", stop("bad --model"))
covs <- paste(c(strsplit(opt$covariates, ",")[[1]], colnames(pcs)), collapse = ",")
cmd_args <- c("--tractor_prefix", opt$prefix, "--phenotype", pheno_file, "--trait", opt$trait,
              "--model", model, "--ancestries", opt$ancestries, "--covariates", covs,
              "--mac_min", opt$mac_min, "--output_prefix", opt$out)
if (model == "survival") cmd_args <- c(cmd_args, "--time_col", paste0(opt$trait, "_time"), "--event_col", paste0(opt$trait, "_status"))
if (!is.null(kin_file)) cmd_args <- c(cmd_args, "--kinship", kin_file)
cat("Running:", engine, paste(cmd_args, collapse = " "), "\n")
status <- system2(engine, cmd_args)
if (status != 0) stop("engine exited with status ", status)

# ---- score against truth ---------------------------------------------------------------
res <- fread(paste0(opt$out, ".tractor_genesis.tsv.gz"))
truth <- fread(paste0(opt$prefix, ".truth.tsv"))
res[, causal := ID %in% truth$ID]
null_chr <- setdiff(unique(res$CHR), res$CHR[1])
res[, nullset := if (length(null_chr)) CHR %in% null_chr else !causal]
alphas <- c(5e-8, 1e-6, 1e-5, 1e-4, 1e-3, 0.01, 0.05)
lambda <- function(p) { p <- p[is.finite(p) & p > 0 & p <= 1]; if (length(p) < 10) return(NA_real_); median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1) }
metrics <- list()
add <- function(method, metric, value) metrics[[length(metrics) + 1]] <<- data.table(method = method, metric = metric, value = value)
for (a in alphas) {
    add("tractor_engine", sprintf("power_%g", a), mean(res[causal == TRUE, P_JOINT] < a, na.rm = TRUE))
    add("tractor_engine", sprintf("t1e_%g", a), mean(res[nullset == TRUE, P_JOINT] < a, na.rm = TRUE))
}
add("tractor_engine", "lambda_gc", lambda(res[nullset == TRUE, P_JOINT]))
if ("P_HET" %in% names(res)) {
    add("tractor_engine", "het_detect_0.05", mean(res[causal == TRUE, P_HET] < 0.05, na.rm = TRUE))
    add("tractor_engine", "het_false_0.05", mean(res[nullset == TRUE, P_HET] < 0.05, na.rm = TRUE))
}
for (anc in ancestries) {
    bcol <- paste0("BETA_", anc); scol <- paste0("SE_", anc); tcol <- paste0("BETA_", anc)
    if (!bcol %in% names(res) || !tcol %in% names(truth)) next
    m <- merge(res[causal == TRUE, c("ID", bcol, scol), with = FALSE], truth[, c("ID", tcol), with = FALSE], by = "ID", suffixes = c("", ".true"))
    err <- m[[bcol]] - m[[paste0(tcol, ".true")]]
    add("tractor_engine", paste0("beta_bias_", anc), mean(err, na.rm = TRUE))
    add("tractor_engine", paste0("beta_rmse_", anc), sqrt(mean(err^2, na.rm = TRUE)))
    add("tractor_engine", paste0("ci95_coverage_", anc), mean(abs(err) <= 1.96 * m[[scol]], na.rm = TRUE))
}
metrics <- rbindlist(metrics)
fwrite(metrics, paste0(opt$out, ".engine_metrics.tsv"), sep = "\t")
print(metrics[metric %in% c("power_1e-05", "power_5e-08", "t1e_0.001", "lambda_gc")])

# ---- compare with the Python evaluator --------------------------------------------------
py_file <- opt$python_results
if (is.null(py_file)) {
    base <- sub("\\.rep1$", "", opt$prefix)
    cand <- paste0(base, ".variant_results.", c(if (opt$no_kinship) "ignore" else "mixed", "ignore", "mixed", "prune"), ".tsv.gz")
    cand <- cand[file.exists(cand)]
    if (length(cand)) py_file <- cand[1]
}
if (!is.null(py_file) && file.exists(py_file)) {
    py <- fread(py_file)
    cmp <- merge(res[, .(ID, P_JOINT)], py[, .(ID, tractor_P)], by = "ID")
    cmp[, `:=`(l_engine = -log10(P_JOINT), l_python = -log10(tractor_P))]
    ok <- is.finite(cmp$l_engine) & is.finite(cmp$l_python)
    out <- data.table(
        n_variants = sum(ok),
        pearson_neglog10P = cor(cmp$l_engine[ok], cmp$l_python[ok]),
        spearman_neglog10P = cor(cmp$l_engine[ok], cmp$l_python[ok], method = "spearman"),
        median_abs_diff_neglog10P = median(abs(cmp$l_engine[ok] - cmp$l_python[ok])),
        max_abs_diff_neglog10P = max(abs(cmp$l_engine[ok] - cmp$l_python[ok])),
        python_file = py_file
    )
    fwrite(out, paste0(opt$out, ".engine_vs_python.tsv"), sep = "\t")
    cat("\nEngine vs Python evaluator (-log10 P_JOINT):\n"); print(out)
    fwrite(cmp, paste0(opt$out, ".engine_vs_python.variants.tsv.gz"), sep = "\t")
} else {
    cat("\nNo Python variant_results found; skipped engine-vs-python comparison",
        "(run sim_evaluate_methods.py with --write-variant-results --write-files).\n")
}
cat("\nDone:", opt$out, "\n")
