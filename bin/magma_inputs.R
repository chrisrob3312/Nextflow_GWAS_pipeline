#!/usr/bin/env Rscript
# ============================================================================
# magma_inputs.R: MAGMA's SNP-location and P-value files from a FULL per-variant GWAS table (MAGMA_ANNOTATE)
# ============================================================================
#   magma_inputs.R --sumstats <table[.gz]> --out <prefix> [--n <N>]
#
# Writes <prefix>.snploc.txt (SNP CHR BP, no header), <prefix>.pval.txt (SNP P [N], header) and
# <prefix>.magma_n.txt, the sample-size argument MAGMA_GENE passes after --pval:
#   ncol=N   when the table has a per-variant sample size (N, OBS_CT, n.obs, Nsample, N_total): MAGMA reads it per SNP
#   N=<n>    else from --n (meta.n, or params.magma_n)
# and stops, naming the columns it looked for, when it has neither: there is no default sample size (a wrong N
# changes every gene P value; the old N=1000 fallback was silent).
#
# Columns and the P column are read as the plots read them (bin/sumstats_utils.R read_sumstats_std): any layout,
# leading "## key=value" lines skipped, P_JOINT for a Tractor stratum table, P_TOTAL where the file's
# "## P_JOINT=" line says Fisher's combination (POOLED) or "not tested" (spagrm). A table with more than one
# STRATUM (the SLURM path's stacked Tractor tables) is refused: MAGMA takes one P per SNP, so give it one
# stratum's table. Rows without a P value in (0, 1] are left out and counted.
# ============================================================================
suppressPackageStartupMessages(library(data.table))
.this_dir <- tryCatch(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), error = function(e) ".")
.helper <- file.path(.this_dir, "sumstats_utils.R"); if (!file.exists(.helper)) .helper <- Sys.which("sumstats_utils.R")
if (!nzchar(.helper) || !file.exists(.helper)) stop("sumstats_utils.R not found next to this script or on PATH")
source(.helper)

a <- commandArgs(trailingOnly = TRUE)
arg <- function(k, default = NULL) { i <- match(k, a); if (is.na(i) || i == length(a)) default else a[i + 1] }
ss_path <- arg("--sumstats"); out <- arg("--out"); n_given <- arg("--n", "")
if (is.null(ss_path) || is.null(out)) stop("usage: magma_inputs.R --sumstats <table> --out <prefix> [--n <N>]")

# one stratum only
hdr <- names(fread(cmd = paste("zcat -f", shQuote(ss_path), "| grep -v '^##' | head -2")))
if ("STRATUM" %in% hdr) {
    st <- unique(fread(cmd = paste("zcat -f", shQuote(ss_path), "| grep -v '^##'"), select = "STRATUM")[[1]])
    if (length(st) > 1) stop("MAGMA: ", ss_path, " holds ", length(st), " strata (STRATUM: ", paste(head(st, 10), collapse = ", "),
                             "); MAGMA takes one P value per SNP: run it on one stratum's table")
}

ss <- read_sumstats_std(ss_path, drop_invalid = FALSE)
p_col <- attr(ss, "p_col")
n_all <- nrow(ss)
ok <- !is.na(ss$P) & ss$P > 0 & ss$P <= 1 & !is.na(ss$CHR) & !is.na(ss$POS)
ss <- ss[ok]
dup <- duplicated(ss$ID)
if (any(dup)) { cat("MAGMA: ", sum(dup), " repeated variant IDs: the first row of each kept\n", sep = ""); ss <- ss[!dup] }
if (nrow(ss) == 0) stop("MAGMA: no variant of ", ss_path, " has a P value in (0, 1] in column ", p_col)

n_cols <- c("N", "n", "n.obs", "OBS_CT", "N_total", "Nsample")
has_n <- "N" %in% names(ss) && any(is.finite(ss$N) & ss$N > 0)
if (has_n) {
    n_ok <- is.finite(ss$N) & ss$N > 0
    if (any(!n_ok)) { cat("MAGMA: ", sum(!n_ok), " variants without a sample size left out\n", sep = ""); ss <- ss[n_ok] }
    n_spec <- "ncol=N"
    pv <- data.table(SNP = ss$ID, P = ss$P, N = ss$N)
    n_note <- sprintf("per-variant sample size from the table (median %s)", format(median(ss$N)))
} else if (nzchar(n_given)) {
    n_num <- suppressWarnings(as.numeric(n_given))
    if (!is.finite(n_num) || n_num <= 0) stop("MAGMA: --n '", n_given, "' is not a positive number")
    n_spec <- paste0("N=", format(n_num, scientific = FALSE))
    pv <- data.table(SNP = ss$ID, P = ss$P)
    n_note <- sprintf("N = %s given (meta.n / params.magma_n): the table has no sample-size column", format(n_num))
} else {
    stop("MAGMA needs the GWAS sample size: ", ss_path, " has no sample-size column (looked for ",
         paste(n_cols, collapse = ", "), ") and no N was given. Set params.magma_n = <number of samples in this GWAS> ",
         "(or meta.n); there is no default.")
}

fwrite(data.table(SNP = ss$ID, CHR = ss$CHR, BP = ss$POS), paste0(out, ".snploc.txt"), sep = "\t", col.names = FALSE)
fwrite(pv, paste0(out, ".pval.txt"), sep = "\t")
writeLines(n_spec, paste0(out, ".magma_n.txt"))
cat(sprintf("MAGMA inputs: %d of %d variants (P column %s, format %s); sample size: %s\n",
            nrow(ss), n_all, p_col, attr(ss, "source_format"), n_note))
