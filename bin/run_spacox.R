#!/usr/bin/env Rscript
# ============================================================================
# run_spacox.R: SPACox (Bi et al. 2020, AJHG) for one chromosome of one stratum, the common-practice
# time-to-event test of the 2 x 2 comparison (bin/common_practice_gwas.sh; 10 Dec 2026)
# ============================================================================
#   run_spacox.R --pheno F --time_col C --event_col C --covariates a,b,PC1,... [--cox_strata C] --keep F --chrom C
#                (--bfile PREFIX | --vcf FILE --var_id_template T) --out_prefix P [--chunk 2000] [--min_mac 20] [--threads 1]
#
# 1. the null Cox model, SPACox::SPACox_Null_Model(Surv(time, event) ~ covariates [+ strata(C)]), on the samples of --keep;
#    with --vcf, --keep (FID IID) is matched on IID alone (plink2 imports a VCF without FIDs) and every variant gets the ID
#    --var_id_template (plink2 --set-all-var-ids, e.g. chr@:#:$r:$a, with --output-chr 26), the IDs of the hard-call set;
# 2. the variants of --chrom with MAC >= --min_mac among them (plink2 --mac), in chunks of --chunk: plink2 --export A
#    writes the dose of each variant's counted allele (named in the column header), SPACox::SPACox tests the chunk;
# 3. P.raw.tsv: SPACox's own output, untouched apart from the SNP column (its row names): MAF missing.rate
#    p.value.spa p.value.norm Stat Var z;
#    P.orient.tsv: ID, COUNTED (the allele plink2 counted), FREQ_COUNTED (its frequency on these samples, missing doses
#    set to the mean as SPACox does) and STAT_COUNTED (the score of the counted dose on the null model's martingale
#    residuals, coxph with the same formula). SPACox may code the genotype on its minor allele, so its Stat alone does
#    not say which allele the effect is for: convert compares SPACox's MAF with FREQ_COUNTED (STAT_COUNTED's sign only
#    breaks the tie at 0.5).
# bin/common_practice.R convert turns these into the standard table (BETA = Stat / Var on ALT, SE = 1 / sqrt(Var)).
# Refuses, naming it, when the R package SPACox or survival, or plink2, is missing.
# ============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
opt <- list(chunk = "2000", min_mac = "20", threads = "1")
i <- 1
while (i <= length(args)) { if (i == length(args)) stop("option ", args[i], " has no value"); opt[[sub("^--", "", args[i])]] <- args[i + 1]; i <- i + 2 }
for (k in c("pheno", "time_col", "event_col", "keep", "chrom", "out_prefix"))
    if (is.null(opt[[k]]) || !nzchar(opt[[k]])) stop("run_spacox.R: --", k, " is required")
if (is.null(opt$bfile) == is.null(opt$vcf)) stop("run_spacox.R: give exactly one of --bfile and --vcf")
for (p in c("SPACox", "survival"))
    if (!requireNamespace(p, quietly = TRUE))
        stop("common_practice: the R package ", p, " is not installed (", if (p == "SPACox") "SPACox, the common-practice time-to-event test: remotes::install_github('WenjianBI/SPACox')" else "survival",
             "); nothing was run. .libPaths(): ", paste(.libPaths(), collapse = ", "), call. = FALSE)
plink2 <- Sys.getenv("PLINK2", "plink2")
if (!nzchar(Sys.which(plink2))) stop("common_practice: plink2 is not on PATH (PLINK2=", plink2, "); nothing was run", call. = FALSE)
suppressPackageStartupMessages(library(survival))

ph <- fread(opt$pheno); ph[, IID := as.character(IID)]
covs <- if (is.null(opt$covariates) || !nzchar(opt$covariates)) character() else strsplit(opt$covariates, ",", fixed = TRUE)[[1]]
miss <- setdiff(c(opt$time_col, opt$event_col, covs), names(ph))
if (length(miss)) stop("run_spacox.R: ", opt$pheno, " lacks ", paste(miss, collapse = ", "))
op <- opt$out_prefix
keep_f <- opt$keep
if (!is.null(opt$vcf)) {
    if (is.null(opt$var_id_template) || !nzchar(opt$var_id_template)) stop("run_spacox.R: --vcf needs --var_id_template (e.g. chr@:#:$r:$a, with --output-chr 26)")
    # plink2 imports a VCF without FIDs: keep on IID alone
    k <- fread(opt$keep, header = FALSE, colClasses = "character")
    keep_f <- paste0(op, ".iid.keep"); writeLines(c("#IID", k[[ncol(k)]]), keep_f)
    geno_in <- c("--vcf", opt$vcf, "dosage=DS", "--set-all-var-ids", opt$var_id_template, "--output-chr", "26", "--new-id-max-allele-len", "1000")
} else geno_in <- c("--bfile", opt$bfile)
run_plink <- function(...) {
    a <- c(geno_in, "--keep", keep_f, "--threads", opt$threads, ...)
    out <- suppressWarnings(system2(plink2, shQuote(a), stdout = TRUE, stderr = TRUE))
    st <- attr(out, "status"); if (!is.null(st) && st != 0) stop("plink2 failed (exit ", st, "): plink2 ", paste(a, collapse = " "), "\n", paste(tail(out, 5), collapse = "\n"))
    invisible(out)
}
run_plink("--chr", opt$chrom, "--mac", opt$min_mac, "--write-snplist", "--out", paste0(op, ".mac"))
snps <- if (file.exists(paste0(op, ".mac.snplist"))) readLines(paste0(op, ".mac.snplist")) else character()
cat("run_spacox: chr", opt$chrom, ":", length(snps), "variant(s) with MAC >=", opt$min_mac, "\n")

sc <- if (is.null(opt$cox_strata) || !nzchar(opt$cox_strata)) character() else opt$cox_strata
if (length(sc) && !sc %in% names(ph)) stop("run_spacox.R: ", opt$pheno, " lacks the --cox_strata column ", sc)
rhs <- c(if (length(covs)) paste0("`", covs, "`"), if (length(sc)) paste0("strata(`", sc, "`)"))
form <- as.formula(paste0("Surv(`", opt$time_col, "`, `", opt$event_col, "`) ~ ", if (length(rhs)) paste(rhs, collapse = " + ") else "1"))
cat("run_spacox: null model", deparse1(form), "\n")
raw_all <- list(); orient_all <- list()
if (length(snps)) {
    chunks <- split(snps, ceiling(seq_along(snps) / as.integer(opt$chunk)))
    obj <- NULL; R <- NULL; gids <- NULL
    for (j in seq_along(chunks)) {
        f <- paste0(op, ".chunk", j)
        writeLines(chunks[[j]], paste0(f, ".ids"))
        run_plink("--extract", paste0(f, ".ids"), "--export", "A", "--out", f)
        g <- fread(paste0(f, ".raw"))
        gcols <- names(g)[-(1:6)]
        if (is.null(obj)) {
            gids <- as.character(g$IID)
            d <- ph[match(gids, IID)]
            if (anyNA(d$IID)) stop("run_spacox.R: ", sum(is.na(d$IID)), " sample(s) of --keep have no phenotype row")
            # the null model once per chromosome, on the genotype file's sample order
            obj <- SPACox::SPACox_Null_Model(form, data = as.data.frame(d), pIDs = d$IID, gIDs = gids)
            R <- residuals(coxph(form, data = as.data.frame(d)), type = "martingale")
        } else if (!identical(as.character(g$IID), gids)) stop("run_spacox.R: the sample order changed between chunks")
        G <- as.matrix(g[, gcols, with = FALSE]); rownames(G) <- gids
        ids <- sub("_[^_]+$", "", gcols); counted <- sub("^.*_", "", gcols)
        colnames(G) <- ids
        res <- SPACox::SPACox(obj, G)
        raw_all[[j]] <- data.table(SNP = rownames(res), as.data.table(as.data.frame(res)))
        Gi <- G; na_at <- which(is.na(Gi), arr.ind = TRUE)
        if (nrow(na_at)) Gi[na_at] <- colMeans(G, na.rm = TRUE)[na_at[, 2]]
        stat_c <- colSums((Gi - rep(colMeans(Gi), each = nrow(Gi))) * R)
        orient_all[[j]] <- data.table(ID = ids, COUNTED = counted, FREQ_COUNTED = colMeans(Gi) / 2, STAT_COUNTED = stat_c)
        unlink(paste0(f, c(".ids", ".raw", ".log")))
    }
}
raw <- if (length(raw_all)) rbindlist(raw_all) else data.table(SNP = character(), MAF = numeric(), missing.rate = numeric(), p.value.spa = numeric(),
                                                            p.value.norm = numeric(), Stat = numeric(), Var = numeric(), z = numeric())
fwrite(raw, paste0(op, ".raw.tsv"), sep = "\t", na = "NA", quote = FALSE)
fwrite(if (length(orient_all)) rbindlist(orient_all) else data.table(ID = character(), COUNTED = character(), FREQ_COUNTED = numeric(), STAT_COUNTED = numeric()),
       paste0(op, ".orient.tsv"), sep = "\t", na = "NA", quote = FALSE)
cat("run_spacox: chr", opt$chrom, ":", nrow(raw), "variant(s) tested ->", paste0(op, ".raw.tsv"), "\n")
