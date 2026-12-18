#!/usr/bin/env Rscript

# ============================================================================
# Heritability and genetic-correlation wrappers (SLURM / interactive path)
# ============================================================================
# Every method here runs the published software (or our verified re-implementation of one step of
# it) and reads back only numbers that software wrote. A method whose tool or input is missing
# STOPS with an error; nothing falls back to another method, and no placeholder value is reported.
# Status of each method, with citations: docs/methods/HERITABILITY.md.
#
# METHODS (--method):
#   ldsc       Standard LD score regression (Bulik-Sullivan et al. 2015) with external LD scores.
#              Biased for admixed samples (LD differs by ancestry); kept for homogeneous strata.
#   cov_ldsc   cov-LDSC (Luo et al. 2021, Hum Mol Genet, PMID 33987664): in-sample LD scores with
#              the ancestry PCs regressed out of every SNP (bin/cov_ldsc_scores.py), then the
#              unchanged ldsc --h2 with those scores as --ref-ld-chr and --w-ld-chr.
#   greml      GCTA-GREML on a supplied GRM.
#   bolt_reml  BOLT-REML.
#   admix_rg   r_admix, the genetic correlation of causal effects across local-ancestry backgrounds
#              within two-way admixed individuals (Hou et al. 2023, Nat Genet, PMID 36941441),
#              run with admix-kit (Hou et al. 2024, Bioinformatics, PMID 38490256) and GCTA.
#              Quantitative traits only; h2 at rg = 1 is reported only when --admix_snp_info is
#              given (admix-kit's own scale factor).
#   s_ldxr     Stratified squared trans-ethnic genetic correlation (Shi et al. 2021, Nat Commun,
#              PMID 33597505) with huwenboshi/s-ldxr, for two ancestry-stratified GWAS that each
#              have a matching homogeneous reference panel. Refused for admixed strata.
#
# REMOVED (18 Dec 2026): 'local_ancestry_h2' summed squared Tractor betas per ancestry and called
# it h2. That is not a heritability estimator and the method name now stops with an explanation.
# Local-ancestry-based h2 (Zaitlen et al. 2014, PMID 25383972) is not implemented: its estimator
# for h2_gamma and its F_STC assumption have not been confirmed from the full text.
# ============================================================================

suppressPackageStartupMessages({
    library(data.table)
    library(optparse)
})

option_list <- list(
    make_option(c("--method"), type = "character", default = "cov_ldsc",
                help = "ldsc, cov_ldsc, greml, bolt_reml, admix_rg, s_ldxr [default: cov_ldsc]"),

    # summary-statistic methods (ldsc, cov_ldsc)
    make_option(c("--sumstats"), type = "character", default = NULL,
                help = "GWAS summary statistics (raw table, munged here; or an ldsc-munged .sumstats.gz, used as is)"),
    make_option(c("--sumstats_n"), type = "character", default = NULL,
                help = "Sample size for munging when the table has no N column"),
    make_option(c("--signed_col"), type = "character", default = NULL,
                help = "Effect column,null value for munging Tractor/POOLED tables (ldsc_helpers.py munge-prep --signed-col)"),
    make_option(c("--p_col"), type = "character", default = NULL,
                help = "P column for munging Tractor/POOLED tables (ldsc_helpers.py munge-prep --p-col)"),
    make_option(c("--merge_alleles"), type = "character", default = NULL,
                help = "ldsc: --merge-alleles SNP list; for cov_ldsc the in-sample .bim is used"),
    make_option(c("--ld_scores"), type = "character", default = NULL,
                help = "ldsc: external LD score prefix for --ref-ld-chr/--w-ld-chr"),
    make_option(c("--ldsc"), type = "character", default = NULL, help = "path to ldsc.py [default: on PATH]"),
    make_option(c("--munge"), type = "character", default = NULL, help = "path to munge_sumstats.py [default: on PATH]"),

    # cov-LDSC
    make_option(c("--bfile"), type = "character", default = NULL,
                help = "cov_ldsc: PLINK prefix of the GWAS samples' own genotypes (in-sample LD)"),
    make_option(c("--cov_file"), type = "character", default = NULL,
                help = "cov_ldsc: FID IID PC1 PC2 ... (the PCs used in the GWAS; every .fam sample needs a row)"),
    make_option(c("--ld_wind_cm"), type = "double", default = 20,
                help = "cov_ldsc: LD window in cM [default: 20, as cov-LDSC]"),
    make_option(c("--ld_wind_kb"), type = "double", default = NULL,
                help = "cov_ldsc: LD window in kb instead of cM (for a .bim without genetic map positions)"),
    make_option(c("--allow_unadjusted"), action = "store_true", default = FALSE,
                help = "cov_ldsc: allow running without --cov_file (in-sample LD scores, no covariates; logged)"),

    # individual-level methods
    make_option(c("--grm"), type = "character", default = NULL, help = "greml: GRM prefix"),
    make_option(c("--plink"), type = "character", default = NULL, help = "bolt_reml: PLINK prefix"),
    make_option(c("--phenotype"), type = "character", default = NULL, help = "Phenotype file"),
    make_option(c("--trait"), type = "character", default = NULL, help = "Trait column name (also the label in the result tables)"),
    make_option(c("--covariates"), type = "character", default = NULL, help = "Comma-separated covariate columns"),
    make_option(c("--qcovar"), type = "character", default = NULL, help = "greml: quantitative covariate file (GCTA format)"),
    make_option(c("--covar"), type = "character", default = NULL, help = "greml: discrete covariate file (GCTA format)"),
    make_option(c("--ancestry"), type = "character", default = "NA", help = "Ancestry / stratum label for the result tables"),

    # admix-kit r_admix
    make_option(c("--admix_pfile"), type = "character", default = NULL,
                help = "admix_rg: PLINK2 prefix with a .lanc beside it (admix-kit format; '@' = chromosome, 1-22)"),
    make_option(c("--trait_type"), type = "character", default = NULL,
                help = "admix_rg: quantitative (the only type accepted), binary, survival, ordinal"),
    make_option(c("--admix_snp_info"), type = "character", default = NULL,
                help = "admix_rg: admix-kit .snp_info (admix append-snp-info) for h2 at rg = 1"),
    make_option(c("--admix_maf"), type = "double", default = 0.005,
                help = "admix_rg: ancestry-specific MAF cutoff (admix-kit default 0.005)"),
    make_option(c("--admix_her_model"), type = "character", default = "mafukb",
                help = "admix_rg: mafukb, uniform, gcta, ldak (admix-kit default mafukb)"),

    # S-LDXR
    make_option(c("--sumstats2"), type = "character", default = NULL, help = "Second GWAS (s_ldxr population 2; ldsc/popcorn rg)"),
    make_option(c("--ancestry2"), type = "character", default = NULL, help = "s_ldxr: label of population 2 (--ancestry is population 1)"),
    make_option(c("--sldxr"), type = "character", default = NULL, help = "s_ldxr: path to s-ldxr.py"),
    make_option(c("--sldxr_python"), type = "character", default = "python2", help = "s_ldxr: Python 2.7 interpreter [default: python2]"),
    make_option(c("--sldxr_ref_ld"), type = "character", default = NULL, help = "s_ldxr: comma-separated --ref-ld-chr prefixes"),
    make_option(c("--sldxr_w_ld"), type = "character", default = NULL, help = "s_ldxr: --w-ld-chr prefix"),
    make_option(c("--sldxr_frq"), type = "character", default = NULL, help = "s_ldxr: two comma-separated --frqfile prefixes (pop1,pop2)"),
    make_option(c("--sldxr_annot"), type = "character", default = NULL, help = "s_ldxr: comma-separated --annot prefixes (same order as --sldxr_ref_ld)"),
    make_option(c("--sldxr_shrinkage"), type = "double", default = 0.5, help = "s_ldxr: --apply-shrinkage [default: 0.5, as the S-LDXR docs]"),
    make_option(c("--sldxr_homogeneous_labels"), type = "character", default = "EUR,AFR,EAS,SAS",
                help = paste("s_ldxr: the only stratum labels accepted as homogeneous populations; any other label",
                             "(admixed, pooled, AHI, HET, a new one) is refused [default: EUR,AFR,EAS,SAS]")),
    make_option(c("--sldxr_admixed_labels"), type = "character", default = NULL,
                help = "REMOVED 18 Dec 2026 (stops if given): the denylist let unlisted labels through; use --sldxr_homogeneous_labels"),

    # rg after an h2 method
    make_option(c("--estimate_rg"), action = "store_true", default = FALSE, help = "Estimate rg between --sumstats and --sumstats2"),
    make_option(c("--rg_method"), type = "character", default = "ldsc", help = "rg method: ldsc, popcorn, s_ldxr [default: ldsc]"),

    make_option(c("-o", "--output_prefix"), type = "character", default = "heritability", help = "Output prefix"),
    make_option(c("--threads"), type = "integer", default = 4, help = "Number of threads [default: 4]"),
    make_option(c("-v", "--verbose"), action = "store_true", default = FALSE, help = "Verbose output")
)

opt <- parse_args(OptionParser(
    option_list = option_list,
    prog = "estimate_heritability.R",
    description = "Heritability and genetic correlation with ancestry-aware methods (docs/methods/HERITABILITY.md)"
))

# run_checked(cmd, what, ...): run a shell command and stop when it exits non-zero (30 Nov 2026: the
# exit status of system() was not checked, so a failed external tool let the script go on, reading
# whatever files were or were not there)
run_checked <- function(cmd, what, ...) {
    rc <- system(cmd, ...)
    if (!identical(as.integer(rc), 0L)) stop(what, " failed (exit ", rc, "): ", cmd, call. = FALSE)
    invisible(0L)
}

fail <- function(...) stop(paste0(...), call. = FALSE)

# The directory of this script (bin/), for the helpers next to it when bin/ is not on PATH
script_dir <- local({
    a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else "."
})

# find_tool(name, given): the path given, else on PATH, else beside this script; "" when absent
find_tool <- function(name, given = NULL) {
    if (!is.null(given)) return(if (file.exists(given)) normalizePath(given) else "")
    p <- Sys.which(name)
    if (nzchar(p)) return(unname(p))
    p <- file.path(script_dir, name)
    if (file.exists(p)) normalizePath(p) else ""
}

need_tool <- function(name, given = NULL, why = "") {
    p <- find_tool(name, given)
    if (!nzchar(p)) fail(name, " not found", if (!is.null(given)) paste0(" at ", given) else " on PATH",
                         if (nzchar(why)) paste0(": ", why) else "", ". Nothing was estimated.")
    p
}

need_file <- function(path, what) {
    if (is.null(path) || !nzchar(path)) fail(what, " is required for --method ", opt$method)
    if (!file.exists(path)) fail(what, " not found: ", path)
    path
}

cat("\nHeritability estimation: method ", opt$method, "\n\n", sep = "")

# ============================================================================
# LDSC plumbing shared by ldsc and cov_ldsc
# ============================================================================
# munge_for_ldsc(): an ldsc-munged .sumstats.gz is used as is; any other table goes through
# bin/ldsc_helpers.py munge-prep (columns found by name; Tractor/POOLED refused without
# --signed_col/--p_col) and munge_sumstats.py, as the Nextflow LDSC_MUNGE process does.
# (Until 18 Dec 2026 run_ldsc called ldsc.py itself to munge, which ldsc does not do.)
munge_for_ldsc <- function(sumstats, out_prefix, merge_alleles) {
    if (grepl("\\.sumstats(\\.gz)?$", sumstats)) {
        cat("  Using the munged summary statistics as given: ", sumstats, "\n", sep = "")
        return(sumstats)
    }
    helpers <- need_tool("ldsc_helpers.py", why = "bin/ldsc_helpers.py prepares the munge input")
    munge <- need_tool("munge_sumstats.py", opt$munge, "ldsc's munge_sumstats.py (bioconda ldsc 1.0.1 or github.com/bulik/ldsc)")
    prep <- paste0(out_prefix, ".munge_input.tsv")
    args_file <- paste0(out_prefix, ".munge_args.txt")
    prep_cmd <- paste(shQuote(helpers), "munge-prep --input", shQuote(sumstats), "--output", shQuote(prep),
                      "--args-out", shQuote(args_file), "--log", shQuote(paste0(out_prefix, ".munge_prep.log")),
                      if (!is.null(opt$sumstats_n)) paste("--n", shQuote(opt$sumstats_n)) else "",
                      if (!is.null(opt$signed_col)) paste("--signed-col", shQuote(opt$signed_col)) else "",
                      if (!is.null(opt$p_col)) paste("--p-col", shQuote(opt$p_col)) else "")
    run_checked(prep_cmd, "ldsc_helpers.py munge-prep")
    munge_args <- trimws(paste(readLines(args_file), collapse = " "))
    munge_cmd <- paste(shQuote(munge), "--sumstats", shQuote(prep), "--out", shQuote(paste0(out_prefix, ".munged")),
                       munge_args, if (!is.null(merge_alleles)) paste("--merge-alleles", shQuote(merge_alleles)) else "")
    cat("  Munging summary statistics...\n")
    run_checked(munge_cmd, "munge_sumstats.py", ignore.stdout = !opt$verbose)
    unlink(prep)
    out <- paste0(out_prefix, ".munged.sumstats.gz")
    if (!file.exists(out)) fail("munge_sumstats.py wrote no ", out)
    out
}

# ldsc_h2(): ldsc.py --h2, then bin/ldsc_helpers.py parse-h2 reads LDSC's own log into a one-row
# table; a log without the h2 line stops the script (parse-h2 exits 1)
ldsc_h2 <- function(munged, ref_ld, w_ld, out_prefix, method) {
    ldsc <- need_tool("ldsc.py", opt$ldsc, "ldsc (bioconda ldsc 1.0.1 or github.com/bulik/ldsc, Python 2.7)")
    helpers <- need_tool("ldsc_helpers.py", why = "bin/ldsc_helpers.py parses the LDSC log")
    h2_cmd <- paste(shQuote(ldsc), "--h2", shQuote(munged), "--ref-ld-chr", shQuote(ref_ld),
                    "--w-ld-chr", shQuote(w_ld), "--out", shQuote(paste0(out_prefix, ".h2")))
    cat("  Estimating heritability (ldsc.py --h2)...\n")
    run_checked(h2_cmd, "ldsc.py --h2", ignore.stdout = !opt$verbose)
    tsv <- paste0(out_prefix, ".h2_results.tsv")
    parse_cmd <- paste(shQuote(helpers), "parse-h2 --log", shQuote(paste0(out_prefix, ".h2.log")),
                       "--trait", shQuote(if (is.null(opt$trait)) "trait" else opt$trait),
                       "--ancestry", shQuote(opt$ancestry), "--output", shQuote(tsv))
    run_checked(parse_cmd, "ldsc_helpers.py parse-h2")
    res <- fread(tsv, colClasses = "character")
    res[, method := method]
    setcolorder(res, c("method", setdiff(names(res), "method")))
    fwrite(res, tsv, sep = "\t")
    num <- function(x) suppressWarnings(as.numeric(x))
    list(method = method, h2 = num(res$h2_observed), se = num(res$h2_observed_se),
         intercept = num(res$intercept), table = tsv, log_file = paste0(out_prefix, ".h2.log"))
}

run_ldsc <- function() {
    cat("Standard LDSC with external LD scores.\n")
    cat("  WARNING: standard LDSC is biased for admixed samples (LD differs by ancestry); use cov_ldsc for them.\n\n")
    need_file(opt$sumstats, "--sumstats")
    if (is.null(opt$ld_scores)) fail("--ld_scores is required for --method ldsc")
    munged <- munge_for_ldsc(opt$sumstats, opt$output_prefix, opt$merge_alleles)
    ldsc_h2(munged, opt$ld_scores, opt$ld_scores, opt$output_prefix, "ldsc")
}

# ============================================================================
# cov-LDSC (Luo et al. 2021, PMID 33987664)
# ============================================================================
run_cov_ldsc <- function() {
    cat("cov-LDSC: in-sample LD scores with the covariates (PCs) regressed out, then ldsc --h2.\n\n")
    need_file(opt$sumstats, "--sumstats")
    if (is.null(opt$bfile)) fail("--bfile (the GWAS samples' own PLINK genotypes) is required for cov_ldsc")
    for (ext in c(".bed", ".bim", ".fam")) need_file(paste0(opt$bfile, ext), paste0("--bfile ", ext))
    if (is.null(opt$cov_file) && !opt$allow_unadjusted)
        fail("--cov_file (FID IID PC1 PC2 ...) is required for cov_ldsc: without covariates the in-sample LD scores ",
             "carry the admixture LD that cov-LDSC exists to remove. Pass --allow_unadjusted to run without them on purpose.")
    if (!is.null(opt$cov_file)) need_file(opt$cov_file, "--cov_file")
    # every tool is checked before any work starts
    py <- need_tool("python3", why = "bin/cov_ldsc_scores.py needs Python 3 with numpy")
    scores <- need_tool("cov_ldsc_scores.py", why = "bin/cov_ldsc_scores.py computes the cov-LD scores")
    need_tool("ldsc.py", opt$ldsc, "ldsc (bioconda ldsc 1.0.1 or github.com/bulik/ldsc, Python 2.7)")
    if (!grepl("\\.sumstats(\\.gz)?$", opt$sumstats)) {
        need_tool("munge_sumstats.py", opt$munge, "ldsc's munge_sumstats.py")
        need_tool("ldsc_helpers.py", why = "bin/ldsc_helpers.py prepares the munge input")
    }

    ld_prefix <- paste0(opt$output_prefix, ".covld.")
    wind <- if (!is.null(opt$ld_wind_kb)) paste("--ld-wind-kb", opt$ld_wind_kb) else paste("--ld-wind-cm", opt$ld_wind_cm)
    scores_cmd <- paste(shQuote(py), shQuote(scores), "--bfile", shQuote(opt$bfile), "--out", shQuote(ld_prefix), wind,
                        if (!is.null(opt$cov_file)) paste("--cov", shQuote(opt$cov_file)) else "")
    if (is.null(opt$cov_file)) cat("  NOTE: --allow_unadjusted: in-sample LD scores WITHOUT covariates (not cov-LDSC proper)\n")
    cat("  Computing cov-LD scores (", wind, ")...\n", sep = "")
    run_checked(scores_cmd, "cov_ldsc_scores.py")

    # ldsc --ref-ld-chr reads <prefix><chr>.l2.ldscore.gz for chromosomes 1-22: say which are missing before ldsc does
    have <- sub("\\.l2\\.ldscore\\.gz$", "", substring(basename(Sys.glob(paste0(ld_prefix, "*.l2.ldscore.gz"))),
                                                      nchar(basename(ld_prefix)) + 1))
    miss <- setdiff(as.character(1:22), have)
    if (length(miss)) fail("cov-LD scores were written for chromosome(s) ", paste(have, collapse = ","),
                           " but ldsc --ref-ld-chr reads chromosomes 1-22; missing: ", paste(miss, collapse = ","),
                           ". Give --bfile all 22 autosomes (chromosome codes 1-22).")

    # munge against the in-sample SNP list (SNP A1 A2 from the .bim)
    merge <- NULL
    if (!grepl("\\.sumstats(\\.gz)?$", opt$sumstats)) {
        bim <- fread(paste0(opt$bfile, ".bim"), header = FALSE, colClasses = "character")
        merge <- paste0(opt$output_prefix, ".covld.snplist")
        fwrite(data.table(SNP = bim$V2, A1 = bim$V5, A2 = bim$V6), merge, sep = "\t")
    }
    munged <- munge_for_ldsc(opt$sumstats, opt$output_prefix, merge)
    res <- ldsc_h2(munged, ld_prefix, ld_prefix, opt$output_prefix, "cov_ldsc")
    res$ld_scores <- ld_prefix
    res$covariates <- if (is.null(opt$cov_file)) "none" else opt$cov_file
    res$window <- wind
    res
}

# ============================================================================
# GCTA-GREML and BOLT-REML
# ============================================================================
run_greml <- function(grm, phenotype, trait, covariates, output_prefix) {
    cat("Running GCTA-GREML...\n")
    gcta_path <- Sys.which("gcta64")
    if (gcta_path == "") gcta_path <- Sys.which("gcta")
    if (gcta_path == "") fail("GCTA not found (gcta64 or gcta on PATH)")

    pheno_data <- fread(phenotype)
    pheno_out <- paste0(output_prefix, ".pheno")
    if ("FID" %in% names(pheno_data) && "IID" %in% names(pheno_data)) {
        pheno_gcta <- pheno_data[, .(FID, IID, pheno = get(trait))]
    } else if ("sample_id" %in% names(pheno_data)) {
        pheno_gcta <- pheno_data[, .(FID = sample_id, IID = sample_id, pheno = get(trait))]
    } else {
        id_col <- names(pheno_data)[1]
        pheno_gcta <- pheno_data[, .(FID = get(id_col), IID = get(id_col), pheno = get(trait))]
    }
    fwrite(pheno_gcta, pheno_out, sep = "\t", col.names = FALSE)

    cmd <- paste(gcta_path, "--grm", grm, "--pheno", pheno_out, "--reml", "--out", output_prefix, "--thread-num", opt$threads)
    if (!is.null(covariates)) {
        covar_cols <- strsplit(covariates, ",")[[1]]
        qcovar_out <- paste0(output_prefix, ".qcovar")
        if ("FID" %in% names(pheno_data)) {
            qcovar_data <- pheno_data[, c("FID", "IID", covar_cols), with = FALSE]
        } else {
            id <- pheno_data[[names(pheno_data)[1]]]
            qcovar_data <- cbind(data.table(FID = id, IID = id), pheno_data[, covar_cols, with = FALSE])
        }
        fwrite(qcovar_data, qcovar_out, sep = "\t", col.names = FALSE)
        cmd <- paste(cmd, "--qcovar", qcovar_out)
    }
    if (!is.null(opt$qcovar)) cmd <- paste(cmd, "--qcovar", opt$qcovar)
    if (!is.null(opt$covar)) cmd <- paste(cmd, "--covar", opt$covar)

    run_checked(cmd, "GCTA GREML", ignore.stdout = !opt$verbose)
    hsq_file <- paste0(output_prefix, ".hsq")
    if (!file.exists(hsq_file)) fail("GCTA wrote no ", hsq_file)
    hsq <- fread(hsq_file, fill = TRUE)
    print(hsq)
    h2_row <- hsq[Source == "V(G)/Vp"]
    if (nrow(h2_row) == 0) fail("no V(G)/Vp row in ", hsq_file)
    list(method = "greml", h2 = h2_row$Variance, se = h2_row$SE, n = hsq[Source == "n", Variance])
}

run_bolt_reml <- function(plink, phenotype, trait, output_prefix) {
    cat("Running BOLT-REML...\n")
    bolt_path <- Sys.which("bolt")
    if (bolt_path == "") fail("BOLT-LMM not found (bolt on PATH)")
    log_file <- paste0(output_prefix, ".bolt.log")
    cmd <- paste(bolt_path, "--bfile", plink, "--phenoFile", phenotype, "--phenoCol", trait, "--reml",
                 "--numThreads", opt$threads, ">", log_file, "2>&1")
    run_checked(cmd, "BOLT-REML")
    h2_line <- grep("Estimated h2", readLines(log_file), value = TRUE)
    if (length(h2_line) == 0) fail("no 'Estimated h2' line in ", log_file)
    cat("  ", h2_line[1], "\n")
    list(method = "bolt_reml", log_file = log_file, bolt_h2_line = h2_line[1])
}

# ============================================================================
# r_admix with admix-kit (Hou et al. 2023, PMID 36941441; admix-kit PMID 38490256)
# ============================================================================
run_admix_rg <- function() {
    cat("r_admix: correlation of causal effects across local ancestries (admix-kit genet-cor, GCTA REML).\n\n")
    tt <- opt$trait_type
    if (is.null(tt)) fail("--trait_type is required for admix_rg (quantitative is the only type accepted)")
    if (tt != "quantitative")
        fail("admix_rg refuses trait_type '", tt, "': admix-kit genet-cor fits GCTA REML (a linear mixed model) on a ",
             "quantile-normalised phenotype, which is not a model for ", tt, " outcomes. Time-to-event (EFS, OS) ",
             "and ordinal/binary traits have no verified r_admix method here (docs/methods/HERITABILITY.md).")
    need_file(opt$phenotype, "--phenotype")
    if (is.null(opt$trait)) fail("--trait is required for admix_rg")
    if (is.null(opt$admix_pfile)) fail("--admix_pfile is required for admix_rg")
    if (!opt$admix_her_model %in% c("mafukb", "uniform", "gcta", "ldak")) fail("--admix_her_model must be mafukb, uniform, gcta or ldak")

    pfiles <- if (grepl("@", opt$admix_pfile)) {
        p <- vapply(as.character(1:22), function(c) gsub("@", c, opt$admix_pfile, fixed = TRUE), "")
        p[file.exists(paste0(p, ".pgen"))]
    } else opt$admix_pfile
    if (length(pfiles) == 0) fail("no ", opt$admix_pfile, ".pgen for any chromosome 1-22")
    for (p in pfiles) for (ext in c(".pgen", ".pvar", ".psam", ".lanc"))
        need_file(paste0(p, ext), paste0("admix-kit input ", ext, " (make the .lanc with: admix lanc-convert --pfile <p> --rfmix <msp.tsv> --out <p>.lanc)"))
    if (!is.null(opt$admix_snp_info)) need_file(opt$admix_snp_info, "--admix_snp_info")

    admix <- need_tool("admix", why = "admix-kit (pip install admix-kit; Python >= 3.10)")
    # admix-kit looks for gcta64 on PATH, then in its cache, then DOWNLOADS one; an unrecorded binary is not allowed here
    need_tool("gcta64", why = "admix-kit runs GCTA REML; put a recorded gcta64 on PATH (admix-kit would otherwise download one at run time)")

    # phenotype file for genet-cor: ID, trait, covariates (tab-separated, header)
    ph <- fread(opt$phenotype)
    id_col <- if ("IID" %in% names(ph)) "IID" else if ("sample_id" %in% names(ph)) "sample_id" else names(ph)[1]
    covs <- if (is.null(opt$covariates)) character(0) else strsplit(opt$covariates, ",")[[1]]
    miss <- setdiff(c(opt$trait, covs), names(ph))
    if (length(miss)) fail("phenotype file has no column(s): ", paste(miss, collapse = ", "))
    pheno_out <- paste0(opt$output_prefix, ".admix_pheno.tsv")
    fwrite(ph[, c(id_col, opt$trait, covs), with = FALSE], pheno_out, sep = "\t")

    grm <- paste0(opt$output_prefix, ".admix_grm")
    if (length(pfiles) == 1) {
        run_checked(paste(shQuote(admix), "admix-grm --pfile", shQuote(pfiles), "--out-prefix", shQuote(grm),
                          "--maf-cutoff", opt$admix_maf, "--her-model", opt$admix_her_model), "admix admix-grm")
    } else {
        for (i in seq_along(pfiles))
            run_checked(paste(shQuote(admix), "admix-grm --pfile", shQuote(pfiles[i]),
                              "--out-prefix", shQuote(paste0(grm, ".part", names(pfiles)[i])),
                              "--maf-cutoff", opt$admix_maf, "--her-model", opt$admix_her_model), "admix admix-grm")
        run_checked(paste(shQuote(admix), "admix-grm-merge --prefix", shQuote(paste0(grm, ".part")),
                          "--out-prefix", shQuote(grm), "--n-part", length(pfiles)), "admix admix-grm-merge")
    }
    est_dir <- paste0(opt$output_prefix, ".admix_rg_est")
    run_checked(paste(shQuote(admix), "genet-cor --pheno", shQuote(pheno_out), "--grm-prefix", shQuote(grm),
                      "--out-dir", shQuote(est_dir), "--n-thread", opt$threads), "admix genet-cor")
    summ <- paste0(opt$output_prefix, ".admix_rg")
    sum_cmd <- paste(shQuote(admix), "summarize-genet-cor --est-dir", shQuote(est_dir), "--out-prefix", shQuote(summ),
                     if (!is.null(opt$admix_snp_info))
                         paste("--weight-file", shQuote(paste0(grm, ".weight.tsv")), "--freq-file", shQuote(opt$admix_snp_info)) else "")
    run_checked(sum_cmd, "admix summarize-genet-cor")
    read_admix_summary(paste0(summ, ".summary.json"), paste0(opt$output_prefix, ".admix_rg.tsv"))
}

# read_admix_summary(): bin/admix_rg_summary.py turns admix-kit's summary.json into a one-row table
# (only numbers admix-kit wrote; h2 at rg = 1 only when admix-kit computed it; a multi-interval
# HPDI flagged); the table is read back for the printed summary
read_admix_summary <- function(json, tsv) {
    py <- need_tool("python3", why = "bin/admix_rg_summary.py reads admix-kit's JSON")
    helper <- need_tool("admix_rg_summary.py", why = "bin/admix_rg_summary.py")
    run_checked(paste(shQuote(py), shQuote(helper), "--json", shQuote(json),
                      "--trait", shQuote(if (is.null(opt$trait)) "trait" else opt$trait),
                      "--ancestry", shQuote(opt$ancestry), "--output", shQuote(tsv)), "admix_rg_summary.py")
    x <- fread(tsv, colClasses = "character")
    num <- function(v) suppressWarnings(as.numeric(v))
    list(method = "admix_rg", rg_mode = num(x$rg_mode), rg_hpdi95 = x$rg_hpdi95, p_rg_eq_1 = num(x$p_rg_eq_1),
         h2 = if (!is.na(num(x$h2_at_rg1))) num(x$h2_at_rg1) else NULL, se = if (!is.na(num(x$h2_at_rg1))) num(x$h2_at_rg1_se) else NULL,
         status = x$status, table = tsv)
}

# ============================================================================
# S-LDXR (Shi et al. 2021, Nat Commun, PMID 33597505)
# ============================================================================
SLDXR_COLS <- c("ANNOT", "NSNP", "STD", "TAU1", "TAU1_SE", "TAU2", "TAU2_SE", "THETA", "THETA_SE",
                "HSQ1", "HSQ1_SE", "HSQ2", "HSQ2_SE", "GCOV", "GCOV_SE", "GCOR", "GCOR_SE", "GCORSQ", "GCORSQ_SE",
                "HSQ1_ENRICHMENT", "HSQ1_ENRICHMENT_SE", "HSQ2_ENRICHMENT", "HSQ2_ENRICHMENT_SE",
                "GCOV_ENRICHMENT", "GCOV_ENRICHMENT_SE", "GCORSQ_ENRICHMENT", "GCORSQ_ENRICHMENT_SE",
                "GCORSQ_ENRICHMENT_P", "GCOVSQ_DIFF", "GCOVSQ_DIFF_SE", "GCOVSQ_DIFF_P")

run_s_ldxr <- function(sumstats1 = opt$sumstats, sumstats2 = opt$sumstats2) {
    cat("S-LDXR: stratified squared trans-ethnic genetic correlation between two ancestry-stratified GWAS.\n\n")
    a1 <- opt$ancestry; a2 <- opt$ancestry2
    if (is.null(a2) || identical(a1, "NA")) fail("s_ldxr needs --ancestry (population 1) and --ancestry2 (population 2) labels")
    if (!is.null(opt$sldxr_admixed_labels))
        fail("--sldxr_admixed_labels was removed (18 Dec 2026): a denylist accepted any label it did not name (AHI, HET, ",
             "a new one) as homogeneous. Name the accepted populations with --sldxr_homogeneous_labels instead.")
    # An allowlist, so an unknown label fails closed (Shi et al. 2021 model two homogeneous populations)
    allowed <- toupper(trimws(strsplit(opt$sldxr_homogeneous_labels, ",")[[1]]))
    allowed <- allowed[nzchar(allowed)]
    bad <- c(a1, a2)[!toupper(c(a1, a2)) %in% allowed]
    if (length(bad))
        fail("s_ldxr refused for ", paste(bad, collapse = ", "), ": S-LDXR compares two populations each with its own ",
             "homogeneous LD reference panel; an admixed, pooled or unlisted stratum has no such panel (docs/methods/HERITABILITY.md). ",
             "Accepted labels (--sldxr_homogeneous_labels): ", paste(allowed, collapse = ", "), ".")
    if (identical(toupper(a1), toupper(a2))) fail("s_ldxr needs two different populations (got ", a1, " twice)")
    need_file(sumstats1, "--sumstats (population 1)"); need_file(sumstats2, "--sumstats2 (population 2)")
    for (f in c(sumstats1, sumstats2)) {
        h <- names(fread(f, nrows = 0))
        miss <- setdiff(c("SNP", "CHR", "BP", "A1", "A2", "Z", "N"), h)
        if (length(miss)) fail(f, " lacks S-LDXR's column(s) ", paste(miss, collapse = ", "),
                               " (it reads SNP CHR BP A1 A2 Z N; alleles consistent across the two populations)")
    }
    for (o in c("sldxr_ref_ld", "sldxr_w_ld", "sldxr_frq", "sldxr_annot"))
        if (is.null(opt[[o]])) fail("--", o, " is required for s_ldxr (LD scores, weights, MAF and annotation prefixes; see docs/methods/HERITABILITY.md)")
    frq <- strsplit(opt$sldxr_frq, ",")[[1]]
    if (length(frq) != 2) fail("--sldxr_frq needs two prefixes, population 1 then population 2")
    ref <- strsplit(opt$sldxr_ref_ld, ",")[[1]]; ann <- strsplit(opt$sldxr_annot, ",")[[1]]
    if (length(ref) != length(ann)) fail("--sldxr_ref_ld and --sldxr_annot must list the same number of prefixes, in the same order")
    if (!(opt$sldxr_shrinkage >= 0 && opt$sldxr_shrinkage <= 1)) fail("--sldxr_shrinkage must be between 0 and 1")
    sldxr <- need_tool("s-ldxr.py", opt$sldxr, "github.com/huwenboshi/s-ldxr (Python 2.7); give its path with --sldxr")
    py2 <- need_tool(opt$sldxr_python, why = "S-LDXR is tested with Python 2.7 (NumPy 1.15, pandas 0.23, pysnptools 0.3, SciPy 1.1, statsmodels 0.9)")

    out <- paste0(opt$output_prefix, ".s_ldxr.txt")
    cmd <- paste(shQuote(py2), shQuote(sldxr), "--gcor", shQuote(sumstats1), shQuote(sumstats2),
                 "--ref-ld-chr", paste(shQuote(ref), collapse = " "), "--w-ld-chr", shQuote(opt$sldxr_w_ld),
                 "--frqfile", paste(shQuote(frq), collapse = " "), "--annot", paste(shQuote(ann), collapse = " "),
                 "--apply-shrinkage", opt$sldxr_shrinkage, "--save-pseudo-coef", "--out", shQuote(out))
    run_checked(cmd, "s-ldxr.py --gcor", ignore.stdout = !opt$verbose)
    read_sldxr(out, a1, a2, paste0(opt$output_prefix, ".s_ldxr.tsv"))
}

# read_sldxr(): S-LDXR's output table (31 documented columns, one row per annotation) with the two
# population labels added. The first row is the first annotation given (the base annotation in the
# S-LDXR docs' baseline-LD-X model), so its HSQ1 / HSQ2 / GCOR are the genome-wide values only
# when that annotation is the all-SNP base annotation; the table says which annotation each row is.
read_sldxr <- function(path, a1, a2, tsv) {
    if (!file.exists(path)) fail("s-ldxr.py wrote no ", path)
    x <- fread(path)
    miss <- setdiff(SLDXR_COLS, names(x))
    if (length(miss)) fail(path, " lacks S-LDXR output column(s) ", paste(miss, collapse = ", "))
    if (nrow(x) == 0) fail(path, " has no rows")
    x[, `:=`(population1 = a1, population2 = a2, method = "s_ldxr")]
    setcolorder(x, c("method", "population1", "population2", SLDXR_COLS))
    fwrite(x, tsv, sep = "\t")
    first <- x[1]
    cat(sprintf("  S-LDXR %s vs %s: %d annotation rows; first row '%s': GCOR %.3f (SE %.3f)\n",
                a1, a2, nrow(x), first$ANNOT, first$GCOR, first$GCOR_SE))
    list(method = "s_ldxr", table = tsv, first_annot = first$ANNOT, gcor = first$GCOR, gcor_se = first$GCOR_SE)
}

# ============================================================================
# rg after an h2 method
# ============================================================================
estimate_rg_popcorn <- function(sumstats1, sumstats2, ld_scores1, ld_scores2, output_prefix) {
    cat("Estimating cross-ancestry genetic correlation (Popcorn)...\n")
    popcorn_path <- Sys.which("popcorn")
    # 18 Dec 2026: no silent switch to LDSC when Popcorn is absent (a different estimator, invalid across ancestries)
    if (popcorn_path == "") fail("popcorn not found on PATH: rg_method popcorn cannot run (no fallback to another method)")
    cmd <- paste(popcorn_path, "fit", "-g", sumstats1, "-G", sumstats2, "-l", ld_scores1, "-L", ld_scores2, "-o", output_prefix)
    run_checked(cmd, "Popcorn", ignore.stdout = !opt$verbose)
    cat("  Popcorn output written to ", output_prefix, "; this script does not parse it (read Popcorn's own output).\n", sep = "")
    list(method = "popcorn", output = output_prefix)
}

estimate_rg_ldsc <- function(sumstats1, sumstats2, output_prefix) {
    cat("Estimating genetic correlation (LDSC --rg)...\n")
    cat("  WARNING: LDSC rg assumes one LD structure: not valid across ancestries.\n")
    ldsc <- need_tool("ldsc.py", opt$ldsc, "ldsc")
    if (is.null(opt$ld_scores)) fail("--ld_scores is required for rg_method ldsc")
    cmd <- paste(shQuote(ldsc), "--rg", paste(sumstats1, sumstats2, sep = ","), "--ref-ld-chr", opt$ld_scores,
                 "--w-ld-chr", opt$ld_scores, "--out", paste0(output_prefix, ".rg"))
    run_checked(cmd, "LDSC --rg", ignore.stdout = !opt$verbose)
    log_file <- paste0(output_prefix, ".rg.log")
    rg_line <- grep("Genetic Correlation:", readLines(log_file), value = TRUE)
    if (length(rg_line) == 0) fail("no 'Genetic Correlation' line in ", log_file)
    cat("  ", rg_line[1], "\n")
    list(method = "ldsc_rg", log_file = log_file)
}

# ============================================================================
# Main
# ============================================================================
results <- switch(opt$method,
    ldsc      = run_ldsc(),
    cov_ldsc  = run_cov_ldsc(),
    greml     = {
        if (is.null(opt$grm)) fail("--grm required for GREML")
        if (is.null(opt$phenotype)) fail("--phenotype required for GREML")
        if (is.null(opt$trait)) fail("--trait required for GREML")
        run_greml(opt$grm, opt$phenotype, opt$trait, opt$covariates, opt$output_prefix)
    },
    bolt_reml = {
        if (is.null(opt$plink)) fail("--plink required for BOLT-REML")
        if (is.null(opt$phenotype)) fail("--phenotype required for BOLT-REML")
        if (is.null(opt$trait)) fail("--trait required for BOLT-REML")
        run_bolt_reml(opt$plink, opt$phenotype, opt$trait, opt$output_prefix)
    },
    admix_rg  = run_admix_rg(),
    s_ldxr    = run_s_ldxr(),
    local_ancestry_h2 = fail(
        "--method local_ancestry_h2 was removed (18 Dec 2026): it summed squared Tractor betas per ancestry, which is not ",
        "a heritability estimate. Use --method admix_rg (r_admix with admix-kit, Hou et al. 2023) for the cross-ancestry ",
        "correlation of causal effects in two-way admixed samples. Local-ancestry h2 (Zaitlen et al. 2014) is not ",
        "implemented (docs/methods/HERITABILITY.md)."),
    fail("Unknown method: ", opt$method)
)

if (opt$estimate_rg) {
    if (is.null(opt$sumstats2)) fail("--estimate_rg needs --sumstats2")
    results$rg <- switch(opt$rg_method,
        popcorn = estimate_rg_popcorn(opt$sumstats, opt$sumstats2, opt$ld_scores, opt$ld_scores, opt$output_prefix),
        ldsc    = estimate_rg_ldsc(opt$sumstats, opt$sumstats2, opt$output_prefix),
        s_ldxr  = run_s_ldxr(opt$sumstats, opt$sumstats2),
        fail("Unknown rg_method: ", opt$rg_method))
}

cat("\nRESULT (", results$method, ")\n", sep = "")
if (!is.null(results$h2) && length(results$h2) == 1 && !is.na(results$h2)) {
    cat(sprintf("  h2 = %.4f (SE %.4f)\n", results$h2, results$se))
}
if (!is.null(results$table)) cat("  table: ", results$table, "\n", sep = "")
saveRDS(results, paste0(opt$output_prefix, ".heritability.rds"))
cat("Results saved to: ", opt$output_prefix, ".heritability.rds\n", sep = "")
