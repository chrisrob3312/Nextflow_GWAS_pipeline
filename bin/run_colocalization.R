#!/usr/bin/env Rscript

# ============================================================================
# Multi-Method Colocalization Workflow
# ============================================================================
# Comprehensive colocalization analysis for GWAS-QTL integration
#
# PARALLEL METHODS (not hierarchical - each handles its own MTC):
#
# 1. coloc.susie (per QTL type individually)
#    - Fine-mapping based colocalization
#    - Tests eQTL, sQTL, pQTL, mQTL, caQTL, hQTL separately
#    - Bayesian framework handles multiple testing
#
# 2. HyPrColoc (multi-trait)
#    - Tests if multiple QTLs share the same causal variant
#    - Run on ALL QTL types simultaneously
#
# 3. SMR (--methods smr): the single-SNP SMR test (Zhu et al. 2016, Nat Genet 48:481, PMID 27019110) at
#    each (dataset, gene)'s lead QTL variant, computed here; no HEIDI test. Only a lead variant with
#    QTL p < --smr_peqtl (5e-8, the SMR software's --peqtl-smr default and the instrument threshold of the
#    paper) is an instrument; BH FDR within each QTL type over those rows alone, the others are kept with
#    instrument_ok = FALSE and are never significant.
#    (Until 18 Dec 2026 this ran under the name "opera" whenever the opera program was missing.)
#
# 4. OPERA (--methods opera): the OPERA program itself (Wu et al. 2023, Cell Genomics, PMID 37601976),
#    run through bin/opera_tools.py: BESD from each QTL dataset, the GWAS as .ma, the LD reference of the
#    stratum's ancestry (--geno), stage 1 (--estimate-pi) then stage 2; its PPA and HEIDI p-values are
#    parsed from OPERA's own files. No OPERA program or LD reference: the run stops (no fallback).
#
# --mode related_traits (18 Dec 2026): MRD level, EFS and OS of ONE stratum together (the same children
#    in every trait): HyPrColoc with sample.overlap = all 1 and trait.cor = the traits' null-z correlation,
#    and/or mvSuSiE (mvsusieR::mvsusie_rss) with that correlation as its residual correlation.
#    bin/related_traits_coloc.R; docs/methods/RELATED_TRAITS_COLOC.md.
#
# QTL MEGASET: Draws from curated_qtl_sources.yml containing:
#   - eQTL: eQTLGen, GTEx, OneK1K, DICE, BLUEPRINT, MESA, etc.
#   - sQTL: GTEx, AFGR, AIDA
#   - mQTL: GoDMC, GENOA, BLUEPRINT
#   - pQTL: UK Biobank, deCODE, ARIC, Fenland
#   - caQTL: AFGR, DICE, snATAC PBMC
#   - hQTL: BLUEPRINT H3K27ac/H3K4me1, Roadmap
#
# USES COHORT-SPECIFIC LD (not reference panels)
# ============================================================================

suppressPackageStartupMessages({
    library(data.table)
    library(optparse)
})
# gwas_standardize, qtl_standardize, match_gwas_qtl, coloc_extract (from this script's directory)
local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    source(file.path(if (length(f) > 0) dirname(normalizePath(f[1])) else "bin", "coloc_match.R"))
})

# Check for colocalization packages: installed, not loaded. Loading here would fix susieR's version for the
# whole session before --mode related_traits can put its own library (newer susieR, for mvsusieR) first;
# coloc:: / susieR:: / hyprcoloc:: below load each one when it is first used.
has_pkg <- function(p) nzchar(system.file(package = p))
has_coloc <- has_pkg("coloc")
has_susie <- has_pkg("susieR")
has_hyprcoloc <- has_pkg("hyprcoloc")

# ============================================================================
# Command-line Arguments
# ============================================================================
option_list <- list(
    # Input: GWAS
    make_option(c("--gwas"), type = "character", default = NULL,
                help = "GWAS summary statistics file"),
    make_option(c("--gwas_n"), type = "integer", default = NULL,
                help = "GWAS sample size"),
    make_option(c("--gwas_type"), type = "character", default = "cc",
                help = "GWAS type: cc (case-control), quant [default: cc]"),
    make_option(c("--gwas_s"), type = "numeric", default = NULL,
                help = "Case proportion for case-control GWAS"),

    # Input: QTL
    make_option(c("--qtl"), type = "character", default = NULL,
                help = "Harmonized QTL summary statistics"),
    make_option(c("--qtl_dir"), type = "character", default = NULL,
                help = "Directory with QTL files by type"),
    make_option(c("--qtl_n"), type = "integer", default = NULL,
                help = "QTL sample size"),
    make_option(c("--qtl_types"), type = "character", default = "eqtl,sqtl,pqtl",
                help = "QTL types to test, comma-separated; each needs <qtl_dir>/<type>.harmonized.tsv.gz [default: eqtl,sqtl,pqtl]"),

    # Input: LD
    make_option(c("--ld"), type = "character", default = NULL,
                help = "LD matrix file (RDS format from calculate_cohort_ld.R)"),
    make_option(c("--geno"), type = "character", default = NULL,
                help = "PLINK prefix of the LD reference OPERA reads (--bfile): the same ancestry group as the GWAS stratum; required by --methods opera"),
    make_option(c("--qtl_selection"), type = "character", default = NULL,
                help = "TSV from bin/select_qtl_by_ancestry.py (column dataset): only these QTL datasets are tested (the GWAS stratum's ancestry-matched sources)"),
    make_option(c("--opera_gene_pos"), type = "character", default = NULL,
                help = "TSV gene, chr, bp [, strand]: gene positions for OPERA's BESD when the QTL tables have no gene_chr / gene_pos"),
    make_option(c("--opera_thresh_ppa"), type = "numeric", default = 0.9,
                help = "OPERA --thresh-ppa: PPA at which OPERA reports an association and runs HEIDI [default: 0.9, OPERA's own]"),
    make_option(c("--opera_thresh_heidi"), type = "numeric", default = 0.01,
                help = "OPERA --thresh-heidi [default: 0.01, OPERA's own]"),
    make_option(c("--opera_bin"), type = "character", default = NULL,
                help = "The OPERA program (else $OPERA_BIN, then opera / opera_Linux on PATH)"),

    # Method selection
    make_option(c("--methods"), type = "character", default = "coloc_susie,hyprcoloc,smr",
                help = "Methods to run (comma-separated): coloc_susie, hyprcoloc, smr, opera; one not named is not run [default: coloc_susie,hyprcoloc,smr]"),
    make_option(c("--parallel"), action = "store_true", default = TRUE,
                help = "Run methods in parallel (not hierarchical) [default: TRUE]"),
    make_option(c("--run_opera"), action = "store_true", default = TRUE,
                help = "Run OPERA when --methods names it [default: TRUE]"),
    make_option(c("--no_opera"), action = "store_false", dest = "run_opera",
                help = "Do not run OPERA, whatever --methods says"),

    # QTL types
    make_option(c("--include_all_qtl_types"), action = "store_true", default = FALSE,
                help = "Test all six QTL types (eqtl,sqtl,pqtl,mqtl,caqtl,hqtl) instead of --qtl_types [default: FALSE]"),

    # Thresholds
    make_option(c("--pp4_threshold"), type = "numeric", default = 0.8,
                help = "PP4 threshold for colocalization [default: 0.8]"),
    make_option(c("--tier2_threshold"), type = "numeric", default = NULL,
                help = paste("coloc PP4 at which a gene goes on to HyPrColoc. No default: the value is not decided,",
                             "and without it HyPrColoc does not run (the log says so)")),
    make_option(c("--smr_fdr"), type = "numeric", default = 0.05,
                help = "SMR (--methods smr): BH FDR within each QTL type at which a row is marked significant [default: 0.05]"),
    make_option(c("--smr_peqtl"), type = "numeric", default = 5e-8,
                help = paste("SMR (--methods smr): the lead QTL variant is an instrument only at QTL p below this;",
                             "other rows are written with instrument_ok = FALSE, no FDR, never significant",
                             "[default: 5e-8, the SMR software's --peqtl-smr default (Zhu et al. 2016)]")),
    make_option(c("--opera_fdr"), type = "numeric", default = NULL,
                help = "REMOVED 18 Dec 2026 (stops if given): it was the FDR of the R SMR, now --smr_fdr; OPERA reports PPA (--opera_thresh_ppa)"),
    make_option(c("--min_shared_snps"), type = "integer", default = 10,
                help = "A (dataset, gene) is tested when it shares at least this many variants with the GWAS; the others are listed in <prefix>.coloc_skipped.tsv [default: 10]"),

    # Variant matching (9 Dec 2026): GWAS and QTL are joined on chr:pos with allele alignment
    make_option(c("--drop_ambiguous"), action = "store_true", default = FALSE,
                help = "Drop strand-ambiguous (A/T, C/G) variants; by default they are kept, taken as on the same strand [default: FALSE]"),
    make_option(c("--qtl_sdy"), type = "numeric", default = NULL,
                help = "SD of the QTL phenotype for coloc (e.g. 1 for normalised expression). Without it coloc estimates it from MAF and --qtl_n"),
    make_option(c("--gwas_sdy"), type = "numeric", default = NULL,
                help = "SD of a quantitative GWAS trait for coloc. Without it coloc estimates it from MAF and --gwas_n"),

    # Parsed but never used (30 Nov 2026): given, the run stops rather than ignore them
    make_option(c("--ld_dir"), type = "character", default = NULL, help = "NOT IMPLEMENTED (stops if given)"),
    make_option(c("--region"), type = "character", default = NULL, help = "NOT IMPLEMENTED (stops if given)"),
    make_option(c("--regions_file"), type = "character", default = NULL, help = "NOT IMPLEMENTED (stops if given)"),
    make_option(c("--gene"), type = "character", default = NULL, help = "NOT IMPLEMENTED (stops if given)"),
    make_option(c("--max_causal"), type = "integer", default = NULL, help = "NOT IMPLEMENTED (stops if given)"),
    make_option(c("--coloc_method"), type = "character", default = NULL, help = "NOT IMPLEMENTED (stops if given)"),
    make_option(c("--qtl_megaset"), type = "character", default = NULL, help = "NOT IMPLEMENTED (stops if given)"),

    # Priors
    make_option(c("--p1"), type = "numeric", default = 1e-4,
                help = "Prior for GWAS association [default: 1e-4]"),
    make_option(c("--p2"), type = "numeric", default = 1e-4,
                help = "Prior for QTL association [default: 1e-4]"),
    make_option(c("--p12"), type = "numeric", default = 1e-5,
                help = "Prior for colocalization [default: 1e-5]"),

    # Related traits measured on the same children (--mode related_traits; bin/related_traits_coloc.R,
    # docs/methods/RELATED_TRAITS_COLOC.md). The defaults are those of the COLOC_RT_* switches (bin/run_record.sh).
    make_option(c("--mode"), type = "character", default = "qtl",
                help = "qtl = GWAS against QTL datasets (the methods above); related_traits = MRD level, EFS, OS (or any related traits of ONE stratum) together [default: qtl]"),
    make_option(c("--rt_traits"), type = "character", default = NULL,
                help = "related_traits: NAME=file:kind,... (kind: cox, trend, linear, logistic); the first trait's alleles orient the rest, e.g. MRD_LEVEL=mrd.tsv:trend,EFS=efs.tsv:cox,OS=os.tsv:cox"),
    make_option(c("--rt_method"), type = "character", default = "both",
                help = "related_traits engine: hyprcoloc, mvsusie or both [default: both] (COLOC_RT_METHOD)"),
    make_option(c("--rt_regions"), type = "character", default = NULL,
                help = "related_traits: TSV region_id, chr, start, end (the loci to test)"),
    make_option(c("--rt_ld_dir"), type = "character", default = NULL,
                help = "related_traits: directory of <region_id>.ld.rds, the in-sample LD of the same stratum (bin/calculate_cohort_ld.R --format coloc)"),
    make_option(c("--rt_null_snps"), type = "character", default = NULL,
                help = "related_traits: file of LD-pruned variant IDs (one per line, the first trait's ID column) for the trait correlation"),
    make_option(c("--rt_trait_cor"), type = "character", default = NULL,
                help = "related_traits: a trait correlation estimated before (<prefix>.related_trait_cor.tsv), used instead of --rt_null_snps"),
    make_option(c("--rt_null_z"), type = "numeric", default = 2,
                help = "related_traits: a null variant has |z| below this in every trait [default: 2, mashr's z_thresh] (COLOC_RT_NULL_Z)"),
    make_option(c("--rt_min_null"), type = "integer", default = 1000L,
                help = "related_traits: fewest null variants the trait correlation may rest on; fewer stops the run [default: 1000] (COLOC_RT_MIN_NULL)"),
    make_option(c("--rt_n"), type = "numeric", default = NULL,
                help = "related_traits: children in the stratum's analysis, one N for every trait (mvSuSiE)"),
    make_option(c("--rt_allow_n_mismatch"), action = "store_true", default = FALSE,
                help = "related_traits: go on when the tables' N differ from --rt_n (the mismatch is written in every row)"),
    make_option(c("--rt_beta_col"), type = "character", default = "BETA_TOTAL",
                help = "related_traits: effect column (log HR for Cox, trend beta for MRD level) [default: BETA_TOTAL] (COLOC_RT_BETA_COL)"),
    make_option(c("--rt_se_col"), type = "character", default = "SE_P_TOTAL",
                help = "related_traits: SE column; SE_P_TOTAL agrees with the saddlepoint-corrected p [default: SE_P_TOTAL] (COLOC_RT_SE_COL)"),
    make_option(c("--rt_cox_prior"), type = "character", default = "logit",
                help = "related_traits, HyPrColoc: Cox traits take its log-odds prior (logit) or its continuous-trait prior (identity) [default: logit] (COLOC_RT_COX_PRIOR)"),
    make_option(c("--rt_lfsr"), type = "numeric", default = 0.01,
                help = "related_traits, mvSuSiE: a credible set is called in a trait when its lfsr there is below this [default: 0.01] (COLOC_RT_LFSR)"),
    make_option(c("--rt_L"), type = "integer", default = 10L,
                help = "related_traits, mvSuSiE: most single effects per region [default: 10] (COLOC_RT_L)"),
    make_option(c("--rt_coverage"), type = "numeric", default = 0.95,
                help = "related_traits, mvSuSiE: credible-set coverage [default: 0.95] (COLOC_RT_COVERAGE)"),
    make_option(c("--rt_rlib"), type = "character", default = NULL,
                help = "related_traits: an R library put first on .libPaths() before the engines load; it holds susieR >= 0.15.54 and mvsusieR, which the gwas-r env's susieR 0.14.2 (coloc) cannot serve (bin/install_related_traits_pkgs.sh) [default: $COLOC_RT_RLIB, else none] (COLOC_RT_RLIB)"),
    make_option(c("--rt_patterns"), type = "character", default = "EFS_OS=EFS+OS",
                help = "related_traits, mvSuSiE: sharing patterns added to the canonical prior, NAME=T1+T2,...; none = none [default: EFS_OS=EFS+OS] (COLOC_RT_PATTERNS)"),

    # Output
    make_option(c("-o", "--output_prefix"), type = "character", default = "coloc",
                help = "Output prefix [default: coloc]"),

    # Runtime
    make_option(c("--threads"), type = "integer", default = 4,
                help = "Number of threads [default: 4]"),
    make_option(c("-v", "--verbose"), action = "store_true", default = FALSE,
                help = "Verbose output")
)

opt <- parse_args(OptionParser(
    option_list = option_list,
    prog = "run_colocalization.R",
    description = "Multi-method colocalization workflow"
))

# 30 Nov 2026: options that were parsed and never used stop the run when given, instead of being
# ignored; --include_all_qtl_types defaulted to TRUE as a store_true, so every run tested all six
# types and --qtl_types was never read (each SLURM array task ran all six); OPERA could not be
# switched off (store_true, default TRUE): --no_opera does it now, as does leaving it out of --methods
if (!is.finite(opt$smr_peqtl) || opt$smr_peqtl <= 0 || opt$smr_peqtl > 1)
    stop("--smr_peqtl must be in (0, 1] (got ", opt$smr_peqtl, ")", call. = FALSE)
if (!is.finite(opt$smr_fdr) || opt$smr_fdr <= 0 || opt$smr_fdr > 1)
    stop("--smr_fdr must be in (0, 1] (got ", opt$smr_fdr, ")", call. = FALSE)
if (!is.null(opt$opera_fdr)) stop("--opera_fdr was removed (18 Dec 2026): the R SMR test's FDR is --smr_fdr; OPERA reports its own PPA ",
                                  "(--opera_thresh_ppa) and no R stand-in for OPERA remains", call. = FALSE)
unused <- c("ld_dir", "region", "regions_file", "gene", "max_causal", "coloc_method", "qtl_megaset")
given <- unused[!vapply(unused, function(o) is.null(opt[[o]]), NA)]
if (length(given)) stop("not implemented: ", paste0("--", given, collapse = ", "), " (parsed but never used by this script; ",
                        "leave them out)", call. = FALSE)
if (!opt$mode %in% c("qtl", "related_traits")) stop("--mode must be qtl or related_traits (got ", opt$mode, ")", call. = FALSE)
if (opt$mode == "related_traits") {
    # MRD level + EFS + OS of one stratum (complete sample overlap): bin/related_traits_coloc.R. Nothing of the
    # GWAS-vs-QTL run below happens in this mode.
    local({
        f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
        source(file.path(if (length(f) > 0) dirname(normalizePath(f[1])) else "bin", "related_traits_coloc.R"))
    })
    rt_main(opt)
    cat("\nDone (related_traits)\n")
    quit(save = "no", status = 0)
}
if (is.null(opt$gwas)) stop("--gwas is required", call. = FALSE)
ALL_QTL_TYPES <- c("eqtl", "sqtl", "pqtl", "mqtl", "caqtl", "hqtl")
qtl_types <- if (opt$include_all_qtl_types) ALL_QTL_TYPES else unique(trimws(strsplit(opt$qtl_types, ",")[[1]]))
qtl_types <- qtl_types[nzchar(qtl_types)]
if (length(qtl_types) == 0) stop("--qtl_types names no QTL type", call. = FALSE)

# Parse methods
methods <- unique(trimws(strsplit(opt$methods, ",")[[1]]))
bad_methods <- setdiff(methods, c("coloc_susie", "hyprcoloc", "smr", "opera"))
if (length(bad_methods)) stop("--methods: unknown ", paste(bad_methods, collapse = ", "), " (coloc_susie, hyprcoloc, smr, opera)", call. = FALSE)
run_coloc <- "coloc_susie" %in% methods
run_hypr  <- "hyprcoloc" %in% methods
run_smr   <- "smr" %in% methods
run_opera <- "opera" %in% methods && isTRUE(opt$run_opera)
# OPERA: everything it needs is checked before any work (18 Dec 2026: a missing program used to switch to an
# R "multi-QTL SMR" written to <prefix>.opera.tsv as if it were OPERA's)
opera_tools <- local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    file.path(if (length(f) > 0) dirname(normalizePath(f[1])) else "bin", "opera_tools.py")
})
if (run_opera) {
    if (is.null(opt$geno)) stop("--methods opera needs --geno: the PLINK prefix of an LD reference of the GWAS stratum's own ancestry group ",
                                "(OPERA reads LD from it; there is no default panel)", call. = FALSE)
    miss_geno <- paste0(opt$geno, c(".bed", ".bim", ".fam"))[!file.exists(paste0(opt$geno, c(".bed", ".bim", ".fam")))]
    if (length(miss_geno)) stop("--geno ", opt$geno, ": missing ", paste(miss_geno, collapse = ", "), call. = FALSE)
    if (!file.exists(opera_tools)) stop("bin/opera_tools.py not found next to this script (", opera_tools, ")", call. = FALSE)
    ob <- if (!is.null(opt$opera_bin)) opt$opera_bin else if (nzchar(Sys.getenv("OPERA_BIN"))) Sys.getenv("OPERA_BIN") else {
        w <- Sys.which(c("opera", "opera_Linux")); w <- w[nzchar(w)]; if (length(w)) w[[1]] else "" }
    if (!nzchar(ob) || !file.exists(ob))
        stop("--methods opera: the OPERA program is not available (--opera_bin, $OPERA_BIN, opera / opera_Linux on PATH). ",
             "Build containers/opera/Dockerfile or install opera_Linux from github.com/wuyangf7/OPERA; nothing is run in its place", call. = FALSE)
    opt$opera_bin <- unname(ob)
}
# A method asked for whose package is missing stops the run, rather than printing a line per gene
# and ending in "No Tier 1 results" with exit 0
if (run_coloc && !(has_coloc && has_susie))
    stop("coloc_susie needs the R packages coloc and susieR (missing: ", paste(c("coloc", "susieR")[!c(has_coloc, has_susie)], collapse = ", "), ")", call. = FALSE)
# Every requested QTL type's file must be there: a missing one used to be skipped, the run ending 0
qtl_file_of <- function(qt) if (!is.null(opt$qtl_dir)) file.path(opt$qtl_dir, paste0(qt, ".harmonized.tsv.gz")) else opt$qtl
if (is.null(opt$qtl_dir) && is.null(opt$qtl)) stop("--qtl_dir or --qtl is required", call. = FALSE)
qtl_missing <- unique(vapply(qtl_types, qtl_file_of, "")[!file.exists(vapply(qtl_types, qtl_file_of, ""))])
if (length(qtl_missing)) stop("QTL file(s) missing for --qtl_types ", paste(qtl_types, collapse = ","), ": ", paste(qtl_missing, collapse = ", "), call. = FALSE)

cat("\n")
cat("╔══════════════════════════════════════════════════════════════════╗\n")
cat("║         Multi-Method Colocalization Workflow                     ║\n")
cat("╠══════════════════════════════════════════════════════════════════╣\n")
cat("║ MODE: PARALLEL (each method handles its own MTC)                 ║\n")
cat("╠══════════════════════════════════════════════════════════════════╣\n")
cat("║ 1. coloc.susie  - Fine-mapping colocalization per QTL type       ║\n")
cat("║ 2. HyPrColoc    - Multi-trait across ALL QTL types               ║\n")
cat("║ 3. SMR          - single-SNP SMR at the lead QTL variant (no HEIDI)║\n")
cat("║ 4. OPERA        - the OPERA program (PPA + HEIDI), when asked      ║\n")
cat("╠══════════════════════════════════════════════════════════════════╣\n")
cat(sprintf("║ QTL types: %-53s ║\n", paste(qtl_types, collapse = ", ")))
cat(sprintf("║ Methods: %-55s ║\n", paste(methods, collapse = ", ")))
cat(sprintf("║ PP4 threshold: %-49.2f ║\n", opt$pp4_threshold))
if (run_smr) cat(sprintf("║ SMR FDR: %-55.3f ║\n", opt$smr_fdr))
if (run_smr) cat(sprintf("║ SMR instrument QTL p <: %-40.3g ║\n", opt$smr_peqtl))
if (run_opera) cat(sprintf("║ OPERA PPA / HEIDI thresholds: %-34s ║\n", paste(opt$opera_thresh_ppa, opt$opera_thresh_heidi, sep = " / ")))
cat("╚══════════════════════════════════════════════════════════════════╝\n\n")

# QTL megaset sources (from curated_qtl_sources.yml)
QTL_SOURCES <- list(
    eqtl = c("eqtlgen_blood", "gtex_v8", "onek1k_pbmc", "dice_immune",
             "blueprint_blood", "mesa_eqtl", "afgr_eqtl", "hchs_sol_eqtl"),
    sqtl = c("gtex_sqtl", "afgr_sqtl", "aida_sqtl"),
    mqtl = c("godmc", "genoa_mqtl", "blueprint_mqtl", "eas_blood_mqtl"),
    pqtl = c("ukb_pqtl", "decode_pqtl", "fenland_pqtl", "aric_pqtl"),
    caqtl = c("afgr_caqtl", "dice_caqtl", "snATAC_pbmc"),
    hqtl = c("blueprint_h3k4me1", "blueprint_h3k27ac", "roadmap_hqtl")
)

cat("QTL MEGASET SOURCES:\n")
for (qt in names(QTL_SOURCES)) {
    cat("  ", toupper(qt), ":", length(QTL_SOURCES[[qt]]), "datasets\n")
}

# ============================================================================
# Load Data
# ============================================================================
cat("Loading data...\n")

# Load GWAS
gwas <- gwas_standardize(fread(opt$gwas))
cat("  GWAS:", nrow(gwas), "variants\n")
# Without an SNP / BETA / SE column every coloc test fails (30 Nov 2026: each failure used to be
# swallowed). A Tractor table has BETA_TOTAL / SE_TOTAL and BETA_<anc>, no BETA: which of them coloc
# should use is not decided here (OWNER DECISION, open: the effect column for Tractor / POOLED tables),
# so the run stops, naming what the table has
if ((run_coloc || run_hypr || run_smr || run_opera) && !all(c("snp", "beta", "se") %in% names(gwas)))
    stop(opt$gwas, " has no ", paste(setdiff(c("snp", "beta", "se"), names(gwas)), collapse = " / "), " column (looked for ",
         paste(vapply(GWAS_COLS[c("snp", "beta", "se")], paste, "", collapse = "|"), collapse = "; "), "; it has: ",
         paste(head(grep("^(BETA|SE|P)", names(gwas), value = TRUE, ignore.case = TRUE), 12), collapse = ", "), ")", call. = FALSE)
# OWNER DECISION, open: the coloc trait type of a survival (time-to-event) GWAS. --gwas_type is passed
# through as given (cc or quant); nothing here picks one for survival traits.

# Load LD matrix
ld_matrix <- NULL
if (!is.null(opt$ld) && file.exists(opt$ld)) {
    cat("  Loading LD matrix:", opt$ld, "\n")
    # ld_prepare (bin/coloc_match.R): an RDS from calculate_cohort_ld.R --format coloc is matched by
    # position and alleles and oriented to the GWAS effect allele; a plain matrix with variant names is
    # matched on the GWAS SNP ID. One without names or alleles, or holding r^2, stops here (9 Dec 2026:
    # such a file used to be read, matched nothing, and sent every gene to coloc.abf)
    ld_matrix <- ld_prepare(readRDS(opt$ld), opt$ld)
    cat("    Dimensions:", nrow(ld_matrix$M), "x", ncol(ld_matrix$M), " matched by:",
        if (ld_matrix$mode == "alleles") "chr:pos and alleles (signs oriented to the GWAS effect allele)" else "variant name = GWAS SNP ID", "\n")
    if (ld_matrix$mode == "id")
        cat("  WARNING: the LD matrix has variant names only: which allele each of its rows counts is not known, so its signs are\n",
            "          taken as oriented to the GWAS effect allele, unchecked. calculate_cohort_ld.R --format coloc writes ref / alt.\n", sep = "")
} else if (!is.null(opt$ld)) {
    stop("--ld ", opt$ld, ": no such file", call. = FALSE)     # 9 Dec 2026: was ignored, the run going on without LD
}

# coloc needs, for a quantitative dataset, sdY or else MAF and N (coloc's check_dataset). The QTL is
# always quantitative here: without --qtl_sdy it needs --qtl_n and a MAF. Each dataset gets its own MAF
# (GWAS: maf_gwas, QTL: maf_qtl); a variant missing one side's MAF takes the other's, counted per gene
# (n_maf_gwas_from_qtl, n_maf_qtl_from_gwas in coloc_susie.tsv) and said in the log
# (optparse keeps a non-integer such as "NA" or "null" as a string: COLOC_RUN used to pass --qtl_n null)
na_null <- function(x) { x <- suppressWarnings(as.numeric(x)); if (length(x) == 0 || is.na(x[1])) NULL else x[1] }
opt$qtl_n <- na_null(opt$qtl_n); opt$gwas_n <- na_null(opt$gwas_n)
# (the QTL side is checked per QTL file below: its own n column can give the sample size)
if (run_coloc && opt$gwas_type == "quant" && is.null(opt$gwas_sdy) && is.null(opt$gwas_n))
    stop("coloc needs, for a quantitative GWAS, --gwas_sdy or else --gwas_n (with a MAF column): neither is given", call. = FALSE)

# ============================================================================
# Per QTL type: read, standardise, match to the GWAS (allele-aligned), then per (dataset, gene)
#   coloc.susie (or coloc.abf) and, when OPERA's R fallback runs, the SMR test.
# QTL datasets are NEVER pooled: each (dataset, gene) is its own test, and every table keeps the label
# ============================================================================
cat("\n")
cat("════════════════════════════════════════════════════════════════════\n")
cat("TIER 1: coloc.susie - Testing each QTL type individually\n")
cat("════════════════════════════════════════════════════════════════════\n\n")

# The ancestry-matched QTL datasets of this GWAS stratum (SELECT_QTL_BY_ANCESTRY), when given: the others are not tested
qtl_sel <- NULL
if (!is.null(opt$qtl_selection)) {
    if (!file.exists(opt$qtl_selection)) stop("--qtl_selection ", opt$qtl_selection, ": no such file", call. = FALSE)
    qs <- fread(opt$qtl_selection)
    if (!"dataset" %in% names(qs)) stop("--qtl_selection ", opt$qtl_selection, ": no dataset column", call. = FALSE)
    qtl_sel <- unique(as.character(qs$dataset))
    if (length(qtl_sel) == 0) stop("--qtl_selection ", opt$qtl_selection, " selects no QTL dataset: nothing to test for this stratum", call. = FALSE)
    cat("QTL datasets selected for this stratum (", opt$qtl_selection, "): ", paste(qtl_sel, collapse = ", "), "\n", sep = "")
}

pairs_rows <- list(); snp_rows <- list(); gene_rows <- list(); skipped_rows <- list(); match_rows <- list()
smr_results <- list(); hypr_store <- list()
# Every coloc test that raised an error is kept (method, QTL type, gene, message) and written to
# <prefix>.coloc_errors.tsv; when every test failed the run exits non-zero (30 Nov 2026: the
# tryCatch below used to drop them, unless --verbose, and the run ended in "No Tier 1 results", exit 0)
coloc_errors <- list(); n_coloc_tests <- 0L; n_ld_fallback <- 0L
note_error <- function(method, qt, g, msg, ds = NA_character_) {
    coloc_errors[[length(coloc_errors) + 1]] <<- data.table(method = method, qtl_type = qt, gene = g, error = gsub("[\t\r\n]+", " ", msg), dataset = ds)
}
note_skip <- function(method, qt, ds, g, n_qtl, n_shared, reason) {
    skipped_rows[[length(skipped_rows) + 1]] <<- data.table(method = method, qtl_type = qt, dataset = ds, gene = g,
                                                            n_qtl_variants = n_qtl, n_shared = n_shared, reason = reason)
}
if (!run_coloc) cat("coloc.susie not run (--methods does not name coloc_susie)\n")
hypr_keep <- run_hypr && !is.null(opt$tier2_threshold)
qt_mode <- list()   # per QTL type: "alleles" or "id" (alleles not checked)
all_genes <- character()

# The QTL sample size of one (dataset, gene): the median of the QTL table's n column when it has one
# (each study its own N), else --qtl_n (one value for every dataset), else NA
unit_qtl_n <- function(mg) {
    nq <- if ("n_qtl" %in% names(mg)) suppressWarnings(median(as.numeric(mg$n_qtl), na.rm = TRUE)) else NA_real_
    if (is.finite(nq)) nq else if (!is.null(opt$qtl_n)) opt$qtl_n else NA_real_
}
col_or_na <- function(mg, k) if (k %in% names(mg)) as.numeric(mg[[k]]) else rep(NA_real_, nrow(mg))
maf_d1 <- function(mg) { g <- col_or_na(mg, "maf_gwas"); q <- col_or_na(mg, "maf_qtl"); fifelse(is.na(g), q, g) }
maf_d2 <- function(mg) { g <- col_or_na(mg, "maf_gwas"); q <- col_or_na(mg, "maf_qtl"); fifelse(is.na(q), g, q) }
run_one_coloc <- function(mg) {
    D1 <- list(beta = mg$beta_gwas, varbeta = mg$se_gwas^2, snp = mg$snp, type = opt$gwas_type)
    if (!is.null(opt$gwas_n)) D1$N <- opt$gwas_n
    if (opt$gwas_type == "cc" && !is.null(opt$gwas_s)) D1$s <- opt$gwas_s
    if (!is.null(opt$gwas_sdy)) D1$sdY <- opt$gwas_sdy
    D2 <- list(beta = mg$beta_qtl, varbeta = mg$se_qtl^2, snp = mg$snp, type = "quant")
    if (is.finite(unit_qtl_n(mg))) D2$N <- unit_qtl_n(mg)
    if (!is.null(opt$qtl_sdy)) D2$sdY <- opt$qtl_sdy
    # 9 Dec 2026 (review): one MAF vector (the QTL's first) went to both datasets, so an AFR GWAS's sdY
    # came from, e.g., GTEx frequencies. Each side now has its own; the other side's only where it is missing
    m1 <- maf_d1(mg); m2 <- maf_d2(mg)
    if (!all(is.na(m1))) D1$MAF <- m1
    if (!all(is.na(m2))) D2$MAF <- m2
    if (!is.null(ld_matrix)) {
        # coloc.susie reads LD from each dataset (D$LD), in the datasets' SNP order (30 Nov code passed
        # LD = as an argument, with D1 / D2 on every merged SNP: coloc.susie never got it)
        # 9 Dec 2026 review: LD matched by position and alleles (ld_for_unit), and a fall-back to coloc.abf
        # is logged and counted (n_ld_fallback), not only written in the method string
        lu <- ld_for_unit(mg, ld_matrix)
        keep <- lu$keep
        if (length(keep) >= opt$min_shared_snps) {
            for (k in c("beta", "varbeta", "snp", "MAF")) {
                if (!is.null(D1[[k]]) && length(D1[[k]]) == nrow(mg)) D1[[k]] <- D1[[k]][keep]
                if (!is.null(D2[[k]]) && length(D2[[k]]) == nrow(mg)) D2[[k]] <- D2[[k]][keep]
            }
            D1$LD <- D2$LD <- lu$LD
            res <- coloc::coloc.susie(D1, D2, p1 = opt$p1, p2 = opt$p2, p12 = opt$p12)
            ex <- coloc_extract(res)
            if (!is.null(ex)) return(list(method = "coloc.susie", ex = ex, n = length(keep)))
            # SuSiE found no credible set in one of the two: coloc.abf on the same SNPs, labelled so
            D1$LD <- NULL; D2$LD <- NULL
            res <- coloc::coloc.abf(D1, D2, p1 = opt$p1, p2 = opt$p2, p12 = opt$p12)
            return(list(method = "coloc.abf (coloc.susie: no credible set)", ex = coloc_extract(res), n = length(keep), ld_fallback = "no credible set"))
        }
        res <- coloc::coloc.abf(D1, D2, p1 = opt$p1, p2 = opt$p2, p12 = opt$p12)
        return(list(method = sprintf("coloc.abf (only %d of %d SNPs in the LD matrix)", length(keep), nrow(mg)), ex = coloc_extract(res), n = nrow(mg),
                    ld_fallback = sprintf("only %d of %d tested variants in the LD matrix (--min_shared_snps %d)", length(keep), nrow(mg), opt$min_shared_snps)))
    }
    res <- coloc::coloc.abf(D1, D2, p1 = opt$p1, p2 = opt$p2, p12 = opt$p12)
    list(method = "coloc.abf (no LD matrix)", ex = coloc_extract(res), n = nrow(mg))
}

for (qt in if (run_coloc || run_smr) qtl_types else character()) {
    cat("Processing", toupper(qt), "...\n")

    # Load QTL data for this type (every requested type's file was checked above)
    qtl_file <- qtl_file_of(qt)
    qtl <- qtl_standardize(fread(qtl_file), default_dataset = qt, file = qtl_file)
    if (run_coloc && is.null(opt$qtl_sdy) && is.null(opt$qtl_n) && (!"n" %in% names(qtl) || all(is.na(suppressWarnings(as.numeric(qtl$n))))))
        stop("coloc needs, for the QTL (a quantitative trait), --qtl_sdy or else a sample size with a MAF column: ", qtl_file,
             " has no n column and --qtl_n is not given", call. = FALSE)

    # Filter by QTL type if combined file
    if ("qtl_type" %in% names(qtl)) {
        qtl <- qtl[qtl_type == qt]
    }
    if (!is.null(qtl_sel)) {
        n_before <- uniqueN(qtl$dataset)
        qtl <- qtl[dataset %in% qtl_sel]
        cat("  --qtl_selection keeps", uniqueN(qtl$dataset), "of", n_before, "dataset(s) of this type\n")
    }

    cat("  QTL variants:", nrow(qtl), " datasets:", paste(unique(qtl$dataset), collapse = ", "), "\n")
    if (nrow(qtl) == 0) {
        cat("  No variants of type", qt, "in", qtl_file, "\n")
        note_skip("all", qt, NA_character_, NA_character_, 0L, 0L, paste("no rows of QTL type", qt, "in", basename(qtl_file)))
        next
    }

    mt <- match_gwas_qtl(gwas, qtl, drop_ambiguous = opt$drop_ambiguous)
    if (mt$mode == "id") {
        cat("  WARNING: variants matched on ID only, alleles NOT checked (the GWAS or the QTL table has no chr / pos / alleles)\n")
        if (run_smr)
            cat("  WARNING: SMR rows of", qt, "say alleles_checked = FALSE: smr_p does not depend on the sign, but the direction of smr_beta cannot be trusted\n")
        if (!is.null(ld_matrix) && run_coloc)
            stop("coloc.susie with LD uses the beta signs, and the alleles of ", qtl_file, " and ", opt$gwas,
                 " cannot be checked (no chr / pos / ref / alt on one side): give both tables their alleles, or leave --ld out", call. = FALSE)
    } else if (opt$drop_ambiguous) {
        cat("  Strand-ambiguous (A/T, C/G) variants are DROPPED (--drop_ambiguous)\n")
    } else {
        cat("  Strand-ambiguous (A/T, C/G) variants are kept, taken as on the same strand (--drop_ambiguous drops them)\n")
    }
    qt_mode[[qt]] <- mt$mode
    maf_borrow <- c(gwas_from_qtl = 0L, qtl_from_gwas = 0L)
    match_rows[[qt]] <- cbind(data.table(qtl_type = qt), mt$counts)
    dups <- match_duplicates(mt$counts)
    if (length(dups))
        cat("  WARNING: ", length(dups), " dataset x gene unit(s) had two QTL rows on one GWAS variant; all copies were dropped (the unit mixes\n",
            "           two ancestries / tissues under one label, or repeats a row; give the table an ancestry / tissue column): ",
            paste(head(dups, 10), collapse = ", "), if (length(dups) > 10) ", ..." else "", "\n", sep = "")
    cat(sprintf("  Variant matching (%s): %d QTL rows, %d shared, %d beta signs flipped, %d not in GWAS, %d allele mismatch, %d ambiguous dropped, %d duplicate dropped\n",
                mt$mode, sum(mt$counts$n_qtl_variants), sum(mt$counts$n_shared), sum(mt$counts$n_beta_sign_flipped),
                sum(mt$counts$n_not_in_gwas), sum(mt$counts$n_allele_mismatch), sum(mt$counts$n_ambiguous_dropped), sum(mt$counts$n_duplicate_dropped)))
    units <- mt$counts[, .(dataset, gene, n_qtl_variants, n_shared)]
    all_genes <- union(all_genes, units$gene)
    by_unit <- split(mt$matched[, uid := paste(dataset, gene, sep = "\r")], by = "uid", keep.by = FALSE, sorted = FALSE)
    cat("  Genes to test:", uniqueN(units$gene), " (dataset x gene units:", nrow(units), ")\n")

    for (u in seq_len(nrow(units))) {
        ds <- units$dataset[u]; g <- units$gene[u]
        mg <- by_unit[[paste(ds, g, sep = "\r")]]
        if (is.null(mg)) mg <- mt$matched[0][, uid := NULL]

        # --- coloc ---
        if (run_coloc) {
            mgc <- mg
            if (is.null(opt$qtl_sdy) || (opt$gwas_type == "quant" && is.null(opt$gwas_sdy))) mgc <- mg[!is.na(maf_d1(mg))]
            n_ok <- nrow(mgc)
            if (n_ok < opt$min_shared_snps) {
                note_skip("coloc_susie", qt, ds, g, units$n_qtl_variants[u], nrow(mg),
                          if (n_ok < nrow(mg)) sprintf("fewer than %d shared variants with a MAF (%d of %d shared)", opt$min_shared_snps, n_ok, nrow(mg))
                          else sprintf("fewer than %d shared variants (%d)", opt$min_shared_snps, nrow(mg)))
            } else {
                n_coloc_tests <- n_coloc_tests + 1L
                tryCatch({
                    r <- run_one_coloc(mgc)
                    if (is.null(r$ex)) stop("coloc returned no summary (", r$method, ")")
                    if (!is.null(r$ld_fallback)) {
                        n_ld_fallback <- n_ld_fallback + 1L
                        cat("    coloc.susie -> coloc.abf for", g, "(", ds, "):", r$ld_fallback, "\n")
                    }
                    pr <- r$ex$pairs
                    best <- pr[which.max(PP.H4.abf)]
                    key <- data.table(qtl_type = qt, gene = g, dataset = ds, method = r$method)
                    pairs_rows[[length(pairs_rows) + 1]] <- cbind(key, pr)
                    if (nrow(r$ex$snp)) snp_rows[[length(snp_rows) + 1]] <- cbind(key, r$ex$snp)
                    n_g_from_q <- sum(is.na(col_or_na(mgc, "maf_gwas")) & !is.na(col_or_na(mgc, "maf_qtl")))
                    n_q_from_g <- sum(is.na(col_or_na(mgc, "maf_qtl")) & !is.na(col_or_na(mgc, "maf_gwas")))
                    maf_borrow[["gwas_from_qtl"]] <- maf_borrow[["gwas_from_qtl"]] + n_g_from_q
                    maf_borrow[["qtl_from_gwas"]] <- maf_borrow[["qtl_from_gwas"]] + n_q_from_g
                    gene_rows[[length(gene_rows) + 1]] <- cbind(key, data.table(
                        n_snps = r$n, qtl_n_used = unit_qtl_n(mgc), n_maf_gwas_from_qtl = n_g_from_q, n_maf_qtl_from_gwas = n_q_from_g,
                        n_cs_pairs = nrow(pr), best_cs_row = best$cs_row,
                        PP0 = best$PP.H0.abf, PP1 = best$PP.H1.abf, PP2 = best$PP.H2.abf, PP3 = best$PP.H3.abf, PP4 = best$PP.H4.abf,
                        colocalizes = best$PP.H4.abf >= opt$pp4_threshold))
                    if (best$PP.H4.abf >= opt$pp4_threshold) cat("    ✓", g, "(", ds, ") - PP4:", round(best$PP.H4.abf, 3), "\n")
                    if (hypr_keep && best$PP.H4.abf >= opt$tier2_threshold) hypr_store[[paste(qt, ds, g, sep = "\r")]] <- mgc
                }, error = function(e) {
                    note_error("coloc_susie", qt, g, conditionMessage(e), ds)
                    if (opt$verbose) cat("    Error for", g, "(", ds, "):", conditionMessage(e), "\n")
                })
            }
        }

        # --- SMR (Zhu et al. 2016) on the unit's lead QTL variant (all QTL rows), aligned to the GWAS ---
        if (run_smr) {
            qu <- qtl[dataset == ds & gene == g]
            if (!"pvalue" %in% names(qu) || all(is.na(qu$pvalue))) {
                note_skip("smr", qt, ds, g, nrow(qu), nrow(mg), "QTL table has no p-value: the lead variant cannot be chosen")
                next
            }
            lead <- qu[order(pvalue)][1]
            lm <- mg[variant_id == lead$variant_id]
            if (nrow(lm) == 0) {
                note_skip("smr", qt, ds, g, nrow(qu), nrow(mg), paste("lead QTL variant", lead$variant_id, "not matched in the GWAS"))
                next
            }
            beta_gwas <- lm$beta_gwas[1]; se_gwas <- lm$se_gwas[1]; beta_qtl <- lm$beta_qtl[1]; se_qtl <- lm$se_qtl[1]
            if (!is.na(beta_qtl) && abs(beta_qtl) > 0) {
                smr_beta <- beta_gwas / beta_qtl
                smr_se <- sqrt((se_gwas^2 / beta_qtl^2) + (beta_gwas^2 * se_qtl^2 / beta_qtl^4))
                smr_z <- smr_beta / smr_se
                smr_results[[length(smr_results) + 1]] <- data.table(
                    gene = g, qtl_type = qt, dataset = ds, lead_snp = lead$variant_id, gwas_snp = lm$snp[1],
                    match_status = lm$match_status[1], n_qtl_variants = nrow(qu), qtl_pvalue = lead$pvalue,
                    beta_gwas = beta_gwas, se_gwas = se_gwas, beta_qtl = beta_qtl, se_qtl = se_qtl,
                    smr_beta = smr_beta, smr_se = smr_se, smr_z = smr_z, smr_p = 2 * pnorm(-abs(smr_z)),
                    alleles_checked = mt$mode == "alleles")
            } else {
                note_skip("smr", qt, ds, g, nrow(qu), nrow(mg), "lead QTL beta is 0 or missing")
            }
        }
    }
    if (run_coloc && maf_borrow[["gwas_from_qtl"]] > 0)
        cat(sprintf("  NOTE: %d tested variant(s) had no GWAS MAF: coloc got the QTL's MAF for the GWAS there (per gene: n_maf_gwas_from_qtl)\n", maf_borrow[["gwas_from_qtl"]]))
    if (run_coloc && maf_borrow[["qtl_from_gwas"]] > 0)
        cat(sprintf("  NOTE: %d tested variant(s) had no QTL MAF: coloc got the GWAS's MAF for the QTL there (per gene: n_maf_qtl_from_gwas)\n", maf_borrow[["qtl_from_gwas"]]))
}

# ---------------------------------------------------------------------------
# Raw tables: always written (header only when empty), each with a log line
# ---------------------------------------------------------------------------
write_always <- function(rows, template, suffix, what) {
    dt <- if (length(rows)) rbindlist(rows, use.names = TRUE, fill = TRUE) else template
    f <- paste0(opt$output_prefix, suffix)
    fwrite(dt, f, sep = "\t")
    cat(sprintf("  %-34s %s (%d rows%s)\n", what, f, nrow(dt), if (nrow(dt) == 0) ", header only" else ""))
    invisible(dt)
}
cat("\nWriting tables:\n")
match_dt <- write_always(match_rows, cbind(data.table(qtl_type = character(), dataset = character(), gene = character(), match_mode = character()),
                                           as.data.table(setNames(rep(list(integer()), 3 + length(MATCH_STATUSES)),
                                                                  c("n_qtl_variants", "n_shared", "n_beta_sign_flipped", paste0("n_", MATCH_STATUSES))))),
                         ".coloc_variant_match.tsv", "variant matching per gene:")
skip_dt <- write_always(skipped_rows, data.table(method = character(), qtl_type = character(), dataset = character(), gene = character(),
                                                 n_qtl_variants = integer(), n_shared = integer(), reason = character()),
                        ".coloc_skipped.tsv", "genes not tested, and why:")
pairs_dt <- write_always(pairs_rows, data.table(qtl_type = character(), gene = character(), dataset = character(), method = character(),
                                                nsnps = integer(), PP.H0.abf = numeric(), PP.H1.abf = numeric(), PP.H2.abf = numeric(),
                                                PP.H3.abf = numeric(), PP.H4.abf = numeric(), cs_row = integer()),
                         ".coloc_susie.cs_pairs.tsv", "coloc summary, every row (raw):")
snp_dt <- write_always(snp_rows, data.table(qtl_type = character(), gene = character(), dataset = character(), method = character(),
                                            cs_row = integer(), snp = character(), SNP.PP.H4 = numeric()),
                       ".coloc_susie.snp_pp.tsv", "per-SNP SNP.PP.H4 (raw):")
tier1_combined <- if (length(gene_rows)) rbindlist(gene_rows, use.names = TRUE, fill = TRUE)[order(-PP4)] else
    data.table(qtl_type = character(), gene = character(), dataset = character(), method = character(), n_snps = integer(), qtl_n_used = numeric(),
               n_maf_gwas_from_qtl = integer(), n_maf_qtl_from_gwas = integer(), n_cs_pairs = integer(), best_cs_row = integer(), PP0 = numeric(), PP1 = numeric(), PP2 = numeric(), PP3 = numeric(),
               PP4 = numeric(), colocalizes = logical())
tier1_file <- paste0(opt$output_prefix, ".coloc_susie.tsv")
fwrite(tier1_combined, tier1_file, sep = "\t")
cat(sprintf("  %-34s %s (%d rows%s)\n", "coloc per gene (max-PP4 pair):", tier1_file, nrow(tier1_combined),
            if (nrow(tier1_combined) == 0) paste0(", header only: ", if (!run_coloc) "coloc.susie not run" else
                sprintf("%d test(s) run, none with a result; why each gene was not tested is in %s.coloc_skipped.tsv", n_coloc_tests, opt$output_prefix)) else ""))

# The coloc errors: every one in <prefix>.coloc_errors.tsv; every test failed -> stop (exit 1)
if (length(coloc_errors) > 0) {
    err_dt <- rbindlist(coloc_errors)
    err_file <- paste0(opt$output_prefix, ".coloc_errors.tsv")
    fwrite(err_dt, err_file, sep = "\t")
    cat("\ncoloc errors:", nrow(err_dt), "of", n_coloc_tests, "test(s) failed ->", err_file, "\n")
    cat("  e.g.", err_dt$gene[1], "(", err_dt$qtl_type[1], "):", err_dt$error[1], "\n")
    if (nrow(err_dt) >= n_coloc_tests)
        stop("every coloc test failed (", n_coloc_tests, " of ", n_coloc_tests, "), e.g. ", err_dt$gene[1], ": ", err_dt$error[1],
             "; all in ", err_file, call. = FALSE)
}

if (nrow(tier1_combined) > 0) {
    cat("\nTier 1 results:", tier1_file, "\n")
    cat("  Total genes tested:", nrow(tier1_combined), "\n")
    cat("  Colocalized (PP4 ≥", opt$pp4_threshold, "):", sum(tier1_combined$colocalizes, na.rm = TRUE), "\n")
    if (!is.null(ld_matrix))
        cat("  LD given, but coloc.abf instead of coloc.susie for", n_ld_fallback, "of", n_coloc_tests,
            "test(s) (too few variants in the LD matrix, or no credible set; each says why in the method column)\n")
} else {
    cat("\nNo Tier 1 results:", if (!run_coloc) "coloc.susie not run" else
        sprintf("%d test(s) run, none with a result (a gene is tested when it shares >= %d variants with the GWAS)", n_coloc_tests, opt$min_shared_snps), "\n")
}

# Identify candidates for Tier 2. --tier2_threshold has no default (30 Nov 2026: it was read but
# never defined, so no gene ever went on to HyPrColoc, without a word); without it, HyPrColoc is
# not run, and this says so. OWNER DECISION, open: the --tier2_threshold value
if (run_hypr && is.null(opt$tier2_threshold)) {
    cat("  HyPrColoc not run: --tier2_threshold (the PP4 at which a gene goes on to it) is not set; no value is decided\n")
    tier2_candidates <- data.table()
} else if (!run_hypr || nrow(tier1_combined) == 0) {
    tier2_candidates <- data.table()
} else {
    tier2_candidates <- tier1_combined[PP4 >= opt$tier2_threshold]
    cat("  Candidates for Tier 2 (PP4 ≥", opt$tier2_threshold, "):", nrow(tier2_candidates), "\n")
    if (length(qtl_types) < 2) cat("  HyPrColoc not run: it tests a gene across two or more QTL types, and --qtl_types names one (", qtl_types, ")\n")
}

# ============================================================================
# TIER 2: HyPrColoc (multi-trait on candidates)
# ============================================================================
if (nrow(tier2_candidates) > 0 && has_hyprcoloc) {
    cat("\n")
    cat("════════════════════════════════════════════════════════════════════\n")
    cat("TIER 2: HyPrColoc - Multi-trait colocalization\n")
    cat("════════════════════════════════════════════════════════════════════\n\n")

    tier2_results <- list()
    # 9 Dec 2026: the loop variable was called gene, so tier2_candidates[gene == gene] took every row;
    # the traits' betas were stacked by row position, not matched by SNP. Now: per candidate gene, the
    # GWAS plus each (QTL type, dataset) it passed with, on the SNPs all of them share, allele-aligned
    for (g_cand in unique(tier2_candidates$gene)) {
        cat("Testing", g_cand, "across traits...\n")
        rows <- tier2_candidates[gene == g_cand]
        if (uniqueN(rows$qtl_type) < 2) {
            cat("  Only 1 QTL type - skipping multi-trait test\n")
            note_skip("hyprcoloc", paste(unique(rows$qtl_type), collapse = ";"), paste(rows$dataset, collapse = ";"), g_cand, NA_integer_, NA_integer_,
                      "passed --tier2_threshold in one QTL type only")
            next
        }
        units <- lapply(seq_len(nrow(rows)), function(i) hypr_store[[paste(rows$qtl_type[i], rows$dataset[i], g_cand, sep = "\r")]])
        common_snps <- Reduce(intersect, lapply(units, `[[`, "snp"))
        trait_names <- c("GWAS", paste(rows$qtl_type, rows$dataset, sep = ":"))
        if (length(common_snps) < opt$min_shared_snps) {
            cat("  Insufficient data for HyPrColoc (", length(common_snps), "SNPs shared by all traits)\n")
            note_skip("hyprcoloc", paste(rows$qtl_type, collapse = ";"), paste(rows$dataset, collapse = ";"), g_cand, NA_integer_, length(common_snps),
                      sprintf("fewer than %d SNPs shared by the GWAS and every QTL trait", opt$min_shared_snps))
            next
        }
        u1 <- units[[1]][match(common_snps, units[[1]]$snp)]
        beta_matrix <- cbind(u1$beta_gwas, vapply(units, function(u) u$beta_qtl[match(common_snps, u$snp)], numeric(length(common_snps))))
        se_matrix   <- cbind(u1$se_gwas,   vapply(units, function(u) u$se_qtl[match(common_snps, u$snp)],   numeric(length(common_snps))))
        colnames(beta_matrix) <- colnames(se_matrix) <- trait_names
        rownames(beta_matrix) <- rownames(se_matrix) <- common_snps
        tryCatch({
            res <- hyprcoloc::hyprcoloc(effect.est = beta_matrix, effect.se = se_matrix, trait.names = trait_names, snp.id = common_snps)
            if (!is.null(res$results)) {
                rr <- as.data.table(res$results)            # HyPrColoc's own table, every row (raw)
                # qtl_type: every QTL type in the trait set, ';'-joined (COLOC_COMBINE splits it, so the gene's
                # HyPrColoc row meets its coloc_susie / opera rows in the consensus); alleles_checked: FALSE when
                # a QTL type was matched on ID only (HyPrColoc is run without LD here, so its PPs do not use the sign)
                tier2_results[[g_cand]] <- cbind(data.table(gene = g_cand, qtl_type = paste(sort(unique(rows$qtl_type)), collapse = ";"),
                                                            alleles_checked = all(unlist(qt_mode[unique(rows$qtl_type)]) == "alleles"),
                                                            n_traits = length(trait_names),
                                                            traits = paste(trait_names, collapse = ";"), n_snps = length(common_snps)), rr)
                if ("posterior_prob" %in% names(rr) && any(rr$posterior_prob >= 0.8, na.rm = TRUE))
                    cat("  ✓ Multi-trait colocalization PP:", round(max(rr$posterior_prob, na.rm = TRUE), 3), "\n")
            }
        }, error = function(e) {
            note_error("hyprcoloc", paste(trait_names, collapse = ";"), g_cand, conditionMessage(e))
            cat("  HyPrColoc error for", g_cand, ":", conditionMessage(e), "\n")
        })
    }
    if (length(coloc_errors) > 0) fwrite(rbindlist(coloc_errors), paste0(opt$output_prefix, ".coloc_errors.tsv"), sep = "\t")
    if (length(skipped_rows) > 0) fwrite(rbindlist(skipped_rows, use.names = TRUE, fill = TRUE), paste0(opt$output_prefix, ".coloc_skipped.tsv"), sep = "\t")

    if (length(tier2_results) > 0) {
        tier2_combined <- rbindlist(tier2_results, fill = TRUE)
        tier2_file <- paste0(opt$output_prefix, ".hyprcoloc.tsv")
        fwrite(tier2_combined, tier2_file, sep = "\t")
        cat("\nTier 2 results:", tier2_file, "\n")
    }
} else if (nrow(tier2_candidates) > 0) {
    cat("\nhyprcoloc not installed - skipping Tier 2\n")
    cat("Install with: devtools::install_github('cnfoley/hyprcoloc')\n")
}

# ============================================================================
# SMR (single-SNP, lead QTL variant; computed in the loop above)
# ============================================================================
if (run_smr) {
    cat("\n════════════════════════════════════════════════════════════════════\n")
    cat("SMR - single-SNP test at each (dataset, gene)'s lead QTL variant (Zhu et al. 2016); no HEIDI\n")
    cat("════════════════════════════════════════════════════════════════════\n")
    cat("Testing", length(all_genes), "genes across", length(qtl_types), "QTL types\n")
    smr_file <- paste0(opt$output_prefix, ".smr.tsv")
    if (length(smr_results) > 0) {
        smr_dt <- rbindlist(smr_results, fill = TRUE)
        # Instrument: the lead QTL variant must pass --smr_peqtl (Zhu et al. 2016; SMR's --peqtl-smr). A row
        # that does not is kept for the record but gets no FDR and is never significant.
        smr_dt[, instrument_ok := !is.na(qtl_pvalue) & qtl_pvalue < opt$smr_peqtl]
        # FDR within each QTL type over the instrumented rows only, Bonferroni across types (descriptive)
        smr_dt[, fdr_within_qtl := NA_real_]
        smr_dt[instrument_ok == TRUE, fdr_within_qtl := p.adjust(smr_p, method = "BH"), by = qtl_type]
        smr_dt[, bonf_across_qtl := pmin(smr_p * length(qtl_types), 1)]
        smr_dt[, significant := instrument_ok & !is.na(fdr_within_qtl) & fdr_within_qtl < opt$smr_fdr]
        smr_dt[, method := "SMR (single SNP, lead QTL variant, no HEIDI)"]
        smr_dt <- smr_dt[order(smr_p)]
        fwrite(smr_dt, smr_file, sep = "\t")
        cat("  pairs tested:", nrow(smr_dt), " with an instrument (QTL p <", opt$smr_peqtl, "):", sum(smr_dt$instrument_ok),
            " significant (BH FDR <", opt$smr_fdr, "within type, instrumented rows):", sum(smr_dt$significant, na.rm = TRUE), "\n")
        cat("  SMR results:", smr_file, "\n")
        sig <- smr_dt[significant == TRUE]
        if (nrow(sig) > 0) fwrite(sig, paste0(opt$output_prefix, ".smr.significant.tsv"), sep = "\t")
    } else {
        cat("  SMR: no gene-QTL pair tested (no table written); why each was not is in ", opt$output_prefix, ".coloc_skipped.tsv\n", sep = "")
    }
    if (length(skipped_rows) > 0) fwrite(rbindlist(skipped_rows, use.names = TRUE, fill = TRUE), paste0(opt$output_prefix, ".coloc_skipped.tsv"), sep = "\t")
}

# ============================================================================
# OPERA: the OPERA program, through bin/opera_tools.py (one BESD per QTL dataset, this stratum's LD reference)
# ============================================================================
if (!run_opera) cat("\nOPERA not run (", if (!"opera" %in% methods) "--methods does not name it" else "--no_opera", ")\n", sep = "")
if (run_opera) {
    cat("\n════════════════════════════════════════════════════════════════════\n")
    cat("OPERA - the OPERA program (Wu et al. 2023): stage 1 --estimate-pi, stage 2 per chromosome\n")
    cat("════════════════════════════════════════════════════════════════════\n")
    od <- paste0(opt$output_prefix, ".opera_work")
    dir.create(od, showWarnings = FALSE, recursive = TRUE)
    py <- Sys.which("python3")
    if (!nzchar(py)) stop("--methods opera: python3 (with pandas) is needed for bin/opera_tools.py", call. = FALSE)
    tool <- function(args, what) {
        cat("  $ opera_tools.py", paste(args, collapse = " "), "\n")
        rc <- system2(py, c(shQuote(opera_tools), vapply(args, shQuote, "")))
        if (rc != 0) stop("OPERA step failed (", what, ", exit ", rc, "): no OPERA result is written", call. = FALSE)
    }
    bim <- paste0(opt$geno, ".bim")
    exposures <- list()
    for (qt in qtl_types) {
        qf <- qtl_file_of(qt)
        keep_cols <- intersect(c("dataset", "qtl_type"), names(fread(qf, nrows = 0)))
        q <- if (length(keep_cols)) fread(qf, select = keep_cols) else data.table()
        dsets <- if ("dataset" %in% names(q)) unique(as.character(q[if ("qtl_type" %in% names(q)) qtl_type == qt else TRUE]$dataset)) else qt
        if (!is.null(qtl_sel)) dsets <- intersect(dsets, qtl_sel)
        for (ds in dsets) {
            tag <- gsub("[^A-Za-z0-9_.-]", "_", paste(qt, ds, sep = "."))
            qry <- file.path(od, paste0(tag, ".query.txt")); pm <- file.path(od, paste0(tag, ".probe_map.tsv"))
            args <- c("make-query", "--qtl", qf, "--dataset", ds, "--qtl-type", qt, "--bim", bim, "--out", qry, "--probe-map", pm,
                      "--log", file.path(od, "make_inputs.log"))
            if (!is.null(opt$opera_gene_pos)) args <- c(args, "--gene-pos", opt$opera_gene_pos)
            tool(args, paste("query", ds))
            tool(c("make-besd", "--query", qry, "--out", file.path(od, tag), "--opera", opt$opera_bin), paste("BESD", ds))
            exposures[[length(exposures) + 1]] <- data.table(besd_prefix = file.path(od, tag), dataset = ds, qtl_type = qt, probe_map = pm)
        }
    }
    if (length(exposures) == 0) stop("--methods opera: no QTL dataset to give OPERA (types ", paste(qtl_types, collapse = ", "),
                                     if (!is.null(qtl_sel)) paste0("; selection ", paste(qtl_sel, collapse = ", ")) else "", ")", call. = FALSE)
    ex_file <- file.path(od, "exposures.tsv")
    fwrite(rbindlist(exposures), ex_file, sep = "\t")
    ma <- file.path(od, "gwas.ma")
    ma_args <- c("make-ma", "--gwas", opt$gwas, "--bim", bim, "--out", ma, "--log", file.path(od, "make_inputs.log"))
    if (!is.null(opt$gwas_n)) ma_args <- c(ma_args, "--n", opt$gwas_n)
    tool(ma_args, "GWAS .ma")
    tool(c("run", "--exposures", ex_file, "--gwas-ma", ma, "--bfile", opt$geno, "--opera", opt$opera_bin,
           "--threads", opt$threads, "--thresh-ppa", opt$opera_thresh_ppa, "--thresh-heidi", opt$opera_thresh_heidi,
           "--out", opt$output_prefix), "OPERA stages 1 and 2")
    op <- fread(paste0(opt$output_prefix, ".opera.tsv"))
    cat("  OPERA reported", nrow(op), "association(s) at PPA >=", opt$opera_thresh_ppa, "and p_HEIDI >=", opt$opera_thresh_heidi,
        "(every combination's PPA: ", opt$output_prefix, ".opera.combo.tsv)\n", sep = " ")
}

# ============================================================================
# Summary
# ============================================================================
cat("\n")
cat("╔══════════════════════════════════════════════════════════════════╗\n")
cat("║                  COLOCALIZATION COMPLETE                         ║\n")
cat("╠══════════════════════════════════════════════════════════════════╣\n")

if (nrow(tier1_combined) > 0) {
    n_coloc <- sum(tier1_combined$colocalizes, na.rm = TRUE)
    cat(sprintf("║ Tier 1 (coloc.susie):                                            ║\n"))
    cat(sprintf("║   Genes tested: %-48d ║\n", nrow(tier1_combined)))
    cat(sprintf("║   Colocalized (PP4 ≥ %.1f): %-36d ║\n", opt$pp4_threshold, n_coloc))

    # By QTL type
    cat("║   By QTL type:                                                   ║\n")
    for (qt in unique(tier1_combined$qtl_type)) {
        n_qt <- sum(tier1_combined$qtl_type == qt & tier1_combined$colocalizes, na.rm = TRUE)
        cat(sprintf("║     %-8s: %-50d ║\n", qt, n_qt))
    }
}

cat("╚══════════════════════════════════════════════════════════════════╝\n")

cat("\nDone!\n")
