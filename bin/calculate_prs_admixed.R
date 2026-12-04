#!/usr/bin/env Rscript

# ============================================================================
# Multi-Method PRS for Admixed Populations
# ============================================================================
# Comprehensive PRS calculation using methods optimized for diverse ancestries
#
# PRIMARY METHOD:
#   PRS-CSx - Multi-ancestry PRS using ancestry-specific GWAS + LD references
#             Gold standard for admixed populations
#
# ADJUNCT METHODS (local ancestry-aware):
#   GAUDI       - Local ancestry-informed PRS
#   DiscoDivas  - Disentangling PRS by local ancestry
#   SDPR_admix  - Admixture-aware sparse Dirichlet process regression
#   MUSSEL      - Multi-ancestry stacking ensemble learner
#   PROSPER     - Polygenic Risk Score using Optimal Penalized Regression
#
# NOTE: NO Clumping+Thresholding (C+T) methods - they underperform in admixed
# ============================================================================

suppressPackageStartupMessages({
    library(data.table)
    library(optparse)
})

# ============================================================================
# Command-line Arguments
# ============================================================================
option_list <- list(
    # Method selection
    make_option(c("--method"), type = "character", default = "prs_csx",
                help = "Method: prs_csx, gaudi, disco_divas, sdpr_admix, mussel, prosper, all [default: prs_csx]"),

    # Input: GWAS summary statistics
    make_option(c("--sumstats"), type = "character", default = NULL,
                help = "GWAS summary statistics (single ancestry or joint)"),
    make_option(c("--sumstats_dir"), type = "character", default = NULL,
                help = "Directory with ancestry-specific sumstats (for PRS-CSx)"),
    make_option(c("--sumstats_pattern"), type = "character", default = "{ancestry}.sumstats.gz",
                help = "Pattern for ancestry-specific sumstats [default: {ancestry}.sumstats.gz]"),

    # Input: LD reference
    make_option(c("--ld_ref"), type = "character", default = NULL,
                help = "LD reference panel directory"),
    make_option(c("--ld_ref_pattern"), type = "character", default = "{ancestry}/",
                help = "Pattern for ancestry-specific LD refs [default: {ancestry}/]"),
    make_option(c("--use_cohort_ld"), action = "store_true", default = FALSE,
                help = "Use cohort-specific LD (from calculate_cohort_ld.R)"),
    make_option(c("--cohort_ld_dir"), type = "character", default = NULL,
                help = "Directory with cohort-specific LD files"),

    # Input: Genotypes (for scoring)
    make_option(c("--geno"), type = "character", default = NULL,
                help = "Genotype file prefix (PLINK format)"),
    make_option(c("--gds"), type = "character", default = NULL,
                help = "GDS file (alternative to PLINK)"),

    # Input: Local ancestry (for LA-aware methods)
    make_option(c("--local_ancestry"), type = "character", default = NULL,
                help = "Local ancestry files prefix (RFMix MSP format)"),
    make_option(c("--tractor_prefix"), type = "character", default = NULL,
                help = "Tractor prefix (files named by ancestry: .dosage.<anc>.txt.gz, .ancdose.<anc>.tsv.gz) for local-ancestry PARTIAL scores"),
    make_option(c("--ancestry_index_map"), type = "character", default = NULL,
                help = paste("anc_index<TAB>label table (the handoff's local_ancestry/flare_index_map.tsv), needed only",
                             "when the Tractor files are numbered (anc0, 0, ...) instead of named by ancestry")),
    make_option(c("--weights"), type = "character", default = NULL,
                help = "Ancestry-specific weights: Tractor-GENESIS sumstats (BETA_<anc>, ALT) or a table with ID, A1, BETA_<anc>"),
    make_option(c("--la_p_threshold"), type = "numeric", default = 1e-5,
                help = paste("When --weights is a Tractor-GENESIS file: keep variants with P_JOINT below this; P_TOTAL on the pooled",
                             "file, whose P_JOINT is Fisher's combination (its '## P_JOINT=' line) [default: 1e-5]")),

    # Ancestry specification
    make_option(c("--ancestries"), type = "character", default = "EUR,AFR",
                help = "Comma-separated ancestries [default: EUR,AFR]"),
    make_option(c("--target_ancestry"), type = "character", default = NULL,
                help = "Target population ancestry (for weighting)"),

    # Ancestry proportions (for target population)
    make_option(c("--ancestry_props"), type = "character", default = NULL,
                help = "Global ancestry proportions: 'EUR:0.6,AFR:0.3,AMR:0.1'"),

    # Sample info
    make_option(c("--sample_file"), type = "character", default = NULL,
                help = "Sample file with ancestry assignments"),

    # PRS-CSx specific
    make_option(c("--phi"), type = "numeric", default = NULL,
                help = "PRS-CSx phi parameter (NULL for auto-tuning)"),
    make_option(c("--n_iter"), type = "integer", default = 1000,
                help = "MCMC iterations [default: 1000]"),
    make_option(c("--n_burnin"), type = "integer", default = 500,
                help = "MCMC burn-in [default: 500]"),

    # Output
    make_option(c("-o", "--output_prefix"), type = "character", default = "prs",
                help = "Output file prefix [default: prs]"),

    # Validation
    make_option(c("--phenotype"), type = "character", default = NULL,
                help = "Phenotype file for validation"),
    make_option(c("--trait"), type = "character", default = NULL,
                help = "Trait column for validation"),
    make_option(c("--trait_type"), type = "character", default = NULL,
                help = "Trait type: binary, quantitative, survival [default: auto-detect]"),
    make_option(c("--time_col"), type = "character", default = NULL,
                help = "Time column for survival analysis"),
    make_option(c("--event_col"), type = "character", default = NULL,
                help = "Event column for survival analysis"),
    make_option(c("--time_origin"), type = "character", default = "diagnosis",
                help = paste("Survival time origin in validation: diagnosis (the times as shipped) or eoi (time - --eoi_col;",
                             "a sample with its event or censoring at or before it, or without it, is left out and counted), as in the GWAS")),
    make_option(c("--eoi_col"), type = "character", default = "eoi_day",
                help = "The landmark column for --time_origin eoi [default: eoi_day]"),
    make_option(c("--sample_subset"), type = "character", default = NULL,
                help = "column=value[,value...]: validate in these samples only, as the GWAS did (SAMPLE_SUBSET)"),
    make_option(c("--validate"), action = "store_true", default = FALSE,
                help = "Run validation analysis"),
    # The survival GWAS's children (RL-3, decided 1 Dec 2026) and the heterozygosity outliers (QC-3), as the GWAS
    make_option(c("--survival_relatedness"), type = "character", default = NULL,
                help = paste("Survival validation: the GWAS's SURVIVAL_RELATEDNESS. auto / unrelated: --relatedness_decision names the",
                             "analysis's primary model (step 1a): unrelated = its unrelated set only; frailty = everyone (the validation's",
                             "Cox model has no kinship model, said so). frailty, spagrm: everyone, said so")),
    make_option(c("--binary_relatedness"), type = "character", default = NULL,
                help = paste("Binary validation (2 Dec 2026): the GWAS's BINARY_RELATEDNESS. auto / unrelated: --relatedness_decision's",
                             "binary decision of the analysis: unrelated = its unrelated set only; grm = everyone (the validation's",
                             "model has no kinship model, said so). grm: everyone, said so")),
    make_option(c("--relatedness_decision"), type = "character", default = NULL,
                help = "Step 1a's decision table (<results>/relatedness/unrelated.counts.tsv)"),
    make_option(c("--relatedness_analysis"), type = "character", default = "POOLED",
                help = "The analysis's row in --relatedness_decision: the validation is a whole-cohort analysis [default: POOLED]"),
    make_option(c("--het_flags"), type = "character", default = NULL, help = "The bundle's qc/heterozygosity_flags.tsv"),
    make_option(c("--het_exclude"), type = "character", default = "none",
                help = "outliers: the |z| > 4 outliers are left out of the validation (HET_OUTLIERS=exclude); none: everyone [default: none]"),
    make_option(c("--sample_exclusions"), type = "character", default = NULL,
                help = "The owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026; one ID per line, a reason after it): left out of the validation, as of the GWAS"),

    # Ancestry stratification for validation
    make_option(c("--ancestry_col"), type = "character", default = NULL,
                help = "Column with ancestry group labels for stratified validation"),
    make_option(c("--ancestry_prop_cols"), type = "character", default = NULL,
                help = "Comma-separated ancestry proportion columns (e.g., EUR_prop,AFR_prop)"),
    make_option(c("--stratify_validation"), action = "store_true", default = TRUE,
                help = "Run ancestry-stratified validation [default: TRUE]"),

    # GWAS type matching
    make_option(c("--gwas_type"), type = "character", default = "joint",
                help = "GWAS type: joint, tractor_la, ancestry_specific [default: joint]"),
    make_option(c("--match_gwas_to_method"), action = "store_true", default = TRUE,
                help = "Auto-match GWAS type to appropriate PRS method [default: TRUE]"),

    # Runtime
    make_option(c("--threads"), type = "integer", default = 4,
                help = "Number of threads [default: 4]"),
    make_option(c("-v", "--verbose"), action = "store_true", default = FALSE,
                help = "Verbose output"),

    # SLURM array job support
    make_option(c("--array_index"), type = "integer", default = NULL,
                help = "SLURM array task index (for parallelization)"),
    make_option(c("--array_total"), type = "integer", default = NULL,
                help = "Total SLURM array tasks")
)

# Shared Tractor file resolution (bin/tractor_io.R, next to this script)
.prs_dir <- local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
    if (length(f) > 0) dirname(normalizePath(f[1])) else "."
})
source(file.path(.prs_dir, "tractor_io.R"))
source(file.path(.prs_dir, "landmark.R"))      # landmark_eoi (--time_origin eoi), parse_sample_subset, as in the GWAS
source(file.path(.prs_dir, "qc_assert.R"))     # qc_account (sample accounting)
source(file.path(.prs_dir, "sumstats_io.R"))   # sumstats_meta, sumstats_p_joint_is_fisher (the --weights table's '##' lines)
source(file.path(.prs_dir, "unrelated_set.R")) # read_relatedness_decision, read_kept (the survival GWAS's children)

# run_checked(cmd, what, ...): run a shell command and stop when it exits non-zero (30 Nov 2026: the
# exit status of system() was not checked, so a failed external tool let the script go on, reading
# whatever files were or were not there)
run_checked <- function(cmd, what, ...) {
    rc <- system(cmd, ...)
    if (!identical(as.integer(rc), 0L)) stop(what, " failed (exit ", rc, "): ", cmd, call. = FALSE)
    invisible(0L)
}

opt <- parse_args(OptionParser(
    option_list = option_list,
    prog = "calculate_prs_admixed.R",
    description = "Multi-method PRS for admixed populations"
))

# ============================================================================
# SLURM Array Job Detection
# ============================================================================
slurm_task_id <- opt$array_index
if (is.null(slurm_task_id)) {
    slurm_task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", ""))
    if (is.na(slurm_task_id)) slurm_task_id <- NULL
}

slurm_task_count <- opt$array_total
if (is.null(slurm_task_count)) {
    slurm_task_count <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", ""))
    if (is.na(slurm_task_count)) slurm_task_count <- NULL
}

if (!is.null(slurm_task_id)) {
    cat("Running as SLURM array task:", slurm_task_id, "\n")

    # Can use array ID to select method, chromosome, or ancestry
    available_methods <- c("prs_csx", "gaudi", "disco_divas", "sdpr_admix", "mussel", "prosper")

    if (opt$method == "all" && slurm_task_id <= length(available_methods)) {
        opt$method <- available_methods[slurm_task_id]
        cat("  Method (from array):", opt$method, "\n")
    }
}

# Set thread count from SLURM
slurm_cpus <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", ""))
if (!is.na(slurm_cpus) && slurm_cpus > 0) {
    opt$threads <- slurm_cpus
}

# ============================================================================
# Ancestry Configuration for Latino Cohort
# ============================================================================
# Primary strata (run separately): EUR, AAC, LAT1, LAT2
# Small groups (N < MIN_STRATUM_N): Pool to OTHER, meta-analyze into pooled results
# LAT1/LAT2: Run separately as >60% of cohort is Latino

MIN_STRATUM_N <- 50      # smallest stratum (decided 10 Nov 2026)
PRIMARY_ANCESTRIES <- c("EUR", "AAC", "LAT1", "LAT2")

# Parse ancestries
ancestries <- strsplit(opt$ancestries, ",")[[1]]
n_anc <- length(ancestries)

# Parse ancestry proportions if provided
anc_props <- NULL
if (!is.null(opt$ancestry_props)) {
    props <- strsplit(opt$ancestry_props, ",")[[1]]
    anc_props <- sapply(props, function(x) {
        parts <- strsplit(x, ":")[[1]]
        as.numeric(parts[2])
    })
    names(anc_props) <- sapply(props, function(x) strsplit(x, ":")[[1]][1])
}

cat("\n")
cat("╔══════════════════════════════════════════════════════════════════╗\n")
cat("║         Multi-Method PRS for Admixed Populations                ║\n")
cat("╠══════════════════════════════════════════════════════════════════╣\n")
cat(sprintf("║ Method: %-56s ║\n", toupper(opt$method)))
cat(sprintf("║ Ancestries: %-52s ║\n", paste(ancestries, collapse = ", ")))
if (!is.null(anc_props)) {
    props_str <- paste(names(anc_props), round(anc_props, 2), sep = ":", collapse = ", ")
    cat(sprintf("║ Proportions: %-51s ║\n", props_str))
}
cat("╚══════════════════════════════════════════════════════════════════╝\n\n")

# ============================================================================
# Method: PRS-CSx
# ============================================================================
run_prs_csx <- function(sumstats_dir, ld_ref, geno, ancestries, output_prefix, opt) {
    # PRS-CSx: Multi-ancestry PRS
    # Ge et al., Nature Genetics 2022
    # https://github.com/getian107/PRScsx

    cat("Running PRS-CSx...\n")
    cat("  Reference: Ge et al., Nat Genet 2022\n")
    cat("  Uses ancestry-specific GWAS + LD to derive optimal weights\n\n")

    # Check for PRS-CSx
    prscsx_path <- Sys.which("PRScsx.py")
    if (prscsx_path == "") {
        prscsx_path <- file.path(Sys.getenv("PRSCSX_PATH", ""), "PRScsx.py")
        if (!file.exists(prscsx_path)) {
            stop("PRS-CSx not found. Set PRSCSX_PATH or install from https://github.com/getian107/PRScsx")
        }
    }

    # Build command for each chromosome
    results <- list()

    for (chr in 1:22) {
        cat("  Processing chromosome", chr, "\n")

        cmd <- paste(
            "python", prscsx_path,
            "--ref_dir", ld_ref,
            "--bim_prefix", geno,
            "--n_iter", opt$n_iter,
            "--n_burnin", opt$n_burnin,
            "--out_dir", dirname(output_prefix),
            "--out_name", paste0(basename(output_prefix), "_chr", chr),
            "--chrom", chr
        )

        # Add ancestry-specific sumstats
        for (anc in ancestries) {
            ss_file <- file.path(sumstats_dir, gsub("\\{ancestry\\}", anc, opt$sumstats_pattern))
            if (file.exists(ss_file)) {
                cmd <- paste(cmd, paste0("--sst_file_", tolower(anc)), ss_file)

                # Get sample size from sumstats
                ss <- fread(cmd = paste("zcat", shQuote(ss_file), "| head -1000"))
                if ("N" %in% names(ss)) {
                    n_gwas <- max(ss$N, na.rm = TRUE)
                    cmd <- paste(cmd, paste0("--n_gwas_", tolower(anc)), n_gwas)
                }
            }
        }

        # Add phi if specified
        if (!is.null(opt$phi)) {
            cmd <- paste(cmd, "--phi", opt$phi)
        }

        # Run PRS-CSx for this chromosome
        if (opt$verbose) cat("    ", cmd, "\n")
        run_checked(cmd, "PRS-CSx", ignore.stdout = !opt$verbose)
    }

    # Combine across chromosomes and ancestries
    cat("\n  Combining results across chromosomes...\n")

    combined_weights <- list()

    for (anc in ancestries) {
        anc_weights <- data.table()

        for (chr in 1:22) {
            weight_file <- paste0(output_prefix, "_chr", chr, "_", anc, "_pst_eff_a1_b0.5_phi",
                                  ifelse(is.null(opt$phi), "auto", opt$phi), ".txt")
            if (file.exists(weight_file)) {
                w <- fread(weight_file)
                anc_weights <- rbind(anc_weights, w)
            }
        }

        if (nrow(anc_weights) > 0) {
            combined_weights[[anc]] <- anc_weights
            out_file <- paste0(output_prefix, ".", anc, ".weights.tsv.gz")
            fwrite(anc_weights, out_file, sep = "\t", compress = "gzip")
            cat("    ", anc, "weights:", out_file, "\n")
        }
    }

    return(list(method = "prs_csx", weights = combined_weights))
}

# ============================================================================
# Method: GAUDI
# ============================================================================
run_gaudi <- function(sumstats, local_ancestry, geno, ancestries, output_prefix, opt) {
    # GAUDI: Local ancestry-informed PRS
    # Uses local ancestry to weight PRS by ancestry-specific effects

    cat("Running GAUDI...\n")
    cat("  Local ancestry-informed PRS\n")
    cat("  Weights variants by local ancestry at each locus\n\n")

    # Check for GAUDI
    gaudi_path <- Sys.which("gaudi")
    if (gaudi_path == "") {
        gaudi_path <- file.path(Sys.getenv("GAUDI_PATH", ""), "gaudi.py")
    }

    if (!file.exists(gaudi_path) && gaudi_path != "") {
        cat("  GAUDI not found - using R implementation\n")

        # R implementation of GAUDI concept
        # Weight variants by local ancestry proportion

        # Load local ancestry
        if (is.null(local_ancestry)) {
            stop("--local_ancestry required for GAUDI")
        }

        # Read sumstats
        ss <- fread(sumstats)

        # For each ancestry, calculate weighted PRS
        prs_scores <- data.table()

        # Placeholder - actual implementation would:
        # 1. For each individual, get local ancestry at each SNP
        # 2. Weight the effect size by local ancestry
        # 3. PRS_i = sum_j (LA_ij * beta_j * genotype_ij)

        cat("  GAUDI R implementation - placeholder\n")
        cat("  Full implementation requires local ancestry per SNP per individual\n")
    } else {
        # Run GAUDI executable
        cmd <- paste(
            "python", gaudi_path,
            "--sumstats", sumstats,
            "--la", local_ancestry,
            "--geno", geno,
            "--out", output_prefix
        )

        run_checked(cmd, "GAUDI", ignore.stdout = !opt$verbose)
    }

    return(list(method = "gaudi"))
}

# ============================================================================
# Method: DiscoDivas
# ============================================================================
run_disco_divas <- function(sumstats, local_ancestry, geno, ancestries, output_prefix, opt) {
    # DiscoDivas: Disentangling PRS by local ancestry
    # Separates PRS into ancestry-specific components

    cat("Running DiscoDivas...\n")
    cat("  Disentangles PRS into ancestry-specific components\n")
    cat("  Useful for understanding ancestry contribution to risk\n\n")

    # Check for DiscoDivas
    dd_path <- Sys.which("disco_divas")

    if (dd_path == "" || !file.exists(dd_path)) {
        cat("  DiscoDivas not found - using R implementation\n")

        # Conceptual implementation:
        # PRS_EUR = sum(beta_EUR * genotype * I(LA=EUR))
        # PRS_AFR = sum(beta_AFR * genotype * I(LA=AFR))
        # Total PRS = PRS_EUR + PRS_AFR + ...

        if (is.null(local_ancestry)) {
            stop("--local_ancestry required for DiscoDivas")
        }

        # Load sumstats (should have ancestry-specific betas)
        ss <- fread(sumstats)

        # Check for ancestry-specific columns
        has_anc_betas <- all(paste0("BETA_", ancestries) %in% names(ss))

        if (!has_anc_betas) {
            cat("  Warning: Sumstats don't have ancestry-specific betas\n")
            cat("  Using joint beta for all ancestries\n")
        }

        cat("  DiscoDivas R implementation - placeholder\n")
    }

    return(list(method = "disco_divas"))
}

# ============================================================================
# Method: SDPR_admix
# ============================================================================
run_sdpr_admix <- function(sumstats, ld_ref, geno, ancestries, output_prefix, opt) {
    # SDPR_admix: Admixture-aware SDPR
    # Extension of SDPR for admixed populations

    cat("Running SDPR_admix...\n")
    cat("  Admixture-aware sparse Dirichlet process regression\n\n")

    # Check for SDPR
    sdpr_path <- Sys.which("SDPR")
    if (sdpr_path == "") {
        sdpr_path <- file.path(Sys.getenv("SDPR_PATH", ""), "SDPR")
    }

    if (!file.exists(sdpr_path) && sdpr_path != "") {
        stop("SDPR not found. Install from https://github.com/eldronzhou/SDPR")
    }

    # SDPR can use multiple ancestry references
    # Run for each ancestry
    for (anc in ancestries) {
        cat("  Processing", anc, "...\n")

        # Get ancestry-specific sumstats
        if (!is.null(opt$sumstats_dir)) {
            ss_file <- file.path(opt$sumstats_dir, gsub("\\{ancestry\\}", anc, opt$sumstats_pattern))
        } else {
            ss_file <- sumstats  # Use joint sumstats
        }

        # Get ancestry-specific LD
        ld_dir <- file.path(ld_ref, gsub("\\{ancestry\\}", anc, opt$ld_ref_pattern))

        cmd <- paste(
            sdpr_path,
            "-mcmc",
            "-ref_dir", ld_dir,
            "-ss", ss_file,
            "-out", paste0(output_prefix, ".", anc)
        )

        if (opt$verbose) cat("    ", cmd, "\n")
        run_checked(cmd, "SDPR_admix", ignore.stdout = !opt$verbose)
    }

    return(list(method = "sdpr_admix"))
}

# ============================================================================
# Method: MUSSEL
# ============================================================================
run_mussel <- function(sumstats_dir, ld_ref, geno, ancestries, output_prefix, opt) {
    # MUSSEL: Multi-ancestry Stacking Ensemble Learner
    # Combines multiple ancestry-specific PRS using stacking

    cat("Running MUSSEL...\n")
    cat("  Multi-ancestry stacking ensemble learner\n")
    cat("  Optimally combines ancestry-specific PRS\n\n")

    # Check for MUSSEL
    mussel_path <- Sys.which("mussel")

    if (mussel_path == "" || !file.exists(mussel_path)) {
        cat("  MUSSEL not found - using R implementation\n")

        # R implementation of stacking ensemble
        # 1. Calculate PRS for each ancestry
        # 2. Use stacking regression to combine

        # This requires a validation set to train stacking weights
        if (is.null(opt$phenotype)) {
            cat("  Note: Validation phenotype recommended for optimal stacking\n")
        }

        cat("  MUSSEL R implementation - placeholder\n")
        cat("  Full version at: https://github.com/mancusolab/mussel\n")
    }

    return(list(method = "mussel"))
}

# ============================================================================
# Method: PROSPER
# ============================================================================
run_prosper <- function(sumstats, ld_ref, geno, ancestries, output_prefix, opt) {
    # PROSPER: Polygenic Risk Score using Optimal Penalized Regression
    # Multi-ancestry PRS with optimal penalization

    cat("Running PROSPER...\n")
    cat("  Optimal penalized regression for multi-ancestry PRS\n\n")

    # Check for PROSPER
    prosper_path <- Sys.which("prosper")

    if (prosper_path == "" || !file.exists(prosper_path)) {
        cat("  PROSPER not found - using R implementation\n")

        # PROSPER uses penalized regression with ancestry-specific penalties
        # Can use glmnet or similar

        cat("  PROSPER R implementation - placeholder\n")
        cat("  Full version at: https://github.com/bogdanlab/prosper\n")
    }

    return(list(method = "prosper"))
}

# ============================================================================
# Method: local-ancestry PARTIAL PRS (DiscoDivas / GAUDI idea, R implementation)
# ============================================================================
# For each person i and ancestry background a:
#     PRS_a,i = sum_j  w_a,j * Dose_a,ij
# Dose_a,ij = copies of the effect allele carried on haplotypes of ancestry a
# (Tractor ancdose files); w_a,j = ancestry-specific effect (Tractor-GENESIS
# BETA_<a>, or per-ancestry posterior weights). Total PRS = sum_a PRS_a.
# Output: per-person partial scores, total, z-score, and the share of the
# score carried on each ancestral background.
run_la_partial <- function(weights_file, tractor_prefix, ancestries, output_prefix, opt) {
    cat("Running local-ancestry PARTIAL PRS...\n")
    cat("  PRS_anc,i = sum_j w_anc,j * Dose_anc,ij  (Tractor dosages x ancestry-specific effects)\n\n")
    if (is.null(weights_file) || !file.exists(weights_file)) stop("--weights required for la_partial")
    if (is.null(tractor_prefix)) stop("--tractor_prefix required for la_partial")

    # --weights may be:
    #   (a) a directory or comma-separated list of PRS-CSx per-ancestry weight
    #       files (<...>.<anc>.weights.tsv.gz; columns CHR SNP BP A1 A2 BETA)
    #       -> PREFERRED: shrunk posterior effects, one per ancestry
    #   (b) a Tractor-GENESIS sumstats file (BETA_<anc>, ALT, P_JOINT)
    #       -> raw betas, thresholded on P_JOINT (no shrinkage); on the pooled file (POOLED.ivw_descriptive,
    #          the SLURM fallback) P_JOINT is Fisher's combination, descriptive: thresholded on P_TOTAL (30 Nov 2026)
    #   (c) any table with ID, A1, BETA_<anc>
    load_weights <- function(spec, ancestries) {
        files <- if (dir.exists(spec)) list.files(spec, pattern = "weights\\.tsv(\\.gz)?$", full.names = TRUE, recursive = TRUE)
                 else strsplit(spec, ",")[[1]]
        per_anc <- list()
        for (a in ancestries) {
            f <- files[grepl(paste0("[._]", a, "[._]"), basename(files))]
            if (length(f) >= 1) per_anc[[a]] <- f[1]
        }
        if (length(per_anc) > 0) {
            cat("  Per-ancestry (PRS-CSx-style) weights:", paste(names(per_anc), collapse = ", "), "\n")
            tabs <- lapply(names(per_anc), function(a) {
                d <- fread(per_anc[[a]])
                if (all(grepl("^V[0-9]+$", names(d))) && ncol(d) >= 6) setnames(d, 1:6, c("CHR", "SNP", "BP", "A1", "A2", "BETA"))
                idc <- intersect(c("SNP", "ID", "rsid", "variant_id"), names(d))[1]
                bc  <- intersect(c("BETA", "beta", "weight", "effect"), names(d))[1]
                ac  <- intersect(c("A1", "ALT", "effect_allele", "EA"), names(d))[1]
                out <- data.table(ID = as.character(d[[idc]]), A1 = toupper(as.character(d[[ac]])), b = as.numeric(d[[bc]]))
                setnames(out, "b", paste0("BETA_", a)); out
            })
            w <- Reduce(function(x, y) merge(x, y, by = c("ID", "A1"), all = TRUE), tabs)
            return(list(w = w, source = "prscsx"))
        }
        if (length(files) == 1 && file.exists(files)) return(list(w = fread(files), source = "table", meta = sumstats_meta(files)))
        stop("Cannot interpret --weights: ", spec)
    }
    lw <- load_weights(weights_file, ancestries)
    w <- lw$w
    idc <- intersect(c("ID", "SNP", "variant_id", "rsid"), names(w))[1]
    if (is.na(idc)) stop("weights file needs an ID column")
    setnames(w, idc, "ID")
    ea_col <- intersect(c("ALT", "A1", "effect_allele", "EA"), names(w))[1]
    is_tractor <- "P_JOINT" %in% names(w)
    if (lw$source == "prscsx") cat("  Using shrunk per-ancestry posterior weights (", nrow(w), " variants)\n", sep = "")
    if (is_tractor) {
        sel_col <- "P_JOINT"
        # a survival table of SURVIVAL_RELATEDNESS=spagrm (2 Dec 2026): its Tractor terms (the per-ancestry betas these
        # weights are) were not tested, NA; refused rather than weighted with nothing
        if (sumstats_p_joint_not_tested(lw$meta %||% character()))
            stop("--weights ", weights_file, ": its P_JOINT and per-ancestry terms were not tested (its '## P_JOINT=' line: ",
                 "SURVIVAL_RELATEDNESS=spagrm), so it has no per-ancestry betas to weight by; use a primary-model table")
        if (sumstats_p_joint_is_fisher(lw$meta %||% character())) {
            if (!"P_TOTAL" %in% names(w)) stop("--weights ", weights_file, ": its P_JOINT is Fisher's combination of the strata's ",
                                                "(descriptive, its '## P_JOINT=' line) and it has no P_TOTAL to select variants on")
            sel_col <- "P_TOTAL"
            cat("  The weights file's P_JOINT is Fisher's combination of the strata's (descriptive): variants selected on P_TOTAL\n")
        }
        n0 <- nrow(w); w <- w[!is.na(get(sel_col)) & get(sel_col) < opt$la_p_threshold]
        cat("  Tractor-GENESIS weights: kept", nrow(w), "of", n0, "variants at", sel_col, "<", opt$la_p_threshold, "\n")
        cat("  NOTE: raw betas without shrinkage; prefer per-ancestry PRS-CSx posterior weights when available\n")
    }
    if (nrow(w) == 0) stop("No variants left in weights")

    # weight per ancestry: BETA_<anc>, else a shared BETA
    wcols <- sapply(ancestries, function(a) {
        c1 <- paste0("BETA_", a); if (c1 %in% names(w)) c1 else if ("BETA" %in% names(w)) "BETA" else NA
    })
    if (any(is.na(wcols))) stop("No BETA_<anc> or BETA column for: ", paste(ancestries[is.na(wcols)], collapse = ","))
    if (any(wcols == "BETA")) cat("  WARNING: shared BETA used for", paste(ancestries[wcols == "BETA"], collapse = ","), "(no ancestry-specific effect)\n")

    # Which file holds which ancestry: by label, or numbered and mapped through --ancestry_index_map;
    # never by position in --ancestries (bin/tractor_io.R)
    index_map <- if (!is.null(opt$ancestry_index_map)) read_index_map(opt$ancestry_index_map) else NULL
    read_dose <- function(a) {
        r <- resolve_tractor_file(tractor_prefix, a, "dosage", index_map)
        cat("  ", a, ": ", basename(r$path), " (", r$how, ")\n", sep = "")
        d <- fread(r$path)
        info <- intersect(names(d), c("CHR", "CHROM", "#CHROM", "POS", "BP", "ID", "SNP", "REF", "ALT"))
        idn <- intersect(c("ID", "SNP"), names(d))[1]
        ids <- if (!is.na(idn)) as.character(d[[idn]]) else paste0(d[[1]], ":", d[[2]])
        alt <- if ("ALT" %in% names(d)) as.character(d$ALT) else NA
        m <- as.matrix(d[, setdiff(names(d), info), with = FALSE]); rownames(m) <- ids
        list(m = m, alt = alt, ids = ids)
    }

    scores <- NULL; used <- list()
    for (k in seq_along(ancestries)) {
        a <- ancestries[k]
        dd <- read_dose(a)
        common <- intersect(w$ID, dd$ids)
        if (length(common) == 0) { cat("  ", a, ": no overlapping variants\n"); next }
        wa <- w[match(common, ID)]
        beta <- as.numeric(wa[[wcols[k]]])
        # align effect allele to the dosage ALT allele
        if (!is.na(ea_col) && !all(is.na(dd$alt))) {
            alt_d <- dd$alt[match(common, dd$ids)]
            flip <- !is.na(alt_d) & toupper(as.character(wa[[ea_col]])) != toupper(alt_d)
            beta[flip] <- -beta[flip]
            if (any(flip)) cat("  ", a, ": flipped", sum(flip), "weights to the dosage ALT allele\n")
        }
        beta[is.na(beta)] <- 0
        D <- dd$m[common, , drop = FALSE]; D[is.na(D)] <- 0
        s <- as.numeric(crossprod(D, beta))           # per-sample partial score
        names(s) <- colnames(D)
        if (is.null(scores)) scores <- data.table(sample_id = names(s))
        scores[[paste0("PRS_", a)]] <- s[scores$sample_id]
        used[[a]] <- data.table(ancestry = a, n_variants = length(common), mean = mean(s), sd = sd(s))
        cat("  ", a, ":", length(common), "variants | mean", signif(mean(s), 3), "| sd", signif(sd(s), 3), "\n")
    }
    if (is.null(scores)) stop("No partial scores computed")
    pcols <- grep("^PRS_", names(scores), value = TRUE)
    scores[, PRS_total := rowSums(.SD, na.rm = TRUE), .SDcols = pcols]
    scores[, PRS_total_z := (PRS_total - mean(PRS_total)) / sd(PRS_total)]
    abs_sum <- rowSums(abs(scores[, ..pcols]), na.rm = TRUE)
    for (pc in pcols) scores[[sub("^PRS_", "share_", pc)]] <- abs(scores[[pc]]) / ifelse(abs_sum > 0, abs_sum, NA)

    # optional: association of each partial score with the phenotype
    summ <- rbindlist(used)
    if (!is.null(opt$phenotype) && !is.null(opt$trait) && file.exists(opt$phenotype)) {
        ph <- fread(opt$phenotype); idp <- intersect(c("sample_id", "IID", "ID"), names(ph))[1]
        if (!is.na(idp) && opt$trait %in% names(ph)) {
            ph[[idp]] <- as.character(ph[[idp]])
            mm <- merge(scores, ph[, c(idp, opt$trait), with = FALSE], by.x = "sample_id", by.y = idp)
            summ[, cor_with_trait := sapply(ancestry, function(a) suppressWarnings(cor(mm[[paste0("PRS_", a)]], mm[[opt$trait]], use = "complete.obs")))]
            cat("  Correlation of partial scores with", opt$trait, ":", paste(summ$ancestry, signif(summ$cor_with_trait, 3), collapse = ", "), "\n")
        }
    }
    fwrite(scores, paste0(output_prefix, ".la_partial.scores.tsv"), sep = "\t")
    fwrite(summ, paste0(output_prefix, ".la_partial.summary.tsv"), sep = "\t")
    cat("  Partial scores:", paste0(output_prefix, ".la_partial.scores.tsv"), "\n")
    invisible(list(method = "la_partial", scores = scores))
}

# ============================================================================
# Calculate PRS scores
# ============================================================================
calculate_scores <- function(weights_list, geno_prefix, output_prefix) {
    # Calculate PRS scores from weights

    cat("\nCalculating PRS scores...\n")

    scores <- data.table()

    for (anc in names(weights_list)) {
        weights <- weights_list[[anc]]

        if (nrow(weights) == 0) next

        # Write weights in PLINK score format
        score_file <- paste0(output_prefix, ".", anc, ".score")
        # Format: SNP, A1, BETA
        fwrite(weights[, .(V2, V4, V6)], score_file, sep = "\t", col.names = FALSE)

        # Run PLINK scoring
        cmd <- paste(
            "plink2",
            "--bfile", geno_prefix,
            "--score", score_file, "1", "2", "3",
            "--out", paste0(output_prefix, ".", anc, ".scores")
        )

        run_checked(cmd, paste("plink2 --score", anc), ignore.stdout = TRUE)

        # Read scores
        score_out <- paste0(output_prefix, ".", anc, ".scores.sscore")
        if (file.exists(score_out)) {
            anc_scores <- fread(score_out)
            anc_scores$ancestry <- anc
            scores <- rbind(scores, anc_scores, fill = TRUE)
        }
    }

    return(scores)
}

# ============================================================================
# Combine ancestry-specific PRS
# ============================================================================
combine_prs <- function(scores, ancestries, anc_props = NULL, method = "weighted") {
    # Combine ancestry-specific PRS into final score

    cat("\nCombining ancestry-specific PRS...\n")

    if (method == "weighted" && !is.null(anc_props)) {
        # Weight by global ancestry proportions
        cat("  Method: Weighted by global ancestry proportions\n")

        # ... implementation
    } else if (method == "sum") {
        # Simple sum
        cat("  Method: Simple sum\n")
    } else if (method == "local_ancestry") {
        # Weight by local ancestry per individual
        cat("  Method: Local ancestry weighted (requires LA data)\n")
    }

    return(scores)
}

# ============================================================================
# Run Selected Method
# ============================================================================
results <- NULL

# validate-only: score files already exist in the working directory
if (opt$method == "validate") {
    opt$validate <- TRUE
    cat("Validation-only mode (using existing *.sscore / *.scores.tsv files)\n")
}

# Local-ancestry partial scores (also the R fallback for GAUDI / DiscoDivas)
if (opt$method == "la_partial" || opt$method == "all" ||
    (opt$method %in% c("gaudi", "disco_divas") && !is.null(opt$tractor_prefix) && !is.null(opt$weights))) {
    run_la_partial(opt$weights, opt$tractor_prefix, ancestries,
                   paste0(opt$output_prefix, if (opt$method %in% c("gaudi", "disco_divas")) paste0(".", opt$method) else ""), opt)
}

if (opt$method == "prs_csx" || opt$method == "all") {
    if (is.null(opt$sumstats_dir)) stop("--sumstats_dir required for PRS-CSx")
    if (is.null(opt$ld_ref)) stop("--ld_ref required for PRS-CSx")
    if (is.null(opt$geno)) stop("--geno required for scoring")

    results <- run_prs_csx(opt$sumstats_dir, opt$ld_ref, opt$geno, ancestries,
                           paste0(opt$output_prefix, ".prscsx"), opt)
}

if (opt$method == "gaudi" || opt$method == "all") {
    if (is.null(opt$sumstats)) stop("--sumstats required for GAUDI")
    run_gaudi(opt$sumstats, opt$local_ancestry, opt$geno, ancestries,
              paste0(opt$output_prefix, ".gaudi"), opt)
}

if (opt$method == "disco_divas" || opt$method == "all") {
    if (is.null(opt$sumstats)) stop("--sumstats required for DiscoDivas")
    run_disco_divas(opt$sumstats, opt$local_ancestry, opt$geno, ancestries,
                    paste0(opt$output_prefix, ".discodivas"), opt)
}

if (opt$method == "sdpr_admix" || opt$method == "all") {
    if (is.null(opt$sumstats) && is.null(opt$sumstats_dir)) {
        stop("--sumstats or --sumstats_dir required for SDPR_admix")
    }
    if (is.null(opt$ld_ref)) stop("--ld_ref required for SDPR_admix")
    run_sdpr_admix(opt$sumstats, opt$ld_ref, opt$geno, ancestries,
                   paste0(opt$output_prefix, ".sdpr"), opt)
}

if (opt$method == "mussel" || opt$method == "all") {
    run_mussel(opt$sumstats_dir, opt$ld_ref, opt$geno, ancestries,
               paste0(opt$output_prefix, ".mussel"), opt)
}

if (opt$method == "prosper" || opt$method == "all") {
    run_prosper(opt$sumstats, opt$ld_ref, opt$geno, ancestries,
                paste0(opt$output_prefix, ".prosper"), opt)
}

# ============================================================================
# Validation (if requested)
# ============================================================================
# TRUTH BASIS: Phenotype itself is the ground truth
# - Binary traits: AUC (discrimination) + calibration slope/intercept
# - Quantitative: R² (variance explained) + correlation
# - Survival: C-index (concordance) + hazard ratio per SD
#
# CRITICAL: Must evaluate BOTH overall AND within ancestry strata
# A method might look good overall but systematically fail in some groups
# ============================================================================
if (opt$validate && !is.null(opt$phenotype) && !is.null(opt$trait)) {
    cat("\n")
    cat("════════════════════════════════════════════════════════════════════\n")
    cat("PRS VALIDATION\n")
    cat("════════════════════════════════════════════════════════════════════\n\n")

    cat("TRUTH BASIS: Phenotype outcome (", opt$trait, ")\n")
    cat("  - Discrimination: How well does PRS separate outcomes?\n")
    cat("  - Calibration: Are predicted risks accurate?\n")
    cat("  - Stratification: Performance WITHIN ancestry groups\n\n")

    # Load phenotype
    pheno <- fread(opt$phenotype)
    validation_info <- list(trait = opt$trait)
    # The GWAS's sub-cohort (SAMPLE_SUBSET), counted
    if (!is.null(opt$sample_subset)) {
        ss <- parse_sample_subset(opt$sample_subset)
        if (!ss$column %in% names(pheno)) stop("--sample_subset: column '", ss$column, "' is not in ", opt$phenotype)
        n0 <- nrow(pheno)
        pheno <- pheno[as.character(get(ss$column)) %in% ss$values]
        qc_account("prs_validation_sample_subset", n0, nrow(pheno), paste0("PRS validation ", opt$trait, ": ", ss$column, " in {", paste(ss$values, collapse = ","), "}"))
        cat("Sample subset ", opt$sample_subset, ": ", n0, " -> ", nrow(pheno), " samples\n", sep = "")
        validation_info$sample_subset <- opt$sample_subset
    }

    # Find ID column
    id_cols <- c("IID", "sample_id", "FID", "ID")
    id_col <- intersect(names(pheno), id_cols)[1]

    if (is.na(id_col)) {
        stop("No ID column found in phenotype file")
    }
    # The owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026): left out as in the GWAS, counted
    if (!is.null(opt$sample_exclusions)) {
        sx <- sample_exclusion(as.character(pheno[[id_col]]), read_sample_exclusions(opt$sample_exclusions), opt$sample_exclusions)
        n0 <- nrow(pheno)
        pheno <- pheno[!as.character(get(id_col)) %in% sx$drop]
        qc_account("prs_validation_sample_exclusion", n0, nrow(pheno), paste0("PRS validation ", opt$trait, ": ", sx$note))
        cat("Sample exclusions:", sx$note, "\n")
        validation_info$sample_exclusion <- sx$note
    }
    # Heterozygosity outliers (QC-3, 1 Dec 2026): left out as in the GWAS (--het_exclude outliers), counted
    if (!opt$het_exclude %in% c("outliers", "none")) stop("--het_exclude must be outliers or none")
    if (opt$het_exclude == "outliers" && is.null(opt$het_flags)) stop("--het_exclude outliers needs --het_flags")
    if (!is.null(opt$het_flags)) {
        hx <- het_exclusion(as.character(pheno[[id_col]]), read_het_flags(opt$het_flags), opt$het_exclude, opt$het_flags)
        n0 <- nrow(pheno)
        pheno <- pheno[!as.character(get(id_col)) %in% hx$drop]
        qc_account("prs_validation_het_outliers", n0, nrow(pheno), paste0("PRS validation ", opt$trait, ": ", hx$note))
        cat("Heterozygosity:", hx$note, "\n")
        validation_info$heterozygosity <- hx$note
    }

    # Get trait column (a survival trait is its time and event columns, e.g. efs_time / efs_event)
    if (!opt$trait %in% names(pheno) && is.null(opt$time_col)) {
        stop("Trait '", opt$trait, "' not found in phenotype file")
    }

    # Find ancestry column for stratification
    anc_cols <- c("ancestry", "population", "GRAF_ANC", "global_ancestry",
                  "ancestry_group", "ethnicity", "race")
    anc_col <- intersect(names(pheno), anc_cols)
    if (length(anc_col) > 0) {
        anc_col <- anc_col[1]
        cat("Ancestry column found:", anc_col, "\n")
        cat("  Groups:", paste(unique(pheno[[anc_col]]), collapse = ", "), "\n\n")
    } else {
        anc_col <- NULL
        cat("No ancestry column found - stratified analysis not possible\n")
        cat("  Add column: ancestry, population, GRAF_ANC, or global_ancestry\n\n")
    }

    # Find global ancestry proportion columns (for continuous stratification)
    prop_cols <- grep("^(EUR|AFR|AMR|EAS|SAS|NAT|HISP)(_prop|_frac)?$",
                      names(pheno), value = TRUE, ignore.case = TRUE)

    # Survival data: the trait's own columns when given (--time_col / --event_col, as the SLURM
    # path passes <trait>_time / <trait>_event); otherwise the old name search, kept for callers
    # that pass neither.
    if (!is.null(opt$time_col) || !is.null(opt$event_col)) {
        if (is.null(opt$time_col) || is.null(opt$event_col)) stop("give both --time_col and --event_col")
        missing_cols <- setdiff(c(opt$time_col, opt$event_col), names(pheno))
        if (length(missing_cols) > 0) stop("survival column(s) not in the phenotype file: ", paste(missing_cols, collapse = ", "))
        time_col <- opt$time_col; event_col <- opt$event_col
    } else {
        time_cols <- c("time", "OS_time", "survival_time", "follow_up", "days", "months")
        event_cols <- c("event", "status", "OS_status", "censored", "death")
        time_col <- intersect(names(pheno), time_cols)
        event_col <- intersect(names(pheno), event_cols)
    }
    is_survival <- length(time_col) > 0 && length(event_col) > 0
    if (identical(opt$trait_type, "survival") && !is_survival) stop("--trait_type survival needs --time_col and --event_col")
    # The GWAS's clock (--time_origin eoi): time - the landmark; a sample whose event or censoring is
    # at or before it, or without it, is left out of the validation and counted (bin/landmark.R)
    if (is_survival) {
        validation_info$time_origin <- "diagnosis"
        if (opt$time_origin == "eoi") {
            tc <- time_col[1]; ec <- event_col[1]
            if (!opt$eoi_col %in% names(pheno)) stop("--time_origin eoi: column '", opt$eoi_col, "' is not in ", opt$phenotype)
            has_y <- !is.na(pheno[[tc]]) & !is.na(pheno[[ec]])
            lm <- landmark_eoi(pheno[[tc]], pheno[[ec]], pheno[[opt$eoi_col]])
            n_before <- sum(lm$excluded & has_y & !is.na(pheno[[opt$eoi_col]]))
            n_no_eoi <- sum(lm$excluded & has_y & is.na(pheno[[opt$eoi_col]]))
            note <- sprintf("%d with %s at or before %s, %d without %s", n_before, tc, opt$eoi_col, n_no_eoi, opt$eoi_col)
            qc_account("prs_validation_landmark_eoi", sum(has_y), sum(has_y & !lm$excluded),
                       paste0("PRS validation ", opt$trait, ": time origin = end of induction (", tc, " - ", opt$eoi_col, "); left out: ", note))
            cat("Time origin: end of induction (", tc, " - ", opt$eoi_col, "); left out ", note, "\n", sep = "")
            pheno[[tc]] <- lm$time
            pheno <- pheno[!lm$excluded]
            validation_info$time_origin <- paste0("end_of_induction (", tc, " - ", opt$eoi_col, "; left out: ", note, ")")
        } else if (opt$time_origin != "diagnosis") stop("--time_origin must be diagnosis or eoi")
    }
    # The survival GWAS's children (RL-3, decided 1 Dec 2026): the validation of a survival trait keeps the children of
    # the primary survival model of its analysis (POOLED: the validation is whole-cohort, its rows per ancestry group
    # subsets of it): step 1a's unrelated set where that model is Cox on it, everyone where it is the frailty model (the
    # validation's coxph has no kinship model: the relatives are treated as independent, said so). Binary and
    # quantitative traits are unchanged.
    if (is_survival && !is.null(opt$survival_relatedness)) {
        if (!opt$survival_relatedness %in% c("auto", "unrelated", "frailty", "spagrm")) stop("--survival_relatedness must be auto, unrelated, frailty or spagrm")
        no_kin <- "everyone, relatives kept: the validation's Cox model (C-index, hazard ratio) has no kinship model, so it treats them as independent"
        if (opt$survival_relatedness %in% c("frailty", "spagrm")) {
            # spagrm (2 Dec 2026): the GWAS kept everyone (SPAGRM corrects its P_TOTAL); the validation keeps them too
            validation_info$relatedness <- paste0(opt$survival_relatedness, " (SURVIVAL_RELATEDNESS=", opt$survival_relatedness, "): ", no_kin)
        } else {
            if (is.null(opt$relatedness_decision)) stop("--survival_relatedness ", opt$survival_relatedness, " needs --relatedness_decision (step 1a's unrelated.counts.tsv)")
            dec <- read_relatedness_decision(opt$relatedness_decision, opt$relatedness_analysis)
            mism <- decision_matches(dec, opt$sample_subset, opt$het_exclude)
            if (!is.null(mism)) stop(basename(opt$relatedness_decision), " was chosen for another analysis than this validation's (", mism, ")")
            why <- sub(": the primary model is .*$", "", dec$reason)
            if (dec$primary == "unrelated") {
                keep <- read_kept(dec$kept_file, allow_empty = dec$n_candidates == 0)
                n0 <- nrow(pheno)
                pheno <- pheno[as.character(get(id_col)) %in% keep]
                qc_account("prs_validation_unrelated_set", n0, nrow(pheno),
                           paste0("PRS validation ", opt$trait, ": the survival GWAS's unrelated set of ", opt$relatedness_analysis, " (", basename(dec$kept_file), ")"))
                validation_info$relatedness <- sprintf("unrelated (%s): the unrelated set of %s, %s, as the survival GWAS", why, opt$relatedness_analysis, basename(dec$kept_file))
            } else {
                validation_info$relatedness <- sprintf("frailty (%s): %s", why, no_kin)
            }
        }
        cat("Relatives:", validation_info$relatedness, "\n")
    }
    # A binary trait (BINARY_RELATEDNESS, decided 2 Dec 2026: the survival rule): the binary GWAS's children of POOLED, the
    # same way (the decision table's binary_primary): the unrelated set, or everyone with the GRM mixed model (said so)
    if (!is_survival && !is.null(opt$binary_relatedness)) {
        if (!opt$binary_relatedness %in% c("auto", "unrelated", "grm")) stop("--binary_relatedness must be auto, unrelated or grm")
        no_kin_b <- "everyone, relatives kept: the validation's logistic model (AUC, odds ratio) has no kinship model, so it treats them as independent"
        if (opt$binary_relatedness == "grm") {
            validation_info$relatedness <- paste0("grm (BINARY_RELATEDNESS=grm): ", no_kin_b)
        } else {
            if (is.null(opt$relatedness_decision)) stop("--binary_relatedness ", opt$binary_relatedness, " needs --relatedness_decision (step 1a's unrelated.counts.tsv)")
            dec <- read_relatedness_decision(opt$relatedness_decision, opt$relatedness_analysis)
            if (is.na(dec$binary_primary) || dec$binary_primary == "none") stop(basename(opt$relatedness_decision), " carries no binary decision (rerun step 1a with BINARY_RELATEDNESS)")
            mism <- decision_matches(dec, opt$sample_subset, opt$het_exclude)
            if (!is.null(mism)) stop(basename(opt$relatedness_decision), " was chosen for another analysis than this validation's (", mism, ")")
            why <- sub(": the primary model is .*$", "", dec$binary_reason)
            if (dec$binary_primary == "unrelated") {
                keep <- read_kept(dec$kept_file, allow_empty = dec$n_candidates == 0)
                n0 <- nrow(pheno)
                pheno <- pheno[as.character(get(id_col)) %in% keep]
                qc_account("prs_validation_unrelated_set", n0, nrow(pheno),
                           paste0("PRS validation ", opt$trait, ": the binary GWAS's unrelated set of ", opt$relatedness_analysis, " (", basename(dec$kept_file), ")"))
                validation_info$relatedness <- sprintf("unrelated (%s): the unrelated set of %s, %s, as the binary GWAS", why, opt$relatedness_analysis, basename(dec$kept_file))
            } else {
                validation_info$relatedness <- sprintf("grm (%s): %s", why, no_kin_b)
            }
        }
        cat("Relatives:", validation_info$relatedness, "\n")
    }
    validation_info$n_phenotype_rows <- nrow(pheno)

    # Determine trait type
    trait_values <- pheno[[opt$trait]]
    trait_values <- trait_values[!is.na(trait_values)]

    is_binary <- all(trait_values %in% c(0, 1, 2)) && length(unique(trait_values)) <= 3

    if (is_survival) {
        cat("Trait type: SURVIVAL (time-to-event)\n")
        cat("  Time column:", time_col[1], "\n")
        cat("  Event column:", event_col[1], "\n\n")
    } else if (is_binary) {
        cat("Trait type: BINARY (case-control)\n\n")
    } else {
        cat("Trait type: QUANTITATIVE\n\n")
    }

    # Load PRS scores
    score_files <- list.files(".", pattern = "\\.sscore$", full.names = TRUE)

    validation_results <- list()
    stratified_results <- list()

    for (score_file in score_files) {
        method_name <- gsub(".*\\.([^.]+)\\.scores\\.sscore", "\\1", score_file)
        cat("Validating", method_name, "...\n")

        scores <- fread(score_file)
        score_col <- intersect(names(scores), c("SCORE1_AVG", "SCORE", "PRS"))
        if (length(score_col) == 0) score_col <- names(scores)[ncol(scores)]

        # Merge with phenotype
        merged <- merge(pheno, scores, by.x = id_col, by.y = "#IID")
        # a survival trait is its time and event columns (os_time / os_event): there is no column named after it, so
        # the complete cases are those two (1 Dec 2026: get(opt$trait) stopped every survival validation here)
        merged <- if (is_survival) merged[!is.na(merged[[time_col[1]]]) & !is.na(merged[[event_col[1]]])] else merged[!is.na(get(opt$trait))]

        if (nrow(merged) < 10) {
            cat("  Skipping - too few samples\n")
            next
        }

        prs_values <- merged[[score_col[1]]]
        trait_values <- merged[[opt$trait]]

        # ================================================================
        # OVERALL VALIDATION
        # ================================================================
        if (is_survival && requireNamespace("survival", quietly = TRUE)) {
            # C-index for survival outcomes
            library(survival)
            surv_obj <- Surv(merged[[time_col[1]]], merged[[event_col[1]]])

            # Cox model
            cox_model <- coxph(surv_obj ~ prs_values)
            c_index <- summary(cox_model)$concordance[1]
            c_se <- summary(cox_model)$concordance[2]

            # Hazard ratio per SD
            prs_sd <- sd(prs_values, na.rm = TRUE)
            hr_per_sd <- exp(coef(cox_model) * prs_sd)
            hr_ci <- exp(confint(cox_model) * prs_sd)

            validation_results[[method_name]] <- data.table(
                method = method_name,
                stratum = "OVERALL",
                n = nrow(merged),
                n_events = sum(merged[[event_col[1]]]),
                metric = "C-index",
                value = c_index,
                se = c_se,
                ci_lower = c_index - 1.96 * c_se,
                ci_upper = c_index + 1.96 * c_se,
                hr_per_sd = hr_per_sd,
                hr_lower = hr_ci[1],
                hr_upper = hr_ci[2]
            )

            cat("  OVERALL C-index:", round(c_index, 4), "\n")
            cat("           HR/SD:", round(hr_per_sd, 2),
                "(", round(hr_ci[1], 2), "-", round(hr_ci[2], 2), ")\n")

        } else if (is_binary) {
            # AUC for binary traits
            if (requireNamespace("pROC", quietly = TRUE)) {
                roc_obj <- pROC::roc(trait_values, prs_values, quiet = TRUE)
                auc <- as.numeric(pROC::auc(roc_obj))
                auc_ci <- pROC::ci.auc(roc_obj, conf.level = 0.95)

                # Calibration (Hosmer-Lemeshow style)
                prs_deciles <- cut(prs_values, breaks = quantile(prs_values, probs = seq(0, 1, 0.1)),
                                   include.lowest = TRUE, labels = 1:10)
                calib <- merged[, .(observed = mean(get(opt$trait)),
                                    n = .N), by = prs_deciles]
                calib_slope <- cor(1:10, calib$observed[order(as.numeric(calib$prs_deciles))])

                validation_results[[method_name]] <- data.table(
                    method = method_name,
                    stratum = "OVERALL",
                    n = nrow(merged),
                    n_cases = sum(trait_values == 1),
                    metric = "AUC",
                    value = auc,
                    ci_lower = as.numeric(auc_ci[1]),
                    ci_upper = as.numeric(auc_ci[3]),
                    calibration_slope = calib_slope
                )

                cat("  OVERALL AUC:", round(auc, 4),
                    "(", round(auc_ci[1], 4), "-", round(auc_ci[3], 4), ")\n")
                cat("           Calibration slope:", round(calib_slope, 3), "\n")
            }
        } else {
            # R² for quantitative traits
            model <- lm(trait_values ~ prs_values)
            r2 <- summary(model)$r.squared
            r2_adj <- summary(model)$adj.r.squared
            cor_val <- cor(prs_values, trait_values, use = "complete.obs")

            # Incremental R² (if covariates available)
            cov_cols <- intersect(names(merged), c("PC1", "PC2", "PC3", "PC4", "PC5",
                                                    "age", "sex", "Age", "Sex"))
            if (length(cov_cols) > 0) {
                formula_null <- as.formula(paste(opt$trait, "~", paste(cov_cols, collapse = " + ")))
                formula_full <- as.formula(paste(opt$trait, "~ prs_values +", paste(cov_cols, collapse = " + ")))

                model_null <- lm(formula_null, data = merged)
                model_full <- lm(formula_full, data = merged)

                r2_incremental <- summary(model_full)$r.squared - summary(model_null)$r.squared
            } else {
                r2_incremental <- r2
            }

            validation_results[[method_name]] <- data.table(
                method = method_name,
                stratum = "OVERALL",
                n = nrow(merged),
                metric = "R2",
                value = r2,
                incremental_r2 = r2_incremental,
                correlation = cor_val
            )

            cat("  OVERALL R²:", round(r2, 4), "(incremental:", round(r2_incremental, 4), ")\n")
        }

        # ================================================================
        # ANCESTRY-STRATIFIED VALIDATION
        # ================================================================
        if (!is.null(anc_col)) {
            cat("  Stratified by", anc_col, ":\n")

            ancestry_groups <- unique(merged[[anc_col]])
            ancestry_groups <- ancestry_groups[!is.na(ancestry_groups)]

            for (anc in ancestry_groups) {
                merged_anc <- merged[get(anc_col) == anc]

                if (nrow(merged_anc) < 20) {
                    cat("    ", anc, ": N =", nrow(merged_anc), "(too few, skipped)\n")
                    next
                }

                prs_anc <- merged_anc[[score_col[1]]]
                trait_anc <- merged_anc[[opt$trait]]

                if (is_survival && requireNamespace("survival", quietly = TRUE)) {
                    surv_anc <- Surv(merged_anc[[time_col[1]]], merged_anc[[event_col[1]]])
                    cox_anc <- tryCatch(coxph(surv_anc ~ prs_anc), error = function(e) NULL)

                    if (!is.null(cox_anc)) {
                        c_anc <- summary(cox_anc)$concordance[1]
                        stratified_results[[paste(method_name, anc, sep = "_")]] <- data.table(
                            method = method_name,
                            stratum = anc,
                            n = nrow(merged_anc),
                            n_events = sum(merged_anc[[event_col[1]]]),
                            metric = "C-index",
                            value = c_anc
                        )
                        cat("    ", anc, ": C-index =", round(c_anc, 4), "(N =", nrow(merged_anc), ")\n")
                    }

                } else if (is_binary && requireNamespace("pROC", quietly = TRUE)) {
                    roc_anc <- tryCatch(pROC::roc(trait_anc, prs_anc, quiet = TRUE),
                                        error = function(e) NULL)

                    if (!is.null(roc_anc)) {
                        auc_anc <- as.numeric(pROC::auc(roc_anc))
                        stratified_results[[paste(method_name, anc, sep = "_")]] <- data.table(
                            method = method_name,
                            stratum = anc,
                            n = nrow(merged_anc),
                            n_cases = sum(trait_anc == 1),
                            metric = "AUC",
                            value = auc_anc
                        )
                        cat("    ", anc, ": AUC =", round(auc_anc, 4), "(N =", nrow(merged_anc), ")\n")
                    }

                } else {
                    model_anc <- lm(trait_anc ~ prs_anc)
                    r2_anc <- summary(model_anc)$r.squared

                    stratified_results[[paste(method_name, anc, sep = "_")]] <- data.table(
                        method = method_name,
                        stratum = anc,
                        n = nrow(merged_anc),
                        metric = "R2",
                        value = r2_anc
                    )
                    cat("    ", anc, ": R² =", round(r2_anc, 4), "(N =", nrow(merged_anc), ")\n")
                }
            }
        }

        # ================================================================
        # GLOBAL ANCESTRY PROPORTION ANALYSIS (continuous)
        # ================================================================
        if (length(prop_cols) > 0) {
            cat("  Performance vs global ancestry proportions:\n")

            for (prop_col in prop_cols) {
                # Check if PRS performance correlates with ancestry proportion
                # (indicates ancestry bias)
                merged$prs_residual <- abs(residuals(lm(get(opt$trait) ~ prs_values, data = merged)))
                cor_bias <- cor(merged$prs_residual, merged[[prop_col]], use = "complete.obs")
                cat("    Residual ~ ", prop_col, ": r =", round(cor_bias, 3), "\n")
            }
        }
    }

    # Combine and write validation results
    if (length(validation_results) > 0) {
        validation_combined <- rbindlist(validation_results, fill = TRUE)

        # Add stratified results
        if (length(stratified_results) > 0) {
            stratified_combined <- rbindlist(stratified_results, fill = TRUE)
            validation_combined <- rbind(validation_combined, stratified_combined, fill = TRUE)
        }

        # Sort: overall first, then by performance
        validation_combined <- validation_combined[order(stratum != "OVERALL", -value)]

        fwrite(validation_combined,
               paste0(opt$output_prefix, ".validation.tsv"),
               sep = "\t")

        cat("\nValidation results saved to:", paste0(opt$output_prefix, ".validation.tsv"), "\n")
        # the samples and the clock behind it (the GWAS writes the same as '##' lines above its tables)
        fwrite(data.frame(key = names(validation_info), value = vapply(validation_info, function(x) as.character(x)[1], "")),
               paste0(opt$output_prefix, ".validation_analysis.tsv"), sep = "\t")

        # ================================================================
        # BEST METHOD SELECTION (considering ancestry equity)
        # ================================================================
        cat("\n")
        cat("════════════════════════════════════════════════════════════════════\n")
        cat("BEST METHOD SELECTION\n")
        cat("════════════════════════════════════════════════════════════════════\n")

        overall_results <- validation_combined[stratum == "OVERALL"]
        overall_results <- overall_results[order(-value)]

        cat("\nOverall ranking:\n")
        for (i in 1:min(nrow(overall_results), 5)) {
            cat("  ", i, ". ", overall_results$method[i], ": ",
                overall_results$metric[i], " = ", round(overall_results$value[i], 4), "\n", sep = "")
        }

        # Check for ancestry disparity
        if (length(stratified_results) > 0) {
            cat("\nAncestry equity check:\n")

            for (method in unique(validation_combined$method)) {
                method_strat <- validation_combined[method == method & stratum != "OVERALL"]

                if (nrow(method_strat) > 1) {
                    perf_range <- max(method_strat$value, na.rm = TRUE) -
                                  min(method_strat$value, na.rm = TRUE)
                    worst_group <- method_strat$stratum[which.min(method_strat$value)]
                    worst_perf <- min(method_strat$value, na.rm = TRUE)

                    cat("  ", method, ":\n")
                    cat("    Performance range:", round(perf_range, 4), "\n")
                    cat("    Worst performing group:", worst_group,
                        "(", round(worst_perf, 4), ")\n")

                    if (perf_range > 0.1) {
                        cat("    ⚠ WARNING: Large ancestry disparity detected!\n")
                    }
                }
            }
        }

        best_method <- overall_results$method[1]
        cat("\nBest overall method:", best_method, "\n")
    }
}

# ============================================================================
# Summary
# ============================================================================
cat("\n")
cat("╔══════════════════════════════════════════════════════════════════╗\n")
cat("║                         PRS COMPLETE                             ║\n")
cat("╠══════════════════════════════════════════════════════════════════╣\n")
cat(sprintf("║ Method: %-56s ║\n", toupper(opt$method)))
cat(sprintf("║ Ancestries: %-52s ║\n", paste(ancestries, collapse = ", ")))
cat(sprintf("║ Output: %-56s ║\n", opt$output_prefix))
cat("╚══════════════════════════════════════════════════════════════════╝\n")

cat("\nDone!\n")
