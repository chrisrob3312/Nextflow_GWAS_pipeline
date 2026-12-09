#!/usr/bin/env Rscript

# ============================================================================
# QTL Harmonization Module
# ============================================================================
# Harmonizes QTL summary statistics from multiple sources into a unified format
# for downstream colocalization and functional annotation.
#
# FEATURES:
#   - Liftover between genome builds (GRCh37 ↔ GRCh38)
#   - Standardize column names and formats
#   - Deduplicate overlapping variants
#   - Filter by tissue, ancestry, QTL type
#   - Output unified TSV for coloc/HyPrColoc/OPERA
#
# SUPPORTED INPUT FORMATS:
#   - eQTL Catalogue
#   - GTEx v8
#   - eQTLGen
#   - MESA
#   - SuShiE fine-mapping
#   - Custom (with column mapping)
#
# OUTPUT FORMAT (unified):
#   variant_id, chr, pos, ref, alt, gene/feature, beta, se, pvalue,
#   maf, n, tissue, ancestry, qtl_type, source, build
# ============================================================================

suppressPackageStartupMessages({
    library(data.table)
    library(optparse)
})
# %||% is in base R only from 4.4 (30 Nov 2026: this script used it without defining it, so it stopped
# with "could not find function" on R 4.3)
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

# Check for liftover capability
has_rtracklayer <- requireNamespace("rtracklayer", quietly = TRUE)
if (!has_rtracklayer) {
    cat("Note: rtracklayer not available, liftover disabled\n")
}

# ============================================================================
# Command-line Arguments
# ============================================================================
option_list <- list(
    # Input
    make_option(c("-i", "--input"), type = "character", default = NULL,
                help = "Input QTL file or directory"),
    make_option(c("--manifest"), type = "character", default = NULL,
                help = "Manifest TSV listing multiple QTL files with metadata"),
    make_option(c("--format"), type = "character", default = "auto",
                help = "Input format: auto, eqtl_catalogue, gtex, eqtlgen, mesa, sushie, custom"),

    # Column mapping (for custom format)
    make_option(c("--col_variant"), type = "character", default = NULL,
                help = "Variant ID column (for custom format)"),
    make_option(c("--col_chr"), type = "character", default = NULL,
                help = "Chromosome column"),
    make_option(c("--col_pos"), type = "character", default = NULL,
                help = "Position column"),
    make_option(c("--col_ref"), type = "character", default = NULL,
                help = "Reference allele column"),
    make_option(c("--col_alt"), type = "character", default = NULL,
                help = "Alternative allele column"),
    make_option(c("--col_gene"), type = "character", default = NULL,
                help = "Gene/feature column"),
    make_option(c("--col_beta"), type = "character", default = NULL,
                help = "Effect size column"),
    make_option(c("--col_se"), type = "character", default = NULL,
                help = "Standard error column"),
    make_option(c("--col_pvalue"), type = "character", default = NULL,
                help = "P-value column"),

    # Genome build
    make_option(c("--input_build"), type = "character", default = "GRCh38",
                help = "Input genome build [default: GRCh38]"),
    make_option(c("--output_build"), type = "character", default = "GRCh38",
                help = "Output genome build [default: GRCh38]"),
    make_option(c("--chain_file"), type = "character", default = NULL,
                help = "Chain file for liftover"),

    # Filtering
    make_option(c("--tissues"), type = "character", default = NULL,
                help = "Comma-separated tissues to include"),
    make_option(c("--ancestries"), type = "character", default = NULL,
                help = "Comma-separated ancestries to include"),
    make_option(c("--qtl_types"), type = "character", default = NULL,
                help = "Comma-separated QTL types: eqtl,sqtl,pqtl,mqtl,caqtl"),
    make_option(c("--genes"), type = "character", default = NULL,
                help = "File with gene IDs to include (one per line)"),
    make_option(c("--region"), type = "character", default = NULL,
                help = "Genomic region: chr:start-end"),

    # Quality filters
    make_option(c("--pvalue_threshold"), type = "numeric", default = 1,
                help = "P-value threshold [default: 1 (no filter)]"),
    make_option(c("--maf_threshold"), type = "numeric", default = 0,
                help = "MAF threshold [default: 0 (no filter)]"),

    # Output
    make_option(c("-o", "--output"), type = "character", default = "harmonized_qtl",
                help = "Output prefix"),
    make_option(c("--split_by"), type = "character", default = NULL,
                help = "Split output by: tissue, ancestry, qtl_type, gene, chr"),

    # Deduplication
    make_option(c("--dedup_strategy"), type = "character", default = "best_p",
                help = "Deduplication: best_p, first, none [default: best_p]"),

    # Runtime
    make_option(c("-v", "--verbose"), action = "store_true", default = FALSE,
                help = "Verbose output")
)

opt <- parse_args(OptionParser(
    option_list = option_list,
    prog = "harmonize_qtl.R",
    description = "Harmonize QTL summary statistics into unified format"
))

# ============================================================================
# Input Format Specifications
# ============================================================================
# Define column mappings for known formats
FORMAT_SPECS <- list(
    eqtl_catalogue = list(
        variant = "variant",
        chr = "chromosome",
        pos = "position",
        ref = "ref",
        alt = "alt",
        gene = "gene_id",
        beta = "beta",
        se = "se",
        pvalue = "pvalue",
        maf = "maf",
        build = "GRCh38"
    ),
    gtex = list(
        variant = "variant_id",
        chr = "chr",
        pos = "variant_pos",
        ref = "ref",
        alt = "alt",
        gene = "gene_id",
        beta = "slope",
        se = "slope_se",
        pvalue = "pval_nominal",
        maf = "maf",
        build = "GRCh38"
    ),
    eqtlgen = list(
        variant = "SNP",
        chr = "SNPChr",
        pos = "SNPPos",
        # alt is the effect allele in this script's output (GTEx slope, eQTL Catalogue beta are for alt).
        # eQTLGen's Z-score is for AssessedAllele, so AssessedAllele is alt (9 Dec 2026: it was mapped to
        # ref, so every eQTLGen effect reached colocalization with the wrong sign for its alleles)
        ref = "OtherAllele",
        alt = "AssessedAllele",
        gene = "Gene",
        beta = "Zscore",  # Need to convert
        se = NA,
        pvalue = "Pvalue",
        maf = NA,
        build = "GRCh37",  # eQTLGen is GRCh37
        beta_is_z = TRUE
    ),
    mesa = list(
        variant = "rsid",
        chr = "chr",
        pos = "pos",
        ref = "ref",
        alt = "alt",
        gene = "gene",
        beta = "beta",
        se = "se",
        pvalue = "pval",
        maf = "maf",
        build = "GRCh38"
    ),
    sushie = list(
        variant = "snp",
        chr = "chr",
        pos = "bp",
        ref = "a1",
        alt = "a2",
        gene = "gene",
        beta = "beta",
        se = "se",
        pvalue = "pvalue",
        pip = "pip",  # SuShiE includes PIPs
        build = "GRCh38"
    ),
    # =========================================================================
    # USER-GENERATED QTL FORMATS
    # =========================================================================
    # TensorQTL output (cis-eQTL nominal pass)
    tensorqtl = list(
        variant = "variant_id",
        chr = "chr",           # or extracted from variant_id
        pos = "pos",           # or extracted from variant_id
        ref = "ref",
        alt = "alt",
        gene = "phenotype_id",
        beta = "slope",
        se = "slope_se",
        pvalue = "pval_nominal",
        maf = "maf",
        build = "GRCh38"       # User should verify
    ),
    # TensorQTL cis-eQTL permutation pass (top associations per gene)
    tensorqtl_perm = list(
        variant = "variant_id",
        chr = "chr",
        pos = "pos",
        ref = "ref",
        alt = "alt",
        gene = "phenotype_id",
        beta = "slope",
        se = "slope_se",
        pvalue = "pval_beta",  # Empirical p-value
        maf = "maf",
        build = "GRCh38",
        qvalue = "qval"        # Storey q-value
    ),
    # LAMatrix output (local ancestry-aware QTL)
    lamatrix = list(
        variant = "snp",
        chr = "chr",
        pos = "pos",
        ref = "ref",
        alt = "alt",
        gene = "gene",
        beta = "beta",         # May have beta_EUR, beta_AFR, etc.
        se = "se",
        pvalue = "pvalue",
        maf = "maf",
        build = "GRCh38",
        # LAMatrix-specific: ancestry-stratified effects
        beta_by_ancestry = TRUE
    ),
    # Tractor QTL output (local ancestry-aware association)
    tractor_qtl = list(
        variant = "SNP",
        chr = "CHR",
        pos = "POS",
        ref = "REF",
        alt = "ALT",
        gene = "gene",
        beta = "BETA",         # Joint or ancestry-specific
        se = "SE",
        pvalue = "P_JOINT",    # Joint test p-value
        build = "GRCh38",
        # Tractor-specific columns
        ancestry_betas = TRUE,  # Has BETA_EUR, BETA_AFR, etc.
        het_pvalue = "P_HET"   # Heterogeneity test
    ),
    # QTLtools output
    qtltools = list(
        variant = "var_id",
        chr = "var_chr",
        pos = "var_start",
        ref = NA,              # Not in standard output
        alt = NA,
        gene = "phe_id",
        beta = "slope",
        se = "slope_se",
        pvalue = "nom_pval",
        build = "GRCh38"
    ),
    # MatrixEQTL output
    matrixeqtl = list(
        variant = "SNP",
        chr = NA,              # Need to extract from SNP ID
        pos = NA,
        ref = NA,
        alt = NA,
        gene = "gene",
        beta = "beta",
        se = "se",             # May need to calculate from t-stat
        pvalue = "p-value",
        build = "GRCh38"
    )
)

# ============================================================================
# Functions
# ============================================================================

detect_format <- function(dt) {
    # Auto-detect format from column names
    cols <- tolower(names(dt))

    if ("slope" %in% cols && "variant_id" %in% cols) {
        return("gtex")
    } else if ("snpchr" %in% cols && "assessedallele" %in% cols) {
        return("eqtlgen")
    } else if ("variant" %in% cols && "chromosome" %in% cols && "gene_id" %in% cols) {
        return("eqtl_catalogue")
    } else if ("pip" %in% cols && "snp" %in% cols) {
        return("sushie")
    } else if ("rsid" %in% cols && "gene" %in% cols) {
        return("mesa")
    } else {
        return("custom")
    }
}

read_qtl_file <- function(path, format = "auto", custom_cols = NULL) {
    # Read QTL file and standardize columns
    cat("  Reading:", basename(path), "\n")

    # Handle compressed files
    if (grepl("\\.gz$", path)) {
        dt <- fread(cmd = paste("zcat", shQuote(path)), header = TRUE)
    } else {
        dt <- fread(path, header = TRUE)
    }

    # Detect format if auto
    if (format == "auto") {
        format <- detect_format(dt)
        cat("    Detected format:", format, "\n")
    }

    # Get column mapping
    if (format == "custom") {
        if (is.null(custom_cols)) {
            stop("Custom format requires column mapping")
        }
        col_map <- custom_cols
    } else {
        col_map <- FORMAT_SPECS[[format]]
    }

    # Standardize column names
    setnames_safe <- function(dt, old, new) {
        if (!is.na(old) && old %in% names(dt)) {
            setnames(dt, old, new)
        }
    }

    setnames_safe(dt, col_map$variant, "variant_id")
    setnames_safe(dt, col_map$chr, "chr")
    setnames_safe(dt, col_map$pos, "pos")
    setnames_safe(dt, col_map$ref, "ref")
    setnames_safe(dt, col_map$alt, "alt")
    setnames_safe(dt, col_map$gene, "gene")
    setnames_safe(dt, col_map$beta, "beta")
    setnames_safe(dt, col_map$se, "se")
    setnames_safe(dt, col_map$pvalue, "pvalue")

    if (!is.na(col_map$maf) && col_map$maf %in% names(dt)) {
        setnames(dt, col_map$maf, "maf")
    } else {
        dt$maf <- NA_real_
    }

    # Handle Z-score to beta conversion (eQTLGen)
    if (isTRUE(col_map$beta_is_z)) {
        # Approximate beta from Z and sample size
        # beta ≈ Z / sqrt(N) for standardized traits
        if ("NrSamples" %in% names(dt)) {
            dt$se <- 1 / sqrt(dt$NrSamples)
            dt$beta <- dt$beta * dt$se
        } else {
            # 9 Dec 2026: the Z-score was kept as beta with no se, and the se column then vanished from the output
            stop(basename(path), ": eQTLGen format gives a Z-score only; without its NrSamples column beta and se cannot be derived", call. = FALSE)
        }
    }

    # Create variant_id if missing
    if (!"variant_id" %in% names(dt)) {
        dt$variant_id <- paste(dt$chr, dt$pos, dt$ref, dt$alt, sep = ":")
    }

    # Standardize chromosome format
    dt$chr <- gsub("^chr", "", dt$chr)

    # Set input build
    dt$input_build <- col_map$build

    # Select and order standard columns
    std_cols <- c("variant_id", "chr", "pos", "ref", "alt", "gene",
                  "beta", "se", "pvalue", "maf", "input_build")

    # Keep additional useful columns if present
    extra_cols <- intersect(names(dt), c("pip", "cs", "n", "n_samples", "NrSamples"))

    keep_cols <- intersect(c(std_cols, extra_cols), names(dt))
    dt <- dt[, ..keep_cols]

    cat("    Loaded:", nrow(dt), "associations\n")

    return(dt)
}

liftover_positions <- function(dt, from_build, to_build, chain_file) {
    if (!has_rtracklayer) {
        warning("rtracklayer not available, skipping liftover")
        return(dt)
    }

    if (from_build == to_build) {
        return(dt)
    }

    library(rtracklayer)
    library(GenomicRanges)

    cat("  Liftover:", from_build, "→", to_build, "\n")

    # Load chain file
    chain <- import.chain(chain_file)

    # Create GRanges
    gr <- GRanges(
        seqnames = paste0("chr", dt$chr),
        ranges = IRanges(start = dt$pos, width = 1),
        strand = "*"
    )

    # Liftover
    lifted <- liftOver(gr, chain)

    # Extract new positions
    n_mapped <- sum(lengths(lifted) == 1)
    cat("    Mapped:", n_mapped, "/", nrow(dt), "(", round(100 * n_mapped / nrow(dt), 1), "%)\n")

    # Filter to successfully lifted
    success <- lengths(lifted) == 1
    dt <- dt[success]
    dt$pos <- start(unlist(lifted[success]))

    return(dt)
}

deduplicate_qtl <- function(dt, strategy = "best_p") {
    # Deduplicate repeated QTL associations WITHIN one dataset (source x tissue x ancestry x QTL type)
    # Key: dataset + variant_id + gene. 9 Dec 2026: the key was variant_id + gene, so with a manifest of
    # several studies "best_p" kept, per variant-gene, the row of whichever study had the smallest p and
    # dropped the others: one gene's QTL then mixed studies variant by variant. Studies are never merged
    # here; bin/run_colocalization.R tests each (dataset, gene) on its own.

    n_before <- nrow(dt)

    if (strategy == "none") {
        return(dt)
    }

    # Create dedup key
    part <- function(col) if (col %in% names(dt)) as.character(dt[[col]]) else ""
    dt$dedup_key <- paste(part("source"), part("tissue"), part("ancestry"), part("qtl_type"), dt$variant_id, dt$gene, sep = "\r")

    if (strategy == "best_p") {
        # Keep association with best p-value
        dt <- dt[order(pvalue)]
        dt <- dt[!duplicated(dedup_key)]
    } else if (strategy == "first") {
        dt <- dt[!duplicated(dedup_key)]
    }

    dt$dedup_key <- NULL

    n_after <- nrow(dt)
    if (n_before > n_after) {
        cat("  Deduplicated:", n_before, "→", n_after, "associations\n")
    }

    return(dt)
}

# ============================================================================
# Main Processing
# ============================================================================
cat("\n")
cat("╔══════════════════════════════════════════════════════════════════╗\n")
cat("║                    QTL Harmonization Pipeline                    ║\n")
cat("╚══════════════════════════════════════════════════════════════════╝\n\n")

# Collect all input files
input_files <- list()
metadata <- list()

if (!is.null(opt$manifest)) {
    # Read manifest file
    cat("Reading manifest:", opt$manifest, "\n")
    manifest <- fread(opt$manifest)

    # Expected columns: path, source, tissue, ancestry, qtl_type
    for (i in 1:nrow(manifest)) {
        input_files[[i]] <- manifest$path[i]
        metadata[[i]] <- as.list(manifest[i, ])
    }
} else if (!is.null(opt$input)) {
    if (dir.exists(opt$input)) {
        # Directory of files
        files <- list.files(opt$input, pattern = "\\.(tsv|txt|gz)$", full.names = TRUE)
        # Each file is its own study: source = the file's name without its extensions. 9 Dec 2026 review: every
        # file took the directory's name, so deduplicate_qtl()'s per-dataset key (source + tissue + ancestry +
        # QTL type + variant + gene) was one key across studies and "best_p" kept, per variant-gene, only the
        # study with the smallest p (another study's opposite-sign effect dropped as a "repeat")
        if (length(files) == 0)
            stop("--input ", opt$input, ": a directory with no .tsv / .txt / .gz file", call. = FALSE)
        src <- sub("\\.(tsv|txt|csv)$", "", sub("\\.gz$", "", basename(files)))
        if (anyDuplicated(src))
            stop("--input ", opt$input, ": two files have one study name (", paste(unique(src[duplicated(src)]), collapse = ", "),
                 "): give each study its own file name, or use --manifest with a source column", call. = FALSE)
        for (k in seq_along(files)) {
            input_files[[length(input_files) + 1]] <- files[k]
            metadata[[length(metadata) + 1]] <- list(source = src[k])
        }
        cat("Directory input: one study per file (source = file name):", paste(src, collapse = ", "), "\n")
    } else {
        # Single file
        input_files[[1]] <- opt$input
        metadata[[1]] <- list(source = "user_input")
    }
}

cat("Input files:", length(input_files), "\n\n")

# Process each file
all_qtl <- list()

for (i in seq_along(input_files)) {
    file_path <- input_files[[i]]
    file_meta <- metadata[[i]]

    cat("Processing file", i, "/", length(input_files), "\n")

    # Build custom column mapping if specified
    custom_cols <- NULL
    if (opt$format == "custom") {
        custom_cols <- list(
            variant = opt$col_variant,
            chr = opt$col_chr,
            pos = opt$col_pos,
            ref = opt$col_ref,
            alt = opt$col_alt,
            gene = opt$col_gene,
            beta = opt$col_beta,
            se = opt$col_se,
            pvalue = opt$col_pvalue,
            maf = NA,
            build = opt$input_build
        )
    }

    # Read file
    dt <- read_qtl_file(file_path, opt$format, custom_cols)

    # Add metadata
    dt$source <- file_meta$source %||% basename(file_path)
    dt$tissue <- file_meta$tissue %||% NA_character_
    dt$ancestry <- file_meta$ancestry %||% NA_character_
    dt$qtl_type <- file_meta$qtl_type %||% "eqtl"

    # Liftover if needed
    if (dt$input_build[1] != opt$output_build && !is.null(opt$chain_file)) {
        dt <- liftover_positions(dt, dt$input_build[1], opt$output_build, opt$chain_file)
    }
    dt$build <- opt$output_build

    # Apply filters
    if (!is.null(opt$tissues)) {
        tissues <- strsplit(opt$tissues, ",")[[1]]
        dt <- dt[tissue %in% tissues]
    }

    if (!is.null(opt$ancestries)) {
        ancestries <- strsplit(opt$ancestries, ",")[[1]]
        dt <- dt[ancestry %in% ancestries]
    }

    if (!is.null(opt$qtl_types)) {
        qtl_types <- strsplit(opt$qtl_types, ",")[[1]]
        dt <- dt[qtl_type %in% qtl_types]
    }

    if (!is.null(opt$genes)) {
        gene_list <- fread(opt$genes, header = FALSE)$V1
        dt <- dt[gene %in% gene_list]
    }

    if (!is.null(opt$region)) {
        parts <- strsplit(opt$region, "[:-]")[[1]]
        reg_chr <- parts[1]
        reg_start <- as.integer(parts[2])
        reg_end <- as.integer(parts[3])
        dt <- dt[chr == reg_chr & pos >= reg_start & pos <= reg_end]
    }

    if (opt$pvalue_threshold < 1) {
        dt <- dt[pvalue <= opt$pvalue_threshold]
    }

    if (opt$maf_threshold > 0 && "maf" %in% names(dt)) {
        dt <- dt[is.na(maf) | maf >= opt$maf_threshold]
    }

    cat("    After filters:", nrow(dt), "associations\n")

    all_qtl[[i]] <- dt
}

# Combine all QTL data
cat("\nCombining", length(all_qtl), "datasets...\n")
combined <- rbindlist(all_qtl, fill = TRUE)
cat("  Total associations:", nrow(combined), "\n")

# Deduplicate
combined <- deduplicate_qtl(combined, opt$dedup_strategy)

# ============================================================================
# Write Output
# ============================================================================
cat("\nWriting output...\n")

# Final column order
final_cols <- c("variant_id", "chr", "pos", "ref", "alt", "gene",
                "beta", "se", "pvalue", "maf", "n",
                "tissue", "ancestry", "qtl_type", "source", "build")
final_cols <- intersect(final_cols, names(combined))

# Add PIP if present (from fine-mapping)
if ("pip" %in% names(combined)) {
    final_cols <- c(final_cols, "pip")
}

combined <- combined[, ..final_cols]

# Split output if requested
if (!is.null(opt$split_by)) {
    split_var <- opt$split_by
    if (!split_var %in% names(combined)) {
        warning("Split variable '", split_var, "' not in data, writing single file")
        split_var <- NULL
    }
}

if (!is.null(opt$split_by) && opt$split_by %in% names(combined)) {
    split_vals <- unique(combined[[opt$split_by]])
    for (val in split_vals) {
        subset_dt <- combined[get(opt$split_by) == val]
        out_file <- paste0(opt$output, ".", val, ".harmonized.tsv.gz")
        fwrite(subset_dt, out_file, sep = "\t", compress = "gzip")
        cat("  Written:", out_file, "(", nrow(subset_dt), "rows)\n")
    }
} else {
    out_file <- paste0(opt$output, ".harmonized.tsv.gz")
    fwrite(combined, out_file, sep = "\t", compress = "gzip")
    cat("  Written:", out_file, "(", nrow(combined), "rows)\n")
}

# Write summary statistics
summary_stats <- combined[, .(
    n_associations = .N,
    n_genes = uniqueN(gene),
    n_variants = uniqueN(variant_id),
    min_pvalue = min(pvalue, na.rm = TRUE),
    median_pvalue = median(pvalue, na.rm = TRUE)
), by = .(source, tissue, ancestry, qtl_type)]

summary_file <- paste0(opt$output, ".summary.tsv")
fwrite(summary_stats, summary_file, sep = "\t")
cat("  Summary:", summary_file, "\n")

# ============================================================================
# Summary
# ============================================================================
cat("\n")
cat("╔══════════════════════════════════════════════════════════════════╗\n")
cat("║                         HARMONIZATION COMPLETE                   ║\n")
cat("╠══════════════════════════════════════════════════════════════════╣\n")
cat(sprintf("║ Total associations: %-44d ║\n", nrow(combined)))
cat(sprintf("║ Unique variants: %-47d ║\n", uniqueN(combined$variant_id)))
cat(sprintf("║ Unique genes: %-50d ║\n", uniqueN(combined$gene)))
cat(sprintf("║ Genome build: %-50s ║\n", opt$output_build))
cat("║                                                                  ║\n")
cat("║ By QTL type:                                                     ║\n")
for (qt in unique(combined$qtl_type)) {
    n <- sum(combined$qtl_type == qt)
    cat(sprintf("║   %-8s: %-52d ║\n", qt, n))
}
cat("╚══════════════════════════════════════════════════════════════════╝\n")

cat("\nDone!\n")
