#!/usr/bin/env Rscript
# =============================================================================
# run_primo.R: joint GWAS + multi-omic QTL association-pattern analysis with Primo
# =============================================================================
# Method and software (both verified 18 Dec 2026):
#   Gleason KJ, Yang F, Pierce BL, He X, Chen LS. Primo: integration of multiple GWAS and omics QTL
#   summary statistics for elucidation of molecular mechanisms of trait-associated SNPs and detection
#   of pleiotropy in complex traits. Genome Biol 2020;21:236. PMID 32912334, doi:10.1186/s13059-020-02125-w
#   R package Primo 0.2.1, github.com/kjgleason/Primo (GPL-3). Needs limma (Bioconductor) and lcmix
#   (R-Forge; GitHub mirror rforge/lcmix, subdirectory pkg). Install lines: envs/gwas-r.yml.
#
# Every posterior probability this script writes is computed by the Primo package (Primo_tstat or
# Primo_pval, Primo_conditional); the script only aligns inputs, calls Primo and reshapes its output.
# FAIL CLOSED: when Primo (or limma / lcmix) cannot be loaded, the script stops with exit status 1 and
# writes no result file. It never writes a placeholder.
#
# Input: one tab-separated table, one row per variant, the studies already aligned to the same effect
# allele (PREPARE_QTL_DATA / QTL_HARMONIZATION do that upstream):
#   SNP  CHR  POS  <study>.BETA  <study>.SE   (mode tstat)
#   SNP  CHR  POS  <study>.P                  (mode pval)
# The first study named in --studies is the GWAS trait; the others are the QTL studies.
#
# Usage:
#   run_primo.R --input aligned.tsv --studies GWAS,eQTL_blood,mQTL_blood --mode tstat \
#               --dfs 5000,450,450 --alt-props 0.001,0.05,0.05 --out prefix
#               [--gamma gamma.tsv] [--alt-props estimate [--alt-prop-floor 1e-4]]
#               [--drop-incomplete] [--pp-thresh 0.8] [--fdr-thresh 0.8]
#               [--ld ld.tsv --lead-snps leads.txt --ld-r2-thresh 0.9]       (conditional; tstat only)
#               [--gwas-ancestry AFR --study-ancestry eQTL_blood:EUR,mQTL_blood:AFR]
#
# Outputs (prefix.*):
#   primo.tsv          SNP CHR POS, pp_pattern_<pattern> for every 2^d association pattern (pattern = the
#                      studies with a non-null effect joined by '+', or 'none'), top_pattern, top_pp,
#                      pp_trait_<study> (Primo's collapse_pp_trait: P(associated with that study)),
#                      pp_gwas_and_any_qtl (sum over patterns with the GWAS and >= 1 QTL), and with --ld the
#                      conditional_pattern / conditional_status columns (else conditional_status=not_run)
#   primo.pis.tsv      pattern, pi (Primo's estimated proportion of variants per pattern)
#   primo.params.tsv   per study: alt_prop and where it came from; Gamma and where it came from
#   primo.summary.tsv  counts, Bayesian FDR at --fdr-thresh (Primo's calc_fdr / calc_fdr_conditional),
#                      ancestry match of each QTL study to the GWAS
#   primo.log
# =============================================================================

die <- function(...) {
    msg <- paste0("run_primo.R: ", ...)
    message("ERROR ", msg)
    quit(save = "no", status = 1)
}

parse_args <- function(argv) {
    flags <- c("--drop-incomplete")
    out <- list()
    i <- 1L
    while (i <= length(argv)) {
        a <- argv[i]
        if (!startsWith(a, "--")) die("unexpected argument '", a, "'")
        key <- gsub("-", "_", substring(a, 3))
        if (a %in% flags) { out[[key]] <- TRUE; i <- i + 1L; next }
        if (i == length(argv)) die("option ", a, " needs a value")
        out[[key]] <- argv[i + 1L]
        i <- i + 2L
    }
    out
}

split_csv <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1]])

num_vec <- function(x, what, d) {
    v <- suppressWarnings(as.numeric(split_csv(x)))
    if (length(v) != d || anyNA(v)) die(what, " must be ", d, " comma-separated numbers (one per study), got '", x, "'")
    v
}

load_primo <- function() {
    # RUN_PRIMO_PKGS replaces the package list; tests/test_primo.R sets it to a package that does not
    # exist to check that the script fails closed. It cannot remove the check.
    pkgs <- c("limma", "lcmix", "Primo", "data.table")
    hook <- Sys.getenv("RUN_PRIMO_PKGS", "")
    if (nzchar(hook)) pkgs <- unique(c(split_csv(hook), pkgs))
    for (p in pkgs) {
        if (!requireNamespace(p, quietly = TRUE)) {
            die("R package '", p, "' is not installed. Primo cannot run, so no result is written. ",
                "Install it as envs/gwas-r.yml says (Primo from github.com/kjgleason/Primo, lcmix from ",
                "github.com/rforge/lcmix subdirectory pkg, limma from Bioconductor).")
        }
    }
    invisible(TRUE)
}

pattern_labels <- function(studies) {
    Q <- Primo::make_qmat(seq_along(studies))
    apply(Q, 1, function(q) if (sum(q) == 0) "none" else paste(studies[q == 1], collapse = "+"))
}

read_square <- function(path, ids, what) {
    m <- data.table::fread(path, sep = "\t", header = TRUE, data.table = FALSE)
    rn <- as.character(m[[1]])
    m <- as.matrix(m[, -1, drop = FALSE])
    rownames(m) <- rn
    if (!identical(rownames(m), colnames(m))) die(what, " ", path, ": row names (first column) must equal the header")
    miss <- setdiff(ids, rownames(m))
    if (length(miss)) die(what, " ", path, " lacks ", length(miss), " required id(s): ", paste(head(miss, 10), collapse = ", "))
    m <- m[ids, ids, drop = FALSE]
    storage.mode(m) <- "double"
    if (anyNA(m)) die(what, " ", path, " has missing values")
    if (max(abs(m - t(m))) > 1e-8) die(what, " ", path, " is not symmetric")
    if (any(abs(diag(m) - 1) > 1e-6)) die(what, " ", path, " must have 1 on the diagonal")
    m
}

main <- function(argv) {
    o <- parse_args(argv)
    for (req in c("input", "studies", "mode", "alt_props", "out")) {
        if (is.null(o[[req]])) die("--", gsub("_", "-", req), " is required")
    }
    mode <- o$mode
    if (!mode %in% c("tstat", "pval")) die("--mode must be tstat or pval")
    studies <- split_csv(o$studies)
    d <- length(studies)
    if (d < 2) die("--studies needs the GWAS and at least one QTL study")
    if (anyDuplicated(studies)) die("--studies has a name twice")
    if (d > 10) die("--studies has ", d, " studies: Primo fits 2^d patterns, refusing more than 10")

    load_primo()
    suppressPackageStartupMessages(library(data.table))
    logf <- paste0(o$out, ".primo.log")
    log <- function(...) cat(paste0(...), "\n", file = logf, append = TRUE, sep = "")
    cat("", file = logf)
    log("Primo ", as.character(utils::packageVersion("Primo")), " (Gleason et al. 2020, PMID 32912334); limma ",
        as.character(utils::packageVersion("limma")), "; lcmix ", as.character(utils::packageVersion("lcmix")))
    log("mode=", mode, " studies=", paste(studies, collapse = ","), " (", studies[1], " is the GWAS trait)")

    x <- fread(o$input, sep = "\t", header = TRUE)
    need <- c("SNP", "CHR", "POS")
    stat_cols <- if (mode == "tstat") as.vector(rbind(paste0(studies, ".BETA"), paste0(studies, ".SE"))) else paste0(studies, ".P")
    miss <- setdiff(c(need, stat_cols), names(x))
    if (length(miss)) die("input ", o$input, " lacks column(s): ", paste(miss, collapse = ", "))
    if (anyDuplicated(x$SNP)) die("input has duplicated SNP ids, e.g. ", x$SNP[anyDuplicated(x$SNP)])
    for (cc in stat_cols) set(x, j = cc, value = suppressWarnings(as.numeric(x[[cc]])))
    incomplete <- !stats::complete.cases(x[, ..stat_cols])
    if (any(incomplete)) {
        if (isTRUE(o$drop_incomplete)) {
            log("dropped ", sum(incomplete), " variant(s) missing a statistic in at least one study (--drop-incomplete)")
            x <- x[!incomplete]
        } else {
            die(sum(incomplete), " variant(s) lack a statistic in at least one study; align the studies first ",
                "or pass --drop-incomplete to drop them (the count is logged)")
        }
    }
    m <- nrow(x)
    if (m < 100) die("only ", m, " complete variants: Primo estimates its mixture from the data, refusing fewer than 100")

    if (mode == "tstat") {
        betas <- as.matrix(x[, paste0(studies, ".BETA"), with = FALSE])
        sds <- as.matrix(x[, paste0(studies, ".SE"), with = FALSE])
        if (any(sds <= 0)) die("a standard error is <= 0")
        if (is.null(o$dfs)) die("--dfs (one degrees-of-freedom value per study) is required in tstat mode; ",
                                "there is no default")
        dfs <- num_vec(o$dfs, "--dfs", d)
        if (any(dfs <= 2)) die("--dfs must all be > 2")
        # Primo_tstat moderates each study's t with limma::fitFDist(SE^2, df). When the SEs carry no
        # spread (e.g. every SE identical) the prior df is infinite and Primo's EM fails on NaN; refuse
        # here with the reason instead of passing Primo an input it cannot fit.
        for (j in seq_len(d)) {
            ff <- limma::fitFDist(sds[, j]^2, rep(dfs[j], m))
            if (!is.finite(ff$df2) || !is.finite(ff$scale))
                die("study ", studies[j], ": limma::fitFDist of the squared SEs gives prior df ", ff$df2,
                    " (the SEs have no usable spread), so Primo_tstat cannot moderate its t statistics; ",
                    "use --mode pval for this set")
        }
        pvals_for_alt <- 2 * stats::pt(-abs(betas / sds), df = matrix(dfs, m, d, byrow = TRUE))
    } else {
        pvals <- as.matrix(x[, paste0(studies, ".P"), with = FALSE])
        if (any(pvals <= 0 | pvals > 1)) die("a P value is outside (0, 1]")
        pvals_for_alt <- pvals
    }

    # alt_props: the share of non-null statistics per study. Supplied, or estimated as
    # 1 - limma::propTrueNull(p) (our choice of estimator, not a Primo default; Primo requires the value).
    alt_src <- rep("supplied", d)
    if (identical(o$alt_props, "estimate")) {
        alt <- vapply(seq_len(d), function(j) 1 - limma::propTrueNull(pvals_for_alt[, j], method = "lfdr"), numeric(1))
        alt_src <- rep("estimated: 1 - limma::propTrueNull(p, method='lfdr')", d)
        if (!is.null(o$alt_prop_floor)) {
            fl <- suppressWarnings(as.numeric(o$alt_prop_floor))
            if (is.na(fl) || fl <= 0 || fl >= 1) die("--alt-prop-floor must be in (0, 1)")
            low <- alt < fl
            alt[low] <- fl
            alt_src[low] <- paste0("estimate below --alt-prop-floor; set to ", fl)
        }
        bad <- which(!(alt > 0 & alt < 1))
        if (length(bad)) die("estimated alt_prop is not in (0, 1) for ", paste(studies[bad], collapse = ", "),
                             " (", paste(signif(alt[bad], 3), collapse = ", "), "); supply --alt-props or --alt-prop-floor")
    } else {
        alt <- num_vec(o$alt_props, "--alt-props", d)
        if (any(alt <= 0 | alt >= 1)) die("--alt-props must all be in (0, 1)")
    }

    gamma_src <- if (mode == "tstat") "estimated by Primo_tstat (correlation of t over variants with all |t| < 5)" else
        "estimated by Primo_pval (correlation of -2 log p over variants with all p >= 5.7e-7)"
    Gamma <- NULL
    if (!is.null(o$gamma)) {
        Gamma <- read_square(o$gamma, studies, "--gamma")
        ev <- eigen(Gamma, symmetric = TRUE, only.values = TRUE)$values
        if (min(ev) <= 0) die("--gamma is not positive definite (smallest eigenvalue ", signif(min(ev), 3), ")")
        gamma_src <- paste0("supplied: ", o$gamma)
    }

    res <- if (mode == "tstat") {
        Primo::Primo_tstat(betas = betas, sds = sds, dfs = dfs, alt_props = alt, Gamma = Gamma)
    } else {
        Primo::Primo_pval(pvals = pvals, alt_props = alt, Gamma = Gamma)
    }
    pp <- res$post_prob
    if (is.null(pp) || nrow(pp) != m || ncol(pp) != 2^d) die("Primo returned no posterior matrix of the expected shape")
    if (anyNA(pp)) die("Primo returned missing posterior probabilities")
    Gamma <- res$Gamma
    labs <- pattern_labels(studies)
    Q <- Primo::make_qmat(seq_len(d))

    out <- data.table(SNP = x$SNP, CHR = x$CHR, POS = x$POS)
    for (k in seq_along(labs)) set(out, j = paste0("pp_pattern_", labs[k]), value = pp[, k])
    top <- max.col(pp, ties.method = "first")
    out[, top_pattern := labs[top]]
    out[, top_pp := pp[cbind(seq_len(m), top)]]
    by_trait <- Primo::collapse_pp_trait(pp)
    for (j in seq_len(d)) set(out, j = paste0("pp_trait_", studies[j]), value = by_trait[, j])
    gq_cols <- which(Q[, 1] == 1 & rowSums(Q[, -1, drop = FALSE]) >= 1)
    out[, pp_gwas_and_any_qtl := rowSums(pp[, gq_cols, drop = FALSE])]

    pp_thresh <- if (is.null(o$pp_thresh)) 0.8 else as.numeric(o$pp_thresh)
    fdr_thresh <- if (is.null(o$fdr_thresh)) 0.8 else as.numeric(o$fdr_thresh)
    if (is.na(pp_thresh) || is.na(fdr_thresh)) die("--pp-thresh and --fdr-thresh must be numbers")

    # --- conditional analysis (Primo_conditional), only when LD and lead SNPs are given -----------
    out[, conditional_pattern := NA_character_]
    out[, conditional_status := "not_run"]
    fail_idx <- integer(0)
    if (!is.null(o$ld) || !is.null(o$lead_snps)) {
        if (is.null(o$ld) || is.null(o$lead_snps)) die("--ld and --lead-snps go together")
        if (mode != "tstat") die("conditional analysis needs mode tstat (Primo_conditional reads Primo_tstat's moderated t)")
        r2_thresh <- if (is.null(o$ld_r2_thresh)) 0.9 else as.numeric(o$ld_r2_thresh)
        leads <- unique(trimws(readLines(o$lead_snps)))
        leads <- leads[nzchar(leads)]
        if (!length(leads)) die("--lead-snps ", o$lead_snps, " is empty")
        nl <- setdiff(leads, x$SNP)
        if (length(nl)) die(length(nl), " lead SNP(s) are not among the analysed variants: ", paste(head(nl, 10), collapse = ", "))
        cand <- which(out$pp_gwas_and_any_qtl > pp_thresh & !(out$SNP %in% leads))
        if (length(cand)) {
            LD <- read_square(o$ld, unique(c(out$SNP[cand], leads)), "--ld")
            for (i in cand) {
                s <- out$SNP[i]
                r <- LD[s, leads]
                use <- leads[r^2 < r2_thresh]
                if (!length(use)) { set(out, i, "conditional_status", "no_lead_below_ld_thresh"); next }
                idx_lead <- match(use, x$SNP)
                ldm <- LD[c(s, use), c(s, use), drop = FALSE]
                k <- Primo::Primo_conditional(idx_snp = i, idx_leadsnps = idx_lead, LD_mat = ldm, Primo_obj = res)
                set(out, i, "conditional_pattern", labs[k])
                kept <- k %in% gq_cols
                set(out, i, "conditional_status", if (kept) "kept" else "failed")
                if (!kept) fail_idx <- c(fail_idx, i)
            }
        }
        log("conditional analysis: ", length(cand), " candidate(s) with pp_gwas_and_any_qtl > ", pp_thresh,
            ", ", length(fail_idx), " failed (top pattern left the GWAS+QTL set after conditioning); ",
            "lead SNPs with r^2 < ", r2_thresh, " to a candidate were conditioned on")
    }

    sel <- out$pp_gwas_and_any_qtl > fdr_thresh
    fdr <- if (any(sel)) Primo::calc_fdr(out$pp_gwas_and_any_qtl, fdr_thresh) else NA_real_
    fdr_c <- if (any(sel) && !is.null(o$ld)) Primo::calc_fdr_conditional(out$pp_gwas_and_any_qtl, fdr_thresh, fail_idx) else NA_real_

    # --- ancestry match of each QTL study to the GWAS ---------------------------------------------
    anc <- rep(NA_character_, d)
    if (!is.null(o$study_ancestry)) {
        kv <- split_csv(o$study_ancestry)
        for (e in kv) {
            p <- strsplit(e, ":", fixed = TRUE)[[1]]
            if (length(p) != 2 || !p[1] %in% studies) die("--study-ancestry entry '", e, "' is not <study>:<ancestry> for a study in --studies")
            anc[match(p[1], studies)] <- p[2]
        }
    }
    if (!is.null(o$gwas_ancestry)) anc[1] <- o$gwas_ancestry
    match_lab <- ifelse(is.na(anc) | is.na(anc[1]), "unknown", ifelse(anc == anc[1], "matched", "MISMATCHED_ANCESTRY"))
    match_lab[1] <- "gwas"
    if (any(match_lab == "MISMATCHED_ANCESTRY"))
        log("WARNING: QTL studies of another ancestry than the GWAS: ", paste(studies[match_lab == "MISMATCHED_ANCESTRY"], collapse = ", "),
            "; their patterns must be reported as ancestry-mismatched")

    fwrite(out, paste0(o$out, ".primo.tsv"), sep = "\t", na = "NA")
    fwrite(data.table(pattern = labs, pi = as.numeric(res$pis)), paste0(o$out, ".primo.pis.tsv"), sep = "\t")
    params <- data.table(study = studies, role = c("gwas", rep("qtl", d - 1)), alt_prop = alt, alt_prop_source = alt_src,
                         ancestry = anc, ancestry_match = match_lab)
    for (j in seq_len(d)) set(params, j = paste0("gamma_", studies[j]), value = Gamma[, j])
    params[, gamma_source := gamma_src]
    fwrite(params, paste0(o$out, ".primo.params.tsv"), sep = "\t", na = "NA")
    fwrite(data.table(
        metric = c("n_variants", "n_pp_gwas_and_any_qtl_gt_thresh", "fdr_thresh", "bayes_fdr", "bayes_fdr_conditional", "n_conditional_failed"),
        value = c(m, sum(sel), fdr_thresh, fdr, fdr_c, if (is.null(o$ld)) NA else length(fail_idx))),
        paste0(o$out, ".primo.summary.tsv"), sep = "\t", na = "NA")
    log("wrote ", o$out, ".primo.{tsv,pis.tsv,params.tsv,summary.tsv}: ", m, " variants, ", sum(sel),
        " with pp_gwas_and_any_qtl > ", fdr_thresh)
    invisible(0)
}

if (sys.nframe() == 0L) {
    tryCatch(main(commandArgs(trailingOnly = TRUE)),
             error = function(e) die(conditionMessage(e)))
}
