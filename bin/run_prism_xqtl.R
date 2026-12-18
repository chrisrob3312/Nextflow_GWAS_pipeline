#!/usr/bin/env Rscript
# =============================================================================
# run_prism_xqtl.R: a REIMPLEMENTATION of the computational steps of the PRISM-xQTL framework
# =============================================================================
# This is NOT the authors' software. PRISM-xQTL has no public code (checked 18 Dec 2026: the paper
# gives no code or data-availability link to an implementation). This script re-implements the steps
# the paper's Methods describe, from the text, with the packages and formulas the paper names:
#   Enduru N, Zhao Z. PRISM-xQTL: integrative multiomic QTL framework dissects pleiotropic mechanisms
#   in Alzheimer's disease and immune-mediated diseases. Alzheimers Dement 2026;22(2):e71073.
#   PMID 41611629, PMCID PMC12854938, doi:10.1002/alz.71073
#
# Steps (the paper's section in brackets) and what computes each here:
#   coloc      [2.1.7] For each pleiotropic lead SNP, the variants within +/- --window bp (paper: 500 kb)
#              form the locus; for each QTL dataset x gene with variants in it, HyPrColoc is run on the
#              GWAS and that molecular trait over the variants they share. The posterior probability of
#              full colocalization (PPFC, HyPrColoc's posterior_prob) above --ppfc-thresh (paper: 0.7)
#              is called colocalized. Computed by the hyprcoloc package (Foley et al. 2021, Nat Commun
#              12:764, PMID 33536417, doi:10.1038/s41467-020-20885-8; github.com/jrs95/hyprcoloc). FAIL CLOSED without it.
#   mr         [2.2] Two-sample MR, molecular trait = exposure, GWAS (or another trait) = outcome.
#              Instruments: exposure P < --iv-p (paper: 5e-5), greedy LD clumping at r2 < --clump-r2
#              (paper: 0.001) within --clump-kb (paper: 10,000 kb) against a supplied LD matrix, Steiger
#              filtering, then the Wald ratio (one instrument) or IVW (two or more). The paper used the
#              TwoSampleMR package (v0.6.9). The estimators here are a line-for-line port of
#              TwoSampleMR 0.7.15 (MIT licence; github.com/MRCIEU/TwoSampleMR, commit dc7c503):
#              mr_wald_ratio, mr_ivw (multiplicative random effects, SE / min(1, sigma), Cochran's Q),
#              and the Steiger direction and test of steiger_filtering with r2 from get_r_from_bsen
#              (r2 = F / (n - 2 + F), F = (b/se)^2) and psych::r.test's Fisher-z test of two
#              independent correlations. TwoSampleMR uses get_r_from_bsen only for traits not in log
#              odds units; for a binary or survival OUTCOME it would need the case/control counts and
#              prevalence (get_r_from_lor), which this port does not do: Steiger is then not run and
#              the output says so.
#   mediation  [2.3] Two-step MR mediation: b1 = MR of the first exposure on the mediator, b2 = MR of
#              the mediator on the outcome, b3 = MR of the first exposure on the outcome. Indirect effect
#              b1*b2, proportion mediated b1*b2/b3, Sobel test (the paper's ref. 42) with
#              SE = sqrt(b2^2 se1^2 + b1^2 se2^2). Inputs are rows of this script's mr output.
#
# Not implemented (each subcommand exits 1 with this message; nothing is written):
#   pleiotropy [2.1.1] the cond/conjFDR scan that chose the pleiotropic SNPs: supply them with --leads.
#   annotate   [2.4-2.6] AlphaGenome, LDlink LDpair, DrugBank, the Alzheimer's Cell Atlas: web services
#              and manual review, not part of this pipeline.
# The paper's xQTLbiolinks query of GTEx [2.1.2] is a data-access step: the QTL table here comes from
# the pipeline's own QTL preparation (PREPARE_QTL_DATA / SELECT_QTL_BY_ANCESTRY).
#
# Usage:
#   run_prism_xqtl.R coloc --gwas gwas.tsv --qtl qtl.tsv --leads leads.tsv --gwas-binary yes|no --out prefix
#       [--window 500000] [--ppfc-thresh 0.7] [--min-snps 10] [--lead-qtl-p P] [--ld ld.tsv]
#       [--prior-1 1e-4] [--prior-c 0.02]
#   run_prism_xqtl.R mr --exposure exp.tsv --outcome out.tsv --outcome-type quantitative|binary|survival
#       (--ld ld.tsv | --ivs-preclumped) --out prefix [--iv-p 5e-5] [--clump-r2 0.001] [--clump-kb 10000]
#       [--pairs coloc.tsv] [--outcome-label NAME]
#   run_prism_xqtl.R mediation --input mediation.tsv --out prefix
#
# Inputs (tab-separated, all studies already aligned to the same effect allele):
#   gwas / outcome: SNP CHR POS BETA SE [P] [N]   (N is required for Steiger)
#   qtl / exposure: SNP CHR POS DATASET GENE BETA SE P [N]
#   leads:          SNP                            (the pleiotropic SNPs; positions are taken from --gwas)
#   ld:             square matrix of r (not r2), header = SNP ids, rows in the same order
#   pairs:          DATASET GENE [coloc]           (mr runs only these exposures; with a coloc column only
#                                                    rows where it is TRUE, e.g. this script's coloc output)
#   mediation:      mediation_id step BETA SE      (step = b1 | b2 | b3, one row of each per mediation_id)
# =============================================================================

suppressPackageStartupMessages(library(data.table))

die <- function(...) { cat("ERROR: ", ..., "\n", sep = "", file = stderr()); quit(status = 1L) }
argv <- commandArgs(trailingOnly = TRUE)
if (!length(argv) || argv[1] %in% c("-h", "--help")) {
    cat("run_prism_xqtl.R <coloc|mr|mediation> [options]; see the header of this file\n"); quit(status = 0L)
}
step <- argv[1]; argv <- argv[-1]

NOT_AVAILABLE <- c(
    pleiotropy = paste("the cond/conjFDR pleiotropy scan of PRISM-xQTL (section 2.1.1) is not implemented here;",
                       "give the pleiotropic SNPs to 'coloc' with --leads"),
    annotate   = paste("AlphaGenome, LDpair, DrugBank and Alzheimer's Cell Atlas annotation (sections 2.4-2.6)",
                       "are web services and manual review, not implemented here"))
if (step %in% names(NOT_AVAILABLE)) die("PRISM-xQTL step '", step, "' is not available: ", NOT_AVAILABLE[[step]],
                                        ". Nothing is written.")
if (!step %in% c("coloc", "mr", "mediation")) die("unknown step '", step, "' (coloc, mr, mediation)")

# ---- options -------------------------------------------------------------------------------------
opts <- list()
i <- 1L
flags <- c("--ivs-preclumped")
while (i <= length(argv)) {
    k <- argv[i]
    if (!startsWith(k, "--")) die("unexpected argument '", k, "'")
    if (k %in% flags) { opts[[sub("^--", "", k)]] <- TRUE; i <- i + 1L; next }
    if (i == length(argv)) die(k, " needs a value")
    opts[[sub("^--", "", k)]] <- argv[i + 1L]; i <- i + 2L
}
known <- list(
    coloc = c("gwas", "qtl", "leads", "gwas-binary", "out", "window", "ppfc-thresh", "min-snps", "lead-qtl-p", "ld",
              "prior-1", "prior-c"),
    mr = c("exposure", "outcome", "outcome-type", "ld", "ivs-preclumped", "out", "iv-p", "clump-r2", "clump-kb", "pairs",
           "outcome-label"),
    mediation = c("input", "out"))[[step]]
bad <- setdiff(names(opts), known)
if (length(bad)) die("unknown option(s) for ", step, ": ", paste0("--", bad, collapse = ", "))
need <- function(k) { if (is.null(opts[[k]])) die("--", k, " is required for ", step); opts[[k]] }
num <- function(k, default) {
    v <- if (is.null(opts[[k]])) default else suppressWarnings(as.numeric(opts[[k]]))
    if (length(v) != 1 || is.na(v)) die("--", k, " must be a number"); v
}
out <- need("out")
logf <- paste0(out, ".prism_", step, ".log")
dir.create(dirname(logf), showWarnings = FALSE, recursive = TRUE)
lg <- function(...) { m <- paste0(...); cat(m, "\n"); cat(m, "\n", file = logf, append = TRUE) }
cat("", file = logf)
lg("run_prism_xqtl.R ", step, ": REIMPLEMENTATION of the PRISM-xQTL steps (Enduru & Zhao 2026, PMID 41611629);",
   " not the authors' software")

read_tab <- function(path, cols, what) {
    if (!file.exists(path)) die(what, " file not found: ", path)
    x <- fread(path)
    miss <- setdiff(cols, names(x))
    if (length(miss)) die(what, " (", path, ") lacks column(s): ", paste(miss, collapse = ", "))
    x
}
read_ld <- function(path) {
    if (!file.exists(path)) die("LD file not found: ", path)
    x <- as.matrix(fread(path))
    ids <- colnames(x)
    if (nrow(x) != ncol(x)) die("LD matrix is not square: ", nrow(x), " x ", ncol(x))
    storage.mode(x) <- "double"
    if (anyNA(x)) die("LD matrix has missing values")
    if (max(abs(x - t(x))) > 1e-6) die("LD matrix is not symmetric")
    if (any(abs(diag(x) - 1) > 1e-6)) die("LD matrix diagonal is not 1 (give r, not r2)")
    if (any(abs(x) > 1 + 1e-8)) die("LD matrix has |r| > 1 (give r, not r2)")
    dimnames(x) <- list(ids, ids)
    x
}

# =============================================================================
if (step == "coloc") {
    if (!requireNamespace("hyprcoloc", quietly = TRUE))
        die("the hyprcoloc package is not installed (github.com/jrs95/hyprcoloc; install line in envs/gwas-r.yml). ",
            "PRISM-xQTL colocalization is computed only by HyPrColoc; no result is written.")
    gb <- tolower(need("gwas-binary"))
    if (!gb %in% c("yes", "no")) die("--gwas-binary must be yes or no (no default: HyPrColoc's prior on the ",
                                     "effect size differs for a log-odds / log-hazard GWAS)")
    window <- num("window", 500000); ppfc_thr <- num("ppfc-thresh", 0.7); min_snps <- num("min-snps", 10)
    prior1 <- num("prior-1", 1e-4); priorc <- num("prior-c", 0.02)
    lead_p <- if (is.null(opts[["lead-qtl-p"]])) NA_real_ else num("lead-qtl-p", NA)
    gw <- read_tab(need("gwas"), c("SNP", "CHR", "POS", "BETA", "SE"), "GWAS")
    qt <- read_tab(need("qtl"), c("SNP", "CHR", "POS", "DATASET", "GENE", "BETA", "SE", "P"), "QTL")
    ld <- read_tab(need("leads"), "SNP", "leads")
    LD <- if (!is.null(opts$ld)) read_ld(opts$ld) else NULL
    if (anyDuplicated(gw$SNP)) die("GWAS has duplicate SNP ids")
    if (anyDuplicated(qt[, .(SNP, DATASET, GENE)])) die("QTL table has duplicate SNP x DATASET x GENE rows")
    gw <- gw[is.finite(BETA) & is.finite(SE) & SE > 0]
    qt <- qt[is.finite(BETA) & is.finite(SE) & SE > 0]
    leads <- unique(ld$SNP)
    miss <- setdiff(leads, gw$SNP)
    if (length(miss)) lg("leads not in the GWAS table (no position; skipped): ", paste(miss, collapse = ", "))
    lg("window +/-", window, " bp; PPFC threshold ", ppfc_thr, "; min shared variants ", min_snps,
       "; gene selection: ", if (is.na(lead_p)) "every dataset x gene with variants in the window"
                             else paste0("lead SNP's QTL P < ", lead_p),
       "; LD: ", if (is.null(LD)) "none given (HyPrColoc default: identity)" else opts$ld)
    rows <- list()
    for (L in intersect(leads, gw$SNP)) {
        lc <- gw[SNP == L]
        loc_g <- gw[CHR == lc$CHR & abs(POS - lc$POS) <= window]
        loc_q <- qt[CHR == lc$CHR & abs(POS - lc$POS) <= window]
        pairs <- unique(loc_q[, .(DATASET, GENE)])
        if (!is.na(lead_p)) {
            sig <- unique(loc_q[SNP == L & P < lead_p, .(DATASET, GENE)])
            pairs <- pairs[sig, on = .(DATASET, GENE), nomatch = 0L]
        }
        for (r in seq_len(nrow(pairs))) {
            ds <- pairs$DATASET[r]; ge <- pairs$GENE[r]
            q <- loc_q[DATASET == ds & GENE == ge]
            m <- merge(loc_g[, .(SNP, POS, gb = BETA, gs = SE)], q[, .(SNP, qb = BETA, qs = SE)], by = "SNP")
            if (!is.null(LD)) m <- m[SNP %in% rownames(LD)]
            setorder(m, POS)
            base <- list(lead_snp = L, CHR = lc$CHR, lead_pos = lc$POS, DATASET = ds, GENE = ge, n_snps = nrow(m))
            if (nrow(m) < min_snps) {
                rows[[length(rows) + 1L]] <- c(base, list(ppfc = NA_real_, regional_prob = NA_real_, candidate_snp = NA_character_,
                    posterior_explained_by_snp = NA_real_, coloc = FALSE, status = paste0("not_run: fewer than ", min_snps, " shared variants")))
                next
            }
            bm <- cbind(m$gb, m$qb); sm <- cbind(m$gs, m$qs)
            args <- list(effect.est = bm, effect.se = sm, binary.outcomes = c(as.integer(gb == "yes"), 0L),
                         trait.names = c("GWAS", paste0(ds, ":", ge)), snp.id = m$SNP, prior.1 = prior1, prior.c = priorc)
            if (!is.null(LD)) args$ld.matrix <- LD[m$SNP, m$SNP, drop = FALSE]
            res <- tryCatch(do.call(hyprcoloc::hyprcoloc, args), error = function(e) e)
            if (inherits(res, "error")) {
                rows[[length(rows) + 1L]] <- c(base, list(ppfc = NA_real_, regional_prob = NA_real_, candidate_snp = NA_character_,
                    posterior_explained_by_snp = NA_real_, coloc = FALSE, status = paste0("failed: ", conditionMessage(res))))
                next
            }
            hr <- res$results[1, ]
            pp <- suppressWarnings(as.numeric(hr$posterior_prob))
            rows[[length(rows) + 1L]] <- c(base, list(ppfc = pp, regional_prob = as.numeric(hr$regional_prob),
                candidate_snp = as.character(hr$candidate_snp), posterior_explained_by_snp = as.numeric(hr$posterior_explained_by_snp),
                coloc = isTRUE(pp > ppfc_thr), status = if (identical(hr$traits, "None")) "ran: no colocalized cluster" else "ran"))
        }
    }
    res <- if (length(rows)) rbindlist(rows) else
        data.table(lead_snp = character(), CHR = character(), lead_pos = numeric(), DATASET = character(), GENE = character(),
                   n_snps = integer(), ppfc = numeric(), regional_prob = numeric(), candidate_snp = character(),
                   posterior_explained_by_snp = numeric(), coloc = logical(), status = character())
    fwrite(res, paste0(out, ".prism_coloc.tsv"), sep = "\t", na = "NA")
    lg("tested ", nrow(res), " lead x dataset x gene pairs; HyPrColoc ran on ", sum(startsWith(res$status, "ran")),
       "; colocalized (PPFC > ", ppfc_thr, "): ", sum(res$coloc))
    quit(status = 0L)
}

# =============================================================================
# TwoSampleMR 0.7.15 ports (MIT; github.com/MRCIEU/TwoSampleMR, R/mr.R, R/add_rsq.r, R/steiger_filtering.R)
mr_wald_ratio <- function(b_exp, b_out, se_exp, se_out) {
    b <- b_out / b_exp; se <- se_out / abs(b_exp)
    list(b = b, se = se, pval = stats::pnorm(abs(b) / se, lower.tail = FALSE) * 2, nsnp = 1L,
         Q = NA_real_, Q_df = NA_real_, Q_pval = NA_real_)
}
mr_ivw <- function(b_exp, b_out, se_exp, se_out) {
    ivw.res <- summary(stats::lm(b_out ~ -1 + b_exp, weights = 1 / se_out^2))
    b <- ivw.res$coef["b_exp", "Estimate"]
    se <- ivw.res$coef["b_exp", "Std. Error"] / min(1, ivw.res$sigma)
    Q_df <- length(b_exp) - 1
    Q <- ivw.res$sigma^2 * Q_df
    list(b = b, se = se, pval = 2 * stats::pnorm(abs(b / se), lower.tail = FALSE), nsnp = length(b_exp),
         Q = Q, Q_df = Q_df, Q_pval = stats::pchisq(Q, Q_df, lower.tail = FALSE))
}
get_r_from_bsen <- function(b, se, n) { Fval <- (b / se)^2; R2 <- Fval / (n - 2 + Fval); sqrt(R2) * sign(b) }
# psych::r.test(n, n2, r12, r34): two independent correlations, z = (atanh r12 - atanh r34) / sqrt(1/(n-3) + 1/(n2-3))
r_test_indep_z <- function(n, n2, r12, r34) (atanh(r12) - atanh(r34)) / sqrt(1 / (n - 3) + 1 / (n2 - 3))

if (step == "mr") {
    otype <- need("outcome-type")
    if (!otype %in% c("quantitative", "binary", "survival")) die("--outcome-type must be quantitative, binary or survival")
    iv_p <- num("iv-p", 5e-5); r2_thr <- num("clump-r2", 0.001); kb <- num("clump-kb", 10000)
    pre <- isTRUE(opts[["ivs-preclumped"]])
    if (pre && !is.null(opts$ld)) die("give --ld or --ivs-preclumped, not both")
    if (!pre && is.null(opts$ld)) die("instruments must be independent: give an LD matrix (--ld) to clump against, or ",
                                      "--ivs-preclumped to say the exposure table holds already-clumped instruments")
    ex <- read_tab(need("exposure"), c("SNP", "CHR", "POS", "DATASET", "GENE", "BETA", "SE", "P"), "exposure")
    oc <- read_tab(need("outcome"), c("SNP", "BETA", "SE"), "outcome")
    if (anyDuplicated(oc$SNP)) die("outcome has duplicate SNP ids")
    LD <- if (!pre) read_ld(opts$ld) else NULL
    olab <- if (is.null(opts[["outcome-label"]])) basename(opts$outcome) else opts[["outcome-label"]]
    steiger_ok <- otype == "quantitative"
    if (steiger_ok && (!"N" %in% names(ex) || !"N" %in% names(oc)))
        die("Steiger filtering needs N in both the exposure and the outcome table (quantitative outcome)")
    steiger_note <- if (steiger_ok) "r2 from get_r_from_bsen (TwoSampleMR)" else
        paste0("not_run: ", otype, " outcome; TwoSampleMR's r2 for it needs case/control counts and prevalence ",
               "(get_r_from_lor), not ported")
    if (!is.null(opts$pairs)) {
        pr <- read_tab(opts$pairs, c("DATASET", "GENE"), "pairs")
        if ("coloc" %in% names(pr)) pr <- pr[as.logical(coloc) %in% TRUE]
        ex <- ex[unique(pr[, .(DATASET, GENE)]), on = .(DATASET, GENE), nomatch = 0L]
        lg("--pairs: ", nrow(unique(pr[, .(DATASET, GENE)])), " exposure(s) selected")
    }
    lg("outcome ", olab, " (", otype, "); IV P < ", iv_p, "; clumping: ",
       if (pre) "instruments given pre-clumped" else paste0("r2 < ", r2_thr, " within ", kb, " kb against ", opts$ld),
       "; Steiger: ", steiger_note)
    oc <- oc[is.finite(BETA) & is.finite(SE) & SE > 0]
    rows <- list()
    for (g in split(ex, by = c("DATASET", "GENE"))) {
        lab <- list(exposure = paste0(g$DATASET[1], ":", g$GENE[1]), DATASET = g$DATASET[1], GENE = g$GENE[1], outcome = olab)
        iv <- g[is.finite(BETA) & is.finite(SE) & SE > 0 & P < iv_p]
        n_sig <- nrow(iv)
        iv <- iv[SNP %in% oc$SNP]
        n_in_out <- nrow(iv)
        n_no_ld <- 0L
        if (!pre && nrow(iv)) {
            n_no_ld <- sum(!iv$SNP %in% rownames(LD))
            iv <- iv[SNP %in% rownames(LD)]
            setorder(iv, P)
            keep <- character()
            for (s in iv$SNP) {
                k <- keep[iv[match(keep, SNP), CHR] == iv[SNP == s, CHR] &
                          abs(iv[match(keep, SNP), POS] - iv[SNP == s, POS]) <= kb * 1000]
                if (!length(k) || all(LD[s, k]^2 < r2_thr)) keep <- c(keep, s)
            }
            iv <- iv[SNP %in% keep]
        }
        n_clumped <- nrow(iv)
        d <- merge(iv[, .(SNP, b_exp = BETA, se_exp = SE, n_exp = if ("N" %in% names(iv)) N else NA_real_)],
                   oc[, .(SNP, b_out = BETA, se_out = SE, n_out = if ("N" %in% names(oc)) N else NA_real_)], by = "SNP")
        n_steiger_removed <- NA_integer_
        if (steiger_ok && nrow(d)) {
            r_exp <- abs(get_r_from_bsen(d$b_exp, d$se_exp, d$n_exp)); r_out <- abs(get_r_from_bsen(d$b_out, d$se_out, d$n_out))
            d[, steiger_dir := r_exp^2 > r_out^2]
            d[, steiger_pval := stats::pnorm(-abs(r_test_indep_z(n_exp, n_out, r_exp, r_out))) * 2]
            n_steiger_removed <- sum(!d$steiger_dir)
            d <- d[steiger_dir == TRUE]
        }
        cnt <- list(n_iv_p = n_sig, n_iv_in_outcome = n_in_out, n_iv_no_ld = n_no_ld, n_iv_clumped = n_clumped,
                    n_steiger_removed = n_steiger_removed, steiger = steiger_note)
        est <- if (nrow(d) == 0) NULL else if (nrow(d) == 1) mr_wald_ratio(d$b_exp, d$b_out, d$se_exp, d$se_out) else
            mr_ivw(d$b_exp, d$b_out, d$se_exp, d$se_out)
        method <- if (is.null(est)) "none" else if (nrow(d) == 1) "Wald ratio" else "Inverse variance weighted"
        rows[[length(rows) + 1L]] <- c(lab, cnt, list(method = method,
            nsnp = if (is.null(est)) 0L else as.integer(est$nsnp), BETA = if (is.null(est)) NA_real_ else est$b,
            SE = if (is.null(est)) NA_real_ else est$se, P = if (is.null(est)) NA_real_ else est$pval,
            Q = if (is.null(est)) NA_real_ else est$Q, Q_df = if (is.null(est)) NA_real_ else est$Q_df,
            Q_pval = if (is.null(est)) NA_real_ else est$Q_pval,
            status = if (is.null(est)) "not_run: no instrument left" else "ran"))
    }
    res <- if (length(rows)) rbindlist(rows) else data.table(exposure = character(), status = character())
    fwrite(res, paste0(out, ".prism_mr.tsv"), sep = "\t", na = "NA")
    lg(nrow(res), " exposure(s); MR estimated for ", sum(res$status == "ran"))
    quit(status = 0L)
}

# =============================================================================
if (step == "mediation") {
    x <- read_tab(need("input"), c("mediation_id", "step", "BETA", "SE"), "mediation input")
    if (!all(x$step %in% c("b1", "b2", "b3"))) die("step must be b1, b2 or b3")
    if (anyDuplicated(x[, .(mediation_id, step)])) die("a mediation_id has a step twice")
    rows <- list()
    for (g in split(x, by = "mediation_id")) {
        get <- function(s, col) { v <- g[step == s][[col]]; if (length(v)) as.numeric(v) else NA_real_ }
        b1 <- get("b1", "BETA"); s1 <- get("b1", "SE"); b2 <- get("b2", "BETA"); s2 <- get("b2", "SE")
        b3 <- get("b3", "BETA"); s3 <- get("b3", "SE")
        if (any(!is.finite(c(b1, s1, b2, s2)))) {
            rows[[length(rows) + 1L]] <- list(mediation_id = g$mediation_id[1], b1 = b1, b2 = b2, b3 = b3, indirect = NA_real_,
                sobel_se = NA_real_, sobel_z = NA_real_, sobel_p = NA_real_, proportion_mediated = NA_real_,
                status = "not_run: b1 and b2 (with SE) are required")
            next
        }
        ind <- b1 * b2; sse <- sqrt(b2^2 * s1^2 + b1^2 * s2^2); z <- ind / sse
        prop <- if (is.finite(b3) && b3 != 0) ind / b3 else NA_real_
        rows[[length(rows) + 1L]] <- list(mediation_id = g$mediation_id[1], b1 = b1, b2 = b2, b3 = b3, indirect = ind,
            sobel_se = sse, sobel_z = z, sobel_p = 2 * stats::pnorm(-abs(z)), proportion_mediated = prop,
            status = if (is.finite(b3)) "ran" else "ran: no b3, so no proportion mediated")
    }
    res <- rbindlist(rows)
    fwrite(res, paste0(out, ".prism_mediation.tsv"), sep = "\t", na = "NA")
    lg(nrow(res), " mediation(s) computed")
    quit(status = 0L)
}
