# ============================================================================
# related_traits_coloc.R: multi-trait colocalisation of related traits measured on the same children
# ============================================================================
# Sourced by bin/run_colocalization.R (--mode related_traits); the functions are also called directly by
# tests/test_related_traits_coloc.R. Method notes, citations and what is not validated:
# docs/methods/RELATED_TRAITS_COLOC.md.
#
# The traits (this study: MRD level, EFS, OS) come from ONE ancestry stratum's GWAS, so every child is in
# every trait's analysis (complete sample overlap) and the traits are correlated (an OS death is an EFS
# event; MRD level predicts EFS). Two engines, chosen with --rt_method (COLOC_RT_METHOD):
#
#   hyprcoloc  HyPrColoc (Foley et al. 2021, Nat Commun 12:764, PMID 33536417), the R package. It is given
#              sample.overlap = a matrix of 1s (everyone in every trait) and trait.cor = the correlation of
#              the traits' z-scores at null variants (rt_null_cor below), and the region's in-sample LD.
#              One causal variant per trait per region.
#   mvsusie    mvSuSiE (Zou et al. 2026, Nat Genet, PMID 41634413), mvsusieR::mvsusie_rss: joint fine-mapping
#              of the traits with their residual correlation V (the same null-z correlation), several causal
#              variants per region. A credible set is called shared by a trait when its lfsr in that trait
#              is below --rt_lfsr. This is fine-mapping-based sharing, not a colocalisation posterior.
#   both       the two, side by side (the default).
#
# Inputs per trait: a summary-statistics table with CHR, POS, REF/ALT (or EA/OA) and an effect and SE
# column. Cox traits give the log hazard ratio; the MRD-level trait gives the linear-trend beta. Both enter
# as z = beta / SE, the Wald approximation that no colocalisation method has validated for Cox models (said
# in every output). The default SE column is SE_P_TOTAL: the SE that agrees with the engine's corrected
# (saddlepoint) p-value, so z carries the SPA calibration that low-event traits (OS) need.
#
# Nothing is filled in: a variant missing from any trait, without LD, or with an unmatched allele is
# dropped and counted; a region left with too few variants is written to <prefix>.related_skipped.tsv;
# too few null variants, a correlation matrix that is not positive definite, a missing package, or traits
# with different N stop the run (exit 1) with nothing written for the step that could not run.
# ============================================================================
suppressPackageStartupMessages(library(data.table))

RT_KINDS <- c("cox", "trend", "linear", "logistic")

# rt_parse_traits("MRD_LEVEL=path:trend,EFS=path:cox,OS=path:cox") -> data.table(trait, file, kind)
rt_parse_traits <- function(spec) {
    if (is.null(spec) || !nzchar(spec)) stop("--rt_traits is required: NAME=file:kind,... (kind: ", paste(RT_KINDS, collapse = ", "), ")", call. = FALSE)
    parts <- trimws(strsplit(spec, ",", fixed = TRUE)[[1]])
    parts <- parts[nzchar(parts)]
    out <- rbindlist(lapply(parts, function(p) {
        if (!grepl("=", p, fixed = TRUE)) stop("--rt_traits entry '", p, "' is not NAME=file:kind", call. = FALSE)
        nm <- sub("=.*$", "", p); rest <- sub("^[^=]*=", "", p)
        kind <- sub("^.*:", "", rest); file <- sub(":[^:]*$", "", rest)
        if (!grepl(":", rest, fixed = TRUE) || !nzchar(file)) stop("--rt_traits entry '", p, "' has no :kind (", paste(RT_KINDS, collapse = ", "), ")", call. = FALSE)
        if (!kind %in% RT_KINDS) stop("--rt_traits ", nm, ": kind '", kind, "' is not one of ", paste(RT_KINDS, collapse = ", "), call. = FALSE)
        if (!grepl("^[A-Za-z][A-Za-z0-9_.]*$", nm)) stop("--rt_traits: trait name '", nm, "' must be letters, digits, _ or . (starting with a letter)", call. = FALSE)
        data.table(trait = nm, file = file, kind = kind)
    }))
    if (nrow(out) < 2) stop("--rt_traits names ", nrow(out), " trait(s); related-traits colocalisation needs at least two", call. = FALSE)
    if (anyDuplicated(out$trait)) stop("--rt_traits names a trait twice: ", paste(out$trait[duplicated(out$trait)], collapse = ", "), call. = FALSE)
    miss <- out$file[!file.exists(out$file)]
    if (length(miss)) stop("--rt_traits: file(s) not found: ", paste(miss, collapse = ", "), call. = FALSE)
    out
}

# rt_read_trait(file, beta_col, se_col) -> data.table(chr, pos, ea, oa, snp, beta, se, n): one trait's table,
# its effect and SE read from the named columns (the engine's BETA_TOTAL / SE_P_TOTAL by default), alleles and
# positions from gwas_standardize (bin/coloc_match.R). N: the N column when there is one, else NA.
rt_read_trait <- function(file, beta_col, se_col, trait = basename(file)) {
    raw <- fread(file)
    for (cl in c(beta_col, se_col))
        if (!cl %in% names(raw)) stop(trait, " (", file, "): no column ", cl, " (it has: ", paste(head(names(raw), 25), collapse = ", "), "); ",
                                      "set --rt_beta_col / --rt_se_col (COLOC_RT_BETA_COL / COLOC_RT_SE_COL)", call. = FALSE)
    b <- suppressWarnings(as.numeric(raw[[beta_col]])); s <- suppressWarnings(as.numeric(raw[[se_col]]))
    n <- if ("N" %in% names(raw)) suppressWarnings(as.numeric(raw[["N"]])) else rep(NA_real_, nrow(raw))
    g <- gwas_standardize(raw)
    if (!all(c("chr", "pos", "ea", "oa") %in% names(g)))
        stop(trait, " (", file, "): needs CHR, POS and the two alleles (REF/ALT, EA/OA, A1/A2 ...) to line the traits up; it has: ",
             paste(head(names(raw), 25), collapse = ", "), call. = FALSE)
    d <- data.table(chr = norm_chr(g$chr), pos = as.integer(g$pos), ea = toupper(as.character(g$ea)), oa = toupper(as.character(g$oa)),
                    snp = as.character(g$snp), beta = b, se = s, n = n)
    bad <- !is.finite(d$beta) | !is.finite(d$se) | d$se <= 0 | is.na(d$chr) | is.na(d$pos) | is.na(d$ea) | is.na(d$oa)
    attr(d, "n_unusable") <- sum(bad)
    d <- d[!bad]
    # a position with two rows of the same allele pair is ambiguous: both rows dropped
    key <- paste(d$chr, d$pos, pmin(d$ea, d$oa), pmax(d$ea, d$oa))
    dup <- key %in% key[duplicated(key)]
    attr(d, "n_duplicate") <- sum(dup)
    d[!dup]
}

# rt_align(tabs): tabs is a named list of rt_read_trait tables, the first the reference. Inner join on chr:pos;
# each other trait's sign is flipped where its alleles are the reference's swapped (or the swapped complement);
# a variant whose alleles do not match is dropped. Returns list(v = data.table(chr, pos, snp, ea, oa),
# B, S (variants x traits, oriented to v$ea), N (variants x traits), counts).
rt_align <- function(tabs) {
    tr <- names(tabs)
    ref <- tabs[[1]][, .(chr, pos, snp, ea, oa)]
    B <- list(); S <- list(); NN <- list()
    B[[tr[1]]] <- tabs[[1]]$beta; S[[tr[1]]] <- tabs[[1]]$se; NN[[tr[1]]] <- tabs[[1]]$n
    keep <- rep(TRUE, nrow(ref)); counts <- list()
    for (t in tr[-1]) {
        o <- tabs[[t]]
        m <- merge(data.table(i = seq_len(nrow(ref)), chr = ref$chr, pos = ref$pos, ea = ref$ea, oa = ref$oa),
                   o[, .(chr, pos, ea2 = ea, oa2 = oa, beta, se, n)], by = c("chr", "pos"), allow.cartesian = TRUE)
        m[, sgn := fcase(ea2 == ea & oa2 == oa, 1, ea2 == oa & oa2 == ea, -1,
                         complement_allele(ea2) == ea & complement_allele(oa2) == oa, 1,
                         complement_allele(ea2) == oa & complement_allele(oa2) == ea, -1, default = NA_real_)]
        n_allele_mismatch <- length(unique(m[is.na(sgn)]$i))
        m <- m[!is.na(sgn)]
        m <- m[m[, .I[.N == 1L], by = i]$V1]
        b <- rep(NA_real_, nrow(ref)); s <- rep(NA_real_, nrow(ref)); n <- rep(NA_real_, nrow(ref))
        b[m$i] <- m$beta * m$sgn; s[m$i] <- m$se; n[m$i] <- m$n
        B[[t]] <- b; S[[t]] <- s; NN[[t]] <- n
        counts[[t]] <- data.table(trait = t, n_in_reference = nrow(ref), n_matched = nrow(m), n_sign_flipped = sum(m$sgn < 0),
                                  n_allele_mismatch = n_allele_mismatch)
        keep <- keep & !is.na(b)
    }
    Bm <- do.call(cbind, B)[keep, , drop = FALSE]; Sm <- do.call(cbind, S)[keep, , drop = FALSE]; Nm <- do.call(cbind, NN)[keep, , drop = FALSE]
    v <- ref[keep]
    colnames(Bm) <- colnames(Sm) <- colnames(Nm) <- tr
    rownames(Bm) <- rownames(Sm) <- rownames(Nm) <- v$snp
    list(v = v, B = Bm, S = Sm, N = Nm, counts = rbindlist(counts), n_dropped_missing = sum(!keep))
}

# rt_null_cor(Z, null_ids, z_thresh, min_null): the traits' correlation at null variants: the variants in
# null_ids (an LD-pruned list from the stratum's own genotypes) with |z| < z_thresh in EVERY trait, and
# cor() of their z-scores. This is the estimator of mashr::estimate_null_correlation_simple (z_thresh = 2
# there), computed here on the pruned set. Stops when fewer than min_null variants qualify or when the matrix
# is not positive definite: the identity is never used in its place.
rt_null_cor <- function(Z, null_ids = NULL, z_thresh = 2, min_null = 1000L) {
    if (!is.null(null_ids)) {
        Z <- Z[rownames(Z) %in% null_ids, , drop = FALSE]
        if (nrow(Z) == 0) stop("none of the null-variant list's IDs is among the aligned variants (IDs are matched on the first trait's SNP column)", call. = FALSE)
    }
    nul <- Z[apply(abs(Z) < z_thresh, 1, all), , drop = FALSE]
    if (nrow(nul) < min_null)
        stop("trait correlation: ", nrow(nul), " null variant(s) (|z| < ", z_thresh, " in every trait", if (!is.null(null_ids)) ", in the pruned list" else "",
             ") is fewer than --rt_min_null ", min_null, "; the correlation is not estimated and the identity is NOT used in its place. ",
             "Give a longer LD-pruned list (--rt_null_snps) or genome-wide tables", call. = FALSE)
    C <- stats::cor(nul)
    rt_check_cor(C, "the null-z correlation")
    attr(C, "n_null") <- nrow(nul)
    C
}

# rt_check_cor: a trait correlation must be symmetric, unit diagonal, entries in (-1, 1) off the diagonal,
# positive definite (smallest eigenvalue > 1e-6)
rt_check_cor <- function(C, what) {
    if (!is.matrix(C) || nrow(C) != ncol(C)) stop(what, ": not a square matrix", call. = FALSE)
    if (any(!is.finite(C))) stop(what, ": has missing or infinite entries", call. = FALSE)
    if (max(abs(C - t(C))) > 1e-8) stop(what, ": not symmetric", call. = FALSE)
    if (max(abs(diag(C) - 1)) > 1e-8) stop(what, ": diagonal is not 1", call. = FALSE)
    off <- C[row(C) != col(C)]
    if (any(abs(off) >= 1)) stop(what, ": an off-diagonal entry is +-1 or beyond", call. = FALSE)
    ev <- min(eigen(C, symmetric = TRUE, only.values = TRUE)$values)
    if (ev <= 1e-6) stop(what, ": not positive definite (smallest eigenvalue ", signif(ev, 3), ")", call. = FALSE)
    invisible(TRUE)
}

# rt_read_cor(file, traits): a previously estimated correlation (<prefix>.related_trait_cor.tsv: column trait,
# then one column per trait), checked as rt_null_cor checks its own
rt_read_cor <- function(file, traits) {
    d <- fread(file)
    if (!"trait" %in% names(d)) stop(file, ": no 'trait' column (expected the layout of <prefix>.related_trait_cor.tsv)", call. = FALSE)
    if (!setequal(d$trait, traits) || !all(traits %in% names(d)))
        stop(file, ": traits ", paste(d$trait, collapse = ","), " do not match --rt_traits ", paste(traits, collapse = ","), call. = FALSE)
    C <- as.matrix(d[match(traits, d$trait), traits, with = FALSE])
    dimnames(C) <- list(traits, traits)
    rt_check_cor(C, file)
    C
}

# rt_regions(file): region_id, chr, start, end
rt_regions <- function(file) {
    r <- fread(file)
    need <- c("region_id", "chr", "start", "end")
    if (!all(need %in% names(r))) stop(file, ": needs columns ", paste(need, collapse = ", "), " (has ", paste(names(r), collapse = ", "), ")", call. = FALSE)
    if (anyDuplicated(r$region_id)) stop(file, ": region_id repeated: ", paste(unique(r$region_id[duplicated(r$region_id)]), collapse = ", "), call. = FALSE)
    r[, chr := norm_chr(chr)]
    r[, `:=`(start = as.integer(start), end = as.integer(end))]
    if (any(is.na(r$start) | is.na(r$end) | r$end < r$start)) stop(file, ": a region has a missing or reversed start/end", call. = FALSE)
    r
}

# rt_hyprcoloc(B, S, ld, trait_cor, cox_logit, kinds): one HyPrColoc call; returns HyPrColoc's own results table
# plus per-trait membership columns. cox_logit: Cox traits are passed with binary.outcomes = 1, i.e. HyPrColoc's
# prior for a log-odds effect (W = 0.2 / SE) is used for the log hazard ratio; else the continuous prior.
rt_hyprcoloc <- function(B, S, ld, trait_cor, kinds, cox_logit = TRUE, seed = 1L) {
    if (!requireNamespace("hyprcoloc", quietly = TRUE))
        stop("--rt_method hyprcoloc: the hyprcoloc package is not installed (bin/install_related_traits_pkgs.sh <lib> hyprcoloc: jrs95/hyprcoloc ",
             "at the pinned commit with containers/hyprcoloc/eigen34_index.patch); nothing is run in its place", call. = FALSE)
    tr <- colnames(B)
    bin <- as.integer((kinds %in% "logistic") | (cox_logit & kinds %in% "cox"))
    # HyPrColoc draws its prior SD ratios W with runif() jitter: fixed seed, so a rerun gives the same numbers
    set.seed(seed)
    res <- hyprcoloc::hyprcoloc(effect.est = B, effect.se = S, binary.outcomes = bin, trait.names = tr, snp.id = rownames(B),
                                ld.matrix = ld, trait.cor = trait_cor, sample.overlap = matrix(1, length(tr), length(tr)))
    rr <- as.data.table(res$results)
    for (t in tr) set(rr, j = paste0("in_cluster_", t), value = vapply(strsplit(as.character(rr$traits), ",\\s*"), function(x) t %in% x, NA))
    rr
}

# rt_mvsusie(Z, R, N, V, L, coverage, lfsr): mvsusieR::mvsusie_rss with the residual correlation V fixed
# (estimate_residual_variance = FALSE) and a mixture prior of canonical patterns: each trait alone, all traits
# with between-trait correlation 0, 0.25, 0.5, 0.75 and 1 (mvsusieR's create_cov_canonical), plus one matrix per
# extra_patterns entry (traits sharing an effect, the others zero). Returns list(cs = one row per credible set
# with its variants, purity, per-trait lfsr and the traits it is called in; pip = variant PIPs; fit).
rt_mvsusie <- function(Z, R, N, V, L = 10L, coverage = 0.95, lfsr = 0.01, extra_patterns = list(), prior_scale = 0.2) {
    for (p in c("mvsusieR", "mashr"))
        if (!requireNamespace(p, quietly = TRUE))
            stop("--rt_method mvsusie: the ", p, " package is not installed (bin/install_related_traits_pkgs.sh <lib> mvsusie, then --rt_rlib <lib>); ",
                 "nothing is run in its place", call. = FALSE)
    tr <- colnames(Z); k <- length(tr)
    mats <- mvsusieR:::create_cov_canonical(k)
    for (nm in names(extra_patterns)) {
        idx <- match(extra_patterns[[nm]], tr)
        if (anyNA(idx)) stop("prior pattern ", nm, ": trait(s) ", paste(extra_patterns[[nm]][is.na(idx)], collapse = ","), " not in ", paste(tr, collapse = ","), call. = FALSE)
        M <- matrix(0, k, k); M[idx, idx] <- 1
        mats[[paste0("shared_", nm)]] <- M
    }
    mats <- lapply(mats, function(M) { dimnames(M) <- list(tr, tr); M * prior_scale })
    prior <- mvsusieR::create_mixture_prior(mixture_prior = list(matrices = mats, weights = rep(1 / length(mats), length(mats))))
    dimnames(V) <- list(tr, tr)
    fit <- mvsusieR::mvsusie_rss(Z = Z, R = R, N = N, prior_variance = prior, residual_variance = V,
                                 estimate_residual_variance = FALSE, L = L, coverage = coverage, verbose = FALSE)
    cs <- fit$sets$cs
    rows <- list()
    if (length(cs)) {
        se_lfsr <- fit$single_effect_lfsr
        for (nm in names(cs)) {
            l <- as.integer(sub("^L", "", nm))
            vars <- rownames(Z)[cs[[nm]]]
            lf <- if (is.matrix(se_lfsr)) se_lfsr[l, ] else rep(NA_real_, k)
            pur <- if (!is.null(fit$sets$purity)) fit$sets$purity[nm, ] else NULL
            row <- data.table(cs = nm, n_variants = length(vars), variants = paste(vars, collapse = ";"),
                              lead_variant = vars[which.max(fit$pip[cs[[nm]]])], lead_pip = max(fit$pip[cs[[nm]]]),
                              min_abs_corr = if (!is.null(pur)) pur[["min.abs.corr"]] else NA_real_)
            for (j in seq_len(k)) set(row, j = paste0("lfsr_", tr[j]), value = unname(lf[j]))
            called <- tr[!is.na(lf) & lf < lfsr]
            row[, traits_called := if (length(called)) paste(called, collapse = ",") else "none"]
            rows[[nm]] <- row
        }
    }
    list(cs = rbindlist(rows, fill = TRUE), pip = data.table(snp = rownames(Z), pip = as.numeric(fit$pip)), fit = fit)
}

# rt_region_ld(ld_dir, region_id, v): the region's LD (<ld_dir>/<region_id>.ld.rds, read by ld_prepare /
# ld_for_unit of bin/coloc_match.R: oriented to the reference trait's effect allele) for the aligned variants v
rt_region_ld <- function(ld_dir, region_id, v) {
    f <- file.path(ld_dir, paste0(region_id, ".ld.rds"))
    if (!file.exists(f)) return(list(error = paste0("no LD file ", f)))
    ld <- ld_prepare(readRDS(f), f)
    mg <- data.table(snp = v$snp, chr = v$chr, pos = v$pos, ea = v$ea, oa = v$oa)
    u <- ld_for_unit(mg, ld)
    list(keep = u$keep, LD = u$LD, n_flipped = u$n_flipped, mode = ld$mode)
}

# ============================================================================
# rt_main(opt): the --mode related_traits run of bin/run_colocalization.R
# ============================================================================
# mvsusieR 0.3.0's DESCRIPTION: Imports susieR (>= 0.15.54). The gwas-r env pins susieR 0.14.2 for coloc 5.2.3.
RT_MIN_SUSIER <- "0.15.54"

# Put the related-traits library (bin/install_related_traits_pkgs.sh) first on .libPaths(). A susieR already
# loaded from elsewhere cannot be swapped out within the R session, so an older one loaded before this point
# stops the run rather than letting mvsusieR fail later.
rt_use_rlib <- function(rlib, need_susie) {
    if (nzchar(rlib)) {
        if (!dir.exists(rlib)) stop("--rt_rlib / COLOC_RT_RLIB: ", rlib, " is not a directory", call. = FALSE)
        .libPaths(c(normalizePath(rlib), .libPaths()))
        cat("  R library first on the path: ", normalizePath(rlib), "\n", sep = "")
    }
    if (need_susie && "susieR" %in% loadedNamespaces() && utils::packageVersion("susieR") < RT_MIN_SUSIER)
        stop("susieR ", as.character(utils::packageVersion("susieR")), " was already loaded before --mode related_traits started; ",
             "mvsusieR needs >= ", RT_MIN_SUSIER, " and R cannot swap a loaded package", call. = FALSE)
    invisible(.libPaths())
}

rt_main <- function(opt) {
    method <- opt[["rt_method"]]
    if (!method %in% c("hyprcoloc", "mvsusie", "both")) stop("--rt_method must be hyprcoloc, mvsusie or both (got ", method, ")", call. = FALSE)
    run_h <- method %in% c("hyprcoloc", "both"); run_m <- method %in% c("mvsusie", "both")
    rt_use_rlib(if (!is.null(opt[["rt_rlib"]])) opt[["rt_rlib"]] else Sys.getenv("COLOC_RT_RLIB", ""), run_m)
    # every package the asked-for engines need is checked before any work
    need <- c(if (run_h) "hyprcoloc", if (run_m) c("mvsusieR", "mashr"))
    miss <- need[!vapply(need, requireNamespace, NA, quietly = TRUE)]
    if (length(miss)) stop("--mode related_traits --rt_method ", method, ": package(s) not installed: ", paste(miss, collapse = ", "),
                           " (bin/install_related_traits_pkgs.sh builds them into a library given with --rt_rlib / COLOC_RT_RLIB); ",
                           "nothing is run in their place", call. = FALSE)
    if (run_m && utils::packageVersion("susieR") < RT_MIN_SUSIER)
        stop("mvsusieR needs susieR >= ", RT_MIN_SUSIER, " but susieR ", as.character(utils::packageVersion("susieR")), " was loaded (",
             dirname(getNamespaceInfo("susieR", "path")), "); give the library that holds the newer one with --rt_rlib", call. = FALSE)
    if (!opt[["rt_cox_prior"]] %in% c("logit", "identity")) stop("--rt_cox_prior must be logit or identity", call. = FALSE)
    if (!(opt[["rt_lfsr"]] > 0 && opt[["rt_lfsr"]] < 1)) stop("--rt_lfsr must be strictly between 0 and 1", call. = FALSE)
    if (!(opt[["rt_coverage"]] > 0 && opt[["rt_coverage"]] < 1)) stop("--rt_coverage must be strictly between 0 and 1", call. = FALSE)
    if (is.null(opt[["rt_regions"]]) || !file.exists(opt[["rt_regions"]])) stop("--rt_regions (region_id, chr, start, end) is required and must exist", call. = FALSE)
    if (is.null(opt[["rt_ld_dir"]]) || !dir.exists(opt[["rt_ld_dir"]]))
        stop("--rt_ld_dir is required: a directory of <region_id>.ld.rds, the in-sample LD of THIS stratum's children (bin/calculate_cohort_ld.R --format coloc); ",
             "no reference panel is used for admixed strata", call. = FALSE)
    if (is.null(opt[["rt_trait_cor"]]) && is.null(opt[["rt_null_snps"]]))
        stop("the trait correlation needs --rt_null_snps (LD-pruned variant IDs from this stratum's genotypes, e.g. plink2 --indep-pairwise at r2 < 0.1) ",
             "or a previously estimated --rt_trait_cor; it is never assumed to be the identity", call. = FALSE)
    if (run_m && is.null(opt[["rt_n"]])) stop("--rt_method ", method, ": mvSuSiE needs --rt_n, the number of children in this stratum's analysis (one N for every trait)", call. = FALSE)
    traits <- rt_parse_traits(opt[["rt_traits"]])
    pat <- list()
    if (!is.null(opt[["rt_patterns"]]) && nzchar(opt[["rt_patterns"]]) && opt[["rt_patterns"]] != "none") {
        for (p in trimws(strsplit(opt[["rt_patterns"]], ",", fixed = TRUE)[[1]])) {
            nm <- sub("=.*$", "", p); tt <- strsplit(sub("^[^=]*=", "", p), "+", fixed = TRUE)[[1]]
            if (!grepl("=", p, fixed = TRUE) || length(tt) < 2) stop("--rt_patterns entry '", p, "' is not NAME=TRAIT+TRAIT[+...]", call. = FALSE)
            bad <- setdiff(tt, traits$trait)
            if (length(bad)) stop("--rt_patterns ", nm, ": trait(s) ", paste(bad, collapse = ","), " not in --rt_traits", call. = FALSE)
            pat[[nm]] <- tt
        }
    }
    pre <- opt[["output_prefix"]]
    cat("Related-traits colocalisation (", paste(traits$trait, collapse = ", "), "; engine: ", method, ")\n", sep = "")
    cat("  effect / SE columns: ", opt[["rt_beta_col"]], " / ", opt[["rt_se_col"]], "; z = effect / SE. Cox z enter under the Wald (normal) approximation, ",
        "which no colocalisation method has validated for survival models\n", sep = "")

    tabs <- list(); load_rows <- list()
    for (i in seq_len(nrow(traits))) {
        d <- rt_read_trait(traits$file[i], opt[["rt_beta_col"]], opt[["rt_se_col"]], traits$trait[i])
        tabs[[traits$trait[i]]] <- d
        load_rows[[i]] <- data.table(trait = traits$trait[i], kind = traits$kind[i], file = traits$file[i], n_rows_used = nrow(d),
                                     n_unusable = attr(d, "n_unusable"), n_duplicate_position = attr(d, "n_duplicate"))
    }
    al <- rt_align(tabs)
    align_tab <- rbindlist(load_rows)
    align_tab <- merge(align_tab, al$counts, by = "trait", all.x = TRUE, sort = FALSE)
    align_tab[, n_aligned_in_all := nrow(al$v)]
    fwrite(align_tab, paste0(pre, ".related_alignment.tsv"), sep = "\t")
    cat("  variants in every trait, alleles matched: ", nrow(al$v), " (", al$n_dropped_missing, " of the first trait's dropped: missing or unmatched in another)\n", sep = "")
    if (nrow(al$v) == 0) stop("no variant is in every trait's table with matching alleles", call. = FALSE)
    Z <- al$B / al$S

    # N: one for all traits (mvsusie_rss takes a single N)
    n_note <- ""
    tabN <- apply(al$N, 2, function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
    if (!is.null(opt[["rt_n"]]) && any(!is.na(tabN))) {
        off <- tabN[!is.na(tabN) & tabN != opt[["rt_n"]]]
        if (length(off)) {
            msg <- paste0("the tables' N (", paste(names(off), off, sep = "=", collapse = ", "), ") differ from --rt_n ", opt[["rt_n"]])
            if (!isTRUE(opt[["rt_allow_n_mismatch"]]))
                stop(msg, ": mvSuSiE assumes one N for every trait. Run every trait on the same children (e.g. MRD level on its complete cases) ",
                     "or pass --rt_allow_n_mismatch to go on with --rt_n, the mismatch written in every output row", call. = FALSE)
            n_note <- paste0("N mismatch allowed: ", msg)
            cat("  NOTE: ", n_note, "\n", sep = "")
        }
    }

    # the trait correlation
    if (!is.null(opt[["rt_trait_cor"]])) {
        C <- rt_read_cor(opt[["rt_trait_cor"]], traits$trait)
        cor_src <- paste0("file ", opt[["rt_trait_cor"]]); n_null <- NA_integer_
    } else {
        ids <- unique(trimws(readLines(opt[["rt_null_snps"]])))
        ids <- ids[nzchar(ids)]
        C <- rt_null_cor(Z, ids, opt[["rt_null_z"]], opt[["rt_min_null"]])
        n_null <- attr(C, "n_null"); cor_src <- paste0("null z: |z| < ", opt[["rt_null_z"]], " in every trait, among ", length(ids), " listed pruned variants")
    }
    ctab <- data.table(trait = traits$trait, as.data.table(unclass(C)[traits$trait, traits$trait, drop = FALSE]))
    ctab[, `:=`(n_null = n_null, source = cor_src)]
    fwrite(ctab, paste0(pre, ".related_trait_cor.tsv"), sep = "\t")
    cat("  trait correlation (", cor_src, if (!is.na(n_null)) paste0("; ", n_null, " variants") else "", "):\n", sep = "")
    print(round(unclass(C)[traits$trait, traits$trait], 3))

    regs <- rt_regions(opt[["rt_regions"]])
    h_rows <- list(); m_rows <- list(); p_rows <- list(); skip_rows <- list(); err_rows <- list()
    skip <- function(r, n, why) skip_rows[[length(skip_rows) + 1]] <<- data.table(region_id = r$region_id, chr = r$chr, start = r$start, end = r$end,
                                                                               n_variants = n, reason = why)
    for (k in seq_len(nrow(regs))) {
        r <- regs[k]
        in_r <- which(al$v$chr == r$chr & al$v$pos >= r$start & al$v$pos <= r$end)
        if (length(in_r) < opt[["min_shared_snps"]]) { skip(r, length(in_r), paste0("fewer than --min_shared_snps ", opt[["min_shared_snps"]], " variants in every trait")); next }
        L <- rt_region_ld(opt[["rt_ld_dir"]], r$region_id, al$v[in_r])
        if (!is.null(L$error)) { skip(r, length(in_r), L$error); next }
        idx <- in_r[L$keep]
        if (length(idx) < opt[["min_shared_snps"]]) { skip(r, length(idx), paste0("fewer than --min_shared_snps ", opt[["min_shared_snps"]], " variants with LD")); next }
        snps <- al$v$snp[idx]
        Br <- al$B[idx, , drop = FALSE]; Sr <- al$S[idx, , drop = FALSE]; Zr <- Z[idx, , drop = FALSE]
        rownames(Br) <- rownames(Sr) <- rownames(Zr) <- snps
        Lr <- L$LD[snps, snps, drop = FALSE]
        cat(sprintf("  %s (chr%s:%d-%d): %d variants, LD sign flipped for %d\n", r$region_id, r$chr, r$start, r$end, length(idx), L$n_flipped))
        if (run_h) {
            for (cm in c("estimated", "identity")) {
                res <- tryCatch(rt_hyprcoloc(Br, Sr, Lr, if (cm == "estimated") unclass(C)[traits$trait, traits$trait] else diag(nrow(traits)),
                                             traits$kind, cox_logit = opt[["rt_cox_prior"]] == "logit"),
                                error = function(e) e)
                if (inherits(res, "error")) { err_rows[[length(err_rows) + 1]] <- data.table(region_id = r$region_id, engine = paste0("hyprcoloc/", cm), error = conditionMessage(res)); next }
                res[, `:=`(region_id = r$region_id, trait_cor_model = cm, n_variants = length(idx))]
                h_rows[[length(h_rows) + 1]] <- res
            }
        }
        if (run_m) {
            res <- tryCatch(rt_mvsusie(Zr, Lr, opt[["rt_n"]], unclass(C)[traits$trait, traits$trait], L = opt[["rt_L"]], coverage = opt[["rt_coverage"]],
                                       lfsr = opt[["rt_lfsr"]], extra_patterns = pat), error = function(e) e)
            if (inherits(res, "error")) { err_rows[[length(err_rows) + 1]] <- data.table(region_id = r$region_id, engine = "mvsusie", error = conditionMessage(res)) }
            else {
                cs <- res$cs
                if (nrow(cs) == 0) cs <- data.table(cs = NA_character_, traits_called = "no credible set")
                cs[, `:=`(region_id = r$region_id, n_variants = length(idx), converged = isTRUE(res$fit$converged))]
                m_rows[[length(m_rows) + 1]] <- cs
                p_rows[[length(p_rows) + 1]] <- res$pip[, region_id := r$region_id]
            }
        }
    }
    note_cols <- function(d) { if (nrow(d)) d[, `:=`(z_model = "Wald z = effect/SE; Cox z not validated for colocalisation", n_note = n_note)]; d }
    lead <- function(d, first) if (nrow(d)) setcolorder(d, intersect(first, names(d))) else d
    if (run_h) {
        h <- note_cols(lead(rbindlist(h_rows, fill = TRUE), c("region_id", "trait_cor_model", "n_variants")))
        fwrite(h, paste0(pre, ".related_hyprcoloc.tsv"), sep = "\t")
        cat("  HyPrColoc: ", nrow(h), " row(s) -> ", pre, ".related_hyprcoloc.tsv (trait_cor_model estimated = the null-z correlation with sample.overlap all 1; ",
            "identity = the same run without it, a sensitivity check)\n", sep = "")
    }
    if (run_m) {
        m <- note_cols(lead(rbindlist(m_rows, fill = TRUE), c("region_id", "cs", "traits_called", "n_variants", "converged")))
        if (nrow(m)) m[, lfsr_threshold := opt[["rt_lfsr"]]]
        fwrite(m, paste0(pre, ".related_mvsusie_cs.tsv"), sep = "\t")
        fwrite(rbindlist(p_rows), paste0(pre, ".related_mvsusie_pip.tsv"), sep = "\t")
        cat("  mvSuSiE: ", sum(!is.na(m$cs)), " credible set(s) -> ", pre, ".related_mvsusie_cs.tsv (a trait is called when the set's lfsr in it < ", opt[["rt_lfsr"]],
            "; fine-mapping-based sharing, not a colocalisation posterior)\n", sep = "")
    }
    sk <- rbindlist(skip_rows)
    if (nrow(sk) == 0) sk <- data.table(region_id = character(), chr = character(), start = integer(), end = integer(), n_variants = integer(), reason = character())
    fwrite(sk, paste0(pre, ".related_skipped.tsv"), sep = "\t")
    if (nrow(sk)) cat("  regions not tested: ", nrow(sk), " (", pre, ".related_skipped.tsv)\n", sep = "")
    if (length(err_rows)) {
        er <- rbindlist(err_rows)
        fwrite(er, paste0(pre, ".related_errors.tsv"), sep = "\t")
        stop(nrow(er), " engine run(s) failed (", pre, ".related_errors.tsv); the tables hold only the runs that completed", call. = FALSE)
    }
    invisible(TRUE)
}
