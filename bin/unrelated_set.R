#!/usr/bin/env Rscript
# ============================================================================
# unrelated_set.R: one cohort-wide unrelated set for the survival traits (decision GW-11, 30 Nov 2026)
# ============================================================================
# Why. The primary survival analysis is a standard Cox model, which assumes the people are independent.
# With few relatives, leaving one of each related pair out costs little power and makes the saddlepoint
# correction and the joint-test refit valid (both assume unrelated people: docs/methods/SPA_CORRECTION.md).
# The Cox frailty model on everyone (coxme, the GRM) is kept as the sensitivity analysis
# (SURVIVAL_RELATEDNESS=frailty, ARM=survival_frailty).
#
# The rule. Deterministic, and it never reads an outcome or any phenotype column:
#   1. Candidates: every sample of the kinship matrix (the .fam IIDs), less the duplicates / MZ twins the
#      structure step already removed (--exclude, results/pcair/cohort.removed_duplicates.tsv; CP-13).
#   2. Two people are related when their kinship (PC-Relate, scaleKin = 1) is ABOVE --thresh: 0.0884
#      (= 2^(-7/2), between 2nd and 3rd degree) removes 2nd-degree or closer pairs; 0.0442 (= 2^(-9/2))
#      would also remove 3rd-degree pairs.
#   3. Repeatedly remove the person with the most relatives above the threshold still in the set. A tie
#      goes to the lower sample call rate (from the bundle's .bed, --call_rate_bed, as the duplicate rule
#      does); equal or unavailable call rates: the later ID in byte (C-locale) order is removed. Stop when
#      no pair above the threshold is left.
# One set for the whole cohort, built once per launch before any survival fit; every stratum's survival
# GWAS keeps only its members (bin/tractor_genesis_adapter.R --unrelated_keep), so a related pair split
# across two strata is handled too.
#
# Sourced (the functions; base R only) by tractor_genesis_adapter.R, which re-checks what it analyses
# with check_unrelated(). Run (slurm/submit_unrelated_set.sh, step 1a of the launcher) as
#   Rscript bin/unrelated_set.R --kinship results/pcair/cohort.pcrelate.kinship.rds \
#       --exclude results/pcair/cohort.removed_duplicates.tsv --thresh 0.0884 --warn_share 0.05 \
#       [--strata_file <bundle>/ancestry/strata.tsv] [--call_rate_bed <bundle>/genotypes/cohort.hardcall.maf01] \
#       --out_prefix results/relatedness/unrelated
# it writes
#   <out_prefix>.kept.txt      the kept sample IDs, one per line, byte order
#   <out_prefix>.removed.tsv   '##' lines (threshold, rule, pairs by degree), then one row per removed sample:
#                              step iid stratum n_relatives relatives kinship call_rate rule (the relatives
#                              still in the set, with their kinships, that made it go)
#   <out_prefix>.counts.tsv    per stratum and for the cohort: candidates, removed, kept, share removed
#   $GWAS_RUN_DIR/relatedness.tsv   the counts, with the threshold and any warning, for the run record
# and files (bin/qc_assert.R) the verdict unrelated_set: PASS when the kept list, read back from disk, holds
# no pair above the threshold; FAIL when it does, or is missing or empty, or the inputs are refused (exit
# 2). One sample-accounting row per stratum and one for the cohort (step unrelated_set). When more than
# --warn_share of the cohort is removed, a loud WARNING in the log, the verdict's message and the run
# record: the relatives are not few, and the frailty analysis should be considered as primary (the
# condition of the decision).
#   Rscript bin/unrelated_set.R --check <kept.txt> --kinship K.rds --thresh T
# re-checks an existing kept list only (the same verdict; exit 1 on FAIL).
# ============================================================================

UNRELATED_KIN_THRESH <- 0.0884          # 2^(-7/2): above it, 2nd degree or closer (the SURVIVAL_KIN_THRESH default)

# Degree boundaries of a kinship coefficient (Manichaikul et al. 2010), as in genesis_pcair_pcrelate.R
KIN_DEGREE_BOUNDS <- c(dup_or_MZ = 2^(-3/2), `1st` = 2^(-5/2), `2nd` = 2^(-7/2), `3rd` = 2^(-9/2))

# kin_degree_label(t): what a threshold removes, in words ("2nd degree or closer" for 0.0884)
kin_degree_label <- function(t) {
    hit <- which(abs(KIN_DEGREE_BOUNDS - t) < 1e-3)
    if (!length(hit)) return(sprintf("kinship above %s", format(t)))
    switch(names(KIN_DEGREE_BOUNDS)[hit[1]], dup_or_MZ = "duplicates / MZ twins only", `1st` = "1st degree or closer",
           `2nd` = "2nd degree or closer", `3rd` = "3rd degree or closer")
}

# as_kinship(k, what): the kinship as a plain numeric matrix with matching, unique dimnames; stops naming
# what is wrong (no names, asymmetric, missing values, or the GRM's scale instead of the kinship's)
as_kinship <- function(k, what = "the kinship matrix") {
    if (!is.matrix(k) && !inherits(k, "Matrix")) stop(what, " holds a ", class(k)[1], ", not a matrix", call. = FALSE)
    k <- as.matrix(k); storage.mode(k) <- "double"
    ids <- rownames(k)
    if (is.null(ids) || !identical(ids, colnames(k))) stop(what, ": row and column names must be the same sample IDs", call. = FALSE)
    if (anyDuplicated(ids)) stop(what, ": sample ", ids[anyDuplicated(ids)], " appears twice", call. = FALSE)
    if (anyNA(k)) stop(what, ": ", sum(is.na(k)), " missing value(s): relatedness unknown for those pairs", call. = FALSE)
    if (max(abs(k - t(k))) > 1e-8) stop(what, " is not symmetric", call. = FALSE)
    d <- stats::median(diag(k))
    if (d > 0.75) stop(what, ": median diagonal ", signif(d, 3), " looks like the GRM (2 x kinship, diagonal ~1), not the ",
                       "kinship (scaleKin = 1, diagonal ~0.5) the threshold is on (results/pcair/cohort.pcrelate.kinship.rds)", call. = FALSE)
    k
}

# related_pairs(kin, thresh, ids): the pairs among ids with kinship > thresh: data.frame(a, b, kinship), a < b
# in byte order, sorted. ids not in kin are an error (check_unrelated reports them first).
related_pairs <- function(kin, thresh, ids = rownames(kin)) {
    ids <- sort(unique(ids), method = "radix")
    k <- kin[ids, ids, drop = FALSE]
    hit <- which(k > thresh & upper.tri(k), arr.ind = TRUE)
    out <- data.frame(a = ids[hit[, 1]], b = ids[hit[, 2]], kinship = k[hit], stringsAsFactors = FALSE)
    out[order(out$a, out$b, method = "radix"), , drop = FALSE]
}

# pairs_by_degree(kin, ids): pairs among ids in each degree band, closest first, down to 3rd degree
pairs_by_degree <- function(kin, ids = rownames(kin)) {
    p <- related_pairs(kin, KIN_DEGREE_BOUNDS[["3rd"]], ids)$kinship
    b <- KIN_DEGREE_BOUNDS
    c(dup_or_MZ = sum(p > b[["dup_or_MZ"]]), `1st` = sum(p > b[["1st"]] & p <= b[["dup_or_MZ"]]),
      `2nd` = sum(p > b[["2nd"]] & p <= b[["1st"]]), `3rd` = sum(p > b[["3rd"]] & p <= b[["2nd"]]))
}

# select_unrelated(kin, thresh, call_rate, candidates): the greedy rule above.
#   kin         kinship matrix (as_kinship), dimnames the sample IDs
#   call_rate   named numeric (sample -> call rate) for the tie-break, or NULL (then the ID order alone)
#   candidates  the samples to choose from (default: every sample of kin)
# Returns list(kept = sorted IDs, removed = data.frame(step, iid, n_relatives, relatives, kinship, call_rate,
# rule), n_pairs = pairs above thresh among the candidates). The result does not depend on the order of the
# matrix rows, and nothing but the kinship and the call rates enters it.
select_unrelated <- function(kin, thresh = UNRELATED_KIN_THRESH, call_rate = NULL, candidates = NULL) {
    ids <- rownames(kin)
    if (!is.null(candidates)) {
        miss <- setdiff(candidates, ids)
        if (length(miss)) stop("select_unrelated: ", length(miss), " candidate(s) not in the kinship matrix, e.g. ", miss[1], call. = FALSE)
        ids <- candidates
    }
    ids <- sort(unique(ids), method = "radix")
    pr <- related_pairs(kin, thresh, ids)
    removed <- data.frame(step = integer(), iid = character(), n_relatives = integer(), relatives = character(),
                          kinship = character(), call_rate = numeric(), rule = character(), stringsAsFactors = FALSE)
    if (nrow(pr) == 0) return(list(kept = ids, removed = removed, n_pairs = 0L))
    nbr <- split(c(pr$b, pr$a), c(pr$a, pr$b))                       # each involved person's relatives ...
    nkv <- split(c(pr$kinship, pr$kinship), c(pr$a, pr$b))           # ... and the kinship with each
    involved <- sort(names(nbr), method = "radix")
    alive <- setNames(rep(TRUE, length(involved)), involved)
    cr <- setNames(rep(NA_real_, length(involved)), involved)
    if (!is.null(call_rate)) { kn <- intersect(names(call_rate), involved); cr[kn] <- as.numeric(call_rate[kn]) }
    fmt_cr <- function(x) ifelse(is.na(x), "NA", sprintf("%.4f", x))
    t_s <- format(thresh)
    step <- 0L
    repeat {
        live <- involved[alive[involved]]
        deg <- vapply(live, function(i) sum(alive[nbr[[i]]]), 0L)
        if (!length(deg) || max(deg) == 0L) break
        top <- live[deg == max(deg)]                                  # byte order (involved is sorted)
        if (length(top) == 1L) {
            out <- top
            why <- sprintf("the most relatives above %s still in the set (%d)", t_s, max(deg))
        } else {
            crt <- cr[top]
            if (!anyNA(crt) && length(unique(crt)) > 1L) {
                low <- top[crt == min(crt)]                           # the lowest call rate goes ...
                out <- low[length(low)]                               # ... the later ID among equals
                why <- if (length(low) == 1L) sprintf("the lowest call rate goes (%s; the others %s)", fmt_cr(cr[[out]]),
                                                      paste(fmt_cr(sort(unique(crt[top != out]))), collapse = ", "))
                       else sprintf("the lowest call rate (%s, shared with %s): the later ID (byte order) goes", fmt_cr(cr[[out]]),
                                    paste(setdiff(low, out), collapse = ", "))
            } else {
                out <- top[length(top)]
                why <- if (anyNA(crt)) "call rate not available: the later ID (byte order) goes"
                       else sprintf("equal call rate (%s): the later ID (byte order) goes", fmt_cr(crt[[1]]))
            }
            o <- setdiff(top, out)
            why <- sprintf("tied at %d relative(s) above %s still in the set with %s%s; %s", max(deg), t_s, paste(utils::head(o, 3), collapse = ", "),
                           if (length(o) > 3) sprintf(" and %d more", length(o) - 3) else "", why)
        }
        rel <- nbr[[out]]; kv <- nkv[[out]]
        on <- alive[rel]; rel <- rel[on]; kv <- kv[on]
        o <- order(rel, method = "radix"); rel <- rel[o]; kv <- kv[o]
        step <- step + 1L
        removed[step, ] <- list(step, out, length(rel), paste(rel, collapse = ","), paste(sprintf("%.4f", kv), collapse = ","),
                                cr[[out]], why)
        alive[[out]] <- FALSE
    }
    list(kept = setdiff(ids, removed$iid), removed = removed, n_pairs = nrow(pr))
}

# read_kept(file): the sample IDs of a kept list (one per line; blank and '#' lines skipped); stops when the
# file is missing or lists nobody
read_kept <- function(file) {
    if (is.null(file) || !nzchar(file) || !file.exists(file)) stop("the unrelated set ", file %||% "(none given)", " is missing", call. = FALSE)
    x <- trimws(readLines(file, warn = FALSE))
    x <- unique(x[nzchar(x) & !startsWith(x, "#")])
    if (!length(x)) stop("the unrelated set ", file, " is empty", call. = FALSE)
    x
}

# check_unrelated(kin, ids, thresh): list(ok, message): FAIL (ok = FALSE) when an id is not in the kinship,
# or a pair among ids is above thresh (up to three named, with their kinship)
check_unrelated <- function(kin, ids, thresh) {
    off <- setdiff(ids, rownames(kin))
    if (length(off)) return(list(ok = FALSE, message = sprintf("%d sample(s) not in the kinship matrix, e.g. %s", length(off), paste(utils::head(off, 3), collapse = ", "))))
    pr <- related_pairs(kin, thresh, ids)
    if (nrow(pr) == 0) return(list(ok = TRUE, message = sprintf("no pair among the %d above %s", length(unique(ids)), format(thresh))))
    ex <- utils::head(pr[order(-pr$kinship, pr$a, pr$b, method = "radix"), ], 3)
    list(ok = FALSE, message = sprintf("%d pair(s) among the %d above %s, e.g. %s", nrow(pr), length(unique(ids)), format(thresh),
                                       paste(sprintf("%s-%s (%.4f)", ex$a, ex$b, ex$kinship), collapse = ", ")))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# --- command line -----------------------------------------------------------------------------
if (any(grepl("^--file=.*unrelated_set\\.R$", commandArgs(FALSE)))) {
    suppressPackageStartupMessages({ library(optparse); library(data.table) })
    local({
        f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
        d <- dirname(normalizePath(f[1]))
        for (s in c("qc_assert.R", "duplicates.R", "sumstats_io.R")) source(file.path(d, s), local = globalenv())
    })
    opt <- parse_args(OptionParser(option_list = list(
        make_option("--kinship", type = "character", default = NULL,
                    help = "PC-Relate kinship matrix, scaleKin = 1 (results/pcair/cohort.pcrelate.kinship.rds), dimnames = the .fam IIDs"),
        make_option("--thresh", type = "double", default = UNRELATED_KIN_THRESH,
                    help = "a pair above this kinship is related: 0.0884 = 2nd degree or closer; 0.0442 = 3rd degree or closer [default: 0.0884]"),
        make_option("--warn_share", type = "double", default = 0.05,
                    help = "WARN when more than this share of the cohort is removed: the relatives are not few [default: 0.05]"),
        make_option("--exclude", type = "character", default = NULL,
                    help = "samples left out of the candidates: step 0's cohort.removed_duplicates.tsv (its removed_iid column)"),
        make_option("--strata_file", type = "character", default = NULL, help = "sample_id<TAB>stratum (the bundle's ancestry/strata.tsv), for the counts per stratum"),
        make_option("--call_rate_bed", type = "character", default = NULL,
                    help = "PLINK prefix whose .bed gives the call rates of the tie-break (the bundle's genotypes/cohort.hardcall.maf01)"),
        make_option("--out_prefix", type = "character", default = NULL, help = "writes <prefix>.kept.txt, .removed.tsv, .counts.tsv"),
        make_option("--check", type = "character", default = NULL,
                    help = "only re-check this kept list against --kinship at --thresh (the verdict unrelated_set; exit 1 on FAIL)")
    )))
    pct <- function(x) sprintf("%.1f %%", 100 * x)
    refuse <- function(...) {
        msg <- paste0(...)
        qc_assert("unrelated_set", FALSE, message = paste("refused:", msg))
        cat("REFUSED:", msg, "\n", file = stderr()); quit(save = "no", status = 2)
    }
    if (is.null(opt$kinship)) refuse("--kinship is required (results/pcair/cohort.pcrelate.kinship.rds, from step 0)")
    if (!is.finite(opt$thresh) || opt$thresh <= 0) refuse("--thresh must be a number > 0")
    if (!is.finite(opt$warn_share) || opt$warn_share <= 0) refuse("--warn_share must be a number > 0")
    if (!file.exists(opt$kinship)) refuse("--kinship ", opt$kinship, " does not exist (step 0 links the bundle's PC-Relate kinship there)")
    kin <- tryCatch(as_kinship(readRDS(opt$kinship), basename(opt$kinship)), error = function(e) refuse(conditionMessage(e)))
    t_s <- format(opt$thresh); deg_s <- kin_degree_label(opt$thresh)
    cat(sprintf("Kinship: %s (%d samples); related = kinship > %s (%s)\n", opt$kinship, nrow(kin), t_s, deg_s))

    # --check: an existing kept list, re-checked
    if (!is.null(opt$check)) {
        kept <- tryCatch(read_kept(opt$check), error = function(e) NULL)
        res <- if (is.null(kept)) list(ok = FALSE, message = paste(opt$check, "is missing or empty")) else check_unrelated(kin, kept, opt$thresh)
        qc_assert("unrelated_set", res$ok, n = length(kept), message = sprintf("%s re-checked at kinship > %s (%s): %s", basename(opt$check), t_s, deg_s, res$message))
        quit(save = "no", status = if (res$ok) 0 else 1)
    }
    if (is.null(opt$out_prefix)) refuse("--out_prefix is required")

    # 1. candidates: the kinship's samples, less step 0's duplicates / MZ twins
    cand <- rownames(kin)
    if (!is.null(opt$exclude)) {
        if (!file.exists(opt$exclude)) refuse("--exclude ", opt$exclude, " does not exist (step 0 writes cohort.removed_duplicates.tsv, header-only when none)")
        dx <- fread(opt$exclude, colClasses = "character")
        if (!"removed_iid" %in% names(dx)) refuse(opt$exclude, " has no removed_iid column (kept_iid removed_iid kinship reason)")
        cand <- setdiff(cand, dx$removed_iid)
        cat(sprintf("Candidates: %d (%d duplicate / MZ sample(s) removed by step 0 left out, %s)\n", length(cand), length(rownames(kin)) - length(cand), basename(opt$exclude)))
    }
    if (!length(cand)) refuse("no candidate sample left")
    strata <- NULL
    if (!is.null(opt$strata_file)) {
        if (!file.exists(opt$strata_file)) refuse("--strata_file ", opt$strata_file, " does not exist")
        strata <- fread(opt$strata_file, colClasses = "character")
        if (!all(c("sample_id", "stratum") %in% names(strata))) refuse(opt$strata_file, " needs columns sample_id and stratum")
    }
    by_deg <- pairs_by_degree(kin, cand)
    deg_txt <- paste(sprintf("%s:%d", names(by_deg), by_deg), collapse = ",")
    cat("Pairs among the candidates by degree (kinship bands of Manichaikul et al. 2010):", deg_txt, "\n")

    # 2-3. the greedy rule; call rates (tie-break) from the .bed for the samples in a pair above the threshold
    pr <- related_pairs(kin, opt$thresh, cand)
    involved <- sort(unique(c(pr$a, pr$b)), method = "radix")
    cr <- NULL; cr_src <- "none: no pair above the threshold, no tie to break"
    if (length(involved)) {
        cr_src <- "not available: ties broken by the ID order alone"
        if (!is.null(opt$call_rate_bed)) {
            cr <- tryCatch(bed_call_rate(opt$call_rate_bed, involved), error = function(e) { cat("  call rate not available:", conditionMessage(e), "\n"); NULL })
            if (!is.null(cr)) cr_src <- sprintf("%s.bed (up to 50,000 variants in 10 blocks, as the duplicate rule)", basename(opt$call_rate_bed))
        }
    }
    cat("Call rates for the tie-break:", cr_src, "\n")
    sel <- select_unrelated(kin, opt$thresh, cr, cand)
    rule <- sprintf("of each pair with kinship > %s (%s): repeatedly the person with the most relatives above it still in the set is removed; ties: the lower call rate, then the later ID (byte order); the outcome and the phenotypes are never read", t_s, deg_s)

    # 4. outputs
    dir.create(dirname(opt$out_prefix), recursive = TRUE, showWarnings = FALSE)
    stratum_of <- function(ids) if (is.null(strata)) rep(NA_character_, length(ids)) else strata$stratum[match(ids, strata$sample_id)]
    kept_file <- paste0(opt$out_prefix, ".kept.txt")
    writeLines(sel$kept, kept_file)
    rem <- as.data.table(sel$removed)
    rem[, `:=`(stratum = fifelse(is.na(stratum_of(iid)), "NA", stratum_of(iid)), call_rate = fifelse(is.na(call_rate), "NA", sprintf("%.4f", call_rate)))]
    setcolorder(rem, c("step", "iid", "stratum"))
    removed_file <- paste0(opt$out_prefix, ".removed.tsv")
    fwrite_sumstats(rem, removed_file, c(table = "samples removed from the survival analyses as relatives (decision GW-11)", threshold = t_s,
                                         removes = deg_s, rule = rule, kinship = opt$kinship, call_rate = cr_src,
                                         pairs_by_degree = deg_txt, n_candidates = length(cand), n_removed = nrow(rem), n_kept = length(sel$kept)))
    groups <- if (is.null(strata)) character() else sort(unique(stratum_of(cand)[!is.na(stratum_of(cand))]), method = "radix")
    count_row <- function(label, ids) {
        n_c <- length(ids); n_r <- sum(rem$iid %in% ids)
        data.table(stratum = label, n_candidates = n_c, n_removed = n_r, n_kept = n_c - n_r, share_removed = if (n_c) round(n_r / n_c, 4) else NA_real_)
    }
    counts <- rbindlist(c(lapply(groups, function(s) count_row(s, cand[stratum_of(cand) %in% s])),
                          if (!is.null(strata) && anyNA(stratum_of(cand))) list(count_row("none", cand[is.na(stratum_of(cand))])),
                          list(count_row("cohort", cand))))
    share <- counts[stratum == "cohort", share_removed]
    warn <- if (share > opt$warn_share)
        sprintf("relatives are not few: %d of %d samples (%s) removed at kinship > %s, more than SURVIVAL_REMOVED_WARN_SHARE = %s (%s). Decision GW-11 took the Cox model on unrelated people as the primary analysis only if PC-Relate shows few relatives: consider the frailty analysis (SURVIVAL_RELATEDNESS=frailty, ARM=survival_frailty) as primary",
                nrow(rem), length(cand), pct(share), t_s, format(opt$warn_share), pct(opt$warn_share)) else NULL
    meta <- c(relatedness = "unrelated (the cohort-wide unrelated set of the survival traits)", threshold = t_s, removes = deg_s,
              warn_share = format(opt$warn_share), pairs_by_degree = deg_txt, kept = kept_file, removed = removed_file,
              if (!is.null(warn)) c(warning = warn))
    counts_file <- paste0(opt$out_prefix, ".counts.tsv")
    fwrite_sumstats(counts, counts_file, meta)
    run_dir <- Sys.getenv("GWAS_RUN_DIR")
    if (nzchar(run_dir) && dir.exists(run_dir)) fwrite_sumstats(counts, file.path(run_dir, "relatedness.tsv"), meta)
    for (i in seq_len(nrow(counts)))
        qc_account("unrelated_set", counts$n_candidates[i], counts$n_kept[i], stratum = counts$stratum[i],
                   reason = sprintf("survival traits: one of each pair with kinship > %s (%s) removed, cohort-wide (%s)", t_s, deg_s, basename(kept_file)))

    # 5. the verdict: the kept list, read back from disk, holds no pair above the threshold
    back <- tryCatch(read_kept(kept_file), error = function(e) NULL)
    res <- if (is.null(back)) list(ok = FALSE, message = paste(basename(kept_file), "is missing or empty after writing")) else check_unrelated(kin, back, opt$thresh)
    qc_assert("unrelated_set", res$ok, n = length(back),
              message = sprintf("kinship > %s (%s): %d of %d candidates removed (%s), %d kept; %s read back: %s%s", t_s, deg_s, nrow(rem), length(cand),
                                pct(share), length(sel$kept), basename(kept_file), res$message, if (is.null(warn)) "" else paste0("; WARNING: ", warn)))
    cat(sprintf("\nUnrelated set: %d of %d candidates kept, %d removed (%s) -> %s\n", length(sel$kept), length(cand), nrow(rem), pct(share), kept_file))
    print(counts)
    if (nrow(rem)) { cat("\nRemoved (", removed_file, "):\n", sep = ""); print(utils::head(rem[, .(step, iid, stratum, n_relatives, relatives, kinship)], 20)) }
    if (!is.null(warn)) {
        bar <- strrep("!", 100)
        cat("\n", bar, "\nWARNING: ", warn, "\n", bar, "\n", sep = "")
        message("WARNING: ", warn)
    }
    if (!res$ok) { cat("ERROR: the unrelated set failed its check:", res$message, "\n", file = stderr()); quit(save = "no", status = 1) }
    cat("Done.\n")
}
