#!/usr/bin/env Rscript
# ============================================================================
# unrelated_set.R: the survival traits' unrelated set, chosen within each analysis, and the model it implies
# ============================================================================
# Why (decision GW-11, 30 Nov 2026). A standard Cox model assumes the people are independent. With few
# relatives, leaving one of each related pair out costs little power and makes the saddlepoint correction and
# the joint-test refit valid (both assume unrelated people: docs/methods/SPA_CORRECTION.md). With many, the Cox
# frailty model on everyone (coxme, the GRM) is the better primary analysis.
#
# Decisions of 1 Dec 2026 built here:
#   RL-1  the set is chosen among the people of EACH ANALYSIS: each ancestry stratum of a launch (within its
#         SAMPLE_SUBSET, without the heterozygosity outliers it leaves out), and POOLED (everyone the launch
#         analyses). Nobody is dropped for a relative who is not in that analysis. Kinship cutoff 0.0884 (RL-2).
#   tie   after "the most relatives still in the set" and "the lower call rate", a tie is broken by a SEEDED
#         RANDOM PICK (SURVIVAL_TIE_SEED, default 20261201), not by the ID: IDs are formatted differently across
#         the studies, and later IDs may have shorter follow-up, which could bias who is kept.
#   auto  SURVIVAL_RELATEDNESS=auto: per analysis, the primary survival model is Cox (coxph) on the unrelated
#         set when at most SURVIVAL_REMOVED_WARN_SHARE (0.05) of its candidates leave it, else the Cox frailty
#         model (coxme) on everyone with the GRM. unrelated / frailty stay as explicit choices.
# Decided 2 Dec 2026 (the owner): the binary traits follow the same rule with the same sets (BINARY_RELATEDNESS):
#   auto = per analysis, logistic regression (the GENESIS null without the GRM) on the unrelated set when at most the
#   same share leaves it, else the GENESIS logistic mixed model with the GRM on everyone; unrelated / grm explicit.
#   --binary_mode writes that decision beside the survival one (binary_primary, binary_reason); --mode none when no
#   survival trait reads the set (SURVIVAL_RELATEDNESS frailty or spagrm, or no survival trait in the launch).
#
# The rule. It never reads an outcome or any phenotype column; the only phenotype column it may read is the
# SAMPLE_SUBSET column, which says who is in the analysis at all.
#   1. Candidates of an analysis: the kinship matrix's samples (the .fam IIDs), less step 0's duplicates / MZ
#      twins (--exclude), less the heterozygosity outliers when they are left out (--het_exclude outliers),
#      within SAMPLE_SUBSET (--sample_subset, read from --phenotype: its ID column and the subset column only),
#      within --members when given, and, for a stratum, its members in --strata_file (POOLED: all of them).
#   2. Two people are related when their kinship (PC-Relate, scaleKin = 1) is ABOVE --thresh: 0.0884
#      (= 2^(-7/2), between 2nd and 3rd degree) removes 2nd-degree or closer pairs; 0.0442 (= 2^(-9/2)) would
#      also remove 3rd-degree pairs.
#   3. Repeatedly remove the person with the most relatives above the threshold still in the set. A tie goes to
#      the lower sample call rate (from the bundle's .bed, --call_rate_bed, as the duplicate rule does); a tie
#      left (equal or unavailable call rates) is broken by the seeded random pick: every sample of the kinship
#      matrix gets one uniform draw, drawn once with --seed over the samples in byte order (the same person
#      has the same draw in every analysis), and the tied person with the lowest draw is removed. Stop when no
#      pair above the threshold is left.
#   4. The primary model of each analysis (--mode): auto = unrelated when the share removed (removed /
#      candidates) is at most --warn_share, frailty above it; unrelated = unrelated whatever the share (a
#      WARNING above --warn_share: the relatives are not few); none = no survival decision (primary "none").
#      For the binary traits (--binary_mode, 2 Dec 2026) the same with grm in place of frailty.
#
# Sourced (the functions; base R only) by tractor_genesis_adapter.R, run_gxg_interaction.R and
# calculate_prs_admixed.R, which read the decision of their analysis (read_relatedness_decision) and re-check
# what they analyse (check_unrelated). Run (slurm/submit_unrelated_set.sh, step 1a of the launcher; the
# Nextflow UNRELATED_SET process) as
#   Rscript bin/unrelated_set.R --kinship results/pcair/cohort.pcrelate.kinship.rds \
#       --exclude results/pcair/cohort.removed_duplicates.tsv --thresh 0.0884 --warn_share 0.05 --seed 20261201 \
#       --mode auto --strata_file <bundle>/ancestry/strata.tsv --analyses EUR,AFR,AMR,MIX,POOLED \
#       [--phenotype <phenotype file> --sample_subset study_group=REDIAL] [--het_flags <bundle>/qc/heterozygosity_flags.tsv \
#       --het_exclude outliers] [--members <file of IDs>] [--call_rate_bed <bundle>/genotypes/cohort.hardcall.maf01] \
#       --out_prefix results/relatedness/unrelated
# it writes
#   <out_prefix>.<analysis>.kept.txt  one per analysis: a '#' line saying what it is, then the kept IDs, byte order
#   <out_prefix>.removed.tsv  '##' lines (threshold, rule, seed), then one row per removed sample and analysis:
#                             analysis step iid stratum n_relatives relatives kinship call_rate draw rule (the
#                             relatives still in the set, with their kinships, that made it go; draw: the seeded
#                             draw when the random pick decided)
#   <out_prefix>.counts.tsv   the decision table, one row per analysis: analysis n_candidates n_removed n_kept
#                             share_removed primary kept_file reason binary_primary binary_reason; '##' lines: the
#                             mode, binary_mode, threshold, seed, share, subset, heterozygosity outliers, pairs by
#                             degree, related pairs split across strata
#   $GWAS_RUN_DIR/relatedness.tsv   the same table, for the run record
# and files (bin/qc_assert.R) the verdict unrelated_set: PASS when every kept list, read back from disk, holds no
# pair above the threshold; FAIL when one does, or is missing, or the inputs are refused (exit 2). One
# sample-accounting row per analysis (step unrelated_set).
#   Rscript bin/unrelated_set.R --check <kept.txt> --kinship K.rds --thresh T
# re-checks an existing kept list only (the same verdict; exit 1 on FAIL).
# ============================================================================

UNRELATED_KIN_THRESH <- 0.0884          # 2^(-7/2): above it, 2nd degree or closer (the SURVIVAL_KIN_THRESH default)
UNRELATED_SEED_DEFAULT <- 20261201L     # the SURVIVAL_TIE_SEED default (decided 1 Dec 2026: a fixed default)
UNRELATED_WARN_SHARE <- 0.05            # the SURVIVAL_REMOVED_WARN_SHARE default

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

# tie_draws(ids, seed): one uniform draw per sample, drawn once with the seed (Mersenne-Twister, R's default
# generator, named explicitly) over the samples in byte order. Called with every sample of the kinship
# matrix, so a person's draw does not depend on which analysis is being chosen. The caller's random-number
# state is left as it was.
tie_draws <- function(ids, seed = UNRELATED_SEED_DEFAULT) {
    ids <- sort(unique(ids), method = "radix")
    env <- globalenv()
    old_kind <- RNGkind()
    had_seed <- exists(".Random.seed", envir = env, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = env, inherits = FALSE)
    on.exit({
        suppressWarnings(RNGkind(old_kind[1], old_kind[2], old_kind[3]))
        if (had_seed) assign(".Random.seed", old_seed, envir = env)
        else if (exists(".Random.seed", envir = env, inherits = FALSE)) rm(".Random.seed", envir = env)
    })
    set.seed(as.integer(seed), kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    setNames(stats::runif(length(ids)), ids)
}

# select_unrelated(kin, thresh, call_rate, candidates, seed): the greedy rule above.
#   kin         kinship matrix (as_kinship), dimnames the sample IDs
#   call_rate   named numeric (sample -> call rate) for the first tie-break, or NULL (then the seeded pick alone)
#   candidates  the samples to choose from (default: every sample of kin)
#   seed        the seed of the random pick that breaks the ties left after the call rate
# Returns list(kept = sorted IDs, removed = data.frame(step, iid, n_relatives, relatives, kinship, call_rate,
# draw, rule), n_pairs = pairs above thresh among the candidates, seed). The result does not depend on the order
# of the matrix rows; nothing but the kinship, the call rates and the seed enters it (no outcome, no phenotype,
# and the ID only to line the draws up with the samples).
select_unrelated <- function(kin, thresh = UNRELATED_KIN_THRESH, call_rate = NULL, candidates = NULL, seed = UNRELATED_SEED_DEFAULT) {
    ids_all <- rownames(kin)
    ids <- ids_all
    if (!is.null(candidates)) {
        miss <- setdiff(candidates, ids_all)
        if (length(miss)) stop("select_unrelated: ", length(miss), " candidate(s) not in the kinship matrix, e.g. ", miss[1], call. = FALSE)
        ids <- candidates
    }
    ids <- sort(unique(ids), method = "radix")
    pr <- related_pairs(kin, thresh, ids)
    removed <- data.frame(step = integer(), iid = character(), n_relatives = integer(), relatives = character(),
                          kinship = character(), call_rate = numeric(), draw = numeric(), rule = character(), stringsAsFactors = FALSE)
    if (nrow(pr) == 0) return(list(kept = ids, removed = removed, n_pairs = 0L, seed = seed))
    draws <- tie_draws(ids_all, seed)                                  # every sample of the matrix, so a draw is the person's
    nbr <- split(c(pr$b, pr$a), c(pr$a, pr$b))                       # each involved person's relatives ...
    nkv <- split(c(pr$kinship, pr$kinship), c(pr$a, pr$b))           # ... and the kinship with each
    involved <- sort(names(nbr), method = "radix")
    alive <- setNames(rep(TRUE, length(involved)), involved)
    cr <- setNames(rep(NA_real_, length(involved)), involved)
    if (!is.null(call_rate)) { kn <- intersect(names(call_rate), involved); cr[kn] <- as.numeric(call_rate[kn]) }
    fmt_cr <- function(x) ifelse(is.na(x), "NA", sprintf("%.4f", x))
    fmt_draws <- function(who) { o <- who[order(draws[who])]
        paste0(paste(sprintf("%s %.4f", utils::head(o, 4), draws[utils::head(o, 4)]), collapse = ", "), if (length(o) > 4) sprintf(" and %d more", length(o) - 4) else "") }
    pick <- function(who) who[which.min(draws[who])]                  # the seeded random pick: the lowest draw goes
    t_s <- format(thresh)
    step <- 0L
    repeat {
        live <- involved[alive[involved]]
        deg <- vapply(live, function(i) sum(alive[nbr[[i]]]), 0L)
        if (!length(deg) || max(deg) == 0L) break
        top <- live[deg == max(deg)]
        drew <- NA_real_
        if (length(top) == 1L) {
            out <- top
            why <- sprintf("the most relatives above %s still in the set (%d)", t_s, max(deg))
        } else {
            crt <- cr[top]
            if (!anyNA(crt) && length(unique(crt)) > 1L) {
                low <- top[crt == min(crt)]                           # the lowest call rate goes ...
                if (length(low) == 1L) {
                    out <- low
                    why <- sprintf("the lowest call rate goes (%s; the others %s)", fmt_cr(cr[[out]]),
                                   paste(fmt_cr(sort(unique(crt[top != out]))), collapse = ", "))
                } else {                                              # ... among equals, the seeded random pick
                    out <- pick(low); drew <- draws[[out]]
                    why <- sprintf("the lowest call rate (%s) is shared: the seeded random pick (seed %s) removes the lowest draw (%s)",
                                   fmt_cr(cr[[out]]), format(seed), fmt_draws(low))
                }
            } else {
                out <- pick(top); drew <- draws[[out]]
                why <- sprintf("%s: the seeded random pick (seed %s) removes the lowest draw (%s)",
                               if (anyNA(crt)) "call rate not available" else sprintf("equal call rate (%s)", fmt_cr(crt[[1]])),
                               format(seed), fmt_draws(top))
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
                                cr[[out]], drew, why)
        alive[[out]] <- FALSE
    }
    list(kept = setdiff(ids, removed$iid), removed = removed, n_pairs = nrow(pr), seed = seed)
}

# relatedness_primary(n_removed, n_candidates, warn_share, mode): the primary survival model of an analysis.
# auto: "unrelated" when the share removed is at most warn_share (5 % of 100 is still unrelated), "frailty"
# above it; unrelated: "unrelated" whatever the share. No candidate: "unrelated" (nothing is fitted anyway).
relatedness_primary <- function(n_removed, n_candidates, warn_share = UNRELATED_WARN_SHARE, mode = c("auto", "unrelated", "none")) {
    mode <- match.arg(mode)
    if (mode == "none") return("none")
    if (mode == "unrelated" || n_candidates <= 0) return("unrelated")
    if (n_removed / n_candidates <= warn_share + 1e-12) "unrelated" else "frailty"
}
# binary_relatedness_primary(...): the primary binary model of an analysis (BINARY_RELATEDNESS, 2 Dec 2026): the same
# rule, with "grm" (the GENESIS logistic mixed model with the GRM, everyone) where survival has "frailty"
binary_relatedness_primary <- function(n_removed, n_candidates, warn_share = UNRELATED_WARN_SHARE, mode = c("auto", "unrelated", "none")) {
    p <- relatedness_primary(n_removed, n_candidates, warn_share, match.arg(mode))
    if (p == "frailty") "grm" else p
}

# relatedness_reason(...): why, in words, for the decision table, the '## relatedness=' line and the logs
relatedness_reason <- function(mode, primary, n_removed, n_candidates, warn_share, thresh) {
    if (mode == "none") return("no survival trait reads this set (SURVIVAL_RELATEDNESS frailty or spagrm, or no survival trait in the launch)")
    if (n_candidates <= 0) return("no candidate in this analysis: nothing is fitted")
    pct <- function(x) sprintf("%.2f %%", 100 * x)
    share <- n_removed / n_candidates
    base <- sprintf("%d of %d candidates (%s) %s the unrelated set at kinship > %s", n_removed, n_candidates, pct(share),
                    if (primary == "frailty") "would leave" else "leave", format(thresh))
    ws <- sprintf("SURVIVAL_REMOVED_WARN_SHARE %s (%s)", format(warn_share), pct(warn_share))
    if (mode == "auto") {
        if (primary == "unrelated") sprintf("SURVIVAL_RELATEDNESS=auto: %s, at most %s: the primary model is Cox (coxph) on the unrelated set", base, ws)
        else sprintf("SURVIVAL_RELATEDNESS=auto: %s, more than %s: the primary model is the Cox frailty model (coxme) on everyone, with the GRM", base, ws)
    } else {
        sprintf("SURVIVAL_RELATEDNESS=unrelated (chosen, not decided by the share): %s%s", base,
                if (share > warn_share + 1e-12) sprintf("; more than %s: relatives are not few (SURVIVAL_RELATEDNESS=auto would fit the frailty model here)", ws) else "")
    }
}

# binary_relatedness_reason(...): the same for the binary traits (BINARY_RELATEDNESS, 2 Dec 2026); "the primary model is"
# as in the survival reason, so a reader strips the model the same way
binary_relatedness_reason <- function(mode, primary, n_removed, n_candidates, warn_share, thresh) {
    if (mode == "none") return("no binary trait reads this set (BINARY_RELATEDNESS=grm, or no binary trait in the launch)")
    if (n_candidates <= 0) return("no candidate in this analysis: nothing is fitted")
    pct <- function(x) sprintf("%.2f %%", 100 * x)
    share <- n_removed / n_candidates
    base <- sprintf("%d of %d candidates (%s) %s the unrelated set at kinship > %s", n_removed, n_candidates, pct(share),
                    if (primary == "grm") "would leave" else "leave", format(thresh))
    ws <- sprintf("SURVIVAL_REMOVED_WARN_SHARE %s (%s)", format(warn_share), pct(warn_share))
    if (mode == "auto") {
        if (primary == "unrelated") sprintf("BINARY_RELATEDNESS=auto: %s, at most %s: the primary model is logistic regression on the unrelated set", base, ws)
        else sprintf("BINARY_RELATEDNESS=auto: %s, more than %s: the primary model is the GENESIS logistic mixed model with the GRM, everyone", base, ws)
    } else {
        sprintf("BINARY_RELATEDNESS=unrelated (chosen, not decided by the share): %s%s", base,
                if (share > warn_share + 1e-12) sprintf("; more than %s: relatives are not few (BINARY_RELATEDNESS=auto would fit the GRM mixed model here)", ws) else "")
    }
}

# read_kept(file, allow_empty): the sample IDs of a kept list (one per line; blank and '#' lines skipped); stops
# when the file is missing, or lists nobody (unless allow_empty: an analysis with no candidate)
read_kept <- function(file, allow_empty = FALSE) {
    if (is.null(file) || !nzchar(file) || !file.exists(file)) stop("the unrelated set ", file %||% "(none given)", " is missing", call. = FALSE)
    x <- trimws(readLines(file, warn = FALSE))
    x <- unique(x[nzchar(x) & !startsWith(x, "#")])
    if (!length(x) && !allow_empty) stop("the unrelated set ", file, " is empty", call. = FALSE)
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

# read_relatedness_decision(file, analysis): the row of the decision table (<out_prefix>.counts.tsv) for one
# analysis, with the table's '##' lines: list(analysis, primary, n_candidates, n_removed, n_kept, share,
# reason, kept_file (resolved next to the table), binary_primary, binary_reason (NA in a table from before 2 Dec
# 2026, without them), meta = named '##' values, file). Stops, naming what is missing, when the table or the row is
# not there. primary is "none" when no survival trait reads the set (--mode none); a survival reader refuses that.
read_relatedness_decision <- function(file, analysis) {
    if (is.null(file) || !nzchar(file) || !file.exists(file))
        stop("the relatedness decision ", file %||% "(none given)", " is missing (step 1a, the unrelated set, writes it before any survival fit)", call. = FALSE)
    lines <- readLines(file, warn = FALSE)
    ml <- lines[startsWith(lines, "##")]
    meta <- setNames(sub("^##\\s*[^=]+=", "", ml), sub("^##\\s*([^=]+)=.*$", "\\1", ml))
    tab <- utils::read.delim(text = lines[!startsWith(lines, "##")], colClasses = "character", check.names = FALSE, quote = "", comment.char = "")
    need <- c("analysis", "n_candidates", "n_removed", "n_kept", "share_removed", "primary", "kept_file", "reason")
    miss <- setdiff(need, names(tab))
    if (length(miss)) stop(file, " lacks the column(s) ", paste(miss, collapse = ", "), " (a table from before 1 Dec 2026? rerun step 1a)", call. = FALSE)
    row <- tab[tab$analysis == analysis, , drop = FALSE]
    if (nrow(row) != 1) stop(file, " has no row for the analysis ", analysis, " (it has: ", paste(tab$analysis, collapse = ", "), ")", call. = FALSE)
    if (!row$primary %in% c("unrelated", "frailty", "none")) stop(file, ": analysis ", analysis, " has primary '", row$primary, "' (unrelated, frailty or none expected)", call. = FALSE)
    bp <- if ("binary_primary" %in% names(row)) row$binary_primary else NA_character_
    if (!is.na(bp) && !bp %in% c("unrelated", "grm", "none")) stop(file, ": analysis ", analysis, " has binary_primary '", bp, "' (unrelated, grm or none expected)", call. = FALSE)
    list(analysis = analysis, primary = row$primary, n_candidates = as.integer(row$n_candidates), n_removed = as.integer(row$n_removed),
         n_kept = as.integer(row$n_kept), share = as.numeric(row$share_removed), reason = row$reason,
         kept_file = file.path(dirname(file), row$kept_file), binary_primary = bp,
         binary_reason = if ("binary_reason" %in% names(row)) row$binary_reason else NA_character_, meta = meta, file = file)
}

# decision_matches(dec, sample_subset, het_mode, thresh): NULL when the decision was made for the same subset,
# heterozygosity rule and threshold as the analysis reading it, else what differs (a reader then refuses it)
decision_matches <- function(dec, sample_subset = NULL, het_mode = "none", thresh = NULL) {
    m <- dec$meta; out <- character()
    ss_dec <- m[["sample_subset"]] %||% "none"; ss_here <- if (is.null(sample_subset) || !nzchar(sample_subset)) "none" else sample_subset
    if (!identical(ss_dec, ss_here)) out <- c(out, sprintf("SAMPLE_SUBSET %s there, %s here", ss_dec, ss_here))
    het_dec <- m[["het_exclude"]] %||% "none"
    if (!identical(het_dec, het_mode)) out <- c(out, sprintf("heterozygosity outliers '%s' there, '%s' here", het_dec, het_mode))
    if (!is.null(thresh) && !is.null(m[["threshold"]]) && abs(as.numeric(m[["threshold"]]) - thresh) > 1e-9)
        out <- c(out, sprintf("kinship threshold %s there, %s here", m[["threshold"]], format(thresh)))
    if (length(out)) paste(out, collapse = "; ") else NULL
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# --- command line -----------------------------------------------------------------------------
if (any(grepl("^--file=.*unrelated_set\\.R$", commandArgs(FALSE)))) {
    suppressPackageStartupMessages({ library(optparse); library(data.table) })
    local({
        f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
        d <- dirname(normalizePath(f[1]))
        for (s in c("qc_assert.R", "duplicates.R", "sumstats_io.R", "landmark.R")) source(file.path(d, s), local = globalenv())
    })
    opt <- parse_args(OptionParser(option_list = list(
        make_option("--kinship", type = "character", default = NULL,
                    help = "PC-Relate kinship matrix, scaleKin = 1 (results/pcair/cohort.pcrelate.kinship.rds), dimnames = the .fam IIDs"),
        make_option("--thresh", type = "double", default = UNRELATED_KIN_THRESH,
                    help = "a pair above this kinship is related: 0.0884 = 2nd degree or closer; 0.0442 = 3rd degree or closer [default: 0.0884]"),
        make_option("--warn_share", type = "double", default = UNRELATED_WARN_SHARE,
                    help = "--mode auto: the frailty model is primary above this share removed; --mode unrelated: a WARNING above it [default: 0.05]"),
        make_option("--seed", type = "integer", default = UNRELATED_SEED_DEFAULT,
                    help = "seed of the random pick that breaks a tie left after the call rate (SURVIVAL_TIE_SEED) [default: 20261201]"),
        make_option("--mode", type = "character", default = "unrelated",
                    help = "the survival traits (SURVIVAL_RELATEDNESS): auto: per analysis, unrelated when the share removed is at most --warn_share, else frailty; unrelated: unrelated everywhere; none: no survival trait reads the set [default: unrelated]"),
        make_option("--binary_mode", type = "character", default = "none",
                    help = "the binary traits (BINARY_RELATEDNESS, 2 Dec 2026): auto: per analysis, unrelated when the share removed is at most --warn_share, else grm (the GENESIS logistic mixed model with the GRM); unrelated: unrelated everywhere; none: no binary trait reads the set [default: none]"),
        make_option("--analyses", type = "character", default = "POOLED",
                    help = "the analyses to choose a set for, comma-separated: strata of --strata_file, and POOLED (everyone) [default: POOLED]"),
        make_option("--exclude", type = "character", default = NULL,
                    help = "samples left out of the candidates: step 0's cohort.removed_duplicates.tsv (its removed_iid column)"),
        make_option("--strata_file", type = "character", default = NULL, help = "sample_id<TAB>stratum (the bundle's ancestry/strata.tsv): a stratum's members"),
        make_option("--members", type = "character", default = NULL,
                    help = "only these samples can be candidates: a list of IDs, a .fam (IID = column 2) or a table with a sample_id / IID column"),
        make_option("--phenotype", type = "character", default = NULL,
                    help = "with --sample_subset: the phenotype file; only its ID column and the subset column are read"),
        make_option("--sample_subset", type = "character", default = NULL, help = "column=value[,value...] (SAMPLE_SUBSET): only these samples are candidates"),
        make_option("--het_flags", type = "character", default = NULL, help = "the bundle's qc/heterozygosity_flags.tsv"),
        make_option("--het_exclude", type = "character", default = "none",
                    help = "outliers: the heterozygosity outliers are not candidates (HET_OUTLIERS=exclude); none: everyone (HET_OUTLIERS=keep) [default: none]"),
        make_option("--sample_exclusions", type = "character", default = NULL,
                    help = "the owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026: one ID per line, a reason after it): no listed sample is a candidate"),
        make_option("--call_rate_bed", type = "character", default = NULL,
                    help = "PLINK prefix whose .bed gives the call rates of the tie-break (the bundle's genotypes/cohort.hardcall.maf01)"),
        make_option("--out_prefix", type = "character", default = NULL, help = "writes <prefix>.<analysis>.kept.txt, <prefix>.removed.tsv, <prefix>.counts.tsv"),
        make_option("--check", type = "character", default = NULL,
                    help = "only re-check this kept list against --kinship at --thresh (the verdict unrelated_set; exit 1 on FAIL)")
    )))
    pct <- function(x) sprintf("%.2f %%", 100 * x)
    refuse <- function(...) {
        msg <- paste0(...)
        qc_assert("unrelated_set", FALSE, message = paste("refused:", msg))
        cat("REFUSED:", msg, "\n", file = stderr()); quit(save = "no", status = 2)
    }
    if (is.null(opt$kinship)) refuse("--kinship is required (results/pcair/cohort.pcrelate.kinship.rds, from step 0)")
    if (!is.finite(opt$thresh) || opt$thresh <= 0) refuse("--thresh must be a number > 0")
    if (!is.finite(opt$warn_share) || opt$warn_share <= 0) refuse("--warn_share must be a number > 0")
    if (is.na(opt$seed) || opt$seed < 1) refuse("--seed must be a whole number >= 1")
    if (!opt$mode %in% c("auto", "unrelated", "none")) refuse("--mode must be auto, unrelated or none (frailty and spagrm keep everyone: no set is chosen for them)")
    if (!opt$binary_mode %in% c("auto", "unrelated", "none")) refuse("--binary_mode must be auto, unrelated or none (grm keeps everyone)")
    if (opt$mode == "none" && opt$binary_mode == "none") refuse("--mode none and --binary_mode none: no trait reads the set, nothing to choose")
    if (!opt$het_exclude %in% c("outliers", "none")) refuse("--het_exclude must be outliers or none")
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
    analyses <- unique(trimws(strsplit(opt$analyses, ",")[[1]])); analyses <- analyses[nzchar(analyses)]
    if (!length(analyses)) refuse("--analyses names no analysis")
    bad_name <- analyses[!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", analyses)]
    if (length(bad_name)) refuse("--analyses: '", bad_name[1], "' is not a name (letters, digits, _ . -)")

    # 1. who can be a candidate at all: the kinship's samples, less step 0's duplicates / MZ twins, less the
    #    heterozygosity outliers (when left out), within SAMPLE_SUBSET and --members
    elig <- rownames(kin); elig_notes <- sprintf("the %d samples of %s", length(elig), basename(opt$kinship))
    if (!is.null(opt$exclude)) {
        if (!file.exists(opt$exclude)) refuse("--exclude ", opt$exclude, " does not exist (step 0 writes cohort.removed_duplicates.tsv, header-only when none)")
        dx <- fread(opt$exclude, colClasses = "character")
        if (!"removed_iid" %in% names(dx)) refuse(opt$exclude, " has no removed_iid column (kept_iid removed_iid kinship reason)")
        n0 <- length(elig); elig <- setdiff(elig, dx$removed_iid)
        elig_notes <- c(elig_notes, sprintf("less %d duplicate / MZ sample(s) removed by step 0 (%s)", n0 - length(elig), basename(opt$exclude)))
    }
    # the owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026): no listed sample is a candidate, so none costs a relative a place
    excl_note <- NULL
    if (!is.null(opt$sample_exclusions)) {
        sx <- tryCatch(sample_exclusion(elig, read_sample_exclusions(opt$sample_exclusions), opt$sample_exclusions), error = function(e) refuse(conditionMessage(e)))
        elig <- setdiff(elig, sx$drop); excl_note <- sx$note
        elig_notes <- c(elig_notes, paste("sample exclusions:", sx$note))
    }
    het_note <- "not applied (--het_exclude none: no heterozygosity flags read)"
    if (opt$het_exclude == "outliers" || !is.null(opt$het_flags)) {
        hf <- tryCatch(read_het_flags(opt$het_flags), error = function(e) refuse(conditionMessage(e)))
        hx <- tryCatch(het_exclusion(elig, hf, opt$het_exclude, opt$het_flags), error = function(e) refuse(conditionMessage(e)))
        elig <- setdiff(elig, hx$drop); het_note <- hx$note
        elig_notes <- c(elig_notes, paste("heterozygosity:", hx$note))
    }
    ss <- NULL
    if (!is.null(opt$sample_subset)) {
        ss <- tryCatch(parse_sample_subset(opt$sample_subset), error = function(e) refuse(conditionMessage(e)))
        if (is.null(opt$phenotype) || !file.exists(opt$phenotype)) refuse("--sample_subset needs --phenotype (the file whose ", ss$column, " column says who is in the subset)")
        hdr <- names(fread(opt$phenotype, nrows = 0))
        idc <- intersect(c("sample_id", "IID"), hdr)[1]
        if (is.na(idc)) refuse(opt$phenotype, " has no sample_id / IID column")
        if (!ss$column %in% hdr) refuse("--sample_subset: column ", ss$column, " is not in ", opt$phenotype)
        ph <- fread(opt$phenotype, select = c(idc, ss$column), colClasses = "character")    # these two columns only
        in_ss <- ph[[idc]][!is.na(ph[[ss$column]]) & trimws(ph[[ss$column]]) %in% ss$values]
        n0 <- length(elig); elig <- intersect(elig, in_ss)
        elig_notes <- c(elig_notes, sprintf("within SAMPLE_SUBSET %s (%d of %d; read: %s and %s of %s only)", opt$sample_subset, length(elig), n0, idc, ss$column, basename(opt$phenotype)))
    }
    if (!is.null(opt$members)) {
        if (!file.exists(opt$members)) refuse("--members ", opt$members, " does not exist")
        ml <- readLines(opt$members, warn = FALSE); ml <- ml[nzchar(trimws(ml)) & !startsWith(ml, "#")]
        f1 <- strsplit(ml[1], "[ \t]+")[[1]]
        mem <- if (grepl("\\.fam$", opt$members)) vapply(strsplit(ml, "[ \t]+"), `[`, "", 2) else if (any(c("sample_id", "IID") %in% f1)) {
            d <- fread(opt$members, colClasses = "character"); d[[intersect(c("sample_id", "IID"), names(d))[1]]] } else trimws(ml)
        n0 <- length(elig); elig <- intersect(elig, mem)
        elig_notes <- c(elig_notes, sprintf("within --members %s (%d of %d)", basename(opt$members), length(elig), n0))
    }
    strata <- NULL
    if (!is.null(opt$strata_file)) {
        if (!file.exists(opt$strata_file)) refuse("--strata_file ", opt$strata_file, " does not exist")
        strata <- fread(opt$strata_file, colClasses = "character")
        if (!all(c("sample_id", "stratum") %in% names(strata))) refuse(opt$strata_file, " needs columns sample_id and stratum")
        unknown <- setdiff(setdiff(analyses, "POOLED"), strata$stratum)
        if (length(unknown)) refuse("--analyses: ", paste(unknown, collapse = ", "), " not a stratum of ", opt$strata_file, " (it has: ",
                                    paste(sort(unique(strata$stratum)), collapse = ", "), "; or POOLED, everyone)")
    }
    stratum_of <- function(ids) if (is.null(strata)) rep(NA_character_, length(ids)) else strata$stratum[match(ids, strata$sample_id)]
    cand_of <- function(a) if (a == "POOLED" || is.null(strata)) elig else intersect(elig, strata$sample_id[strata$stratum == a])
    cand_rule <- paste(elig_notes, collapse = "; ")
    cat("Candidates:", cand_rule, "\n")
    by_deg <- pairs_by_degree(kin, elig)
    deg_txt <- paste(sprintf("%s:%d", names(by_deg), by_deg), collapse = ",")
    cat("Pairs among the candidates by degree (kinship bands of Manichaikul et al. 2010):", deg_txt, "\n")

    # 2-3. call rates (the first tie-break) for every sample in a pair above the threshold, then the rule per analysis
    pr_all <- related_pairs(kin, opt$thresh, elig)
    involved <- sort(unique(c(pr_all$a, pr_all$b)), method = "radix")
    cr <- NULL; cr_src <- "none: no pair above the threshold, no tie to break"
    if (length(involved)) {
        cr_src <- "not available: ties go to the seeded random pick"
        if (!is.null(opt$call_rate_bed)) {
            cr <- tryCatch(bed_call_rate(opt$call_rate_bed, involved), error = function(e) { cat("  call rate not available:", conditionMessage(e), "\n"); NULL })
            if (!is.null(cr)) cr_src <- sprintf("%s.bed (up to 50,000 variants in 10 blocks, as the duplicate rule)", basename(opt$call_rate_bed))
        }
    }
    cat("Call rates for the first tie-break:", cr_src, "\n")
    rule <- sprintf(paste("within each analysis, of each pair with kinship > %s (%s): repeatedly the person with the most relatives above it",
                          "still in the set is removed; ties: the lower call rate, then the seeded random pick (seed %d: one uniform draw per",
                          "sample, the lowest draw goes); the outcome and the phenotypes are never read"), t_s, deg_s, opt$seed)
    dir.create(dirname(opt$out_prefix), recursive = TRUE, showWarnings = FALSE)
    sel <- list(); rows <- list(); rem_all <- list()
    for (a in analyses) {
        cand <- cand_of(a)
        s <- select_unrelated(kin, opt$thresh, cr, cand, opt$seed)
        sel[[a]] <- s
        prim <- relatedness_primary(nrow(s$removed), length(cand), opt$warn_share, opt$mode)
        bprim <- binary_relatedness_primary(nrow(s$removed), length(cand), opt$warn_share, opt$binary_mode)
        kf <- paste0(basename(opt$out_prefix), ".", a, ".kept.txt")
        writeLines(c(sprintf("# unrelated set of the analysis %s: %d of %d candidates kept (kinship > %s, seed %d; bin/unrelated_set.R)", a,
                             length(s$kept), length(cand), t_s, opt$seed), s$kept), file.path(dirname(opt$out_prefix), kf))
        rows[[a]] <- data.table(analysis = a, n_candidates = length(cand), n_removed = nrow(s$removed), n_kept = length(s$kept),
                                share_removed = if (length(cand)) round(nrow(s$removed) / length(cand), 4) else 0, primary = prim, kept_file = kf,
                                reason = relatedness_reason(opt$mode, prim, nrow(s$removed), length(cand), opt$warn_share, opt$thresh),
                                binary_primary = bprim,
                                binary_reason = binary_relatedness_reason(opt$binary_mode, bprim, nrow(s$removed), length(cand), opt$warn_share, opt$thresh))
        if (nrow(s$removed)) rem_all[[a]] <- cbind(data.table(analysis = a), as.data.table(s$removed))
    }
    counts <- rbindlist(rows)

    # 4. outputs: the removed table, the decision table (and the run record's copy), the accounting rows
    rem <- if (length(rem_all)) rbindlist(rem_all) else data.table(analysis = character(), step = integer(), iid = character(), n_relatives = integer(),
                                                                    relatives = character(), kinship = character(), call_rate = numeric(), draw = numeric(), rule = character())
    rem[, `:=`(stratum = fifelse(is.na(stratum_of(iid)), "NA", stratum_of(iid)), call_rate = fifelse(is.na(call_rate), "NA", sprintf("%.4f", call_rate)),
               draw = fifelse(is.na(draw), "NA", sprintf("%.4f", draw)))]
    setcolorder(rem, c("analysis", "step", "iid", "stratum"))
    removed_file <- paste0(opt$out_prefix, ".removed.tsv")
    mode_txt <- if (opt$mode == "auto") "auto (per analysis: Cox on the unrelated set when at most the warn share leaves it, else the Cox frailty model on everyone with the GRM)" else
        if (opt$mode == "none") "none (no survival trait reads this set)" else "unrelated (Cox on the unrelated set in every analysis)"
    bmode_txt <- switch(opt$binary_mode,
        auto = "auto (per analysis: logistic regression on the unrelated set when at most the warn share leaves it, else the GENESIS logistic mixed model with the GRM on everyone)",
        unrelated = "unrelated (logistic regression on the unrelated set in every analysis)", none = "none (no binary trait reads this set)")
    # related pairs split across two strata whose members are both kept, each in its own stratum's set: they enter the
    # pooled file and MR-MEGA as independent (the cohort-wide set of 30 Nov removed one of them)
    split_txt <- "not counted (no strata file, or fewer than two strata among the analyses)"
    st_an <- setdiff(analyses, "POOLED")
    if (!is.null(strata) && length(st_an) >= 2 && nrow(pr_all)) {
        sa <- stratum_of(pr_all$a); sb <- stratum_of(pr_all$b)
        kept_in <- function(id, s) !is.na(s) & s %in% st_an & vapply(seq_along(id), function(i) if (s[i] %in% st_an) id[i] %in% sel[[s[i]]]$kept else FALSE, NA)
        x <- !is.na(sa) & !is.na(sb) & sa != sb & kept_in(pr_all$a, sa) & kept_in(pr_all$b, sb)
        split_txt <- sprintf("%d (pairs above %s whose two members are in two different strata and both kept, each in its own stratum's set: they enter the pooled file and MR-MEGA as independent)%s",
                             sum(x), t_s, if (any(x)) paste0("; e.g. ", paste(utils::head(sprintf("%s (%s)-%s (%s)", pr_all$a[x], sa[x], pr_all$b[x], sb[x]), 3), collapse = ", ")) else "")
    } else if (!is.null(strata) && length(st_an) >= 2) split_txt <- sprintf("0 (no pair above %s)", t_s)
    common_meta <- c(mode = opt$mode, relatedness = mode_txt, binary_mode = opt$binary_mode, binary_relatedness = bmode_txt, threshold = t_s, removes = deg_s, seed = format(opt$seed),
                     tie_break = "the lower call rate, then the seeded random pick (one uniform draw per sample of the kinship matrix, with the seed; the lowest draw goes); never the ID",
                     warn_share = format(opt$warn_share), sample_subset = opt$sample_subset %||% "none", het_exclude = opt$het_exclude,
                     heterozygosity = het_note, candidates = cand_rule, call_rate = cr_src, pairs_by_degree = deg_txt, pairs_split_across_strata = split_txt)
    if (!is.null(excl_note)) common_meta <- c(common_meta, sample_exclusion = excl_note)      # EXCLUDE_SAMPLES (2 Dec 2026)
    fwrite_sumstats(rem, removed_file, c(table = "samples removed from the survival and binary analyses as relatives, per analysis (decisions GW-11, RL-1, 1 Dec 2026; binary traits 2 Dec 2026)",
                                         rule = rule, common_meta[c("mode", "binary_mode", "threshold", "removes", "seed", "tie_break", "sample_subset", "het_exclude", "call_rate")],
                                         analyses = paste(analyses, collapse = ","), n_removed = nrow(rem)))
    above <- counts[n_candidates > 0 & share_removed > opt$warn_share + 1e-12]
    bwarn <- if (opt$binary_mode == "unrelated" && nrow(above))
        sprintf("relatives are not few in %s: more than SURVIVAL_REMOVED_WARN_SHARE = %s (%s) of the candidates removed at kinship > %s. BINARY_RELATEDNESS=unrelated was chosen; BINARY_RELATEDNESS=auto would fit the GRM mixed model there (consider it as primary)",
                paste(sprintf("%s (%d of %d, %s)", above$analysis, above$n_removed, above$n_candidates, pct(above$share_removed)), collapse = ", "),
                format(opt$warn_share), pct(opt$warn_share), t_s) else NULL
    grm <- counts[binary_primary == "grm"]
    grm_txt <- if (nrow(grm)) sprintf("%s: more than SURVIVAL_REMOVED_WARN_SHARE = %s (%s) of the candidates would leave the unrelated set, so the primary binary model there is the GENESIS logistic mixed model with the GRM on everyone: its P_JOINT is the score test, uncorrected (no likelihood-ratio refit with a GRM)",
                                      paste(sprintf("%s (%d of %d, %s)", grm$analysis, grm$n_removed, grm$n_candidates, pct(grm$share_removed)), collapse = ", "),
                                      format(opt$warn_share), pct(opt$warn_share)) else NULL
    warn <- if (opt$mode == "unrelated" && nrow(above))
        sprintf("relatives are not few in %s: more than SURVIVAL_REMOVED_WARN_SHARE = %s (%s) of the candidates removed at kinship > %s. SURVIVAL_RELATEDNESS=unrelated was chosen; SURVIVAL_RELATEDNESS=auto would fit the frailty model there (consider it as primary)",
                paste(sprintf("%s (%d of %d, %s)", above$analysis, above$n_removed, above$n_candidates, pct(above$share_removed)), collapse = ", "),
                format(opt$warn_share), pct(opt$warn_share), t_s) else NULL
    frailty <- counts[primary == "frailty"]
    frailty_txt <- if (nrow(frailty)) sprintf("%s: more than SURVIVAL_REMOVED_WARN_SHARE = %s (%s) of the candidates would leave the unrelated set, so the primary survival model there is the Cox frailty model (coxme) on everyone, with the GRM: no joint-test refit, and its saddlepoint ignores the relatedness",
                                              paste(sprintf("%s (%d of %d, %s)", frailty$analysis, frailty$n_removed, frailty$n_candidates, pct(frailty$share_removed)), collapse = ", "),
                                              format(opt$warn_share), pct(opt$warn_share)) else NULL
    meta <- c(table = "the unrelated set of each analysis and the primary survival and binary models it implies (decisions GW-11, RL-1, RL-2, auto: 1 Dec 2026; binary traits 2 Dec 2026)",
              common_meta, kept = paste0(basename(opt$out_prefix), ".<analysis>.kept.txt"), removed = removed_file,
              if (!is.null(warn)) c(warning = warn), if (!is.null(frailty_txt)) c(frailty_primary = frailty_txt),
              if (!is.null(bwarn)) c(binary_warning = bwarn), if (!is.null(grm_txt)) c(grm_primary = grm_txt))
    counts_file <- paste0(opt$out_prefix, ".counts.tsv")
    fwrite_sumstats(counts, counts_file, meta)
    run_dir <- Sys.getenv("GWAS_RUN_DIR")
    if (nzchar(run_dir) && dir.exists(run_dir)) fwrite_sumstats(counts, file.path(run_dir, "relatedness.tsv"), meta)
    for (i in seq_len(nrow(counts)))
        qc_account("unrelated_set", counts$n_candidates[i], counts$n_kept[i], stratum = counts$analysis[i],
                   reason = sprintf("survival and binary traits: of each pair with kinship > %s (%s) one sample removed, among this analysis's candidates (seed %d); primary model: survival %s, binary %s",
                                    t_s, deg_s, opt$seed, counts$primary[i], counts$binary_primary[i]))

    # 5. the verdict: every kept list, read back from disk, holds no pair above the threshold
    checks <- lapply(seq_len(nrow(counts)), function(i) {
        f <- file.path(dirname(opt$out_prefix), counts$kept_file[i])
        back <- tryCatch(read_kept(f, allow_empty = counts$n_candidates[i] == 0), error = function(e) NULL)
        if (is.null(back)) list(ok = FALSE, message = paste(basename(f), "is missing or empty after writing"))
        else if (length(back) != counts$n_kept[i]) list(ok = FALSE, message = sprintf("%s holds %d IDs, %d were kept", basename(f), length(back), counts$n_kept[i]))
        else check_unrelated(kin, back, opt$thresh)
    })
    ok <- all(vapply(checks, `[[`, NA, "ok"))
    qc_assert("unrelated_set", ok, n = sum(counts$n_kept),
              message = sprintf("kinship > %s (%s), seed %d, SURVIVAL_RELATEDNESS=%s%s: %s; read back: %s%s%s", t_s, deg_s, opt$seed, opt$mode,
                                if (opt$binary_mode != "none") paste0(", BINARY_RELATEDNESS=", opt$binary_mode) else "",
                                paste(sprintf("%s %d of %d removed (%s) -> %s%s", counts$analysis, counts$n_removed, counts$n_candidates, pct(counts$share_removed), counts$primary,
                                              if (opt$binary_mode != "none") paste0(", binary ", counts$binary_primary) else ""), collapse = "; "),
                                if (ok) "no related pair in any kept list" else paste(vapply(checks[!vapply(checks, `[[`, NA, "ok")], `[[`, "", "message"), collapse = "; "),
                                if (is.null(warn)) "" else paste0("; WARNING: ", warn), if (is.null(bwarn)) "" else paste0("; WARNING (binary): ", bwarn)))
    cat(sprintf("\nUnrelated sets (seed %d, SURVIVAL_RELATEDNESS=%s, BINARY_RELATEDNESS=%s) -> %s\n", opt$seed, opt$mode, opt$binary_mode, counts_file))
    print(counts[, .(analysis, n_candidates, n_removed, n_kept, share_removed, primary, binary_primary)])
    cat("Related pairs split across strata:", split_txt, "\n")
    if (nrow(rem)) { cat("\nRemoved (", removed_file, "):\n", sep = ""); print(utils::head(rem[, .(analysis, step, iid, stratum, n_relatives, relatives, kinship, draw)], 20)) }
    bar <- strrep("!", 100)
    if (!is.null(warn)) { cat("\n", bar, "\nWARNING: ", warn, "\n", bar, "\n", sep = ""); message("WARNING: ", warn) }
    if (!is.null(frailty_txt)) { cat("\n", bar, "\nNOTE: ", frailty_txt, ". SPAGRM (PMID 39915470) is the published saddlepoint for related samples, if many relatives must stay (SURVIVAL_RELATEDNESS=spagrm)\n", bar, "\n", sep = ""); message("NOTE: ", frailty_txt) }
    if (!is.null(bwarn)) { cat("\n", bar, "\nWARNING: ", bwarn, "\n", bar, "\n", sep = ""); message("WARNING: ", bwarn) }
    if (!is.null(grm_txt)) { cat("\n", bar, "\nNOTE: ", grm_txt, "\n", bar, "\n", sep = ""); message("NOTE: ", grm_txt) }
    if (!ok) { cat("ERROR: an unrelated set failed its check\n", file = stderr()); quit(save = "no", status = 1) }
    cat("Done.\n")
}
