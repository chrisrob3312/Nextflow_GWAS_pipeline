#!/usr/bin/env Rscript
# ============================================================================
# make_synthetic_clinical.R: a SYNTHETIC clinical phenotype + covariate file for benchmarking the GWAS
# ============================================================================
# SYNTHETIC - NOT CLINICAL DATA. Nothing here reads, needs or resembles a real clinical record: every value is
# drawn from the distributions below, matched only to the sample IDs of a genotype set (the smoke cohort, or the
# pooled benchmark cohort of simulated and real genomes) and to their GrafAnc groups and kinship.
#
# Why (owner, 9 Dec 2026): the benchmark has no clinical data, so the investigators set the event rates
# themselves and the pipeline is tested end to end on outcomes with a known (null) truth:
#   overall-survival events 10 %; relapse 15 % (owner, 10 Dec); EFS = first of relapse, death in remission or
#   second malignancy (2 % and 1 % by default, so EFS about 18 %); end-of-induction MRD >= 0.01 % in 26 %
#   (range 25-27 %), the positives' levels spread widely (log10 MRD % on [-2, 2]); MRD positive raises the relapse
#   hazard; deaths come mostly after relapse.
# docs/SYNTHETIC_CLINICAL.md has every column, every default and the commands for both cohorts.
#
# Model (time measured from the end of induction, EOI = the study's protocol day, --eoi-days; every output time is in DAYS
# FROM DIAGNOSIS, the handoff contract's unit, so the pipeline's TIME_ORIGIN=eoi landmark leaves nobody out):
#   diagnosis      a date uniform in the study's enrolment period (--study-periods), ending --fu-min years before
#                  --data-freeze at the latest
#   follow-up      C = min(Uniform(--fu-min, --fu-max), data freeze - diagnosis) years from diagnosis (administrative
#                  censoring; nobody is followed past the freeze)
#   MRD            liability = sqrt(h2) u_mrd + sqrt(1 - h2) e,  MRD_POS = liability > qnorm(1 - --mrd-pos)
#                  (--mrd-exact: the round(--mrd-pos N) highest liabilities)
#   relapse        Weibull(shape --relapse-shape), log-hazard log(lambda_R) + log(--mrd-hr) MRD_POS
#                  + sqrt(h2) u_rel + log(group HR, --group-relapse-hr, off by default)
#   death in remission  exponential(lambda_D)        second malignancy  exponential(lambda_S)
#   death after relapse  relapse time + exponential(lambda_PR)
#   QT             sqrt(h2) u_qt + sqrt(1 - h2) e   (standard normal overall)
#   u_* ~ N(0, 2 Phi): Phi the kinship (pairs >= --kin-min, 0.0442 by default; 0.5 on the diagonal), one draw per
#   trait, built per family cluster (Cholesky; Matrix::nearPD for a block that is not positive definite, logged).
#   lambda_R, lambda_D, lambda_S, lambda_PR are CALIBRATED on a large Monte Carlo population drawn from the same
#   model (--calib-n, its own RNG stream from --seed), so that the EXPECTED shares of OBSERVED (uncensored) events
#   equal the targets; the cohort's realised shares then differ from them by sampling error only.
#
# Usage:
#   Rscript bin/make_synthetic_clinical.R --samples cohort.fam --groups cohort_strata_major.tsv \
#       --kinship cohort.kin0 --seed 20261209 --out results/synthetic/benchmark
# Writes (all or nothing: commit_outputs below; a failed move puts back what was there before):
#   <out>.phenotypes.tsv          FID IID OS_TIME OS_EVENT EFS_TIME EFS_EVENT EFS_TYPE RELAPSE_TIME RELAPSE_EVENT
#                                 MRD_PCT MRD_BELOW_LOD MRD_POS QT
#   <out>.covariates.tsv          IID sex age_at_diagnosis study enrolment_period GRAFANC_GROUP
#   <out>.handoff_phenotypes.tsv  the same draws in the handoff contract's layout (docs/HANDOFF_CONTRACT.md,
#                                 phenotypes/phenotypes.tsv), for bin/check_handoff_bundle.sh and the launcher
#   <out>.handoff_covariates.txt  the contract's phenotypes/covariates.txt
#   <out>.counts_by_group.tsv     per GrafAnc group and overall: N, related pairs, N_eff, events, MRD, expected
#                                 false positives
#   <out>.params.json             every setting, the seed, the commit, the calibrated rates, the notes
#   <out>.README.txt              "SYNTHETIC - NOT CLINICAL DATA", the seed and the commit
# Exit status: 0 written; 1 refused (bad input: duplicate IDs, unknown group-file format, missing columns, an
# infeasible target); 2 --mode planted (not implemented).
# ============================================================================

suppressPackageStartupMessages({
    library(data.table)
    library(optparse)
})

SYNTHETIC_BANNER <- "SYNTHETIC - NOT CLINICAL DATA"
KIN_3RD <- 0.0442      # 3rd degree or closer
KIN_1ST <- 0.177       # 1st degree or closer
# GrafAnc 1.0.0: AncGroupID hundreds digit -> major group (bin/check_handoff_bundle.sh, the GRAF_CODES rule)
GRAF_MAJOR <- c("1" = "AFR", "2" = "MEN", "3" = "EUR", "4" = "SAS", "5" = "EAS", "6" = "AMR", "7" = "OCN", "8" = "MIX")
# The subcontinental groups the analysis is stratified on, and their labels as LAI-sims-accuracy
# scripts/grafanc-to-strata.py --major writes them (the source of cohort_strata_major.tsv)
GRAF_KEEP_SUB <- c("107" = "African American", "601" = "Latin American 1", "602" = "Latin American 2",
                   "603" = "Native American", "800" = "Multiracial")
GRAF_MIN_SNPS_ANY <- 100; GRAF_MIN_SNPS_CONT <- 10000; GRAF_MIN_SNPS_SUB <- 50000

refuse <- function(...) stop(structure(class = c("refusal", "error", "condition"),
                                       list(message = paste0(...), call = NULL)))
note <- function(...) cat(paste0(...), "\n", sep = "")

# ---------------------------------------------------------------------------- input readers
read_samples <- function(path, no_header = FALSE) {
    if (!file.exists(path)) refuse("--samples ", path, " does not exist")
    if (no_header) {
        d <- fread(path, header = FALSE, colClasses = "character", sep = "\t")
        if (ncol(d) != 1) refuse("--samples ", path, " with --samples-no-header must have one column; it has ", ncol(d))
        ids <- d[[1]]; fid <- ids; how <- "a header-less ID list"
    } else if (grepl("\\.fam$", path)) {
        d <- fread(path, header = FALSE, colClasses = "character")
        if (ncol(d) < 2) refuse("--samples ", path, ": a .fam needs at least 2 columns (FID IID ...)")
        ids <- d[[2]]; fid <- d[[1]]; how <- ".fam (IID = column 2)"
    } else {
        d <- fread(path, header = TRUE, colClasses = "character")
        nm <- sub("^#", "", names(d)); setnames(d, nm)
        col <- intersect(c("IID", "sample", "sample_id"), nm)[1]
        if (is.na(col)) refuse("--samples ", path, ": no IID, sample or sample_id column (header: ",
                               paste(head(nm, 10), collapse = " "), "). A .fam is read by its extension; a ",
                               "header-less list needs --samples-no-header")
        ids <- d[[col]]; fid <- if ("FID" %in% nm) d[["FID"]] else ids
        how <- paste0(if (grepl("\\.psam$", path)) ".psam" else "table", " (column ", col, ")")
    }
    if (length(ids) == 0) refuse("--samples ", path, " has no samples")
    if (anyNA(ids) || any(ids == "")) refuse("--samples ", path, " has an empty ID")
    dup <- unique(ids[duplicated(ids)])
    if (length(dup)) refuse("--samples ", path, " has ", length(dup), " duplicated ID(s): ", paste(head(dup, 5), collapse = ", "))
    list(ids = ids, fid = fid, how = how)
}

# GrafAnc raw output -> the major-group label of LAI-sims-accuracy scripts/grafanc-to-strata.py --major (the 107 /
# 601 / 602 / 603 / 800 subgroups kept, every other code at its continental group, the SNP-count floors applied),
# WITHOUT its --min-n collapse of small groups: pass its output (cohort_strata_major.tsv) to get that too.
graf_label <- function(code, nsnp) {
    cont <- GRAF_MAJOR[as.character(code %/% 100)]
    sub <- GRAF_KEEP_SUB[as.character(code)]
    lab <- ifelse(!is.na(sub), sub, cont)
    lab[!is.na(nsnp) & nsnp < GRAF_MIN_SNPS_SUB & code != 800] <- cont[!is.na(nsnp) & nsnp < GRAF_MIN_SNPS_SUB & code != 800]
    lab[is.na(cont) | is.na(nsnp) | nsnp < GRAF_MIN_SNPS_CONT] <- NA_character_
    lab
}

read_groups <- function(path) {
    if (!file.exists(path)) refuse("--groups ", path, " does not exist")
    d <- fread(path, header = TRUE, colClasses = "character", sep = "\t")
    nm <- sub("^#", "", names(d)); setnames(d, nm)
    has <- function(...) all(c(...) %in% nm)
    if (has("graf_anc") && any(c("sample", "IID", "sample_id") %in% nm)) {
        idc <- intersect(c("sample", "IID", "sample_id"), nm)[1]
        out <- data.table(id = d[[idc]], group = d$graf_anc); fmt <- "cohort_strata_major.tsv (sample, graf_anc)"
    } else if (has("Sample", "AncGroupID")) {
        snpc <- intersect(c("SNPs", "nSNPs"), nm)[1]       # '#SNPs' before GrafAnc 16 May 2025: the '#' is stripped above
        if (is.na(snpc)) refuse("--groups ", path, ": GrafAnc output without its SNPs column, which says whether a ",
                                "subcontinental call is supportable")
        d <- d[Sample != "Sample"]           # GrafAnc appends later rounds with a repeated header
        code <- suppressWarnings(as.integer(d$AncGroupID)); nsnp <- suppressWarnings(as.numeric(d[[snpc]]))
        out <- data.table(id = d$Sample, group = graf_label(code, nsnp))
        fmt <- "GrafAnc output (Sample, AncGroupID, SNPs): major groups, subgroups 107/601/602/603/800 kept, no small-group collapse"
    } else if (has("sample_id", "stratum")) {
        out <- data.table(id = d$sample_id, group = d$stratum); fmt <- "handoff ancestry/strata.tsv (sample_id, stratum)"
    } else if (has("sample_id", "MajorGroup")) {
        out <- data.table(id = d$sample_id, group = d$MajorGroup); fmt <- "handoff ancestry/ancestry_calls.tsv (sample_id, MajorGroup)"
    } else {
        refuse("--groups ", path, ": unknown group-file format (header: ", paste(head(nm, 12), collapse = " "), "). Accepted: ",
               "cohort_strata_major.tsv (sample + graf_anc), GrafAnc output (Sample + AncGroupID + SNPs), ",
               "the handoff's strata.tsv (sample_id + stratum) or ancestry_calls.tsv (sample_id + MajorGroup)")
    }
    out[group == "", group := NA_character_]
    dup <- unique(out$id[duplicated(out$id)])
    if (length(dup)) refuse("--groups ", path, " has ", length(dup), " duplicated ID(s): ", paste(head(dup, 5), collapse = ", "),
                            " (GrafAnc output with appended rounds: normalise it first, e.g. grafanc_to_calls.sh)")
    list(tab = out, format = fmt)
}

# plink2 --make-king-table / KING .kin0, read by column name. A KINSHIP that is not a finite number (-inf, nan) is
# REPORTED and taken as unrelated (0), never dropped silently.
read_kinship <- function(path, ids) {
    if (!file.exists(path)) refuse("--kinship ", path, " does not exist")
    d <- fread(path, header = TRUE, colClasses = "character")
    nm <- sub("^#", "", names(d)); setnames(d, nm)
    c1 <- intersect(c("IID1", "ID1"), nm)[1]; c2 <- intersect(c("IID2", "ID2"), nm)[1]
    ck <- intersect(c("KINSHIP", "Kinship"), nm)[1]
    if (anyNA(c(c1, c2, ck))) refuse("--kinship ", path, ": needs columns IID1/ID1, IID2/ID2 and KINSHIP (header: ",
                                     paste(nm, collapse = " "), ")")
    k <- data.table(a = d[[c1]], b = d[[c2]], raw = d[[ck]])
    k[, kin := suppressWarnings(as.numeric(raw))]
    info <- list(rows = nrow(k))
    bad <- k[!is.finite(kin)]
    info$nonfinite_rows <- nrow(bad)
    if (nrow(bad)) {
        ids_bad <- sort(table(c(bad$a, bad$b)), decreasing = TRUE)
        info$nonfinite_values <- unique(bad$raw)
        info$nonfinite_top_ids <- head(names(ids_bad), 5)
        note("WARNING: ", nrow(bad), " kinship row(s) with a KINSHIP that is not a finite number (",
             paste(head(unique(bad$raw), 5), collapse = ", "), "); taken as unrelated (0). Most frequent ID(s): ",
             paste(sprintf("%s (%d)", head(names(ids_bad), 5), head(as.integer(ids_bad), 5)), collapse = ", "))
        k[!is.finite(kin), kin := 0]
    }
    self <- k[a == b]; info$self_pairs <- nrow(self)
    if (nrow(self)) { note("WARNING: ", nrow(self), " kinship row(s) pair a sample with itself; dropped"); k <- k[a != b] }
    out <- k[a %chin% ids & b %chin% ids]
    info$rows_outside_samples <- nrow(k) - nrow(out)
    if (info$rows_outside_samples > 0) note("note: ", info$rows_outside_samples, " kinship row(s) name a sample not in --samples; ignored")
    out[, `:=`(x = pmin(a, b), y = pmax(a, b))]
    out <- out[, .(kin = max(kin)), by = .(x, y)]           # a pair listed twice: its largest kinship
    list(pairs = out, info = info)
}

# ---------------------------------------------------------------------------- N_eff
# N_eff = N^2 / sum_ij R_ij, R = 2*kinship off the diagonal and 1 on it (2 * phi_ii, phi_ii = 0.5); every pair of the
# table counted (twice: ij and ji), a negative kinship floored at 0. The same formula and the same flooring as
# LAI-sims-accuracy scripts/cohort-power-summary.py (formula at line 19, n_eff() at line 121), which computes the
# benchmark cohort's per-group N_eff; this repo had no N_eff of its own (grep N_eff/neff/effective, 9 Dec 2026).
n_eff <- function(ids, pairs) {
    n <- length(ids); if (n == 0) return(0)
    p <- pairs[x %chin% ids & y %chin% ids]
    s <- n + sum(2 * 2 * pmax(p$kin, 0))
    n * n / s
}

# ---------------------------------------------------------------------------- polygenic background
clusters_of <- function(ids, pairs) {
    # union-find over the related pairs; returns a list of index vectors (clusters of size >= 2), in order of
    # their first member
    parent <- seq_along(ids)
    find <- function(i) { while (parent[i] != i) { parent[i] <<- parent[parent[i]]; i <- parent[i] }; i }
    if (nrow(pairs)) {
        ia <- match(pairs$x, ids); ib <- match(pairs$y, ids)
        for (r in seq_along(ia)) { ra <- find(ia[r]); rb <- find(ib[r]); if (ra != rb) parent[max(ra, rb)] <- min(ra, rb) }
    }
    root <- vapply(seq_along(ids), find, 1L)
    cl <- split(seq_along(ids), root)
    cl <- cl[lengths(cl) > 1]
    cl[order(vapply(cl, min, 1L))]
}

draw_polygenic <- function(ids, rel, clusters, notes) {
    # u ~ N(0, K), K = 2 Phi with 1 on the diagonal; block-diagonal by cluster
    u <- rnorm(length(ids))
    for (ci in seq_along(clusters)) {
        idx <- clusters[[ci]]; m <- length(idx)
        K <- diag(m)
        sub <- rel[x %chin% ids[idx] & y %chin% ids[idx]]
        ia <- match(sub$x, ids[idx]); ib <- match(sub$y, ids[idx])
        K[cbind(ia, ib)] <- 2 * sub$kin; K[cbind(ib, ia)] <- 2 * sub$kin
        R <- tryCatch(chol(K), error = function(e) NULL)
        if (is.null(R)) {
            if (!requireNamespace("Matrix", quietly = TRUE))
                refuse("a family cluster's kinship block is not positive definite and the R package Matrix (nearPD) is not installed")
            K2 <- as.matrix(Matrix::nearPD(K, corr = TRUE)$mat)
            R <- chol(K2)
            notes$nearpd <- c(notes$nearpd, sprintf("cluster %d (%d samples, first %s): not positive definite; nearest PD used (max change %.3g)",
                                                    ci, m, ids[idx[1]], max(abs(K2 - K))))
        }
        u[idx] <- as.vector(crossprod(R, u[idx]))
    }
    u
}

# ---------------------------------------------------------------------------- event model
event_times <- function(lam, eta_R, E, C, shapes) {
    TR <- (E$R / (lam[["R"]] * exp(eta_R)))^(1 / shapes$R)
    TD <- E$D / lam[["D"]]
    TS <- E$S / lam[["S"]]
    TPR <- E$PR / lam[["PR"]]
    list(TR = TR, TD = TD, TS = TS, TPR = TPR)
}
event_shares <- function(tt, C) {
    # D is death in remission as the FIRST event (the meaning --death-in-remission documents and EFS_TYPE
    # reports): a death in remission after a second malignancy is an EFS second malignancy, not a D. OS counts
    # every death, in remission (first event or not) or after relapse.
    rel <- tt$TR < pmin(tt$TD, C)
    died_rem <- tt$TD < pmin(tt$TR, C)
    dir <- tt$TD < pmin(tt$TR, tt$TS, C)
    smn <- tt$TS < pmin(tt$TR, tt$TD, C)
    os <- died_rem | (rel & tt$TR + tt$TPR < C)
    c(R = mean(rel), D = mean(dir), S = mean(smn), OS = mean(os))
}
calibrate <- function(target, eta_R, E, C, shapes, notes) {
    lam <- c(R = target[["R"]], D = target[["D"]], S = target[["S"]], PR = 1)
    solve1 <- function(k, which_share) {
        f <- function(loglam) { l <- lam; l[[k]] <- exp(loglam); event_shares(event_times(l, eta_R, E, C, shapes), C)[[which_share]] - target[[which_share]] }
        lo <- -25; hi <- 12
        if (f(lo) > 0 || f(hi) < 0) refuse("calibration: the target share ", which_share, " = ", target[[which_share]],
                                           " cannot be reached with the other targets and the follow-up given (",
                                           "reachable: ", signif(f(lo) + target[[which_share]], 3), " to ", signif(f(hi) + target[[which_share]], 3), ")")
        exp(uniroot(f, c(lo, hi), tol = 1e-10)$root)
    }
    # relapse, death in remission and second malignancy compete: solve each given the others until all three hold
    lam[["PR"]] <- 1e-12
    for (it in 1:100) {
        for (k in c("R", "D", "S")) lam[[k]] <- solve1(k, k)
        sh <- event_shares(event_times(lam, eta_R, E, C, shapes), C)
        if (max(abs(sh[c("R", "D", "S")] - target[c("R", "D", "S")])) < 2e-5) break
    }
    if (it == 100) refuse("calibration did not converge for relapse / death in remission / second malignancy")
    # deaths after relapse: the rest of the OS target
    lo_os <- sh[["OS"]]
    if (target[["OS"]] < lo_os) refuse("--os-events ", target[["OS"]], " is below the death-in-remission share (", signif(lo_os, 3),
                                       "): every OS event can not be fewer than the deaths in remission")
    lam[["PR"]] <- solve1("PR", "OS")
    lam
}

# ---------------------------------------------------------------------------- helpers
rtrunc_norm <- function(n, mean, sd, lo, hi) {
    a <- pnorm(lo, mean, sd); b <- pnorm(hi, mean, sd)
    qnorm(a + runif(n) * (b - a), mean, sd)
}
draw_age <- function(n, shape, scale, lo, hi) {
    # (lo + Gamma(shape, scale)), redrawn until below hi: right-skewed, mode lo + (shape - 1) scale
    a <- lo + rgamma(n, shape = shape, scale = scale)
    while (any(bad <- a >= hi)) a[bad] <- lo + rgamma(sum(bad), shape = shape, scale = scale)
    a
}
parse_named <- function(s, what) {
    if (is.null(s) || !nzchar(s)) return(setNames(numeric(0), character(0)))
    parts <- trimws(strsplit(s, ",", fixed = TRUE)[[1]])
    kv <- strsplit(parts, "=", fixed = TRUE)
    if (any(lengths(kv) != 2)) refuse(what, ": expected NAME=VALUE,NAME=VALUE (got '", s, "')")
    v <- suppressWarnings(as.numeric(vapply(kv, `[`, "", 2)))
    if (anyNA(v) || any(v <= 0)) refuse(what, ": every value must be a positive number (got '", s, "')")
    setNames(v, trimws(vapply(kv, `[`, "", 1)))
}
git_commit <- function(dir) {
    sha <- tryCatch(suppressWarnings(system2("git", c("-C", shQuote(dir), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)),
                    error = function(e) character(0))
    if (length(sha) != 1 || !grepl("^[0-9a-f]{40}$", sha)) return("unknown (not a git checkout)")
    st <- tryCatch(suppressWarnings(system2("git", c("-C", shQuote(dir), "status", "--porcelain", "--untracked-files=no"), stdout = TRUE, stderr = FALSE)),
                   error = function(e) character(0))
    if (length(st)) paste0(sha, "+dirty") else sha
}
# A small JSON writer (the gwas-r env does not list jsonlite): a named list is an object, an unnamed list or a
# vector of length other than 1 an array, NULL / NA / a non-finite number null
json_str <- function(s) {
    s <- gsub("\\", "\\\\", s, fixed = TRUE); s <- gsub("\"", "\\\"", s, fixed = TRUE)
    s <- gsub("\n", "\\n", s, fixed = TRUE); s <- gsub("\t", "\\t", s, fixed = TRUE)
    paste0("\"", s, "\"")
}
json_scalar <- function(v) {
    if (is.na(v)) return("null")
    if (is.logical(v)) return(if (v) "true" else "false")
    if (is.numeric(v)) return(if (is.finite(v)) format(v, digits = 15) else "null")
    json_str(as.character(v))
}
to_json <- function(x, ind = "") {
    nxt <- paste0(ind, "  ")
    if (is.null(x)) return("null")
    if (!is.list(x) && !is.null(names(x)) && length(x) > 0) x <- as.list(x)
    if (is.list(x)) {
        if (length(x) == 0) return(if (is.null(names(x))) "[]" else "{}")
        body <- vapply(x, to_json, "", ind = nxt)
        if (!is.null(names(x)) && all(nzchar(names(x))))
            return(paste0("{\n", paste0(nxt, json_str(names(x)), ": ", body, collapse = ",\n"), "\n", ind, "}"))
        return(paste0("[\n", paste0(nxt, body, collapse = ",\n"), "\n", ind, "]"))
    }
    if (length(x) == 1) return(json_scalar(x))
    paste0("[", paste(vapply(x, json_scalar, ""), collapse = ", "), "]")
}
dec_year <- function(s, end = FALSE) {
    # "YYYY", "YYYY-MM" or "YYYY-MM-DD" -> decimal year; end = TRUE gives the end of that year or month (the
    # study_periods.tsv ends are inclusive)
    s <- trimws(as.character(s))
    y <- suppressWarnings(as.integer(substr(s, 1, 4)))
    m <- suppressWarnings(ifelse(nchar(s) >= 7, as.integer(substr(s, 6, 7)), NA_integer_))
    d <- suppressWarnings(ifelse(nchar(s) >= 10, as.integer(substr(s, 9, 10)), NA_integer_))
    out <- ifelse(is.na(m), y + end, y + (m - 1 + end) / 12)
    ifelse(!is.na(d) & !is.na(m), y + (m - 1) / 12 + (d - 1 + end) / (12 * 30.4375), out)
}
parse_range <- function(s, what) {
    v <- suppressWarnings(as.numeric(trimws(strsplit(s, ",", fixed = TRUE)[[1]])))
    if (length(v) != 2 || anyNA(v) || v[1] < 0 || v[2] > 1 || v[1] > v[2]) refuse(what, ": expected LOW,HIGH with 0 <= LOW <= HIGH <= 1 (got '", s, "')")
    v
}
mrd_level4 <- function(pct)as.integer(ifelse(pct < 0.01, 1L, ifelse(pct < 0.1, 2L, ifelse(pct < 1, 3L, 4L))))

# ---------------------------------------------------------------------------- all-or-nothing write
# Every output is written into one staging directory beside the outputs (<out>.partial.<pid>/), then moved into
# place. Before anything is written, each final path is checked (a directory there, or an unwritable folder, is
# refused). Any earlier output of the same name is first moved into the staging directory; if any move fails,
# the files already moved in are removed and the earlier ones put back, so the folder holds either the complete
# new set or exactly what it held before. The staging directory is removed on every exit R sees. A process killed
# outright (SIGKILL, a Slurm time limit) can leave <out>.partial.<pid>/ behind: it is never read and can be
# deleted; the final names are never half-written.
# SYNTH_CLINICAL_TEST_FAIL_MOVE=<k> (tests only) makes the k-th move into place fail, to exercise the rollback.
commit_outputs <- function(final, out, writers) {
    odir <- dirname(out)
    dir.create(odir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(odir)) refuse("cannot create the output folder ", odir)
    if (file.access(odir, 2) != 0) refuse("the output folder ", odir, " is not writable")
    isdir <- dir.exists(final)
    if (any(isdir)) refuse("an output path is a directory: ", paste(final[isdir], collapse = ", "), "; nothing written")
    stage <- paste0(out, ".partial.", Sys.getpid())
    unlink(stage, recursive = TRUE)
    if (!dir.create(stage, showWarnings = FALSE)) refuse("cannot create the staging folder ", stage)
    on.exit(unlink(stage, recursive = TRUE), add = TRUE)
    tmp <- setNames(file.path(stage, basename(final)), names(final))
    for (k in names(final)) writers[[k]](tmp[[k]])
    fail_at <- suppressWarnings(as.integer(Sys.getenv("SYNTH_CLINICAL_TEST_FAIL_MOVE", "0")))
    backed <- character(0); moved <- character(0); i <- 0L; why <- NULL
    for (k in names(final)) {
        i <- i + 1L
        if (file.exists(final[[k]])) {
            bk <- file.path(stage, paste0(basename(final[[k]]), ".previous"))
            if (!file.rename(final[[k]], bk)) { why <- paste0("could not set aside the earlier ", final[[k]]); break }
            backed[[k]] <- bk
        }
        if (identical(i, fail_at) || !file.rename(tmp[[k]], final[[k]])) { why <- paste0("could not move ", tmp[[k]], " to ", final[[k]]); break }
        moved <- c(moved, k)
    }
    if (!is.null(why)) {
        for (k in moved) unlink(final[[k]])
        lost <- character(0)
        for (k in names(backed)) if (!file.rename(backed[[k]], final[[k]])) lost <- c(lost, final[[k]])
        if (length(lost)) {
            on.exit(NULL)       # keep the staging folder: it holds the earlier outputs that could not be put back
            refuse(why, "; the new outputs were removed, but these earlier outputs could not be put back and are in ", stage, ": ",
                   paste(lost, collapse = ", "))
        }
        refuse(why, "; nothing changed: the new outputs were removed and any earlier ones put back")
    }
    invisible(TRUE)
}

# ---------------------------------------------------------------------------- main
main <- function(argv) {
    opt <- parse_args(OptionParser(usage = "Rscript bin/make_synthetic_clinical.R --samples F --groups F --seed N --out PREFIX [options]",
      description = paste("SYNTHETIC - NOT CLINICAL DATA: a synthetic phenotype + covariate file matched to a genotype set's IDs,",
                          "for benchmarking the GWAS pipeline. docs/SYNTHETIC_CLINICAL.md."),
      option_list = list(
        make_option("--samples", type = "character", help = "the sample IDs: a .fam (IID = column 2), a .psam, or a table with an IID, sample or sample_id column"),
        make_option("--samples-no-header", action = "store_true", default = FALSE, help = "--samples is a header-less list, one ID per line"),
        make_option("--groups", type = "character", help = "GrafAnc groups: cohort_strata_major.tsv, GrafAnc output (grafanc_cohort.txt), or the handoff's strata.tsv / ancestry_calls.tsv"),
        make_option("--kinship", type = "character", default = NULL, help = "plink2 / KING .kin0 (IID1|ID1, IID2|ID2, KINSHIP); without it everyone is unrelated"),
        make_option("--seed", type = "integer", default = NULL, help = "RNG seed (required; recorded)"),
        make_option("--mode", type = "character", default = "null", help = "null (no genetic effect) | planted (not implemented) [default: %default]"),
        make_option("--causal", type = "character", default = NULL, help = "--mode planted only (not implemented)"),
        make_option("--out", type = "character", help = "output prefix"),
        make_option("--os-events", type = "double", default = 0.10, help = "share with an observed death [default: %default]"),
        make_option("--relapse", type = "double", default = 0.15, help = "share with an observed relapse (owner: 0.15, 10 Dec; range 0.14-0.18) [default: %default]"),
        make_option("--relapse-range", type = "character", default = "0.14,0.18", help = "owner's range for the realised relapse share: a run outside it is WARNED about (not refused) [default: %default]"),
        make_option("--death-in-remission", type = "double", default = 0.02, help = "share whose first event is death in remission [default: %default]"),
        make_option("--second-malignancy", type = "double", default = 0.01, help = "share whose first event is a second malignancy [default: %default]"),
        make_option("--mrd-pos", type = "double", default = 0.26, help = "share end-of-induction MRD >= 0.01 %% (owner 0.25-0.27) [default: %default]"),
        make_option("--mrd-exact", action = "store_true", default = FALSE, help = "MRD_POS on exactly round(--mrd-pos x N) samples (the highest liabilities) instead of a threshold draw, so the realised share is the target up to rounding"),
        make_option("--mrd-range", type = "character", default = "0.25,0.27", help = "owner's range for the realised MRD-positive share: a run outside it is WARNED about (not refused) [default: %default]"),
        make_option("--mrd-log10-mean", type = "double", default = -1.0, help = "MRD positives: mean of log10(MRD %%), truncated normal on [-2, 2] [default: %default]"),
        make_option("--mrd-log10-sd", type = "double", default = 0.8, help = "MRD positives: sd of log10(MRD %%) [default: %default]"),
        make_option("--mrd-hr", type = "double", default = 3, help = "relapse hazard ratio, MRD positive vs negative [default: %default]"),
        make_option("--relapse-shape", type = "double", default = 0.8, help = "Weibull shape of the relapse time (< 1: hazard falling with time) [default: %default]"),
        make_option("--fu-min", type = "double", default = 2, help = "follow-up from diagnosis, Uniform lower end, years [default: %default]"),
        make_option("--fu-max", type = "double", default = 10, help = "follow-up from diagnosis, Uniform upper end, years [default: %default]"),
        make_option("--data-freeze", type = "character", default = "2026-12-01",
                    help = "data freeze (YYYY-MM-DD): follow-up ends here at the latest, and diagnoses are drawn no later than --fu-min years before it [default: %default]"),
        make_option("--eoi-days", type = "character", default = "COG_P9900=29,COG_AALL0232_0331=29,SJ_TXV=46,REDIAL=29",
                    help = "end of induction (eoi_day), days from diagnosis, by study: the protocol day (EOI_PROTOCOL_DAY of config/gwas_settings.txt); events start after it [default: %default]"),
        make_option("--eoi-day", type = "double", default = 29, help = "eoi_day of a study --eoi-days does not name [default: %default]"),
        make_option("--h2-poly", type = "double", default = 0.2, help = "variance of the polygenic background shared by relatives (2*kinship) on each trait's scale [default: %default]"),
        make_option("--kin-min", type = "double", default = KIN_3RD, help = "kinship from which a pair shares the polygenic background [default: %default]"),
        make_option("--group-relapse-hr", type = "character", default = "", help = "OFF by default. Non-genetic baseline relapse hazard ratio by GrafAnc group, e.g. 'Latin American 1=1.5,Native American=1.8' (others 1)"),
        make_option("--sex-female", type = "double", default = 0.5, help = "share female (sex 2; 1 = male, the README's coding) [default: %default]"),
        make_option("--age-shape", type = "double", default = 2, help = "age at diagnosis: 1 + Gamma(shape, scale) years, below 18 [default: %default]"),
        make_option("--age-scale", type = "double", default = 2.5, help = "age at diagnosis: Gamma scale [default: %default]"),
        make_option("--age-min", type = "double", default = 1, help = "[default: %default]"),
        make_option("--age-max", type = "double", default = 18, help = "[default: %default]"),
        make_option("--studies", type = "character", default = "COG_P9900=0.25,COG_AALL0232_0331=0.35,SJ_TXV=0.10,REDIAL=0.30",
                    help = "study groups and their shares (the contract's study_group values) [default: %default]"),
        make_option("--study-periods", type = "character", default = NULL,
                    help = "study_group enrol_start enrol_end table (a year of diagnosis is drawn in it) [default: the repo's config/study_periods.tsv]"),
        make_option("--period-breaks", type = "character", default = "2000,2005,2010,2015,2020", help = "enrolment_period bins, start years [default: %default]"),
        make_option("--n-tests", type = "double", default = 1e6, help = "number of tests for the expected false positives [default: %default]"),
        make_option("--min-events-grade", type = "integer", default = 20, help = "a cell is flagged gradeable when its smallest event count reaches this [default: %default]"),
        make_option("--suppress-small", action = "store_true", default = FALSE, help = "blank counts of 1 to --small-max in counts_by_group.tsv"),
        make_option("--small-max", type = "integer", default = 20, help = "[default: %default]"),
        make_option("--calib-n", type = "integer", default = 200000, help = "Monte Carlo population for the rate calibration [default: %default]")
      )), args = argv, convert_hyphens_to_underscores = TRUE)

    if (is.null(opt$seed)) refuse("--seed is required (it is recorded with the output)")
    if (!opt$mode %in% c("null", "planted")) refuse("--mode must be null or planted (got '", opt$mode, "')")
    if (opt$mode == "planted") {
        message("ERROR: --mode planted is not implemented. It needs a causal table (ID CHR POS A1 and per-ancestry effects) ",
                "and a dosage reader; use --mode null (no genetic effect) for now.")
        quit(status = 2)
    }
    for (f in c("samples", "groups", "out")) if (is.null(opt[[f]])) refuse("--", f, " is required")
    for (f in c("os_events", "relapse", "death_in_remission", "second_malignancy", "mrd_pos"))
        if (!(opt[[f]] > 0 && opt[[f]] < 1)) refuse("--", gsub("_", "-", f), " must be between 0 and 1 (got ", opt[[f]], ")")
    if (!(opt$h2_poly >= 0 && opt$h2_poly < 1)) refuse("--h2-poly must be in [0, 1)")
    if (!(opt$fu_min > 0 && opt$fu_max > opt$fu_min)) refuse("--fu-min must be > 0 and below --fu-max")
    if (opt$mrd_hr <= 0 || opt$relapse_shape <= 0 || opt$mrd_log10_sd <= 0) refuse("--mrd-hr, --relapse-shape and --mrd-log10-sd must be positive")

    script_dir <- local({
        f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
        if (length(f)) dirname(normalizePath(f[1])) else getwd()
    })
    repo <- dirname(script_dir)
    commit <- git_commit(repo)
    if (is.null(opt$study_periods)) opt$study_periods <- file.path(repo, "config", "study_periods.tsv")
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    notes <- new.env(); notes$nearpd <- character(0)

    # ---- inputs
    S <- read_samples(opt$samples, opt$samples_no_header)
    ids <- S$ids; n <- length(ids)
    note("samples: ", n, " from ", opt$samples, " [", S$how, "]")
    G <- read_groups(opt$groups)
    note("groups: ", opt$groups, " read as ", G$format)
    grp <- G$tab$group[match(ids, G$tab$id)]
    no_group <- ids[is.na(grp)]
    extra_group <- sum(!G$tab$id %chin% ids)
    if (length(no_group)) note("WARNING: ", length(no_group), " sample(s) have no GrafAnc group (group NA): ",
                               paste(head(no_group, 10), collapse = ", "), if (length(no_group) > 10) ", ...")
    if (extra_group) note("note: ", extra_group, " ID(s) of --groups are not in --samples; ignored")
    kin_info <- list(file = NULL)
    pairs <- data.table(x = character(0), y = character(0), kin = numeric(0))
    if (!is.null(opt$kinship)) {
        K <- read_kinship(opt$kinship, ids); pairs <- K$pairs; kin_info <- c(list(file = opt$kinship), K$info)
        note("kinship: ", nrow(pairs), " pairs among the samples; ", sum(pairs$kin >= KIN_3RD), " >= ", KIN_3RD, ", ",
             sum(pairs$kin >= KIN_1ST), " >= ", KIN_1ST)
    } else note("kinship: none given; everyone is taken as unrelated (no shared polygenic background, N_eff = N)")
    studies <- parse_named(opt$studies, "--studies")
    if (!length(studies)) refuse("--studies is empty")
    if (!file.exists(opt$study_periods)) refuse("--study-periods ", opt$study_periods, " does not exist")
    per_lines <- grep("^#", readLines(opt$study_periods), value = TRUE, invert = TRUE)     # '#' lines are comments
    per <- fread(text = per_lines[nzchar(per_lines)], colClasses = "character", sep = "\t")
    if (!all(c("study_group", "enrol_start", "enrol_end") %in% names(per))) refuse("--study-periods ", opt$study_periods, ": needs study_group enrol_start enrol_end")
    miss <- setdiff(names(studies), per$study_group)
    if (length(miss)) refuse("--studies names ", paste(miss, collapse = ", "), ", not in --study-periods ", opt$study_periods)
    breaks <- suppressWarnings(as.integer(strsplit(opt$period_breaks, ",")[[1]]))
    if (anyNA(breaks) || is.unsorted(breaks, strictly = TRUE)) refuse("--period-breaks must be increasing years")
    ghr <- parse_named(opt$group_relapse_hr, "--group-relapse-hr")
    if (length(ghr)) {
        bad <- setdiff(names(ghr), unique(na.omit(grp)))
        if (length(bad)) refuse("--group-relapse-hr names group(s) not in the cohort: ", paste(bad, collapse = ", "),
                                " (groups: ", paste(sort(unique(na.omit(grp))), collapse = ", "), ")")
    }
    rng_rel <- parse_range(opt$relapse_range, "--relapse-range"); rng_mrd <- parse_range(opt$mrd_range, "--mrd-range")
    eoid <- parse_named(opt$eoi_days, "--eoi-days")
    eoi_of <- function(st) { v <- rep(opt$eoi_day, length(st)); m <- match(st, names(eoid)); v[!is.na(m)] <- eoid[m[!is.na(m)]]; unname(v) }
    if (opt$fu_min * 365.25 <= max(eoi_of(names(studies)))) refuse("--fu-min must be after the end of induction (--eoi-days / --eoi-day)")
    # diagnosis window per study: its enrolment period, ended --fu-min years before the data freeze so that everyone
    # has at least --fu-min years of follow-up and nobody is followed past the freeze
    freeze_d <- suppressWarnings(as.Date(opt$data_freeze))
    if (is.na(freeze_d)) refuse("--data-freeze must be a date YYYY-MM-DD (got '", opt$data_freeze, "')")
    freeze <- dec_year(format(freeze_d, "%Y-%m-%d"))
    ps0 <- per[match(names(studies), per$study_group)]
    win <- data.table(study = names(studies), w0 = dec_year(ps0$enrol_start), end = dec_year(ps0$enrol_end, end = TRUE))
    if (anyNA(win$w0) || anyNA(win$end)) refuse("--study-periods ", opt$study_periods, ": enrol_start / enrol_end must be YYYY or YYYY-MM")
    win[, w1 := pmin(end, freeze - opt$fu_min)]
    if (any(win$w1 <= win$w0)) refuse("--data-freeze ", opt$data_freeze, " minus --fu-min ", opt$fu_min, " years is before the enrolment start of: ",
                                     paste(win[w1 <= w0, study], collapse = ", "))
    if (any(win$w1 < win$end)) note("diagnosis dates end ", opt$fu_min, " years before the data freeze ", opt$data_freeze, " for: ",
                                    paste(sprintf("%s (enrolment to %.2f, drawn to %.2f)", win[w1 < end, study], win[w1 < end, end], win[w1 < end, w1]), collapse = ", "))
    draw_followup <- function(st) {
        # diagnosis date uniform in the study's window; follow-up Uniform(fu_min, fu_max) years, cut at the freeze;
        # returned as C in years from EOI
        m <- match(st, win$study)
        dx <- win$w0[m] + runif(length(st)) * (win$w1[m] - win$w0[m])
        fu <- runif(length(st), opt$fu_min, opt$fu_max)
        list(dx = dx, capped = fu > freeze - dx, C = pmin(fu, freeze - dx) - eoi_of(st) / 365.25)
    }
    group_loghr <- function(g) { v <- rep(0, length(g)); if (length(ghr)) { m <- match(g, names(ghr)); v[!is.na(m)] <- log(ghr[m[!is.na(m)]]) }; v }

    # ---- calibration on a Monte Carlo population (its own stream)
    set.seed(opt$seed); calib_seed <- sample.int(.Machine$integer.max, 1)
    set.seed(calib_seed)
    Np <- opt$calib_n
    h <- opt$h2_poly
    lp_mrd <- sqrt(h) * rnorm(Np) + sqrt(1 - h) * rnorm(Np)
    mrd_p <- as.integer(lp_mrd > qnorm(1 - opt$mrd_pos))
    g_p <- grp[sample.int(n, Np, replace = TRUE)]            # the cohort's own group mix
    eta_p <- log(opt$mrd_hr) * mrd_p + sqrt(h) * rnorm(Np) + group_loghr(g_p)
    st_p <- names(studies)[sample.int(length(studies), Np, replace = TRUE, prob = studies / sum(studies))]
    C_p <- draw_followup(st_p)$C
    E_p <- list(R = rexp(Np), D = rexp(Np), S = rexp(Np), PR = rexp(Np))
    shapes <- list(R = opt$relapse_shape)
    target <- c(R = opt$relapse, D = opt$death_in_remission, S = opt$second_malignancy, OS = opt$os_events)
    lam <- calibrate(target, eta_p, E_p, C_p, shapes, notes)
    calib_sh <- event_shares(event_times(lam, eta_p, E_p, C_p, shapes), C_p)
    note(sprintf("calibrated (years from EOI): lambda_relapse %.4g (Weibull shape %.2f), lambda_death_in_remission %.4g, lambda_second_malignancy %.4g, lambda_death_after_relapse %.4g",
                 lam[["R"]], opt$relapse_shape, lam[["D"]], lam[["S"]], lam[["PR"]]))
    rm(lp_mrd, mrd_p, g_p, st_p, eta_p, C_p, E_p)

    # ---- the cohort (seeded stream, in --samples order)
    set.seed(opt$seed)
    invisible(sample.int(.Machine$integer.max, 1))      # the calibration seed's draw, so the cohort stream follows it
    rel <- pairs[kin >= opt$kin_min]
    clusters <- clusters_of(ids, rel)
    note("families (pairs >= ", opt$kin_min, "): ", length(clusters), " cluster(s) of 2 or more, ", sum(lengths(clusters)),
         " samples, largest ", if (length(clusters)) max(lengths(clusters)) else 0)
    u_mrd <- draw_polygenic(ids, rel, clusters, notes)
    u_rel <- draw_polygenic(ids, rel, clusters, notes)
    u_qt <- draw_polygenic(ids, rel, clusters, notes)
    if (length(notes$nearpd)) for (s in unique(notes$nearpd)) note("note: ", s)
    lia_mrd <- sqrt(h) * u_mrd + sqrt(1 - h) * rnorm(n)
    MRD_POS <- if (opt$mrd_exact) as.integer(rank(-lia_mrd, ties.method = "first") <= round(opt$mrd_pos * n))
               else as.integer(lia_mrd > qnorm(1 - opt$mrd_pos))
    log10_pos <- rtrunc_norm(n, opt$mrd_log10_mean, opt$mrd_log10_sd, -2, 2)
    log10_neg <- runif(n, -4, -2)
    MRD_PCT <- ifelse(MRD_POS == 1, 10^log10_pos, 10^log10_neg)
    MRD_PCT <- ifelse(MRD_POS == 1, pmax(MRD_PCT, 0.01), pmin(MRD_PCT, 0.0099))
    QT <- sqrt(h) * u_qt + sqrt(1 - h) * rnorm(n)
    sex <- ifelse(runif(n) < opt$sex_female, 2L, 1L)
    age <- round(draw_age(n, opt$age_shape, opt$age_scale, opt$age_min, opt$age_max), 2)
    study <- names(studies)[sample.int(length(studies), n, replace = TRUE, prob = studies / sum(studies))]
    eoi <- eoi_of(study)
    fp <- draw_followup(study)
    C <- fp$C
    note(sprintf("follow-up cut at the data freeze %s for %d sample(s) (%.1f %%)", opt$data_freeze, sum(fp$capped), 100 * mean(fp$capped)))
    E <- list(R = rexp(n), D = rexp(n), S = rexp(n), PR = rexp(n))
    eta <- log(opt$mrd_hr) * MRD_POS + sqrt(h) * u_rel + group_loghr(grp)
    tt <- event_times(lam, eta, E, C, shapes)
    relapsed <- tt$TR < pmin(tt$TD, C)
    dir <- tt$TD < pmin(tt$TR, C)
    smn_first <- tt$TS < pmin(tt$TR, tt$TD, C)
    death_t <- ifelse(tt$TD < tt$TR, tt$TD, tt$TR + tt$TPR)
    os_event <- as.integer(death_t < C)
    os_t <- pmin(death_t, C)
    rel_t <- ifelse(relapsed, tt$TR, pmin(ifelse(tt$TD < tt$TR, tt$TD, Inf), C))
    efs_first <- pmin(tt$TR, tt$TD, tt$TS)
    efs_event <- as.integer(efs_first < C)
    efs_t <- pmin(efs_first, C)
    efs_type <- ifelse(efs_event == 0, "none", ifelse(efs_first == tt$TR, "relapse", ifelse(efs_first == tt$TD, "death_in_remission", "second_malignancy")))
    days <- function(t_eoi) round(eoi + t_eoi * 365.25, 2)
    dx_year <- floor(fp$dx)
    lab <- c(sprintf("%d-%d", head(breaks, -1), tail(breaks, -1) - 1), sprintf("%d+", tail(breaks, 1)))
    bin <- findInterval(dx_year, breaks)
    enrol <- ifelse(bin == 0, sprintf("before_%d", breaks[1]), lab[pmax(bin, 1)])
    wbc <- round(pmin(pmax(rnorm(n, 1.0, 0.6), -0.5), 3), 3)
    cyto <- sample(c("favorable", "neutral", "unfavorable"), n, replace = TRUE, prob = c(0.35, 0.45, 0.20))

    ph <- data.table(FID = S$fid, IID = ids, OS_TIME = days(os_t), OS_EVENT = os_event, EFS_TIME = days(efs_t), EFS_EVENT = efs_event,
                     EFS_TYPE = efs_type, RELAPSE_TIME = days(rel_t), RELAPSE_EVENT = as.integer(relapsed),
                     MRD_PCT = signif(MRD_PCT, 4), MRD_BELOW_LOD = 1L - MRD_POS, MRD_POS = MRD_POS, QT = round(QT, 5))
    cv <- data.table(IID = ids, sex = sex, age_at_diagnosis = age, study = study, enrolment_period = enrol, GRAFANC_GROUP = grp)
    ho <- data.table(FID = S$fid, IID = ids, sample_id = ids, mrd = MRD_POS, mrd_level = mrd_level4(ph$MRD_PCT), eoi_day = eoi,
                     efs_time = ph$EFS_TIME, efs_event = efs_event, os_time = ph$OS_TIME, os_event = os_event,
                     protocol = study, study_group = study, sex = sex, age_at_diagnosis = age, wbc_dx_log10 = wbc, cyto_risk = cyto)

    # ---- counts by group
    cell <- function(lab, sel) {
        idg <- ids[sel]
        pr <- pairs[x %chin% idg & y %chin% idg]
        pos <- ph$MRD_PCT[sel & MRD_POS == 1]
        q <- if (length(pos)) quantile(pos, c(0.1, 0.5, 0.9), names = FALSE, type = 7) else rep(NA_real_, 3)
        ev <- c(sum(os_event[sel]), sum(efs_event[sel]), sum(relapsed[sel]), sum(MRD_POS[sel]), sum(1L - MRD_POS[sel]))
        ne <- n_eff(idg, pairs)
        data.table(GRAFANC_GROUP = lab, N = sum(sel), N_PAIRS_KIN_0442 = sum(pr$kin >= KIN_3RD), N_PAIRS_KIN_177 = sum(pr$kin >= KIN_1ST),
                   N_EFF = round(ne, 1), N_EFF_RATIO = if (sum(sel)) round(ne / sum(sel), 3) else NA_real_,
                   OS_EVENTS = ev[1], EFS_EVENTS = ev[2], RELAPSE_EVENTS = ev[3],
                   EFS_RELAPSE = sum(efs_type[sel] == "relapse"), EFS_DEATH_IN_REMISSION = sum(efs_type[sel] == "death_in_remission"),
                   EFS_SECOND_MALIGNANCY = sum(efs_type[sel] == "second_malignancy"),
                   MRD_POS = ev[4], MRD_PCT_POS_Q10 = signif(q[1], 3), MRD_PCT_POS_Q50 = signif(q[2], 3), MRD_PCT_POS_Q90 = signif(q[3], 3),
                   MIN_EVENTS = min(ev), GRADEABLE = as.integer(min(ev) >= opt$min_events_grade))
    }
    glev <- sort(unique(na.omit(grp)))
    gx <- grp[match(pairs$x, ids)]; gy <- grp[match(pairs$y, ids)]
    n_cross <- sum(is.na(gx) | is.na(gy) | gx != gy)
    if (n_cross) note("note: ", n_cross, " kinship pair(s) join two different groups (or a sample without one): they count in OVERALL only")
    cnt <- rbindlist(c(lapply(glev, function(g) cell(g, !is.na(grp) & grp == g)),
                       if (anyNA(grp)) list(cell("NA (no group)", is.na(grp))),
                       list(cell("OVERALL", rep(TRUE, n)))))
    for (a in c(1e-4, 1e-5, 1e-6)) cnt[, (sprintf("EXP_FP_%s", format(a, scientific = TRUE))) := opt$n_tests * a]
    if (opt$suppress_small) {
        cc <- c("N", "N_PAIRS_KIN_0442", "N_PAIRS_KIN_177", "OS_EVENTS", "EFS_EVENTS", "RELAPSE_EVENTS", "EFS_RELAPSE",
                "EFS_DEATH_IN_REMISSION", "EFS_SECOND_MALIGNANCY", "MRD_POS", "MIN_EVENTS")
        small <- function(v) !is.na(v) & v >= 1 & v <= opt$small_max
        cnt <- cnt[, lapply(.SD, as.character)]
        for (j in seq_len(nrow(cnt))) {
            nsm <- small(as.numeric(cnt$N[j])); psm <- small(as.numeric(cnt$MRD_POS[j]))
            for (c0 in cc) if (small(as.numeric(cnt[[c0]][j]))) set(cnt, j, c0, "")
            if (nsm) for (c0 in c("N_EFF", "N_EFF_RATIO")) set(cnt, j, c0, "")
            if (psm) for (c0 in c("MRD_PCT_POS_Q10", "MRD_PCT_POS_Q50", "MRD_PCT_POS_Q90")) set(cnt, j, c0, "")
        }
    }

    realised <- c(relapse = mean(relapsed), death_in_remission = mean(dir), second_malignancy = mean(smn_first),
                  os_events = mean(os_event), efs_events = mean(efs_event), mrd_pos = mean(MRD_POS))
    note(sprintf("realised: OS %.3f (target %.3f), relapse %.3f (%.3f), death in remission %.3f (%.3f), second malignancy %.3f (%.3f), EFS %.3f, MRD positive %.3f (%.3f)",
                 realised[["os_events"]], opt$os_events, realised[["relapse"]], opt$relapse, realised[["death_in_remission"]], opt$death_in_remission,
                 realised[["second_malignancy"]], opt$second_malignancy, realised[["efs_events"]], realised[["mrd_pos"]], opt$mrd_pos))

    out_of_range <- character(0)
    for (rr in list(list("relapse", realised[["relapse"]], rng_rel, "--relapse-range"), list("MRD positive", realised[["mrd_pos"]], rng_mrd, "--mrd-range")))
        if (rr[[2]] < rr[[3]][1] || rr[[2]] > rr[[3]][2]) {
            out_of_range <- c(out_of_range, sprintf("realised %s share %.4f is outside the owner's range %s-%s (%s): within sampling error of the target, but re-draw with another --seed if every cohort must fall in the range%s",
                                                    rr[[1]], rr[[2]], rr[[3]][1], rr[[3]][2], rr[[4]], if (rr[[1]] == "MRD positive" && !opt$mrd_exact) ", or use --mrd-exact" else ""))
            note("WARNING: ", tail(out_of_range, 1))
        }

    # ---- params
    md5 <- function(f) if (!is.null(f) && file.exists(f)) unname(tools::md5sum(f)) else NULL
    inputs <- list(samples = list(path = opt$samples, md5 = md5(opt$samples), read_as = S$how),
                   groups = list(path = opt$groups, md5 = md5(opt$groups), read_as = G$format),
                   kinship = if (!is.null(opt$kinship)) list(path = opt$kinship, md5 = md5(opt$kinship)) else NULL,
                   study_periods = list(path = opt$study_periods, md5 = md5(opt$study_periods)))
    params <- list(
        banner = SYNTHETIC_BANNER, generator = "bin/make_synthetic_clinical.R", commit = commit, seed = opt$seed,
        calibration_seed = calib_seed, created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
        r_version = R.version.string, data.table = as.character(packageVersion("data.table")),
        mode = opt$mode, n_samples = n, inputs = inputs,
        settings = opt[setdiff(names(opt), c("help", "samples", "groups", "kinship", "study_periods"))],
        targets = as.list(target), calibrated_rates_per_year_from_eoi = as.list(lam),
        calibration_population_shares = as.list(calib_sh), realised_shares = as.list(realised),
        samples_without_group = list(n = length(no_group), first = head(no_group, 20)),
        group_ids_not_in_samples = extra_group, kinship = kin_info,
        families = list(n_clusters = length(clusters), n_samples = sum(lengths(clusters)),
                        largest = if (length(clusters)) max(lengths(clusters)) else 0L),
        notes = unique(notes$nearpd), realised_outside_owner_range = out_of_range,
        diagnosis_windows = lapply(split(win, by = "study"), function(w) list(from = w$w0, to = w$w1, enrolment_end = w$end)),
        data_freeze = opt$data_freeze, follow_up_cut_at_freeze = sum(fp$capped),
        n_eff_formula = "N^2 / sum_ij R_ij, R = 1 on the diagonal, 2*kinship off it (negatives floored at 0); LAI-sims-accuracy scripts/cohort-power-summary.py:19,121",
        units = "times in days from diagnosis; events start after eoi_day")

    readme <- c(SYNTHETIC_BANNER, "",
                "These files are drawn at random by bin/make_synthetic_clinical.R for benchmarking the GWAS pipeline.",
                "They contain no clinical information about any person. Do not mix them with real phenotypes.",
                "", paste0("seed: ", opt$seed), paste0("commit: ", commit), paste0("created: ", params$created),
                paste0("mode: ", opt$mode, " (no genetic effect)"), paste0("samples: ", n, " (", opt$samples, ")"),
                paste0("groups: ", opt$groups), paste0("kinship: ", if (is.null(opt$kinship)) "none" else opt$kinship),
                if (isTRUE(kin_info$nonfinite_rows > 0)) paste0("kinship rows with a non-finite KINSHIP, taken as unrelated: ", kin_info$nonfinite_rows),
                if (length(no_group)) paste0("samples without a GrafAnc group: ", length(no_group)),
                "", "Settings and calibrated rates: <out>.params.json. Columns: docs/SYNTHETIC_CLINICAL.md.")
    cnt_head <- c(paste0("# ", SYNTHETIC_BANNER), paste0("# seed ", opt$seed, "; commit ", commit, "; n_tests ", format(opt$n_tests, scientific = FALSE),
                  if (opt$suppress_small) paste0("; counts 1-", opt$small_max, " blanked (--suppress-small)") else ""))

    # ---- write: all or nothing (commit_outputs)
    out <- opt$out
    final <- c(phenotypes = ".phenotypes.tsv", covariates = ".covariates.tsv", handoff = ".handoff_phenotypes.tsv",
               handoff_cov = ".handoff_covariates.txt", counts = ".counts_by_group.tsv", params = ".params.json", readme = ".README.txt")
    final <- setNames(paste0(out, final), names(final))
    commit_outputs(final, out, list(
        phenotypes = function(f) fwrite(ph, f, sep = "\t", na = "NA", quote = FALSE),
        covariates = function(f) fwrite(cv, f, sep = "\t", na = "NA", quote = FALSE),
        handoff = function(f) fwrite(ho, f, sep = "\t", na = "NA", quote = FALSE),
        handoff_cov = function(f) writeLines(c("sex", "age_at_diagnosis", "wbc_dx_log10", "cyto_risk"), f),
        counts = function(f) { writeLines(cnt_head, f); fwrite(cnt, f, sep = "\t", na = "NA", quote = FALSE, append = TRUE, col.names = TRUE) },
        params = function(f) writeLines(to_json(params), f),
        readme = function(f) writeLines(readme, f)))
    note("wrote ", paste(basename(final), collapse = ", "), " (", SYNTHETIC_BANNER, ")")
    invisible(list(phenotypes = ph, covariates = cv, counts = cnt, params = params))
}

if (sys.nframe() == 0L) {
    rc <- tryCatch({ main(commandArgs(trailingOnly = TRUE)); 0L },
                   refusal = function(e) { message("ERROR: ", conditionMessage(e)); 1L },
                   error = function(e) { message("ERROR: ", conditionMessage(e)); 1L })
    quit(status = rc)
}
