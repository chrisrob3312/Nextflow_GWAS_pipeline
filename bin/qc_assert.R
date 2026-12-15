# ============================================================================
# qc_assert.R: file a QC verdict, and count samples at every join (CP-11)
# ============================================================================
# Sourced by the R steps:   source(file.path(<bin dir>, "qc_assert.R"))
#   qc_assert(id, pass, n, message)   one verdict row: id, verdict (PASS | FAIL | INFO), n, message
#   qc_account(step, n_in, n_out, reason, stratum, trait, chromosome)   one sample-accounting row
# or run from a shell:
#   Rscript bin/qc_assert.R --id <id> --verdict PASS|FAIL|INFO [--n N] [--message "..."]
#
# Rows go to GWAS_QC_DIR (the launcher sets <run dir>/qc; default results/qc), one small file per
# row under assertions.d/ and accounting.d/, so concurrent array tasks never write the same file.
# bin/qc_gate.sh reads them; the run record's finalise job merges them into qc_assertions.tsv
# (header id verdict n message, as in the handoff bundle) and sample_accounting.tsv.
# A gate treats a MISSING assertion exactly like a failed one: "did not run" is not "passed".
# ============================================================================

qc_dir <- function() Sys.getenv("GWAS_QC_DIR", file.path(getwd(), "results", "qc"))

.qc_tag <- local({
    k <- 0L
    function() {
        k <<- k + 1L
        job <- Sys.getenv("SLURM_ARRAY_JOB_ID")
        job <- if (nzchar(job)) paste0(job, "_", Sys.getenv("SLURM_ARRAY_TASK_ID")) else Sys.getenv("SLURM_JOB_ID", "local")
        paste0(job, ".", Sys.getpid(), ".", k)
    }
})

.qc_clean <- function(x) gsub("[\t\r\n]+", " ", if (is.null(x) || length(x) == 0 || is.na(x[1])) "NA" else as.character(x[1]))

.qc_write <- function(sub, name, fields) {
    d <- file.path(qc_dir(), sub)
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    f <- file.path(d, paste0(gsub("[^A-Za-z0-9_.-]", "_", name), ".", .qc_tag(), ".tsv"))
    tmp <- paste0(f, ".tmp")
    writeLines(paste(vapply(fields, .qc_clean, ""), collapse = "\t"), tmp)
    file.rename(tmp, f)
    invisible(f)
}

# qc_copy_to(path): also keep this step's verdicts in <path> (header id verdict n message), next to
# the step's outputs. The structure step does this, so a launch that reuses its outputs
# (SKIP_PCAIR=true) can carry the verdicts into its own run record instead of losing them.
qc_copy_to <- function(path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines("id\tverdict\tn\tmessage", path)
    options(qc_copy_to = path)
}

# qc_assert(id, pass, ...): pass = TRUE / FALSE, or verdict = "INFO" for a note that is neither
qc_assert <- function(id, pass, n = NA, message = "", verdict = NULL) {
    v <- verdict %||% (if (isTRUE(pass)) "PASS" else "FAIL")
    if (!v %in% c("PASS", "FAIL", "INFO")) stop("qc_assert: verdict must be PASS, FAIL or INFO")
    fields <- list(id, v, n, message)
    .qc_write("assertions.d", id, fields)
    if (!is.null(getOption("qc_copy_to"))) {
        cat(paste(vapply(fields, .qc_clean, ""), collapse = "\t"), "\n", sep = "", file = getOption("qc_copy_to"), append = TRUE)
    }
    cat(sprintf("QC %s %s (n=%s) %s\n", v, id, .qc_clean(n), message))
    invisible(v == "PASS" || v == "INFO")
}

# qc_account(step, n_in, n_out, ...): one join's sample counts
qc_account <- function(step, n_in, n_out, reason = "", stratum = NA, trait = NA, chromosome = NA) {
    .qc_write("accounting.d", step, list(step, stratum, trait, chromosome, n_in, n_out, n_in - n_out, reason))
    cat(sprintf("samples %s: %s -> %s (%s)\n", step, n_in, n_out, reason))
    invisible(NULL)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# merge_pcs_checked(ph, pcs, ...): phenotype rows + PC columns, with the pcair_pc_merge verdict.
# Every phenotype row must get its PCs. A row without them used to be carried into the GWAS with
# NA PCs and dropped there without a word; now it is a FAIL row that the next step's gate stops
# on. ph and pcs are data.tables; pcs is keyed by sample_id. Returns the merged table, phenotype
# columns first (FID / IID stay in front, which REGENIE, SAIGE and SPA-Cox need).
merge_pcs_checked <- function(ph, pcs, id_col = "sample_id", stratum = NA, what = "phenotype",
                              assertion = "pcair_pc_merge") {
    pc_cols <- setdiff(names(pcs), "sample_id")
    out <- merge(ph, pcs, by.x = id_col, by.y = "sample_id", all.x = TRUE, sort = FALSE)
    data.table::setcolorder(out, c(names(ph), pc_cols))
    lacking <- out[[id_col]][!stats::complete.cases(as.data.frame(out)[, pc_cols, drop = FALSE])]
    n_unused <- sum(!pcs$sample_id %in% ph[[id_col]])
    qc_account("pc_merge", nrow(ph), nrow(ph) - length(lacking), stratum = stratum,
               reason = sprintf("%s rows with all of %s (%d PC rows have no %s row)", what,
                                paste(range(pc_cols), collapse = ".."), n_unused, what))
    qc_assert(assertion, length(lacking) == 0, n = nrow(ph),
              message = if (length(lacking) == 0) {
                  sprintf("%s%s: every %s row has PCs", what, if (is.na(stratum)) "" else paste0(" (", stratum, ")"), what)
              } else {
                  sprintf("%s%s: %d of %d rows have no PCs (not in the genotype set?), e.g. %s", what,
                          if (is.na(stratum)) "" else paste0(" (", stratum, ")"), length(lacking), nrow(ph),
                          paste(utils::head(lacking, 3), collapse = ", "))
              })
    out
}

# check_covariates(d, covs, source, factors): stop unless every covariate is a column of d with numeric
# (or logical) values (CP-08), naming every offending column at once. Called before any model is
# fitted. A covariate named in `factors` (declared categorical, --factor_covariates / FACTOR_COVARIATES)
# may hold text; any other non-numeric covariate is refused, with the setting that would declare it.
check_covariates <- function(d, covs, source = "the phenotype file", factors = character()) {
    covs <- trimws(covs)
    if (any(!nzchar(covs))) stop("an empty covariate name in the covariate list (", paste(covs, collapse = ","), ")", call. = FALSE)
    problems <- character()
    for (cv in covs) {
        if (!cv %in% names(d)) { problems <- c(problems, paste0("covariate ", cv, " not found in ", source)); next }
        x <- d[[cv]]
        if (cv %in% factors) {
            if (all(is.na(x) | !nzchar(trimws(as.character(x))))) problems <- c(problems, paste0("covariate ", cv, " has no values in ", source))
        } else if (!(is.numeric(x) || is.logical(x))) {
            problems <- c(problems, paste0("covariate ", cv, " is not numeric (", class(x)[1], " in ", source, ", e.g. '",
                                           x[!is.na(x)][1], "'); recode it as numbers, or declare it categorical with ",
                                           "FACTOR_COVARIATES=", cv, ":<reference level> (--factor_covariates)"))
        } else if (all(is.na(x))) {
            problems <- c(problems, paste0("covariate ", cv, " has no values in ", source))
        }
    }
    if (length(problems)) stop(paste(problems, collapse = "; "), call. = FALSE)
    invisible(covs)
}

# parse_factor_covariates("cyto_risk:favorable,study_group:@largest") -> c(cyto_risk = "favorable",
# study_group = "@largest"): the declared categorical covariates and each one's reference level
# (@largest is resolved to a level by expand_factor_covariates, from the analysed samples).
parse_factor_covariates <- function(spec) {
    if (is.null(spec) || !nzchar(trimws(spec))) return(setNames(character(), character()))
    parts <- trimws(strsplit(spec, ",")[[1]])
    ok <- grepl("^[A-Za-z_][A-Za-z0-9_.]*:[^:]+$", parts)
    if (!all(ok)) stop("factor covariates: '", parts[!ok][1], "' is not column:reference_level (e.g. cyto_risk:favorable, or study_group:@largest)", call. = FALSE)
    cols <- sub(":.*$", "", parts); refs <- trimws(sub("^[^:]*:", "", parts))
    if (anyDuplicated(cols)) stop("factor covariates: ", cols[duplicated(cols)][1], " is declared twice", call. = FALSE)
    setNames(refs, cols)
}

# expand_factor_covariates(d, spec, source): one 0/1 indicator column <column>_<level> per level other
# than the reference, over the rows of d (the analysed samples). Returns list(data, indicators = named
# list column -> indicator names, header = "col:ref -> ind1,ind2; ...", note = the same with counts).
# Reference "@largest": the level with the most of these rows (ties: the first alphabetically); the
# level chosen is named in the header and the note. Stops when the reference level is not a value of
# the column in these rows (the contrast would be against nothing), or an indicator name is already a column.
expand_factor_covariates <- function(d, spec, source = "the phenotype file") {
    indicators <- list(); hdr <- character(); note <- character()
    for (cv in names(spec)) {
        x <- trimws(as.character(d[[cv]])); x[!is.na(x) & !nzchar(x)] <- NA
        ref <- spec[[cv]]
        lev <- sort(unique(x[!is.na(x)]))
        largest <- identical(ref, "@largest")
        if (largest) {
            if (!length(lev)) stop("factor covariate ", cv, ": no values in the analysed samples of ", source, call. = FALSE)
            cnt <- vapply(lev, function(l) sum(x == l, na.rm = TRUE), 0)
            ref <- lev[which(cnt == max(cnt))[1]]               # lev is sorted: ties go to the first alphabetically
        }
        ref_lab <- if (largest) paste0(ref, " (largest)") else ref
        if (!ref %in% lev) stop("factor covariate ", cv, ": reference level '", ref, "' is not a value of ", cv,
                                " in the analysed samples of ", source, " (values: ", paste(lev, collapse = ", "), ")", call. = FALSE)
        others <- setdiff(lev, ref)
        nm <- paste0(cv, "_", gsub("[^A-Za-z0-9_.]", "_", others))
        clash <- intersect(nm, names(d))
        if (length(clash)) stop("factor covariate ", cv, ": indicator name ", clash[1], " is already a column of ", source, call. = FALSE)
        for (i in seq_along(others)) {
            v <- as.numeric(x == others[i])
            if (data.table::is.data.table(d)) data.table::set(d, j = nm[i], value = v) else d[[nm[i]]] <- v
        }
        indicators[[cv]] <- nm
        hdr <- c(hdr, paste0(cv, ":", ref_lab, " -> ", if (length(nm)) paste(nm, collapse = ",") else "none (only the reference level)"))
        note <- c(note, paste0(cv, " (reference ", ref_lab, ", n=", sum(x == ref, na.rm = TRUE), "): ",
                               if (length(nm)) paste0(nm, " n=", vapply(others, function(o) sum(x == o, na.rm = TRUE), 0), collapse = ", ")
                               else "no other level among these samples, so no indicator"))
    }
    list(data = d, indicators = indicators, header = paste(hdr, collapse = "; "), note = paste(note, collapse = "; "))
}

# --- heterozygosity outliers (QC-3, decided 1 Dec 2026) -------------------------------------
# The handoff bundle's qc/heterozygosity_flags.tsv (docs/HANDOFF_CONTRACT.md): one row per .fam IID, columns
# IID ... flag, flag one of outlier_high_F (too few heterozygotes), outlier_low_F (too many) -- robust |z| > 4
# within the GrafAnc group --, review (3 < |z| <= 4) or none. Upstream flags, never removes. Here the outliers
# leave the primary analyses (HET_OUTLIERS=exclude, --het_exclude outliers); the review group stays; the
# sensitivity arm keeps everyone (HET_OUTLIERS=keep, --het_exclude none). Shared by the GWAS adapter, the
# unrelated-set step, GxG and PRS validation, so all of them leave out the same people.
HET_FLAG_VALUES <- c("outlier_high_F", "outlier_low_F", "review", "none")
HET_OUTLIER_FLAGS <- c("outlier_high_F", "outlier_low_F")

# read_het_flags(file): named character vector IID -> flag; stops, naming the problem, when the file is
# missing, lacks the IID / flag columns, lists an IID twice or holds a flag outside HET_FLAG_VALUES
read_het_flags <- function(file) {
    if (is.null(file) || !nzchar(file) || !file.exists(file))
        stop("heterozygosity flags ", file %||% "(none given)", " do not exist (the bundle's qc/heterozygosity_flags.tsv)", call. = FALSE)
    d <- utils::read.delim(file, colClasses = "character", check.names = FALSE, comment.char = "", quote = "")
    if (!all(c("IID", "flag") %in% names(d)))
        stop(file, ": needs the columns IID and flag (docs/HANDOFF_CONTRACT.md: IID grafanc_group n_snps observed_het expected_het F z z_reference flag)", call. = FALSE)
    d$IID <- trimws(d$IID); d$flag <- trimws(d$flag)
    if (anyDuplicated(d$IID)) stop(file, ": sample ", d$IID[anyDuplicated(d$IID)], " is listed twice", call. = FALSE)
    bad <- setdiff(unique(d$flag), HET_FLAG_VALUES)
    if (length(bad)) stop(file, ": flag '", bad[1], "' is not one of ", paste(HET_FLAG_VALUES, collapse = ", "), call. = FALSE)
    setNames(d$flag, d$IID)
}

# het_exclusion(ids, flags, mode): which of ids leave the analysis. mode "outliers" (the primary analysis):
# the outlier_high_F / outlier_low_F samples; "none" (the sensitivity arm): nobody. A sample of ids without a
# row in the flags is a broken input when the outliers are to be left out (stop, naming it).
# Value: list(drop = IDs left out, n_high, n_low, n_review (kept), n_flagged_kept (outliers kept, mode none),
#             note = the counts in words, for the '## heterozygosity=' line and the accounting row)
het_exclusion <- function(ids, flags, mode = c("outliers", "none"), file = "qc/heterozygosity_flags.tsv") {
    mode <- match.arg(mode)
    f <- flags[ids]
    if (mode == "outliers" && anyNA(f)) {
        miss <- ids[is.na(f)]
        stop(length(miss), " analysed sample(s) have no row in ", basename(file), ", e.g. ", paste(utils::head(miss, 3), collapse = ", "),
             " (one row per .fam IID is the contract): the outliers cannot be told apart", call. = FALSE)
    }
    n_high <- sum(f == "outlier_high_F", na.rm = TRUE); n_low <- sum(f == "outlier_low_F", na.rm = TRUE)
    n_review <- sum(f == "review", na.rm = TRUE)
    drop <- if (mode == "outliers") ids[!is.na(f) & f %in% HET_OUTLIER_FLAGS] else character()
    note <- if (mode == "outliers")
        sprintf("outliers excluded (robust |z| > 4 within the GrafAnc group): %d of %d (%d outlier_high_F, %d outlier_low_F); the review group (3 < |z| <= 4) kept: %d; %s",
                length(drop), length(ids), n_high, n_low, n_review, basename(file))
    else sprintf("everyone kept (HET_OUTLIERS=keep, the sensitivity arm): %d outlier(s) (%d outlier_high_F, %d outlier_low_F) and %d in the review group among the %d are in; %s",
                 n_high + n_low, n_high, n_low, n_review, length(ids), basename(file))
    list(drop = drop, n_high = n_high, n_low = n_low, n_review = n_review, note = note, mode = mode)
}

# --- the owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026) ------------------------------
# A list of samples the owner chose to leave out of every analysis, e.g. after reviewing step 0's sex review
# (results/qc/sex_review.tsv; bin/make_exclusion_list.sh writes the list from it). Format: one sample ID per line, the
# first word; the rest of the line (after a tab or a space) is the reason, optional; '#' lines and blank lines are
# ignored; a first line whose first word is sample_id or IID is a header. An ID twice is refused. The launcher reads
# it the same way (slurm/submit_full_pipeline.sh), refuses an ID that is not in the cohort, and freezes a copy in the
# run record (excluded_samples.tsv), which every job reads. Shared by the GWAS adapter, the unrelated-set step, GxG
# and PRS validation, so all of them leave out the same people, each counted (accounting step *sample_exclusion).

# read_sample_exclusions(file): data.frame(sample_id, reason) in file order; stops, naming the line, when the file is
# missing or lists an ID twice. An empty list is a data.frame with no row.
read_sample_exclusions <- function(file) {
    if (is.null(file) || !nzchar(file) || !file.exists(file))
        stop("the sample exclusion list ", file %||% "(none given)", " does not exist (EXCLUDE_SAMPLES)", call. = FALSE)
    lines <- sub("\r$", "", readLines(file, warn = FALSE))
    keep <- which(!grepl("^[[:space:]]*(#|$)", lines))
    ids <- character(); why <- character(); at <- integer(); first <- TRUE
    for (i in keep) {
        l <- sub("^[[:space:]]+", "", lines[i])
        id <- sub("[[:space:]].*$", "", l)
        rest <- if (grepl("[[:space:]]", l)) trimws(gsub("\t", " ", sub("^[^[:space:]]+[[:space:]]+", "", l))) else ""
        if (first && id %in% c("sample_id", "IID")) { first <- FALSE; next }
        first <- FALSE
        j <- match(id, ids)
        if (!is.na(j)) stop(file, " line ", i, ": sample ", id, " is listed twice (also line ", at[j], ")", call. = FALSE)
        ids <- c(ids, id); why <- c(why, rest); at <- c(at, i)
    }
    data.frame(sample_id = ids, reason = why, stringsAsFactors = FALSE)
}

# exclusion_ids_md5(ids): md5 of the sorted unique IDs, one per line: the digest the '## sample_exclusion=' line
# carries and bin/slurm_utils.sh (exclusion_ids_md5) computes the same way, so the MR-MEGA step can tell whether a
# stratum's table was made with this launch's list
exclusion_ids_md5 <- function(ids) {
    f <- tempfile(); on.exit(unlink(f))
    writeLines(sort(unique(as.character(ids)), method = "radix"), f, sep = "\n")
    unname(tools::md5sum(f))
}

# sample_exclusion(ids, excl, file): which of ids leave the analysis: every listed sample among them.
# Value: list(drop = IDs left out, n_listed, n_here, md5, note = the counts in words, for the '## sample_exclusion='
# line, the accounting row and the logs)
sample_exclusion <- function(ids, excl, file = "excluded_samples.tsv") {
    listed <- unique(excl$sample_id)
    drop <- ids[ids %in% listed]
    md5 <- exclusion_ids_md5(listed)
    note <- sprintf("EXCLUDE_SAMPLES %s: %d sample(s) listed (ids md5 %s); %d of them among the %d samples here, left out",
                    basename(file), length(listed), md5, length(unique(drop)), length(unique(ids)))
    list(drop = drop, n_listed = length(listed), n_here = length(unique(drop)), md5 = md5, note = note)
}

# --- command line --------------------------------------------------------------------------
if (any(grepl("^--file=.*qc_assert\\.R$", commandArgs(FALSE)))) {
    a <- commandArgs(trailingOnly = TRUE)
    val <- function(flag, default = NULL) { i <- match(flag, a); if (is.na(i) || i == length(a)) default else a[i + 1] }
    id <- val("--id"); v <- val("--verdict")
    if (is.null(id) || is.null(v)) stop("usage: qc_assert.R --id <id> --verdict PASS|FAIL|INFO [--n N] [--message text]")
    qc_assert(id, pass = v == "PASS", n = val("--n", NA), message = val("--message", ""), verdict = v)
}
