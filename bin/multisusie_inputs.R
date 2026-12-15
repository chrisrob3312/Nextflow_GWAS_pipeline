#!/usr/bin/env Rscript
# ============================================================================
# multisusie_inputs.R: what MultiSuSiE needs from each stratum's null model (docs/methods/MULTISUSIE.md)
# ============================================================================
#   Rscript bin/multisusie_inputs.R --trait os --strata EUR,AFR,AMR --gwas_dir results/gwas/os \
#       --out_dir results/multisusie/os/inputs
#
# Per stratum, from results/gwas/<trait>/<S>/null_model.rds (the adapter's cached null, the one every chromosome's
# test was computed against) and <S>.sumstats.gz:
#   the tested samples   key$samples, in the null's order -> <out_dir>/<S>.samples.txt (the in-sample LD reads
#                        exactly these: bin/multisusie_ld.py)
#   N                    length(key$samples); must equal the table's '## n='
#   events (survival)    nullmod$n_events; must equal the table's '## n_events='
#   varY (quantitative)  the variance of the covariate-residualized phenotype: var(nullmod$fit$resid.marginal) of the
#                        GENESIS null (Y minus its fitted fixed effects), as the paper recomputed YTY after residualizing
#                        the covariates; when the null object has no resid.marginal, the residuals of an OLS fit of its
#                        outcome on its model matrix (VARY_SOURCE says which); the raw outcome variance beside it
#   varY (survival)      1 (the Cox adaptation: population size N, residual variance fixed at 1; docs section 5)
#   the covariates       what the null model adjusted for, so the LD can be computed on genotypes with them regressed
#                        out (as the estimates were): the GENESIS null's model.matrix (quantitative); the Cox null's
#                        covariate matrix and its baseline strata as indicators (survival; both kept in the environment
#                        of null_ops$proj_crossprod, bin/tractor_model.R cox_ops) -> <out_dir>/<S>.covariates.tsv
#                        (SAMPLE, then one column per covariate, in key$samples order); 'none' when the null has none
# A survival stratum with fewer than --mac_min events (MultiSuSiE's MAC floor, MSUS_MAC_MIN) is LEFT OUT: printed,
# listed in <out_dir>/excluded.tsv and in the verdict, not in strata.tsv. With fewer than two strata left, the trait
# is not fine-mapped: strata.tsv has no rows, the verdict is INFO ("not fine-mapped") and the exit is 0; the launcher
# and the Nextflow plan recount the strata from strata.tsv and stop there.
# Writes <out_dir>/strata.tsv: STRATUM MODEL N N_EVENTS VARY VARY_RAW VARY_SOURCE SAMPLES SAMPLES_MD5 COVARIATES
# NULL_MODEL NULL_MD5 SUMSTATS, and files the QC verdict multisusie_inputs (PASS, INFO when fewer than two strata are
# left, or FAIL naming the stratum and the problem; the script then stops, exit 1). A binary trait is refused
# (MultiSuSiE needs the paper's liability-scale conditions, which this pipeline does not check).
# ============================================================================
suppressPackageStartupMessages({ library(optparse); library(data.table) })
opt <- parse_args(OptionParser(option_list = list(
    make_option("--trait", type = "character"),
    make_option("--strata", type = "character", help = "comma-separated"),
    make_option("--gwas_dir", type = "character", help = "results/gwas/<trait>"),
    make_option("--pattern", type = "character", default = "{stratum}.sumstats.gz"),
    make_option("--mac_min", type = "double", default = 20,
                help = "a survival stratum with fewer events is left out (MultiSuSiE's MAC floor) [default %default]"),
    make_option("--out_dir", type = "character")
)))
for (k in c("trait", "strata", "gwas_dir", "out_dir")) if (is.null(opt[[k]])) stop("--", k, " is required")
bin_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)]); dirname(normalizePath(f)) })
source(file.path(bin_dir, "qc_assert.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a

meta_lines <- function(f) {
    con <- gzfile(f, "r"); on.exit(close(con))
    out <- character()
    repeat { l <- readLines(con, n = 1); if (!length(l) || !startsWith(l, "##")) break; out <- c(out, l) }
    v <- sub("^##\\s*[^=]+=\\s*", "", out); names(v) <- trimws(sub("^##\\s*([^=]+)=.*$", "\\1", out)); v
}
fail <- function(msg) {
    qc_assert("multisusie_inputs", FALSE, NA, paste0(opt$trait, ": ", msg))
    cat("ERROR:", msg, "\n", file = stderr()); quit(status = 1)
}

# The null model's covariates, as a numeric matrix with one row per key$samples (NULL: none)
null_covariates <- function(obj, model, n, s) {
    key <- obj$key; nm <- obj$nullmod
    declared <- length(key$covariates %||% character()) > 0 ||
        (!is.null(key$cox_strata) && !all(is.na(key$cox_strata))) ||
        (!is.null(key$study_term) && !identical(key$study_term, "none"))
    M <- NULL
    if (model == "survival") {
        f <- obj$null_ops$proj_crossprod
        if (is.function(f)) {
            env <- environment(f)
            Xc <- get0("Xc", envir = env, inherits = FALSE)
            st <- get0("strata", envir = env, inherits = FALSE)
            if (!is.null(Xc) && length(Xc)) M <- as.matrix(Xc)
            if (!is.null(st) && length(unique(st)) > 1) {
                fs <- factor(as.character(st))
                D <- model.matrix(~ 0 + fs)[, -1, drop = FALSE]
                colnames(D) <- paste0("COX_STRATUM_", make.names(levels(fs)[-1]))
                M <- cbind(M, D)
            }
        } else if (declared) {
            fail(sprintf("%s: the Cox null adjusted for covariates but %s has no null_ops$proj_crossprod holding them: refit the null", s, "null_model.rds"))
        }
    } else {
        if (!is.null(nm$model.matrix)) M <- as.matrix(nm$model.matrix)
        else if (declared) fail(sprintf("%s: the null adjusted for covariates but has no model.matrix", s))
    }
    if (is.null(M) || !ncol(M)) return(NULL)
    if (nrow(M) != n) fail(sprintf("%s: the null's covariate matrix has %d rows for %d samples", s, nrow(M), n))
    storage.mode(M) <- "double"
    if (anyNA(M) || any(!is.finite(M))) fail(sprintf("%s: the null's covariate matrix has missing or infinite values", s))
    cn <- colnames(M); if (is.null(cn)) cn <- rep("", ncol(M))
    cn[!nzchar(cn) | is.na(cn)] <- paste0("COV", which(!nzchar(cn) | is.na(cn)))
    colnames(M) <- make.unique(cn)
    M
}

strata <- strsplit(opt$strata, ",")[[1]]; strata <- strata[nzchar(strata)]
if (!length(strata)) fail("--strata is empty")
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
rows <- list(); excluded <- list()
for (s in strata) {
    rds <- file.path(opt$gwas_dir, s, "null_model.rds")
    ss <- file.path(opt$gwas_dir, gsub("{stratum}", s, opt$pattern, fixed = TRUE))
    if (!file.exists(rds)) fail(sprintf("%s: no null model %s (the GWAS tasks write it)", s, rds))
    if (!file.exists(ss)) fail(sprintf("%s: no table %s", s, ss))
    obj <- readRDS(rds)
    key <- obj$key; nm <- obj$nullmod
    if (is.null(key$samples) || !length(key$samples)) fail(sprintf("%s: %s has no key$samples", s, rds))
    samples <- as.character(key$samples)
    if (anyDuplicated(samples)) fail(sprintf("%s: %s lists a sample twice", s, rds))
    model <- key$model %||% NA_character_
    m <- meta_lines(ss)
    if (!is.na(m["model"]) && !identical(unname(m["model"]), model)) fail(sprintf("%s: the null model is %s, the table says %s", s, model, m["model"]))
    n <- length(samples)
    if (!is.na(m["n"]) && as.numeric(m["n"]) != n) fail(sprintf("%s: %d samples in the null model, the table's '## n=' is %s", s, n, m["n"]))
    events <- NA_real_; vy <- NA_real_; vy_raw <- NA_real_; vsrc <- "NA"
    if (identical(model, "survival")) {
        if (!identical(nm$type, "cox")) fail(sprintf("%s: a survival null that is not the Cox null (type %s)", s, nm$type %||% "none"))
        events <- as.numeric(nm$n_events)
        if (!length(events) || is.na(events)) fail(sprintf("%s: the Cox null has no n_events", s))
        if (!is.na(m["n_events"]) && as.numeric(m["n_events"]) != events)
            fail(sprintf("%s: %s events in the null model, the table's '## n_events=' is %s", s, events, m["n_events"]))
        if (events < opt$mac_min) {
            why <- sprintf("%d events < --mac_min %g (MultiSuSiE's MAC floor: no variant could pass it there)", as.integer(events), opt$mac_min)
            cat(sprintf("%s: LEFT OUT: %s\n", s, why))
            excluded[[s]] <- data.table(STRATUM = s, MODEL = model, N = n, N_EVENTS = events, REASON = why)
            next
        }
        vy <- 1; vsrc <- "survival: 1 (Cox adaptation; population size N, residual variance fixed at 1)"
    } else if (identical(model, "quantitative")) {
        fit <- nm$fit
        r <- if (!is.null(fit) && "resid.marginal" %in% names(fit)) fit$resid.marginal else NULL
        y <- if (!is.null(fit) && "outcome" %in% names(fit)) fit$outcome else nm$outcome
        if (!is.null(r)) {
            if (length(r) != n) fail(sprintf("%s: %d marginal residuals for %d samples", s, length(r), n))
            vy <- var(as.numeric(r)); vsrc <- "var(resid.marginal) of the GENESIS null (covariates residualized out)"
        } else if (!is.null(y) && !is.null(nm$model.matrix)) {
            X <- as.matrix(nm$model.matrix); y <- as.numeric(y)
            if (nrow(X) != n || length(y) != n) fail(sprintf("%s: the null's model matrix / outcome do not have %d rows", s, n))
            vy <- var(as.numeric(lm.fit(X, y)$residuals)); vsrc <- "var of OLS residuals of the null's outcome on its model matrix"
        } else fail(sprintf("%s: the quantitative null has neither fit$resid.marginal nor outcome + model.matrix: varY cannot be computed", s))
        if (!is.null(y)) vy_raw <- var(as.numeric(y))
        if (!is.finite(vy) || vy <= 0) fail(sprintf("%s: residual variance %s is not positive", s, format(vy)))
    } else {
        fail(sprintf("%s: model %s: MultiSuSiE runs here on survival and quantitative traits only", s, model))
    }
    sf <- file.path(opt$out_dir, paste0(s, ".samples.txt"))
    writeLines(samples, sf)
    C <- null_covariates(obj, model, n, s)
    cf <- "none"
    if (!is.null(C)) {
        cf <- file.path(opt$out_dir, paste0(s, ".covariates.tsv"))
        fwrite(data.table(SAMPLE = samples, C), cf, sep = "\t", quote = FALSE)
        cf <- normalizePath(cf)
    }
    rows[[s]] <- data.table(STRATUM = s, MODEL = model, N = n, N_EVENTS = events, VARY = vy, VARY_RAW = vy_raw,
                            VARY_SOURCE = vsrc, SAMPLES = normalizePath(sf), SAMPLES_MD5 = unname(tools::md5sum(sf)),
                            COVARIATES = cf,
                            NULL_MODEL = normalizePath(rds), NULL_MD5 = unname(tools::md5sum(rds)), SUMSTATS = normalizePath(ss))
    cat(sprintf("%s: %s, N %d%s, varY %s (%s); covariates %s\n", s, model, n, if (is.na(events)) "" else sprintf(", events %d", as.integer(events)),
                format(signif(vy, 5)), vsrc, if (is.null(C)) "none" else paste(colnames(C), collapse = ",")))
}
cols <- c("STRATUM", "MODEL", "N", "N_EVENTS", "VARY", "VARY_RAW", "VARY_SOURCE", "SAMPLES", "SAMPLES_MD5", "COVARIATES",
          "NULL_MODEL", "NULL_MD5", "SUMSTATS")
out <- if (length(rows)) rbindlist(rows) else setnames(data.table(matrix(character(), 0, length(cols))), cols)
if (nrow(out) && length(unique(out$MODEL)) != 1) fail(paste("the strata's models differ:", paste(out$STRATUM, out$MODEL, collapse = ", ")))
fwrite(out, file.path(opt$out_dir, "strata.tsv"), sep = "\t", na = "NA", quote = FALSE)
ex <- if (length(excluded)) rbindlist(excluded) else data.table(STRATUM = character(), MODEL = character(), N = integer(),
                                                                 N_EVENTS = numeric(), REASON = character())
fwrite(ex, file.path(opt$out_dir, "excluded.tsv"), sep = "\t", na = "NA", quote = FALSE)
ex_txt <- if (nrow(ex)) sprintf("; left out: %s", paste(sprintf("%s (%s)", ex$STRATUM, ex$REASON), collapse = "; ")) else ""
if (nrow(out) < 2) {
    qc_assert("multisusie_inputs", TRUE, nrow(out),
              sprintf("%s: not fine-mapped: %d stratum(s) left of %d (MultiSuSiE needs two or more)%s",
                      opt$trait, nrow(out), length(strata), ex_txt), verdict = "INFO")
    cat(sprintf("NOT FINE-MAPPED: %s has %d stratum(s) left of %d%s\n", opt$trait, nrow(out), length(strata), ex_txt))
} else {
    qc_assert("multisusie_inputs", TRUE, nrow(out),
              sprintf("%s: %d stratum(s) %s: samples, N%s, varY and covariates from the null models, checked against the tables' ## lines%s",
                      opt$trait, nrow(out), paste(out$STRATUM, collapse = ","), if (out$MODEL[1] == "survival") ", events" else "", ex_txt))
}
cat("Written:", file.path(opt$out_dir, "strata.tsv"), "\n")
