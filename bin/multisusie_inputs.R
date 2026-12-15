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
#   varY (survival)      1 (the Cox adaptation; the population size is the events)
# Writes <out_dir>/strata.tsv: STRATUM MODEL N N_EVENTS VARY VARY_RAW VARY_SOURCE SAMPLES SAMPLES_MD5 NULL_MODEL
# NULL_MD5 SUMSTATS, and files the QC verdict multisusie_inputs (PASS, or FAIL naming the stratum and the problem;
# the script then stops, exit 1). A binary trait is refused (MultiSuSiE needs the paper's liability-scale conditions,
# which this pipeline does not check).
# ============================================================================
suppressPackageStartupMessages({ library(optparse); library(data.table) })
opt <- parse_args(OptionParser(option_list = list(
    make_option("--trait", type = "character"),
    make_option("--strata", type = "character", help = "comma-separated"),
    make_option("--gwas_dir", type = "character", help = "results/gwas/<trait>"),
    make_option("--pattern", type = "character", default = "{stratum}.sumstats.gz"),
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

strata <- strsplit(opt$strata, ",")[[1]]; strata <- strata[nzchar(strata)]
if (!length(strata)) fail("--strata is empty")
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
rows <- list()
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
        vy <- 1; vsrc <- "survival: 1 (Cox adaptation; population size = events)"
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
    rows[[s]] <- data.table(STRATUM = s, MODEL = model, N = n, N_EVENTS = events, VARY = vy, VARY_RAW = vy_raw,
                            VARY_SOURCE = vsrc, SAMPLES = normalizePath(sf), SAMPLES_MD5 = unname(tools::md5sum(sf)),
                            NULL_MODEL = normalizePath(rds), NULL_MD5 = unname(tools::md5sum(rds)), SUMSTATS = normalizePath(ss))
    cat(sprintf("%s: %s, N %d%s, varY %s (%s)\n", s, model, n, if (is.na(events)) "" else sprintf(", events %d", as.integer(events)),
                format(signif(vy, 5)), vsrc))
}
out <- rbindlist(rows)
if (length(unique(out$MODEL)) != 1) fail(paste("the strata's models differ:", paste(out$STRATUM, out$MODEL, collapse = ", ")))
fwrite(out, file.path(opt$out_dir, "strata.tsv"), sep = "\t", na = "NA", quote = FALSE)
qc_assert("multisusie_inputs", TRUE, nrow(out),
          sprintf("%s: %d stratum(s) %s: samples, N%s and varY from the null models, checked against the tables' ## lines",
                  opt$trait, nrow(out), paste(out$STRATUM, collapse = ","), if (out$MODEL[1] == "survival") ", events" else ""))
cat("Written:", file.path(opt$out_dir, "strata.tsv"), "\n")
