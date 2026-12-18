#!/usr/bin/env Rscript
# Unit checks for bin/run_primo.R on simulated summary statistics. Prints "ok <what>" / "FAIL <what>" per
# check and exits 1 if any failed.
#   Rscript tests/test_primo.R <repo>
# Needs data.table. The checks that run Primo need the Primo package (github.com/kjgleason/Primo, with
# limma and lcmix). When they are not installed the test first tries to install them (limma with BiocManager,
# lcmix and Primo from GitHub at the pinned commits) into PRIMO_TEST_LIB or a temporary library; only if that
# fails are those checks reported as SKIP with the reason. The fail-closed checks always run.
args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) > 0) args[1] else ".")
script <- file.path(repo, "bin", "run_primo.R")
suppressPackageStartupMessages(library(data.table))

failed <- 0L; passed <- 0L; skipped <- 0L
check <- function(what, cond) {
    if (isTRUE(cond)) { cat("ok   ", what, "\n"); passed <<- passed + 1L } else { cat("FAIL ", what, "\n"); failed <<- failed + 1L }
}
skip <- function(what, why) { cat("SKIP ", what, " (", why, ")\n", sep = ""); skipped <<- skipped + 1L }

rscript <- file.path(R.home("bin"), "Rscript")
run <- function(argv, env = character()) {
    out <- suppressWarnings(system2(rscript, c(script, argv), stdout = TRUE, stderr = TRUE, env = env))
    st <- attr(out, "status"); if (is.null(st)) st <- 0L
    list(status = st, text = paste(out, collapse = "\n"))
}
# print a run's own output when it failed, so a failing check shows why
show <- function(r) { if (r$status != 0) cat("---- run output ----\n", r$text, "\n--------------------\n"); r }

d <- Sys.getenv("PRIMO_TEST_DIR", tempfile("primo_test_")); dir.create(d, showWarnings = FALSE)   # PRIMO_TEST_DIR keeps the files for inspection
set.seed(20201)

# --- simulated studies: GWAS, eQTL, mQTL, each z ~ N(mu, 1) with |mu| in [4, 6] under the alternative --
studies <- c("GWAS", "eQTL", "mQTL")
truth <- c(rep("none", 3400), rep("eQTL", 200), rep("mQTL", 150), rep("GWAS+eQTL", 150), rep("GWAS+eQTL+mQTL", 100))
m <- length(truth)
alt_of <- function(s) grepl(s, truth, fixed = TRUE) & truth != "none"
z <- sapply(studies, function(s) {
    mu <- ifelse(alt_of(s), sample(c(-1, 1), m, TRUE) * runif(m, 4, 6), 0)
    rnorm(m, mu, 1)
})
# one extra variant in LD (r = 0.8) with a true GWAS+eQTL+mQTL variant: its signal is only that variant's
lead_i <- which(truth == "GWAS+eQTL+mQTL")[1]
r <- 0.8
z[lead_i, ] <- c(6, 6, 6)
nbr <- r * z[lead_i, ] + sqrt(1 - r^2) * rnorm(3)
z <- rbind(z, nbr)
truth <- c(truth, "ld_shadow")
m <- nrow(z)
snp <- paste0("rs", seq_len(m))
# SEs as from a regression on a variant of frequency maf in n people, with sampling noise in the residual
# variance (Primo_tstat moderates the t statistics with this spread)
maf <- runif(m, 0.05, 0.5)
n_by <- c(GWAS = 2000, eQTL = 500, mQTL = 500)
tab <- data.table(SNP = snp, CHR = 1L, POS = seq_len(m) * 1000L)
for (j in seq_along(studies)) {
    se <- sqrt(rchisq(m, n_by[j] - 2) / (n_by[j] - 2)) / sqrt(2 * maf * (1 - maf) * n_by[j])
    set(tab, j = paste0(studies[j], ".BETA"), value = z[, j] * se)
    set(tab, j = paste0(studies[j], ".SE"), value = se)
}
ptab <- data.table(SNP = snp, CHR = 1L, POS = seq_len(m) * 1000L)
for (j in seq_along(studies)) set(ptab, j = paste0(studies[j], ".P"), value = 2 * pnorm(-abs(z[, j])))
fin <- file.path(d, "in_t.tsv"); fwrite(tab, fin, sep = "\t")
pin <- file.path(d, "in_p.tsv"); fwrite(ptab, pin, sep = "\t")
true_alt <- sapply(studies, function(s) mean(alt_of(s)))
alt_arg <- paste(signif(true_alt, 3), collapse = ",")
is_gq <- truth %in% c("GWAS+eQTL", "GWAS+eQTL+mQTL")

base_t <- c("--input", fin, "--studies", paste(studies, collapse = ","), "--mode", "tstat", "--dfs", "1998,498,498",
            "--alt-props", alt_arg)

# --- fail closed: Primo missing -> exit 1, no result file, the message names the package ------------
o <- file.path(d, "nopkg")
r1 <- run(c(base_t, "--out", o), env = c("RUN_PRIMO_PKGS=Primo_not_installed_pkg"))
check("package missing: exit status is not 0", r1$status != 0)
check("package missing: no primo.tsv written", !file.exists(paste0(o, ".primo.tsv")))
check("package missing: the error names the package and says no result is written",
      grepl("Primo_not_installed_pkg", r1$text) && grepl("no result is written", r1$text))

primo_pkgs <- c("limma", "lcmix", "Primo")
have <- function() all(vapply(primo_pkgs, requireNamespace, logical(1), quietly = TRUE))
have_primo <- have()
install_note <- ""
if (!have_primo) {
    # Try to install them before skipping: limma from Bioconductor, lcmix and Primo from GitHub at the commits
    # envs/gwas-r.yml pins, into PRIMO_TEST_LIB (or a temporary library). The child runs see it through R_LIBS.
    lib <- Sys.getenv("PRIMO_TEST_LIB", file.path(d, "rlib")); dir.create(lib, showWarnings = FALSE, recursive = TRUE)
    .libPaths(c(lib, .libPaths()))
    Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")[nzchar(Sys.getenv("R_LIBS"))]), collapse = .Platform$path.sep))
    attempt <- function(what, expr) tryCatch({ force(expr); "" }, error = function(e) paste0(what, ": ", conditionMessage(e)))
    msgs <- character()
    cat("Primo / limma / lcmix not all installed: trying to install them into", lib, "\n")
    if (!requireNamespace("limma", quietly = TRUE))
        msgs <- c(msgs, attempt("limma", {
            if (!requireNamespace("BiocManager", quietly = TRUE)) stop("BiocManager is not installed")
            BiocManager::install("limma", lib = lib, update = FALSE, ask = FALSE) }))
    if (!requireNamespace("remotes", quietly = TRUE)) {
        msgs <- c(msgs, "remotes is not installed, so lcmix and Primo cannot be installed from GitHub")
    } else {
        if (!requireNamespace("lcmix", quietly = TRUE))
            msgs <- c(msgs, attempt("lcmix", remotes::install_github("rforge/lcmix", subdir = "pkg",
                ref = "e076ba483d332fc372ec500ea6be7af42a3be1bb", lib = lib, dependencies = FALSE, upgrade = "never")))
        if (!requireNamespace("Primo", quietly = TRUE))
            msgs <- c(msgs, attempt("Primo", remotes::install_github("kjgleason/Primo",
                ref = "431adf58a93041c54ac8aae7337d4a57e146bef0", lib = lib, dependencies = FALSE, upgrade = "never",
                build_vignettes = FALSE)))
    }
    have_primo <- have()
    msgs <- msgs[nzchar(msgs)]
    install_note <- if (length(msgs)) paste(msgs, collapse = "; ") else "installed but still not loadable"
    cat(if (have_primo) "installed: the Primo checks run\n" else paste0("install failed: ", install_note, "\n"))
}
if (!have_primo) {
    why <- "the Primo package (or limma / lcmix) is not installed and the install attempt above failed; see envs/gwas-r.yml"
    for (w in c("tstat run", "pval run", "estimated alt_props", "conditional analysis", "input refusals")) skip(w, why)
} else {
    # --- tstat run --------------------------------------------------------------------------------
    o <- file.path(d, "t")
    r2 <- show(run(c(base_t, "--out", o)))
    check("tstat: exit 0", r2$status == 0)
    if (r2$status != 0) { cat(sprintf("\n%d passed, %d failed, %d skipped\n", passed, failed, skipped)); quit(status = 1L) }
    res <- fread(paste0(o, ".primo.tsv"))
    ppc <- grep("^pp_pattern_", names(res), value = TRUE)
    check("tstat: one column per association pattern (2^3 = 8)", length(ppc) == 8)
    check("tstat: posterior probabilities of each variant sum to 1", max(abs(rowSums(res[, ..ppc]) - 1)) < 1e-6)
    check("tstat: true GWAS+QTL variants have mean pp_gwas_and_any_qtl > 0.7",
          mean(res$pp_gwas_and_any_qtl[is_gq]) > 0.7)
    check("tstat: null variants have mean pp_gwas_and_any_qtl < 0.05", mean(res$pp_gwas_and_any_qtl[truth == "none"]) < 0.05)
    # coarse sanity bounds on Primo's own estimates (not tuned to the package's exact output): QTL-only
    # variants must sit far below the true GWAS+QTL ones
    check("tstat: QTL-only variants have mean pp_gwas_and_any_qtl < 0.3 and >= 0.6 below the true GWAS+QTL",
          mean(res$pp_gwas_and_any_qtl[truth %in% c("eQTL", "mQTL")]) < 0.3 &&
          mean(res$pp_gwas_and_any_qtl[is_gq]) - mean(res$pp_gwas_and_any_qtl[truth %in% c("eQTL", "mQTL")]) >= 0.6)
    check("tstat: top_pattern equals the simulated pattern for >= 90% of true GWAS+QTL variants",
          mean(res$top_pattern[is_gq] == truth[is_gq]) >= 0.9)
    calls <- res$pp_gwas_and_any_qtl > 0.8
    check("tstat: >= 90% of variants called at pp > 0.8 are true GWAS+QTL or the LD shadow",
          mean(is_gq[calls] | truth[calls] == "ld_shadow") >= 0.9)
    check("tstat: conditional_status is not_run without --ld", all(res$conditional_status == "not_run"))
    pis <- fread(paste0(o, ".primo.pis.tsv"))
    check("tstat: pis has 8 patterns summing to 1", nrow(pis) == 8 && abs(sum(pis$pi) - 1) < 1e-6)
    check("tstat: estimated share of the 'none' pattern is near the truth (0.85 +- 0.1)",
          abs(pis$pi[pis$pattern == "none"] - mean(truth == "none")) < 0.1)
    par <- fread(paste0(o, ".primo.params.tsv"))
    check("tstat: params record supplied alt_props and Primo's own Gamma estimate",
          all(par$alt_prop_source == "supplied") && grepl("estimated by Primo_tstat", par$gamma_source[1]))
    sm <- fread(paste0(o, ".primo.summary.tsv"))
    fdr <- sm$value[sm$metric == "bayes_fdr"]
    check("tstat: Bayesian FDR at pp > 0.8 is in [0, 0.2]", is.finite(fdr) && fdr >= 0 && fdr <= 0.2)

    # --- pval run -----------------------------------------------------------------------------------
    o <- file.path(d, "p")
    r3 <- show(run(c("--input", pin, "--studies", paste(studies, collapse = ","), "--mode", "pval", "--alt-props", alt_arg, "--out", o)))
    check("pval: exit 0", r3$status == 0)
    if (r3$status == 0) {
        rp <- fread(paste0(o, ".primo.tsv"))
        check("pval: true GWAS+QTL variants rank above nulls (mean pp 0.5 higher)",
              mean(rp$pp_gwas_and_any_qtl[is_gq]) - mean(rp$pp_gwas_and_any_qtl[truth == "none"]) > 0.5)
    }

    # --- estimated alt_props ----------------------------------------------------------------------
    o <- file.path(d, "est")
    r4 <- show(run(c(sub(alt_arg, "estimate", base_t, fixed = TRUE), "--out", o)))
    check("alt_props estimate: exit 0", r4$status == 0)
    if (r4$status == 0) {
        pe <- fread(paste0(o, ".primo.params.tsv"))
        check("alt_props estimate: source recorded as limma::propTrueNull", all(grepl("propTrueNull", pe$alt_prop_source)))
        check("alt_props estimate: each within 0.1 of the simulated share", all(abs(pe$alt_prop - true_alt) < 0.1))
    }

    # --- conditional analysis ---------------------------------------------------------------------
    leads <- file.path(d, "leads.txt"); writeLines(snp[lead_i], leads)
    nb <- snp[m]
    ids <- c(nb, snp[lead_i])
    ld <- data.table(SNP = ids, a = c(1, r), b = c(r, 1)); setnames(ld, c("SNP", ids))
    ldf <- file.path(d, "ld.tsv")
    # the LD file must cover every candidate: build it for all variants called before conditioning
    cand <- res$SNP[res$pp_gwas_and_any_qtl > 0.8 & res$SNP != snp[lead_i]]
    allids <- unique(c(cand, ids))
    L <- diag(length(allids)); dimnames(L) <- list(allids, allids)
    L[nb, snp[lead_i]] <- L[snp[lead_i], nb] <- r
    fwrite(data.table(SNP = allids, L), ldf, sep = "\t")
    o <- file.path(d, "cond")
    r5 <- show(run(c(base_t, "--out", o, "--ld", ldf, "--lead-snps", leads)))
    check("conditional: exit 0", r5$status == 0)
    if (r5$status == 0) {
        rc <- fread(paste0(o, ".primo.tsv"))
        row <- rc[SNP == nb]
        check("conditional: the LD shadow was a GWAS+QTL call before conditioning", row$pp_gwas_and_any_qtl > 0.8)
        # the wrapper's call must equal a direct Primo::Primo_conditional call on the same fit
        # (Primo prints its EM iterations; capture.output keeps them out of the check lines)
        invisible(utils::capture.output(fit <- Primo::Primo_tstat(betas = as.matrix(tab[, paste0(studies, ".BETA"), with = FALSE]),
                                  sds = as.matrix(tab[, paste0(studies, ".SE"), with = FALSE]),
                                  dfs = c(1998, 498, 498), alt_props = as.numeric(strsplit(alt_arg, ",")[[1]]))))
        k <- Primo::Primo_conditional(idx_snp = m, idx_leadsnps = lead_i, LD_mat = matrix(c(1, r, r, 1), 2), Primo_obj = fit)
        labs <- sub("^pp_pattern_", "", ppc)
        check("conditional: the LD shadow's conditional pattern equals a direct Primo_conditional call",
              row$conditional_pattern == labs[k] && row$conditional_status %in% c("kept", "failed"))
        # conditioning on a lead at r = 0 leaves the joint density unchanged, so the pattern cannot move
        indep <- rc[SNP %in% cand & SNP != nb]
        check("conditional: candidates at r = 0 to the lead keep their top pattern and are kept",
              nrow(indep) > 0 && all(indep$conditional_pattern == indep$top_pattern) && all(indep$conditional_status == "kept"))
        smc <- fread(paste0(o, ".primo.summary.tsv"))
        check("conditional: summary n_conditional_failed equals the rows marked failed",
              smc$value[smc$metric == "n_conditional_failed"] == sum(rc$conditional_status == "failed"))
        check("conditional: variants below the pp threshold are not_run",
              all(rc[!(SNP %in% c(cand, nb))]$conditional_status == "not_run"))
    }

    # --- refusals ---------------------------------------------------------------------------------
    bad <- copy(tab); bad[["GWAS.SE"]] <- NULL
    bf <- file.path(d, "bad.tsv"); fwrite(bad, bf, sep = "\t")
    rr <- run(c("--input", bf, tail(base_t, -2), "--out", file.path(d, "bad")))
    check("refused: a missing column is named", rr$status != 0 && grepl("GWAS.SE", rr$text))
    inc <- copy(tab); inc[1, GWAS.BETA := NA]
    incf <- file.path(d, "inc.tsv"); fwrite(inc, incf, sep = "\t")
    ri <- run(c("--input", incf, tail(base_t, -2), "--out", file.path(d, "inc")))
    check("refused: incomplete rows without --drop-incomplete", ri$status != 0 && grepl("drop-incomplete", ri$text))
    ri2 <- run(c("--input", incf, tail(base_t, -2), "--out", file.path(d, "inc2"), "--drop-incomplete"))
    check("--drop-incomplete: runs and logs the drop", ri2$status == 0 &&
          any(grepl("dropped 1 variant", readLines(file.path(d, "inc2.primo.log")))))
    nd <- base_t[-(which(base_t == "--dfs") + 0:1)]
    rd <- run(c(nd, "--out", file.path(d, "nodf")))
    check("refused: tstat without --dfs (no default)", rd$status != 0 && grepl("--dfs", rd$text))
    rl <- run(c(base_t, "--out", file.path(d, "noldl"), "--ld", ldf))
    check("refused: --ld without --lead-snps", rl$status != 0 && grepl("go together", rl$text))
    g <- matrix(c(1, 0.99, 0.99, 0.99, 1, -0.99, 0.99, -0.99, 1), 3, dimnames = list(studies, studies))
    gf <- file.path(d, "gamma.tsv"); fwrite(data.table(study = studies, g), gf, sep = "\t")
    rg <- run(c(base_t, "--out", file.path(d, "g"), "--gamma", gf))
    check("refused: a Gamma that is not positive definite", rg$status != 0 && grepl("positive definite", rg$text))
    cs <- copy(tab); cs[, GWAS.SE := 0.05]
    csf <- file.path(d, "constse.tsv"); fwrite(cs, csf, sep = "\t")
    rc2 <- run(c("--input", csf, tail(base_t, -2), "--out", file.path(d, "constse")))
    check("refused: identical SEs (no spread for limma::fitFDist), pointing to --mode pval",
          rc2$status != 0 && grepl("mode pval", rc2$text) && !file.exists(file.path(d, "constse.primo.tsv")))
    ra <- run(c(base_t, "--out", file.path(d, "anc"), "--gwas-ancestry", "AFR", "--study-ancestry", "eQTL:EUR,mQTL:AFR"))
    pa <- if (ra$status == 0) fread(file.path(d, "anc.primo.params.tsv")) else NULL
    check("ancestry: a QTL study of another ancestry is labelled MISMATCHED_ANCESTRY",
          !is.null(pa) && pa$ancestry_match[pa$study == "eQTL"] == "MISMATCHED_ANCESTRY" &&
          pa$ancestry_match[pa$study == "mQTL"] == "matched")
}

cat(sprintf("\n%d passed, %d failed, %d skipped\n", passed, failed, skipped))
quit(status = if (failed > 0) 1L else 0L)
