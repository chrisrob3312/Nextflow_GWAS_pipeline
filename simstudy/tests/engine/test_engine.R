#!/usr/bin/env Rscript
# ============================================================================
# simstudy/tests/engine/test_engine.R: tests of the integrated engine (simstudy/engine/)
# ============================================================================
#   Rscript simstudy/tests/engine/test_engine.R [--only <sections>] [--tmp <dir>] [--keep]
# Sections (comma-separated for --only): linalg, exact, today, reduce, kback, gate, spa, rules, calib, control, contract, cache
# Every dataset is simulated inline (tests/engine/helpers.R, tests/fixture.R) with fixed seeds; nothing else is read.
# Prints one line per check ("ok" / "FAIL") and "N passed, M failed"; exit 1 on any failure, 2 on a bad command line.
# Needs R packages data.table, Matrix, survival (optparse for the command line). coxme is used when installed (one
# section is then added to 'gate'); nothing here needs GENESIS.
# ============================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, "..", ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "tests", "fixture.R")); source(file.path(here, "helpers.R"))
suppressPackageStartupMessages(library(optparse))
opt <- tryCatch(ss_parse_args(list(
    make_option("--only", type = "character", default = "", help = "run these sections only (comma-separated): linalg, exact, today, reduce, kback, gate, spa, rules, calib, control, contract, cache"),
    make_option("--tmp", type = "character", default = "", help = "folder for the simulated datasets (default: a temporary folder)"),
    make_option("--keep", action = "store_true", default = FALSE, help = "keep the simulated datasets")),
    "Tests of the integrated engine: equivalence with lm / glm / coxph, the reductions, K = 2 and K = 5, the saddlepoint against a permutation distribution, the rules, null calibration, the negative control, the contract."),
    error = function(e) quit(status = 2))
ALL <- c("linalg", "exact", "today", "reduce", "kback", "gate", "spa", "rules", "calib", "control", "contract", "cache")
only <- if (nzchar(opt$only)) strsplit(opt$only, ",", fixed = TRUE)[[1]] else ALL
if (length(setdiff(only, ALL))) { cat("unknown section(s):", paste(setdiff(only, ALL), collapse = ", "), "\n"); quit(status = 2) }
source(file.path(SS_ROOT, "engine", "engine.R")); source(file.path(SS_ROOT, "engine", "today.R"))
suppressPackageStartupMessages(library(survival))
TMP <- if (nzchar(opt$tmp)) opt$tmp else tempfile("ss_engine_test_"); dir.create(TMP, recursive = TRUE, showWarnings = FALSE)
npass <- 0L; nfail <- 0L
check <- function(what, cond, detail = "") {
    ok <- isTRUE(tryCatch(cond, error = function(e) { detail <<- conditionMessage(e); FALSE }))
    if (ok) npass <<- npass + 1L else nfail <<- nfail + 1L
    cat(if (ok) "ok    " else "FAIL  ", what, if (nzchar(detail)) paste0("   [", detail, "]"), "\n", sep = "")
}
dsdir <- function(tag) { d <- file.path(TMP, tag); unlink(d, recursive = TRUE); d }
drop <- function(ds) if (!opt$keep) unlink(ds$dir, recursive = TRUE)
lim <- function(alpha, n, level = 0.999) stats::qbinom(c((1 - level) / 2, 1 - (1 - level) / 2), n, alpha) / n   # binomial limits of a type I error rate
rate <- function(r, t, alpha) { x <- r[test == t & status == "ok"]; c(mean(x$p < alpha), nrow(x)) }
within <- function(r, t, alpha) { a <- rate(r, t, alpha); l <- lim(alpha, a[2]); a[1] >= l[1] && a[1] <= l[2] }
fmt <- function(x) paste(format(signif(x, 3)), collapse = " ")
section <- function(s) { if (s %in% only) { cat("--", s, "\n"); TRUE } else FALSE }

# ---------------------------------------------------------------------------------------------------------------------
if (section("linalg")) {
    set.seed(1); B <- 6L; p <- 4L
    A <- array(0, c(B, p + 1L, p + 1L)); S <- vector("list", B); U <- vector("list", B)
    for (v in seq_len(B)) { M <- crossprod(matrix(rnorm(40 * p), 40)); u <- rnorm(p); S[[v]] <- M; U[[v]] <- u; A[v, 1:p, 1:p] <- M; A[v, 1:p, p + 1L] <- u; A[v, p + 1L, 1:p] <- u }
    for (k in 1:p) A <- eng_sweep(A, k)$A
    check("sweep: estimates equal solve() for 6 matrices at once", max(sapply(1:B, function(v) max(abs(A[v, 1:p, p + 1L] - solve(S[[v]], U[[v]]))))) < 1e-10)
    check("sweep: corner is minus the chi-square, diagonal minus the variances",
          max(sapply(1:B, function(v) abs(-A[v, p + 1L, p + 1L] - sum(U[[v]] * solve(S[[v]], U[[v]]))) + max(abs(-diag(A[v, 1:p, 1:p]) - diag(solve(S[[v]])))))) < 1e-10)
    A2 <- array(0, c(1, 2, 2)); A2[1, 1, 1] <- 0; A2[1, 2, 2] <- 3
    check("sweep: a zero pivot is left alone and reported", !eng_sweep(A2, 1L)$done[1] && identical(eng_sweep(A2, 1L)$A, A2))
    cmp <- eng_components(c(1, 2, 5, 8), c(2, 3, 6, 9), 10L)
    check("components: families {1,2,3} {5,6} {8,9}, singletons apart", length(unique(cmp)) == 6L && cmp[1] == cmp[3] && cmp[5] == cmp[6] && cmp[8] == cmp[9] && cmp[4] != cmp[1])
    Sm <- Matrix::bdiag(crossprod(matrix(rnorm(9), 3)) + diag(3), Matrix::Diagonal(2, 2), crossprod(matrix(rnorm(4), 2)) + diag(2))
    check("blockinv: equals the dense inverse", max(abs(as.matrix(eng_blockinv(Matrix::forceSymmetric(Sm), c(1, 1, 1, 2, 3, 4, 4))) - solve(as.matrix(Sm)))) < 1e-10)
    Pm <- cbind(c(0.03, 0.2, NA, 1e-20), c(0.5, 0.01, NA, 0.3), c(NA, 0.7, NA, 1e-18))
    ref <- sapply(1:4, function(i) { x <- Pm[i, !is.na(Pm[i, ])]; if (length(x)) acat(x) else NA })
    check("eng_acat: row-wise Cauchy combination equals bin/tractor_model.R acat() where every p is below 0.99, NA entries left out", isTRUE(all.equal(eng_acat(Pm), ref, tolerance = 1e-10)))
    pc <- eng_acat(rbind(c(1, 1e-10), c(1, 5e-8), c(1, 1), c(0.3, 1 + 1e-12), c(0, 1), c(1e-300, 1)))
    check("eng_acat truncates every p at 0.99 (ss_cauchy): c(1, 1e-10) ~ 2e-10, c(1, 5e-8) ~ 1e-7, two 1s give 0.99, p = 0 gives 0, 1e-300 with 1 stays tiny",
          abs(pc[1] / 2e-10 - 1) < 1e-3 && abs(pc[2] / 1e-7 - 1) < 1e-3 && abs(pc[3] - 0.99) < 1e-12 && pc[4] > 0.5 && pc[4] < 1 && pc[5] == 0 && pc[6] < 1e-299 && pc[6] > 0, fmt(pc))
    if (!exists("cmp_cauchy")) sys.source(file.path(SS_ROOT, "comparators", "tractor.R"), envir = globalenv())
    Pg <- rbind(Pm, c(1, 1e-10, NA), c(1, 1, 1e-8), c(1, 1, 1), c(1e-16, 0.5, NA), c(2e-15, 1, 0.999), c(0.99, 0.991, 0.5))
    check("eng_acat and the comparators' cmp_cauchy are the same function: identical on a grid with NA, 1, near-1 and sub-1e-15 p", identical(eng_acat(Pg), cmp_cauchy(Pg)))
}

# ---------------------------------------------------------------------------------------------------------------------
if (section("exact") || "today" %in% only) {
    dsU <- eng_test_dataset(dsdir("u3"), n = 500, K = 3, m = 120, seed = 1)
    hU <- ss_read_hap(dsU, dsU$idx$null); GU <- ss_dose(hU); XU <- ss_covariates(dsU); vidU <- dsU$variants$variant_id[dsU$idx$null]
}
if ("exact" %in% only) {
    r <- run_gwas(dsU, "quant", 1, "mega", "base"); r <- r[match(vidU, variant_id)]; y <- ss_pheno(dsU, "quant", 1)$y; ok <- r$status == "ok"
    lmr <- t(sapply(which(ok), function(j) summary(lm(y ~ GU[, j] + XU))$coefficients[2, c(1, 3)]))
    df <- length(y) - ncol(XU) - 2; z2 <- (df + 1) * lmr[, 2]^2 / (df + lmr[, 2]^2)      # score chi-square from lm's t (same residual variance under the null)
    check("quantitative, unrelated: beta equals lm()", max(abs(r$beta[ok] - lmr[, 1])) < 1e-9, fmt(max(abs(r$beta[ok] - lmr[, 1]))))
    check("quantitative, unrelated: score statistic equals lm()'s t, mapped to the score scale", max(abs(r$stat[ok]^2 - z2)) < 1e-8, fmt(max(abs(r$stat[ok]^2 - z2))))
    check("quantitative, unrelated: no relatedness term was fitted (tau 0, fixed-effects null)", attr(run_gwas(dsU, "quant", 1, "mega", "base"), "null")$ALL$tau == 0)
    # feature 'robust': the HC1 sandwich score test, by hand from lm (no relatives: every person is their own cluster)
    rr <- run_gwas(dsU, "quant", 1, "mega", "robust"); rr <- rr[match(vidU, variant_id)]; okr <- rr$status == "ok"
    X1 <- cbind(1, XU); e0 <- lm.fit(X1, y)$residuals; Gt <- GU[, okr] - X1 %*% qr.coef(qr(X1), GU[, okr]); nn <- length(y); pp <- qr(X1)$rank
    zr <- colSums(Gt * e0) / sqrt(colSums(Gt^2 * e0^2) * nn / (nn - pp))
    check("feature robust, quantitative, unrelated: the score statistic equals the HC1 sandwich score test by hand; beta stays the model's",
          sum(okr) > 50 && max(abs(rr$stat[okr] - zr)) < 1e-8 && max(abs(rr$beta[okr] - r$beta[okr])) < 1e-12 && all(grepl("robust=1;v_ratio=", rr$rule_other[okr])), fmt(max(abs(rr$stat[okr] - zr))))
    check("feature robust: not_applicable for binary and time to event, and in local-ancestry mode",
          all(run_gwas(dsU, "binary", 1, "mega", "robust")$status == "not_applicable") && all(run_gwas(dsU, "tte", 1, "mega", "robust")$status == "not_applicable") &&
          all(run_gwas(dsU, "quant", 1, "local", "robust")$status == "not_applicable"))
    r <- run_gwas(dsU, "binary", 1, "mega", "base"); r <- r[match(vidU, variant_id)]; y <- ss_pheno(dsU, "binary", 1)$y; ok <- r$status == "ok"
    g0 <- glm(y ~ XU, family = binomial); rao <- sapply(which(ok), function(j) anova(g0, glm(y ~ XU + GU[, j], family = binomial), test = "Rao")$Rao[2])
    check("binary, unrelated: score statistic equals glm's score (Rao) test", max(abs(r$stat[ok]^2 - rao) / pmax(1, rao)) < 1e-4, fmt(max(abs(r$stat[ok]^2 - rao))))
    r <- run_gwas(dsU, "tte", 1, "mega", "base"); r <- r[match(vidU, variant_id)]; ph <- ss_pheno(dsU, "tte", 1); ok <- r$status == "ok"
    c0 <- coxph(Surv(ph$time, ph$event) ~ XU, ties = "breslow")
    sc <- sapply(which(ok), function(j) coxph(Surv(ph$time, ph$event) ~ XU + GU[, j], ties = "breslow", init = c(coef(c0), 0), iter.max = 0)$score)
    check("time to event, unrelated: score statistic equals survival::coxph's score test", max(abs(r$stat[ok]^2 - sc) / pmax(1, sc)) < 1e-6, fmt(max(abs(r$stat[ok]^2 - sc))))
    # TEST option 'lagakos': martingale-residual score with the genotype-side variance given the allele count. No relatives,
    # pooled frequency q = allele count / 2n: z = (G'r - 2q sum r) / sqrt(2q(1 - q) (sum r^2 - (sum r)^2 / n)); with the
    # saddlepoint switched off (spa_cutoff 99) the p is the normal p of that z
    rl <- run_gwas(dsU, "tte", 1, "mega", "lagakos", spa_cutoff = 99); rl <- rl[match(vidU, variant_id)]; okl <- rl$status == "ok"
    rm0 <- residuals(c0, "martingale"); q <- colSums(GU) / (2 * nrow(GU)); nn <- nrow(GU)
    zl <- (colSums(GU * rm0) - 2 * q * sum(rm0)) / sqrt(2 * q * (1 - q) * (sum(rm0^2) - sum(rm0)^2 / nn))
    check("TEST option lagakos (time to event, no relatives, saddlepoint off): p = normal p of the martingale score over its allele-count-conditional genotype variance; gvar=1; quantitative is not_applicable",
          sum(okl) > 50 && max(abs(log(rl$p[okl]) - log(2 * pnorm(-abs(zl[okl]))))) < 1e-6 && all(grepl("gvar=1", rl$rule_other[okl])) && all(rl$rule_spa[okl] == 0) &&
          all(run_gwas(dsU, "quant", 1, "mega", "lagakos")$status == "not_applicable"), fmt(max(abs(log(rl$p[okl]) - log(2 * pnorm(-abs(zl[okl])))))))
    # S10: delayed entry (tte_entry__r001; 40 % enter late at someone else's time, exact ties included): every null and
    # score uses counting-process risk sets, as coxph(Surv(entry, time, event)); the exact refit cannot take entry, so it is skipped
    dsE <- eng_test_dataset(dsdir("entry"), n = 400, K = 3, m = 60, entry_share = 0.4, event_rate = 0.5, seed = 31)
    phE <- ss_pheno(dsE, "tte", 1); XE <- ss_covariates(dsE); vE <- dsE$variants$variant_id[dsE$idx$null]; GE <- ss_dose(ss_read_hap(dsE, dsE$idx$null))
    c0 <- coxph(Surv(phE$entry, phE$time, phE$event) ~ XE, ties = "breslow")
    scE <- sapply(seq_along(vE), function(j) coxph(Surv(phE$entry, phE$time, phE$event) ~ XE + GE[, j], ties = "breslow", init = c(coef(c0), 0), iter.max = 0)$score)
    scN <- sapply(seq_along(vE), function(j) coxph(Surv(phE$time, phE$event) ~ XE + GE[, j], ties = "breslow", init = c(coef(coxph(Surv(phE$time, phE$event) ~ XE, ties = "breslow")), 0), iter.max = 0)$score)
    for (md in c("mega", "local")) { rE <- run_gwas(dsE, "tte", 1, md, "base"); rE <- rE[test == "total"][match(vE, variant_id)]; okE <- rE$status == "ok"
        check(sprintf("S10, time to event with delayed entry, %s base: the total score statistic equals coxph(Surv(entry, time, event))'s score test (and not the one that ignores entry)", md),
              !is.null(phE$entry) && sum(okE) > 30 && max(abs(rE$stat[okE]^2 - scE[okE]) / pmax(1, scE[okE])) < 1e-6 && max(abs(rE$stat[okE]^2 - scN[okE])) > 1e-3, fmt(max(abs(rE$stat[okE]^2 - scE[okE])))) }
    rF <- run_gwas(dsE, "tte", 1, "mega", "firth", refit_p = 1)
    check("S10, delayed entry: the exact refit (which cannot take entry) is skipped and says so (refit=skipped_entry, rule_refit 0, p = scan p)",
          all(grepl("refit=skipped_entry", rF$rule_other)) && all(rF$rule_refit == 0, na.rm = TRUE) && identical(rF$p, rF$p_base))
    drop(dsE)
    check("p_base is the normal p of stat; base leaves p = p_base", all(abs(r$p_base[ok] - 2 * pnorm(-abs(r$stat[ok]))) < 1e-12) && identical(r$p[ok], r$p_base[ok]))
}
if ("today" %in% only) {
    for (tr in c("quant", "binary", "tte")) {
        x <- ss_engine_today(dsU, tr, "B", list(rep = 1)); e <- run_gwas(dsU, tr, 1, "local", "base")
        m <- merge(x[status == "ok"], e[status == "ok"], by = c("variant_id", "test"))
        dd <- max(abs(log(m$p_base.x) - log(m$p_base.y)))
        check(sprintf("%s, mode B base: every normal-theory p (total, anc1-3, joint, het; %d rows) equals today's engine (bin/tractor_model.R test_chunk)", tr, nrow(m)),
              nrow(m) > 500 && all(c("total", "anc1", "anc2", "anc3", "joint", "het") %in% m$test) && dd < 1e-6, fmt(dd))
    }
}
if (exists("dsU")) drop(dsU)

# ---------------------------------------------------------------------------------------------------------------------
if (section("reduce")) {
    ds1 <- eng_test_dataset(dsdir("one"), n = 400, K = 3, m = 150, maf = c(0.02, 0.3), one_ancestry = TRUE, prevalence = 0.1, seed = 2)
    for (tr in c("binary", "tte")) {
        a <- run_gwas(ds1, tr, 1, "mega", "spamix", spa_cutoff = 0); b <- run_gwas(ds1, tr, 1, "mega", "spagrm", spa_cutoff = 0); cc <- run_gwas(ds1, tr, 1, "mega", "melded", spa_cutoff = 0, refit_p = 0)
        ok <- a$status == "ok"
        check(sprintf("%s, one ancestry: individual-AF saddlepoint (SPAmix-type) equals the pooled one", tr), sum(ok) > 50 && max(abs(log(a$p[ok]) - log(b$p[ok]))) < 1e-8)
        check(sprintf("%s, no relatives: relatives-aware saddlepoint (SPAGRM-type) equals the independent one, and so does the melded", tr),
              is.null(eng_pairs(ss_read_ibd(ds1), seq_len(ds1$n), ds1$samples)) && max(abs(log(b$p[ok]) - log(a$p[ok]))) < 1e-8 &&
              (tr == "tte" || max(abs(log(cc$p[ok]) - log(a$p[ok]))) < 1e-8))
    }
    drop(ds1)
    # component level: a related pair whose sharing probability goes to 0 gives the independent answer
    set.seed(3); n <- 60L; T <- 4L; q <- 0.15
    al <- matrix(rbinom(2 * n * T, 1, q), 2 * n, T); al[1, ] <- 1; r <- rexp(n) - 1; Wm <- matrix(rep(r, 2), 2 * n, T); Qm <- matrix(colMeans(al), 2 * n, T, byrow = TRUE)
    s <- colSums(Wm * al); Tg <- matrix(colSums(al), T, 1)
    smp <- data.table(iid = paste0("i", 1:n), fid = paste0("f", 1:n), pid = "0", mid = "0")
    ibd0 <- data.table(i = seq(1L, 19L, 2L), j = seq(2L, 20L, 2L), kinship = 0, ibd1 = 1e-9, ibd2 = 0)
    ibd1 <- data.table(i = seq(1L, 19L, 2L), j = seq(2L, 20L, 2L), kinship = 0.25, ibd1 = 1, ibd2 = 0)
    p_ind <- eng_spa_two_sided(eng_cgf_chunk(Wm, Qm, NULL, 1L, Tg), s)$p
    p_0 <- eng_spa_two_sided(eng_cgf_chunk(Wm, Qm, NULL, 1L, Tg, pairs = eng_pairs(ibd0, 1:n, smp)), s)$p
    p_1 <- eng_spa_two_sided(eng_cgf_chunk(Wm, Qm, NULL, 1L, Tg, pairs = eng_pairs(ibd1, 1:n, smp)), s)$p
    check("CGF: pairs that share with probability ~0 give the independent saddlepoint p", max(abs(log(p_0) - log(p_ind))) < 1e-5, fmt(max(abs(log(p_0) - log(p_ind)))))
    check("CGF: real sib pairs change the p (the pair term is not a no-op)", max(abs(log(p_1) - log(p_ind))) > 1e-3)
    # S1: melded (and every genotype-side feature, the double-count control included) reduces EXACTLY to base where no rule fires: nobody related, fst 0,
    # |z| below spa_cutoff -> the same p as base, rule_spa 0, gvar=0 (and for a quantitative trait groupvar=0)
    dsC <- eng_test_dataset(dsdir("clean"), n = 800, K = 3, m = 200, maf = c(0.05, 0.5), fst = 0, seed = 4)
    for (md in c("mega", "local")) for (tr in c("quant", "binary", "tte")) {
        b <- run_gwas(dsC, tr, 1, md, "base")
        for (f in c("melded", if (md == "local") c("spamix", "spamixlocal", "spagrm", "double") else c("spamix", "spagrm"))) {
            m <- run_gwas(dsC, tr, 1, md, f); mm <- merge(b, m, by = c("variant_id", "test"), suffixes = c(".b", ".m"))
            q <- mm[status.b == "ok" & abs(stat.b) < 2 & test %in% c("total", "shared", paste0("anc", 1:3))]
            fired <- mm[status.m == "ok" & rule_spa.m == 1]
            check(sprintf("S1 clean cell, %s, %s, %s: p identical to base at all %d 1-df tests with |z| < spa_cutoff (rule_spa 0, gvar=0%s); %d tests with |z| >= cutoff went to the saddlepoint",
                          md, tr, f, nrow(q), if (tr == "quant" && f == "melded") ", groupvar=0" else "", nrow(fired)),
                  nrow(q) > 100 && identical(q$p.b, q$p.m) && all(q$rule_spa.m == 0) && all(grepl("gvar=0", q$rule_other.m)) &&
                  (!(tr == "quant" && f == "melded") || all(grepl("groupvar=0", q$rule_other.m))) && all(abs(fired$stat.m) >= 2))
            if (md == "local") {
                # S1 for the K-df test: on a row where no background's saddlepoint fired (and gvar=0) the joint p is
                # base's quadratic form, bit for bit (joint=model); the sum of chi-squares only where one fired (joint=sum)
                j <- mm[test == "joint" & status.b == "ok" & status.m == "ok"]; j0 <- j[rule_spa.m == 0]; j1 <- j[rule_spa.m == 1]
                check(sprintf("S1 clean cell, local, %s, %s: joint p identical to base at all %d rows where no background fired (joint=model), sum form at the %d where one did (joint=sum)",
                              tr, f, nrow(j0), nrow(j1)),
                      nrow(j0) > 50 && identical(j0$p.b, j0$p.m) && identical(j0$stat.b, j0$stat.m) && all(grepl("joint=model", j0$rule_other.m)) &&
                      all(grepl("joint=sum", j1$rule_other.m)) && identical(j$p_base.b, j$p_base.m))
            }
        }
    }
    # ... and the rule fires where it should: relatives present -> genotype-side variance (gvar=1); unequal spreads -> groupvar=1
    dsP <- eng_test_dataset(dsdir("pairs"), n = 400, K = 3, m = 40, npair = 60, fam_sd = 0.8, group_sd = c(1, 3, 1, 1), seed = 6)
    mq <- run_gwas(dsP, "quant", 1, "mega", "melded"); sq <- run_gwas(dsP, "quant", 1, "mega", "spamix")
    check("S1 rules fire: with sib pairs melded uses the genotype-side variance (gvar=1), spamix (no pair model) keeps the model variance (gvar=0); with residual sd 3 in one group, 1 in the others, groupvar=1",
          all(grepl("gvar=1", mq$rule_other)) && all(grepl("gvar=0", sq$rule_other)) && all(grepl("groupvar=1", mq$rule_other)))
    drop(dsP)
    drop(dsC)
}

# ---------------------------------------------------------------------------------------------------------------------
if (section("kback")) {
    for (K in c(2L, 5L)) {
        dsK <- eng_test_dataset(dsdir(paste0("k", K)), n = 600, K = K, m = 80, maf = c(0.03, 0.4), npair = 60, fam_sd = 0.8, seed = 10 + K)
        for (tr in c("quant", "binary", "tte")) for (f in c("base", "melded")) {
            r <- run_gwas(dsK, tr, 1, "local", f); want <- c("total", "shared", paste0("anc", seq_len(K)), "joint", "het", if (f == "melded") c("acat", "primary"))
            prob <- ss_validate_results(ss_finalize(r, list(cell_id = dsK$cell_id, block = dsK$block, rep = 1L, method_id = paste0("eng.la.", f), trait = tr, mode = "B", analysis = "la", runtime_sec = 0)), dsK)
            check(sprintf("K = %d, %s, %s: every test present (%s), rows valid, joint df never above K, no failure", K, tr, f, paste(want, collapse = " ")),
                  setequal(unique(r$test), want) && !length(prob) && all(r[test == "joint" & status == "ok"]$df <= K) && max(r[test == "joint"]$df, na.rm = TRUE) == K &&
                  !any(grepl("^failed", r$status)) && mean(r$status == "ok") > 0.6, paste(c(prob, fmt(mean(r$status == "ok"))), collapse = "; "))
        }
        drop(dsK)
    }
}

# ---------------------------------------------------------------------------------------------------------------------
if (section("gate")) {
    dsG <- eng_test_dataset(dsdir("gate"), n = 300, K = 2, m = 20, npair = 100, fam_sd = 1, event_rate = 0.5, seed = 21)
    ph <- ss_pheno(dsG, "tte", 1); X <- ss_covariates(dsG); grm <- ss_read_grm(dsG); G <- ss_dose(ss_read_hap(dsG, 1:20)) + 0
    nul <- eng_null("tte", time = ph$time, event = ph$event, X = X, grm = grm, backend = "fallback")
    check("Cox frailty null (fallback fitter): converged, tau > 0, the martingale residuals sum to 0", nul$converged && nul$tau > 0 && abs(sum(nul$r)) < 1e-8, sprintf("tau %s, %d passes", fmt(nul$tau), nul$iter))
    Wd <- as.matrix(eng_cox_W(nul$cox, diag(dsG$n))); Psi <- as.matrix(grm); Md <- solve(diag(dsG$n) + nul$tau * Wd %*% Psi) %*% Wd
    Xc <- nul$X1; Qd <- Md - Md %*% Xc %*% solve(crossprod(Xc, Md %*% Xc)) %*% crossprod(Xc, Md)
    d <- max(abs(crossprod(G, eng_projector(nul, "model")(G)) - crossprod(G, Qd %*% G))) / max(abs(crossprod(G, Qd %*% G)))
    check("GATE-style Cox variance: the sparse operator equals the dense (I + tau W Psi)^-1 W, projected on the covariates", d < 1e-8, fmt(d))
    v1 <- colSums(G * eng_projector(nul, "model")(G)); v0 <- colSums(G * eng_projector(nul, "plain")(G))
    check("GATE-style variance is below the plain Cox information when tau > 0", all(v1 < v0))
    nul0 <- eng_null("tte", time = ph$time, event = ph$event, X = X, grm = Matrix::Diagonal(dsG$n))
    # S10: delayed entry in the Cox information and the frailty null: W by hand from counting-process risk sets
    set.seed(22); en <- vapply(seq_len(dsG$n), function(i) { c <- ph$time[ph$time < ph$time[i]]; if (runif(1) < 0.4 && length(c)) c[sample.int(length(c), 1)] else 0 }, 0)
    nulE <- eng_null("tte", time = ph$time, event = ph$event, X = X, grm = grm, backend = "fallback", entry = en); cp <- nulE$cox
    ut <- sort(unique(ph$time[ph$event == 1])); Wh <- diag(cp$mu)
    for (t in ut) { R <- en < t & ph$time >= t; pj <- cp$w * R / sum(cp$w * R); Wh <- Wh - sum(ph$event == 1 & ph$time == t) * tcrossprod(pj) }
    check("S10, delayed entry: the Cox information W equals the counting-process Breslow information by hand; the frailty null with entry converges and its martingale residuals sum to 0",
          max(abs(as.matrix(eng_cox_W(cp, diag(dsG$n))) - Wh)) < 1e-10 && nulE$converged && abs(sum(nulE$r)) < 1e-8 && max(abs(nulE$r - nul$r)) > 1e-3, sprintf("tau %s", fmt(nulE$tau)))
    check("no related pair: the relatedness term drops out, and the two variances are the same", nul0$tau == 0 && max(abs(eng_projector(nul0, "model")(G) - eng_projector(nul0, "plain")(G))) < 1e-10)
    c0 <- coxph(Surv(ph$time, ph$event) ~ X, ties = "breslow")
    check("no related pair: the Cox null equals survival::coxph (coefficients, martingale residuals)", max(abs(nul0$beta - coef(c0))) < 1e-6 && max(abs(nul0$r - residuals(c0, "martingale"))) < 1e-6)
    for (tr in c("quant", "binary")) { y <- ss_pheno(dsG, tr, 1)$y; nq <- eng_null(tr, y = y, X = X, grm = grm, backend = "fallback")
        P <- eng_projector(nq, "model"); Sg <- if (tr == "quant") nq$tau * Psi + diag(nq$s2, dsG$n) else nq$tau * Psi + diag(1 / nq$w)
        Si <- solve(Sg); X1 <- nq$X1; Pd <- Si - Si %*% X1 %*% solve(crossprod(X1, Si %*% X1)) %*% crossprod(X1, Si)
        check(sprintf("%s mixed-model null (fallback fitter): converged; the projector equals the dense Sigma^-1 projected on the covariates", tr),
              nq$converged && max(abs(crossprod(G, P(G)) - crossprod(G, Pd %*% G))) / max(abs(crossprod(G, Pd %*% G))) < 1e-8, sprintf("tau %s", fmt(nq$tau))) }
    yq <- ss_pheno(dsG, "quant", 1)$y; ng <- eng_null("quantitative", y = yq, X = X, grm = grm, group = dsG$samples$group, groupvar = TRUE)
    check("per-group residual variance: one variance per group of 10 or more people", length(ng$s2_groups) >= 2 && length(ng$s2) == length(ng$s2_groups) && all(ng$s2 > 0), paste(paste(ng$s2_groups, collapse = " "), fmt(ng$s2)))
    if (ss_has_pkg("coxme")) {
        nc <- eng_null("tte", time = ph$time, event = ph$event, X = X, grm = grm, backend = "coxme")
        check("coxme backend: runs, labelled coxme, residuals sum to 0, usable by the variance operator", grepl("^coxme", nc$backend) && abs(sum(nc$r)) < 1e-8 && all(colSums(G * eng_projector(nc, "model")(G)) > 0), sprintf("tau %s (fallback %s)", fmt(nc$tau), fmt(nul$tau)))
    } else cat("skip   coxme backend: R package coxme is not installed (the fallback fitter is used and says so in rule_other: null=fallback)\n")
    # S3: melded, time to event, mega / stratified: the GATE-style projection cannot reach the p (the p comes from the
    # genotype side with pairs, and tau = 0 without), so it is skipped (var=plain); the p is the same as with it
    m1 <- run_gwas(dsG, "tte", 1, "mega", "melded", null_backend = "fallback", refit_p = 0)
    orig_plan <- eng_plan; eng_plan <- function(...) { p <- orig_plan(...); if (p$features == "melded") p$variance <- "model"; p }
    m2 <- run_gwas(dsG, "tte", 1, "mega", "melded", null_backend = "fallback", refit_p = 0); eng_plan <- orig_plan
    ml <- run_gwas(dsG, "tte", 1, "local", "melded", null_backend = "fallback", refit_p = 0)
    check("S3: mega melded, time to event, with relatives: GATE-style projection skipped (var=plain, gvar=1) and the p is identical to the run with it; local-ancestry melded keeps it (var=model)",
          all(grepl("var=plain", m1$rule_other)) && all(grepl("gvar=1", m1$rule_other)) && all(grepl("var=model", m2$rule_other)) && identical(m1$p, m2$p) && any(m1$p_base != m2$p_base, na.rm = TRUE) && all(grepl("var=model", ml$rule_other)))
    check("GENESIS backend: says it is not wired rather than running something else", inherits(tryCatch(eng_null("binary", y = ss_pheno(dsG, "binary", 1)$y, X = X, grm = grm, backend = "genesis"), error = function(e) e), "error"))
    drop(dsG)
}

# ---------------------------------------------------------------------------------------------------------------------
if (section("spa")) {
    # With one pooled allele frequency and the allele count held fixed, the null distribution of the score IS the
    # permutation distribution of the alleles over the haplotypes: an exact reference for the saddlepoint.
    set.seed(31); n <- 150L; r <- c(rep(0.95, 8), rep(-0.05, n - 8)) + rnorm(n, 0, 0.01); r <- r - mean(r)      # a rare-event residual: very skewed
    Wm <- matrix(rep(r, 2), 2 * n, 1); cnt <- 12L; nperm <- 2e5
    sims <- replicate(nperm, sum(Wm[sample.int(2 * n, cnt), 1])); mu0 <- cnt * mean(Wm)
    res <- sapply(c(0.99, 0.999, 0.9995), function(qq) { s <- as.numeric(quantile(sims, qq)); pe <- mean(abs(sims - mu0) >= abs(s - mu0) - 1e-12)
        ps <- eng_spa_two_sided(eng_cgf_chunk(Wm, matrix(cnt / (2 * n), 2 * n, 1), NULL, 1L, matrix(cnt, 1, 1)), s)$p
        pn <- 2 * pnorm(-abs(s - mu0) / sd(sims)); c(exact = pe, spa = ps, normal = pn) })
    check("saddlepoint vs the permutation distribution (skewed residuals, 12 copies): within a factor 1.5 at p ~ 0.01, 0.001, 0.0005",
          all(abs(log(res["spa", ] / res["exact", ])) < log(1.5)), paste0("exact ", fmt(res["exact", ]), " | spa ", fmt(res["spa", ]), " | normal ", fmt(res["normal", ])))
    check("... where the normal approximation is off by more than a factor 3", any(abs(log(res["normal", ] / res["exact", ])) > log(3)))
    # two backgrounds, each count fixed: permute within background (continuous skewed weights)
    r2 <- rgamma(n, 0.4); r2 <- r2 - mean(r2); W2 <- matrix(c(r2, sample(r2)), 2 * n, 1)
    bg <- rep(c(1L, 2L), each = n); c1 <- 6L; c2 <- 9L; Tg <- matrix(c(c1, c2), 1, 2)
    sims2 <- replicate(nperm, sum(W2[sample.int(n, c1), 1]) + sum(W2[n + sample.int(n, c2), 1])); mu2 <- c1 * mean(W2[1:n]) + c2 * mean(W2[n + 1:n])
    res2 <- sapply(c(0.99, 0.999, 0.9998), function(qq) { s <- as.numeric(quantile(sims2, qq)); pe <- mean(abs(sims2 - mu2) >= abs(s - mu2) - 1e-12)
        c(exact = pe, spa = eng_spa_two_sided(eng_cgf_chunk(W2, matrix(rep(c(c1, c2) / n, each = n), 2 * n, 1), matrix(bg, 2 * n, 1), 2L, Tg), s)$p, normal = 2 * pnorm(-abs(s - mu2) / sd(sims2))) })
    check("saddlepoint with two background counts held fixed vs permutation within background: within a factor 1.3 at p ~ 0.01, 0.001, 0.0002",
          all(abs(log(res2["spa", ] / res2["exact", ])) < log(1.3)), paste0("exact ", fmt(res2["exact", ]), " | spa ", fmt(res2["spa", ]), " | normal ", fmt(res2["normal", ])))
    far <- eng_spa_two_sided(eng_cgf_chunk(Wm, matrix(cnt / (2 * n), 2 * n, 1), NULL, 1L, matrix(cnt, 1, 1)), sum(sort(Wm, decreasing = TRUE)[1:cnt]) + 1)
    check("a score beyond anything the genotypes can produce gives no p (failed), never a made-up one", is.na(far$p) && far$failed)
}

# ---------------------------------------------------------------------------------------------------------------------
if (section("rules")) {
    dsR <- eng_test_dataset(dsdir("rules"), n = 500, K = 3, m = 150, maf = c(0.01, 0.2), npair = 50, fam_sd = 0.8, prevalence = 0.12, event_rate = 0.3, seed = 41)
    b <- run_gwas(dsR, "binary", 1, "local", "base")
    check("base: no rule exists (rule_spa, rule_firth, rule_refit all NA), p = p_base", all(is.na(b$rule_spa)) && all(is.na(b$rule_firth)) && all(is.na(b$rule_refit)) && identical(b[status == "ok" & test == "total"]$p, b[status == "ok" & test == "total"]$p_base))
    tot <- b[test == "total"]
    check("mac_min: variants below it are not_applicable with p NA, the others ok", all(tot[mac < 10]$status == "not_applicable") && all(is.na(tot[mac < 10]$p)) && all(tot[mac >= 10]$status == "ok") && any(tot$mac < 10))
    hi <- run_gwas(dsR, "binary", 1, "local", "base", mac_min = 40)
    check("mac_min is an argument: 40 gates more variants than 10", sum(hi[test == "total"]$status == "not_applicable") > sum(tot$status == "not_applicable"))
    a1 <- b[test == "anc1"]; lo <- run_gwas(dsR, "binary", 1, "local", "base", bg_min_count = 3)
    check("bg_min_count (R5): a background below it has no test of its own and leaves the joint test (df drops, bg_dropped says how many)",
          all(a1[mac < 10]$status == "not_applicable") && any(b[test == "joint" & status == "ok"]$df < 3) && any(grepl("bg_dropped=[12]", b$rule_other)) &&
          sum(lo[test == "anc1"]$status == "ok") > sum(a1$status == "ok"))
    s0 <- run_gwas(dsR, "binary", 1, "local", "spamixlocal", spa_cutoff = 0); s9 <- run_gwas(dsR, "binary", 1, "local", "spamixlocal", spa_cutoff = 99)
    k1 <- s0$test %in% c("total", "shared", "anc1", "anc2", "anc3") & s0$status == "ok"
    check("spa_cutoff (R1): 0 sends every 1-df test through the saddlepoint (rule_spa 1), 99 none (rule_spa 0)", all(s0$rule_spa[k1] == 1) && all(s9$rule_spa[k1] == 0) && sum(k1) > 300)
    sk <- run_gwas(dsR, "binary", 1, "local", "spamixlocal", spa_cutoff = 99, spa_skew_eps = 0.05)
    check("spa_skew_eps (R1): with the |z| rule out of reach, the skewness rule alone fires for some tests", sum(sk$rule_spa == 1, na.rm = TRUE) > 0 && sum(sk$rule_spa == 1, na.rm = TRUE) < sum(k1))
    sw <- run_gwas(dsR, "binary", 1, "local", "spamixlocal", spa_cutoff = "0")
    check("arguments given as text (the sweeps file) are read as numbers", identical(sw$p, s0$p))
    js9 <- s9[test == "joint" & status == "ok"]; bj <- b[test == "joint" & status == "ok"][match(js9$variant_id, variant_id)]
    check("the joint test of a genotype-side saddlepoint is the sum of its backgrounds' chi-squares where a saddlepoint fired (spa_cutoff 0: every tested row, joint=sum), base's quadratic form where none did (spa_cutoff 99: joint=model, p identical to base); p_base keeps the model K-df test",
          all(grepl("joint=sum", s0[test == "joint" & status == "ok"]$rule_other)) && all(is.na(s0[test == "joint" & status != "ok"]$p)) && all(!is.na(s0[test == "joint" & status == "ok"]$p_base)) &&
          nrow(js9) > 50 && all(grepl("joint=model", js9$rule_other)) && identical(js9$p, bj$p))
    fl <- run_gwas(dsR, "binary", 1, "local", "firth", refit_p = 0.2, firth_events = 1e6, refit_replaces = "effect"); fn <- run_gwas(dsR, "binary", 1, "local", "firth", refit_p = 0.2, firth_events = 0); f0 <- run_gwas(dsR, "binary", 1, "local", "firth", refit_p = 0)
    check("refit_p (R3): variants with a p below it are refitted (rule_refit 1) and only those; 0 switches the refit off for the run and says so (rule_refit 0)",
          sum(fl[test == "total"]$rule_refit) > 3 && sum(fl[test == "total"]$rule_refit) < 0.6 * nrow(fl[test == "total"]) && all(f0$rule_refit == 0))
    check("firth_events (R2): the refit is Firth's when the carrier events are below it (rule_firth 1), ordinary above unless the ordinary fit diverges (bin/tractor_model.R's own fallback)",
          all(fl[rule_refit == 1 & test == "total"]$rule_firth == 1) && mean(fn[rule_refit == 1 & test == "total"]$rule_firth) < 0.5 && all(fl[rule_refit == 0]$rule_firth == 0))
    rf <- fl[test == "total" & rule_refit == 1]; bb <- b[test == "total"][match(rf$variant_id, variant_id)]
    check("refit_replaces = 'effect': beta and se come from the refit, the p stays the scan p, the refit p is in rule_other (p_refit=)", all(rf$p == bb$p) && any(abs(rf$beta - bb$beta) > 1e-6) && all(grepl("p_refit=", rf$rule_other)))
    fa <- run_gwas(dsR, "binary", 1, "local", "firth", refit_p = 0.2); ra <- fa[test == "total" & rule_refit == 1]
    check("S2: the feature 'firth' on its own replaces the scan p by the refit p (default refit_replaces = 'all' for it), at every refitted variant",
          nrow(ra) > 3 && all(ra$p != b[test == "total"][match(ra$variant_id, variant_id)]$p) && all(abs(ra$p - as.numeric(sub(".*p_refit=([^;]+).*", "\\1", ra$rule_other))) / ra$p < 1e-5))
    ml <- run_gwas(dsR, "binary", 1, "local", "melded", refit_p = 0.2, refit_replaces = "all"); mr <- ml[test == "total" & rule_refit == 1]; m0 <- run_gwas(dsR, "binary", 1, "local", "melded", refit_p = 0)
    check("S2: melded keeps one p rule whatever refit_replaces says: the scan p (saddlepoint where R1 fired); the refit fills beta / se and p_refit=",
          nrow(mr) > 3 && identical(mr$p, m0[test == "total"][match(mr$variant_id, variant_id)]$p) && all(grepl("p_refit=", mr$rule_other)))
    # S2: type I error of the firth feature alone, rare variants (maf 0.006-0.015), 3 % cases / 5 % events
    dsF2 <- eng_test_dataset(dsdir("firth"), n = 1500, K = 3, m = 2000, maf = c(0.006, 0.015), prevalence = 0.03, event_rate = 0.05, seed = 61)
    vf <- dsF2$variants$variant_id[dsF2$idx$null]
    for (tr in c("binary", "tte")) {
        b0 <- run_gwas(dsF2, tr, 1, "mega", "base", variants = vf); f0 <- run_gwas(dsF2, tr, 1, "mega", "firth", variants = vf, refit_p = 0.01)
        mm <- merge(b0, f0, by = c("variant_id", "test")); ch <- mm[p.x != p.y]
        a0 <- rate(b0, "total", 0.001); a1 <- rate(f0, "total", 0.001); l1 <- lim(0.001, a1[2])
        check(sprintf("S2: %s, maf ~0.01, firth alone (refit_p 0.01): the p changes at exactly the %d refitted variants; type I at 0.001 %s (base %s, upper limit %s), not above base",
                      tr, sum(f0$rule_refit == 1), fmt(a1[1]), fmt(a0[1]), fmt(l1[2])),
              nrow(ch) > 0 && setequal(ch$variant_id, f0[rule_refit == 1]$variant_id) && a1[1] <= l1[2] && a1[1] <= a0[1] && rate(f0, "total", 0.01)[1] <= lim(0.01, a1[2])[2])
    }
    drop(dsF2)
    m <- run_gwas(dsR, "tte", 1, "local", "melded", refit_p = 0.05)
    check("melded: one saddlepoint, fed by the pair CGF with local + global frequencies (af=both, rel=pairs50), GATE-style variance, Firth and ACAT in the same call",
          all(grepl("af=both", m$rule_other)) && all(grepl("rel=pairs50", m$rule_other)) && all(grepl("var=model", m$rule_other)) && all(c("acat", "primary") %in% m$test) && sum(m$rule_refit == 1) > 0)
    ok <- s0[status == "ok" & test %in% c("total", "shared", "anc1") & rule_spa == 1 & p > 1e-300]
    check("p-consistent SE: where the saddlepoint changed the p, |beta| / se gives that p back", nrow(ok) > 100 && max(abs(2 * pnorm(-abs(ok$beta / ok$se)) - ok$p) / ok$p) < 1e-6 && all(grepl("se=p", ok$rule_other)))
    na1 <- run_gwas(dsR, "quant", 1, "local", "firth"); na2 <- run_gwas(dsR, "tte", 1, "mega", "spamixlocal"); na3 <- run_gwas(dsR, "binary", 1, "mega", "gatevar")
    check("a feature that does not exist for the trait or mode returns not_applicable, not a silent base run", all(sapply(list(na1, na2, na3), function(x) inherits(x, "ss_status") && x$status == "not_applicable")))
    st <- run_gwas(dsR, "quant", 1, "stratified", "base")
    check("stratified: one block of rows per group, stratum = the group", setequal(unique(st$stratum), dsR$groups) && all(st$test == "total") && nrow(st) == length(dsR$groups) * length(c(dsR$idx$null, dsR$idx$causal)))
    kv <- file.path(TMP, "settings.tsv"); ss_write_kv(list(spa_cutoff = 0, mac_min = 40), kv)
    sf <- run_gwas(dsR, "binary", 1, "local", "spamixlocal", settings = kv); sg <- run_gwas(dsR, "binary", 1, "local", "spamixlocal", settings = kv, mac_min = 10)
    check("settings file: fills in arguments that were not given; an argument given in the call wins", sum(sf[test == "total"]$status == "ok") == sum(hi[test == "total"]$status == "ok") && identical(sg$p, s0$p))
    check("an unknown feature set stops with an error", inherits(tryCatch(run_gwas(dsR, "quant", 1, "mega", "everything"), error = function(e) e), "error"))
    drop(dsR)
}

# ---------------------------------------------------------------------------------------------------------------------
if (section("calib")) {
    # (1) rare variants, an unbalanced binary trait, nobody related: the plain score test is inflated in the tail and the saddlepoint must fix it
    dsB <- eng_test_dataset(dsdir("rare"), n = 2000, K = 3, m = 6000, maf = c(0.004, 0.03), prevalence = 0.04, event_rate = 0.08, seed = 11)
    vid <- dsB$variants$variant_id[dsB$idx$null]
    r0 <- run_gwas(dsB, "binary", 1, "mega", "base", variants = vid); a <- rate(r0, "total", 0.001)
    check(sprintf("rare + unbalanced binary, base: inflated at 0.001 (%s over %d null variants, upper limit %s)", fmt(a[1]), a[2], fmt(lim(0.001, a[2])[2])), a[1] > lim(0.001, a[2])[2])
    for (f in c("spa", "spamix", "spagrm", "melded")) { r <- run_gwas(dsB, "binary", 1, "mega", f, variants = vid)
        check(sprintf("rare + unbalanced binary, %s: type I error within binomial limits at 0.05 (%s) and 0.001 (%s), no failed saddlepoint", f, fmt(rate(r, "total", 0.05)[1]), fmt(rate(r, "total", 0.001)[1])),
              within(r, "total", 0.05) && within(r, "total", 0.001) && !any(grepl("^failed", r$status))) }
    v2 <- vid[seq_len(3000)]
    r <- run_gwas(dsB, "binary", 1, "local", "melded", variants = v2)
    for (tst in c("total", "shared", "joint", "acat", "primary"))
        check(sprintf("rare + unbalanced binary, mode B melded, %s: within binomial limits at 0.05 (%s) and 0.001 (%s)", tst, fmt(rate(r, tst, 0.05)[1]), fmt(rate(r, tst, 0.001)[1])), within(r, tst, 0.05) && within(r, tst, 0.001))
    pa <- r[test %in% paste0("anc", 1:3) & status == "ok"]; l5 <- lim(0.05, nrow(pa)); l1 <- lim(0.001, nrow(pa))
    check(sprintf("rare + unbalanced binary, mode B melded, the three backgrounds' own tests pooled (%d): within limits at 0.05 (%s) and 0.001 (%s)", nrow(pa), fmt(mean(pa$p < 0.05)), fmt(mean(pa$p < 0.001))),
          mean(pa$p < 0.05) >= l5[1] && mean(pa$p < 0.05) <= l5[2] && mean(pa$p < 0.001) <= l1[2])
    drop(dsB)
    # (1b) the same design for time to event (8 % events), three independent datasets pooled. One dataset is one
    # phenotype: its tail counts move more than three pooled ones (seed 11 above gives 0.016 at 0.01 for the total
    # test, and the exact within-background permutation test gives the same excess on that dataset).
    PT <- list()
    for (sd in 12:14) { dsT <- eng_test_dataset(dsdir(paste0("rare_t", sd)), n = 2000, K = 3, m = 6000, maf = c(0.004, 0.03), prevalence = 0.04, event_rate = 0.08, seed = sd)
        vt <- dsT$variants$variant_id[dsT$idx$null]; vl <- vt[seq_len(1500)]
        add <- function(tag, r) PT[[tag]] <<- rbind(PT[[tag]], r[, .(test, p, status)])
        add("mega base", run_gwas(dsT, "tte", 1, "mega", "base", variants = vt)); add("mega melded", run_gwas(dsT, "tte", 1, "mega", "melded", variants = vt))
        add("la base", run_gwas(dsT, "tte", 1, "local", "base", variants = vl)); add("la melded", run_gwas(dsT, "tte", 1, "local", "melded", variants = vl)); drop(dsT) }
    a <- rate(PT[["mega base"]], "total", 0.001)
    check(sprintf("rare variants + few events, time to event, base: inflated at 0.001 (%s over %d null tests in 3 datasets, upper limit %s)", fmt(a[1]), a[2], fmt(lim(0.001, a[2])[2])), a[1] > lim(0.001, a[2])[2])
    check(sprintf("rare variants + few events, time to event, melded (mode A): within binomial limits at 0.05 (%s) and 0.001 (%s), no failed saddlepoint", fmt(rate(PT[["mega melded"]], "total", 0.05)[1]), fmt(rate(PT[["mega melded"]], "total", 0.001)[1])),
          within(PT[["mega melded"]], "total", 0.05) && within(PT[["mega melded"]], "total", 0.001) && !any(grepl("^failed", PT[["mega melded"]]$status)))
    for (tst in c("total", "joint", "primary"))
        check(sprintf("rare variants + few events, time to event, mode B melded, %s: within binomial limits at 0.05 (%s) and 0.001 (%s)", tst, fmt(rate(PT[["la melded"]], tst, 0.05)[1]), fmt(rate(PT[["la melded"]], tst, 0.001)[1])),
              within(PT[["la melded"]], tst, 0.05) && within(PT[["la melded"]], tst, 0.001))
    jb <- rate(PT[["la base"]], "joint", 0.001)
    check(sprintf("... where the base joint test is inflated at 0.001 (%s over %d, upper limit %s)", fmt(jb[1]), jb[2], fmt(lim(0.001, jb[2])[2])), jb[1] > lim(0.001, jb[2])[2])
    # (2) common variants, sib pairs with a shared family effect
    dsF <- eng_test_dataset(dsdir("fam"), n = 1500, K = 3, m = 3000, maf = c(0.01, 0.3), npair = 500, fam_sd = 1.2, prevalence = 0.15, event_rate = 0.4, seed = 12)
    vid <- dsF$variants$variant_id[dsF$idx$null]
    FAMRES <- list()
    for (tr in c("quant", "binary", "tte")) for (f in c("base", "spagrm", "melded")) { r <- run_gwas(dsF, tr, 1, "mega", f, variants = vid, null_backend = "fallback"); FAMRES[[paste(tr, f)]] <- r
        if (tr == "tte" && f == "base") { a <- rate(r, "total", 0.05); check(sprintf("families, time to event, base (plain Cox information on a frailty null): conservative at 0.05 (%s), as the plan says", fmt(a[1])), a[1] < lim(0.05, a[2])[1]); next }
        check(sprintf("families (500 sib pairs), %s, %s: within binomial limits at 0.05 (%s) and 0.001 (%s)", tr, f, fmt(rate(r, "total", 0.05)[1]), fmt(rate(r, "total", 0.001)[1])), within(r, "total", 0.05) && within(r, "total", 0.001)) }
    r <- run_gwas(dsF, "tte", 1, "mega", "gatevar", variants = vid, null_backend = "fallback")
    check(sprintf("families, time to event, gatevar (GATE-style variance, fallback null): within binomial limits at 0.05 (%s) and 0.001 (%s)", fmt(rate(r, "total", 0.05)[1]), fmt(rate(r, "total", 0.001)[1])), within(r, "total", 0.05) && within(r, "total", 0.001))
    r <- run_gwas(dsF, "quant", 1, "mega", "robust", variants = vid)
    check(sprintf("families, quantitative, robust (sandwich summed within families): within binomial limits at 0.05 (%s) and 0.001 (%s)", fmt(rate(r, "total", 0.05)[1]), fmt(rate(r, "total", 0.001)[1])), within(r, "total", 0.05) && within(r, "total", 0.001))
    r <- run_gwas(dsF, "quant", 1, "mega", "groupvar", variants = vid)
    check(sprintf("families, quantitative, groupvar: within binomial limits at 0.05 (%s) and 0.001 (%s)", fmt(rate(r, "total", 0.05)[1]), fmt(rate(r, "total", 0.001)[1])), within(r, "total", 0.05) && within(r, "total", 0.001))
    if ("control" %in% only) {
        rd <- run_gwas(dsF, "quant", 1, "mega", "double", variants = vid, null_backend = "fallback"); a <- rate(rd, "total", 0.05); m <- rate(FAMRES[["quant melded"]], "total", 0.05)
        cat("--", "control", "\n")
        check(sprintf("negative control: 'double' (relatives corrected twice) is outside the binomial limits at 0.05 where melded is inside (double %s, melded %s, limits %s)", fmt(a[1]), fmt(m[1]), fmt(lim(0.05, a[2]))),
              (a[1] > lim(0.05, a[2])[2] || a[1] < lim(0.05, a[2])[1]) && within(FAMRES[["quant melded"]], "total", 0.05))
        check("negative control: 'double' differs from 'melded' only where the saddlepoint ran or the variance ratio applies, and is the same call otherwise (same null, same rows)",
              nrow(rd) == nrow(FAMRES[["quant melded"]]) && mean(rd$p != FAMRES[["quant melded"]]$p, na.rm = TRUE) > 0.5)
    }
    drop(dsF)
}

# ---------------------------------------------------------------------------------------------------------------------
if (section("contract")) {
    fx <- dsdir("fixture"); dir.create(fx, recursive = TRUE); ss_make_fixture(fx, n = 240, K = 3, m_null = 40, seed = 5); ds <- ss_open_dataset(fx)
    reg <- ss_registry(); ids <- reg$method_id[grepl("^eng\\.", reg$method_id) | reg$method_id == "ref.today.la"]
    rg <- data.table::fread(file.path(SS_ROOT, "lib", "rungs.tsv"), sep = "\t", na.strings = "NA")
    check("lib/rungs.tsv: every engine feature id has exactly one row; rungs 0..6 in ladder order (base, spa, spamix, spamixlocal, spagrm, the small-sample fixes, melded); T and IC listed as add-ons, not present",
          identical(names(rg), c("feature", "rung", "label", "kind", "present", "what")) && all(ENG_FEATURES %in% rg$feature) && !anyDuplicated(rg$feature) &&
          identical(rg[kind == "rung"]$feature, c("base", "spa", "spamix", "spamixlocal", "spagrm", "gatevar", "groupvar", "firth", "melded")) &&
          identical(as.integer(rg[kind == "rung"]$rung), c(0L, 1L, 2L, 3L, 4L, 5L, 5L, 5L, 6L)) && all(is.na(rg[kind != "rung"]$rung)) &&
          all(rg[feature %in% c("fhcombo", "intcens")]$present == 0) && all(rg[feature %in% ENG_FEATURES]$present == 1))
    check("the registry holds 31 engine ids and ref.today.la, all served by simstudy/engine/", sum(grepl("^eng\\.", ids)) == 31L && "ref.today.la" %in% ids && all(reg[method_id %in% ids]$file %in% c("engine/engine.R", "engine/today.R")))
    all_res <- list(); bad <- character(0); nrun <- 0L; nna <- 0L
    for (id in ids) for (tr in names(SS_TRAITS)) {
        o <- ss_run_method(id, ds, tr, 1L, registry = reg); nrun <- nrun + 1L
        if (o$call$status == "not_applicable") nna <- nna + 1L
        if (!o$call$status %in% c("ok", "not_applicable")) bad <- c(bad, paste(id, tr, o$call$status))
        all_res[[length(all_res) + 1L]] <- o$results
    }
    check(sprintf("every engine id x trait through the runner (%d calls, %d not applicable by the registry): none failed, none not_installed", nrun, nna), !length(bad), paste(head(bad, 4), collapse = " | "))
    res <- data.table::rbindlist(all_res, use.names = TRUE)
    prob <- ss_validate_results(res, ds, reg)
    check(sprintf("the %d result rows pass ss_validate_results against the dataset and the registry", nrow(res)), !length(prob), paste(head(prob, 3), collapse = " | "))
    sw <- ss_sweeps(); o <- ss_run_method("eng.la.melded", ds, "binary", 1L, args = ss_kv(sw$args[sw$tag == "c0"][1]), tag = "c0", registry = reg)
    check("a settings sweep (tag c0: spa_cutoff 0) runs through the runner and is recorded as eng.la.melded#c0", o$call$status == "ok" && all(o$results$method_id == "eng.la.melded#c0") && all(o$results[test == "total" & status == "ok"]$rule_spa == 1))
    out <- file.path(TMP, "engine.results.tsv.gz"); ss_write_results(res, out, ds, reg)
    rc <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(file.path(SS_ROOT, "tests", "contract_test.R")), "--results", shQuote(out), "--dataset", shQuote(fx)), stdout = TRUE, stderr = TRUE)
    check("simstudy/tests/contract_test.R --results <engine rows> --dataset <fixture> passes", is.null(attr(rc, "status")) && any(grepl("passed, 0 failed", rc)), paste(tail(rc, 2), collapse = " | "))
    cli <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(file.path(SS_ROOT, "engine", "run_gwas.R")), "--dataset", shQuote(fx), "--trait", "tte", "--mode", "local", "--features", "melded", "--out", shQuote(file.path(TMP, "cli.tsv.gz"))), stdout = TRUE, stderr = TRUE)
    check("command line: simstudy/engine/run_gwas.R writes the same rows as the function", is.null(attr(cli, "status")) && file.exists(file.path(TMP, "cli.tsv.gz")) &&
          isTRUE(all.equal(ss_fread(file.path(TMP, "cli.tsv.gz"))$p, run_gwas(ds, "tte", 1, "local", "melded")$p, tolerance = 1e-6)), paste(tail(cli, 1), collapse = ""))
    hp <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(file.path(SS_ROOT, "engine", "run_gwas.R")), "--help"), stdout = TRUE, stderr = TRUE)
    check("command line: --help lists every rule cutoff", all(sapply(c("spa_cutoff", "spa_skew_eps", "firth_events", "refit_p", "bg_min_count", "mac_min"), function(k) any(grepl(k, hp)))))
    if (!opt$keep) unlink(fx, recursive = TRUE)
}
# ---------------------------------------------------------------------------------------------------------------------
if (section("cache")) {
    dsH <- eng_test_dataset(dsdir("cache"), n = 300, K = 3, m = 40, npair = 40, fam_sd = 0.8, event_rate = 0.4, seed = 51)
    eng_cache_clear(); fresh <- list()
    for (f in c("base", "spagrm", "melded")) { eng_cache_clear(); fresh[[f]] <- run_gwas(dsH, "tte", 1, "mega", f, null_backend = "fallback") }
    eng_cache_clear(); cached <- lapply(setNames(nm = c("base", "spagrm", "melded")), function(f) run_gwas(dsH, "tte", 1, "mega", f, null_backend = "fallback"))
    st <- eng_cache_stats()
    check(sprintf("null cache: three feature sets on one trait x replicate fit the time-to-event null once (fits %d, memory hits %d)", st$fit, st$memory),
          st$fit == 1L && st$memory == 2L && grepl("null_cache=fit", cached$base$rule_other[1]) && grepl("null_cache=memory", cached$melded$rule_other[1]))
    check("null cache: a cached null gives the same p, beta and se as a fresh fit, for every feature set",
          all(vapply(names(fresh), function(f) identical(fresh[[f]]$p, cached[[f]]$p) && identical(fresh[[f]]$beta, cached[[f]]$beta) && identical(fresh[[f]]$se, cached[[f]]$se), NA)))
    sr <- run_gwas(dsH, "tte", 1, "stratified", "base", null_backend = "fallback"); nfit <- sum(vapply(attr(sr, "null"), function(x) x$status == "ok", NA))
    run_gwas(dsH, "quant", 1, "mega", "base"); run_gwas(dsH, "quant", 1, "mega", "groupvar")
    check(sprintf("null cache: another pooling (each of %d fitted strata), another trait and another null option (groupvar) are separate entries", nfit), nfit >= 1L && eng_cache_stats()$fit == 1L + nfit + 2L)
    v1 <- dsH$variants$variant_id[1:10]; v2 <- dsH$variants$variant_id[11:30]; n0 <- eng_cache_stats()$fit
    b1 <- run_gwas(dsH, "tte", 1, "mega", "base", variants = v1, null_backend = "fallback"); b2 <- run_gwas(dsH, "tte", 1, "mega", "base", variants = v2, null_backend = "fallback")
    check("null cache: variant blocks reuse the null and give the rows of the whole run", eng_cache_stats()$fit == n0 &&
          isTRUE(all.equal(rbind(b1, b2)[order(variant_id)]$p, cached$base[variant_id %in% c(v1, v2)][order(variant_id)]$p, tolerance = 1e-10)))
    cdir <- file.path(TMP, "nullcache"); dir.create(cdir)
    eng_cache_clear(); d1 <- run_gwas(dsH, "tte", 1, "mega", "melded", null_backend = "fallback", null_cache_dir = cdir)
    eng_cache_clear(); d2 <- run_gwas(dsH, "tte", 1, "mega", "melded", null_backend = "fallback", null_cache_dir = cdir)
    check("null cache on disk: a second process (memory emptied) reads the null from null_cache_dir (null_cache=disk), same p",
          length(list.files(cdir, "^engnull_.*\\.rds$")) == 1L && grepl("null_cache=disk", d2$rule_other[1]) && identical(d1$p, d2$p) && identical(d1$p, fresh$melded$p))
    eng_cache_clear(); drop(dsH)
}

if (!opt$keep && !nzchar(opt$tmp)) unlink(TMP, recursive = TRUE)
cat(sprintf("%d passed, %d failed\n", npass, nfail))
quit(status = if (nfail > 0L) 1L else 0L)
