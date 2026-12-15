#!/usr/bin/env Rscript
# ============================================================================
# sim_binary_relatedness.R: type-I error of the binary traits' relatedness routes in families, under the null
# ============================================================================
#   Rscript tests/sim/sim_binary_relatedness.R <s2> <case_fraction> <maf> <n_reps> <snps_per_rep> <joint_per_rep> <out.rds> [seed]
#   Rscript tests/sim/sim_binary_relatedness.R --summary <dir with the .rds outputs>
# Needs survival, Matrix, data.table, GENESIS and GWASTools (the gwas-r env). docs/methods/SPA_CORRECTION.md, section 11.
#
# The families of tests/sim/sim_spagrm.R (n = 1000, 55 % in families: 100 full-sibling pairs, 100 parent-child pairs,
# 50 trios, 450 unrelated people), here with local ancestry: every founder haplotype carries a background (A with
# probability 0.5) and an allele drawn with that background's frequency (maf on A, 2 x maf on B), and is passed on
# whole, so relatives share alleles and backgrounds. The outcome: logit P(case) = a + 0.5 x1 + 0.5 x2 + b, b ~ N(0,
# s2 x GRM) (a polygenic family effect), a tuned to the case fraction; independent of every genotype: every test is null.
# Routes (each p from the pipeline's own code, bin/tractor_model.R; the nulls from GENESIS, as the adapter):
#   all_glm_normal / all_glm_spa   logistic regression on everyone, relatives treated as independent: the normal p,
#                                  and fastSPA (what the uncorrected-for-relatives route would give)
#   unrelated                      BINARY_RELATEDNESS=unrelated, and auto where few relatives: logistic regression on
#                                  bin/unrelated_set.R's set (kinship > 0.0884: each trio's child, one of each pair), fastSPA
#   grm                            BINARY_RELATEDNESS=grm, and auto where many relatives: the GENESIS logistic mixed model
#                                  with the GRM, everyone; fastSPA with the GRM's variance (G'PG, SAIGE's rescaling)
# P_TOTAL (the total dose, 1 df) for snps_per_rep variants per replicate (vectorised score, spa_p1 where |z| >= 2), and
# P_JOINT (the two background doses given local ancestry, 2 df) for the first joint_per_rep of them through
# test_variant_tractor(): the score test, and the reported P_JOINT (the refit below 1e-4 where the null has no GRM; the
# uncorrected score test on the grm route).
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
alphas <- c(0.05, 0.01, 1e-3, 1e-4)
tot_methods <- c("all_glm_normal", "all_glm_spa", "unrelated", "grm")
joint_methods <- c("joint_all_score", "joint_all", "joint_unrelated_score", "joint_unrelated", "joint_grm")

if (length(args) && args[1] == "--summary") {
    fs <- list.files(args[2], "\\.rds$", full.names = TRUE)
    rows <- list()
    for (f in fs) {
        r <- readRDS(f)
        for (part in c("tot", "joint")) {
            d <- r[[part]]
            for (m in if (part == "tot") tot_methods else joint_methods) {
                p <- d[[m]]; n <- sum(!is.na(p))
                oe <- vapply(alphas, function(a) { o <- sum(p < a, na.rm = TRUE); sprintf("%.2f (%d/%.1f)", o / (n * a), o, n * a) }, "")
                rows[[length(rows) + 1]] <- data.frame(s2 = r$s2, maf = r$maf, cases = sprintf("%.0f%%", 100 * r$case_share), test = part, method = m, tests = n,
                                                       setNames(as.list(oe), paste0("alpha ", format(alphas))), check.names = FALSE)
            }
        }
    }
    t <- do.call(rbind, rows)
    cat("| ", paste(names(t), collapse = " | "), " |\n|", paste(rep("---", ncol(t)), collapse = "|"), "|\n", sep = "")
    for (i in seq_len(nrow(t))) cat("| ", paste(unlist(t[i, ]), collapse = " | "), " |\n", sep = "")
    quit(save = "no")
}

s2 <- as.numeric(args[1]); cf <- as.numeric(args[2]); maf <- as.numeric(args[3]); n_reps <- as.integer(args[4])
B <- as.integer(args[5]); BJ <- as.integer(args[6]); out <- args[7]; seed <- if (length(args) >= 8) as.integer(args[8]) else 1L
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(GENESIS); library(GWASTools) })
source(file.path(here, "..", "..", "bin", "tractor_model.R"))
source(file.path(here, "..", "..", "bin", "unrelated_set.R"))
set.seed(seed)

# --- the families (as tests/sim/sim_spagrm.R) and their GRM (2 x kinship) -------------------------------------------
D <- rbind(data.table(fam = rep(sprintf("S%03d", 1:100), each = 2), role = "sib"),
           data.table(fam = rep(sprintf("P%03d", 1:100), each = 2), role = rep(c("parent", "child"), 100)),
           data.table(fam = rep(sprintf("T%03d", 1:50), each = 3), role = rep(c("father", "mother", "child"), 50)),
           data.table(fam = sprintf("U%03d", 1:450), role = "single"))
D[, id := paste0(fam, "_", seq_len(.N)), by = fam]
n <- nrow(D)
K <- diag(n); dimnames(K) <- list(D$id, D$id)
rel_pair <- function(a, b) { K[a, b] <<- 0.5; K[b, a] <<- 0.5 }
for (f in unique(D$fam[D$role == "sib"])) { i <- which(D$fam == f); rel_pair(i[1], i[2]) }
for (f in unique(D$fam[D$role == "parent"])) { i <- which(D$fam == f); rel_pair(i[1], i[2]) }
for (f in unique(D$fam[D$role == "father"])) { i <- which(D$fam == f); rel_pair(i[1], i[3]); rel_pair(i[2], i[3]) }
Lc <- t(chol(K))
iu <- match(select_unrelated(K / 2, 0.0884, seed = seed)$kept, D$id)

# gene dropping of (allele, background) haplotypes: list(la = A haplotypes per person, dA, dB = ALT alleles on A / B), n x B
drop_hap <- function(B, maf) {
    hap <- function(k) { bg <- matrix(rbinom(k * B, 1, 0.5), k, B); al <- matrix(rbinom(k * B, 1, ifelse(bg == 1, maf, 2 * maf)), k, B); list(bg = bg, al = al) }
    pick <- function(h1, h2) { s <- matrix(rbinom(length(h1$bg), 1, 0.5), nrow(h1$bg)); list(bg = h1$bg * s + h2$bg * (1 - s), al = h1$al * s + h2$al * (1 - s)) }
    out <- list(la = matrix(0L, n, B), dA = matrix(0L, n, B), dB = matrix(0L, n, B))
    put <- function(rows, h1, h2) {
        out$la[rows, ] <<- h1$bg + h2$bg; out$dA[rows, ] <<- h1$al * h1$bg + h2$al * h2$bg; out$dB[rows, ] <<- h1$al * (1 - h1$bg) + h2$al * (1 - h2$bg)
    }
    i1 <- which(D$role == "sib")[c(TRUE, FALSE)]; k <- length(i1)
    f1 <- hap(k); f2 <- hap(k); m1 <- hap(k); m2 <- hap(k)
    put(i1, pick(f1, f2), pick(m1, m2)); put(i1 + 1, pick(f1, f2), pick(m1, m2))
    ip <- which(D$role == "parent"); k <- length(ip)
    a1 <- hap(k); a2 <- hap(k); o1 <- hap(k); o2 <- hap(k)
    put(ip, a1, a2); put(ip + 1, pick(a1, a2), pick(o1, o2))
    it <- which(D$role == "father"); k <- length(it)
    a1 <- hap(k); a2 <- hap(k); b1 <- hap(k); b2 <- hap(k)
    put(it, a1, a2); put(it + 1, b1, b2); put(it + 2, pick(a1, a2), pick(b1, b2))
    is <- which(D$role == "single"); k <- length(is)
    put(is, hap(k), hap(k))
    out
}
# a GENESIS null (logistic; with the GRM or without), as the adapter fits it, and the vectorised score / variance of G's columns
fit_null <- function(y, X, ids, grm = NULL) {
    ann <- data.frame(scanID = ids, y = y, X)
    nm <- suppressWarnings(fitNullModel(ScanAnnotationDataFrame(ann), outcome = "y", covars = colnames(X),
                                        cov.mat = if (!is.null(grm)) grm[ids, ids] else NULL, family = binomial(), verbose = FALSE))
    ops <- genesis_ops(nm, length(ids))
    lp <- nm$fit$linear.predictor
    mu <- if (!is.null(lp)) plogis(lp) else nm$fit$fitted.values     # as the adapter (2 Dec 2026)
    L <- .as_L(nm, length(ids)); CX <- as.matrix(nm$CX); CXCXI <- as.matrix(nm$CXCXI)
    UV <- function(G) { Dt <- .crossL(L, G); list(U = as.numeric(crossprod(G, ops$PY)), V = colSums(Dt^2) - colSums(crossprod(CXCXI, Dt) * crossprod(CX, Dt))) }
    # varcomp 0 where GENESIS estimated it at zero and fitted a GLM instead (its null then has no varComp)
    list(ops = ops, mu = mu, UV = UV, spa = spa_prepare("bernoulli", X = X, mu = mu, cutoff = 2),
         varcomp = if (is.null(nm$varComp)) 0 else unname(nm$varComp[1]))
}
spa_tot <- function(nl, G) {
    uv <- nl$UV(G); z <- uv$U / sqrt(uv$V); p <- 2 * pnorm(-abs(z))
    for (j in which(abs(z) >= 2)) p[j] <- spa_p1(nl$spa, uv$U[j], uv$V[j], g = G[, j])$p
    list(p = p, p_normal = 2 * pnorm(-abs(z)))
}
joint_p <- function(nl, H, rows, y, X, cols, refit) {
    o <- test_opts(spa = nl$spa, refit = if (refit) list(type = "binary", y = y, X = X) else NULL, refit_p = 1e-4, firth_events = 10, events = y)
    t(vapply(cols, function(j) {
        la <- H$la[rows, j]; r <- test_variant_tractor(list(B = 2 - la), list(A = H$dA[rows, j], B = H$dB[rows, j]), list(A = la, B = 2 - la), nl$ops,
                                                         c("A", "B"), "A", mac_min = 5, opts = o)
        c(score = r$joint$p_score %||% NA_real_, reported = r$joint$p %||% NA_real_, df = r$joint$df %||% NA_real_)
    }, numeric(3)))
}

tot <- list(); joint <- list(); t0 <- Sys.time(); cs <- numeric(); vc <- numeric()
for (r in seq_len(n_reps)) {
    b <- sqrt(s2) * as.numeric(Lc %*% rnorm(n))
    X <- cbind(x1 = rbinom(n, 1, 0.5), x2 = rnorm(n))
    eta0 <- 0.5 * X[, 1] + 0.5 * X[, 2] + b
    a <- uniroot(function(a) mean(plogis(a + eta0)) - cf, c(-20, 20))$root
    y <- rbinom(n, 1, plogis(a + eta0)); cs <- c(cs, mean(y))
    H <- drop_hap(B, maf)
    G <- H$dA + H$dB
    keep <- apply(G, 2, var) > 0 & apply(G[iu, , drop = FALSE], 2, var) > 0
    Gk <- G[, keep, drop = FALSE]; storage.mode(Gk) <- "double"
    n_all <- fit_null(y, X, D$id); n_un <- fit_null(y[iu], X[iu, , drop = FALSE], D$id[iu]); n_grm <- fit_null(y, X, D$id, K)
    vc <- c(vc, n_grm$varcomp)
    pa <- spa_tot(n_all, Gk); pu <- spa_tot(n_un, Gk[iu, , drop = FALSE]); pg <- spa_tot(n_grm, Gk)
    alt <- colSums(Gk)
    tot[[r]] <- data.frame(rep = r, mac = pmin(alt, 2 * n - alt), all_glm_normal = pa$p_normal, all_glm_spa = pa$p, unrelated = pu$p, grm = pg$p)
    jc <- which(keep)[seq_len(min(BJ, sum(keep)))]
    ja <- joint_p(n_all, H, seq_len(n), y, X, jc, TRUE); ju <- joint_p(n_un, H, iu, y[iu], X[iu, , drop = FALSE], jc, TRUE)
    jg <- joint_p(n_grm, H, seq_len(n), y, X, jc, FALSE)
    two <- ja[, "df"] == 2 & ju[, "df"] == 2 & jg[, "df"] == 2       # the joint test proper: both backgrounds tested in every route
    joint[[r]] <- data.frame(rep = r, joint_all_score = ja[two, "score"], joint_all = ja[two, "reported"], joint_unrelated_score = ju[two, "score"],
                             joint_unrelated = ju[two, "reported"], joint_grm = jg[two, "reported"])
    cat(sprintf("rep %d/%d: %d total-dose tests, %d joint tests, cases %.0f%%, GRM variance component %.3f, %.0f s\n", r, n_reps, ncol(Gk), sum(two),
                100 * mean(y), n_grm$varcomp, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
res <- list(s2 = s2, case_fraction = cf, maf = maf, seed = seed, n = n, n_unrelated = length(iu), case_share = mean(cs), varcomp = vc,
            tot = do.call(rbind, tot), joint = do.call(rbind, joint), secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
saveRDS(res, out)
cat(sprintf("s2=%g cases=%.2f maf=%g: %d total-dose and %d joint tests in %.0f s; O/E at %s:\n", s2, cf, maf, nrow(res$tot), nrow(res$joint), res$secs, paste(alphas, collapse = " / ")))
for (m in tot_methods) cat(sprintf("  %-22s %s\n", m, paste(vapply(alphas, function(a) sprintf("%.2f", mean(res$tot[[m]] < a, na.rm = TRUE) / a), ""), collapse = " / ")))
for (m in joint_methods) cat(sprintf("  %-22s %s\n", m, paste(vapply(alphas, function(a) sprintf("%.2f", mean(res$joint[[m]] < a, na.rm = TRUE) / a), ""), collapse = " / ")))
