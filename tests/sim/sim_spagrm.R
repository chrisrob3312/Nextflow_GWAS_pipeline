#!/usr/bin/env Rscript
# ============================================================================
# sim_spagrm.R: type-I error of the survival relatedness routes in families, under the null (2 Dec 2026)
# ============================================================================
#   Rscript tests/sim/sim_spagrm.R <s2> <event_rate> <maf> <n_reps> <snps_per_rep> <out.rds> [seed] [ibd: true | estimated]
#   Rscript tests/sim/sim_spagrm.R --summary <dir with the .rds outputs>
# Needs survival, Matrix, data.table, coxme and GRAB (the gwas-r env). docs/methods/SPA_CORRECTION.md, section 10.
#
# Samples (n = 1000, 55 % in families): 100 full-sibling pairs, 100 parent-child pairs, 50 parent-parent-child trios
# (families of three: SPAGRM's Chow-Liu tree), 450 unrelated people. Genotypes by gene dropping (unobserved parents of
# the sib pairs and of the parent-child pairs' child drawn from the population; Binomial(2, maf) founders; markers
# unlinked), independent of the outcome: every association is null.
# Outcome: hazard 0.1 exp(0.5 x1 + 0.5 x2 + b), x1 ~ Bernoulli(0.5), x2 ~ N(0, 1), b ~ N(0, s2 x GRM) (a polygenic
# family effect: sibs and parent-child share half of it), uniform censoring tuned to the event rate. With s2 > 0 the
# relatives' outcomes are correlated, which is what makes a test that treats them as independent anti-conservative.
# Each replicate draws a new outcome and new genotypes. Routes (each p from the pipeline's own code, bin/tractor_model.R,
# or GRAB through bin/spagrm.R):
#   cox_all_normal   coxph on everyone, relatives treated as independent, normal p (P_TOTAL_NORMAL)
#   cox_all_spa      the same with the pipeline's default saddlepoint (retrospective, given the allele count): what an
#                    unrelated-sample correction gives when relatives are left in
#   unrelated        SURVIVAL_RELATEDNESS=unrelated: coxph on the unrelated set (bin/unrelated_set.R's rule at kinship >
#                    0.0884: each trio's child, one of each pair, by the seeded pick), retrospective saddlepoint
#   frailty          SURVIVAL_RELATEDNESS=frailty: coxme on the GRM, everyone; the score test from its residuals and
#                    information, retrospective saddlepoint (whose CGF ignores the relatedness), as the adapter
#   frailty_normal   the same, normal p
#   spagrm           SURVIVAL_RELATEDNESS=spagrm: coxph on everyone, P_TOTAL by SPAGRM (GRAB) with the pedigree's GRM
#                    and pairwise IBD (ibd = true), or the IBD estimated by GRAB::getPairwiseIBD from 20,000 simulated
#                    genome-wide markers (ibd = estimated: as the adapter, from the bundle's hard calls)
args <- commandArgs(TRUE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
alphas <- c(0.05, 0.01, 1e-3, 1e-4)
methods <- c("cox_all_normal", "cox_all_spa", "unrelated", "frailty_normal", "frailty", "spagrm")

if (length(args) && args[1] == "--summary") {
    fs <- list.files(args[2], "\\.rds$", full.names = TRUE)
    rows <- list()
    for (f in fs) {
        r <- readRDS(f); d <- r$d
        if (!is.list(r) || is.null(r$ibd) || !all(methods %in% names(d))) next      # another simulation's output
        for (m in methods) {
            p <- d[[m]]; n <- sum(!is.na(p))
            oe <- vapply(alphas, function(a) { o <- sum(p < a, na.rm = TRUE); sprintf("%.2f (%d/%.0f)", o / (n * a), o, n * a) }, "")
            rows[[length(rows) + 1]] <- data.frame(s2 = r$s2, maf = r$maf, ibd = r$ibd, events = sprintf("%.0f%%", 100 * r$event_share),
                                                   method = m, tests = n, setNames(as.list(oe), paste0("alpha ", format(alphas))), check.names = FALSE)
        }
    }
    t <- do.call(rbind, rows); t <- t[order(t$s2, t$maf, t$ibd, match(t$method, methods)), ]
    cat("| ", paste(names(t), collapse = " | "), " |\n|", paste(rep("---", ncol(t)), collapse = "|"), "|\n", sep = "")
    for (i in seq_len(nrow(t))) cat("| ", paste(unlist(t[i, ]), collapse = " | "), " |\n", sep = "")
    quit(save = "no")
}

s2 <- as.numeric(args[1]); er <- as.numeric(args[2]); maf <- as.numeric(args[3]); n_reps <- as.integer(args[4])
B <- as.integer(args[5]); out <- args[6]; seed <- if (length(args) >= 7) as.integer(args[7]) else 1L
ibd_mode <- if (length(args) >= 8) args[8] else "true"
stopifnot(ibd_mode %in% c("true", "estimated"))
suppressPackageStartupMessages({ library(data.table); library(coxme) })
source(file.path(here, "sim_common.R"))                       # bin/tractor_model.R, cox_null, cox_UV
source(file.path(here, "..", "..", "bin", "spagrm.R"))
source(file.path(here, "..", "..", "bin", "unrelated_set.R"))  # select_unrelated: the pipeline's unrelated set
if (!spagrm_available()) stop("GRAB is not installed (envs/gwas-r.yml lists r-grab)")
set.seed(seed)

# --- the families, their GRM (2 x kinship) and pairwise IBD (pa = P(IBD 2), pb = P(IBD 1), pc = P(IBD 0)) ----------
D <- rbind(data.table(fam = rep(sprintf("S%03d", 1:100), each = 2), role = "sib"),
           data.table(fam = rep(sprintf("P%03d", 1:100), each = 2), role = rep(c("parent", "child"), 100)),
           data.table(fam = rep(sprintf("T%03d", 1:50), each = 3), role = rep(c("father", "mother", "child"), 50)),
           data.table(fam = sprintf("U%03d", 1:450), role = "single"))
D[, id := paste0(fam, "_", seq_len(.N)), by = fam]
n <- nrow(D)
pairs <- rbind(D[role == "sib", .(ID1 = id[2], ID2 = id[1], pa = 0.25, pb = 0.5, pc = 0.25), by = fam],
               D[grepl("^P", fam), .(ID1 = id[2], ID2 = id[1], pa = 0, pb = 1, pc = 0), by = fam],
               D[grepl("^T", fam), .(ID1 = id[c(3, 3)], ID2 = id[c(1, 2)], pa = 0, pb = 1, pc = 0), by = fam])[, fam := NULL]
K <- diag(n); dimnames(K) <- list(D$id, D$id)
K[cbind(pairs$ID1, pairs$ID2)] <- 0.5; K[cbind(pairs$ID2, pairs$ID1)] <- 0.5
sg <- spagrm_sparse_grm(K, D$id, 0.05)
Lc <- t(chol(K))
unrel <- select_unrelated(K / 2, 0.0884, seed = seed)$kept      # the pipeline's rule on the kinship (scaleKin = 1)
iu <- match(unrel, D$id)

# gene dropping: n x B genotypes (ALT counts), every marker unlinked
drop_geno <- function(B, maf) {
    hap <- function(k) matrix(rbinom(k * B, 1, maf), k, B)
    pick <- function(h1, h2) { s <- matrix(rbinom(length(h1), 1, 0.5), nrow(h1)); h1 * s + h2 * (1 - s) }
    G <- matrix(0L, n, B)
    i1 <- which(D$role == "sib")[c(TRUE, FALSE)]
    f1 <- hap(length(i1)); f2 <- hap(length(i1)); m1 <- hap(length(i1)); m2 <- hap(length(i1))
    G[i1, ] <- pick(f1, f2) + pick(m1, m2); G[i1 + 1, ] <- pick(f1, f2) + pick(m1, m2)
    ip <- which(D$role == "parent")
    a1 <- hap(length(ip)); a2 <- hap(length(ip)); o1 <- hap(length(ip)); o2 <- hap(length(ip))
    G[ip, ] <- a1 + a2; G[ip + 1, ] <- pick(a1, a2) + pick(o1, o2)
    it <- which(D$role == "father")
    a1 <- hap(length(it)); a2 <- hap(length(it)); b1 <- hap(length(it)); b2 <- hap(length(it))
    G[it, ] <- a1 + a2; G[it + 1, ] <- b1 + b2; G[it + 2, ] <- pick(a1, a2) + pick(b1, b2)
    is <- which(D$role == "single"); G[is, ] <- hap(length(is)) + hap(length(is))
    G
}
# the null with a frailty: coxme on the GRM, as the adapter (Breslow ties, the GRM as given); its martingale residuals
# and Breslow risk sets from the linear predictor (fixed + frailty), as cox_ops
coxme_null <- function(time, event, X) {
    dd <- data.frame(time = time, event = event, X, id = D$id)
    fit <- coxme(Surv(time, event) ~ x1 + x2 + (1 | id), data = dd, ties = "breslow", varlist = coxmeMlist(list(K), rescale = FALSE))
    eta <- as.numeric(fit$linear.predictor); w <- exp(eta)
    o <- order(-time, event); td <- time[o]; last <- ave(seq_along(td), td, FUN = max); L <- last[which(event[o] == 1)]
    list(m = cox_ops(time, event, eta, NULL)$PY, w = w, o = o, L = L, S0 = cumsum(w[o])[L], X = X, tau = as.numeric(VarCorr(fit)[[1]])[1])
}
# the retrospective saddlepoint hybrid (the pipeline's default), vectorised below |z| 2 as tests/sim/sim_cox_standard.R
retro_p <- function(cn, uv, G) {
    nn <- nrow(G); alt <- colSums(G); q <- alt / (2 * nn)
    d <- uv$U - 2 * q * sum(cn$m)
    zr <- d / sqrt(q * (1 - q) * (2 * sum(cn$m^2) - (2 * sum(cn$m))^2 / (2 * nn)))
    p <- 2 * pnorm(-abs(zr)); spa <- spa_prepare("retrospective", resid = cn$m, cutoff = 2)
    for (j in which(abs(zr) >= 2)) p[j] <- spa_p1(spa, uv$U[j], uv$V[j], cdose = c(A = 1), dose = list(A = G[, j]), hap = list(A = rep(2, nn)))$p
    p
}

res <- list(); t0 <- Sys.time(); taus <- numeric(); ev_share <- numeric(); ibd_err <- NULL
for (r in seq_len(n_reps)) {
    b <- sqrt(s2) * as.numeric(Lc %*% rnorm(n))
    X <- cbind(x1 = rbinom(n, 1, 0.5), x2 = rnorm(n))
    t_ev <- rexp(n, 0.1 * exp(0.5 * X[, 1] + 0.5 * X[, 2] + b)); u <- runif(n)
    cmax <- censor_for_rate(t_ev, er, u); time <- pmin(t_ev, cmax * u); event <- as.integer(t_ev <= cmax * u)
    ev_share <- c(ev_share, mean(event))
    G <- drop_geno(B, maf)
    keep <- colSums(G) > 0 & colSums(G) < 2 * n & apply(G, 2, var) > 0
    G <- G[, keep, drop = FALSE]
    # everyone, coxph
    cn <- cox_null(time, event, X); uv <- cox_UV(cn, G)
    p_all_norm <- 2 * pnorm(-abs(uv$U / sqrt(uv$V)))
    p_all_spa <- retro_p(cn, uv, G)
    # the unrelated set, coxph
    Gu <- G[iu, , drop = FALSE]; ku <- apply(Gu, 2, var) > 0
    cnu <- cox_null(time[iu], event[iu], X[iu, , drop = FALSE])
    p_un <- rep(NA_real_, ncol(G)); if (any(ku)) p_un[ku] <- retro_p(cnu, cox_UV(cnu, Gu[, ku, drop = FALSE]), Gu[, ku, drop = FALSE])
    # frailty (coxme on the GRM)
    cf <- coxme_null(time, event, X); taus <- c(taus, cf$tau); uvf <- cox_UV(cf, G)
    p_fr_norm <- 2 * pnorm(-abs(uvf$U / sqrt(uvf$V))); p_fr <- retro_p(cf, uvf, G)
    # SPAGRM: coxph on everyone, the pedigree's sparse GRM, the IBD true or estimated from 20,000 markers
    ibd <- pairs
    if (ibd_mode == "estimated") {
        Gm <- drop_geno(20000L, 0.3); td <- tempfile(); dir.create(td); pre <- file.path(td, "genome")
        write_plink_bed(t(Gm), pre, D$id, paste0("m", seq_len(ncol(Gm))), chr = rep(1:20, each = 1000), pos = rep(1:1000, 20))
        ibd <- spagrm_ibd_from_plink(pre, sg, D$id, n_markers = 20000L); unlink(td, recursive = TRUE)
        mm <- merge(ibd, pairs, by = c("ID1", "ID2"), suffixes = c("", "_true"))
        ibd_err <- rbind(ibd_err, mm[, .(rep = r, ID1, pa, pb, pc, pa_true, pb_true, pc_true)])
    }
    obj <- spagrm_null(cn$m, D$id, sg, ibd)
    p_sg <- spagrm_test(obj, t(G), D$id, 2)$p
    alt <- colSums(G)
    res[[r]] <- data.frame(rep = r, mac = pmin(alt, 2 * n - alt), cox_all_normal = p_all_norm, cox_all_spa = p_all_spa, unrelated = p_un,
                           frailty_normal = p_fr_norm, frailty = p_fr, spagrm = p_sg)
    cat(sprintf("rep %d/%d: %d tests, events %.0f%%, frailty variance %.3f, %.0f s\n", r, n_reps, ncol(G), 100 * mean(event), cf$tau,
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
d <- do.call(rbind, res)
saveRDS(list(s2 = s2, er = er, maf = maf, ibd = ibd_mode, seed = seed, n = n, n_unrelated = length(iu), event_share = mean(ev_share),
             frailty_variance = taus, ibd_err = ibd_err, d = d, secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))), out)
cat(sprintf("s2=%g er=%.2f maf=%g ibd=%s: %d tests in %.0f s; O/E at %s:\n", s2, er, maf, ibd_mode, nrow(d),
            as.numeric(difftime(Sys.time(), t0, units = "secs")), paste(alphas, collapse = " / ")))
for (m in methods) cat(sprintf("  %-15s %s\n", m, paste(vapply(alphas, function(a) sprintf("%.2f", mean(d[[m]] < a, na.rm = TRUE) / a), ""), collapse = " / ")))
