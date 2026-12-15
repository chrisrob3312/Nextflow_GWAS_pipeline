#!/usr/bin/env Rscript
# ============================================================================
# sim_admixed_total.R: the total-dose (standard-model) Cox test in a two-way admixed sample whose hazard
# depends on ancestry: retrospective SPA (local-ancestry frequencies) vs SPACox (empirical) vs normal
# ============================================================================
#   Rscript tests/sim/sim_admixed_total.R <q_AMR> <q_EUR> <out.rds> [n_tests] [seed]
# Global AMR share a_i ~ Beta(2, 2); hazard exp(1.5 a_i + 0.3 x2), adjusted for a_i and x2 (as PCs / global
# ancestry would); ~10 % events, n = 1000; each haplotype AMR with probability a_i, its allele frequency q_AMR
# or q_EUR. Null: no allele effect. The SPACox assumption (i.i.d. residuals) fails here (PMID 41102819).
args <- commandArgs(TRUE); qA <- as.numeric(args[1]); qE <- as.numeric(args[2]); out <- args[3]
nt <- if (length(args) >= 4) as.numeric(args[4]) else 60000; seed <- if (length(args) >= 5) as.integer(args[5]) else 2L
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "sim_common.R"))
set.seed(seed); n <- 1000
a <- rbeta(n, 2, 2); X <- cbind(amr = a, x2 = rnorm(n))
t_ev <- rexp(n, 0.1 * exp(1.5 * a + 0.3 * X[, 2])); u <- runif(n); cmax <- censor_for_rate(t_ev, 0.10, u)
time <- pmin(t_ev, cmax * u); event <- as.integer(t_ev <= cmax * u)
cn <- cox_null(time, event, X)
spa_r <- spa_prepare("retrospective", resid = cn$m); spa_e <- spa_prepare("empirical", resid = cn$m, X = X)
B <- 20000L; res <- list(); done <- 0
while (done < nt) {
    h1 <- matrix(rbinom(n * B, 1, a), n, B) + matrix(rbinom(n * B, 1, a), n, B)          # AMR haplotypes
    G1 <- matrix(rbinom(n * B, h1, qA), n, B); G2 <- matrix(rbinom(n * B, 2 - h1, qE), n, B); G <- G1 + G2
    alt <- colSums(G); mac <- pmin(alt, 2 * n - alt); keep <- mac >= 10
    G <- G[, keep, drop = FALSE]; G1 <- G1[, keep, drop = FALSE]; G2 <- G2[, keep, drop = FALSE]; h1 <- h1[, keep, drop = FALSE]; mac <- mac[keep]
    uv <- cox_UV(cn, G); pn <- 2 * pnorm(-abs(uv$U / sqrt(uv$V)))
    pr <- pe <- numeric(ncol(G))
    for (j in seq_len(ncol(G))) {
        pr[j] <- spa_p1(spa_r, uv$U[j], uv$V[j], cdose = c(AMR = 1, EUR = 1), dose = list(AMR = G1[, j], EUR = G2[, j]), hap = list(AMR = h1[, j], EUR = 2 - h1[, j]))$p
        pe[j] <- spa_p1(spa_e, uv$U[j], uv$V[j], g = G[, j])$p
    }
    res[[length(res) + 1]] <- data.frame(mac = mac, p_normal = pn, p_retro = pr, p_emp = pe); done <- done + ncol(G)
}
d <- do.call(rbind, res)
saveRDS(list(qA = qA, qE = qE, events = sum(event), d = d), out)
oe <- function(p, al) sprintf("%.2f", mean(p < al) / al)
cat(sprintf("admixed total-dose: q_AMR %.3f q_EUR %.3f events %d tests %d | O/E 1e-2 / 1e-3 / 1e-4: normal %s %s %s | retrospective %s %s %s | SPACox %s %s %s\n",
            qA, qE, sum(event), nrow(d), oe(d$p_normal, 1e-2), oe(d$p_normal, 1e-3), oe(d$p_normal, 1e-4), oe(d$p_retro, 1e-2), oe(d$p_retro, 1e-3), oe(d$p_retro, 1e-4),
            oe(d$p_emp, 1e-2), oe(d$p_emp, 1e-3), oe(d$p_emp, 1e-4)))
