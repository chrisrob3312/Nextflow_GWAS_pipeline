#!/usr/bin/env Rscript
# ============================================================================
# sim_cox_standard.R: null calibration of the standard-model Cox 1-df test (P_TOTAL with one ancestry)
# ============================================================================
#   Rscript tests/sim/sim_cox_standard.R <n> <event_rate> <maf> <n_tests> <out.rds> [seed]
# Null: hazard exp(0.5 x1 + 0.5 x2) (x1 ~ Bernoulli(0.5), x2 ~ N(0,1)), uniform censoring tuned to the event
# rate; genotypes Binomial(2, maf), independent of everything (no MAC filter: every variant with MAC >= 1,
# so that the validity floor can be read off by MAC and by events among carriers). Methods: the model-based
# normal p (P_*_NORMAL), the retrospective SPA hybrid (the default; given the allele count) and the empirical (SPACox) SPA hybrid,
# both through spa_p1() of bin/tractor_model.R.
args <- commandArgs(TRUE)
n <- as.integer(args[1]); er <- as.numeric(args[2]); maf <- as.numeric(args[3]); n_tests <- as.numeric(args[4])
out <- args[5]; seed <- if (length(args) >= 6) as.integer(args[6]) else 1L
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "sim_common.R"))
set.seed(seed)
X <- cbind(x1 = rbinom(n, 1, 0.5), x2 = rnorm(n))
t_ev <- rexp(n, 0.1 * exp(0.5 * X[, 1] + 0.5 * X[, 2])); u <- runif(n)
cmax <- censor_for_rate(t_ev, er, u); time <- pmin(t_ev, cmax * u); event <- as.integer(t_ev <= cmax * u)
cn <- cox_null(time, event, X)
spa_r <- spa_prepare("retrospective", resid = cn$m, cutoff = 2)
spa_e <- spa_prepare("empirical", resid = cn$m, X = X, cutoff = 2)
B <- 20000L; res <- list(); done <- 0; t0 <- Sys.time()
while (done < n_tests) {
    G <- matrix(rbinom(n * B, 2, maf), n, B)
    alt <- colSums(G); mac <- pmin(alt, 2 * n - alt); keep <- mac >= 1 & apply(G, 2, var) > 0
    G <- G[, keep, drop = FALSE]; mac <- mac[keep]; alt <- alt[keep]
    uv <- cox_UV(cn, G); z <- uv$U / sqrt(uv$V); p_norm <- 2 * pnorm(-abs(z))
    # carriers of the minor allele: events among them
    minor_alt <- alt <= 2 * n - alt
    car <- G > 0; if (any(!minor_alt)) car[, !minor_alt] <- G[, !minor_alt, drop = FALSE] < 2
    ev <- colSums(car * event)
    # retrospective: z_r vectorised; the saddlepoint through spa_p1 where |z_r| >= 2
    # (the variance given the allele count, as spa_p1's conditional retrospective CGF: q(1-q) [sum h R^2 - (sum h R)^2 / H])
    q <- alt / (2 * n); d <- uv$U - 2 * q * sum(cn$m); zr <- d / sqrt(q * (1 - q) * (2 * sum(cn$m^2) - (2 * sum(cn$m))^2 / (2 * n)))
    p_r <- 2 * pnorm(-abs(zr))
    for (j in which(abs(zr) >= 2)) p_r[j] <- spa_p1(spa_r, uv$U[j], uv$V[j], cdose = c(A = 1), dose = list(A = G[, j]), hap = list(A = rep(2, n)))$p
    # empirical (SPACox): z_e with the OLS-projected genotype (NO_EMPIRICAL=1: skipped, NA; its code is not
    # the default and its calibration was read off the first grid)
    p_e <- rep(NA_real_, ncol(G))
    if (Sys.getenv("NO_EMPIRICAL") != "1") {
        Gt <- qr.resid(spa_e$qr, G); ze <- uv$U / sqrt(colSums(Gt^2) * spa_e$grids[[1]]$var)
        p_e <- 2 * pnorm(-abs(ze))
        for (j in which(abs(ze) >= 2)) p_e[j] <- spa_p1(spa_e, uv$U[j], uv$V[j], g = G[, j])$p
    }
    res[[length(res) + 1]] <- data.frame(mac = mac, ev = ev, z = z, p_normal = p_norm, p_retro = p_r, p_emp = p_e)
    done <- done + ncol(G)
}
d <- do.call(rbind, res)
saveRDS(list(n = n, er = er, maf = maf, events = sum(event), seed = seed, d = d,
             secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))), out)
cat(sprintf("n=%d er=%.2f (events %d) maf=%.3f tests=%d in %.0fs\n", n, er, sum(event), maf, nrow(d), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
