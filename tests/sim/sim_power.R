#!/usr/bin/env Rscript
# ============================================================================
# sim_power.R: under an alternative, the SPA p and the normal p agree for common variants; power at 1e-4
# ============================================================================
#   Rscript tests/sim/sim_power.R <out.rds> [reps]
# Cox, n = 1000, 2 covariates as sim_cox_standard.R; per replicate a new outcome with log HR b per allele.
args <- commandArgs(TRUE); out <- args[1]; reps <- if (length(args) >= 2) as.integer(args[2]) else 400L
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "sim_common.R"))
set.seed(77); n <- 1000
grid <- expand.grid(maf = c(0.3, 0.1, 0.02), er = c(0.1, 0.3), stringsAsFactors = FALSE)
grid$b <- c(0.35, 0.5, 1.0, 0.2, 0.3, 0.6)          # chosen for moderate power at 1e-4
rows <- list()
for (k in seq_len(nrow(grid))) {
    g <- grid[k, ]; P <- matrix(NA, reps, 3)
    for (r in seq_len(reps)) {
        X <- cbind(x1 = rbinom(n, 1, 0.5), x2 = rnorm(n)); G <- rbinom(n, 2, g$maf)
        t_ev <- rexp(n, 0.1 * exp(0.5 * X[, 1] + 0.5 * X[, 2] + g$b * G)); u <- runif(n)
        cmax <- censor_for_rate(t_ev, g$er, u); time <- pmin(t_ev, cmax * u); event <- as.integer(t_ev <= cmax * u)
        cn <- cox_null(time, event, X); uv <- cox_UV(cn, matrix(G, ncol = 1))
        sr <- spa_prepare("retrospective", resid = cn$m); se <- spa_prepare("empirical", resid = cn$m, X = X)
        P[r, ] <- c(2 * pnorm(-abs(uv$U / sqrt(uv$V))),
                    spa_p1(sr, uv$U, uv$V, cdose = c(A = 1), dose = list(A = G), hap = list(A = rep(2, n)))$p,
                    spa_p1(se, uv$U, uv$V, g = G)$p)
    }
    lp <- -log10(P)
    rows[[k]] <- data.frame(maf = g$maf, er = g$er, log_hr = g$b,
                            power_normal = mean(P[, 1] < 1e-4), power_retro = mean(P[, 2] < 1e-4), power_emp = mean(P[, 3] < 1e-4),
                            median_ratio_retro = median(lp[, 2] / lp[, 1]), median_ratio_emp = median(lp[, 3] / lp[, 1]),
                            cor_retro = cor(lp[, 1], lp[, 2]), cor_emp = cor(lp[, 1], lp[, 3]))
    print(rows[[k]])
}
saveRDS(do.call(rbind, rows), out)
