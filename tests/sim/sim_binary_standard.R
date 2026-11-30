#!/usr/bin/env Rscript
# ============================================================================
# sim_binary_standard.R: null calibration of the binary (logistic) 1-df test, normal vs fastSPA
# ============================================================================
#   Rscript tests/sim/sim_binary_standard.R <n> <case_fraction> <maf> <n_tests> <out.rds> [seed]
# Null: logit P(case) = b0 + 0.5 x1 + 0.5 x2, b0 tuned to the case fraction; the GENESIS no-GRM null
# (P y = y - mu, D'PD = the W-projected cross-product) and spa_p1(method "bernoulli") of bin/tractor_model.R.
args <- commandArgs(TRUE)
n <- as.integer(args[1]); cr <- as.numeric(args[2]); maf <- as.numeric(args[3]); n_tests <- as.numeric(args[4])
out <- args[5]; seed <- if (length(args) >= 6) as.integer(args[6]) else 1L
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "sim_common.R"))
set.seed(seed)
X <- cbind(x1 = rbinom(n, 1, 0.5), x2 = rnorm(n)); lp <- 0.5 * X[, 1] + 0.5 * X[, 2]
b0 <- uniroot(function(b) mean(plogis(b + lp)) - cr, c(-20, 20))$root
y <- rbinom(n, 1, plogis(b0 + lp)); gl <- glm(y ~ X, family = binomial()); mu <- fitted(gl); W <- mu * (1 - mu)
X1 <- cbind(1, X); XWXi <- solve(crossprod(X1, W * X1))
spa_b <- spa_prepare("bernoulli", resid = y - mu, X = X, mu = mu, cutoff = 2)
B <- 20000L; res <- list(); done <- 0; t0 <- Sys.time()
while (done < n_tests) {
    G <- matrix(rbinom(n * B, 2, maf), n, B)
    alt <- colSums(G); mac <- pmin(alt, 2 * n - alt); keep <- mac >= 1 & apply(G, 2, var) > 0
    G <- G[, keep, drop = FALSE]; mac <- mac[keep]; alt <- alt[keep]
    U <- as.numeric(crossprod(G, y - mu)); GWX <- crossprod(G, W * X1)
    V <- colSums(W * G * G) - rowSums((GWX %*% XWXi) * GWX); z <- U / sqrt(V); p_norm <- 2 * pnorm(-abs(z))
    minor_alt <- alt <= 2 * n - alt; car <- G > 0; if (any(!minor_alt)) car[, !minor_alt] <- G[, !minor_alt, drop = FALSE] < 2
    ev <- colSums(car * y)
    p_s <- p_norm
    for (j in which(abs(z) >= 2)) p_s[j] <- spa_p1(spa_b, U[j], V[j], g = G[, j])$p
    res[[length(res) + 1]] <- data.frame(mac = mac, ev = ev, z = z, p_normal = p_norm, p_spa = p_s)
    done <- done + ncol(G)
}
d <- do.call(rbind, res)
saveRDS(list(n = n, cr = cr, maf = maf, cases = sum(y), seed = seed, d = d, secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))), out)
cat(sprintf("binary n=%d cases %d (%.0f%%) maf=%.3f tests=%d in %.0fs\n", n, sum(y), 100 * mean(y), maf, nrow(d), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
