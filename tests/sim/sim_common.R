# ============================================================================
# tests/sim/sim_common.R: shared pieces of the null simulations (docs/methods/SPA_CORRECTION.md)
# ============================================================================
# The statistics are the pipeline's own (bin/tractor_model.R): the Cox score U = G'm and its Breslow
# information projected on the covariates, the SPA through spa_p1() / spa_prepare(), the refit through
# joint_refit(). Only the score and information are vectorised here (risk-set cumulative sums over a
# block of variants at once), so that 10^5 - 10^6 tests per scenario are feasible; tests/test_tractor_model.R
# checks that the vectorised and the per-variant statistics agree.
suppressPackageStartupMessages({ library(Matrix); library(survival) })
sim_dir <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f[1])) else "tests/sim" })
source(file.path(sim_dir, "..", "..", "bin", "tractor_model.R"))

# censoring scale giving an event fraction of about er (uniform censoring on (0, c))
censor_for_rate <- function(t_ev, er, u) uniroot(function(c) mean(t_ev <= c * u) - er, c(1e-8, 1e8))$root

# cox_null(time, event, X): the coxph null, its martingale residuals and the risk-set bookkeeping (Breslow)
cox_null <- function(time, event, X) {
    fit <- coxph(Surv(time, event) ~ X, ties = "breslow")
    eta <- as.numeric(fit$linear.predictors); w <- exp(eta)
    o <- order(-time, event); td <- time[o]
    last <- ave(seq_along(td), td, FUN = max)
    evpos <- which(event[o] == 1); L <- last[evpos]
    list(m = as.numeric(residuals(fit, type = "martingale")), w = w, o = o, L = L, S0 = cumsum(w[o])[L], X = X, fit = fit)
}
# risk-set sums over the events, for the columns of M (n x B): rows = events
rs <- function(cn, M) { C <- apply(cn$w[cn$o] * M[cn$o, , drop = FALSE], 2, cumsum); C[cn$L, , drop = FALSE] }
# cox_UV(cn, G): score and covariate-projected Breslow information of each column of G (vectorised)
cox_UV <- function(cn, G) {
    X <- cn$X; q <- ncol(X); S0 <- cn$S0
    S1 <- rs(cn, G); Igg <- colSums(rs(cn, G * G) / S0 - (S1 / S0)^2)
    Sx <- rs(cn, X); Ixx <- matrix(0, q, q)
    for (a in 1:q) for (b in 1:q) Ixx[a, b] <- sum(rs(cn, X[, a, drop = FALSE] * X[, b])[, 1] / S0 - Sx[, a] * Sx[, b] / S0^2)
    Igx <- sapply(1:q, function(a) colSums(rs(cn, G * X[, a]) / S0 - S1 * Sx[, a] / S0^2))
    if (!is.matrix(Igx)) Igx <- matrix(Igx, ncol = q)
    list(U = as.numeric(crossprod(G, cn$m)), V = Igg - rowSums((Igx %*% solve(Ixx)) * Igx))
}
# obs / expected table at thresholds, with the Monte-Carlo SD of the ratio (binomial)
calib_row <- function(p, thr) {
    n <- sum(!is.na(p)); o <- sapply(thr, function(a) sum(p < a, na.rm = TRUE))
    c(n = n, setNames(o, paste0("n<", thr)), setNames(round(o / (n * thr), 2), paste0("O/E<", thr)))
}

# block_MU_cox(cn, D) / block_MU_logit(R, W, X1, D): for a list D of p design columns (each n x B), the
# score U (B x p) and the information projected on the covariates, M[variant, a, b] (Cox: Breslow risk sets;
# logistic: D'WD - D'WX (X'WX)^-1 X'WD, X1 with the intercept)
block_MU_cox <- function(cn, D) {
    p <- length(D); B <- ncol(D[[1]]); X <- cn$X; q <- ncol(X); S0 <- cn$S0
    M <- array(0, c(B, p, p)); U <- sapply(D, function(Dm) as.numeric(crossprod(Dm, cn$m))); if (!is.matrix(U)) U <- matrix(U, nrow = B)
    S1 <- lapply(D, function(Dm) rs(cn, Dm)); Sx <- rs(cn, X)
    Ixx <- matrix(0, q, q); for (a in 1:q) for (b in 1:q) Ixx[a, b] <- sum(rs(cn, X[, a, drop = FALSE] * X[, b])[, 1] / S0 - Sx[, a] * Sx[, b] / S0^2)
    Idx <- lapply(1:p, function(a) { v <- sapply(1:q, function(c) colSums(rs(cn, D[[a]] * X[, c]) / S0 - S1[[a]] * Sx[, c] / S0^2)); if (!is.matrix(v)) matrix(v, nrow = B) else v })
    Ixxi <- solve(Ixx)
    for (a in 1:p) for (b in a:p) {
        v <- colSums(rs(cn, D[[a]] * D[[b]]) / S0 - S1[[a]] * S1[[b]] / S0^2) - rowSums((Idx[[a]] %*% Ixxi) * Idx[[b]])
        M[, a, b] <- v; M[, b, a] <- v
    }
    list(M = M, U = U)
}
block_MU_logit <- function(R, W, X1, D) {
    p <- length(D); B <- ncol(D[[1]]); XWXi <- solve(crossprod(X1, W * X1))
    M <- array(0, c(B, p, p)); U <- sapply(D, function(Dm) as.numeric(crossprod(Dm, R))); if (!is.matrix(U)) U <- matrix(U, nrow = B)
    Idx <- lapply(1:p, function(a) crossprod(D[[a]], W * X1))
    for (a in 1:p) for (b in a:p) {
        v <- colSums(W * D[[a]] * D[[b]]) - rowSums((Idx[[a]] %*% XWXi) * Idx[[b]])
        M[, a, b] <- v; M[, b, a] <- v
    }
    list(M = M, U = U)
}
