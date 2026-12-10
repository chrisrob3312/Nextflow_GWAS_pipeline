# A TOY stand-in for the R package SPACox (tests/test_common_practice.sh installs it into a temporary library; it is
# not SPACox). The two functions bin/run_spacox.R calls, with SPACox's arguments and output layout: the null Cox
# model's martingale residuals, and per variant the score statistic Stat = sum(g * resid), Var, z, a normal p (no
# saddlepoint: p.value.spa = p.value.norm). Like SPACox it codes a variant on its minor allele (g -> 2 - g when the
# counted allele's frequency is above 0.5), so the wrapper must orient the statistic itself.
SPACox_Null_Model <- function(formula, data = NULL, pIDs = NULL, gIDs = NULL, range = c(-100, 100), length.out = 10000, ...) {
    if (is.null(pIDs) || is.null(gIDs)) stop("toy SPACox: pIDs and gIDs are required")
    if (!all(gIDs %in% pIDs)) stop("toy SPACox: every gID needs a phenotype row")
    fit <- survival::coxph(formula, data = data)
    R <- stats::residuals(fit, type = "martingale")
    list(resid = R[match(gIDs, pIDs)], gIDs = gIDs, N = length(gIDs))
}
SPACox <- function(obj.null, Geno.mtx, Cutoff = 2, impute.method = "fixed", missing.cutoff = 0.15, min.maf = 1e-04, CovAdj = TRUE, G.model = "Add") {
    if (!identical(rownames(Geno.mtx), obj.null$gIDs)) stop("toy SPACox: the rows of Geno.mtx must be the null model's gIDs, in order")
    R <- obj.null$resid
    out <- t(apply(Geno.mtx, 2, function(g) {
        miss <- mean(is.na(g)); g[is.na(g)] <- mean(g, na.rm = TRUE)
        maf <- mean(g) / 2
        if (maf > 0.5) { g <- 2 - g; maf <- 1 - maf }
        S <- sum(g * R); V <- sum((g - mean(g))^2) * mean(R^2); z <- S / sqrt(V); p <- 2 * stats::pnorm(-abs(z))
        c(MAF = maf, missing.rate = miss, p.value.spa = p, p.value.norm = p, Stat = S, Var = V, z = z)
    }))
    rownames(out) <- colnames(Geno.mtx)
    out
}
