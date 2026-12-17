# TEST STUB of simstudy/engine/engine.R (tests/chain only): the registry's signature, a crude vectorised correlation test.
# pooling strat: one "total" row per ancestry group and variant; mega: one "total" row; la: joint + anc<k>.
# SS_STUB_FAIL_METHOD=<method id> makes that method throw (the runner must record failed:...).
ss_engine <- function(ds, trait, mode, args) {
    if (identical(Sys.getenv("SS_STUB_FAIL_METHOD"), sub("#.*$", "", args$method_id))) stop("planted method failure")
    idx <- c(ds$idx$null, ds$idx$causal); h <- ss_read_hap(ds, idx); G <- ss_dose(h); ph <- ss_pheno(ds, trait, args$rep)
    y <- if (ph$type == "tte") ph$event - mean(ph$event) else ph$y - mean(ph$y)
    ztest <- function(rows, Gm) { yy <- y[rows] - mean(y[rows]); g <- Gm[rows, , drop = FALSE]; g <- sweep(g, 2, colMeans(g))
        v <- colSums(g^2) * sum(yy^2) / length(yy); z <- as.vector(crossprod(g, yy)) / sqrt(pmax(v, 1e-12)); b <- as.vector(crossprod(g, yy)) / pmax(colSums(g^2), 1e-12)
        list(z = z, beta = b, se = abs(b / ifelse(z == 0, NA, z)), p = 2 * pnorm(-abs(z)), mac = colSums(Gm[rows, , drop = FALSE])) }
    vid <- ds$variants$variant_id[idx]
    one <- function(rows, Gm, test, stratum) { t <- ztest(rows, Gm); ss_result(variant_id = vid, test = test, p = t$p, df = 1, beta = t$beta, se = t$se, stat = t$z, p_base = t$p,
        n = length(rows), mac = t$mac, stratum = stratum, rule_spa = 0L, rule_other = paste0("stub=1;features=", args$features %||% "base")) }
    if (args$pooling == "strat") return(data.table::rbindlist(lapply(ds$groups, function(gp) one(which(ds$samples$group == gp), G, "total", gp))))
    if (args$pooling == "mega") return(one(seq_len(ds$n), G, "total", "ALL"))
    A <- ss_anc_dose(h, ds$K); per <- lapply(seq_len(ds$K), function(k) one(seq_len(ds$n), A[[k]], paste0("anc", k), "ALL"))
    chi <- Reduce(`+`, lapply(per, function(d) ifelse(is.na(d$stat), 0, d$stat^2)))
    data.table::rbindlist(c(per, list(ss_result(variant_id = vid, test = "joint", p = pchisq(chi, ds$K, lower.tail = FALSE), df = ds$K, stat = chi, n = ds$n, rule_other = "stub=1"))))
}
