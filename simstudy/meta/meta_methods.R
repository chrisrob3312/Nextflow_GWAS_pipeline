# simstudy/meta/meta_methods.R: the meta layer on stratum-level results (INTERFACES.md section 3.3, "Meta layer")
# ============================================================================
#   meta.fe       ss_meta_fe        fixed-effect inverse variance; tests fe (1 df) and het (Cochran's Q, k - 1 df)
#   meta.re2      ss_meta_re2       Han & Eskin's RE2 (AJHG 2011;88:586); test re2
#   meta.mrmega   ss_meta_mrmega    MR-MEGA (Magi et al., HMG 2017;26:3639); tests mrmega, mrmega_het_anc, mrmega_het_res
#   meta.megare2  ss_meta_megare2   "RE2 on top of mega": the pooled analysis' total-dose test + RE2's heterogeneity part
#                                   of the same method's strata; tests mega_re2, and acat (Cauchy of the mega p and Q's p)
# Every function is fn(ds, trait, mode, args) and reads args$upstream: the `analysis = stratum` rows of ONE upstream
# method (for megare2 a list(strat = , mega = )). The rows used are those with test == args$test (default "total"),
# status ok, a finite beta and se > 0. A variant with no such row in any stratum is not reported.
#
# Formulas (x_i = beta of stratum i, v_i = se_i^2, w_i = 1 / v_i, k = strata with a usable row at the variant):
#   FE     b = sum(w x) / sum(w), se = 1 / sqrt(sum w), z = b / se, p = 2 pnorm(-|z|)
#          Q = sum w (x - b)^2 ~ chi2(k - 1); I2 = max(0, (Q - (k - 1)) / Q)       (as bin/meta_analyze_strata.R pool())
#   RE2    S = sum log(v_i / (v_i + t2)) + sum x_i^2 / v_i - sum (x_i - mu)^2 / (v_i + t2), with (mu, t2 >= 0) the
#          maximum-likelihood estimates of the random-effects model x_i ~ N(mu, v_i + t2)   (Han & Eskin eq. 5-7:
#          the likelihood ratio against mu = 0 AND t2 = 0). S = S_mean + S_het with S_mean = z_FE^2 and S_het >= 0;
#          t2 = 0 gives S = z_FE^2 exactly, so RE2 is FE when there is no estimated heterogeneity.
#   p of S Han & Eskin give two nulls: the asymptotic 50:50 mixture of chi2(1) and chi2(2), which they show is
#          conservative for few studies, and p-value tables per number of studies (METASOFT). Here:
#            p_base = the asymptotic mixture, 0.5 P(chi2_1 > S) + 0.5 P(chi2_2 > S)
#            p      = the EXACT null of S for k equal-variance studies, by one-dimensional numerical integration:
#                     with equal v, t2 = max(0, Q / k - 1) and S = chi2_1 + h(Q), Q ~ chi2(k - 1) independent,
#                     h(q) = (q - k - k log(q / k)) 1[q > k]; so P(S > s) = E_Q[ P(chi2_1 > s - h(Q)) ].
#                     This is what a per-k table tabulates, without Monte-Carlo error and without a tail
#                     extrapolation. With unequal v it is an approximation (as the tables are).
#          Validation (tests/cmp/test_meta.R): S = z_FE^2 when t2 = 0; t2 and mu against metafor::rma(method = "ML")
#          and a direct optimiser; the exact null against simulation for k = 2..8; type I error under unequal v.
#          NOT cross-checked against the METASOFT program or its table file (neither could be fetched here).
#   megare2  S = chi2_mega + S_het(strata), chi2_mega = the pooled total-dose test's 1-df statistic (from its p); the
#          same null as RE2 with k = the strata used (the mega test replaces RE2's mean part). k < 2: S = chi2_mega.
#          acat = Cauchy combination of the mega p and Cochran's Q p (k >= 2), the simpler "mega + heterogeneity".
#   MR-MEGA  the program itself: MR-MEGA -i <list of per-stratum files> --pc <T> --qt -o <prefix>, files with
#          MARKERNAME CHROMOSOME POSITION EA NEA EAF N BETA SE (as slurm/submit_mrmega.sh and bin/sumstats_to_mrmega.py);
#          T = min(args$pcs (default 3), k - 3) axes and k >= 4 strata: MR-MEGA 0.2 answers "SmallCohortCount" (no
#          test) unless a variant has at least T + 3 cohorts (run here: 4 cohorts with 1 axis work, 4 with 2 and 3
#          with 1 do not). NOTE slurm/submit_mrmega.sh uses min(K - 2, 3), which that check rejects. Fewer strata:
#          not_applicable. EAF is the ALT frequency of the stratum's people, computed from the dataset (the result
#          table carries no allele frequency). The ancestry axes come from the tested variants only.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())
if (!exists("cmp_cauchy")) sys.source(file.path(SS_ROOT, "comparators", "tractor.R"), envir = globalenv())

# --- upstream rows -> variants x strata matrices ------------------------------------------------------------------------
# meta_wide(up, test): list(ids, strata, B, V (se^2), N) with NA where a stratum has no usable row
meta_wide <- function(up, test = "total") {
    up <- data.table::as.data.table(up)
    miss <- setdiff(c("stratum", "variant_id", "test", "beta", "se", "status"), names(up)); if (length(miss)) ss_stop("upstream rows lack column(s) ", paste(miss, collapse = ", "))
    ..t <- test
    u <- up[up$test == ..t & up$status == "ok" & is.finite(up$beta) & is.finite(up$se) & up$se > 0]
    if (!nrow(u)) return(NULL)
    if (anyDuplicated(u[, c("stratum", "variant_id")])) ss_stop("upstream rows are not unique per stratum and variant (one upstream method, one replicate, one trait expected)")
    ids <- unique(u$variant_id); st <- sort(unique(u$stratum)); ij <- cbind(match(u$variant_id, ids), match(u$stratum, st))
    mk <- function(x) { M <- matrix(NA_real_, length(ids), length(st), dimnames = list(ids, st)); M[ij] <- x; M }
    list(ids = ids, strata = st, B = mk(u$beta), V = mk(u$se^2), N = mk(if ("n" %in% names(u)) as.numeric(u$n) else NA_real_), MAC = mk(if ("mac" %in% names(u)) as.numeric(u$mac) else NA_real_))
}
.meta_up <- function(args, what = "strat") { u <- args$upstream; if (is.data.frame(u)) { if (what == "strat") u else NULL } else u[[what]] }
.meta_none <- function() ss_status("not_applicable", "the upstream method has no stratum rows with an effect estimate and a standard error (status ok)")

# --- fixed effect -------------------------------------------------------------------------------------------------------
# meta_fe(B, V): vectorised over variants (rows). list(k, beta, se, z, p, Q, df, p_het, i2)
meta_fe <- function(B, V) {
    W <- 1 / V; W[is.na(B) | is.na(V)] <- 0; B0 <- B; B0[W == 0] <- 0
    sw <- rowSums(W); k <- rowSums(W > 0); b <- rowSums(W * B0) / sw; se <- 1 / sqrt(sw); z <- b / se
    Q <- rowSums(W * (B0 - b)^2); df <- k - 1
    list(k = k, beta = b, se = se, z = z, p = 2 * stats::pnorm(-abs(z)), Q = Q, df = df, p_het = ifelse(df >= 1, stats::pchisq(Q, pmax(df, 1), lower.tail = FALSE), NA_real_),
         i2 = ifelse(df >= 1 & Q > 0, pmax(0, (Q - df) / Q), 0))
}
# --- RE2 ----------------------------------------------------------------------------------------------------------------
# meta_re_ml(B, V): maximum-likelihood (mu, t2 >= 0) of x_i ~ N(mu, v_i + t2), per row. The fixed-point iteration
# t2 <- sum w^2 ((x - mu)^2 - v) / sum w^2, w = 1 / (v + t2) (the ML estimating equation), then a bracketed Newton
# polish on the profile score where the iteration has not settled; rows whose likelihood at 0 is not lower keep t2 = 0.
meta_re_loglik <- function(B, V, mu, t2) { ok <- !is.na(B) & !is.na(V); D <- V + t2; r <- -0.5 * (log(D) + (B - mu)^2 / D); r[!ok] <- 0; rowSums(r) }
meta_re_ml <- function(B, V, tol = 1e-10, maxit = 500L) {
    ok <- !is.na(B) & !is.na(V); B0 <- B; B0[!ok] <- 0; V0 <- V; V0[!ok] <- 1
    mu_of <- function(t2) { W <- ok / (V0 + t2); rowSums(W * B0) / rowSums(W) }
    t2 <- rep(0, nrow(B)); mu <- mu_of(t2); k <- rowSums(ok)
    # start from the DerSimonian-Laird-like moment value so that the iteration does not start on the boundary
    W <- ok / V0; sw <- rowSums(W); Q <- rowSums(W * (B0 - mu)^2); c0 <- sw - rowSums(W^2) / sw
    t2 <- ifelse(k >= 2 & c0 > 0, pmax(0, (Q - (k - 1)) / c0), 0); t2[!is.finite(t2)] <- 0
    start <- t2 + (k >= 2) * rowMeans(V0 * ok) * 0.01
    t2 <- start; active <- k >= 2
    for (it in seq_len(maxit)) {
        mu <- mu_of(t2); W <- ok / (V0 + t2)
        new <- pmax(0, rowSums(W^2 * ((B0 - mu)^2 - V0)) / rowSums(W^2)); new[!active] <- 0
        done <- abs(new - t2) <= tol * (1 + t2); t2 <- new
        if (all(done | !active)) break
    }
    mu <- mu_of(t2)
    # the boundary: keep t2 = 0 where the likelihood there is at least as high
    l1 <- meta_re_loglik(B, V, mu, t2); mu0 <- mu_of(rep(0, nrow(B))); l0 <- meta_re_loglik(B, V, mu0, 0)
    z <- l0 >= l1 | !active; t2[z] <- 0; mu[z] <- mu0[z]
    list(mu = mu, t2 = t2, k = k, iterations = it)
}
# meta_re2_stat(B, V): list(S, S_mean, S_het, t2, mu, k); S_mean = z_FE^2
meta_re2_stat <- function(B, V) {
    ml <- meta_re_ml(B, V); fe <- meta_fe(B, V)
    S <- 2 * (meta_re_loglik(B, V, ml$mu, ml$t2) - meta_re_loglik(B, V, 0, 0))
    S_mean <- fe$z^2; S_het <- pmax(0, S - S_mean); S_het[ml$t2 == 0] <- 0
    list(S = S_mean + S_het, S_mean = S_mean, S_het = S_het, t2 = ml$t2, mu = ml$mu, k = ml$k, fe = fe)
}
# the asymptotic null of Han & Eskin: a 50:50 mixture of chi2(1) and chi2(2)
meta_re2_p_asym <- function(S) 0.5 * stats::pchisq(S, 1, lower.tail = FALSE) + 0.5 * stats::pchisq(S, 2, lower.tail = FALSE)
# the exact null for k equal-variance studies. h(q) and its inverse on q > k.
.meta_re2_h <- function(q, k) ifelse(q > k, q - k - k * log(q / k), 0)
.meta_re2_p1 <- function(s, k) {                                   # one s, one k >= 2
    if (s <= 0) return(1)
    f <- function(q) stats::pchisq(pmax(s - .meta_re2_h(q, k), 0), 1, lower.tail = FALSE) * stats::dchisq(q, k - 1)
    # q_s: h(q_s) = s (beyond it the inner probability is 1)
    hi <- k + s + 10; while (.meta_re2_h(hi, k) < s) hi <- hi * 2
    qs <- stats::uniroot(function(q) .meta_re2_h(q, k) - s, c(k, hi), tol = 1e-12)$root
    a <- stats::pchisq(s, 1, lower.tail = FALSE) * stats::pchisq(k, k - 1)
    # the integrand has a square-root kink at q_s: integrate in u = sqrt(q_s - q), which removes it
    g <- function(u) { q <- qs - u^2; 2 * u * f(q) }
    b <- stats::integrate(g, 0, sqrt(qs - k), rel.tol = 1e-10, abs.tol = 0, subdivisions = 2000L, stop.on.error = FALSE)$value
    a + b + stats::pchisq(qs, k - 1, lower.tail = FALSE)
}
# meta_re2_p(S, k): exact equal-variance null, vectorised through a per-k table of log p on a grid of S (built once per
# process and k: 0..40 by 0.05, then to 400 by 1; monotone spline in between; above 400 the asymptotic form times the
# ratio at 400). k = 1 (or 0): chi2(1).
.meta_re2_tab <- new.env()
meta_re2_p <- function(S, k) {
    out <- rep(NA_real_, length(S)); k <- rep_len(as.integer(k), length(S))
    for (kk in unique(k[!is.na(S)])) {
        i <- which(k == kk & !is.na(S))
        if (kk < 2L) { out[i] <- stats::pchisq(S[i], 1, lower.tail = FALSE); next }
        key <- as.character(kk)
        if (is.null(.meta_re2_tab[[key]])) {
            g <- c(seq(0, 40, by = 0.05), seq(41, 400, by = 1)); lp <- log(vapply(g, .meta_re2_p1, 0, k = kk))
            .meta_re2_tab[[key]] <- list(f = stats::splinefun(g, lp, method = "monoH.FC"), top = lp[length(g)] - log(meta_re2_p_asym(400)))
        }
        tb <- .meta_re2_tab[[key]]; s <- S[i]
        out[i] <- ifelse(s <= 400, exp(tb$f(pmin(s, 400))), exp(tb$top + log(0.5) + stats::pchisq(s, 2, lower.tail = FALSE, log.p = TRUE) +
                                                                 log1p(exp(stats::pchisq(s, 1, lower.tail = FALSE, log.p = TRUE) - stats::pchisq(s, 2, lower.tail = FALSE, log.p = TRUE)))))
    }
    pmin(1, out)
}

# --- the method functions -----------------------------------------------------------------------------------------------
.meta_n <- function(w) { n <- rowSums(w$N, na.rm = TRUE); n[rowSums(!is.na(w$N)) == 0] <- NA_real_; as.integer(n) }
.meta_mac <- function(w) { m <- rowSums(w$MAC * !is.na(w$B), na.rm = TRUE); m[rowSums(!is.na(w$MAC)) == 0] <- NA_real_; m }

ss_meta_fe <- function(ds, trait, mode, args) {
    w <- meta_wide(.meta_up(args), args$test %||% "total"); if (is.null(w)) return(.meta_none())
    f <- meta_fe(w$B, w$V); n <- .meta_n(w); mac <- .meta_mac(w)
    a <- ss_result(w$ids, "fe", f$p, beta = f$beta, se = f$se, stat = f$z, df = 1, p_base = f$p, n = n, mac = mac, rule_other = paste0("k=", f$k))
    h <- ss_result(w$ids, "het", f$p_het, stat = f$Q, df = f$df, n = n, mac = mac, rule_other = sprintf("k=%d;i2=%.4f", f$k, f$i2),
                   status = ifelse(f$k < 2, "not_applicable", NA_character_))
    h[is.na(status), status := ifelse(is.na(p), "failed:no_p", "ok")]
    data.table::rbindlist(list(a, h), use.names = TRUE)
}
ss_meta_re2 <- function(ds, trait, mode, args) {
    w <- meta_wide(.meta_up(args), args$test %||% "total"); if (is.null(w)) return(.meta_none())
    r <- meta_re2_stat(w$B, w$V); null <- args$re2_null %||% "exact"
    if (!null %in% c("exact", "asymptotic")) ss_stop("re2_null must be exact or asymptotic")
    pa <- ifelse(r$k < 2, stats::pchisq(r$S, 1, lower.tail = FALSE), meta_re2_p_asym(r$S))
    p <- if (null == "exact") meta_re2_p(r$S, r$k) else pa
    ss_result(w$ids, "re2", p, beta = r$mu, se = sqrt(1 / rowSums(1 / (w$V + r$t2), na.rm = TRUE)), stat = r$S, df = NA_real_, p_base = pa, n = .meta_n(w), mac = .meta_mac(w),
              rule_other = sprintf("k=%d;tau2=%.6g;s_mean=%.6g;s_het=%.6g;null=%s", r$k, r$t2, r$S_mean, r$S_het, ifelse(r$k < 2, "chisq1", if (null == "exact") "exact_equal_variance" else "mixture")))
}
ss_meta_megare2 <- function(ds, trait, mode, args) {
    test <- args$test %||% "total"; mg <- .meta_up(args, "mega"); if (is.null(mg)) ss_stop("meta.megare2 needs args$upstream = list(strat = , mega = )")
    mg <- data.table::as.data.table(mg); mg <- mg[mg$test == test & mg$status == "ok" & !is.na(mg$p)]
    if (!nrow(mg)) return(ss_status("not_applicable", "the upstream mega analysis has no usable rows of the test"))
    if (anyDuplicated(mg$variant_id)) ss_stop("upstream mega rows are not unique per variant")
    w <- meta_wide(.meta_up(args, "strat"), test)
    cm <- stats::qchisq(log(mg$p), 1, lower.tail = FALSE, log.p = TRUE)                    # the 1-df statistic of the mega p (Inf for p = 0)
    k <- rep(0L, nrow(mg)); sh <- rep(0, nrow(mg)); t2 <- rep(0, nrow(mg)); pq <- rep(NA_real_, nrow(mg))
    if (!is.null(w)) { j <- match(mg$variant_id, w$ids); has <- !is.na(j); r <- meta_re2_stat(w$B[j[has], , drop = FALSE], w$V[j[has], , drop = FALSE])
        k[has] <- as.integer(r$k); sh[has] <- r$S_het; t2[has] <- r$t2; pq[has] <- r$fe$p_het }
    S <- cm + sh; pa <- ifelse(k < 2, stats::pchisq(S, 1, lower.tail = FALSE), meta_re2_p_asym(S)); p <- meta_re2_p(S, k)
    n <- if ("n" %in% names(mg)) as.integer(mg$n) else NA_integer_
    a <- ss_result(mg$variant_id, "mega_re2", p, beta = mg$beta, se = mg$se, stat = S, p_base = pa, n = n, mac = mg$mac,
                   rule_other = sprintf("k=%d;tau2=%.6g;s_mega=%.6g;s_het=%.6g;null=%s", k, t2, cm, sh, ifelse(k < 2, "chisq1", "exact_equal_variance")))
    b <- ss_result(mg$variant_id, "acat", cmp_cauchy(cbind(mg$p, pq)), n = n, mac = mg$mac, rule_other = sprintf("k=%d;combo=%s", k, ifelse(is.na(pq), "mega_only", "cauchy_of_mega_and_cochran_q")))
    data.table::rbindlist(list(a, b), use.names = TRUE)
}

# --- MR-MEGA --------------------------------------------------------------------------------------------------------------
cmp_register_probe("mrmega", function() {
    p <- ss_find_tool("MR-MEGA"); if (is.na(p)) return(cmp_probe_result("mrmega", detail = "MR-MEGA is not on PATH (or SS_TOOL_MR_MEGA)"))
    h <- cmp_capture(p, "--version"); v <- grep("[0-9]+\\.[0-9]+", h, value = TRUE)[1]
    cmp_probe_result("mrmega", p, if (is.na(v)) NA_character_ else sub("^.*?([0-9]+\\.[0-9.]+).*$", "\\1", v, perl = TRUE), detail = "")
})
# meta_parse_mrmega(file): <prefix>.result -> variant_id, the three tests. Columns (MR-MEGA 0.2): MarkerName Chromosome
# Position EA NEA EAF Nsample Ncohort Effects beta_0 se_0 beta_1 se_1 ... chisq_association ndf_association
# P-value_association chisq_ancestry_het ndf_ancestry_het P-value_ancestry_het chisq_residual_het ndf_residual_het
# P-value_residual_het lnBF Comments
meta_parse_mrmega <- function(file) {
    d <- data.table::fread(file, header = TRUE, na.strings = c("NA", "nan", "-nan", "NaN"), check.names = FALSE)
    need <- c("MarkerName", as.vector(outer(c("chisq_", "ndf_", "P-value_"), c("association", "ancestry_het", "residual_het"), paste0)))
    miss <- setdiff(need, names(d)); if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(miss, collapse = ", "), " (not an MR-MEGA .result file?)")
    one <- function(tag, test) {
        p <- as.numeric(d[[paste0("P-value_", tag)]])
        data.table::data.table(variant_id = as.character(d$MarkerName), test = test, stat = as.numeric(d[[paste0("chisq_", tag)]]), df = as.numeric(d[[paste0("ndf_", tag)]]), p = p,
            n = if ("Nsample" %in% names(d)) as.integer(d$Nsample) else NA_integer_,
            rule_other = paste0("ncohort=", if ("Ncohort" %in% names(d)) d$Ncohort else NA, if ("Comments" %in% names(d)) ifelse(is.na(d$Comments) | !nzchar(d$Comments), "", paste0(";comment=", gsub("[;=\t ]", "_", d$Comments))) else ""),
            status = ifelse(is.na(p), "not_applicable", "ok"))
    }
    out <- data.table::rbindlist(list(one("association", "mrmega"), one("ancestry_het", "mrmega_het_anc"), one("residual_het", "mrmega_het_res")))
    if ("beta_0" %in% names(d)) out[test == "mrmega", `:=`(beta = as.numeric(d$beta_0), se = as.numeric(d$se_0))]      # the intercept of the meta-regression, not a pooled effect
    out
}
ss_meta_mrmega <- function(ds, trait, mode, args) {
    no <- cmp_require("mrmega"); if (!is.null(no)) return(no)
    w <- meta_wide(.meta_up(args), args$test %||% "total"); if (is.null(w)) return(.meta_none())
    k <- length(w$strata); if (k < 4L) return(ss_status("not_applicable", sprintf("MR-MEGA needs at least 4 strata (one axis + 3); the upstream method has %d", k)))
    pcs <- as.integer(min(k - 3L, cmp_num(args$pcs, 3))); if (pcs < 1L) ss_stop("pcs must be at least 1")
    vi <- match(w$ids, ds$variants$variant_id); if (anyNA(vi)) ss_stop("upstream variant ids are not in the dataset")
    files <- character(0)
    for (s in w$strata) {
        keep <- which(ds$samples$group == s); if (!length(keep)) ss_stop("stratum '", s, "' is not one of the dataset's groups")
        eaf <- numeric(length(vi)); for (lo in seq(1L, length(vi), by = 1024L)) { j <- lo:min(length(vi), lo + 1023L); eaf[j] <- colMeans(ss_dose(ss_read_hap(ds, vi[j]))[keep, , drop = FALSE]) / 2 }
        ok <- !is.na(w$B[, s]) & eaf > 0 & eaf < 1
        d <- data.table::data.table(MARKERNAME = w$ids, CHROMOSOME = ds$variants$chr[vi], POSITION = ds$variants$pos[vi], EA = "A", NEA = "G", EAF = round(eaf, 6),
                                    N = ifelse(is.na(w$N[, s]), length(keep), w$N[, s]), BETA = w$B[, s], SE = sqrt(w$V[, s]))[ok]
        if (!nrow(d)) next
        f <- file.path(args$tmpdir, paste0("mrmega_", s, ".txt")); data.table::fwrite(d, f, sep = "\t", quote = FALSE); files <- c(files, f)
    }
    if (length(files) < 4L) return(ss_status("not_applicable", "fewer than 4 strata have usable rows"))
    pcs <- min(pcs, length(files) - 3L); lst <- file.path(args$tmpdir, "mrmega.in"); writeLines(files, lst); pre <- file.path(args$tmpdir, "mrmega")
    cmp_exec(ss_find_tool("MR-MEGA"), c("-i", lst, "--pc", pcs, "--qt", "-o", pre), paste0(pre, ".stdout"), "MR-MEGA")
    r <- meta_parse_mrmega(cmp_need_file(paste0(pre, ".result"), "MR-MEGA"))
    r[, rule_other := paste0("pc_axes=", pcs, ";axes_from=tested_variants;", rule_other)]
    cmp_finish(r)
}
