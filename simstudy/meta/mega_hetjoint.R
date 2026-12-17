# simstudy/meta/mega_hetjoint.R: the pooled ("mega") model's main effect + genotype-by-group heterogeneity (mega.hetjoint)
# ============================================================================
# The pooled-data analogue of RE2: ONE null model of everyone (covariates + ancestry-group indicators), then for each
# variant the score vector of the genotype split by ancestry group, U = (U_1..U_G), U_g = sum over the people of group
# g of dose x residual, with its covariance M (covariates projected out). From the same U and M:
#   mega_main    (1'U)^2 / (1'M 1), 1 df: the pooled total-dose score test (all groups share one effect)
#   mega_joint   U' M^-1 U, p df: any effect in any group (p = groups with their own column at the variant)
#   mega_het     mega_joint - mega_main, p - 1 df: the genotype-by-group interaction. The split is exact (the main
#                test is the joint quadratic form restricted to the direction 1) and the two parts are
#                asymptotically independent under the null, as RE2's mean and heterogeneity parts are.
#   acat         Cauchy combination of mega_main and mega_het (the "Cauchy variant" of the joint test)
# A group with fewer than args$group_min_mac (default 10) minor alleles at a variant does not get its own column: its
# people are collapsed into one "rest" column, so the columns still add up to the total dose and mega_main is the same
# test at every variant. Fewer than two columns: mega_het and mega_joint are not_applicable.
#
# Null models (one per call; no per-variant refit). The engine has no hook that hands out per-group scores, so the
# null model is fitted here, with standard tools:
#   quant, mrd   linear model with one residual variance per ancestry group (weighted least squares; on by default,
#                args$groupvar = FALSE gives the single-variance lm): residual r = (y - fitted) / s_g^2, weight W = 1 / s_g^2
#   binary       logistic model (glm): r = y - mu, W = mu (1 - mu)
#   tte          Cox model (survival::coxph, Breslow ties): r = martingale residual, information from the risk sets
#   M = D'WD - D'WX (X'WX)^-1 X'WD (Cox: the Breslow information with the covariates projected out).
# Relatives: none of the three null models has a random effect. Their score variance is corrected with the kinship
# term of the retrospective (genotype-random) variance, the idea of SPAGRM / fastGWA-GLMM's variance ratio:
#   M_adj[a, b] = M[a, b] + s_a s_b K_ab,   K_ab = sum over related pairs (i in a, j in b, i != j) of r_i r_j 2 Phi_ij,
#   s_a^2 = M[a, a] / sum_{i in a} r_i^2    (the genotype variance on the scale of M)
# K is 0 without relatives, so the term drops out by itself. rule_other records null=<lm|glm|cox>_kinvar, the columns
# and the kinship term's share. No saddlepoint or Firth step is applied here (correction=none): at low minor allele
# counts with unbalanced binary / time-to-event traits these score tests are anti-conservative, as any normal score test.
# Checked in tests/cmp/test_meta.R: mega_main against the plain score test of lm / glm / coxph; the decomposition;
# null calibration with sib pairs, with and without the kinship term.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())
if (!exists("cmp_cauchy")) sys.source(file.path(SS_ROOT, "comparators", "tractor.R"), envir = globalenv())

# hj_null(type, y | time, event, X, grp, entry): the null model. X = covariate matrix without intercept (may have 0
# columns). grp (quantitative only): the ancestry group of each person; given, the null has one residual variance per
# group (weighted least squares; groups of under 10 people join the largest), so a trait whose residual spread differs
# by ancestry (var_anc_ratio > 1; the MRD-like trait) does not inflate the pooled tests (S5). entry (time to event):
# entry times for left truncation (counting-process risk sets); NULL or all 0 = everyone from time 0.
hj_null <- function(type, X, y = NULL, time = NULL, event = NULL, grp = NULL, entry = NULL) {
    n <- nrow(X)
    if (type == "tte") {
        if (!is.null(entry) && !any(entry > 0)) entry <- NULL
        if (!is.null(entry) && any(entry >= time)) ss_stop("entry must be before the event / censoring time")
        sv <- if (is.null(entry)) survival::Surv(time, event) else survival::Surv(entry, time, event)
        fit <- if (ncol(X)) survival::coxph(sv ~ X, ties = "breslow") else survival::coxph(sv ~ 1, ties = "breslow")
        eta <- if (ncol(X)) as.numeric(X %*% stats::coef(fit)) else rep(0, n); w <- exp(eta - mean(eta))
        o <- order(-time, event); td <- time[o]; last <- stats::ave(seq_along(td), td, FUN = max); L <- last[which(event[o] == 1)]
        nm <- list(type = "cox", r = as.numeric(stats::residuals(fit, type = "martingale")), w = w, o = o, L = L, S0 = cumsum(w[o])[L], X = X)
        if (!is.null(entry)) {
            # left truncation (S10): at risk at event time t iff entry < t <= time; the risk-set sums subtract the
            # people with entry >= t (oe: entry descending; Ke: how many of them at each event time)
            nm$oe <- order(-entry); nm$Ke <- vapply(td[L], function(t) sum(entry >= t), 0L)
            nm$S0 <- nm$S0 - c(0, cumsum(w[nm$oe]))[nm$Ke + 1L]
        }
        return(nm)
    }
    X1 <- cbind(1, X)
    if (type == "binary") {
        fit <- suppressWarnings(stats::glm.fit(X1, y, family = stats::binomial())); if (!fit$converged) ss_stop("the logistic null model did not converge")
        mu <- fit$fitted.values; return(list(type = "glm", r = y - mu, W = mu * (1 - mu), X1 = X1))
    }
    fit <- stats::lm.fit(X1, y); s2 <- sum(fit$residuals^2) / (n - fit$rank); if (!(s2 > 0)) ss_stop("the trait has no residual variance in the null model")
    if (is.null(grp) || length(unique(grp)) < 2L) return(list(type = "lm", r = fit$residuals / s2, W = rep(1 / s2, n), X1 = X1, s2 = s2))
    # one residual variance per group (S5): weighted least squares, the group variances re-estimated from the weighted
    # fit's residuals until they settle (each group's share of the fixed-effect degrees of freedom is its leverage sum)
    g <- as.integer(factor(grp)); small <- tabulate(g) < 10L
    if (any(small)) { g[g %in% which(small)] <- which.max(tabulate(g)); g <- as.integer(factor(g)) }
    G <- max(g); s2g <- rep(s2, G); conv <- FALSE
    for (it in seq_len(50L)) {
        w <- 1 / s2g[g]; f <- stats::lm.wfit(X1, y, w); e <- f$residuals
        Q <- qr.Q(f$qr); h <- rowSums(Q^2)                                                  # leverages of the weighted fit
        new <- vapply(seq_len(G), function(k) sum(w[g == k] * e[g == k]^2) / sum(1 - h[g == k]) / w[g == k][1], 0)
        if (any(!(new > 0))) ss_stop("a group has no residual variance in the null model")
        d <- max(abs(new / s2g - 1)); s2g <- new; if (d < 1e-8) { conv <- TRUE; break }
    }
    w <- 1 / s2g[g]; e <- as.numeric(y - X1 %*% stats::lm.wfit(X1, y, w)$coefficients)
    list(type = "lm", r = e * w, W = w, X1 = X1, s2 = s2g, groupvar = TRUE, converged = conv)
}
# hj_MU(nm, D): D = list of p design columns (each n x B). U (B x p) and M (B x p x p), covariates projected out.
.hj_rs <- function(nm, A) {
    cs <- function(o) { C <- apply(nm$w[o] * A[o, , drop = FALSE], 2, cumsum); if (!is.matrix(C)) C <- matrix(C, ncol = ncol(A)); C }
    R <- cs(nm$o)[nm$L, , drop = FALSE]
    if (!is.null(nm$oe)) { Ce <- rbind(0, cs(nm$oe)); R <- R - Ce[nm$Ke + 1L, , drop = FALSE] }   # left truncation: minus those not yet entered
    R
}
hj_MU <- function(nm, D) {
    p <- length(D); B <- ncol(D[[1]]); M <- array(0, c(B, p, p))
    U <- vapply(D, function(Dm) as.numeric(crossprod(Dm, nm$r)), numeric(B)); U <- matrix(U, nrow = B)
    if (nm$type == "cox") {
        X <- nm$X; q <- ncol(X); S0 <- nm$S0; S1 <- lapply(D, function(Dm) .hj_rs(nm, Dm))
        if (q) { Sx <- .hj_rs(nm, X); Ixx <- matrix(0, q, q)
            for (a in seq_len(q)) for (b in a:q) Ixx[a, b] <- Ixx[b, a] <- sum(.hj_rs(nm, X[, a, drop = FALSE] * X[, b])[, 1] / S0 - Sx[, a] * Sx[, b] / S0^2)
            Ixxi <- solve(Ixx)
            Idx <- lapply(seq_len(p), function(a) matrix(vapply(seq_len(q), function(c) colSums(.hj_rs(nm, D[[a]] * X[, c]) / S0 - S1[[a]] * Sx[, c] / S0^2), numeric(B)), nrow = B)) }
        for (a in seq_len(p)) for (b in a:p) {
            v <- colSums(.hj_rs(nm, D[[a]] * D[[b]]) / S0 - S1[[a]] * S1[[b]] / S0^2); if (q) v <- v - rowSums((Idx[[a]] %*% Ixxi) * Idx[[b]])
            M[, a, b] <- v; M[, b, a] <- v
        }
    } else {
        X1 <- nm$X1; W <- nm$W; XWXi <- solve(crossprod(X1, W * X1)); Dx <- lapply(D, function(Dm) crossprod(Dm, W * X1))          # B x q
        for (a in seq_len(p)) for (b in a:p) { v <- colSums(D[[a]] * (W * D[[b]])) - rowSums((Dx[[a]] %*% XWXi) * Dx[[b]]); M[, a, b] <- v; M[, b, a] <- v }
    }
    list(U = U, M = M)
}
# hj_kin(r, grp, kin): K (G x G) = sum over related pairs of r_i r_j 2 Phi_ij by the two people's groups, and R0 (G) =
# sum r_i^2 per group. kin = data.table i, j, kinship (any orientation; self pairs ignored); grp = integer group index.
hj_kin <- function(r, grp, G, kin) {
    K <- matrix(0, G, G); R0 <- as.numeric(tapply(r^2, factor(grp, levels = seq_len(G)), sum)); R0[is.na(R0)] <- 0
    k <- kin[kin$i != kin$j & !is.na(grp[kin$i]) & !is.na(grp[kin$j]), ]
    if (nrow(k)) {
        k <- unique(data.table::data.table(i = pmin(k$i, k$j), j = pmax(k$i, k$j), phi = k$kinship))
        K0 <- as.matrix(Matrix::sparseMatrix(i = grp[k$i], j = grp[k$j], x = r[k$i] * r[k$j] * 2 * k$phi, dims = c(G, G)))   # sums the pairs of a cell
        K <- K0 + t(K0)                                                                  # each unordered pair counts twice in the double sum
    }
    list(K = K, R0 = R0)
}
# hj_quad(U, M): U' M^-1 U per row by a Cholesky factorisation batched over the rows (loops over the p columns only).
# NA where M is not positive definite.
hj_quad <- function(U, M) {
    B <- nrow(U); p <- ncol(U); L <- array(0, c(B, p, p)); bad <- rep(FALSE, B); z <- matrix(0, B, p)
    for (j in seq_len(p)) {
        d <- M[, j, j]; if (j > 1L) d <- d - rowSums(matrix(L[, j, seq_len(j - 1L)]^2, nrow = B))
        bad <- bad | !(d > 1e-10 * abs(M[, j, j])) | !is.finite(d); d[bad] <- 1; L[, j, j] <- sqrt(d)
        if (j < p) for (i in (j + 1L):p) { s <- M[, i, j]; if (j > 1L) s <- s - rowSums(matrix(L[, i, seq_len(j - 1L)] * L[, j, seq_len(j - 1L)], nrow = B)); L[, i, j] <- s / L[, j, j] }
        s <- U[, j]; if (j > 1L) s <- s - rowSums(matrix(L[, j, seq_len(j - 1L)] * z[, seq_len(j - 1L)], nrow = B)); z[, j] <- s / L[, j, j]
    }
    q <- rowSums(z^2); q[bad] <- NA_real_; q
}
# hj_tests(U, M, own): own = B x G logical, TRUE where the group has its own column; the others are collapsed into one
# "rest" column. Returns data.table main, joint, het, df_joint, se_main, beta_main.
hj_tests <- function(U, M, own) {
    B <- nrow(U); G <- ncol(U); one <- rowSums(U); v1 <- rowSums(M, dims = 1L)                         # 1'U and 1'M1
    out <- data.table::data.table(main = one^2 / v1, joint = NA_real_, df_joint = NA_real_, beta_main = one / v1, se_main = 1 / sqrt(v1))
    out[!(v1 > 0), `:=`(main = NA_real_, beta_main = NA_real_, se_main = NA_real_)]
    active <- vapply(seq_len(G), function(g) M[, g, g] > 0, logical(B)); active <- matrix(active, nrow = B); own <- own & active
    key <- apply(cbind(own, active & !own), 1L, function(x) paste(as.integer(x), collapse = ""))
    for (kk in unique(key)) {
        i <- which(key == kk); o <- which(own[i[1], ]); rest <- which(active[i[1], ] & !own[i[1], ])
        A <- matrix(0, G, length(o) + (length(rest) > 0)); if (length(o)) A[cbind(o, seq_along(o))] <- 1; if (length(rest)) A[rest, ncol(A)] <- 1
        p <- ncol(A); if (p < 1L) next
        Ui <- U[i, , drop = FALSE] %*% A
        Mi <- array(0, c(length(i), p, p)); for (a in seq_len(p)) for (b in seq_len(p)) Mi[, a, b] <- rowSums(matrix(M[i, which(A[, a] == 1), which(A[, b] == 1)], nrow = length(i)))
        data.table::set(out, i, "joint", hj_quad(Ui, Mi)); data.table::set(out, i, "df_joint", as.numeric(p))
    }
    out[, het := pmax(0, joint - main)]
    out[]
}

ss_mega_hetjoint <- function(ds, trait, mode, args) {
    type <- SS_TRAITS[[trait]]; ph <- ss_pheno(ds, trait, args$rep)
    keep <- which(if (type == "tte") !is.na(ph$time) & !is.na(ph$event) else !is.na(ph$y))
    why <- cmp_stratum_check(ph, keep, cmp_num(args$min_n, 30), cmp_num(args$min_events, 5)); if (nzchar(why)) return(ss_status("not_applicable", why))
    groups <- ds$groups; grp_all <- match(ds$samples$group, groups); G <- length(groups)
    if (length(unique(grp_all[keep])) < 2L) return(ss_status("not_applicable", "fewer than two ancestry groups among the analysed people"))
    X <- cmp_covars(ds, keep, group_dummies = TRUE)
    grp <- grp_all[keep]; pos <- match(seq_len(ds$n), keep)
    gv <- type == "quantitative" && cmp_flag(args$groupvar, TRUE)
    nm <- if (type == "tte") hj_null("tte", X, time = ph$time[keep], event = ph$event[keep], entry = if (!is.null(ph$entry)) ph$entry[keep]) else hj_null(type, X, y = ph$y[keep], grp = if (gv) grp)
    kin <- ss_fread(file.path(ds$dir, "kinship.tsv")); kin <- data.table::data.table(i = pos[kin$i], j = pos[kin$j], kinship = kin$kinship); kin <- kin[!is.na(kin$i) & !is.na(kin$j)]
    kv <- hj_kin(nm$r, grp, G, kin); use_kin <- cmp_flag(args$kinship_variance, TRUE) && any(kv$K != 0)
    ind <- lapply(seq_len(G), function(g) as.numeric(grp == g)); min_mac <- cmp_num(args$group_min_mac, 10)
    ev <- if (type == "tte") ph$event[keep] == 1 else if (type == "binary") ph$y[keep] == 1 else NULL
    idx <- cmp_test_idx(ds, args); res <- vector("list", ceiling(length(idx) / 512))
    for (bi in seq_along(res)) {
        j <- idx[((bi - 1L) * 512L + 1L):min(length(idx), bi * 512L)]
        D0 <- ss_dose(ss_read_hap(ds, j))[keep, , drop = FALSE]; storage.mode(D0) <- "double"
        D <- lapply(ind, function(z) D0 * z); mu <- hj_MU(nm, D); M <- mu$M; share <- rep(0, length(j))
        if (use_kin) {
            dg <- vapply(seq_len(G), function(g) M[, g, g], numeric(length(j))); dg <- matrix(dg, nrow = length(j))
            s <- sqrt(pmax(dg, 0) / rep(pmax(kv$R0, .Machine$double.xmin), each = length(j))); v0 <- rowSums(M, dims = 1L)
            for (a in seq_len(G)) for (b in seq_len(G)) if (kv$K[a, b] != 0) M[, a, b] <- M[, a, b] + s[, a] * s[, b] * kv$K[a, b]
            share <- rowSums(M, dims = 1L) / v0 - 1
        }
        ac <- vapply(D, colSums, numeric(length(j))); ac <- matrix(ac, nrow = length(j)); ng <- tabulate(grp, G)
        gmac <- pmin(ac, rep(2 * ng, each = length(j)) - ac)
        tt <- hj_tests(mu$U, M, gmac >= min_mac)
        tot <- colSums(D0); mac <- pmin(tot, 2 * length(keep) - tot); mace <- if (is.null(ev)) rep(NA_real_, length(j)) else { te <- colSums(D0[ev, , drop = FALSE]); pmin(te, 2 * sum(ev) - te) }
        tt[, `:=`(variant_id = ds$variants$variant_id[j], mac = mac, mac_events = mace, cols_own = rowSums(gmac >= min_mac), kin_share = share)]
        res[[bi]] <- tt
    }
    tt <- data.table::rbindlist(res); n <- length(keep)
    ro <- sprintf("null=%s_kinvar;groups=%d;columns=%d;own=%d;kin_var_share=%.4f;correction=none%s", nm$type, G, as.integer(ifelse(is.na(tt$df_joint), 0, tt$df_joint)), as.integer(tt$cols_own), tt$kin_share,
                  if (isTRUE(nm$groupvar)) sprintf(";groupvar=1;s2_ratio=%.3f", max(nm$s2) / min(nm$s2)) else if (type == "quantitative") ";groupvar=0" else "")
    p_main <- stats::pchisq(tt$main, 1, lower.tail = FALSE); ok2 <- !is.na(tt$df_joint) & tt$df_joint >= 2
    p_joint <- ifelse(ok2, stats::pchisq(tt$joint, pmax(tt$df_joint, 1), lower.tail = FALSE), NA_real_)
    p_het <- ifelse(ok2, stats::pchisq(tt$het, pmax(tt$df_joint - 1, 1), lower.tail = FALSE), NA_real_)
    st2 <- ifelse(!ok2, "not_applicable", ifelse(is.na(p_joint), "failed:singular_covariance", "ok"))
    mk <- function(test, p, stat, df, status = NA_character_, ...) data.table::data.table(variant_id = tt$variant_id, test = test, p = p, stat = stat, df = df, p_base = p, n = n, mac = tt$mac, mac_events = tt$mac_events, rule_other = ro, status = status, ...)
    out <- data.table::rbindlist(list(
        mk("mega_main", p_main, tt$main, 1, beta = tt$beta_main, se = tt$se_main),
        mk("mega_joint", p_joint, tt$joint, tt$df_joint, st2), mk("mega_het", p_het, tt$het, tt$df_joint - 1, st2),
        mk("acat", ifelse(ok2 & !is.na(p_het), cmp_cauchy(cbind(p_main, p_het)), NA_real_), NA_real_, NA_real_, st2)), fill = TRUE)
    out[status != "ok" | is.na(status) & is.na(p), `:=`(p = NA_real_, p_base = NA_real_)]
    cmp_finish(out)
}
