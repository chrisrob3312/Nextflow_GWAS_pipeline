# ============================================================================
# tractor_model.R: the Tractor-GENESIS score test, apart from the I/O around it
# ============================================================================
# Sourced by tractor_genesis_adapter.R (from the same directory); also by tests/test_tractor_model.R,
# which runs it without GENESIS. Needs Matrix (and survival for the Cox null, in the adapter).
#   genesis_ops(nullmod, n)          P y and D'PD from a GENESIS null model (binary / quantitative)
#   cox_ops(time, event, eta, Xc, strata)  the same from a Cox null: martingale residuals, Breslow
#                                    information (within each level of strata, when given)
#   mac_minor(alt, n_hap)            minor allele count
#   test_variant_tractor(...)        the conditional score test of one variant
#   result_row(...)                  one output row
#   hapcount_sum_problem(ch, anc)    NULL when every sample's hapcounts sum to 2 over the ancestries, else why not
#   slice_chunk / test_chunk         a block of variants: its matrices (from a full read; the streamed
#                                    reader in bin/tractor_io.R returns the same shape), its rows + status
#   (30 Nov 2026; docs/methods/SPA_CORRECTION.md)
#   spa_prepare / spa_p1             the saddlepoint correction of a 1-df test (retrospective, empirical, bernoulli)
#   cgf_binom / cgf_emp* / spa_two_sided   the cumulant generating functions and Barndorff-Nielsen's tail formula
#   cox_fit_firth / logit_fit_firth  ML or Firth-penalized Cox (Breslow) / logistic fits (no coxphf / logistf needed)
#   joint_refit                      the likelihood-ratio refit of the joint test (dose terms given LA and covariates)
#   (10 Dec 2026) exact_result / exact_refit   the layered rule: a variant whose calibrated p (P_TOTAL, P_<anc>,
#                                    P_JOINT_ACAT) is below REFIT_SCREEN_P is refitted exactly (coxph / coxme / glm / lm,
#                                    Firth where needed): the *_EXACT, P_PH_* and REFIT_* columns
#   acat                             Cauchy combination (P_JOINT_ACAT, a cross-check)
#   test_opts / testable_flag / carrier_events   the per-run settings, the validity-floor flags
#   se_from_p                        the SE that agrees with a test's reported p (SE_P_*, for the meta-analyses; 1 Dec 2026)
#   (2 Dec 2026) test_opts(total_only = TRUE): the total-dose test only, the Tractor terms not tested (NA), for
#   SURVIVAL_RELATEDNESS=spagrm, whose P_TOTAL bin/spagrm.R replaces with SPAGRM's
# ============================================================================
`%||%` <- function(a, b) if (is.null(a)) b else a

# --- helpers for GENESIS null-model geometry ---------------------------------
# GENESIS stores cholSigmaInv = L with SigmaInv = L L'; CX = L'X; CXCXI = CX (CX'CX)^-1
.as_L <- function(nm, n) {
    L <- nm$cholSigmaInv
    if (is.null(L)) stop("GENESIS null model has no cholSigmaInv; update GENESIS (>= 2.16)")
    if (is.matrix(L) || inherits(L, "Matrix")) return(L)
    if (length(L) == n) return(Matrix::Diagonal(n, x = as.numeric(L)))
    Matrix::Diagonal(n, x = rep(as.numeric(L)[1], n))
}
.crossL <- function(L, M) as.matrix(Matrix::crossprod(L, M))   # L'M
.multL  <- function(L, v) as.numeric(L %*% v)                    # L v

genesis_ops <- function(nm, n) {
    L <- .as_L(nm, n)
    CX <- as.matrix(nm$CX); CXCXI <- as.matrix(nm$CXCXI)
    PY <- nm$fit$resid.PY %||% nm$resid
    if (is.null(PY)) {
        Y  <- nm$fit$workingY %||% nm$workingY
        Yt <- .crossL(L, Y)
        PY <- .multL(L, Yt - CXCXI %*% crossprod(CX, Yt))
    }
    list(
        type = "genesis",
        PY = as.numeric(PY),
        # projected cross-product  D'PD  for a design matrix D (n x p)
        proj_crossprod = function(D) {
            Dt <- .crossL(L, D)
            crossprod(Dt) - crossprod(Dt, CXCXI) %*% crossprod(CX, Dt)
        }
    )
}

# strata (optional): a Cox model stratified on a variable (e.g. the four end-of-induction MRD
# levels) has a separate baseline hazard per level and one genotype effect. Its risk sets are
# within a level, so the martingale residuals and the information are computed level by level
# and the information summed over levels; with strata = NULL there is one level (the plain model).
cox_ops <- function(time, event, eta, Xc, strata = NULL) {
    w_all <- exp(eta)
    n <- length(time)
    groups <- if (is.null(strata)) list(seq_len(n)) else unname(split(seq_len(n), as.character(strata), drop = TRUE))
    mart <- numeric(n)
    # One level's Breslow baseline, martingale residuals and risk-set bookkeeping
    parts <- lapply(groups, function(idx) {
        tg <- time[idx]; eg <- event[idx]; w <- w_all[idx]
        ord_asc <- order(tg, -eg)
        t_a <- tg[ord_asc]; w_a <- w[ord_asc]; e_a <- eg[ord_asc]
        S0_a <- rev(cumsum(rev(w_a)))                      # sum_{j: t_j >= t_i} w_j
        S0_a <- S0_a[match(t_a, t_a)]                      # ties share one risk set
        dL   <- ifelse(e_a == 1, 1 / S0_a, 0)
        Lam  <- ave(cumsum(dL), t_a, FUN = max)            # Lambda0(t_i) incl. all events at t_i
        m <- numeric(length(idx)); m[ord_asc] <- e_a - Lam * w_a
        # Risk-set machinery in DESCENDING time: risk set of t_k = positions 1..last(tie group)
        ord_d <- order(-tg, eg)
        t_d <- tg[ord_d]
        list(idx = idx, mart = m, rows_d = idx[ord_d], w_d = w[ord_d],
             last_idx = ave(seq_along(t_d), t_d, FUN = max), ev_pos = which(eg[ord_d] == 1))
    })
    for (pt in parts) mart[pt$idx] <- pt$mart

    # Observed information (Breslow) of one level, for a design A (rows in the original order)
    info_part <- function(A, pt) {
        p <- ncol(A)
        I <- matrix(0, p, p)
        if (length(pt$ev_pos) == 0) return(I)              # a level with no event adds nothing
        A_d <- A[pt$rows_d, , drop = FALSE]; w_d <- pt$w_d; last_idx <- pt$last_idx
        S0 <- cumsum(w_d)[last_idx]
        S1 <- apply(w_d * A_d, 2, cumsum)
        if (!is.matrix(S1)) S1 <- matrix(S1, nrow = nrow(A_d))   # a one-person level: apply returns a vector
        S1 <- S1[last_idx, , drop = FALSE]
        for (a in 1:p) for (b in a:p) {
            S2 <- cumsum(w_d * A_d[, a] * A_d[, b])[last_idx]
            v  <- sum((S2 / S0 - (S1[, a] / S0) * (S1[, b] / S0))[pt$ev_pos])
            I[a, b] <- v; I[b, a] <- v
        }
        I
    }
    info <- function(A) Reduce(`+`, lapply(parts, function(pt) info_part(A, pt)))
    q <- if (is.null(Xc)) 0 else ncol(Xc)
    list(
        type = "cox",
        PY = mart,
        n_strata = length(groups),
        # information for the full design A = [D | Xc], then projected on Xc
        proj_crossprod = function(D) {
            A <- if (q > 0) cbind(D, Xc) else D
            I <- info(A)
            p <- ncol(D)
            if (q == 0) return(I)
            iD <- 1:p; iX <- (p + 1):(p + q)
            I[iD, iD] - I[iD, iX] %*% solve(I[iX, iX] + diag(1e-8, q)) %*% I[iX, iD]
        }
    )
}


# ---------------------------------------------------------------------------
# Minor allele counts (CP-17)
# ---------------------------------------------------------------------------
# On an ancestry background a, the alleles are the haplotypes of that ancestry: sum of the
# hapcount (0, 1 or 2 per person). ALT_a = sum of the dosage on those haplotypes. The minor allele
# count is min(ALT_a, haplotypes_a - ALT_a): an allele at ALT frequency 0.94 on a background has
# a small MINOR count even though its ALT count is large. Stratum-wide: min(ALT, 2n - ALT).
mac_minor <- function(alt, n_hap) pmax(0, pmin(alt, n_hap - alt))

NA_TOTAL <- list(beta = NA, se = NA, p = NA, p_normal = NA, ev = NA, testable = NA)

empty_result <- function(ancestries, n_dose, mac, mac_stratum, status, total = NA_TOTAL, eaf = NULL, n_eff = NA, exact = NULL) list(
    joint = list(stat = NA, df = n_dose, p = NA, p_score = NA, p_acat = NA, method = NA_character_, testable = NA),
    marginal = setNames(lapply(ancestries, function(a) list(ancestry = a, beta = NA, se = NA, z = NA, p = NA, p_normal = NA,
                                                            ev = NA, testable = NA)), ancestries),
    het = list(Q = NA, df = n_dose - 1, p = NA, I2 = NA),
    n_eff = n_eff, mac = mac, mac_stratum = mac_stratum,
    total = total,           # the total-dose 1-df test (CP-19)
    eaf = eaf,               # list(stratum = , <anc> = ): ALT frequency in the stratum and on each background
    status = status,         # "mac": below the MAC gate; "error": the test failed
    exact = exact            # the exact refit of a screened variant (exact_result(); NULL: not tested)
)

# test_opts(): the per-run settings of the 1-df corrections, the joint refit and the validity floor
# (bin/tractor_genesis_adapter.R builds them from its options; NULL = the plain score tests, as before)
#   spa          spa_prepare(...) or NULL            refit       list(type, time, event, strata, y, X) or NULL
#   refit_p      refit P_JOINT below this score p    firth_events  Firth when a tested background has fewer events
#   events       event / case indicator (carriers)                 (cases) among its minor-allele carriers
#   floor_mac, floor_events   TESTABLE_* = MAC >= floor_mac and expected events among the minor-allele
#                             carriers (carriers x events / N) >= floor_events
#   assoc_model  "tractor" (LA + per-ancestry doses) or "standard" (the total dose only)
#   total_only   TRUE: the total-dose test only, whatever assoc_model: the Tractor terms (BETA / SE / Z / P_<anc>,
#                P_JOINT, P_HET) are not tested and stay NA in the tractor layout (SURVIVAL_RELATEDNESS=spagrm, 2 Dec 2026:
#                SPAGRM tests one genotype per variant and has no published form for them)
#   (10 Dec 2026, the layered rule: exact_result() above)
#   exact        the exact-refit specification (list(type, ...): see EXACT_TYPES) or NULL (no refit)
#   exact_p      REFIT_SCREEN_P: a variant whose smallest calibrated p (P_TOTAL, P_<anc>, P_JOINT_ACAT, and P_JOINT when it
#                is the likelihood-ratio refit) is below it is refitted exactly; 0 = off
#   exact_ph     TRUE (survival traits): the table carries the proportional-hazards columns P_PH_<anc>, P_PH_TOTAL, P_PH_GLOBAL
test_opts <- function(spa = NULL, refit = NULL, refit_p = 1e-4, firth_events = 10, events = NULL,
                      floor_mac = 20, floor_events = 1, assoc_model = "tractor", total_only = FALSE,
                      exact = NULL, exact_p = 0, exact_ph = FALSE)
    list(spa = spa, refit = refit, refit_p = refit_p, firth_events = firth_events, events = events,
         floor_mac = floor_mac, floor_events = floor_events, assoc_model = assoc_model, total_only = total_only,
         exact = exact, exact_p = exact_p, exact_ph = exact_ph)

# testable_flag(mac, ev, opts): the validity-floor flag of one test (1 / 0; NA when the test did not run):
# MAC >= floor_mac and (survival / binary) expected events among the minor-allele carriers, carriers x
# events / N, >= floor_events. A flag only: no p-value depends on it.
testable_flag <- function(mac, ev, opts, ran = TRUE) {
    if (!ran || is.null(opts)) return(NA_integer_)
    exp_ev <- if (is.null(opts$events)) Inf else (attr(ev, "carriers") %||% NA_real_) * mean(opts$events == 1, na.rm = TRUE)
    as.integer(!is.na(mac) && mac >= opts$floor_mac && !is.na(exp_ev) && exp_ev >= opts$floor_events)
}

# se_from_p(beta, p, se_model): the standard error that agrees with the reported (corrected) p of a 1-df test
# (decision SP-4, 1 Dec 2026): SE_p = |BETA| / qnorm(1 - p / 2), as regenie reports for its corrected tests, computed as
# |BETA| / qnorm(p / 2, lower.tail = FALSE) so a small p keeps its precision. The saddlepoint changes p, not BETA / SE, so
# the meta-analyses (the pooled IVW file, MR-MEGA), which weight by 1 / SE^2, use this SE: a stratum whose corrected p is
# larger than its model p then weighs less. Where no p-consistent SE exists the model SE is kept: BETA = 0 (0 / z), p = 1
# (the corrected statistic exactly 0: the SE would be infinite, and the stratum would drop out of the pooled estimate
# instead of counting as a null effect) and p = 0 (below double precision, |z| > 37: the SE would be 0, an infinite
# weight). NA in, NA out.
se_from_p <- function(beta, p, se_model) {
    z <- stats::qnorm(p / 2, lower.tail = FALSE)
    se <- abs(beta) / z
    keep_model <- !is.na(beta) & !is.na(p) & (beta == 0 | p <= 0 | p >= 1 | !is.finite(se) | !(se > 0))
    se[keep_model] <- se_model[keep_model]
    se[is.na(beta) | is.na(p)] <- NA_real_
    se
}

# total_dose_test(G, null_ops): the 1-df score test of the total ALT dose G = sum of the ancestry doses,
# with the same null and the same ridge as the conditional test, so with one ancestry it is that
# test exactly (BETA_TOTAL = BETA_<anc>). No local-ancestry term: the standard single-effect GWAS
# test, one effect per variant and stratum (what MR-MEGA pools; CP-19).
total_dose_test <- function(G, null_ops) tryCatch({
    Gm <- matrix(G, ncol = 1)
    U <- as.numeric(crossprod(Gm, null_ops$PY))
    V <- as.matrix(null_ops$proj_crossprod(Gm)); V <- (V + t(V)) / 2
    Vi <- solve(V + diag(1e-8, 1))
    beta <- as.numeric(Vi %*% U); se <- sqrt(Vi[1, 1])
    list(beta = beta, se = se, p = 2 * pnorm(-abs(beta / se)), U = U, V = 1 / Vi[1, 1])
}, error = function(e) NA_TOTAL)

# ============================================================================
# Saddlepoint approximation (SPA) of the 1-df tests, the joint-test refit, ACAT, validity floor
# (docs/methods/SPA_CORRECTION.md, 30 Nov 2026)
# ============================================================================
# ONE method per reported p-value (no layering, no combination of corrections):
#   P_TOTAL, P_<anc>  the SPA hybrid of spa$method: its own normal approximation for |z| < spa$cutoff,
#                     the saddlepoint (Barndorff-Nielsen) beyond. P_TOTAL_NORMAL, P_<anc>_NORMAL: the
#                     model-based normal p of z = beta / se, kept as a diagnostic column only.
#   P_JOINT           DF_JOINT >= 2: the likelihood-ratio refit (ML or Firth) when P_JOINT_SCORE < refit_p
#                     and a refit is available, else the score test itself (P_JOINT_SCORE).
#                     DF_JOINT = 1: the SPA p of that one dose term (the same test).
#   P_JOINT_ACAT      Cauchy combination of the P_<anc>: a cross-check column, used by no decision or gate.
#   TESTABLE_*        flags against the validity floor (MAC; expected events among carriers): never change a p.
# Methods (spa$method):
#   retrospective  (Cox; SPAmix-local, Ma et al. 2025, PMID 41102819): the residuals R are fixed, each
#                  person's dose on background j is Binomial(hapcount_ij, q_j), q_j the background's ALT
#                  frequency. The statistic is this test's score U = sum_i R_i g_i with g = sum_j c_j Dose_j
#                  + (local-ancestry part, fixed); for the total dose c_j = 1 (the individual allele
#                  frequency sum_j h_ij q_j / 2 comes from local ancestry, not PCs: our extension). Our second
#                  extension: the distribution is taken GIVEN each background's observed allele count
#                  (cgf_binom_cond, a double saddlepoint), not with q_j plugged into the unconditional one.
#   empirical      (Cox; SPACox, Bi et al. 2020, PMID 32589924): the genotype is fixed, the residuals are
#                  i.i.d. from their empirical distribution (per Cox stratum); g projected on the covariates
#                  (OLS); variance sum g~^2 var(R).
#   bernoulli      (binary; fastSPA / SAIGE, PMIDs 28602423, 30104761): y_i ~ Bernoulli(mu_i) from the null,
#                  g projected on the covariates with weights mu(1 - mu); z = U / sqrt(V) with the model
#                  variance V (= the CGF's variance without a GRM; with one, SAIGE's rescaling).
#   none           the normal p (quantitative traits; or SPA switched off).
log1pexp <- function(a) ifelse(a > 0, a + log1p(exp(-a)), log1p(exp(a)))

# spa_root(q, K1, K2, tmax): t with K1(t) = q (K1 increasing): Newton inside a bracket, bisection when Newton
# leaves it. NA when no root within |t| <= tmax (q outside the range of K1: beyond the support of S).
spa_root <- function(q, K1, K2, tmax = 1e4, maxit = 200) {
    t <- 0; lo <- -Inf; hi <- Inf
    for (i in seq_len(maxit)) {
        f <- K1(t) - q
        if (!is.finite(f)) return(NA_real_)
        if (abs(f) <= 1e-10 * max(1, abs(q))) return(t)
        if (f > 0) hi <- t else lo <- t
        d <- K2(t)
        tn <- if (is.finite(d) && d > 0) t - f / d else NA_real_
        if (is.na(tn) || tn <= lo || tn >= hi) {
            tn <- if (is.finite(lo) && is.finite(hi)) (lo + hi) / 2 else
                  if (is.finite(hi)) (if (hi > 0) -1 else 2 * hi - 1) else (if (lo < 0) 1 else 2 * lo + 1)
        }
        if (abs(tn) > tmax) return(NA_real_)
        if (is.finite(lo) && is.finite(hi) && hi - lo < 1e-14 * max(1, abs(t))) return(t)
        t <- tn
    }
    NA_real_
}

# spa_tail(q, cgf, upper): P(S > q) (upper) or P(S < q), S centred with cumulant generating function
# cgf$K and derivatives K1, K2: Barndorff-Nielsen's formula Phi(w + log(v / w) / w). NA: no saddlepoint.
spa_tail <- function(q, cgf, upper) {
    zeta <- spa_root(q, cgf$K1, cgf$K2, tmax = cgf$tmax %||% 1e4)
    if (is.na(zeta)) return(NA_real_)
    w <- sign(zeta) * sqrt(max(0, 2 * (zeta * q - cgf$K(zeta))))
    # cgf$jac: the conditional (double) saddlepoint's extra factor |K''_tt(tau^)| / |K''_tt(0)| (cgf_binom_cond)
    v <- zeta * sqrt(max(0, cgf$K2(zeta) * (if (is.null(cgf$jac)) 1 else cgf$jac(zeta))))
    if (w == 0 || !(v / w > 0)) return(NA_real_)
    pnorm(w + log(v / w) / w, lower.tail = !upper)
}

# spa_two_sided(d, cgf): P(S >= |d|) + P(S <= -|d|). A tail whose saddlepoint does not exist because |d|
# is beyond the support of S (K1 at the limit does not reach it) counts 0; any other failure: NA.
spa_two_sided <- function(d, cgf) {
    d <- abs(d); tm <- cgf$tmax %||% 1e4
    one <- function(q, upper) {
        p <- spa_tail(q, cgf, upper)
        if (!is.na(p)) return(p)
        lim <- cgf$K1(if (upper) tm else -tm)
        if (is.finite(lim) && ((upper && lim < q) || (!upper && lim > q))) 0 else NA_real_
    }
    p <- one(d, TRUE) + one(-d, FALSE)
    if (is.na(p)) NA_real_ else max(p, .Machine$double.xmin)
}

# cgf_binom(a, h, q): S = sum_m a_m (X_m - h_m q_m), X_m ~ Binomial(h_m, q_m) independent. The retrospective
# CGF (X = a background's dose, h its hapcount) and the Bernoulli one (h = 1, q = mu, a = g~).
cgf_binom <- function(a, h, q) {
    keep <- h > 0 & a != 0 & q > 0 & q < 1
    a <- a[keep]; h <- h[keep]; q <- q[keep]; lq <- qlogis(q)
    list(K  = function(t) sum(h * (log1pexp(lq + a * t) - log1pexp(lq) - a * q * t)),
         K1 = function(t) sum(h * a * (plogis(lq + a * t) - q)),
         K2 = function(t) { p <- plogis(lq + a * t); sum(h * a^2 * p * (1 - p)) },
         var = sum(h * a^2 * q * (1 - q)),
         tmax = if (length(a)) 1e3 / max(abs(a)) else 1e4)
}

# cgf_binom_cond(a, h, q, grp): the same S, CONDITIONAL on each group's total T_g = sum_{m in g} X_m (the
# background's allele count; q_g = T_g / H_g is its estimate): Skovgaard's double saddlepoint, written as a 1-D
# saddlepoint on the profile CGF K~(z) = K(tau^(z), z) - tau^(z)'T - z E(S | T), tau^_g(z) solving
# sum_{m in g} h_m p_m = T_g, with K~'' = K_zz - sum_g K_tz^2 / K_tt and the factor prod_g K_tt(tau^) / K_tt(0) in v
# (spa_tail). Why: with q estimated from the same genotypes, the binomial model is the UNCONDITIONAL distribution
# (allele count random), whose tails are heavier than the distribution given the observed count: a test that
# plugs in q^ is conservative for rare variants (the simulations: O/E 0.2 - 0.6 at 1e-4 with 30 % events). Given
# T it is a saddlepoint approximation to the permutation distribution within each background.
cgf_binom_cond <- function(a, h, q, grp) {
    keep <- h > 0 & q > 0 & q < 1
    a <- a[keep]; h <- h[keep]; q <- q[keep]; grp <- match(grp[keep], unique(grp[keep]))
    G <- if (length(grp)) max(grp) else 0L; lq <- qlogis(q)
    ix <- split(seq_along(grp), grp)                                  # each group's terms, once
    gsum <- if (G == 1) function(v) sum(v) else function(v) vapply(ix, function(i) sum(v[i]), 0)
    Tg <- gsum(h * q); mu <- sum(h * a * q); k0tt <- gsum(h * q * (1 - q))
    memo <- new.env(); memo$z <- NULL
    parts <- function(z) {
        if (identical(memo$z, z)) return(memo$p)
        tau <- numeric(G)
        for (g in seq_len(G)) {
            hh <- h[ix[[g]]]; e <- lq[ix[[g]]] + a[ix[[g]]] * z
            tau[g] <- spa_root(0, function(t) sum(hh * plogis(e + t)) - Tg[g], function(t) { p <- plogis(e + t); sum(hh * p * (1 - p)) })
        }
        out <- if (anyNA(tau)) NULL else {
            e <- lq + tau[grp] + a * z; p <- plogis(e); w <- h * p * (1 - p)
            ktt <- gsum(w); ktz <- gsum(w * a)
            list(K = sum(h * (log1pexp(e) - log1pexp(lq))) - sum(tau * Tg) - z * mu, K1 = sum(h * a * p) - mu,
                 K2 = sum(w * a^2) - sum(ktz^2 / ktt), jac = prod(ktt / k0tt))
        }
        memo$z <- z; memo$p <- out; out
    }
    get <- function(name) function(z) { p <- parts(z); if (is.null(p)) NA_real_ else p[[name]] }
    list(K = get("K"), K1 = get("K1"), K2 = get("K2"), jac = get("jac"),
         var = if (G > 0) parts(0)$K2 else 0, mean = mu, tmax = if (length(a)) 1e3 / max(abs(a)) else 1e4)
}

# The empirical CGF of residuals r (SPACox): K0(t) = log mean exp(t r), tabulated once on a sinh-spaced grid
# (dense near 0) with K0' and K0'', and evaluated by cubic Hermite interpolation (K0 with K0', K0' with K0'');
# beyond the grid K0 continues linearly (its asymptote), K0' and K0'' are held.
cgf_emp_grid <- function(r, L = 4000, range = 100, s = 0.05) {
    tt <- s * sinh(seq(-asinh(range / s), asinh(range / s), length.out = L))
    K0 <- K1 <- K2 <- numeric(L)
    for (b in split(seq_len(L), ceiling(seq_len(L) / 500))) {
        A <- outer(tt[b], r); mx <- apply(A, 1, max); E <- exp(A - mx)
        s0 <- rowSums(E); s1 <- as.numeric(E %*% r); s2 <- as.numeric(E %*% (r * r))
        K0[b] <- mx + log(s0 / length(r)); K1[b] <- s1 / s0; K2[b] <- pmax(s2 / s0 - (s1 / s0)^2, 0)
    }
    list(t = tt, K0 = K0, K1 = K1, K2 = K2, var = mean(r^2) - mean(r)^2)
}
cgf_emp_eval <- function(gr, x) {
    L <- length(gr$t); xc <- pmin(pmax(x, gr$t[1]), gr$t[L])
    j <- findInterval(xc, gr$t, all.inside = TRUE)
    h <- gr$t[j + 1] - gr$t[j]; s <- (xc - gr$t[j]) / h
    h00 <- 2 * s^3 - 3 * s^2 + 1; h10 <- s^3 - 2 * s^2 + s; h01 <- -2 * s^3 + 3 * s^2; h11 <- s^3 - s^2
    k0 <- h00 * gr$K0[j] + h10 * h * gr$K1[j] + h01 * gr$K0[j + 1] + h11 * h * gr$K1[j + 1]
    k1 <- h00 * gr$K1[j] + h10 * h * gr$K2[j] + h01 * gr$K1[j + 1] + h11 * h * gr$K2[j + 1]
    k2 <- (1 - s) * gr$K2[j] + s * gr$K2[j + 1]
    out <- x != xc
    if (any(out)) k0[out] <- k0[out] + k1[out] * (x[out] - xc[out])
    list(k0 = k0, k1 = k1, k2 = k2)
}
# cgf_emp(gt, spa): S = sum_i gt_i R_i with R_i i.i.d. from its Cox stratum's empirical residual distribution
cgf_emp <- function(gt, spa) {
    parts <- lapply(seq_along(spa$groups), function(k) list(x = gt[spa$groups[[k]]], gr = spa$grids[[k]]))
    parts <- Filter(function(p) any(p$x != 0), parts)
    list(K  = function(t) sum(vapply(parts, function(p) sum(cgf_emp_eval(p$gr, p$x * t)$k0), 0)),
         K1 = function(t) sum(vapply(parts, function(p) sum(p$x * cgf_emp_eval(p$gr, p$x * t)$k1), 0)),
         K2 = function(t) sum(vapply(parts, function(p) sum(p$x^2 * cgf_emp_eval(p$gr, p$x * t)$k2), 0)),
         var = sum(vapply(parts, function(p) sum(p$x^2) * p$gr$var, 0)),
         tmax = 1e3 / max(abs(gt)))
}

# spa_prepare(method, resid, X, strata, mu, cutoff): the per-null part, built once (after the null is
# fitted or loaded). X: covariates (n x q, no intercept) or NULL; strata: Cox strata or NULL; mu: binary fitted.
spa_prepare <- function(method = c("retrospective", "empirical", "bernoulli", "none"), resid = NULL, X = NULL,
                        strata = NULL, mu = NULL, cutoff = 2) {
    method <- match.arg(method)
    spa <- list(method = method, cutoff = cutoff, R = resid)
    if (method %in% c("empirical", "bernoulli")) {
        n <- length(resid %||% mu)
        lev <- if (is.null(strata)) NULL else as.character(strata)
        Xt <- if (!is.null(lev) && length(unique(lev)) > 1) model.matrix(~ 0 + factor(lev)) else matrix(1, n, 1)
        if (!is.null(X)) Xt <- cbind(Xt, as.matrix(X))
        spa$Xt <- Xt
    }
    if (method == "empirical") {
        spa$groups <- if (is.null(strata)) list(seq_len(length(resid))) else unname(split(seq_along(resid), as.character(strata)))
        spa$grids <- lapply(spa$groups, function(idx) cgf_emp_grid(resid[idx]))
        spa$qr <- qr(spa$Xt)
    }
    if (method == "bernoulli") {
        spa$mu <- mu; sw <- sqrt(mu * (1 - mu))
        spa$qr <- qr(sw * spa$Xt); spa$sw <- sw
    }
    spa
}

# spa_p1(spa, U, V, g, cdose, dose, hap): one 1-df test.
#   U, V   its score and model variance (z = U / sqrt(V); p_normal = the model-based normal p)
#   g      its genotype vector, sum_j c_j Dose_j + the local-ancestry part (prospective methods)
#   cdose  its coefficients on the dose columns (named by ancestry); dose, hap: those columns' doses and
#          hapcounts (retrospective method)
# Value: list(p = the reported p (one method), p_normal, spa = TRUE when the saddlepoint gave p, failed).
spa_p1 <- function(spa, U, V, g = NULL, cdose = NULL, dose = NULL, hap = NULL) {
    z <- U / sqrt(V); p_normal <- 2 * pnorm(-abs(z))
    out <- list(p = p_normal, p_normal = p_normal, spa = FALSE, failed = FALSE)
    if (is.null(spa) || spa$method == "none" || !is.finite(z)) return(out)
    if (spa$method == "retrospective") {
        R <- spa$R; a <- h <- q <- grp <- numeric(0); dev <- 0
        for (j in names(cdose)) {
            hj <- as.numeric(hap[[j]]); xj <- as.numeric(dose[[j]]); nh <- sum(hj)
            if (nh <= 0) next
            qj <- sum(xj) / nh
            dev <- dev + cdose[[j]] * (sum(R * xj) - qj * sum(R * hj))
            on <- hj > 0
            a <- c(a, cdose[[j]] * R[on]); h <- c(h, hj[on]); q <- c(q, rep(qj, sum(on))); grp <- c(grp, rep(match(j, names(cdose)), sum(on)))
        }
        # given each background's allele count (E(S | T) = sum_j c_j q_j sum_i h_ij R_i: dev is S - E(S | T))
        cgf <- cgf_binom_cond(a, h, q, grp); dstat <- dev
    } else if (spa$method == "empirical") {
        gt <- as.numeric(qr.resid(spa$qr, as.numeric(g)))
        cgf <- cgf_emp(gt, spa); dstat <- U
    } else {                                                   # bernoulli: SAIGE-style, z from the model variance
        gt <- as.numeric(qr.resid(spa$qr, spa$sw * as.numeric(g))) / spa$sw
        cgf <- cgf_binom(gt, rep(1, length(gt)), spa$mu)
        dstat <- z * sqrt(cgf$var)
    }
    if (!(cgf$var > 0)) { out$failed <- TRUE; return(out) }
    zs <- dstat / sqrt(cgf$var)
    if (abs(zs) < spa$cutoff) { out$p <- 2 * pnorm(-abs(zs)); return(out) }
    ps <- spa_two_sided(dstat, cgf)
    if (is.na(ps)) { out$p <- 2 * pnorm(-abs(zs)); out$failed <- TRUE } else { out$p <- ps; out$spa <- TRUE }
    out
}

# acat(p): the Cauchy combination (ACAT; Liu & Xie 2020, Liu et al. 2019, PMID 30849328), equal weights.
# Every p is first truncated at 1 - 0.01 (Song et al. 2023, PMID 36658484): without it a single p of 1
# (or of 1 - 1e-15) adds about -1e14 to the statistic and turns any hit it is combined with into p = 1.
# The simulation study's ss_cauchy() uses the same rule. p < 1e-15 via the tail form; any p = 0 gives 0.
acat <- function(p) {
    p <- p[!is.na(p)]
    if (length(p) == 0) return(NA_real_)
    if (any(p == 0)) return(0)
    p <- pmin(p, 1 - 0.01)
    w <- 1 / length(p); small <- p < 1e-15
    T <- sum(w * tan((0.5 - p[!small]) * pi)) + sum(w / p[small] / pi)
    if (T > 1e15) (1 / T) / pi else pcauchy(T, lower.tail = FALSE)
}

# carrier_events(dose, hap, event): events (survival) or cases (binary) among the carriers of the MINOR allele
# on a background (dose, hap) or overall (hap = 2): minor = ALT when ALT <= haplotypes - ALT; attribute
# "carriers" = how many carry it. The observed count is reported (EV_CARRIER_*), but the validity floor
# uses the EXPECTED count, carriers x events / N: the observed one depends on the association itself
# (under the null a variant with many events among its carriers is the extreme one), so a floor on it
# would select on the outcome.
carrier_events <- function(dose, hap, event) {
    alt <- sum(dose); nh <- sum(hap)
    carrier <- if (alt <= nh - alt) dose > 0 else dose < hap
    structure(if (is.null(event)) NA_real_ else sum(event[carrier] == 1, na.rm = TRUE), carriers = sum(carrier))
}

# --- the joint-test refit: maximum likelihood (survival::coxph, glm) or Firth-penalized ---------------
# Firth's penalized likelihood l*(b) = l(b) + 1/2 log|I(b)|, for Cox (Heinze & Schemper 2001, PMID 11252585;
# Breslow ties, as the null) and logistic regression (Firth 1993; Heinze & Schemper 2002, PMID 12210625).
# Written here because coxphf / logistf are not in the environment; with firth = FALSE the same Newton code
# is the ordinary ML fit (tests/test_tractor_model.R checks it against coxph and glm, and the penalized
# score against the numerical gradient of l*). 'fixed' holds coefficients at 0 (the reduced model); the
# penalty is the FULL design's information in both models, as coxphf's / logistf's penalized LR test.
# Cox modified score: U*_r = U_r + 1/2 tr(I^-1 dI/db_r); dI/db_r summed over events is the third central
# moment of the risk set, E_w[(x - xbar)' I^-1 (x - xbar) (x_r - xbar_r)], from risk-set cumulative sums.
.cox_parts <- function(time, event, strata) {
    n <- length(time)
    groups <- if (is.null(strata)) list(seq_len(n)) else unname(split(seq_len(n), as.character(strata), drop = TRUE))
    lapply(groups, function(idx) {
        o <- idx[order(-time[idx], event[idx])]
        td <- time[o]
        list(o = o, last = ave(seq_along(td), td, FUN = max), ev = which(event[o] == 1))
    })
}
# loglik, score, information and (firth) the modified score of a Breslow Cox model at beta
.cox_eval <- function(beta, X, parts, firth) {
    p <- ncol(X); ll <- 0; U <- numeric(p); I <- matrix(0, p, p)
    eta <- as.numeric(X %*% beta); eta <- eta - max(eta); w <- exp(eta)
    cache <- vector("list", length(parts))
    for (g in seq_along(parts)) {
        pt <- parts[[g]]; if (length(pt$ev) == 0) next
        Xo <- X[pt$o, , drop = FALSE]; wo <- w[pt$o]; L <- pt$last[pt$ev]
        S0 <- cumsum(wo)[L]
        S1 <- apply(wo * Xo, 2, cumsum); if (!is.matrix(S1)) S1 <- matrix(S1, ncol = p); S1 <- S1[L, , drop = FALSE]
        xb <- S1 / S0
        ll <- ll + sum(eta[pt$o][pt$ev] - log(S0))
        U <- U + colSums(Xo[pt$ev, , drop = FALSE] - xb)
        # S2 for each pair (a, b): risk-set sums of w x_a x_b
        pairs <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
        S2 <- apply(pairs, 1, function(ab) cumsum(wo * Xo[, ab[1]] * Xo[, ab[2]])[L])
        if (!is.matrix(S2)) S2 <- matrix(S2, nrow = length(L))
        C <- array(0, c(length(L), p, p))       # per-event covariance
        for (k in seq_len(nrow(pairs))) {
            a <- pairs[k, 1]; b <- pairs[k, 2]
            v <- S2[, k] / S0 - xb[, a] * xb[, b]
            C[, a, b] <- v; C[, b, a] <- v
        }
        I <- I + apply(C, c(2, 3), sum)
        cache[[g]] <- list(Xo = Xo, wo = wo, L = L, S0 = S0, xb = xb, C = C)
    }
    out <- list(loglik = ll, score = U, info = (I + t(I)) / 2)
    if (firth) {
        A <- tryCatch(solve(out$info), error = function(e) ginv_sym(out$info))
        adj <- numeric(p)
        for (cc in cache) {
            if (is.null(cc)) next
            a_j <- rowSums((cc$Xo %*% A) * cc$Xo)                     # x_j' A x_j
            Sa <- cumsum(cc$wo * a_j)[cc$L]
            Sax <- apply(cc$wo * a_j * cc$Xo, 2, cumsum); if (!is.matrix(Sax)) Sax <- matrix(Sax, ncol = p); Sax <- Sax[cc$L, , drop = FALSE]
            B <- cc$xb %*% A                                          # b_k = A xbar_k (rows)
            bC <- t(vapply(seq_len(nrow(B)), function(k) as.numeric(B[k, ] %*% cc$C[k, , ]), numeric(p)))
            if (p == 1) bC <- matrix(bC, ncol = 1)
            T <- Sax / cc$S0 - cc$xb * (Sa / cc$S0) - 2 * bC
            adj <- adj + colSums(T)
        }
        out$score_pen <- out$score + 0.5 * adj
        ld <- determinant(out$info, logarithm = TRUE)
        out$loglik_pen <- out$loglik + 0.5 * as.numeric(ld$modulus)
    } else { out$score_pen <- out$score; out$loglik_pen <- out$loglik }
    out
}
ginv_sym <- function(M) { s <- svd(M); d <- ifelse(s$d > max(s$d) * 1e-10, 1 / s$d, 0); s$v %*% (d * t(s$u)) }

# Newton-Raphson with step halving on the (penalized) log-likelihood over the free coefficients
.newton <- function(evalf, p, fixed, maxit = 50, tol = 1e-6, max_step = 5) {
    beta <- numeric(p); free <- which(!fixed)
    cur <- evalf(beta); it <- 0; conv <- length(free) == 0
    while (!conv && it < maxit) {
        it <- it + 1
        Uf <- cur$score_pen[free]; If <- cur$info[free, free, drop = FALSE]
        step <- tryCatch(solve(If, Uf), error = function(e) ginv_sym(If) %*% Uf)
        mx <- max(abs(step)); if (mx > max_step) step <- step * max_step / mx
        for (h in 0:25) {
            b_new <- beta; b_new[free] <- beta[free] + step / 2^h
            nxt <- evalf(b_new)
            if (is.finite(nxt$loglik_pen) && nxt$loglik_pen >= cur$loglik_pen - 1e-10) break
        }
        conv <- max(abs(b_new - beta)) < tol || max(abs(nxt$score_pen[free])) < tol
        beta <- b_new; cur <- nxt
    }
    list(beta = beta, loglik = cur$loglik_pen, loglik_unpen = cur$loglik, converged = conv, iter = it, score = cur$score_pen)
}
cox_fit_firth <- function(time, event, X, strata = NULL, fixed = rep(FALSE, ncol(X)), firth = TRUE, ...) {
    X <- as.matrix(X); parts <- .cox_parts(time, event, strata)
    .newton(function(b) .cox_eval(b, X, parts, firth), ncol(X), fixed, ...)
}
.logit_eval <- function(beta, X, y, firth) {
    eta <- as.numeric(X %*% beta); mu <- plogis(eta); W <- mu * (1 - mu)
    I <- crossprod(X, W * X); I <- (I + t(I)) / 2
    ll <- sum(y * plogis(eta, log.p = TRUE) + (1 - y) * plogis(-eta, log.p = TRUE))
    out <- list(loglik = ll, score = as.numeric(crossprod(X, y - mu)), info = I)
    if (firth) {
        A <- tryCatch(solve(I), error = function(e) ginv_sym(I))
        h <- W * rowSums((X %*% A) * X)
        out$score_pen <- as.numeric(crossprod(X, y - mu + h * (0.5 - mu)))
        out$loglik_pen <- ll + 0.5 * as.numeric(determinant(I, logarithm = TRUE)$modulus)
    } else { out$score_pen <- out$score; out$loglik_pen <- ll }
    out
}
logit_fit_firth <- function(y, X, fixed = rep(FALSE, ncol(X)), firth = TRUE, ...) {
    X <- as.matrix(X); .newton(function(b) .logit_eval(b, X, y, firth), ncol(X), fixed, ...)
}

# .diverged(b, A, var_cols, limit): TRUE when a maximum-likelihood fit looks like it ran off to infinity (a separated
# fit), the rule of joint_refit() and the exact refit: a coefficient above 'limit' (15) in size. b holds one
# coefficient per column of A (no intercept). The rule is read where a size of 15 means something:
#   - the variant's own columns (var_cols: the doses and the local-ancestry counts, all on a 0-2 scale): the
#     coefficient as it is (a hazard or odds ratio of e^15 per allele is a divergence, not an effect);
#   - the covariates: the coefficient per standard deviation of the column (b x sd). A covariate on a raw scale, such
#     as a PC-AiR eigenvector (bin/genesis_pcair_pcrelate.R writes them unscaled, SD about 1 / sqrt(n)), has a large
#     coefficient for an ordinary effect: a hazard ratio of 1.65 per SD at n = 2000 is a coefficient of 22. Read raw,
#     that sent every refit to the slower Firth fit under the label "the ML fit failed or diverged" (review, 11 Dec
#     2026). Per SD, it is 0.5.
# The other checks (non-convergence, an NA coefficient, any warning) still apply to every term.
.diverged <- function(b, A, var_cols, limit = 15) {
    b <- as.numeric(b); A <- as.matrix(A)
    scale <- rep(1, length(b))
    cov_cols <- setdiff(seq_along(b), var_cols)
    if (length(cov_cols) > 0) scale[cov_cols] <- apply(A[, cov_cols, drop = FALSE], 2, stats::sd)
    any(abs(b * scale) > limit, na.rm = TRUE)
}

# joint_refit(rd, Z, G, firth): the likelihood-ratio test of the dose columns G (n x k), given the null's
# covariates and the local-ancestry columns Z: full = covariates + Z + G, reduced = covariates + Z (the
# H0 of P_JOINT). rd: list(type = "cox" | "binary", time, event, strata, y, X). With firth = FALSE: coxph /
# glm; when that fit fails, warns of an infinite coefficient, does not converge or diverges (.diverged: a
# dose or local-ancestry coefficient above 15 in size, or a covariate's above 15 per SD), the Firth fit is
# used instead (method firth_lrt (ML failed)). Value: list(p, stat, df, method).
joint_refit <- function(rd, Z, G, firth = FALSE) {
    G <- as.matrix(G); k <- ncol(G)
    A <- cbind(if (!is.null(rd$X)) as.matrix(rd$X), if (!is.null(Z) && ncol(as.matrix(Z)) > 0) as.matrix(Z), G)
    fixed <- c(rep(FALSE, ncol(A) - k), rep(TRUE, k))
    n_cov <- if (is.null(rd$X)) 0L else ncol(as.matrix(rd$X))
    var_cols <- seq.int(n_cov + 1L, ncol(A))          # the local-ancestry and dose columns: the variant's own terms
    firth_lr <- function(note) {
        if (rd$type == "cox") {
            f1 <- cox_fit_firth(rd$time, rd$event, A, rd$strata, firth = TRUE)
            f0 <- cox_fit_firth(rd$time, rd$event, A, rd$strata, fixed = fixed, firth = TRUE)
        } else {
            A1 <- cbind(1, A)
            f1 <- logit_fit_firth(rd$y, A1, firth = TRUE)
            f0 <- logit_fit_firth(rd$y, A1, fixed = c(FALSE, fixed), firth = TRUE)
        }
        if (!f1$converged || !f0$converged) return(list(p = NA_real_, stat = NA_real_, df = k, method = "firth_lrt (not converged)"))
        st <- max(0, 2 * (f1$loglik - f0$loglik))
        list(p = pchisq(st, k, lower.tail = FALSE), stat = st, df = k, method = note)
    }
    if (firth) return(firth_lr("firth_lrt"))
    ml <- tryCatch({
        w <- character()
        fit <- function(M) withCallingHandlers({
            if (rd$type == "cox") {
                if (is.null(rd$strata)) survival::coxph(survival::Surv(rd$time, rd$event) ~ M, ties = "breslow")
                else {
                    # strata(s), the bare name: coxph treats a term as strata only when it is written strata(); written
                    # survival::strata(s) it became factor covariates, so the refit was not stratified (fixed 1 Dec 2026)
                    s <- rd$strata; strata <- survival::strata
                    survival::coxph(survival::Surv(rd$time, rd$event) ~ M + strata(s), ties = "breslow")
                }
            } else stats::glm(rd$y ~ M, family = stats::binomial())
        }, warning = function(cond) { w <<- c(w, conditionMessage(cond)); invokeRestart("muffleWarning") })
        f1 <- fit(A); f0 <- fit(A[, !fixed, drop = FALSE])
        ll <- function(f) if (rd$type == "cox") f$loglik[length(f$loglik)] else as.numeric(stats::logLik(f))
        b1 <- stats::coef(f1); if (rd$type != "cox") b1 <- b1[-1]     # glm lists its intercept first: not a column of A
        bad <- length(w) > 0 || anyNA(b1) || .diverged(b1, A, var_cols) ||
               (rd$type == "binary" && (!f1$converged || !f0$converged))
        if (bad) NULL else { st <- max(0, 2 * (ll(f1) - ll(f0))); list(p = pchisq(st, k, lower.tail = FALSE), stat = st, df = k, method = "lrt") }
    }, error = function(e) NULL)
    if (is.null(ml)) firth_lr("firth_lrt (ML failed)") else ml
}

# ============================================================================
# The exact refit of the screened variants (the "layered" rule, 10 Dec 2026; docs/methods/SPA_CORRECTION.md section 12)
# ============================================================================
# Why: the score test's per-ancestry BETA (V^-1 U) is a one-step estimate. It is a good screen, but for a Cox or
# logistic model it is not the maximum-likelihood estimate: in the null simulations (tests/sim) it was 7-36 % too large
# at true effects, and its 95 % interval covered the truth only 44-93 % of the time; a real refit was unbiased.
# The rule, in three layers:
#   1. screen  every variant with the calibrated p-values: P_TOTAL and P_<anc> (saddlepoint) and P_JOINT_ACAT, and
#              P_JOINT when it is the likelihood-ratio refit (P_JOINT_METHOD lrt / firth_lrt: calibrated too; review of
#              11 Dec 2026: a hit on that P_JOINT alone, say opposite effects on two backgrounds, got no exact columns)
#   2. refit   the variants whose smallest of those is below REFIT_SCREEN_P (--refit_screen_p, default 1e-4; 0 = off),
#              with the real model of the trait (the null's covariates, Cox strata and time origin, plus the local-ancestry
#              terms and one dose per testable ancestry)
#   3. report  that fit's estimates in new columns (BETA_<anc>_EXACT, SE_<anc>_EXACT, P_<anc>_EXACT, the total-dose
#              fit's BETA_TOTAL_EXACT / SE_TOTAL_EXACT / P_TOTAL_EXACT, the joint likelihood-ratio test P_JOINT_LRT_EXACT, the
#              heterogeneity Wald test P_HET_EXACT, and for survival the proportional-hazards checks P_PH_<anc>,
#              P_PH_TOTAL, P_PH_GLOBAL); every column the screen wrote keeps its value and meaning.
#              P_<anc>_EXACT / P_TOTAL_EXACT: Wald from an ML fit; from a Firth fit the penalized likelihood-ratio test
#              of that one dose (11 Dec 2026; with 10 carriers who all had events the review found the Wald p at the
#              penalized estimate about 400 times too small, and on the unit tests' 9-carrier draw it was 5 times too
#              small; the direction is not fixed). SE_*_EXACT stays the information-based SE, so the 95 % interval
#              BETA +/- 1.96 SE is a Wald interval (at the penalized estimate on a Firth row).
# A variant that was not refitted has NA there, and REFIT_METHOD says why (not screened, the route has no refit, a fit
# failed); a refit that worked says which fit (ML, or Firth and why).
#
# exact_spec (the adapter builds it from the null; test_opts(exact = )): list(type, time, event, strata, y, X, K, ids, why)
#   type  "cox"      coxph, Breslow ties as the null (Firth-penalized when a tested background has fewer than
#                    firth_events events among its minor-allele carriers, or the ML fit fails)
#         "coxme"    the frailty route: coxme with the null's frailty on the GRM K (rows / columns named by ids)
#         "binary"   glm(binomial) (Firth as for Cox, counting cases)
#         "gaussian" lm (a linear model: here the one-step estimate already equals least squares; refitted for consistency)
#         "gls"      a linear mixed model with the GRM: the one-step estimate IS the generalised-least-squares estimate
#                    given the variance components of the null, so the screen's numbers are copied, not refitted
#         "none"     screened, but this route has no refit: 'why' says so (e.g. a logistic mixed model with the GRM)
#         "off"      no screen at all: 'why' says so (e.g. SURVIVAL_RELATEDNESS=spagrm)
EXACT_TYPES <- c("cox", "coxme", "binary", "gaussian", "gls", "none", "off")

# a fit's estimate, its covariance, Wald p, and whether it worked: the common shape every fitter below returns
.wald <- function(beta, V) {
    se <- sqrt(pmax(diag(as.matrix(V)), 0))
    list(beta = beta, V = as.matrix(V), se = se, p = 2 * stats::pnorm(-abs(beta / se)))
}
# run expr, keep its warnings (never printed and lost): list(value, warnings)
.with_warnings <- function(expr) {
    w <- character()
    val <- withCallingHandlers(expr, warning = function(cond) { w <<- c(w, conditionMessage(cond)); invokeRestart("muffleWarning") })
    list(value = val, warnings = unique(w))
}
# a data frame of the design with safe column names v1..vp (covariate names can hold any character)
.design_df <- function(A) { d <- as.data.frame(unname(as.matrix(A))); names(d) <- paste0("v", seq_len(ncol(A))); d }
# .clean_text(x): a free-text cell (REFIT_METHOD) made safe for every tab-separated reader. R's read.table, which the
# Nextflow plot modules use, treats ' and " as quote marks by default: one unmatched apostrophe in a cell made it read
# every later row as part of that cell (review, 11 Dec 2026: 501 of 1000 rows came back, with only a warning). '#' starts
# a comment for read.table, and a tab or a line break would split the row. Pasted R warning and error text can hold any
# of these, so they are removed (quotes, '#') or turned into a space (tabs, line breaks) where the column is assembled.
.clean_text <- function(x) gsub("[[:space:]]+", " ", gsub("['\"#]", "", x))

# What every fitter below returns (a refit that worked): beta, V, se, p (one entry per column of the design A, from
# .wald, with p replaced as said), ok = TRUE, firth (TRUE / FALSE), how (NULL, or why the ML fit was set aside, or the
# coxme label), notes (what to say in REFIT_METHOD: a warning of the reduced model, a per-dose fit that did not
# converge), warned (TRUE when the fit was kept with such a note, or coxme warned: counted as n_exact_warned), lr (the
# likelihood-ratio statistic of the dose columns, NA when need_lr = FALSE), p_lr (lm only: the exact F-test p), ph.
# A refit that did not work: list(ok = FALSE, how = why).
#
# need_lr: fit the reduced model (the dose columns at 0) for P_JOINT_LRT_EXACT. The Tractor fit needs it; the
# total-dose fit does not (its reduced model is the covariates only, and only its own BETA / SE / p are reported), so it
# is skipped there (11 Dec 2026: four Cox or coxme fits per screened variant became three).
# var_cols: the variant's own columns of A (local ancestry and doses, or the total dose): where .diverged() reads the
# coefficients as they are; the covariates are read per SD.

# .exact_cox(spec, A, dose, firth, ph, var_cols, need_lr): one Cox fit of the design A (n x p; the columns 'dose' are the
# tested terms), with the null's strata and Breslow ties. ML (coxph) unless firth; an ML fit that warns, does not
# converge or diverges (.diverged) is redone with Firth's penalty (the joint_refit() rule). When ph, survival::cox.zph on
# the full fit. On a Firth fit each dose's p is the penalized likelihood-ratio test: the model refitted with that one
# dose held at 0 (the other terms free; the penalty from the full design, as coxphf does), compared with the full fit.
.exact_cox <- function(spec, A, dose, firth, ph = TRUE, var_cols = dose, need_lr = TRUE) {
    d <- .design_df(A); vn <- names(d)
    d$time <- spec$time; d$event <- spec$event
    if (!is.null(spec$strata)) d$s <- spec$strata
    env <- new.env(); env$Surv <- survival::Surv; env$strata <- survival::strata   # strata() written bare: coxph's special
    form <- function(cols) stats::as.formula(paste("Surv(time, event) ~", paste(cols, collapse = " + "),
                                                   if (!is.null(spec$strata)) "+ strata(s)"), env = env)
    how <- NULL; notes <- character(); fit <- NULL; lr <- NA_real_
    if (!firth) {
        ff <- tryCatch(.with_warnings(survival::coxph(form(vn), data = d, ties = "breslow")), error = function(e) list(value = NULL, warnings = conditionMessage(e)))
        f <- ff$value
        bad <- is.null(f) || length(ff$warnings) > 0 || anyNA(stats::coef(f)) || .diverged(stats::coef(f), A, var_cols) ||
               (f$iter %||% 0) >= survival::coxph.control()$iter.max
        if (bad) { how <- paste0("the ML fit ", if (length(ff$warnings)) paste0("warned (", ff$warnings[1], ")") else "failed or diverged"); firth <- TRUE }
        else {
            fit <- f; w <- .wald(stats::coef(f), f$var)
            if (need_lr) {
                ll0 <- f$loglik[1]                                    # every column a dose: the reduced model is beta = 0
                if (length(dose) < ncol(A)) {
                    # the reduced model (doses at 0), its warnings kept: they bear on P_JOINT_LRT_EXACT
                    r0 <- .with_warnings(survival::coxph(form(vn[-dose]), data = d, ties = "breslow"))
                    if (length(r0$warnings)) notes <- c(notes, paste0("the reduced model warned (", r0$warnings[1], ")"))
                    ll0 <- r0$value$loglik[2]
                }
                lr <- max(0, 2 * (f$loglik[2] - ll0))
            }
        }
    }
    if (firth) {
        parts <- .cox_parts(spec$time, spec$event, spec$strata)
        f1 <- cox_fit_firth(spec$time, spec$event, A, spec$strata, firth = TRUE)
        if (!f1$converged) return(list(ok = FALSE, how = paste0("Firth", if (!is.null(how)) paste0(" (", how, ")"), ", not converged")))
        # the penalized log-likelihood with the columns 'cols' held at 0 (NA when that fit does not converge)
        held <- function(cols) {
            f0 <- cox_fit_firth(spec$time, spec$event, A, spec$strata, fixed = seq_len(ncol(A)) %in% cols, firth = TRUE)
            if (isTRUE(f0$converged)) f0$loglik else NA_real_
        }
        ll0_each <- vapply(dose, held, 0)                         # one dose at 0 at a time: its penalized LR test
        I <- .cox_eval(f1$beta, as.matrix(A), parts, firth = FALSE)$info
        w <- .wald(f1$beta, tryCatch(solve(I), error = function(e) ginv_sym(I)))
        w$p[dose] <- stats::pchisq(pmax(0, 2 * (f1$loglik - ll0_each)), 1, lower.tail = FALSE)
        if (anyNA(ll0_each)) notes <- c(notes, sprintf("%d of %d one-dose penalized fits did not converge: that P_EXACT is NA", sum(is.na(ll0_each)), length(dose)))
        if (need_lr) {
            ll0 <- if (length(dose) == 1) ll0_each else held(dose)
            if (is.na(ll0)) return(list(ok = FALSE, how = paste0("Firth", if (!is.null(how)) paste0(" (", how, ")"), ": the reduced model did not converge")))
            lr <- max(0, 2 * (f1$loglik - ll0))
        }
        # cox.zph needs a coxph object: the same model held at the Firth estimate (no iterations)
        if (ph) fit <- tryCatch(survival::coxph(form(vn), data = d, ties = "breslow", init = f1$beta,
                                                control = survival::coxph.control(iter.max = 0)), error = function(e) NULL)
    }
    out <- c(w, list(ok = TRUE, firth = firth, how = how, notes = notes, warned = length(notes) > 0, lr = lr, ph = NULL))
    if (ph) {
        z <- tryCatch(survival::cox.zph(fit)$table, error = function(e) structure(conditionMessage(e), class = "zph_error"))
        out$ph <- if (inherits(z, "zph_error") || is.null(fit)) list(p = rep(NA_real_, length(dose)), global = NA_real_,
                                                                     note = paste("cox.zph failed:", if (is.null(fit)) "no fit" else z))
                  else list(p = unname(z[vn[dose], "p"]), global = unname(z["GLOBAL", "p"]), note = NULL)
    }
    out
}

# .exact_logit(spec, A, dose, firth, var_cols, need_lr): glm(binomial) of y on the design A (an intercept added), Firth
# as in .exact_cox (logistf's penalized likelihood-ratio p for each dose on a Firth fit)
.exact_logit <- function(spec, A, dose, firth, var_cols = dose, need_lr = TRUE) {
    A1 <- cbind(1, as.matrix(A)); how <- NULL; notes <- character(); lr <- NA_real_
    if (!firth) {
        ff <- tryCatch(.with_warnings(stats::glm(spec$y ~ A1 - 1, family = stats::binomial())), error = function(e) list(value = NULL, warnings = conditionMessage(e)))
        f <- ff$value
        bad <- is.null(f) || length(ff$warnings) > 0 || !isTRUE(f$converged) || anyNA(stats::coef(f)) ||
               .diverged(stats::coef(f)[-1], A, var_cols)
        if (bad) { how <- paste0("the ML fit ", if (length(ff$warnings)) paste0("warned (", ff$warnings[1], ")") else "failed or diverged"); firth <- TRUE }
        else {
            w <- .wald(stats::coef(f)[-1], stats::vcov(f)[-1, -1, drop = FALSE])
            if (need_lr) {
                r0 <- .with_warnings(stats::glm(spec$y ~ A1[, -(dose + 1), drop = FALSE] - 1, family = stats::binomial()))
                if (length(r0$warnings)) notes <- c(notes, paste0("the reduced model warned (", r0$warnings[1], ")"))
                if (!isTRUE(r0$value$converged)) notes <- c(notes, "the reduced model did not converge")
                lr <- max(0, 2 * (as.numeric(stats::logLik(f)) - as.numeric(stats::logLik(r0$value))))
            }
            return(c(w, list(ok = TRUE, firth = FALSE, how = how, notes = notes, warned = length(notes) > 0, lr = lr)))
        }
    }
    f1 <- logit_fit_firth(spec$y, A1, firth = TRUE)
    if (!f1$converged) return(list(ok = FALSE, how = paste0("Firth", if (!is.null(how)) paste0(" (", how, ")"), ", not converged")))
    held <- function(cols) {                     # cols index A; A1 has the intercept first
        f0 <- logit_fit_firth(spec$y, A1, fixed = seq_len(ncol(A1)) %in% (cols + 1), firth = TRUE)
        if (isTRUE(f0$converged)) f0$loglik else NA_real_
    }
    ll0_each <- vapply(dose, held, 0)
    I <- .logit_eval(f1$beta, A1, spec$y, firth = FALSE)$info
    V <- tryCatch(solve(I), error = function(e) ginv_sym(I))
    w <- .wald(f1$beta[-1], V[-1, -1, drop = FALSE])
    w$p[dose] <- stats::pchisq(pmax(0, 2 * (f1$loglik - ll0_each)), 1, lower.tail = FALSE)
    if (anyNA(ll0_each)) notes <- c(notes, sprintf("%d of %d one-dose penalized fits did not converge: that P_EXACT is NA", sum(is.na(ll0_each)), length(dose)))
    if (need_lr) {
        ll0 <- if (length(dose) == 1) ll0_each else held(dose)
        if (is.na(ll0)) return(list(ok = FALSE, how = paste0("Firth", if (!is.null(how)) paste0(" (", how, ")"), ": the reduced model did not converge")))
        lr <- max(0, 2 * (f1$loglik - ll0))
    }
    c(w, list(ok = TRUE, firth = TRUE, how = how, notes = notes, warned = length(notes) > 0, lr = lr))
}

# .exact_lm(spec, A, dose, need_lr): least squares of y on the design A (an intercept added). P_JOINT_LRT_EXACT on this
# route is the F test of the dose columns (anova of the reduced against the full model): for a linear model with an
# unknown residual variance it is the exact form of the likelihood-ratio test (the chi-square of the LR statistic is
# its large-sample version; the two differ on a small stratum only)
.exact_lm <- function(spec, A, dose, need_lr = TRUE) {
    A1 <- cbind(1, as.matrix(A))
    f <- stats::lm(spec$y ~ A1 - 1)
    if (anyNA(stats::coef(f))) return(list(ok = FALSE, how = "least squares: a coefficient not estimable (collinear design)"))
    w <- .wald(stats::coef(f)[-1], stats::vcov(f)[-1, -1, drop = FALSE])
    w$p <- 2 * stats::pt(-abs(w$beta / w$se), df = f$df.residual)      # lm's own t-test
    lr <- NA_real_; p_lr <- NA_real_
    if (need_lr) {
        f0 <- stats::lm(spec$y ~ A1[, -(dose + 1), drop = FALSE] - 1)
        lr <- max(0, 2 * (as.numeric(stats::logLik(f)) - as.numeric(stats::logLik(f0))))
        p_lr <- stats::anova(f0, f)[["Pr(>F)"]][2]
    }
    c(w, list(ok = TRUE, firth = FALSE, how = "least squares", notes = character(), warned = FALSE, lr = lr, p_lr = p_lr))
}

# .exact_coxme(spec, A, dose, need_lr): the frailty route. coxme with the null's frailty on the GRM (spec$K, as given,
# Breslow ties, the null's strata), fitted again with the variant's terms: the frailty variance is re-estimated with them.
# The likelihood-ratio test uses coxme's integrated log-likelihood. No Firth penalty exists for coxme, and cox.zph is not
# defined for a coxme fit, so P_PH_* stay NA on this route (REFIT_METHOD says so). A fit that warns (for example a
# frailty variance that did not converge) is kept, its first warning in REFIT_METHOD, and counted (n_exact_warned in
# run_counts.tsv). spec$fitter (tests only) replaces coxme::coxme with a function of the same arguments.
.exact_coxme <- function(spec, A, dose, need_lr = TRUE) {
    fitter <- spec$fitter %||% (if (requireNamespace("coxme", quietly = TRUE)) function(formula, data, ...) coxme::coxme(formula, data = data, ...) else NULL)
    if (is.null(fitter)) return(list(ok = FALSE, how = "coxme is not installed in this R environment"))
    d <- .design_df(A); vn <- names(d)
    d$time <- spec$time; d$event <- spec$event; d$sample_id <- as.character(spec$ids)
    if (!is.null(spec$strata)) d$s <- spec$strata
    env <- new.env(); env$Surv <- survival::Surv; env$strata <- survival::strata
    form <- function(cols) stats::as.formula(paste("Surv(time, event) ~", paste(cols, collapse = " + "),
                                                   if (!is.null(spec$strata)) "+ strata(s)", "+ (1 | sample_id)"), env = env)
    varlist <- if (is.null(spec$fitter)) coxme::coxmeMlist(list(spec$K), rescale = FALSE) else list(spec$K)
    one <- function(cols) .with_warnings(fitter(form(cols), data = d, ties = "breslow", varlist = varlist))
    parts <- function(f) {
        b <- tryCatch(coxme::fixef(f), error = function(e) f$coefficients)
        V <- tryCatch(as.matrix(stats::vcov(f)), error = function(e) NULL)
        ll <- f$loglik; ll <- if (!is.null(names(ll)) && "Integrated" %in% names(ll)) ll[["Integrated"]] else ll[2]
        list(b = as.numeric(b), V = V, ll = as.numeric(ll))
    }
    r1 <- tryCatch(one(vn), error = function(e) e)
    if (inherits(r1, "error")) return(list(ok = FALSE, how = paste("coxme failed:", conditionMessage(r1))))
    p1 <- parts(r1$value)
    if (is.null(p1$V) || length(p1$b) != ncol(A)) return(list(ok = FALSE, how = "coxme: no fixed-effect covariance"))
    w <- r1$warnings; lr <- NA_real_
    if (need_lr) {
        r0 <- tryCatch(one(vn[-dose]), error = function(e) e)
        if (inherits(r0, "error")) return(list(ok = FALSE, how = paste("coxme (reduced model) failed:", conditionMessage(r0))))
        lr <- max(0, 2 * (p1$ll - parts(r0$value)$ll)); w <- unique(c(w, r0$warnings))
    }
    c(.wald(p1$b, p1$V), list(ok = TRUE, firth = FALSE, how = paste0("coxme frailty on the GRM", if (length(w)) paste0(" (warned: ", w[1], ")") else ""),
                              notes = character(), warned = length(w) > 0, lr = lr, ph = NULL))
}

# exact_refit(spec, X_Z, X_G, G, ev_min, ev_total, firth_events, ph): the exact fits of one screened variant.
#   X_Z  the local-ancestry columns the score test kept (NULL: none); X_G the dose columns of the testable ancestries
#   G    the total dose (NULL: the Tractor fit only)        ev_min / ev_total  events (cases) among the minor-allele
#   carriers: the fewest over the tested backgrounds / of the total dose (Firth below firth_events)
# Value: list(tractor = fit of covariates + X_Z + X_G (NULL when X_G is NULL), total = fit of covariates + G); each fit
# carries 'label', the words REFIT_METHOD gives it
exact_refit <- function(spec, X_Z, X_G, G, ev_min, ev_total, firth_events, ph = TRUE) {
    X <- if (!is.null(spec$X)) as.matrix(spec$X)
    n_cov <- if (is.null(X)) 0L else ncol(X)
    few <- function(ev) !is.na(ev) && ev < firth_events
    fit_one <- function(A, dose, ev, need_lr) {
        var_cols <- seq.int(n_cov + 1L, ncol(A))         # the variant's own columns: local ancestry and doses (or the total dose)
        switch(spec$type,
            cox    = .exact_cox(spec, A, dose, firth = few(ev), ph = ph, var_cols = var_cols, need_lr = need_lr),
            binary = .exact_logit(spec, A, dose, firth = few(ev), var_cols = var_cols, need_lr = need_lr),
            gaussian = .exact_lm(spec, A, dose, need_lr = need_lr),
            coxme  = .exact_coxme(spec, A, dose, need_lr = need_lr),
            stop("exact_refit: unknown type ", spec$type))
    }
    label <- function(f, ev) {
        base <- switch(spec$type, cox = "coxph", binary = "glm", gaussian = "lm", coxme = "coxme")
        if (!isTRUE(f$ok)) return(paste0(base, " FAILED: ", f$how))
        s <- if (spec$type == "coxme") f$how else base
        if (isTRUE(f$firth))
            s <- paste0(base, " Firth (", if (few(ev)) sprintf("%s carrier %s < %d", format(ev), if (spec$type == "cox") "events" else "cases", firth_events)
                                          else f$how, "), p by penalized likelihood ratio")
        if (length(f$notes)) s <- paste0(s, " [", paste(f$notes, collapse = "; "), "]")
        s
    }
    out <- list(tractor = NULL, total = NULL)
    if (!is.null(X_G)) {
        A <- cbind(X, X_Z, X_G); dose <- (ncol(A) - ncol(X_G) + 1):ncol(A)
        f <- tryCatch(fit_one(A, dose, ev_min, need_lr = TRUE), error = function(e) list(ok = FALSE, how = conditionMessage(e)))
        if (isTRUE(f$ok)) { f$beta <- f$beta[dose]; f$se <- f$se[dose]; f$p <- f$p[dose]; f$V <- f$V[dose, dose, drop = FALSE] }
        f$label <- label(f, ev_min); out$tractor <- f
    }
    if (!is.null(G)) {
        A <- cbind(X, G); dose <- ncol(A)
        f <- tryCatch(fit_one(A, dose, ev_total, need_lr = FALSE), error = function(e) list(ok = FALSE, how = conditionMessage(e)))
        if (isTRUE(f$ok)) { f$beta <- f$beta[dose]; f$se <- f$se[dose]; f$p <- f$p[dose] }
        f$label <- label(f, ev_total); out$total <- f
    }
    out
}

# exact_result(...): the exact columns' values for one variant, from the screen's p-values and (when screened) the fits.
#   testable   the ancestries whose dose was tested; X_Z, X_G, G as exact_refit; p_screen the calibrated p-values the screen
#   uses (P_TOTAL, P_<anc>, P_JOINT_ACAT, and P_JOINT when it is the likelihood-ratio refit), named in words by
#   screen_set; onestep (route "gls"): the screen's own beta / se / p / joint / het / total
# Value: list(beta, se, p (named by ancestry), total (beta, se, p), p_joint, p_het, ph (named), ph_total, ph_global,
#   n_ev, method, refitted (TRUE / FALSE), failed (TRUE / FALSE), warned (TRUE / FALSE))
exact_result <- function(opts, ancestries, testable, X_Z, X_G, G, ev_min, ev_total, p_screen, onestep = NULL,
                         screen_set = "P_TOTAL, P_<anc>, P_JOINT_ACAT") {
    na_anc <- setNames(rep(NA_real_, length(ancestries)), ancestries)
    out <- list(beta = na_anc, se = na_anc, p = na_anc, total = list(beta = NA_real_, se = NA_real_, p = NA_real_),
                p_joint = NA_real_, p_het = NA_real_, ph = na_anc, ph_total = NA_real_, ph_global = NA_real_,
                n_ev = if (is.null(ev_min)) NA_real_ else as.numeric(ev_min), method = NA_character_, refitted = FALSE, failed = FALSE,
                warned = FALSE)
    spec <- opts$exact; thr <- opts$exact_p %||% 0
    if (thr <= 0) { out$method <- "off (REFIT_SCREEN_P = 0)"; return(out) }
    if (is.null(spec)) { out$method <- "off (no exact-refit specification for this null)"; return(out) }
    if (spec$type == "off") { out$method <- paste0("off: ", spec$why); return(out) }
    p_min <- suppressWarnings(min(p_screen, na.rm = TRUE))
    if (!is.finite(p_min)) { out$method <- "not screened: no calibrated p-value"; return(out) }
    if (p_min >= thr) {
        out$method <- sprintf("not screened (%s %s >= %s)", if (grepl(",", screen_set)) paste("smallest of", screen_set) else screen_set,
                              format(signif(p_min, 3)), format(thr))
        return(out)
    }
    scr <- sprintf("screened (smallest p %s < %s)", format(signif(p_min, 3)), format(thr))
    if (spec$type == "none") { out$method <- paste0(scr, "; not refitted: ", spec$why); return(out) }
    if (spec$type == "gls") {
        # a linear mixed model with the GRM: the one-step estimate is already the GLS estimate (the variance components
        # of the null), its joint score test the likelihood-ratio test, so the screen's numbers are the exact ones
        if (!is.null(onestep$beta)) { out$beta[names(onestep$beta)] <- onestep$beta; out$se[names(onestep$se)] <- onestep$se; out$p[names(onestep$p)] <- onestep$p }
        out$total <- onestep$total %||% out$total; out$p_joint <- onestep$p_joint %||% NA_real_; out$p_het <- onestep$p_het %||% NA_real_
        out$method <- paste0(scr, "; gls: the one-step estimate (GLS given the variance components of the null; a linear model, nothing to refit)")
        out$refitted <- TRUE; return(out)
    }
    ph <- spec$type == "cox"
    fits <- exact_refit(spec, X_Z, X_G, G, ev_min, ev_total, opts$firth_events %||% 10, ph = ph)
    tr <- fits$tractor; tt <- fits$total
    if (!is.null(tr) && isTRUE(tr$ok)) {
        out$beta[testable] <- tr$beta; out$se[testable] <- tr$se; out$p[testable] <- tr$p
        # the joint test of the dose terms: lm's F test where the fitter gives one, else the chi-square of the LR statistic
        out$p_joint <- if (!is.null(tr$p_lr)) tr$p_lr else stats::pchisq(tr$lr, length(testable), lower.tail = FALSE)
        k <- length(testable)
        if (k >= 2) {
            C <- cbind(-1, diag(k - 1)); Cb <- C %*% tr$beta
            Q <- tryCatch(as.numeric(t(Cb) %*% solve(C %*% tr$V %*% t(C)) %*% Cb), error = function(e) NA_real_)
            out$p_het <- stats::pchisq(Q, k - 1, lower.tail = FALSE)
        }
        if (ph && !is.null(tr$ph)) { out$ph[testable] <- tr$ph$p; out$ph_global <- tr$ph$global }
    }
    if (!is.null(tt) && isTRUE(tt$ok)) {
        out$total <- list(beta = tt$beta, se = tt$se, p = tt$p)
        if (ph && !is.null(tt$ph)) out$ph_total <- tt$ph$p
    }
    notes <- c(if (!is.null(tr)) paste0("tractor: ", tr$label), if (!is.null(tt)) paste0("total: ", tt$label),
               if (ph && !is.null(tr$ph$note)) paste0("PH: ", tr$ph$note),
               if (spec$type == "coxme") "P_PH_* not computed (cox.zph is not defined for a coxme fit)")
    out$method <- paste0(scr, "; ", paste(notes, collapse = "; "))
    out$refitted <- TRUE
    out$failed <- (!is.null(tr) && !isTRUE(tr$ok)) || (!is.null(tt) && !isTRUE(tt$ok))
    out$warned <- isTRUE(tr$warned) || isTRUE(tt$warned)
    out
}

# Conditional score test (identical for binary / quantitative / survival):
#   D = [LA_1..LA_{k-1} | Dose_1..Dose_k]
#   U = D' P y ,  M = D' P D      (P, Py supplied by null_ops)
#   Dose block conditioned on the LA block (Schur complement):
#     U_c = U_G - M_GZ M_ZZ^-1 U_Z ,   V_c = M_GG - M_GZ M_ZZ^-1 M_ZG
#   Joint (k-df):    U_c' V_c^-1 U_c  ~ chi2_k       (H0: all dose effects 0)
#   Per-ancestry:    beta = V_c^-1 U_c (one-step estimate), se = sqrt(diag V_c^-1)
#   Heterogeneity:   contrasts C beta (beta_j - beta_1),  Q = (Cb)'(C V_c^-1 C')^-1 (Cb) ~ chi2_{k-1}
#                    - uses the full covariance, so correlated dose terms are handled
# MAC gate (CP-17): the variant is tested only if its stratum-wide minor allele count reaches
# mac_min; within it, an ancestry's dose term only if that background's minor allele count does
# (and the dose varies).
test_variant_tractor <- function(
    la_vec,      # named list: LA counts per non-reference ancestry
    dose_vec,    # named list: dosages per ancestry (all k)
    hap_vec,     # named list: hapcounts per ancestry (all k), for the per-background MAC
    null_ops,    # list(PY, proj_crossprod) from the null model
    ancestries,  # all ancestry names
    ref_anc,     # reference ancestry
    mac_min = 10,
    opts = NULL  # test_opts(): SPA, joint refit, validity floor, association model (NULL: plain score tests)
) {
    n <- length(dose_vec[[1]])
    non_ref <- setdiff(ancestries, ref_anc)
    n_dose <- length(ancestries)

    # Build design: LA terms then Dose terms; mean-impute sporadic missingness
    D <- matrix(0, nrow = n, ncol = length(non_ref) + n_dose)
    la_names <- if (length(non_ref) > 0) paste0("LA_", non_ref) else character(0)   # none with one ancestry
    colnames(D) <- c(la_names, paste0("Dose_", ancestries))
    for (anc in non_ref)    D[, paste0("LA_", anc)]   <- as.numeric(la_vec[[anc]])
    for (anc in ancestries) D[, paste0("Dose_", anc)] <- as.numeric(dose_vec[[anc]])
    n_missing <- sum(!complete.cases(D))
    if (n_missing > 0) {
        for (j in seq_len(ncol(D))) { miss <- is.na(D[, j]); if (any(miss)) D[miss, j] <- mean(D[, j], na.rm = TRUE) }
    }

    # Minor allele counts: per background, and over the whole stratum
    alt <- vapply(ancestries, function(a) sum(D[, paste0("Dose_", a)]), 0)
    n_hap <- vapply(ancestries, function(a) sum(as.numeric(hap_vec[[a]]), na.rm = TRUE), 0)
    mac <- setNames(mac_minor(alt, n_hap), ancestries)
    mac_stratum <- mac_minor(sum(alt), 2 * n)
    # ALT allele frequency in the stratum and on each background (NA where it has no haplotypes)
    eaf <- c(list(stratum = sum(alt) / (2 * n)), as.list(setNames(ifelse(n_hap > 0, alt / n_hap, NA_real_), ancestries)))
    if (mac_stratum < mac_min) return(empty_result(ancestries, n_dose, mac, mac_stratum, "mac", eaf = eaf, n_eff = n - n_missing))
    # the total-dose test: whenever the variant passes the stratum-wide gate and varies
    G <- rowSums(D[, paste0("Dose_", ancestries), drop = FALSE])
    total <- if (var(G) > 1e-10) total_dose_test(G, null_ops) else NA_TOTAL
    dose_cols <- lapply(setNames(ancestries, ancestries), function(a) D[, paste0("Dose_", a)])
    hap_cols  <- lapply(setNames(ancestries, ancestries), function(a) { h <- as.numeric(hap_vec[[a]]); h[is.na(h)] <- 0; h })
    if (!is.na(total$p)) {
        # 1-df correction of the total-dose test (c_j = 1 on every background, no local-ancestry term)
        s1 <- spa_p1(opts$spa, total$U, total$V, g = G, cdose = setNames(rep(1, n_dose), ancestries), dose = dose_cols, hap = hap_cols)
        total$p_normal <- s1$p_normal; total$p <- s1$p; total$spa <- s1$spa; total$spa_failed <- s1$failed
        total$ev <- carrier_events(G, rep(2, n), opts$events)
        total$testable <- testable_flag(mac_stratum, total$ev, opts)
    }
    # the standard GWAS: the total dose only, no local-ancestry term; total_only (SURVIVAL_RELATEDNESS=spagrm): the same
    # test, the Tractor terms left NA in the tractor layout
    # the exact refit of a screened variant (10 Dec 2026, the layered rule; exact_result()): never stops the variant's test,
    # a failure is said in REFIT_METHOD
    # screen_set: the p-values the screen took, in words, for REFIT_METHOD ("P_TOTAL" when only the total dose was tested)
    do_exact <- function(X_Z, X_G, testable, ev_min, p_screen, onestep = NULL, screen_set = "P_TOTAL") {
        if (is.null(opts)) return(NULL)
        tryCatch(exact_result(opts, ancestries, testable, X_Z, X_G, if (!is.na(total$p)) G else NULL, ev_min, total$ev, p_screen, onestep,
                              screen_set = screen_set),
                 error = function(e) list(method = paste("refit error:", conditionMessage(e)), refitted = TRUE, failed = TRUE))
    }
    total_onestep <- list(total = list(beta = total$beta, se = total$se, p = total$p_normal %||% total$p))
    if (identical(opts$assoc_model, "standard") || isTRUE(opts$total_only))
        return(empty_result(ancestries, n_dose, mac, mac_stratum, if (is.na(total$p)) "error" else "ok", total, eaf, n - n_missing,
                            exact = if (!is.na(total$p)) do_exact(NULL, NULL, character(), NULL, total$p, total_onestep)))
    testable <- ancestries[mac >= mac_min & apply(D[, paste0("Dose_", ancestries), drop = FALSE], 2, var) > 1e-10]
    if (length(testable) == 0) return(empty_result(ancestries, n_dose, mac, mac_stratum, "mac", total, eaf, n - n_missing,
                                                   exact = if (!is.na(total$p)) do_exact(NULL, NULL, character(), NULL, total$p, total_onestep)))

    # Drop LA columns with no variation (e.g. no AFR tracts in this chunk)
    la_cols <- la_names[apply(D[, la_names, drop = FALSE], 2, var) > 1e-10]
    g_cols  <- paste0("Dose_", testable)
    Dk <- D[, c(la_cols, g_cols), drop = FALSE]

    res <- tryCatch({
        U <- as.numeric(crossprod(Dk, null_ops$PY))
        M <- as.matrix(null_ops$proj_crossprod(Dk))
        iZ <- seq_along(la_cols); iG <- length(la_cols) + seq_along(g_cols)

        if (length(iZ) > 0) {
            MZZi <- solve(M[iZ, iZ, drop = FALSE] + diag(1e-8, length(iZ)))
            U_c <- U[iG] - M[iG, iZ, drop = FALSE] %*% MZZi %*% U[iZ]
            V_c <- M[iG, iG, drop = FALSE] - M[iG, iZ, drop = FALSE] %*% MZZi %*% M[iZ, iG, drop = FALSE]
        } else { U_c <- U[iG]; V_c <- M[iG, iG, drop = FALSE] }
        V_c <- (V_c + t(V_c)) / 2
        V_inv <- solve(V_c + diag(1e-8, nrow(V_c)))

        # Joint test (the k-df score test)
        stat_joint <- as.numeric(t(U_c) %*% V_inv %*% U_c)
        df_joint <- length(iG)
        p_joint <- pchisq(stat_joint, df_joint, lower.tail = FALSE)

        # Per-ancestry one-step estimates
        beta <- as.numeric(V_inv %*% U_c); se <- sqrt(diag(V_inv))
        z <- beta / se; p <- 2 * pnorm(-abs(z))
        marginal <- setNames(lapply(ancestries, function(a) list(ancestry = a, beta = NA, se = NA, z = NA, p = NA, p_normal = NA,
                                                                 ev = NA, testable = NA)), ancestries)
        for (i in seq_along(testable)) {
            a <- testable[i]
            # this test's score as sum_i R_i g_i: g = Dk c, c = (V_inv[, i] / V_inv[i, i] on the doses, and
            # -M_ZZ^-1 M_ZG of that on the local-ancestry columns); U = beta_i / V_inv[i, i], V = 1 / V_inv[i, i]
            cG <- V_inv[, i] / V_inv[i, i]
            cZ <- if (length(iZ) > 0) -as.numeric(MZZi %*% M[iZ, iG, drop = FALSE] %*% cG) else numeric(0)
            g <- as.numeric(Dk %*% c(cZ, cG))
            s1 <- spa_p1(opts$spa, beta[i] / V_inv[i, i], 1 / V_inv[i, i], g = g, cdose = setNames(cG, testable),
                         dose = dose_cols, hap = hap_cols)
            ev <- carrier_events(dose_cols[[a]], hap_cols[[a]], opts$events)
            marginal[[a]] <- list(ancestry = a, beta = beta[i], se = se[i], z = z[i], p = s1$p, p_normal = s1$p_normal,
                                  spa = s1$spa, spa_failed = s1$failed, ev = ev, testable = testable_flag(mac[[a]], ev, opts))
        }
        p_tested <- vapply(testable, function(a) marginal[[a]]$p, 0)
        # the joint test's validity flag (decision SP-3, 1 Dec 2026): 1 only when every dose term it tests is testable
        joint_testable <- if (is.null(opts)) NA_integer_ else as.integer(all(vapply(testable, function(a) identical(marginal[[a]]$testable, 1L), NA)))
        # P_JOINT: one method. One dose term: its 1-df p (the same test). Two or more: the score test,
        # replaced (not combined) by the likelihood-ratio refit when the score p is below refit_p.
        joint_method <- "score"; p_joint_reported <- p_joint
        if (df_joint == 1) {
            p_joint_reported <- p_tested[[1]]; joint_method <- if (isTRUE(marginal[[testable[1]]]$spa)) "spa_1df" else "1df"
        } else if (!is.null(opts$refit) && !is.na(p_joint) && p_joint < opts$refit_p) {
            evs <- vapply(testable, function(a) marginal[[a]]$ev, 0)
            use_firth <- any(is.na(evs)) || min(evs) < opts$firth_events
            rf <- tryCatch(joint_refit(opts$refit, if (length(iZ)) Dk[, iZ, drop = FALSE] else NULL, Dk[, iG, drop = FALSE], firth = use_firth),
                           error = function(e) list(p = NA_real_, method = "refit failed"))
            if (!is.na(rf$p)) { p_joint_reported <- rf$p; joint_method <- rf$method }
            else joint_method <- paste0("score (", rf$method, ")")
        } else if (is.null(opts$refit) && !is.null(opts) && !is.na(p_joint) && p_joint < opts$refit_p) {
            joint_method <- "score (no refit with this null)"
        }
        p_acat <- if (!is.null(opts)) acat(p_tested) else NA_real_

        # Heterogeneity across ancestry backgrounds (covariance-aware)
        if (length(testable) >= 2) {
            k <- length(testable)
            C <- cbind(-1, diag(k - 1))               # beta_j - beta_1
            Cb <- C %*% beta
            Q <- as.numeric(t(Cb) %*% solve(C %*% V_inv %*% t(C) + diag(1e-10, k - 1)) %*% Cb)
            df_het <- k - 1
            p_het <- pchisq(Q, df_het, lower.tail = FALSE)
            I2 <- max(0, (Q - df_het) / Q * 100)
        } else { Q <- NA; df_het <- n_dose - 1; p_het <- NA; I2 <- NA }

        # the layered rule: screen on the calibrated p-values, refit exactly below REFIT_SCREEN_P (exact_result()). P_JOINT
        # joins the screen when it is the likelihood-ratio refit (calibrated; 11 Dec 2026): opposite effects of z 3.3 on two
        # backgrounds give a P_TOTAL near 1 and each P_<anc> and P_JOINT_ACAT about 1e-3, but a 2-df joint p about 2e-5,
        # a hit that must not go without exact columns.
        # The score P_JOINT (P_JOINT_SCORE, inflated in tests/sim) never screens.
        joint_lr <- grepl("lrt", joint_method) && !grepl("^score", joint_method)
        evs_t <- vapply(testable, function(a) as.numeric(marginal[[a]]$ev), 0)
        exact <- do_exact(if (length(iZ)) Dk[, iZ, drop = FALSE] else NULL, Dk[, iG, drop = FALSE], testable,
                          if (all(is.na(evs_t))) NA_real_ else min(evs_t, na.rm = TRUE),
                          c(total$p, p_tested, p_acat, if (joint_lr) p_joint_reported),
                          onestep = c(list(beta = setNames(beta, testable), se = setNames(se, testable),
                                           p = setNames(vapply(testable, function(a) marginal[[a]]$p_normal, 0), testable),
                                           p_joint = p_joint, p_het = p_het), total_onestep),
                          screen_set = paste0("P_TOTAL, P_<anc>, P_JOINT_ACAT", if (joint_lr) ", P_JOINT (likelihood-ratio refit)"))
        list(joint = list(stat = stat_joint, df = df_joint, p = p_joint_reported, p_score = p_joint, p_acat = p_acat, method = joint_method,
                          testable = joint_testable),
             marginal = marginal,
             het = list(Q = Q, df = df_het, p = p_het, I2 = I2),
             n_eff = n - n_missing, mac = mac, mac_stratum = mac_stratum, total = total, eaf = eaf, status = "ok", exact = exact)
    }, error = function(e) empty_result(ancestries, n_dose, mac, mac_stratum, "error", total, eaf, n - n_missing))

    res
}

# result_row(var_info, res, ancestries, stratum, assoc_model): one output row (a list), STRATUM first.
# The columns before 30 Nov 2026 keep their order; the correction columns follow them (docs/SUMSTATS_SCHEMA.md).
# assoc_model "standard": the total-dose columns only (no local-ancestry, per-ancestry or joint column).
# exact_cols (10 Dec 2026): NULL, or list(ph = TRUE / FALSE): the exact-refit columns follow every column that was there
# before (exact_row_cols(); the proportional-hazards ones for survival traits only). The same for every row of a run.
result_row <- function(var_info, res, ancestries, stratum = NULL, assoc_model = "tractor", exact_cols = NULL) {
    vi <- as.list(var_info)
    row <- list()
    if (!is.null(stratum)) row$STRATUM <- stratum
    row$CHR <- as.character(vi$CHR)
    row$POS <- as.integer(vi$POS)
    row$ID  <- if (!is.null(vi$ID)) as.character(vi$ID) else paste0(vi$CHR, ":", vi$POS)
    row$REF <- if (!is.null(vi$REF)) as.character(vi$REF) else NA_character_
    row$ALT <- if (!is.null(vi$ALT)) as.character(vi$ALT) else NA_character_
    row$N <- as.integer(res$n_eff)
    row$MAC_STRATUM <- as.numeric(res$mac_stratum)
    row$EAF <- as.numeric(res$eaf$stratum %||% NA)
    row$BETA_TOTAL <- as.numeric(res$total$beta)
    row$SE_TOTAL <- as.numeric(res$total$se)
    row$P_TOTAL <- as.numeric(res$total$p)
    if (identical(assoc_model, "standard")) {
        row$P_TOTAL_NORMAL <- as.numeric(res$total$p_normal %||% NA)
        row$EV_CARRIER_TOTAL <- as.numeric(res$total$ev %||% NA)
        row$TESTABLE_TOTAL <- as.integer(res$total$testable %||% NA)
        row$SE_P_TOTAL <- se_from_p(row$BETA_TOTAL, row$P_TOTAL, row$SE_TOTAL)       # 1 Dec 2026 (SP-4)
        return(if (is.null(exact_cols)) row else c(row, exact_row_cols(res, ancestries, "standard", exact_cols$ph)))
    }
    row$STAT_JOINT <- as.numeric(res$joint$stat)
    row$DF_JOINT <- as.integer(res$joint$df)
    row$P_JOINT <- as.numeric(res$joint$p)
    for (anc in ancestries) {
        row[[paste0("MAC_", anc)]]  <- as.numeric(res$mac[[anc]])
        row[[paste0("EAF_", anc)]]  <- as.numeric(res$eaf[[anc]] %||% NA)
        row[[paste0("BETA_", anc)]] <- as.numeric(res$marginal[[anc]]$beta)
        row[[paste0("SE_", anc)]]   <- as.numeric(res$marginal[[anc]]$se)
        row[[paste0("Z_", anc)]]    <- as.numeric(res$marginal[[anc]]$z)
        row[[paste0("P_", anc)]]    <- as.numeric(res$marginal[[anc]]$p)
    }
    row$Q_HET <- as.numeric(res$het$Q)
    row$DF_HET <- as.integer(res$het$df)
    row$P_HET <- as.numeric(res$het$p)
    row$I2 <- as.numeric(res$het$I2)
    # 30 Nov 2026: the corrections, after every column that was there before
    row$P_JOINT_SCORE <- as.numeric(res$joint$p_score %||% NA)
    row$P_JOINT_METHOD <- as.character(res$joint$method %||% NA)
    row$P_JOINT_ACAT <- as.numeric(res$joint$p_acat %||% NA)
    row$P_TOTAL_NORMAL <- as.numeric(res$total$p_normal %||% NA)
    for (anc in ancestries) row[[paste0("P_", anc, "_NORMAL")]] <- as.numeric(res$marginal[[anc]]$p_normal %||% NA)
    row$EV_CARRIER_TOTAL <- as.numeric(res$total$ev %||% NA)
    for (anc in ancestries) row[[paste0("EV_CARRIER_", anc)]] <- as.numeric(res$marginal[[anc]]$ev %||% NA)
    row$TESTABLE_TOTAL <- as.integer(res$total$testable %||% NA)
    for (anc in ancestries) row[[paste0("TESTABLE_", anc)]] <- as.integer(res$marginal[[anc]]$testable %||% NA)
    # 1 Dec 2026, after every column that was there before: the joint test's flag (SP-3: every dose term testable) and
    # the p-consistent SE of each 1-df test (SP-4: what the pooled file and MR-MEGA weight by)
    row$TESTABLE_JOINT <- as.integer(res$joint$testable %||% NA)
    row$SE_P_TOTAL <- se_from_p(row$BETA_TOTAL, row$P_TOTAL, row$SE_TOTAL)
    for (anc in ancestries) row[[paste0("SE_P_", anc)]] <- se_from_p(row[[paste0("BETA_", anc)]], row[[paste0("P_", anc)]], row[[paste0("SE_", anc)]])
    if (is.null(exact_cols)) row else c(row, exact_row_cols(res, ancestries, "tractor", exact_cols$ph))
}

# exact_row_cols(res, ancestries, assoc_model, ph): the exact-refit columns of one row (10 Dec 2026, the layered rule),
# in this order: BETA_<anc>_EXACT SE_<anc>_EXACT P_<anc>_EXACT (each ancestry; tractor model only), BETA_TOTAL_EXACT
# SE_TOTAL_EXACT P_TOTAL_EXACT, P_JOINT_LRT_EXACT P_HET_EXACT (tractor), P_PH_<anc> (tractor) P_PH_TOTAL P_PH_GLOBAL
# (tractor) (survival only), REFIT_N_EVENTS_CARRIER, REFIT_METHOD. NA where the variant was not refitted; REFIT_METHOD
# always says what happened.
exact_row_cols <- function(res, ancestries, assoc_model = "tractor", ph = FALSE) {
    ex <- res$exact; tr <- assoc_model == "tractor"
    num <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else as.numeric(x)[1]
    out <- list()
    if (tr) for (anc in ancestries) {
        out[[paste0("BETA_", anc, "_EXACT")]] <- num(ex$beta[anc])
        out[[paste0("SE_", anc, "_EXACT")]]   <- num(ex$se[anc])
        out[[paste0("P_", anc, "_EXACT")]]    <- num(ex$p[anc])
    }
    out$BETA_TOTAL_EXACT <- num(ex$total$beta); out$SE_TOTAL_EXACT <- num(ex$total$se); out$P_TOTAL_EXACT <- num(ex$total$p)
    if (tr) { out$P_JOINT_LRT_EXACT <- num(ex$p_joint); out$P_HET_EXACT <- num(ex$p_het) }
    if (isTRUE(ph)) {
        if (tr) for (anc in ancestries) out[[paste0("P_PH_", anc)]] <- num(ex$ph[anc])
        out$P_PH_TOTAL <- num(ex$ph_total)
        if (tr) out$P_PH_GLOBAL <- num(ex$ph_global)
    }
    out$REFIT_N_EVENTS_CARRIER <- num(if (tr) ex$n_ev else res$total$ev)
    # free text, so cleaned of quote marks, '#', tabs and line breaks (.clean_text): an R warning pasted in must not break a reader
    out$REFIT_METHOD <- .clean_text(if (is.null(ex)) paste0("not tested (", res$status %||% "error", ")") else as.character(ex$method %||% NA_character_))
    out
}
# the exact columns' layout of a run (NULL: none, for a call without test_opts)
exact_layout <- function(opts) if (is.null(opts)) NULL else list(ph = isTRUE(opts$exact_ph))

# hapcount_sum_problem(ch, ancestries, tol): NULL when, at every variant of the chunk, each sample's
# hapcounts over the modelled ancestries sum to 2 (a missing call, NA, is passed over; tol absorbs
# float hapcounts); else a message naming the variants. 30 Nov 2026: an --ancestries list missing a
# label the Tractor files carry used to run to exit 0, with BETA_TOTAL and EAF over the listed
# backgrounds only. With one ancestry and no hapcount file the hapcount is 2 by construction
# (bin/tractor_io.R), so the check passes; with one ancestry and a hapcount file, that file must be 2.
hapcount_sum_problem <- function(ch, ancestries, tol = 1e-6) {
    if (nrow(ch$variant_info) == 0) return(NULL)
    S <- Reduce(`+`, ch$hapcount[ancestries])
    bad <- !is.na(S) & abs(S - 2) > tol
    if (!any(bad)) return(NULL)
    vi <- ch$variant_info
    ids <- if (!is.null(vi$ID)) as.character(vi$ID) else paste0(vi$CHR, ":", vi$POS)
    rows <- which(rowSums(bad) > 0)
    j <- which(bad[rows[1], ])[1]
    sprintf(paste0("Tractor hapcounts over the modelled ancestries (%s) do not sum to 2 at %d variant(s) of this chunk: %s%s ",
                   "(at %s, %d sample(s), e.g. %s with %s haplotypes): --ancestries probably misses an ancestry the Tractor ",
                   "files carry (the stratum's ancestries.txt), or the hapcount files are not from one extraction"),
            paste(ancestries, collapse = ","), length(rows), paste(head(ids[rows], 5), collapse = ", "), if (length(rows) > 5) ", ..." else "",
            ids[rows[1]], sum(bad[rows[1], ]), colnames(S)[j] %||% paste0("column ", j), format(S[rows[1], j]))
}

# slice_chunk(td, idx): the rows idx of the Tractor matrices (a chunk the worker tests)
slice_chunk <- function(td, idx) list(
    variant_info = td$variant_info[idx],
    hapcount = lapply(td$hapcount, function(x) x[idx, , drop = FALSE]),
    dosage   = lapply(td$dosage,   function(x) x[idx, , drop = FALSE]))

# test_chunk(ch, ...): every variant of a chunk -> list(dt = its rows, status = per-variant status,
# counts = SPA / refit counts for the run record; spagrm_na: filled by the adapter, SURVIVAL_RELATEDNESS=spagrm)
CHUNK_COUNTS0 <- c(spa = 0, spa_failed = 0, refit = 0, firth = 0, spagrm_na = 0, exact = 0, exact_failed = 0, exact_warned = 0)
test_chunk <- function(ch, null_ops, ancestries, ref_anc, mac_min, stratum = NULL, opts = NULL) {
    non_ref <- setdiff(ancestries, ref_anc)
    nv <- nrow(ch$variant_info)
    rows <- vector("list", nv); status <- character(nv)
    cnt <- CHUNK_COUNTS0
    am <- opts$assoc_model %||% "tractor"
    for (v in seq_len(nv)) {
        dose_vec <- lapply(setNames(ancestries, ancestries), function(a) ch$dosage[[a]][v, ])
        hap_vec  <- lapply(setNames(ancestries, ancestries), function(a) ch$hapcount[[a]][v, ])
        res <- test_variant_tractor(hap_vec[non_ref], dose_vec, hap_vec, null_ops, ancestries, ref_anc, mac_min, opts)
        status[v] <- res$status
        rows[[v]] <- result_row(ch$variant_info[v], res, ancestries, stratum, am, exact_layout(opts))
        tests <- c(list(res$total), if (am == "tractor") res$marginal)
        cnt[["spa"]] <- cnt[["spa"]] + sum(vapply(tests, function(t) isTRUE(t$spa), NA))
        cnt[["spa_failed"]] <- cnt[["spa_failed"]] + sum(vapply(tests, function(t) isTRUE(t$spa_failed), NA))
        jm <- res$joint$method %||% NA_character_
        cnt[["refit"]] <- cnt[["refit"]] + isTRUE(grepl("lrt", jm) && !grepl("^score", jm))
        cnt[["firth"]] <- cnt[["firth"]] + isTRUE(grepl("^firth_lrt", jm))
        cnt[["exact"]] <- cnt[["exact"]] + isTRUE(res$exact$refitted)
        cnt[["exact_failed"]] <- cnt[["exact_failed"]] + isTRUE(res$exact$failed)
        cnt[["exact_warned"]] <- cnt[["exact_warned"]] + isTRUE(res$exact$warned)     # kept, with a warning in REFIT_METHOD
    }
    list(dt = data.table::rbindlist(rows), status = status, counts = cnt)
}
