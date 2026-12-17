#!/usr/bin/env Rscript
# ============================================================================
# test_tractor_model.R: the score test in bin/tractor_model.R, without GENESIS
# ============================================================================
#   Rscript tests/test_tractor_model.R          (needs Matrix and survival)
# ============================================================================
suppressPackageStartupMessages({ library(Matrix); library(survival) })
here <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f[1])) else "tests" })
source(file.path(here, "..", "bin", "tractor_model.R"))
source(file.path(here, "..", "bin", "landmark.R"))
pass <- 0; fail <- 0
check <- function(name, ok) { if (isTRUE(ok)) { pass <<- pass + 1; cat("ok  ", name, "\n") } else { fail <<- fail + 1; cat("FAIL", name, "\n") } }

# --- minor allele counts --------------------------------------------------------------------
check("mac_minor: ALT 30 on 32 haplotypes is a minor allele count of 2", mac_minor(30, 32) == 2)
check("mac_minor: ALT 3 on 32 haplotypes is 3", mac_minor(3, 32) == 3)

set.seed(7)
n <- 200
time <- rexp(n, 0.1); event <- rbinom(n, 1, 0.7); age <- runif(n, 1, 18)
ops0 <- cox_ops(time, event, rep(0, n), NULL)                 # null without covariates: eta = 0

# Two ancestries, AFR and EUR (reference EUR); everyone below has two EUR haplotypes unless said
A <- c("AFR", "EUR"); zero <- rep(0, n); two <- rep(2, n)
tv <- function(dose_eur, hap_eur = two, dose_afr = zero, mac_min = 10, ops = ops0)
    test_variant_tractor(list(AFR = 2 - hap_eur), list(AFR = dose_afr, EUR = dose_eur), list(AFR = 2 - hap_eur, EUR = hap_eur),
                         ops, A, "EUR", mac_min = mac_min)
dose30 <- c(rep(2, 15), rep(0, n - 15))                         # ALT 30
r <- tv(dose30)
check("ALT 30 on 400 EUR haplotypes: MAC_EUR 30, tested", r$mac[["EUR"]] == 30 && r$status == "ok" && !is.na(r$marginal$EUR$beta))
hap16 <- c(rep(2, 16), rep(0, n - 16))                         # only 16 people carry EUR haplotypes: 32 of them
r <- tv(dose30, hap_eur = hap16)
check("ALT 30 on 16 people's 32 EUR haplotypes: MAC_EUR 2, not tested", r$mac[["EUR"]] == 2 && is.na(r$marginal$EUR$beta))
check("... no background left to test: status mac (MAC_STRATUM is 30)", r$status == "mac" && r$mac_stratum == 30)
r <- tv(c(1, 1, rep(0, n - 2)))
check("stratum-wide minor allele count 2 < 10: status mac, MAC_STRATUM 2", r$status == "mac" && r$mac_stratum == 2)

# --- the Cox score test equals survival's (one testable background, constant local ancestry) ---
g <- rbinom(n, 2, 0.3)
r <- tv(g, mac_min = 1)
sc <- unname(summary(coxph(Surv(time, event) ~ g, ties = "breslow"))$sctest[1])
check(sprintf("Cox score statistic %.6f equals coxph's score test %.6f", r$joint$stat, sc), abs(r$joint$stat - sc) < 1e-6)
check("one testable background: P_JOINT equals P_EUR (1 df)", r$joint$df == 1 && abs(r$joint$p - r$marginal$EUR$p) < 1e-12)

# with a covariate: the efficient score equals coxph's score test for g at the covariate-only fit
fit0 <- coxph(Surv(time, event) ~ age, ties = "breslow")
ops1 <- cox_ops(time, event, as.numeric(fit0$linear.predictors), matrix(age, ncol = 1))
r <- tv(g, mac_min = 1, ops = ops1)
f1 <- coxph(Surv(time, event) ~ age + g, ties = "breslow", init = c(coef(fit0), 0), control = coxph.control(iter.max = 0))
check(sprintf("with a covariate: score statistic %.6f equals coxph's %.6f", r$joint$stat, f1$score), abs(r$joint$stat - f1$score) < 1e-6)

# --- k = 1 (B-01): one ancestry, no local-ancestry term, hapcount 2 for every sample ----------
r <- test_variant_tractor(list(), list(EUR = g), list(EUR = two), ops0, "EUR", "EUR", mac_min = 1)
check(sprintf("k=1: Cox score statistic %.6f equals coxph's %.6f", r$joint$stat, sc), r$status == "ok" && abs(r$joint$stat - sc) < 1e-6)
check("k=1: P_JOINT identical to P_EUR, 1 df, no heterogeneity test", identical(r$joint$p, r$marginal$EUR$p) && r$joint$df == 1 && is.na(r$het$Q))
r <- test_variant_tractor(list(), list(EUR = dose30), list(EUR = two), ops0, "EUR", "EUR", mac_min = 31)
check("k=1: below the MAC gate -> status mac", r$status == "mac")

# --- the total-dose test (CP-19) --------------------------------------------------------------
la2 <- rbinom(n, 2, 0.5); dA2 <- rbinom(n, la2, 0.4); dE2 <- rbinom(n, 2 - la2, 0.2)
r <- test_variant_tractor(list(AFR = la2), list(AFR = dA2, EUR = dE2), list(AFR = la2, EUR = 2 - la2), ops0, c("AFR", "EUR"), "EUR", mac_min = 5)
tot <- dA2 + dE2
sc_t <- unname(summary(coxph(Surv(time, event) ~ tot, ties = "breslow"))$sctest[1])
check(sprintf("BETA_TOTAL: (beta/se)^2 %.6f equals coxph's score test of the total dose %.6f", (r$total$beta / r$total$se)^2, sc_t),
      abs((r$total$beta / r$total$se)^2 - sc_t) < 1e-4)
check("EAF: stratum ALT / 2n, per background ALT_a / haplotypes_a",
      abs(r$eaf$stratum - sum(tot) / (2 * n)) < 1e-12 && abs(r$eaf$AFR - sum(dA2) / sum(la2)) < 1e-12 && abs(r$eaf$EUR - sum(dE2) / sum(2 - la2)) < 1e-12)
r1 <- test_variant_tractor(list(), list(EUR = g), list(EUR = two), ops0, "EUR", "EUR", mac_min = 1)
row1 <- result_row(list(CHR = "22", POS = 1L, ID = "22:1:A:G", REF = "A", ALT = "G"), r1, "EUR", "EUR")
check("k=1: BETA_TOTAL, SE_TOTAL, P_TOTAL identical to BETA_EUR, SE_EUR, P_EUR",
      identical(row1$BETA_TOTAL, row1$BETA_EUR) && identical(row1$SE_TOTAL, row1$SE_EUR) && identical(row1$P_TOTAL, row1$P_EUR))
check("row columns: ... N MAC_STRATUM EAF BETA_TOTAL SE_TOTAL P_TOTAL STAT_JOINT ...; MAC_EUR then EAF_EUR",
      identical(names(row1)[7:13], c("N", "MAC_STRATUM", "EAF", "BETA_TOTAL", "SE_TOTAL", "P_TOTAL", "STAT_JOINT")) &&
      identical(names(row1)[16:17], c("MAC_EUR", "EAF_EUR")))

# --- k = 2: joint, per-ancestry, heterogeneity -----------------------------------------------
la <- rbinom(n, 2, 0.5)                                         # AFR haplotypes per person
dA <- rbinom(n, la, 0.4); dE <- rbinom(n, 2 - la, 0.2)
r <- test_variant_tractor(list(AFR = la), list(AFR = dA, EUR = dE), list(AFR = la, EUR = 2 - la), ops0, c("AFR", "EUR"), "EUR", mac_min = 5)
check("k=2: joint test on 2 df, both backgrounds estimated, heterogeneity on 1 df",
      r$status == "ok" && r$joint$df == 2 && !is.na(r$marginal$AFR$beta) && !is.na(r$marginal$EUR$beta) && r$het$df == 1)
# --- stratified Cox (COX_STRATA, decided 17 Nov 2026): one baseline hazard per level -------------
lev <- sample(1:4, n, TRUE)                                     # e.g. the four MRD levels
ops_s <- cox_ops(time, event, rep(0, n), NULL, strata = lev)
rs <- tv(g, mac_min = 1, ops = ops_s)
sc_s <- unname(summary(coxph(Surv(time, event) ~ g + strata(lev), ties = "breslow"))$sctest[1])
check(sprintf("stratified: score statistic %.6f equals coxph(... + strata())'s %.6f", rs$joint$stat, sc_s), abs(rs$joint$stat - sc_s) < 1e-6)
check("stratified: four levels, four baselines (n_strata 4)", ops_s$n_strata == 4)
check("stratified on one level: identical to the unstratified test", abs(tv(g, mac_min = 1, ops = cox_ops(time, event, rep(0, n), NULL, strata = rep(1, n)))$joint$stat - sc) < 1e-9)
fit0s <- coxph(Surv(time, event) ~ age + strata(lev), ties = "breslow")
ops_s1 <- cox_ops(time, event, as.numeric(fit0s$linear.predictors), matrix(age, ncol = 1), strata = lev)
rs <- tv(g, mac_min = 1, ops = ops_s1)
f1s <- coxph(Surv(time, event) ~ age + g + strata(lev), ties = "breslow", init = c(coef(fit0s), 0), control = coxph.control(iter.max = 0))
check(sprintf("stratified, with a covariate: score statistic %.6f equals coxph's %.6f", rs$joint$stat, f1s$score), abs(rs$joint$stat - f1s$score) < 1e-6)
lev2 <- lev; lev2[1:6] <- 5; ev2 <- event; ev2[1:6] <- 0; lev2[7] <- 6     # a level with no events, a level of one person
rs <- tv(g, mac_min = 1, ops = cox_ops(time, ev2, rep(0, n), NULL, strata = lev2))
sc2 <- unname(summary(coxph(Surv(time, ev2) ~ g + strata(lev2), ties = "breslow"))$sctest[1])
check(sprintf("stratified with an event-free level and a one-person level: %.6f equals coxph's %.6f", rs$joint$stat, sc2), abs(rs$joint$stat - sc2) < 1e-6)

# --- the end-of-induction landmark and the sample subset (bin/landmark.R) ---------------------
lm <- landmark_eoi(c(10, 30, 50, NA, 40, 29), c(1, 0, 1, 1, NA, 1), c(29, 29, NA, 29, 29, 29))
check("landmark: time - eoi_day; event at day 10 and at day 29 (= eoi_day) left out; no eoi_day left out",
      identical(lm$time, c(NA, 1, NA, NA, NA, NA)) && identical(lm$excluded, c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE)))
check("landmark: counts 2 at or before eoi_day, 1 without eoi_day; NA time or event left to the complete-case filter",
      lm$n_before == 2 && lm$n_no_eoi == 1)
ss <- parse_sample_subset("study_group=REDIAL, SJ_TXV")
check("parse_sample_subset: column study_group, values REDIAL and SJ_TXV", ss$column == "study_group" && identical(ss$values, c("REDIAL", "SJ_TXV")))
check("parse_sample_subset: 'REDIAL' (no column) and 'study_group=' (no value) are refused",
      inherits(try(parse_sample_subset("REDIAL"), silent = TRUE), "try-error") && inherits(try(parse_sample_subset("study_group="), silent = TRUE), "try-error"))

row <- result_row(list(CHR = "22", POS = 1L, ID = "22:1:A:G", REF = "A", ALT = "G"), r, c("AFR", "EUR"), "LAT1")
check("result_row: STRATUM first, then CHR POS ID REF ALT N MAC_STRATUM", identical(names(row)[1:8], c("STRATUM", "CHR", "POS", "ID", "REF", "ALT", "N", "MAC_STRATUM")))

# === 30 Nov 2026: the SPA correction, the joint refit, ACAT, the validity floor, --assoc_model ===========
# (docs/methods/SPA_CORRECTION.md). Each reported p comes from exactly one method.
# --- the saddlepoint itself, against an exact distribution ----------------------------------------------
# S = sum_m a_m (X_m - h_m q), X_m ~ Binomial(h_m, q): exact tail by convolution on the integer lattice
exact_tail <- function(a, h, q, d) {                   # a: positive integers; P(S >= d) + P(S <= -d)
    pm <- 1; off <- 0
    for (m in seq_along(a)) {
        px <- dbinom(0:h[m], h[m], q); nw <- numeric(length(pm) + a[m] * h[m])
        for (x in 0:h[m]) { idx <- seq_along(pm) + a[m] * x; nw[idx] <- nw[idx] + pm * px[x + 1] }
        pm <- nw
    }
    s <- (seq_along(pm) - 1) - sum(a * h * q)
    sum(pm[s >= d - 1e-9]) + sum(pm[s <= -d + 1e-9])
}
set.seed(31); a_ex <- sample(c(1, 1, 1, 2), 400, TRUE); h_ex <- rep(2, 400); q_ex <- 0.01
cg <- cgf_binom(a_ex, h_ex, rep(q_ex, 400))
sd_ex <- sqrt(cg$var); d_ex <- ceiling(5.5 * sd_ex + sum(a_ex * h_ex * q_ex)) - sum(a_ex * h_ex * q_ex)
pe <- exact_tail(a_ex, h_ex, q_ex, d_ex); ps <- spa_two_sided(d_ex, cg); pn <- 2 * pnorm(-d_ex / sd_ex)
check(sprintf("SPA of a skewed sum of binomials (q = 0.01): %.3g vs exact %.3g (normal: %.3g, %.0fx off)", ps, pe, pn, pe / pn),
      abs(log(ps / pe)) < log(1.6) && pe / pn > 100)
check("cgf_binom: K(0) = K1(0) = 0, K2(0) = the variance", abs(cg$K(0)) < 1e-12 && abs(cg$K1(0)) < 1e-10 && abs(cg$K2(0) - cg$var) < 1e-10)
cg_sym <- cgf_binom(rep(1, 2000), rep(1, 2000), rep(0.5, 2000)); d3 <- 3 * sqrt(cg_sym$var)
check("symmetric (q = 0.5, 2000 terms): the saddlepoint is the normal p at z = 3 within 2%",
      abs(spa_two_sided(d3, cg_sym) / (2 * pnorm(-3)) - 1) < 0.02)
# --- the conditional (double) saddlepoint, against the exact conditional distribution ----------------------
# Bernoulli slots with one q: given T = t, the carriers are a uniformly random t-subset; enumerate them all
set.seed(35); a_c <- c(rep(1, 6), rexp(24, 3) - 0.3); t_c <- 4
sums <- colSums(matrix(a_c[combn(30, t_c)], nrow = t_c)); m_c <- mean(sums)
cgc <- cgf_binom_cond(a_c, rep(1, 30), rep(t_c / 30, 30), rep(1, 30))
check(sprintf("conditional CGF: E(S | T) %.4f equals the enumeration's mean %.4f; Var(S | T) its variance x (N - 1) / N (the saddlepoint's, without the finite-population factor)",
              cgc$mean, m_c), abs(cgc$mean - m_c) < 1e-10 && abs(cgc$var / (mean((sums - m_c)^2) * 29 / 30) - 1) < 1e-8)
d_c <- quantile(sums - m_c, 0.995); pe_c <- mean(sums - m_c >= d_c - 1e-12); ps_c <- spa_tail(d_c, cgc, TRUE)
cgu <- cgf_binom(a_c, rep(1, 30), rep(t_c / 30, 30)); pu_c <- spa_tail(d_c, cgu, TRUE)
check(sprintf("conditional SPA upper tail %.4f vs the exact conditional %.4f (unconditional SPA %.4f): within 35%%, and closer than the unconditional one",
              ps_c, pe_c, pu_c), abs(log(ps_c / pe_c)) < log(1.35) && abs(log(ps_c / pe_c)) < abs(log(pu_c / pe_c)))
# --- spa_p1: bulk = the method's normal approximation; tail = SPA; P_*_NORMAL = the model-based normal p -----------
set.seed(32); n_s <- 400
t_s <- rexp(n_s, 0.1); c_s <- runif(n_s, 0, 1.2); time_s <- pmin(t_s, c_s); ev_s <- as.integer(t_s <= c_s)   # ~ 10% events
X_s <- cbind(x = rnorm(n_s)); f_s <- coxph(Surv(time_s, ev_s) ~ X_s, ties = "breslow")
ops_sp <- cox_ops(time_s, ev_s, as.numeric(f_s$linear.predictors), X_s)
spa_r <- spa_prepare("retrospective", resid = ops_sp$PY, cutoff = 2)
spa_e <- spa_prepare("empirical", resid = ops_sp$PY, X = X_s, cutoff = 2)
check("empirical CGF table: K0, K0' at off-grid points equal log mean exp(t r) to 1e-6",
      { gr <- spa_e$grids[[1]]; tt <- c(-37.3, -2.2, 0.013, 1.7, 55.5); ev <- cgf_emp_eval(gr, tt)
        ex <- sapply(tt, function(t) { a <- t * ops_sp$PY; mx <- max(a); mx + log(mean(exp(a - mx))) })
        ex1 <- sapply(tt, function(t) { e <- exp(t * ops_sp$PY - max(t * ops_sp$PY)); sum(ops_sp$PY * e) / sum(e) })
        max(abs(ev$k0 - ex)) < 1e-6 && max(abs(ev$k1 - ex1)) < 1e-6 })
one_df <- function(g, spa) { U <- sum(g * ops_sp$PY); V <- as.numeric(ops_sp$proj_crossprod(matrix(g, ncol = 1)))
    spa_p1(spa, U, V, g = g, cdose = c(A = 1), dose = list(A = g), hap = list(A = rep(2, n_s))) }
g_common <- rbinom(n_s, 2, 0.3)
r_c <- one_df(g_common, spa_r); q_c <- sum(g_common) / (2 * n_s)
z_r <- (sum(ops_sp$PY * g_common) - 2 * q_c * sum(ops_sp$PY)) / sqrt(cgf_binom_cond(ops_sp$PY, rep(2, n_s), rep(q_c, n_s), rep(1, n_s))$var)
check(sprintf("retrospective, |z| %.2f < 2: P is exactly its normal approximation 2 Phi(-|z_retro|) (one method), P_NORMAL the model's", abs(z_r)),
      abs(z_r) >= 2 || (identical(r_c$p, 2 * pnorm(-abs(z_r))) && !r_c$spa))
g_rare <- integer(n_s); carriers <- c(which(ev_s == 1)[1:6], which(ev_s == 0)[1:4]); g_rare[carriers] <- 1L   # 10 carriers, 6 with events
r_r <- one_df(g_rare, spa_r); r_e <- one_df(g_rare, spa_e)
check(sprintf("a rare variant whose carriers mostly had events (risk direction): normal p %.2g, retrospective SPA %.2g, empirical SPA %.2g: both SPA p larger",
              r_r$p_normal, r_r$p, r_e$p), r_r$spa && r_e$spa && r_r$p > 3 * r_r$p_normal && r_e$p > 3 * r_e$p_normal)
check("spa_p1 with method none (or no spa): P is the model-based normal p, identical", identical(one_df(g_rare, NULL)$p, r_r$p_normal) &&
      identical(one_df(g_rare, spa_prepare("none"))$p, r_r$p_normal))
# Bernoulli (binary, no GRM): the CGF's variance is the model variance, so P_NORMAL and the bulk P agree
y_b <- rbinom(n_s, 1, plogis(-1.5 + 0.5 * X_s[, 1])); gl_b <- glm(y_b ~ X_s, family = binomial()); mu_b <- fitted(gl_b)
spa_b <- spa_prepare("bernoulli", resid = y_b - mu_b, X = X_s, mu = mu_b, cutoff = 2)
Vb <- sum(mu_b * (1 - mu_b) * qr.resid(qr(sqrt(mu_b * (1 - mu_b)) * cbind(1, X_s)), sqrt(mu_b * (1 - mu_b)) * g_common)^2 / (mu_b * (1 - mu_b)))
rb <- spa_p1(spa_b, sum(g_common * (y_b - mu_b)), Vb, g = g_common)
check("bernoulli (no GRM): in the bulk P equals the model-based normal p (same variance)", rb$spa || abs(rb$p - rb$p_normal) < 1e-10)
check("bernoulli with a GRM (V from the mixed model, not the CGF): z = U / sqrt(V) decides, SAIGE's rescaling (bulk P = 2 Phi(-|z|))",
      { rb2 <- spa_p1(spa_b, sum(g_common * (y_b - mu_b)), 4 * Vb, g = g_common); z2 <- sum(g_common * (y_b - mu_b)) / sqrt(4 * Vb)
        abs(z2) >= 2 || abs(rb2$p - 2 * pnorm(-abs(z2))) < 1e-12 })
st_s <- rep(1:2, length.out = n_s); fs2 <- coxph(Surv(time_s, ev_s) ~ X_s + strata(st_s), ties = "breslow")
ops_st <- cox_ops(time_s, ev_s, as.numeric(fs2$linear.predictors), X_s, strata = st_s)
spa_e2 <- spa_prepare("empirical", resid = ops_st$PY, X = X_s, strata = st_s)
r_e2 <- spa_p1(spa_e2, sum(g_rare * ops_st$PY), as.numeric(ops_st$proj_crossprod(matrix(g_rare, ncol = 1))), g = g_rare)
check("empirical SPA with Cox strata: one residual CGF per stratum (2 grids), stratum indicators in the projection; a finite SPA p",
      length(spa_e2$grids) == 2 && ncol(spa_e2$Xt) == 3 && r_e2$spa && is.finite(r_e2$p) && r_e2$p > r_e2$p_normal)
# --- ACAT on known inputs ---------------------------------------------------------------------
check("ACAT: one p is itself; equal p's give that p; p = 1e-20 with 0.5 gives ~2e-20; NA ignored",
      abs(acat(0.03) - 0.03) < 1e-12 && abs(acat(c(0.01, 0.01, 0.01)) - 0.01) < 1e-12 &&
      abs(acat(c(1e-20, 0.5)) / 2e-20 - 1) < 1e-6 && identical(acat(c(NA, 0.2)), acat(0.2)) && is.na(acat(c(NA, NA))))
check("ACAT: a p of 1 does not swamp a hit (truncated at 0.99)", abs(acat(c(1, 1e-10)) / 2e-10 - 1) < 1e-4 && abs(acat(c(1, 1, 1, 1e-8)) / 4e-8 - 1) < 1e-4 && abs(acat(c(1, 1)) - 0.99) < 1e-12)
check("ACAT: (0.01, 0.5) = 0.5 - atan(mean(tan((0.5 - p) pi))) / pi", abs(acat(c(0.01, 0.5)) - (0.5 - atan(mean(tan((0.5 - c(0.01, 0.5)) * pi))) / pi)) < 1e-12)
# --- Firth: our Cox / logistic code against coxph / glm / brglm2 and the numerical gradient -------------
set.seed(33); nf <- 250; Xf <- cbind(a = rnorm(nf), b = rbinom(nf, 1, .3), g = rbinom(nf, 2, .03))
tf <- rexp(nf, exp(0.3 * Xf[, 1])); cf <- runif(nf, 0, 2); tmf <- round(pmin(tf, cf), 2); evf <- as.integer(tf <= cf); stf <- rbinom(nf, 1, .5)
m0f <- cox_fit_firth(tmf, evf, Xf, firth = FALSE); cphf <- coxph(Surv(tmf, evf) ~ Xf, ties = "breslow")
m0s <- cox_fit_firth(tmf, evf, Xf, strata = stf, firth = FALSE); cphs <- coxph(Surv(tmf, evf) ~ Xf + strata(stf), ties = "breslow")
check("Cox, no penalty: our Newton fit equals coxph (Breslow; ties; and with strata) in coefficients and log-likelihood",
      max(abs(m0f$beta - coef(cphf))) < 1e-6 && abs(m0f$loglik - cphf$loglik[2]) < 1e-8 && max(abs(m0s$beta - coef(cphs))) < 1e-6 && abs(m0s$loglik - cphs$loglik[2]) < 1e-8)
fpf <- cox_fit_firth(tmf, evf, Xf, firth = TRUE); prt <- .cox_parts(tmf, evf, NULL)
lpen <- function(b) .cox_eval(b, Xf, prt, TRUE)$loglik_pen
b_any <- c(0.2, -0.1, 0.4); num_g <- sapply(1:3, function(j) { e <- replace(numeric(3), j, 1e-5); (lpen(b_any + e) - lpen(b_any - e)) / 2e-5 })
check("Firth Cox: the modified score equals the numerical gradient of l + 1/2 log|I| (the third-moment trace term)",
      max(abs(.cox_eval(b_any, Xf, prt, TRUE)$score_pen - num_g)) < 1e-4 && fpf$converged)
tm2 <- tmf; ev2f <- evf; tm2[Xf[, "g"] > 0] <- 0.001; ev2f[Xf[, "g"] > 0] <- 1          # every carrier fails first: monotone likelihood
fm <- cox_fit_firth(tm2, ev2f, Xf, firth = TRUE)
check(sprintf("monotone likelihood (every carrier has the first events): Firth gives a finite log HR (%.2f), converged", fm$beta[3]),
      fm$converged && is.finite(fm$beta[3]) && fm$beta[3] > 1 && fm$beta[3] < 15)
yf <- rbinom(nf, 1, plogis(-2 + 0.5 * Xf[, 1])); X1f <- cbind(1, Xf)
lf0 <- logit_fit_firth(yf, X1f, firth = FALSE); lff <- logit_fit_firth(yf, X1f, firth = TRUE)
check("logistic, no penalty: equals glm", max(abs(lf0$beta - coef(glm(yf ~ Xf, family = binomial())))) < 1e-6)
if (requireNamespace("brglm2", quietly = TRUE)) {
    b2 <- glm(yf ~ Xf, family = binomial(), method = brglm2::brglmFit, type = "AS_mean")
    check("Firth logistic equals brglm2 (AS_mean = Firth for the logit link) to 1e-5", max(abs(coef(b2) - lff$beta)) < 1e-5)
} else check("Firth logistic: brglm2 not installed (SKIP): the penalized score is 0 at the fit instead",
             max(abs(.logit_eval(lff$beta, X1f, yf, TRUE)$score_pen)) < 1e-5)
# --- joint_refit: the ML likelihood-ratio test is coxph's / glm's ----------------------------------------
la_f <- rbinom(nf, 2, 0.4); dA_f <- rbinom(nf, la_f, 0.2); dE_f <- rbinom(nf, 2 - la_f, 0.1)
rd_c <- list(type = "cox", time = tmf, event = evf, strata = NULL, X = Xf[, 1:2])
jr <- joint_refit(rd_c, cbind(LA = la_f), cbind(dA_f, dE_f), firth = FALSE)
lr_ref <- 2 * (coxph(Surv(tmf, evf) ~ Xf[, 1:2] + la_f + dA_f + dE_f, ties = "breslow")$loglik[2] - coxph(Surv(tmf, evf) ~ Xf[, 1:2] + la_f, ties = "breslow")$loglik[2])
check(sprintf("joint_refit (Cox, ML): LR %.5f on 2 df equals coxph full vs reduced %.5f", jr$stat, lr_ref), jr$method == "lrt" && abs(jr$stat - lr_ref) < 1e-6 && jr$df == 2)
jr_s <- joint_refit(modifyList(rd_c, list(strata = stf)), cbind(LA = la_f), cbind(dA_f, dE_f), firth = FALSE)
lr_s <- 2 * (coxph(Surv(tmf, evf) ~ Xf[, 1:2] + la_f + dA_f + dE_f + strata(stf), ties = "breslow")$loglik[2] -
             coxph(Surv(tmf, evf) ~ Xf[, 1:2] + la_f + strata(stf), ties = "breslow")$loglik[2])
check(sprintf("joint_refit (Cox, ML) with Cox strata: LR %.5f equals coxph(... + strata()) %.5f (before 1 Dec 2026 the strata entered as factor covariates)", jr_s$stat, lr_s),
      jr_s$method == "lrt" && abs(jr_s$stat - lr_s) < 1e-6)
rd_b <- list(type = "binary", y = yf, X = Xf[, 1:2])
jb <- joint_refit(rd_b, cbind(LA = la_f), cbind(dA_f, dE_f), firth = FALSE)
dv <- deviance(glm(yf ~ Xf[, 1:2] + la_f, family = binomial())) - deviance(glm(yf ~ Xf[, 1:2] + la_f + dA_f + dE_f, family = binomial()))
check("joint_refit (logistic, ML): equals glm's deviance difference", jb$method == "lrt" && abs(jb$stat - dv) < 1e-6)
jf <- joint_refit(rd_c, cbind(LA = la_f), cbind(dA_f, dE_f), firth = TRUE)
check("joint_refit (Cox, Firth): penalized LR on 2 df, method firth_lrt", jf$method == "firth_lrt" && is.finite(jf$p) && jf$df == 2)
# --- the variant test: one method per p; refit replaces the score below the threshold; floor flags only flag -----
set.seed(34); nv2 <- 600
la2v <- rbinom(nv2, 2, 0.5); dA2v <- rbinom(nv2, la2v, 0.25); dE2v <- rbinom(nv2, 2 - la2v, 0.2)
X2v <- cbind(x = rnorm(nv2)); t2v <- rexp(nv2, 0.1 * exp(0.9 * dA2v)); c2v <- runif(nv2, 0, 15); tm2v <- pmin(t2v, c2v); ev2v <- as.integer(t2v <= c2v)
f2v <- coxph(Surv(tm2v, ev2v) ~ X2v, ties = "breslow"); ops2v <- cox_ops(tm2v, ev2v, as.numeric(f2v$linear.predictors), X2v)
rd2v <- list(type = "cox", time = tm2v, event = ev2v, strata = NULL, X = X2v)
o_base <- test_opts(spa = spa_prepare("retrospective", resid = ops2v$PY), refit = rd2v, refit_p = 1e-4, firth_events = 10, events = ev2v)
tv2 <- function(o) test_variant_tractor(list(AFR = la2v), list(AFR = dA2v, EUR = dE2v), list(AFR = la2v, EUR = 2 - la2v), ops2v, c("AFR", "EUR"), "EUR", 5, o)
r_on <- tv2(o_base)
rf_direct <- joint_refit(rd2v, cbind(la2v), cbind(dA2v, dE2v), firth = min(r_on$marginal$AFR$ev, r_on$marginal$EUR$ev) < 10)
check(sprintf("a real AFR-dose effect: score P_JOINT %.2g < 1e-4, so P_JOINT is the refit's p (%s), identical to joint_refit's; P_JOINT_SCORE kept",
              r_on$joint$p_score, r_on$joint$method),
      r_on$joint$p_score < 1e-4 && identical(r_on$joint$p, rf_direct$p) && r_on$joint$method %in% c("lrt", "firth_lrt") &&
      identical(r_on$joint$p_score, pchisq(r_on$joint$stat, 2, lower.tail = FALSE)))
r_off <- tv2(modifyList(o_base, list(refit_p = 1e-30)))
check("the same variant with the refit threshold below its score p: P_JOINT IS the score p (identical), method score",
      identical(r_off$joint$p, r_off$joint$p_score) && r_off$joint$method == "score")
check("P_JOINT_ACAT is the Cauchy combination of the reported P_<anc>, and never P_JOINT",
      identical(r_on$joint$p_acat, acat(c(r_on$marginal$AFR$p, r_on$marginal$EUR$p))) && !identical(r_on$joint$p, r_on$joint$p_acat))
# the reported P_TOTAL, recomputed from scratch: the retrospective statistic of the total dose, then
# exactly one of 2 Phi(-|z|) (|z| < 2) or the saddlepoint of that same statistic; P_TOTAL_NORMAL = 2 Phi(-|beta/se|)
R2 <- ops2v$PY; qA <- sum(dA2v) / sum(la2v); qE <- sum(dE2v) / sum(2 - la2v)
d_tot <- (sum(R2 * dA2v) - qA * sum(R2 * la2v)) + (sum(R2 * dE2v) - qE * sum(R2 * (2 - la2v)))
cg_tot <- cgf_binom_cond(c(R2[la2v > 0], R2[2 - la2v > 0]), c(la2v[la2v > 0], (2 - la2v)[2 - la2v > 0]), c(rep(qA, sum(la2v > 0)), rep(qE, sum(2 - la2v > 0))),
                         c(rep(1, sum(la2v > 0)), rep(2, sum(2 - la2v > 0))))      # given each background's allele count
z_tot <- d_tot / sqrt(cg_tot$var)
p_tot_expected <- if (abs(z_tot) < 2) 2 * pnorm(-abs(z_tot)) else spa_two_sided(d_tot, cg_tot)
check(sprintf("one method per p: P_TOTAL (|z_retro| %.1f) is exactly %s of the same statistic; P_TOTAL_NORMAL = 2 Phi(-|beta/se|)",
              abs(z_tot), if (abs(z_tot) < 2) "the normal approximation" else "the saddlepoint"),
      identical(r_on$total$p, p_tot_expected) && abs(r_on$total$p_normal / (2 * pnorm(-abs(r_on$total$beta / r_on$total$se))) - 1) < 1e-9)
check("every per-ancestry P_<anc>_NORMAL = 2 Phi(-|Z_<anc>|) (the model-based p, diagnostic)",
      all(vapply(r_on$marginal, function(t) abs(t$p_normal / (2 * pnorm(-abs(t$z))) - 1) < 1e-9, NA)))
r_floor <- tv2(modifyList(o_base, list(floor_mac = 1e6, floor_events = 1e6)))
check("the validity floor flags only: TESTABLE_* 0 at an impossible floor, 1 at the default, and every p identical",
      identical(r_floor$marginal$AFR$p, r_on$marginal$AFR$p) && identical(r_floor$total$p, r_on$total$p) && identical(r_floor$joint$p, r_on$joint$p) &&
      r_floor$marginal$AFR$testable == 0L && r_floor$total$testable == 0L && r_on$total$testable == 1L)
check("carrier_events: events among the MINOR-allele carriers (ALT minor: dose > 0; REF minor: dose < hapcount), carriers as an attribute",
      carrier_events(c(1, 0, 2, 0), c(2, 2, 2, 2), c(1, 1, 0, 1)) == 1 && attr(carrier_events(c(1, 0, 2, 0), c(2, 2, 2, 2), c(1, 1, 0, 1)), "carriers") == 2 &&
      carrier_events(c(2, 2, 1, 2), c(2, 2, 2, 2), c(1, 1, 1, 0)) == 1)
check("the floor uses EXPECTED events among carriers (carriers x D / N), not the observed count (which depends on the association)",
      { o <- test_opts(events = c(rep(1, 10), rep(0, 90)), floor_mac = 1, floor_events = 5)
        ev_hi <- structure(9, carriers = 20); ev_lo <- structure(0, carriers = 60)
        testable_flag(20, ev_hi, o) == 0L && testable_flag(60, ev_lo, o) == 1L })
# --- --assoc_model standard: the total dose only, the same test as P_TOTAL of the tractor model ----------
r_std <- tv2(modifyList(o_base, list(assoc_model = "standard")))
row_std <- result_row(list(CHR = "22", POS = 1L, ID = "22:1:A:G", REF = "A", ALT = "G"), r_std, c("AFR", "EUR"), "LAT1", "standard")
check("standard model: P_TOTAL identical to the tractor model's P_TOTAL; columns end ... P_TOTAL P_TOTAL_NORMAL EV_CARRIER_TOTAL TESTABLE_TOTAL SE_P_TOTAL",
      identical(r_std$total$p, r_on$total$p) && identical(tail(names(row_std), 5), c("P_TOTAL", "P_TOTAL_NORMAL", "EV_CARRIER_TOTAL", "TESTABLE_TOTAL", "SE_P_TOTAL")) &&
      !any(c("P_JOINT", "P_AFR", "BETA_EUR", "P_HET") %in% names(row_std)))
row_tr <- result_row(list(CHR = "22", POS = 1L, ID = "22:1:A:G", REF = "A", ALT = "G"), r_on, c("AFR", "EUR"), "LAT1")
check("tractor row: the columns before 30 Nov keep their order; the correction columns follow I2",
      identical(names(row_tr)[1:15], c("STRATUM", "CHR", "POS", "ID", "REF", "ALT", "N", "MAC_STRATUM", "EAF", "BETA_TOTAL", "SE_TOTAL", "P_TOTAL", "STAT_JOINT", "DF_JOINT", "P_JOINT")) &&
      identical(names(row_tr)[which(names(row_tr) == "I2") + 1:4], c("P_JOINT_SCORE", "P_JOINT_METHOD", "P_JOINT_ACAT", "P_TOTAL_NORMAL")) &&
      all(c("P_AFR_NORMAL", "EV_CARRIER_AFR", "TESTABLE_EUR") %in% names(row_tr)))

# --- the p-consistent SE (decision SP-4, 1 Dec 2026) and the joint test's validity flag (SP-3) ---------------------
check("se_from_p: |BETA| / qnorm(1 - p/2) (0.2 at p 0.05: 0.2 / 1.959964; -0.5 at p 1e-8: 0.5 / 5.730729)",
      abs(se_from_p(0.2, 0.05, 9) - 0.2 / qnorm(0.975)) < 1e-12 && abs(se_from_p(-0.5, 1e-8, 9) - 0.5 / qnorm(1 - 0.5e-8)) < 1e-9)
check("se_from_p keeps its precision at p 1e-300 (qnorm(1 - p/2) would be Inf): 0.3 / 37.0471...",
      abs(se_from_p(0.3, 1e-300, 9) - 0.3 / qnorm(0.5e-300, lower.tail = FALSE)) < 1e-12 && is.finite(se_from_p(0.3, 1e-300, 9)))
check("se_from_p where no p-consistent SE exists keeps the model SE: BETA 0, p 1, p 0; NA in, NA out",
      se_from_p(0, 0.3, 0.11) == 0.11 && se_from_p(0.2, 1, 0.12) == 0.12 && se_from_p(0.2, 0, 0.13) == 0.13 &&
      is.na(se_from_p(NA, 0.3, 0.1)) && is.na(se_from_p(0.2, NA, 0.1)) &&
      identical(se_from_p(c(0.2, 0, NA), c(0.05, 0.5, 0.5), c(1, 2, 3)), c(0.2 / qnorm(0.975), 2, NA)))
check("se_from_p reproduces the reported p: 2 Phi(-|BETA| / SE_p) == p for p from 1e-12 to 0.9",
      all(vapply(c(1e-12, 1e-6, 0.01, 0.3, 0.9), function(pp) abs(2 * pnorm(-0.7 / se_from_p(0.7, pp, 1)) - pp) / pp < 1e-10, NA)))
check("result_row: SE_P_TOTAL and SE_P_<anc> after the flags, and each one agrees with its P (the corrected p), not with the model's P_NORMAL",
      all(c("TESTABLE_JOINT", "SE_P_TOTAL", "SE_P_AFR", "SE_P_EUR") %in% names(row_tr)) &&
      which(names(row_tr) == "SE_P_TOTAL") > which(names(row_tr) == "TESTABLE_JOINT") &&
      abs(row_tr$SE_P_TOTAL - se_from_p(row_tr$BETA_TOTAL, row_tr$P_TOTAL, row_tr$SE_TOTAL)) < 1e-15 &&
      (is.na(row_tr$P_EUR) || abs(2 * pnorm(-abs(row_tr$BETA_EUR) / row_tr$SE_P_EUR) - row_tr$P_EUR) < 1e-8 * max(row_tr$P_EUR, 1e-300)))
j_all <- tv2(modifyList(o_base, list(floor_mac = 1))); j_none <- tv2(modifyList(o_base, list(floor_mac = 1e6)))
j_mix <- tv2(modifyList(o_base, list(floor_mac = max(r_on$mac))))        # only the background with the larger MAC passes
check(sprintf("TESTABLE_JOINT: 1 when every dose term is testable, 0 when one is not (MAC_AFR %g, MAC_EUR %g, floor at the larger: one testable, the joint not), 0 when none; NA without the floor",
              r_on$mac[["AFR"]], r_on$mac[["EUR"]]),
      r_on$mac[["AFR"]] != r_on$mac[["EUR"]] && identical(j_all$joint$testable, 1L) && identical(j_none$joint$testable, 0L) &&
      identical(j_mix$joint$testable, 0L) && sum(c(j_mix$marginal$AFR$testable, j_mix$marginal$EUR$testable)) == 1L &&
      is.na(tv2(NULL)$joint$testable))

# --- the unrelated set of the survival traits (GW-11; per analysis, seeded tie-break, auto: 1 Dec 2026; bin/unrelated_set.R)
source(file.path(here, "..", "bin", "unrelated_set.R"))
# A toy kinship (scaleKin = 1): a trio (parents F1, M1, child C1), a sib pair (S1, S2), an unrelated person
# (U1), first cousins (K1, K2: 3rd degree, 0.0625) and a pair exactly at the threshold (B1, B2: 0.0884); the
# rows in no particular order
ids_u <- c("U1", "S2", "C1", "K1", "M1", "S1", "F1", "K2", "B1", "B2")
kin_u <- diag(0.5, length(ids_u)); dimnames(kin_u) <- list(ids_u, ids_u)
rel <- function(a, b, v) { kin_u[a, b] <<- v; kin_u[b, a] <<- v }
rel("F1", "C1", 0.25); rel("M1", "C1", 0.25); rel("S1", "S2", 0.25); rel("K1", "K2", 0.0625); rel("B1", "B2", 0.0884)
kin_u <- as_kinship(kin_u)
su <- select_unrelated(kin_u, 0.0884)
sib_out <- su$removed$iid[2]
check("unrelated set (0.0884): the child of the trio goes first (two relatives), then one of the sib pair; the parents, cousins, U1 and the pair AT 0.0884 stay",
      su$removed$iid[1] == "C1" && sib_out %in% c("S1", "S2") && nrow(su$removed) == 2L && su$n_pairs == 3L &&
      identical(su$kept, sort(setdiff(ids_u, c("C1", sib_out)), method = "radix")))
check("... the removed table names the relatives and kinships that removed each, and the rule: C1 by F1,M1 (0.25 each); the sib tie by the seeded random pick, with both draws",
      su$removed$relatives[1] == "F1,M1" && su$removed$kinship[1] == "0.2500,0.2500" && su$removed$n_relatives[1] == 2L &&
      grepl("^the most relatives above 0.0884 still in the set \\(2\\)$", su$removed$rule[1]) && is.na(su$removed$draw[1]) &&
      su$removed$relatives[2] == setdiff(c("S1", "S2"), sib_out) &&
      grepl("call rate not available: the seeded random pick \\(seed 20261201\\) removes the lowest draw \\(S[12] 0\\.[0-9]{4}, S[12] 0\\.[0-9]{4}\\)", su$removed$rule[2]) &&
      !is.na(su$removed$draw[2]))
dr <- tie_draws(ids_u, 20261201)
check("the seeded pick: the tied person with the lower draw leaves (one uniform draw per sample of the kinship matrix, from the seed)",
      sib_out == c("S1", "S2")[which.min(dr[c("S1", "S2")])] && abs(su$removed$draw[2] - dr[[sib_out]]) < 1e-12)
set.seed(99); r_before <- runif(3); set.seed(99); invisible(tie_draws(ids_u, 5)); r_after <- runif(3)
check("tie_draws leaves the caller's random numbers alone (set.seed(99) then runif gives the same draws around it)", identical(r_before, r_after))
cr_u <- c(S1 = 0.95, S2 = 0.99, C1 = 0.90, F1 = 1, M1 = 1)
su_cr <- select_unrelated(kin_u, 0.0884, call_rate = cr_u)
check("a tie with call rates: the lower call rate goes (S1, 0.95 against 0.99), whatever the seed",
      identical(su_cr$removed$iid, c("C1", "S1")) && "S2" %in% su_cr$kept && grepl("the lowest call rate goes \\(0.9500; the others 0.9900\\)", su_cr$removed$rule[2]) &&
      all(vapply(1:20, function(sd) identical(select_unrelated(kin_u, 0.0884, call_rate = cr_u, seed = sd)$removed$iid, c("C1", "S1")), NA)))
check("equal call rates: the seeded random pick decides (not the ID), and says so",
      grepl("equal call rate \\(0.9900\\): the seeded random pick", select_unrelated(kin_u, 0.0884, call_rate = c(S1 = 0.99, S2 = 0.99))$removed$rule[2]))
perm <- c(7, 3, 10, 1, 5, 9, 2, 8, 4, 6)
check("deterministic for a fixed seed: the same set and table from another row / column order, and again on a second run",
      identical(select_unrelated(kin_u[perm, perm], 0.0884), su) && identical(select_unrelated(kin_u, 0.0884), su) &&
      identical(select_unrelated(kin_u[perm, perm], 0.0884, call_rate = cr_u[c(5, 2, 4, 1, 3)]), su_cr))
# Ten independent sib pairs: every pair is a tie, so the seed alone decides which member of each goes
ids_p <- sprintf("P%02d%s", rep(1:10, each = 2), c("a", "b"))
kin_p <- diag(0.5, 20); dimnames(kin_p) <- list(ids_p, ids_p)
for (i in 1:10) { kin_p[2 * i - 1, 2 * i] <- kin_p[2 * i, 2 * i - 1] <- 0.25 }
gone <- function(sd) select_unrelated(kin_p, 0.0884, seed = sd)$removed$iid
g1 <- gone(1)
check("ten sib pairs, seed 1: one of each pair goes; seed 1 again: the same ten; seeds 2..6: a different set each time",
      length(g1) == 10L && identical(gone(1), g1) && all(vapply(2:6, function(sd) !identical(sort(gone(sd)), sort(g1)), NA)))
second <- vapply(1:200, function(sd) sum(grepl("b$", gone(sd))), 0)
check(sprintf("not the ID: over 200 seeds the later ID ('b') of a pair goes %.1f %% of the time (about half; the rule before 1 Dec 2026 always took it)",
              100 * mean(second) / 10), abs(mean(second) / 10 - 0.5) < 0.05)
ids_rn <- sub("^P", "Z_", ids_p); kin_rn <- kin_p; dimnames(kin_rn) <- list(ids_rn, ids_rn)
check("the draws follow the samples, not their names: renaming every ID (same byte order) removes the same positions",
      identical(match(gone(7), ids_p), match(select_unrelated(kin_rn, 0.0884, seed = 7)$removed$iid, ids_rn)))
su3 <- select_unrelated(kin_u, 0.0442)
check("threshold 0.0442 (3rd degree or closer): the cousins lose one too, and so does the 0.0884 pair; U1 stays",
      su3$removed$iid[1] == "C1" && nrow(su3$removed) == 4L &&
      sum(su3$removed$iid %in% c("K1", "K2")) == 1 && sum(su3$removed$iid %in% c("B1", "B2")) == 1 && sum(su3$removed$iid %in% c("S1", "S2")) == 1 &&
      "U1" %in% su3$kept && length(su3$kept) == 6L)
check("candidates (RL-1): a sample not in the analysis (here S1) is not chosen from, and costs its relative nothing (S2 stays)",
      identical(select_unrelated(kin_u, 0.0884, candidates = setdiff(ids_u, "S1"))$removed$iid, "C1"))
check("the rule never sees a phenotype: select_unrelated takes the kinship, the call rates, the candidates and the seed only",
      identical(names(formals(select_unrelated)), c("kin", "thresh", "call_rate", "candidates", "seed")))
check("the auto switch: 5 of 100 removed (5 %, at most SURVIVAL_REMOVED_WARN_SHARE 0.05) -> unrelated; 6 of 100 -> frailty; 3 of 60 (5 % again) -> unrelated",
      relatedness_primary(5, 100, 0.05, "auto") == "unrelated" && relatedness_primary(6, 100, 0.05, "auto") == "frailty" &&
      relatedness_primary(3, 60, 0.05, "auto") == "unrelated" && relatedness_primary(4, 60, 0.05, "auto") == "frailty")
check("... unrelated (explicit) stays unrelated whatever the share; an analysis with no candidate is unrelated (nothing is fitted)",
      relatedness_primary(60, 100, 0.05, "unrelated") == "unrelated" && relatedness_primary(0, 0, 0.05, "auto") == "unrelated")
check("... the reason says the share and the rule: '6 of 100 candidates (6.00 %) would leave ..., more than SURVIVAL_REMOVED_WARN_SHARE 0.05 (5.00 %)'",
      grepl("^SURVIVAL_RELATEDNESS=auto: 6 of 100 candidates \\(6.00 %\\) would leave the unrelated set at kinship > 0.0884, more than SURVIVAL_REMOVED_WARN_SHARE 0.05 \\(5.00 %\\): the primary model is the Cox frailty model",
            relatedness_reason("auto", "frailty", 6, 100, 0.05, 0.0884)) &&
      grepl("5 of 100 candidates \\(5.00 %\\) leave the unrelated set at kinship > 0.0884, at most SURVIVAL_REMOVED_WARN_SHARE 0.05", relatedness_reason("auto", "unrelated", 5, 100, 0.05, 0.0884)))
dec_f <- tempfile(fileext = ".tsv")
writeLines(c("## seed=20261201", "## sample_subset=none", "## het_exclude=outliers", "## threshold=0.0884",
             "analysis\tn_candidates\tn_removed\tn_kept\tshare_removed\tprimary\tkept_file\treason",
             "EUR\t100\t2\t98\t0.02\tunrelated\tunrelated.EUR.kept.txt\tSURVIVAL_RELATEDNESS=auto: 2 of 100",
             "AFR\t50\t5\t45\t0.1\tfrailty\tunrelated.AFR.kept.txt\tSURVIVAL_RELATEDNESS=auto: 5 of 50"), dec_f)
de <- read_relatedness_decision(dec_f, "EUR"); da <- read_relatedness_decision(dec_f, "AFR")
check("read_relatedness_decision: the analysis's row (EUR unrelated, AFR frailty, share, kept list next to the table) and the table's '##' values",
      de$primary == "unrelated" && da$primary == "frailty" && da$share == 0.1 && de$kept_file == file.path(dirname(dec_f), "unrelated.EUR.kept.txt") &&
      de$meta[["seed"]] == "20261201" && inherits(try(read_relatedness_decision(dec_f, "AMR"), silent = TRUE), "try-error"))
check("decision_matches: the same subset, heterozygosity rule and threshold -> NULL; another subset or rule -> what differs",
      is.null(decision_matches(de, NULL, "outliers", 0.0884)) && grepl("SAMPLE_SUBSET none there, mrd=1 here", decision_matches(de, "mrd=1", "outliers")) &&
      grepl("heterozygosity outliers 'outliers' there, 'none' here", decision_matches(de, NULL, "none")))
ok_k <- check_unrelated(kin_u, su$kept, 0.0884); bad_k <- check_unrelated(kin_u, c(su$kept, setdiff(c("S1", "S2"), su$kept)), 0.0884); off_k <- check_unrelated(kin_u, c(su$kept, "ZZ9"), 0.0884)
check("check_unrelated: PASS on the kept set; FAIL naming the pair when a related sample is added back (S1-S2, 0.25); FAIL on a sample not in the kinship",
      ok_k$ok && !bad_k$ok && grepl("S1-S2 \\(0.2500\\)", bad_k$message) && !off_k$ok && grepl("not in the kinship matrix, e.g. ZZ9", off_k$message))
check("pairs_by_degree: three 1st-degree pairs (0.25), one at 0.0884 (2nd), the cousins (3rd)",
      identical(unname(pairs_by_degree(kin_u)), c(0L, 3L, 1L, 1L)))
k_grm <- kin_u * 2
check("as_kinship refuses the GRM's scale (diagonal ~1), an asymmetric matrix and missing values",
      inherits(try(as_kinship(k_grm), silent = TRUE), "try-error") &&
      inherits(try(as_kinship({ x <- kin_u; x["S1", "S2"] <- 0.3; x }), silent = TRUE), "try-error") &&
      inherits(try(as_kinship({ x <- kin_u; x["S1", "S2"] <- x["S2", "S1"] <- NA; x }), silent = TRUE), "try-error"))
check("kin_degree_label: 0.0884 = 2nd degree or closer, 0.0442 = 3rd degree or closer",
      kin_degree_label(0.0884) == "2nd degree or closer" && kin_degree_label(0.0442) == "3rd degree or closer")
check("read_kept: '#' lines skipped; an empty list is refused unless the analysis had no candidate",
      { f <- tempfile(); writeLines(c("# header", "A", "B"), f); identical(read_kept(f), c("A", "B")) } &&
      { f2 <- tempfile(); writeLines("# no candidate", f2); inherits(try(read_kept(f2), silent = TRUE), "try-error") && identical(read_kept(f2, allow_empty = TRUE), character(0)) })

# --- the study term of the survival models (decided 1 Dec 2026; bin/study_term.R) -----------------------------
source(file.path(here, "..", "bin", "qc_assert.R"))     # expand_factor_covariates (the covariate form's indicators)
source(file.path(here, "..", "bin", "study_term.R"))
err <- function(expr) tryCatch({ force(expr); "no error" }, error = function(e) conditionMessage(e))
# enrolment periods: both ends included, so a year-only period 2000-2004 is five years
check("parse_period: 2004 starts at 2004 and ends at 2005; 2004-06 is 2004 + 5/12 .. 2004 + 6/12; an ISO date is its own day (leap years counted)",
      identical(parse_period(c("2004", "2004-06")), c(2004, 2004 + 5 / 12)) && identical(parse_period(c("2004", "2004-06"), end = TRUE), c(2005, 2004.5)) &&
      abs(parse_period("2004-12-31", end = TRUE) - 2005) < 1e-12 && abs(parse_period("2003-12-31", end = TRUE) - 2004) < 1e-12 &&
      abs(parse_period("2004-03-01") - (2004 + 60 / 366)) < 1e-12)
check("parse_period: NA for 2004-13, 2003-02-30, 04, 2004/06/30 and text",
      all(is.na(parse_period(c("2004-13", "2003-02-30", "04", "2004/06/30", "spring 2004")))))
TP <- tempfile(fileext = ".tsv")
writeLines(c("# enrolment periods (a comment)", "study_group\tenrol_start\tenrol_end\tnote", "COG_P9900\t1996\t2000\tP9900 series",
             "", "SJ_TXV\t2000-01-01\t2007-12-31\t"), TP)
pt <- read_study_periods(TP)
check("read_study_periods: '#' comments and blank lines skipped, an extra column ignored, years and dates in one table",
      identical(pt$study_group, c("COG_P9900", "SJ_TXV")) && identical(pt$start, c(1996, 2000)) && identical(pt$end, c(2001, 2008)) &&
      identical(pt$start_txt, c("1996", "2000-01-01")) && identical(pt$line, c(3L, 5L)))
writeLines(c("study_group\tenrol_start\tenrol_end", "A\t2000\t2004", "A\t2001\t2002", "B\t20080\t2012-02-30", "C\t2005\t2001"), TP)
m_bad <- err(read_study_periods(TP))
writeLines("study_group\tenrol_start", TP); m_col <- err(read_study_periods(TP))
writeLines("study_group\tenrol_start\tenrol_end", TP); m_none <- err(read_study_periods(TP))
check("read_study_periods refuses, naming the line: a value that is no year or date, a period ending before it starts, a group listed twice, a missing column, no row, no file",
      grepl("line 4: enrol_start '20080' is not a year", m_bad) && grepl("line 4: enrol_end '2012-02-30' is not a year", m_bad) &&
      grepl("line 5: C ends \\(2001\\) before it starts \\(2005\\)", m_bad) && grepl("A is listed twice \\(lines 2, 3\\)", m_bad) &&
      grepl("no column enrol_end", m_col) && grepl("lists no study group", m_none) && grepl("does not exist", err(read_study_periods(tempfile()))))
# the merge rule on synthetic study groups
PER <- function(...) { x <- rbind(...)
    data.frame(study_group = x[, 1], start = parse_period(x[, 2]), end = parse_period(x[, 3], end = TRUE), start_txt = x[, 2], end_txt = x[, 3], stringsAsFactors = FALSE) }
mg <- merge_study_groups(c(A = 3L, B = 20L, C = 30L), c(A = 30L, B = 200L, C = 300L), PER(c("A", "2000", "2004"), c("B", "2003", "2010"), c("C", "2008", "2012")), 10)
check("overlap: A (3 events, 2000-2004) goes into B, which it overlaps by 2 years (C, 2008-2012, not at all); the merged period is the span, 2000-2010",
      identical(unname(mg$map), c("A+B", "A+B", "C")) && nrow(mg$log) == 1 && mg$log$into == "B" && mg$log$overlap_years == 2 && is.na(mg$log$gap_years) &&
      mg$log$merged_events == 3 && mg$log$into_events == 20 && mg$log$new_events == 23 && mg$log$new_period == "2000 to 2010" &&
      identical(mg$groups$events, c(23L, 30L)) && identical(mg$groups$n, c(230L, 300L)))
mg <- merge_study_groups(c(A = 3L, B = 20L, C = 25L), NULL, PER(c("A", "2000", "2002"), c("B", "2005", "2008"), c("C", "2010", "2015")), 10)
check("no overlap: A (2000-2002) goes to the nearest period in time, B (gap 2 years; C is 7 away); the log has the gap, no overlap",
      mg$log$into == "B" && mg$log$gap_years == 2 && is.na(mg$log$overlap_years) && grepl("no overlap: the nearest in time \\(gap 2 years\\)", mg$log$rule))
mg <- merge_study_groups(c(A = 4L, B = 4L, C = 30L), NULL, PER(c("A", "2000", "2005"), c("B", "2001", "2002"), c("C", "2000", "2010")), 10, "years")
check("years: a tie on the fewest events (A and B, 4 each): the shorter period (B, 2 years) goes first, into A (the closer midpoint of A and C, both overlapping it by 2 years)",
      mg$log$merged[1] == "B" && mg$log$into[1] == "A" && grepl("tied with A: then the shorter period", mg$log$rule[1]) && grepl("tied with C: then the closer midpoint", mg$log$rule[1]))
mg <- merge_study_groups(c(A = 4L, B = 4L, C = 30L), NULL, PER(c("A", "2000", "2005"), c("B", "2001", "2002"), c("C", "2000", "2010")), 10)
check("share (the default): the same 2 years of overlap are a third of A's span with B (2000-2005) and 2/11 of C's (2000-2010): into A outright, no tie",
      mg$log$into[1] == "A" && mg$log$overlap_share[1] == 0.333 && mg$log$overlap_years[1] == 2 && !grepl("tied with C", mg$log$rule[1]) &&
      grepl("overlaps it the most as a share of their combined span \\(0.33\\)", mg$log$rule[1]) && identical(mg$overlap, "share"))
mg <- merge_study_groups(c(A = 4L, B = 30L, C = 20L), NULL, PER(c("A", "2005", "2005"), c("B", "2003", "2005"), c("C", "2005", "2007")), 10)
mg2 <- merge_study_groups(c(A = 4L, C = 20L, B = 20L), NULL, PER(c("A", "2005", "2005"), c("B", "2003", "2005"), c("C", "2005", "2007")), 10)
check("the same overlap and midpoint distance: the group with fewer events (C, 20 against 30); the same events too: the name (B)",
      mg$log$into == "C" && grepl("then fewer events", mg$log$rule) && mg2$log$into == "B" && grepl("then the name", mg2$log$rule))
mg <- merge_study_groups(c(A = 1L, B = 5L, C = 30L, D = 30L), NULL,
                         PER(c("A", "2000", "2000"), c("B", "2000", "2008"), c("C", "2008", "2012"), c("D", "1995", "1999")), 10)
check("a chain: A (1 event) into B; A+B (6 events) is still below 10 and goes on, with the span 2000-2008 overlapping C by a year (A's own year would have gone to D); the log keeps both steps",
      nrow(mg$log) == 2 && mg$log$merged[2] == "A+B" && mg$log$merged_events[2] == 6 && mg$log$into[2] == "C" && mg$log$overlap_years[2] == 1 &&
      mg$log$new_group[2] == "A+B+C" && mg$log$new_events[2] == 36 && identical(unname(mg$map), c("A+B+C", "A+B+C", "A+B+C", "D")))
mg <- merge_study_groups(c(A = 0L, B = 15L, C = 12L), NULL, PER(c("A", "2005", "2006"), c("B", "2000", "2005"), c("C", "2006", "2010")), 10)
check("a study group with 0 events goes first (into C: the same 1-year overlap as B, a larger share of the combined span, 1/6 against 1/7)",
      mg$log$merged == "A" && mg$log$merged_events == 0 && mg$log$into == "C" && nrow(mg$groups) == 2)
mg <- merge_study_groups(c(A = 2L, B = 3L, C = 1L), NULL, PER(c("A", "2000", "2004"), c("B", "2003", "2010"), c("C", "2008", "2012")), 10)
check("fewer events than the minimum in all: merged until one group is left (A+B+C, 6 events), and the merging stops there",
      nrow(mg$groups) == 1 && mg$groups$events == 6 && nrow(mg$log) == 2)
mg <- merge_study_groups(c(A = 12L, B = 20L), NULL, NULL, 10)
mg1 <- merge_study_groups(c(REDIAL = 3L), NULL, NULL, 10)
check("no group below the minimum, or one group only (below it): no merge, no enrolment period needed, an empty log",
      !mg$needed && nrow(mg$log) == 0 && identical(unname(mg$map), c("A", "B")) && !mg1$needed && nrow(mg1$log) == 0 && mg1$groups$group == "REDIAL")
# this study's periods (config/study_periods.tsv, 2 Dec 2026): REDIAL's 2000-2025 covers every trial's whole enrolment
SP <- read_study_periods(file.path(here, "..", "config", "study_periods.tsv"))
ev_txv <- c(COG_P9900 = 40L, COG_AALL0232_0331 = 60L, SJ_TXV = 4L, REDIAL = 30L)
m_sh <- merge_study_groups(ev_txv, NULL, SP, 10); m_yr <- merge_study_groups(ev_txv, NULL, SP, 10, "years")
check("this study's periods: SJ_TXV with 4 events joins COG_P9900 by share (4.92 of 7.67 years = 0.641), REDIAL by years (7.42 years, a share of 0.285)",
      m_sh$log$into == "COG_P9900" && m_sh$log$overlap_share == 0.641 && m_sh$log$overlap_years == 4.92 &&
      m_yr$log$into == "REDIAL" && m_yr$log$overlap_years == 7.42 && m_yr$log$overlap_share == 0.285)
m_afr <- merge_study_groups(c(COG_P9900 = 7L, COG_AALL0232_0331 = 30L, SJ_TXV = 5L, REDIAL = 40L), NULL, SP, 10)
m_afr_yr <- merge_study_groups(c(COG_P9900 = 7L, COG_AALL0232_0331 = 30L, SJ_TXV = 5L, REDIAL = 40L), NULL, SP, 10, "years")
check("... SJ_TXV (5) and COG_P9900 (7) both short: by share one merge, the two early-2000s trials together (12 events); by years both go into REDIAL",
      nrow(m_afr$log) == 1 && m_afr$log$new_group == "COG_P9900+SJ_TXV" && m_afr$log$new_events == 12 &&
      identical(m_afr_yr$log$into, c("REDIAL", "REDIAL+SJ_TXV")))
check("an overlap measure other than share or years is refused",
      grepl("overlap must be share or years", err(merge_study_groups(ev_txv, NULL, SP, 10, "jaccard"))) &&
      grepl("overlap must be share or years", err(study_groups_for(rep(c("A", "B"), 10), rep(0, 20), 10, NULL, "both"))))
check("the rule is deterministic: the same groups in another order give the same merges",
      identical(merge_study_groups(c(C = 30L, A = 3L, B = 20L), NULL, PER(c("B", "2003", "2010"), c("C", "2008", "2012"), c("A", "2000", "2004")), 10)$log$new_group, "A+B"))
# one analysis: events per study group among its samples; the periods read only when a merge is needed; refusals
sg <- rep(c("COG_P9900", "SJ_TXV", "REDIAL"), times = c(60, 40, 20)); evs <- c(rep(c(1, 0), 30), rep(c(1, 0), 20), c(1, 1, rep(0, 18)))
m_noper <- err(study_groups_for(sg, evs, 10, NULL))
writeLines(c("study_group\tenrol_start\tenrol_end", "COG_P9900\t1996\t2000", "SJ_TXV\t2000\t2007"), TP); m_norow <- err(study_groups_for(sg, evs, 10, TP))
check("a merge needed and no periods table: refused, naming the study group and its events, and saying the groups are never merged by another rule",
      grepl("the study groups need merging \\(MIN_EVENTS_PER_STUDY 10: REDIAL has 2 event\\(s\\)\\), and no enrolment periods were given: set STUDY_PERIODS", m_noper) &&
      grepl("never merged by another rule", m_noper))
check("... and a periods table without a row for REDIAL: refused, naming REDIAL", grepl("has no row for REDIAL", m_norow) && grepl("never merged by another rule", m_norow))
writeLines(c("study_group\tenrol_start\tenrol_end", "COG_P9900\t1996\t2000", "SJ_TXV\t2000\t2007", "REDIAL\t2006\t2012"), TP)
st3 <- study_groups_for(sg, evs, 10, TP)
check("with the periods: REDIAL (2 events) merged into SJ_TXV (2 years of overlap); each sample's group; samples and events per group",
      identical(unname(st3$study_events[c("COG_P9900", "REDIAL", "SJ_TXV")]), c(30L, 2L, 20L)) && identical(table(st3$level)[["SJ_TXV+REDIAL"]], 60L) &&
      identical(st3$groups$events, c(30L, 22L)) && st3$log$overlap_years == 2 && grepl("1 merge at MIN_EVENTS_PER_STUDY=10", study_groups_line(st3)))
check("no merge needed: the periods table is not read (a missing file is no problem)",
      nrow(study_groups_for(sg[1:100], evs[1:100], 10, "/nonexistent/periods.tsv")$log) == 0)
TW <- tempfile(); write_study_tables(TW, st3, "AFR", "os", "strata")
gt <- read.delim(paste0(TW, ".study_groups.tsv"), colClasses = "character"); lt <- read.delim(paste0(TW, ".study_merges.tsv"))
check("the tables next to the results: one row per study group with its group, and one row per merge (stratum, trait, merged, into, overlap, events before and after)",
      nrow(gt) == 3 && identical(gt$group[gt$study_group == "REDIAL"], "SJ_TXV+REDIAL") && identical(gt$enrol_start[gt$study_group == "REDIAL"], "2006") &&
      nrow(lt) == 1 && identical(names(lt)[1:7], c("STRATUM", "TRAIT", "step", "merged", "merged_events", "merged_period", "into")) &&
      lt$merged == "REDIAL" && lt$into == "SJ_TXV" && lt$overlap_years == 2 && lt$new_events == 22)
# the design of each form; then a small synthetic Cox check: both forms run, and the strata form is survival::coxph(... + strata())
set.seed(41); ns <- 300
study <- sample(c("S1", "S2", "S3"), ns, TRUE, prob = c(0.5, 0.3, 0.2)); age_s <- runif(ns, 1, 18); g_s <- rbinom(ns, 2, 0.3)
shape <- c(S1 = 0.7, S2 = 1, S3 = 1.6)[study]; scale <- c(S1 = 0.05, S2 = 0.12, S3 = 0.03)[study]      # baselines that are not proportional
t_s <- (rexp(ns) / (scale * exp(0.4 * g_s + 0.02 * age_s)))^(1 / shape); c_s <- runif(ns, 0, 25); tm_s <- pmin(t_s, c_s); ev_s2 <- as.integer(t_s <= c_s)
ds <- study_term_design(study, "strata", "study_group"); dc <- study_term_design(study, "covariate", "study_group")
check("study_term_design: strata = the study groups (crossed with --cox_strata when given); covariate = 0/1 indicators against the largest group (S1); one group: nothing added",
      identical(ds$strata, study) && is.null(ds$X) && identical(dc$names, c("study_group_S2", "study_group_S3")) && is.null(dc$strata) &&
      grepl("^study_group:S1 \\(largest\\)", dc$header) && identical(study_term_design(study, "strata", cox_strata = rep(1:2, length.out = ns))$strata[1:2], paste(c(1, 2), study[1:2], sep = " x ")) &&
      is.null(study_term_design(rep("S1", 10), "covariate")$X) && is.null(study_term_design(rep("S1", 10), "strata")$strata))
Xa <- matrix(age_s, ncol = 1, dimnames = list(NULL, "age"))
f0s <- coxph(Surv(tm_s, ev_s2) ~ age_s + strata(study), ties = "breslow")
ops_st <- cox_ops(tm_s, ev_s2, as.numeric(f0s$linear.predictors), Xa, strata = ds$strata)
r_st <- test_variant_tractor(list(), list(EUR = g_s), list(EUR = rep(2, ns)), ops_st, "EUR", "EUR", mac_min = 1)
f1s <- coxph(Surv(tm_s, ev_s2) ~ age_s + g_s + strata(study), ties = "breslow", init = c(coef(f0s), 0), control = coxph.control(iter.max = 0))
check(sprintf("strata form: the score statistic of the SNP (%.6f) is coxph(Surv ~ age + SNP + strata(study))'s (%.6f)", r_st$joint$stat, f1s$score),
      abs(r_st$joint$stat - f1s$score) < 1e-6)
Xc <- cbind(Xa, dc$X)
f0c <- coxph(Surv(tm_s, ev_s2) ~ Xc, ties = "breslow")
ops_cv <- cox_ops(tm_s, ev_s2, as.numeric(f0c$linear.predictors), Xc, strata = dc$strata)
r_cv <- test_variant_tractor(list(), list(EUR = g_s), list(EUR = rep(2, ns)), ops_cv, "EUR", "EUR", mac_min = 1)
f1c <- coxph(Surv(tm_s, ev_s2) ~ age_s + factor(study) + g_s, ties = "breslow", init = c(coef(f0c), 0), control = coxph.control(iter.max = 0))
check(sprintf("covariate form: the score statistic (%.6f) is coxph(Surv ~ age + factor(study) + SNP)'s (%.6f); both forms give a finite p, and they differ (%.3g vs %.3g)",
              r_cv$joint$stat, f1c$score, r_st$joint$p, r_cv$joint$p),
      abs(r_cv$joint$stat - f1c$score) < 1e-6 && is.finite(r_st$joint$p) && is.finite(r_cv$joint$p) && abs(r_st$joint$stat - r_cv$joint$stat) > 1e-6)
fit_st <- coxph(Surv(tm_s, ev_s2) ~ age_s + g_s + strata(study), ties = "breslow")
check(sprintf("strata form: the one-step log HR of the SNP (%.4f) is close to coxph's fitted one with strata() (%.4f), the true 0.4 within 2 SE",
              r_st$total$beta, coef(fit_st)[["g_s"]]),
      abs(r_st$total$beta - coef(fit_st)[["g_s"]]) < 0.05 && abs(coef(fit_st)[["g_s"]] - 0.4) < 2 * sqrt(vcov(fit_st)["g_s", "g_s"]))
jr_st <- joint_refit(list(type = "cox", time = tm_s, event = ev_s2, strata = ds$strata, X = Xa), NULL, cbind(g_s), firth = FALSE)
lr_st <- 2 * (fit_st$loglik[2] - coxph(Surv(tm_s, ev_s2) ~ age_s + strata(study), ties = "breslow")$loglik[2])
check(sprintf("strata form, the refit of top hits: the likelihood-ratio statistic (%.5f) is coxph's with strata() (%.5f)", jr_st$stat, lr_st),
      jr_st$method == "lrt" && abs(jr_st$stat - lr_st) < 1e-6)
ev_m <- ev_s2; ev_m[study == "S3"] <- c(1, 1, rep(0, sum(study == "S3") - 2))      # S3 down to 2 events: merged
per_s <- PER(c("S1", "1996", "2002"), c("S2", "2000", "2006"), c("S3", "2005", "2010"))
stm <- merge_study_groups(vapply(c("S1", "S2", "S3"), function(s) sum(ev_m[study == s] == 1L), 0L), NULL, per_s, 10)
lev_m <- unname(stm$map[study])
f0m <- coxph(Surv(tm_s, ev_m) ~ age_s + strata(lev_m), ties = "breslow")
r_m <- test_variant_tractor(list(), list(EUR = g_s), list(EUR = rep(2, ns)), cox_ops(tm_s, ev_m, as.numeric(f0m$linear.predictors), Xa,
                            strata = study_term_design(lev_m, "strata")$strata), "EUR", "EUR", mac_min = 1)
f1m <- coxph(Surv(tm_s, ev_m) ~ age_s + g_s + strata(lev_m), ties = "breslow", init = c(coef(f0m), 0), control = coxph.control(iter.max = 0))
check(sprintf("after a merge (S3, 2 events, into S2: 2 years of overlap): the strata form on the merged groups is coxph's with strata(merged) (%.6f vs %.6f)", r_m$joint$stat, f1m$score),
      identical(stm$log$into, "S2") && abs(r_m$joint$stat - f1m$score) < 1e-6)
sbs <- study_side_by_side(data.table::data.table(STRATUM = "AFR", CHR = "1", POS = 1:3, ID = c("a", "b", "c"), REF = "A", ALT = "G", N = 10L, MAC_STRATUM = 5, EAF = 0.1,
                                                 BETA_TOTAL = c(0.2, -0.1, NA), SE_TOTAL = 0.1, P_TOTAL = c(1e-6, 0.3, NA), P_JOINT = 0.2, TESTABLE_TOTAL = 1L),
                          data.table::data.table(ID = c("a", "b", "c"), BETA_TOTAL = c(0.25, 0.05, NA), SE_TOTAL = 0.1, P_TOTAL = c(1e-5, 0.6, NA), P_JOINT = 0.3), "strata")
check("study_side_by_side: the main form's columns first (_STUDY_STRATA), then the other's (_STUDY_COVARIATE); SAME_DIRECTION yes / no / NA",
      identical(names(sbs)[10:17], c("BETA_TOTAL_STUDY_STRATA", "SE_TOTAL_STUDY_STRATA", "P_TOTAL_STUDY_STRATA", "P_JOINT_STUDY_STRATA",
                                     "BETA_TOTAL_STUDY_COVARIATE", "SE_TOTAL_STUDY_COVARIATE", "P_TOTAL_STUDY_COVARIATE", "P_JOINT_STUDY_COVARIATE")) &&
      identical(sbs$SAME_DIRECTION, c("yes", "no", NA)))

# --- the binary traits' relatedness rule (BINARY_RELATEDNESS, 2 Dec 2026): step 1a's binary decision -------------------
check("binary decision: 5 of 100 (5 %) -> unrelated, 6 of 100 -> grm; unrelated mode stays unrelated; none -> none; the survival rule with grm for frailty",
      binary_relatedness_primary(5, 100, 0.05, "auto") == "unrelated" && binary_relatedness_primary(6, 100, 0.05, "auto") == "grm" &&
      binary_relatedness_primary(60, 100, 0.05, "unrelated") == "unrelated" && binary_relatedness_primary(6, 100, 0.05, "none") == "none" &&
      relatedness_primary(6, 100, 0.05, "none") == "none" && relatedness_primary(6, 100, 0.05, "auto") == "frailty")
check("binary reason: names BINARY_RELATEDNESS, the share and the model, with 'the primary model is' as the survival one (readers strip it the same way)",
      grepl("^BINARY_RELATEDNESS=auto: 6 of 100 candidates \\(6.00 %\\) would leave the unrelated set at kinship > 0.0884, more than SURVIVAL_REMOVED_WARN_SHARE 0.05 \\(5.00 %\\): the primary model is the GENESIS logistic mixed model with the GRM, everyone$",
            binary_relatedness_reason("auto", "grm", 6, 100, 0.05, 0.0884)) &&
      sub(": the primary model is .*$", "", binary_relatedness_reason("auto", "unrelated", 5, 100, 0.05, 0.0884)) ==
          "BINARY_RELATEDNESS=auto: 5 of 100 candidates (5.00 %) leave the unrelated set at kinship > 0.0884, at most SURVIVAL_REMOVED_WARN_SHARE 0.05 (5.00 %)" &&
      grepl("no binary trait reads this set", binary_relatedness_reason("none", "none", 1, 10, 0.05, 0.0884)))
dec_b <- tempfile(fileext = ".tsv")
writeLines(c("## seed=20261201", "## binary_mode=auto",
             "analysis\tn_candidates\tn_removed\tn_kept\tshare_removed\tprimary\tkept_file\treason\tbinary_primary\tbinary_reason",
             "EUR\t100\t2\t98\t0.02\tnone\tunrelated.EUR.kept.txt\tno survival trait reads this set\tunrelated\tBINARY_RELATEDNESS=auto: 2 of 100",
             "AFR\t50\t5\t45\t0.1\tnone\tunrelated.AFR.kept.txt\tno survival trait reads this set\tgrm\tBINARY_RELATEDNESS=auto: 5 of 50"), dec_b)
db_e <- read_relatedness_decision(dec_b, "EUR"); db_a <- read_relatedness_decision(dec_b, "AFR")
check("read_relatedness_decision: the binary decision beside the survival one (primary none: no survival trait reads it); a table without the binary columns gives NA",
      db_e$primary == "none" && db_e$binary_primary == "unrelated" && db_a$binary_primary == "grm" && grepl("^BINARY_RELATEDNESS=auto: 5 of 50", db_a$binary_reason) &&
      is.na(read_relatedness_decision(dec_f, "EUR")$binary_primary))

# --- the exact refit of screened variants (the layered rule, 10 Dec 2026) ---------------------------------------------
# What is checked, in plain words: a variant whose smallest calibrated p is below REFIT_SCREEN_P gets a real model fit
# (coxph / glm / lm, or coxme on the frailty route) and its *_EXACT numbers are exactly that fit's; a variant above the
# threshold gets NA and a REFIT_METHOD that says so; nothing the screen wrote changes.
spec_cox <- list(type = "cox", time = tm2v, event = ev2v, strata = NULL, X = X2v)
o_ex <- modifyList(o_base, list(exact = spec_cox, exact_p = 1e-4, exact_ph = TRUE))
t_ex <- system.time(r_ex <- tv2(o_ex))[["elapsed"]]
t_sc <- system.time(tv2(modifyList(o_ex, list(exact_p = 1e-30))))[["elapsed"]]
cat(sprintf("     (timing: one variant screened and refitted %.3f s, the screen alone %.3f s; n = %d, 2 ancestries, Cox)\n", t_ex, t_sc, nv2))
fc <- coxph(Surv(tm2v, ev2v) ~ X2v + la2v + dA2v + dE2v, ties = "breslow")
bc <- coef(fc)[c("dA2v", "dE2v")]; Vc <- fc$var[3:4, 3:4]; sc_c <- sqrt(diag(Vc))
check(sprintf("exact (Cox): screened (the AFR dose effect), refitted with coxph: BETA_AFR_EXACT %.4f = coxph's %.4f (one-step BETA_AFR %.4f), SE and Wald p too",
              r_ex$exact$beta[["AFR"]], bc[[1]], r_ex$marginal$AFR$beta),
      isTRUE(r_ex$exact$refitted) && grepl("^screened", r_ex$exact$method) && grepl("tractor: coxph;", r_ex$exact$method) &&
      max(abs(r_ex$exact$beta[c("AFR", "EUR")] - bc)) < 1e-8 && max(abs(r_ex$exact$se[c("AFR", "EUR")] - sc_c)) < 1e-8 &&
      max(abs(r_ex$exact$p[c("AFR", "EUR")] - 2 * pnorm(-abs(bc / sc_c)))) < 1e-12)
check("exact (Cox): P_JOINT_LRT_EXACT equals joint_refit()'s likelihood-ratio p (the same full vs reduced models)",
      abs(r_ex$exact$p_joint - joint_refit(rd2v, cbind(la2v), cbind(dA2v, dE2v), firth = FALSE)$p) < 1e-10)
Cc <- cbind(-1, 1); Qc <- as.numeric((Cc %*% bc)^2 / (Cc %*% Vc %*% t(Cc)))
check("exact (Cox): P_HET_EXACT is the Wald Q of BETA_EUR_EXACT - BETA_AFR_EXACT with their covariance, 1 df",
      abs(r_ex$exact$p_het - pchisq(Qc, 1, lower.tail = FALSE)) < 1e-10)
ft <- coxph(Surv(tm2v, ev2v) ~ X2v + I(dA2v + dE2v), ties = "breslow")
check("exact (Cox): BETA_TOTAL_EXACT / SE_TOTAL_EXACT = coxph of the total dose and the covariates (no local-ancestry term, as P_TOTAL)",
      abs(r_ex$exact$total$beta - coef(ft)[[2]]) < 1e-8 && abs(r_ex$exact$total$se - sqrt(ft$var[2, 2])) < 1e-8)
zt <- cox.zph(fc)$table
check(sprintf("exact (Cox): P_PH_AFR %.3f, P_PH_EUR %.3f, P_PH_GLOBAL %.3f are cox.zph's, each in [0, 1]; P_PH_TOTAL from the total-dose fit",
              r_ex$exact$ph[["AFR"]], r_ex$exact$ph[["EUR"]], r_ex$exact$ph_global),
      abs(r_ex$exact$ph[["AFR"]] - zt["dA2v", "p"]) < 1e-10 && abs(r_ex$exact$ph_global - zt["GLOBAL", "p"]) < 1e-10 &&
      all(c(r_ex$exact$ph[c("AFR", "EUR")], r_ex$exact$ph_global, r_ex$exact$ph_total) >= 0 & c(r_ex$exact$ph[c("AFR", "EUR")], r_ex$exact$ph_global, r_ex$exact$ph_total) <= 1))
# the screen's columns, row by row, with and without the refit: identical (the new columns only follow them)
vi_ex <- list(CHR = "22", POS = 1L, ID = "22:1:A:G", REF = "A", ALT = "G")
row_old <- result_row(vi_ex, r_on, c("AFR", "EUR"), "LAT1")
row_new <- result_row(vi_ex, r_ex, c("AFR", "EUR"), "LAT1", exact_cols = exact_layout(o_ex))
new_cols <- c("BETA_AFR_EXACT", "SE_AFR_EXACT", "P_AFR_EXACT", "BETA_EUR_EXACT", "SE_EUR_EXACT", "P_EUR_EXACT",
              "BETA_TOTAL_EXACT", "SE_TOTAL_EXACT", "P_TOTAL_EXACT", "P_JOINT_LRT_EXACT", "P_HET_EXACT",
              "P_PH_AFR", "P_PH_EUR", "P_PH_TOTAL", "P_PH_GLOBAL", "REFIT_N_EVENTS_CARRIER", "REFIT_METHOD")
check("exact: every column the screen wrote keeps its place and its value exactly (identical()); the new ones follow, in the documented order",
      identical(row_new[names(row_old)], row_old) && identical(names(row_new), c(names(row_old), new_cols)) &&
      row_new$BETA_AFR_EXACT == r_ex$exact$beta[["AFR"]] && row_new$BETA_AFR == r_on$marginal$AFR$beta)
r_ns <- tv2(modifyList(o_ex, list(exact_p = 1e-30)))
row_ns <- result_row(vi_ex, r_ns, c("AFR", "EUR"), "LAT1", exact_cols = exact_layout(o_ex))
check(sprintf("exact: above the threshold the variant is not refitted: every *_EXACT and P_PH_* NA, REFIT_METHOD '%s'", substr(row_ns$REFIT_METHOD, 1, 40)),
      grepl("^not screened \\(smallest of P_TOTAL, P_<anc>, P_JOINT_ACAT", row_ns$REFIT_METHOD) &&
      all(is.na(unlist(row_ns[setdiff(new_cols, c("REFIT_METHOD", "REFIT_N_EVENTS_CARRIER"))]))) && !isTRUE(r_ns$exact$refitted))
row_off <- result_row(vi_ex, tv2(modifyList(o_ex, list(exact_p = 0))), c("AFR", "EUR"), "LAT1", exact_cols = exact_layout(o_ex))
check("exact: REFIT_SCREEN_P = 0 switches it off, said in REFIT_METHOD; the columns are still there (one layout per run)",
      row_off$REFIT_METHOD == "off (REFIT_SCREEN_P = 0)" && is.na(row_off$BETA_AFR_EXACT) && identical(names(row_off), names(row_new)))
check("exact: a route with no refit says so for the screened variants (type none), and type off says so for all",
      grepl("^screened .*; not refitted: no GLMM", tv2(modifyList(o_ex, list(exact = list(type = "none", why = "no GLMM"))))$exact$method) &&
      identical(tv2(modifyList(o_ex, list(exact = list(type = "off", why = "SURVIVAL_RELATEDNESS=spagrm"))))$exact$method, "off: SURVIVAL_RELATEDNESS=spagrm"))
# Firth: a rare AFR allele whose few carriers mostly had events: fewer carrier events than firth_events -> the penalized fit
set.seed(36); dAr <- integer(nv2); car <- which(la2v > 0)[1:12]; dAr[car] <- 1L
r_fi <- test_variant_tractor(list(AFR = la2v), list(AFR = dAr, EUR = dE2v), list(AFR = la2v, EUR = 2 - la2v), ops2v, c("AFR", "EUR"), "EUR", 5,
                             modifyList(o_ex, list(exact_p = 1)))
ff <- cox_fit_firth(tm2v, ev2v, cbind(X2v, la2v, dAr, dE2v), firth = TRUE)
check(sprintf("exact (Cox, Firth): %d carrier events < 10 -> 'coxph Firth (... carrier events < 10)', BETA_AFR_EXACT %.4f = cox_fit_firth's %.4f; the PH check at the Firth estimate",
              as.integer(r_fi$exact$n_ev), r_fi$exact$beta[["AFR"]], ff$beta[3]),
      grepl("tractor: coxph Firth \\([0-9]+ carrier events < 10\\)", r_fi$exact$method) && abs(r_fi$exact$beta[["AFR"]] - ff$beta[3]) < 1e-5 &&
      is.finite(r_fi$exact$se[["AFR"]]) && r_fi$exact$ph[["AFR"]] >= 0 && r_fi$exact$ph[["AFR"]] <= 1)
# Cox strata: the null's strata enter the refit as strata() (one baseline per level)
st2v <- rep(c("a", "b", "c"), length.out = nv2)
r_st <- tv2(modifyList(o_ex, list(exact = modifyList(spec_cox, list(strata = st2v)))))
fcs <- coxph(Surv(tm2v, ev2v) ~ X2v + la2v + dA2v + dE2v + strata(st2v), ties = "breslow")
check("exact (Cox) with the null's strata: equals coxph(... + strata()) (a baseline per level, not factor covariates)",
      max(abs(r_st$exact$beta[c("AFR", "EUR")] - coef(fcs)[c("dA2v", "dE2v")])) < 1e-8)
# binary: glm; a logistic null without a GRM written as null_ops (P y = y - mu, D'PD = D'WD projected on the covariates)
set.seed(37); yb <- rbinom(nv2, 1, plogis(-0.5 + 0.5 * dA2v + 0.3 * X2v[, 1]))
gb0 <- glm(yb ~ X2v, family = binomial()); mub <- fitted(gb0); Wb <- mub * (1 - mub); X1b <- cbind(1, X2v)
ops_b <- list(type = "binary", PY = yb - mub, proj_crossprod = function(D) {
    DWD <- crossprod(D, Wb * D); DWX <- crossprod(D, Wb * X1b); DWD - DWX %*% solve(crossprod(X1b, Wb * X1b), t(DWX)) })
o_b <- test_opts(events = yb, exact = list(type = "binary", y = yb, X = X2v), exact_p = 1)
r_b <- test_variant_tractor(list(AFR = la2v), list(AFR = dA2v, EUR = dE2v), list(AFR = la2v, EUR = 2 - la2v), ops_b, c("AFR", "EUR"), "EUR", 5, o_b)
gb <- glm(yb ~ X2v + la2v + dA2v + dE2v, family = binomial())
row_b <- result_row(vi_ex, r_b, c("AFR", "EUR"), NULL, exact_cols = exact_layout(o_b))
check(sprintf("exact (binary): glm: BETA_AFR_EXACT %.4f = glm's %.4f (one-step %.4f), SE too; no P_PH_* columns for a binary trait",
              r_b$exact$beta[["AFR"]], coef(gb)[["dA2v"]], r_b$marginal$AFR$beta),
      grepl("tractor: glm;", r_b$exact$method) && max(abs(r_b$exact$beta[c("AFR", "EUR")] - coef(gb)[c("dA2v", "dE2v")])) < 1e-7 &&
      max(abs(r_b$exact$se[c("AFR", "EUR")] - sqrt(diag(vcov(gb)))[c("dA2v", "dE2v")])) < 1e-7 && !any(grepl("^P_PH_", names(row_b))) &&
      "P_JOINT_LRT_EXACT" %in% names(row_b))
# quantitative: least squares. With the residual variance fixed, the one-step estimate IS least squares (same number)
set.seed(38); yq <- 0.3 * dA2v + 0.5 * X2v[, 1] + rnorm(nv2)
lq0 <- lm(yq ~ X2v); s2q <- sum(resid(lq0)^2) / lq0$df.residual; X1q <- cbind(1, X2v)
ops_q <- list(type = "gaussian", PY = resid(lq0) / s2q, proj_crossprod = function(D)
    (crossprod(D) - crossprod(D, X1q) %*% solve(crossprod(X1q), crossprod(X1q, D))) / s2q)
r_q <- test_variant_tractor(list(AFR = la2v), list(AFR = dA2v, EUR = dE2v), list(AFR = la2v, EUR = 2 - la2v), ops_q, c("AFR", "EUR"), "EUR", 5,
                            test_opts(exact = list(type = "gaussian", y = yq, X = X2v), exact_p = 1))
lq <- lm(yq ~ X2v + la2v + dA2v + dE2v)
check(sprintf("exact (quantitative): lm: BETA_AFR_EXACT %.5f = lm's %.5f = the one-step BETA_AFR %.5f (a linear model: one step is least squares)",
              r_q$exact$beta[["AFR"]], coef(lq)[["dA2v"]], r_q$marginal$AFR$beta),
      abs(r_q$exact$beta[["AFR"]] - coef(lq)[["dA2v"]]) < 1e-8 && abs(r_q$marginal$AFR$beta - coef(lq)[["dA2v"]]) < 1e-6 &&
      abs(r_q$exact$se[["AFR"]] - sqrt(vcov(lq)["dA2v", "dA2v"])) < 1e-10 && grepl("tractor: lm;", r_q$exact$method))
r_g <- test_variant_tractor(list(AFR = la2v), list(AFR = dA2v, EUR = dE2v), list(AFR = la2v, EUR = 2 - la2v), ops_q, c("AFR", "EUR"), "EUR", 5,
                            test_opts(exact = list(type = "gls"), exact_p = 1))
check("exact (quantitative with the GRM, gls): the screen's one-step numbers are copied (GLS given the null's variance components), said in REFIT_METHOD",
      identical(unname(r_g$exact$beta[c("AFR", "EUR")]), unname(c(r_g$marginal$AFR$beta, r_g$marginal$EUR$beta))) &&
      identical(r_g$exact$p_joint, r_g$joint$p_score) && grepl("gls: the one-step estimate", r_g$exact$method))
# the frailty route: coxme with the null's GRM. Without coxme: NA, and REFIT_METHOD says so (never a silent drop).
# The plumbing (design, formula, the fixed effects, covariance and log-likelihood read back, no PH) is checked with a
# stand-in fitter of coxme's arguments: coxph with the frailty term taken out, which coxme reduces to at frailty 0.
K_ex <- diag(nv2); ids_ex <- sprintf("S%04d", seq_len(nv2)); dimnames(K_ex) <- list(ids_ex, ids_ex)
spec_me <- list(type = "coxme", time = tm2v, event = ev2v, strata = NULL, X = X2v, K = K_ex, ids = ids_ex)
if (requireNamespace("coxme", quietly = TRUE)) {
    # the real coxme, on a GRM that is not the identity (50 sib pairs at 0.5) and carries sample names, as the adapter
    # passes the null's GRM (11 Dec 2026: before, only the betas were compared, on K = identity). Every number the route
    # writes is compared with direct coxme fits: the betas, their SEs (sqrt(diag(vcov))), P_JOINT_LRT_EXACT (2 x the
    # difference of the integrated log-likelihoods of the full and the reduced model, 2 df) and the total-dose fit.
    K_rel <- K_ex; for (i in seq(1, 99, by = 2)) K_rel[i, i + 1] <- K_rel[i + 1, i] <- 0.5
    r_me <- tv2(modifyList(o_ex, list(exact = modifyList(spec_me, list(K = K_rel)))))
    dme <- data.frame(tm2v, ev2v, x = X2v[, 1], la2v, dA2v, dE2v, tot = dA2v + dE2v, sid = ids_ex)
    vl <- coxme::coxmeMlist(list(K_rel), rescale = FALSE)
    fme  <- coxme::coxme(Surv(tm2v, ev2v) ~ x + la2v + dA2v + dE2v + (1 | sid), data = dme, ties = "breslow", varlist = vl)
    fme0 <- coxme::coxme(Surv(tm2v, ev2v) ~ x + la2v + (1 | sid), data = dme, ties = "breslow", varlist = vl)
    fmt  <- coxme::coxme(Surv(tm2v, ev2v) ~ x + tot + (1 | sid), data = dme, ties = "breslow", varlist = vl)
    bme <- coxme::fixef(fme)[c("dA2v", "dE2v")]; sme <- sqrt(diag(as.matrix(vcov(fme))))[3:4]
    p_lr_me <- pchisq(2 * (fme$loglik[["Integrated"]] - fme0$loglik[["Integrated"]]), 2, lower.tail = FALSE)
    check(sprintf("exact (frailty, coxme installed; GRM with 50 sib pairs): BETA_AFR_EXACT %.4f (SE %.4f) = a direct coxme fit's %.4f (%.4f); SE, P_JOINT_LRT_EXACT %.3g (integrated LR) and the total-dose fit too; P_PH_* NA",
                  r_me$exact$beta[["AFR"]], r_me$exact$se[["AFR"]], bme[[1]], sme[[1]], r_me$exact$p_joint),
          max(abs(r_me$exact$beta[c("AFR", "EUR")] - bme)) < 1e-6 && max(abs(r_me$exact$se[c("AFR", "EUR")] - sme)) < 1e-6 &&
          abs(r_me$exact$p_joint - p_lr_me) < 1e-8 * max(1, p_lr_me) &&
          abs(r_me$exact$total$beta - coxme::fixef(fmt)[["tot"]]) < 1e-6 && abs(r_me$exact$total$se - sqrt(as.matrix(vcov(fmt))[2, 2])) < 1e-6 &&
          all(is.na(r_me$exact$ph)) && grepl("cox.zph is not defined for a coxme fit", r_me$exact$method) && isTRUE(r_me$exact$refitted) && !isTRUE(r_me$exact$failed))
} else {
    r_me <- tv2(modifyList(o_ex, list(exact = spec_me)))
    check(sprintf("exact (frailty, coxme NOT installed here): every *_EXACT NA, REFIT_METHOD '%s'", substr(r_me$exact$method, regexpr("tractor", r_me$exact$method), 200)),
          all(is.na(r_me$exact$beta)) && is.na(r_me$exact$total$beta) && isTRUE(r_me$exact$failed) &&
          grepl("tractor: coxme FAILED: coxme is not installed", r_me$exact$method))
}
mock_coxme <- function(formula, data, ties, varlist) {
    stopifnot(identical(varlist, list(K_ex)), identical(data$sample_id, ids_ex))
    f <- coxph(update(formula, . ~ . - (1 | sample_id)), data = data, ties = ties)
    list(coefficients = coef(f), loglik = c(NULL = f$loglik[1], Integrated = f$loglik[2], Penalized = f$loglik[2]), var = f$var)
}
vcov.mock_me <- function(object, ...) object$var
r_mk <- tv2(modifyList(o_ex, list(exact = modifyList(spec_me, list(fitter = function(...) structure(mock_coxme(...), class = "mock_me"))))))
check("exact (frailty route plumbing, stand-in fitter): the fixed effects, their covariance and the integrated log-likelihood are read back (= coxph at frailty 0); P_PH_* NA",
      max(abs(r_mk$exact$beta[c("AFR", "EUR")] - bc)) < 1e-8 && max(abs(r_mk$exact$se[c("AFR", "EUR")] - sc_c)) < 1e-8 &&
      abs(r_mk$exact$p_joint - r_ex$exact$p_joint) < 1e-10 && all(is.na(r_mk$exact$ph)) && is.na(r_mk$exact$ph_global) &&
      grepl("tractor: coxme frailty on the GRM", r_mk$exact$method))
r_mf <- tv2(modifyList(o_ex, list(exact = modifyList(spec_me, list(fitter = function(...) stop("Cholesky failed"))))))
check("exact (frailty route): a coxme fit that errs leaves NA, and REFIT_METHOD names the error",
      all(is.na(r_mf$exact$beta)) && grepl("coxme FAILED: coxme failed: Cholesky failed", r_mf$exact$method) && isTRUE(r_mf$exact$failed))
# the standard model: the total-dose refit only; a run's rows all have the same columns (a variant below the MAC gate too)
o_std <- modifyList(o_ex, list(assoc_model = "standard", exact_p = 1))
r_sx <- tv2(o_std); row_sx <- result_row(vi_ex, r_sx, c("AFR", "EUR"), NULL, "standard", exact_layout(o_std))
check("exact (standard model): BETA_TOTAL_EXACT = coxph of the total dose; columns ... SE_P_TOTAL BETA_TOTAL_EXACT SE_TOTAL_EXACT P_TOTAL_EXACT P_PH_TOTAL REFIT_N_EVENTS_CARRIER REFIT_METHOD",
      abs(row_sx$BETA_TOTAL_EXACT - coef(ft)[[2]]) < 1e-8 &&
      identical(names(row_sx)[which(names(row_sx) == "SE_P_TOTAL") + 0:6], c("SE_P_TOTAL", "BETA_TOTAL_EXACT", "SE_TOTAL_EXACT", "P_TOTAL_EXACT", "P_PH_TOTAL", "REFIT_N_EVENTS_CARRIER", "REFIT_METHOD")))
ch_ex <- list(variant_info = data.table::data.table(CHR = "22", POS = 1:2, ID = c("v1", "v2"), REF = "A", ALT = "G"),
              dosage = list(AFR = rbind(dA2v, c(1, rep(0, nv2 - 1))), EUR = rbind(dE2v, rep(0, nv2))),
              hapcount = list(AFR = rbind(la2v, la2v), EUR = rbind(2 - la2v, 2 - la2v)))
tc_ex <- test_chunk(ch_ex, ops2v, c("AFR", "EUR"), "EUR", 5, NULL, o_ex)
check("test_chunk: a tested and a below-the-MAC-gate variant bind into one table; REFIT_METHOD 'not tested (mac)' for the second; counts exact = 1",
      nrow(tc_ex$dt) == 2 && tc_ex$dt$REFIT_METHOD[2] == "not tested (mac)" && !is.na(tc_ex$dt$BETA_AFR_EXACT[1]) && tc_ex$counts[["exact"]] == 1)

# --- the exact refit after the review of 11 Dec 2026 ----------------------------------------------------------------
# 1. A Firth row's P_<anc>_EXACT is the penalized likelihood-ratio test of that one dose (the model refitted with that
#    dose held at 0, the penalty from the full design), not the Wald p at the penalized estimate, which is least
#    reliable exactly where Firth is used (few carrier events).
f0_fi <- cox_fit_firth(tm2v, ev2v, cbind(X2v, la2v, dAr, dE2v), fixed = c(FALSE, FALSE, TRUE, FALSE), firth = TRUE)
p_lr_fi <- pchisq(2 * (ff$loglik - f0_fi$loglik), 1, lower.tail = FALSE)
I_fi <- .cox_eval(ff$beta, cbind(X2v, la2v, dAr, dE2v), .cox_parts(tm2v, ev2v, NULL), firth = FALSE)$info
p_wald_fi <- 2 * pnorm(-abs(ff$beta[3] / sqrt(solve(I_fi)[3, 3])))
check(sprintf("exact (Cox, Firth): P_AFR_EXACT %.3g is the penalized LR test of the AFR dose (%.3g), not the Wald p at the Firth estimate (%.3g); SE stays the information SE; said in REFIT_METHOD",
              r_fi$exact$p[["AFR"]], p_lr_fi, p_wald_fi),
      abs(r_fi$exact$p[["AFR"]] - p_lr_fi) < 1e-10 &&
      abs(r_fi$exact$se[["AFR"]] - sqrt(solve(I_fi)[3, 3])) < 1e-6 && grepl("tractor: coxph Firth \\([0-9]+ carrier events < 10\\), p by penalized likelihood ratio", r_fi$exact$method))
# where it matters: 9 carriers of a rare AFR allele, every one of them an event (as in the review's case of 10). On this
# draw the Wald p at the Firth estimate is about 5 times smaller than the penalized likelihood supports (the review's
# toy: about 400 times). The direction is not fixed: at an extreme estimate the Wald test can be the more conservative
# one, so the check is that the p is the penalized LR, not that it is larger.
set.seed(44); car9 <- sample(which(la2v > 0 & ev2v == 1), 9); dA9 <- integer(nv2); dA9[car9] <- 1L
x9 <- exact_refit(spec_cox, cbind(la2v), cbind(dA9, dE2v), NULL, ev_min = 9, ev_total = NA, firth_events = 10, ph = FALSE)$tractor
A9 <- cbind(X2v, la2v, dA9, dE2v); f9 <- cox_fit_firth(tm2v, ev2v, A9, firth = TRUE)
I9 <- .cox_eval(f9$beta, A9, .cox_parts(tm2v, ev2v, NULL), firth = FALSE)$info; p_wald9 <- 2 * pnorm(-abs(f9$beta[3] / sqrt(solve(I9)[3, 3])))
f9_0 <- cox_fit_firth(tm2v, ev2v, A9, fixed = c(FALSE, FALSE, TRUE, FALSE), firth = TRUE)
check(sprintf("exact (Cox, Firth), 9 carriers all with events: P_AFR_EXACT %.2g = the penalized LR p, %.1f times the Wald p %.2g at the same Firth estimate (BETA %.3f)",
              x9$p[1], x9$p[1] / p_wald9, p_wald9, x9$beta[1]),
      isTRUE(x9$firth) && abs(x9$beta[1] - f9$beta[3]) < 1e-6 && abs(x9$p[1] - pchisq(2 * (f9$loglik - f9_0$loglik), 1, lower.tail = FALSE)) < 1e-10 &&
      x9$p[1] > 2 * p_wald9)
fl <- exact_refit(list(type = "binary", y = yb, X = X2v), cbind(la2v), cbind(dA2v, dE2v), NULL, ev_min = 3, ev_total = NA, firth_events = 10)$tractor
A1_fl <- cbind(1, X2v, la2v, dA2v, dE2v)
g1 <- logit_fit_firth(yb, A1_fl, firth = TRUE); g0 <- logit_fit_firth(yb, A1_fl, fixed = c(FALSE, FALSE, FALSE, TRUE, FALSE), firth = TRUE)
check(sprintf("exact (binary, Firth forced by 3 carrier cases): P_AFR_EXACT %.3g = the penalized LR p of logit_fit_firth with the AFR dose held at 0 (%.3g)",
              fl$p[1], pchisq(2 * (g1$loglik - g0$loglik), 1, lower.tail = FALSE)),
      isTRUE(fl$firth) && abs(fl$beta[1] - g1$beta[4]) < 1e-6 && abs(fl$p[1] - pchisq(2 * (g1$loglik - g0$loglik), 1, lower.tail = FALSE)) < 1e-10 &&
      grepl("^glm Firth \\(3 carrier cases < 10\\), p by penalized likelihood ratio", fl$label))
# 2. The divergence rule (|coefficient| > 15) reads the variant's own columns as they are and the covariates per SD. A
#    PC-AiR eigenvector is written unscaled (SD about 1 / sqrt(n)): an HR of 2.2 per SD at n = 600 is a coefficient
#    near 19 on that scale; before, it sent the refit (and the P_JOINT refit) to Firth as 'diverged'.
set.seed(39); zpc <- rnorm(nv2); pc_raw <- zpc / sqrt(nv2)
tpc <- rexp(nv2, 0.1 * exp(0.9 * dA2v + 0.8 * zpc)); cpc <- runif(nv2, 0, 15); tmpc <- pmin(tpc, cpc); evpc <- as.integer(tpc <= cpc)
fpc <- coxph(Surv(tmpc, evpc) ~ pc_raw + la2v + dA2v + dE2v, ties = "breslow")
spec_pc <- list(type = "cox", time = tmpc, event = evpc, strata = NULL, X = cbind(pc = pc_raw))
xp <- exact_refit(spec_pc, cbind(la2v), cbind(dA2v, dE2v), dA2v + dE2v, ev_min = 100, ev_total = 100, firth_events = 10, ph = FALSE)
jr_pc <- joint_refit(list(type = "cox", time = tmpc, event = evpc, strata = NULL, X = cbind(pc_raw)), cbind(la2v), cbind(dA2v, dE2v), firth = FALSE)
check(sprintf("exact (Cox): a raw-scale PC covariate (coefficient %.1f, %.2f per SD) is not a divergence: the ML fit is kept ('%s'), equal to coxph; the P_JOINT refit stays '%s'",
              coef(fpc)[["pc_raw"]], coef(fpc)[["pc_raw"]] * sd(pc_raw), xp$tractor$label, jr_pc$method),
      coef(fpc)[["pc_raw"]] > 15 && identical(xp$tractor$label, "coxph") && identical(xp$total$label, "coxph") && identical(jr_pc$method, "lrt") &&
      max(abs(xp$tractor$beta - coef(fpc)[c("dA2v", "dE2v")])) < 1e-8)
A_dv <- cbind(pc = pc_raw, la = la2v, d = dA2v)
check(".diverged: a dose coefficient of 20 is a divergence, a raw-scale covariate's of 20 (0.8 per SD) is not, the same covariate at 20 per SD is",
      .diverged(c(0.5, 0.1, 20), A_dv, 2:3) && !.diverged(c(20, 0.1, 0.5), A_dv, 2:3) && .diverged(c(20 / sd(pc_raw), 0.1, 0.5), A_dv, 2:3))
# 3. Fits per screened variant: the total-dose fit needs no reduced model (only its own BETA / SE / p are written), so
#    the coxph route runs three Cox fits (Tractor full, Tractor reduced, total) and the frailty route three coxme fits
n_cph <- 0; invisible(suppressMessages(trace("coxph", tracer = quote(n_cph <<- n_cph + 1), where = asNamespace("survival"), print = FALSE)))
invisible(exact_refit(spec_cox, cbind(la2v), cbind(dA2v, dE2v), dA2v + dE2v, ev_min = 100, ev_total = 100, firth_events = 10, ph = TRUE))
invisible(suppressMessages(untrace("coxph", where = asNamespace("survival"))))
n_me <- 0
r_cnt <- exact_refit(modifyList(spec_me, list(fitter = function(...) { n_me <<- n_me + 1; structure(mock_coxme(...), class = "mock_me") })),
                     cbind(la2v), cbind(dA2v, dE2v), dA2v + dE2v, ev_min = 100, ev_total = 100, firth_events = 10)
check(sprintf("exact: %d coxph fits and %d coxme fits per screened variant (was 4 and 4: the total-dose reduced model is no longer fitted)", n_cph, n_me),
      n_cph == 3 && n_me == 3 && isTRUE(r_cnt$total$ok) && is.na(r_cnt$total$lr))
# 4. P_JOINT_LRT_EXACT on the lm route is the F test of the dose columns (the exact form of the LR test for a linear model)
lq0j <- lm(yq ~ X2v + la2v)
check(sprintf("exact (quantitative, lm): P_JOINT_LRT_EXACT %.4g = anova()'s F test %.4g (the chi-square of the LR statistic would give %.4g)",
              r_q$exact$p_joint, anova(lq0j, lq)[["Pr(>F)"]][2], pchisq(2 * (logLik(lq) - logLik(lq0j))[1], 2, lower.tail = FALSE)),
      abs(r_q$exact$p_joint - anova(lq0j, lq)[["Pr(>F)"]][2]) < 1e-12)
# 5. A variant whose only hit is P_JOINT, the likelihood-ratio refit (opposite effects on the two backgrounds: P_TOTAL
#    weak, each 1-df p and their ACAT larger than the 2-df joint p), is screened through P_JOINT
set.seed(41); tjo <- rexp(nv2, 0.1 * exp(0.55 * dA2v - 0.55 * dE2v)); cjo <- runif(nv2, 0, 15); tmjo <- pmin(tjo, cjo); evjo <- as.integer(tjo <= cjo)
fjo <- coxph(Surv(tmjo, evjo) ~ X2v, ties = "breslow"); opsjo <- cox_ops(tmjo, evjo, as.numeric(fjo$linear.predictors), X2v)
o_jo <- test_opts(spa = spa_prepare("retrospective", resid = opsjo$PY), refit = list(type = "cox", time = tmjo, event = evjo, strata = NULL, X = X2v),
                  refit_p = 1, firth_events = 10, events = evjo, exact = list(type = "cox", time = tmjo, event = evjo, strata = NULL, X = X2v), exact_ph = TRUE)
tvjo <- function(o) test_variant_tractor(list(AFR = la2v), list(AFR = dA2v, EUR = dE2v), list(AFR = la2v, EUR = 2 - la2v), opsjo, c("AFR", "EUR"), "EUR", 5, o)
r_jo0 <- tvjo(modifyList(o_jo, list(exact_p = 1e-300)))
p_others <- min(r_jo0$total$p, r_jo0$marginal$AFR$p, r_jo0$marginal$EUR$p, r_jo0$joint$p_acat)
thr_jo <- sqrt(r_jo0$joint$p * p_others)                     # between the joint p and the smallest of the others
r_jo <- tvjo(modifyList(o_jo, list(exact_p = thr_jo)))
check(sprintf("exact: P_JOINT (lrt) %.3g below the screen %.3g, every other screen p above it (smallest %.3g): screened through P_JOINT, *_EXACT filled; REFIT_METHOD names it",
              r_jo0$joint$p, thr_jo, p_others),
      identical(r_jo0$joint$method, "lrt") && r_jo0$joint$p < p_others && grepl("P_JOINT \\(likelihood-ratio refit\\)", r_jo0$exact$method) &&
      grepl("^screened", r_jo$exact$method) && !is.na(r_jo$exact$beta[["AFR"]]) && isTRUE(r_jo$exact$refitted))
# 6. REFIT_METHOD holds no quote mark, '#', tab or line break (read.table took one apostrophe for an open quote and lost
#    every later row; review, 11 Dec 2026), even when an R error or warning text with them is pasted in
r_q1 <- tv2(modifyList(o_ex, list(exact = modifyList(spec_me, list(fitter = function(...) stop("can't fit \"this\" #3\tnow\nat all"))))))
row_q1 <- result_row(vi_ex, r_q1, c("AFR", "EUR"), "LAT1", exact_cols = exact_layout(o_ex))
row_sg <- result_row(vi_ex, tv2(modifyList(o_ex, list(exact = list(type = "off", why = "SPAGRM's p is this table's test")))), c("AFR", "EUR"), "LAT1", exact_cols = exact_layout(o_ex))
rm_all <- c(row_q1$REFIT_METHOD, row_sg$REFIT_METHOD, row_new$REFIT_METHOD, row_ns$REFIT_METHOD, row_off$REFIT_METHOD, row_b$REFIT_METHOD, row_sx$REFIT_METHOD,
            tc_ex$dt$REFIT_METHOD, result_row(vi_ex, r_g, c("AFR", "EUR"), NULL, exact_cols = list(ph = FALSE))$REFIT_METHOD)
check(sprintf("REFIT_METHOD: no ' \" # tab or line break in any value (%d checked), a pasted error text included: '%s'", length(rm_all), substr(row_q1$REFIT_METHOD, regexpr("FAILED", row_q1$REFIT_METHOD), 200)),
      !any(grepl("['\"#\t\n\r]", rm_all)) && grepl("coxme failed: cant fit this 3 now at all", row_q1$REFIT_METHOD) && grepl("SPAGRMs p is this tables test", row_sg$REFIT_METHOD))
# 7. A coxme fit that warns is kept, its warning said in REFIT_METHOD and counted (n_exact_warned in run_counts.tsv)
o_wm <- modifyList(o_ex, list(exact = modifyList(spec_me, list(fitter = function(...) { warning("the frailty variance did not converge"); structure(mock_coxme(...), class = "mock_me") }))))
tc_wm <- test_chunk(ch_ex, ops2v, c("AFR", "EUR"), "EUR", 5, NULL, o_wm)
check("exact (frailty route): a coxme fit that warns is kept with '(warned: ...)' in REFIT_METHOD and counted: counts exact_warned = 1, exact_failed = 0",
      tc_wm$counts[["exact_warned"]] == 1 && tc_wm$counts[["exact_failed"]] == 0 && grepl("coxme frailty on the GRM \\(warned: the frailty variance did not converge\\)", tc_wm$dt$REFIT_METHOD[1]) &&
      !is.na(tc_wm$dt$BETA_AFR_EXACT[1]) && tc_ex$counts[["exact_warned"]] == 0)

# --- SPAGRM (SURVIVAL_RELATEDNESS=spagrm, 2 Dec 2026; bin/spagrm.R): the plumbing without GRAB, then GRAB itself -----
source(file.path(here, "..", "bin", "spagrm.R"))
ids_g <- sprintf("G%02d", 1:8)
grm_g <- diag(1, 8); dimnames(grm_g) <- list(ids_g, ids_g)
sgset <- function(a, b, v) { grm_g[a, b] <<- v; grm_g[b, a] <<- v }
sgset("G01", "G03", 0.5); sgset("G02", "G03", 0.5); sgset("G05", "G06", 0.5); sgset("G07", "G08", 0.04); sgset("G01", "G08", -0.03)
diag(grm_g)[4] <- 1.02
sg_t <- spagrm_sparse_grm(grm_g, ids_g, 0.05)
check("spagrm_sparse_grm: every sample's diagonal first (G04's 1.02 kept), then each pair above 0.05 once, ID1 the later sample, ID2 the earlier; 0.04 and -0.03 left out",
      nrow(sg_t) == 11 && identical(sg_t$ID1[1:8], ids_g) && identical(sg_t$ID1[1:8], sg_t$ID2[1:8]) && sg_t$Value[4] == 1.02 &&
      identical(paste(sg_t$ID1[9:11], sg_t$ID2[9:11]), c("G03 G01", "G03 G02", "G06 G05")) && all(sg_t$Value[9:11] == 0.5))
check("spagrm_sparse_grm: an analysed sample missing from the GRM is refused, named",
      inherits(try(spagrm_sparse_grm(grm_g, c(ids_g, "G99"), 0.05), silent = TRUE), "try-error") &&
      grepl("G99", tryCatch(spagrm_sparse_grm(grm_g, c(ids_g, "G99"), 0.05), error = conditionMessage)))
fm_t <- spagrm_families(sg_t)
check(sprintf("spagrm_families: 3 related pairs among 5 samples in 2 families, sizes 2 and 3 ('%s')", spagrm_family_line(fm_t)),
      fm_t$n_pairs == 3 && fm_t$n_related == 5 && fm_t$n_families == 2 && identical(fm_t$sizes, c(`2` = 1L, `3` = 1L)) &&
      fm_t$family[["G01"]] == fm_t$family[["G03"]] && fm_t$family[["G05"]] != fm_t$family[["G01"]] &&
      spagrm_families(sg_t[sg_t$ID1 == sg_t$ID2, ])$n_pairs == 0)
ibd_t <- data.table::data.table(ID1 = c("G01", "G03", "G06"), ID2 = c("G03", "G02", "G05"), pa = c(0, 0, 0.25), pb = c(1, 1, 0.5), pc = c(0, 0, 0.25))
check("spagrm_pairs_missing: a pair is found in either order; a pair without an IBD row is named",
      length(spagrm_pairs_missing(sg_t, ibd_t)) == 0 && identical(spagrm_pairs_missing(sg_t, ibd_t[-3]), "G06|G05"))
f_ibd <- tempfile(fileext = ".tsv")
data.table::fwrite(ibd_t, f_ibd, sep = "\t")
bad_ibd <- tempfile(fileext = ".tsv"); writeLines(c("ID1\tID2\tpa\tpb\tpc", "G01\tG03\t0.2\t0.2\t0.2"), bad_ibd)
check("read_spagrm_ibd: GRAB's layout read back; a row whose probabilities do not sum to 1 is refused",
      isTRUE(all.equal(as.data.frame(read_spagrm_ibd(f_ibd)), as.data.frame(ibd_t))) && inherits(try(read_spagrm_ibd(bad_ibd), silent = TRUE), "try-error"))
# the PLINK 1 .bed bytes, decoded by hand: SNP-major after the magic number; per sample two bits, the first sample lowest
pre_t <- tempfile("bed")
write_plink_bed(rbind(c(0, 1, 2, NA, 2), c(2, 2, 0, 0, 1)), pre_t, paste0("S", 1:5), c("v1", "v2"))
by_t <- readBin(paste0(pre_t, ".bed"), "raw", 100)
dec <- function(b) vapply(0:3, function(k) bitwAnd(bitwShiftR(as.integer(b), 2 * k), 3L), 0L)
codes <- c(dec(by_t[4]), dec(by_t[5]))[1:5]; codes2 <- c(dec(by_t[6]), dec(by_t[7]))[1:5]
check("write_plink_bed: magic 6c 1b 01, two bytes per variant for 5 samples; codes 11 / 10 / 00 / 01 for 0 / 1 / 2 ALT / missing (A1 = ALT in the .bim)",
      identical(by_t[1:3], as.raw(c(0x6c, 0x1b, 0x01))) && length(by_t) == 7 && identical(codes, c(3L, 2L, 0L, 1L, 0L)) && identical(codes2, c(0L, 0L, 3L, 3L, 2L)) &&
      identical(read.table(paste0(pre_t, ".bim"))$V5, c("G", "G")) && inherits(try(write_plink_bed(matrix(0.5, 1, 5), pre_t, paste0("S", 1:5), "v"), silent = TRUE), "try-error"))
# total_only (SPAGRM): the total-dose test runs, the Tractor terms stay NA in the tractor layout
r_to <- test_variant_tractor(list(AFR = la), list(AFR = dA, EUR = dE), list(AFR = la, EUR = 2 - la), ops0, c("AFR", "EUR"), "EUR", mac_min = 5,
                             opts = test_opts(total_only = TRUE))
r_tr <- test_variant_tractor(list(AFR = la), list(AFR = dA, EUR = dE), list(AFR = la, EUR = 2 - la), ops0, c("AFR", "EUR"), "EUR", mac_min = 5, opts = test_opts())
row_to <- result_row(list(CHR = "1", POS = 1L, ID = "1:1:A:G", REF = "A", ALT = "G"), r_to, c("AFR", "EUR"), "S")
check("test_opts(total_only = TRUE): BETA_TOTAL / SE_TOTAL as the full test's, status ok; P_JOINT, BETA_<anc>, P_<anc>, P_HET NA in the tractor layout, MAC_<anc> / EAF_<anc> kept",
      r_to$status == "ok" && identical(r_to$total$beta, r_tr$total$beta) && identical(r_to$total$se, r_tr$total$se) &&
      is.na(row_to$P_JOINT) && is.na(row_to$BETA_AFR) && is.na(row_to$P_EUR) && is.na(row_to$P_HET) && !is.na(row_to$MAC_AFR) && !is.na(row_to$EAF_EUR) &&
      identical(names(row_to), names(result_row(list(CHR = "1", POS = 1L, ID = "1:1:A:G", REF = "A", ALT = "G"), r_tr, c("AFR", "EUR"), "S"))))
if (spagrm_available()) {
    suppressPackageStartupMessages(library(data.table))
    ex <- function(f) system.file("extdata", f, package = "GRAB")
    rm_g <- fread(ex("ResidMat.txt"), colClasses = list(character = "SubjID"))
    sg_g <- fread(ex("SparseGRM.txt"), colClasses = list(character = c("ID1", "ID2")))
    obj_g <- spagrm_null(rm_g$Resid, rm_g$SubjID, sg_g, read_spagrm_ibd(ex("PairwiseIBD.txt")))
    gl_g <- .grab_quiet(GRAB::GRAB.ReadGeno(ex("simuPLINK.bed"), control = list(AllMarkers = TRUE, AlleleOrder = "alt-first")))
    out_g <- tempfile(); .grab_quiet(GRAB::GRAB.Marker(obj_g, ex("simuPLINK.bed"), out_g, control = list(AlleleOrder = "alt-first")))
    ref_g <- fread(out_g)
    perm_g <- sample(nrow(gl_g$GenoMat))       # our PLINK writer, the samples in another order: GRAB aligns them on the IDs
    s_g <- spagrm_test(obj_g, t(gl_g$GenoMat[perm_g, ]), rownames(gl_g$GenoMat)[perm_g], 2)
    check(sprintf("GRAB's own SPAGRM example (1000 samples, 50 families, 1100 markers): spagrm_test through our .bed gives GRAB.Marker's p and z exactly (max |dp| %.1e)",
                  max(abs(s_g$p - ref_g$Pvalue))), identical(s_g$p, ref_g$Pvalue) && identical(s_g$z, ref_g$zScore))
    s_n <- spagrm_test(obj_g, t(gl_g$GenoMat[, 1:200]), rownames(gl_g$GenoMat), Inf)
    Phi_g <- Matrix::sparseMatrix(i = pmin(match(sg_g$ID1, rm_g$SubjID), match(sg_g$ID2, rm_g$SubjID)), j = pmax(match(sg_g$ID1, rm_g$SubjID), match(sg_g$ID2, rm_g$SubjID)),
                                  x = sg_g$Value, dims = rep(nrow(rm_g), 2), symmetric = TRUE)
    RPR <- as.numeric(Matrix::t(rm_g$Resid) %*% Phi_g %*% rm_g$Resid)
    z_h <- apply(gl_g$GenoMat[rm_g$SubjID, 1:200], 2, function(g) { p <- mean(g, na.rm = TRUE) / 2; g[is.na(g)] <- 2 * p
        (sum(g * rm_g$Resid) - 2 * p * sum(rm_g$Resid)) / sqrt(2 * p * (1 - p) * RPR) })
    check(sprintf("SPAGRM's statistic (cutoff Inf: its normal approximation): z = (sum G R - 2 p sum R) / sqrt(2 p (1 - p) R' GRM R), Xu et al.'s variance, to %.1e; p = 2 Phi(-|z|)",
                  max(abs(z_h - s_n$z))), max(abs(z_h - s_n$z)) < 1e-10 && max(abs(s_n$p - 2 * pnorm(-abs(s_n$z)))) < 1e-12 && abs(RPR - obj_g$R_GRM_R) < 1e-8)
    # spagrm_apply on a chunk: P_TOTAL replaced for the variants whose total-dose test ran, SE_P_TOTAL agrees with it
    ch_g <- list(variant_info = data.table(CHR = "1", POS = 1:3, ID = paste0("1:", 1:3, ":A:G")),
                 dosage = list(EUR = t(gl_g$GenoMat[rm_g$SubjID, 1:3])), hapcount = list(EUR = matrix(2, 3, nrow(rm_g))))
    ch_g$dosage$EUR[is.na(ch_g$dosage$EUR)] <- 0
    dt_g <- data.table(BETA_TOTAL = c(0.1, NA, -0.2), SE_TOTAL = 0.05, P_TOTAL = 0.5, SE_P_TOTAL = 0.05)
    sa_g <- spagrm_apply(dt_g, ch_g, "EUR", obj_g, rm_g$SubjID, 2)
    check("spagrm_apply: P_TOTAL from SPAGRM where the total-dose test ran (row 2 did not: NA), SE_P_TOTAL = |BETA| / qnorm(P / 2) of it",
          !is.na(sa_g$dt$P_TOTAL[1]) && is.na(sa_g$dt$P_TOTAL[2]) && !is.na(sa_g$dt$P_TOTAL[3]) && length(sa_g$na) == 0 &&
          max(abs(2 * pnorm(-abs(sa_g$dt$BETA_TOTAL / sa_g$dt$SE_P_TOTAL))[c(1, 3)] - sa_g$dt$P_TOTAL[c(1, 3)])) < 1e-12)
    # the pairwise IBD estimated by GRAB::getPairwiseIBD from a .bed we write: sib pairs and parent-child pairs by gene dropping
    set.seed(31); nf <- 40; M <- 8000; q <- runif(M, 0.1, 0.5)
    hap <- function() matrix(rbinom(nf * M, 1, rep(q, each = nf)), nf, M)
    pick <- function(a, b) { s <- matrix(rbinom(nf * M, 1, 0.5), nf, M); a * s + b * (1 - s) }
    f1 <- hap(); f2 <- hap(); m1 <- hap(); m2 <- hap(); o1 <- hap(); o2 <- hap()
    Gf <- rbind(pick(f1, f2) + pick(m1, m2), pick(f1, f2) + pick(m1, m2), f1 + f2, pick(f1, f2) + pick(o1, o2))
    idf <- c(paste0("SA", 1:nf), paste0("SB", 1:nf), paste0("PA", 1:nf), paste0("PB", 1:nf))
    grm_f <- diag(1, 4 * nf); dimnames(grm_f) <- list(idf, idf)
    for (i in 1:nf) { grm_f[i, nf + i] <- grm_f[nf + i, i] <- 0.5; grm_f[2 * nf + i, 3 * nf + i] <- grm_f[3 * nf + i, 2 * nf + i] <- 0.5 }
    pre_f <- tempfile("fam"); write_plink_bed(t(Gf), pre_f, idf, paste0("m", 1:M), chr = rep(1:20, length.out = M), pos = seq_len(M))
    sg_f <- spagrm_sparse_grm(grm_f, idf, 0.05)
    ibd_f <- suppressWarnings(spagrm_ibd_from_plink(pre_f, sg_f, idf, n_markers = 5000L))
    sib_f <- ibd_f[grepl("^S", ID1)]; po_f <- ibd_f[grepl("^P", ID1)]
    check(sprintf("spagrm_ibd_from_plink (GRAB::getPairwiseIBD on 5000 thinned markers): 40 sib pairs pa / pb / pc %.3f / %.3f / %.3f (truth 0.25 / 0.5 / 0.25), 40 parent-child pairs %.3f / %.3f / %.3f (truth 0 / 1 / 0)",
                  mean(sib_f$pa), mean(sib_f$pb), mean(sib_f$pc), mean(po_f$pa), mean(po_f$pb), mean(po_f$pc)),
          nrow(ibd_f) == 80 && attr(ibd_f, "markers") == 5000 && abs(mean(sib_f$pc) - 0.25) < 0.03 && abs(mean(sib_f$pa) - 0.25) < 0.03 &&
          max(po_f$pc) < 0.03 && abs(mean(po_f$pb) - 1) < 0.03 && length(spagrm_pairs_missing(sg_f, ibd_f)) == 0)
} else {
    cat("SKIP the GRAB checks of bin/spagrm.R (GRAB is not installed here; envs/gwas-r.yml lists r-grab)\n")
}

cat(sprintf("\npassed %d, failed %d\n", pass, fail))
quit(status = as.integer(fail > 0))
