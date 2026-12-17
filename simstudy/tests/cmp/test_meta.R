#!/usr/bin/env Rscript
# simstudy/tests/cmp/test_meta.R: every formula of the meta layer (meta/meta_methods.R, meta/mega_hetjoint.R)
#   Rscript simstudy/tests/cmp/test_meta.R [--help]
# Known-answer cases worked by hand, agreement with independent software where it is installed (metafor for the
# random-effects maximum likelihood; R's own Rao score tests for glm; coxph's score test), the exact RE2 null against
# simulation, and the type I error of the pooled main + heterogeneity tests with sib pairs. Seeds are fixed.
TEST_HELP <- "Rscript simstudy/tests/cmp/test_meta.R\n  fixed effect, RE2 (statistic, ML, exact null), mega + RE2, MR-MEGA input rules, the pooled main + heterogeneity test"
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), "helper.R"))
sys.source(file.path(SS_ROOT, "meta", "meta_methods.R"), envir = globalenv()); sys.source(file.path(SS_ROOT, "meta", "mega_hetjoint.R"), envir = globalenv())
set.seed(20261216)

# ---------------- fixed effect ----------------
f <- meta_fe(rbind(c(1, 2), c(1, NA), c(0.5, 0.5)), rbind(c(1, 1), c(4, NA), c(0.25, 1)))
ok(near(f$beta[1], 1.5) && near(f$se[1], sqrt(0.5)) && near(f$z[1], 1.5 / sqrt(0.5)) && near(f$Q[1], 0.5) && f$df[1] == 1 && near(f$p_het[1], pchisq(0.5, 1, lower.tail = FALSE)) && near(f$p[1], 2 * pnorm(-1.5 / sqrt(0.5))), "FE by hand: b = (1, 2), se = (1, 1) -> 1.5, sqrt(1/2), Q = 0.5 on 1 df")
ok(f$k[2] == 1 && near(f$beta[2], 1) && near(f$se[2], 2) && is.na(f$p_het[2]) && f$df[2] == 0, "FE with one stratum: that stratum's estimate, no heterogeneity test")
ok(near(f$beta[3], 0.5) && near(f$Q[3], 0) && near(f$i2[3], 0) && near(f$se[3], sqrt(1 / 5)), "FE with equal effects: Q = 0, I2 = 0, weights 1 / se^2")
M <- 200; k <- 5; V <- matrix(runif(M * k, 0.3, 3), M, k); B <- matrix(rnorm(M * k, 0, sqrt(V)), M, k) + rnorm(M) * (seq_len(M) > 100) + matrix(rnorm(M * k, 0, 1.2), M, k) * (seq_len(M) > 150)
B[1:15, 5] <- NA; V[1:15, 5] <- NA; f <- meta_fe(B, V)
if (ss_has_pkg("metafor")) {
    mf <- t(vapply(seq_len(M), function(i) { o <- !is.na(B[i, ]); r <- metafor::rma(yi = B[i, o], vi = V[i, o], method = "FE"); c(r$beta[1], r$se, r$pval, r$QE, r$QEp) }, numeric(5)))
    ok(near(f$beta, mf[, 1], 1e-9) && near(f$se, mf[, 2], 1e-9) && near(f$p, mf[, 3], 1e-9) && near(f$Q, mf[, 4], 1e-8) && near(f$p_het, mf[, 5], 1e-8), "FE and Cochran's Q agree with metafor::rma(method = 'FE') on 200 variants (some with a missing stratum)")
} else skip("FE against metafor", "metafor not installed")

# ---------------- RE2: statistic ----------------
r <- meta_re2_stat(rbind(c(0, 4), c(1, 1), c(2, 2.5)), matrix(1, 3, 2))
ok(near(r$t2[1], 3) && near(r$mu[1], 2) && near(r$S_mean[1], 8) && near(r$S_het[1], 8 - 2 - 2 * log(4)) && near(r$S[1], 8 + 6 - 2 * log(4)), "RE2 by hand (x = 0, 4; v = 1): tau2 = Q/k - 1 = 3, S_mean = z_FE^2 = 8, S_het = Q - k - k log(Q / k)")
ok(r$t2[2] == 0 && near(r$S[2], r$fe$z[2]^2) && r$S_het[2] == 0 && r$t2[3] == 0 && near(r$S[3], r$fe$z[3]^2), "RE2 reduces to FE when the estimated heterogeneity is zero: S = z_FE^2 exactly")
rr <- meta_re2_stat(B, V); z0 <- rr$t2 == 0
ok(sum(z0) > 20 && sum(!z0) > 20 && near(rr$S[z0], f$z[z0]^2, 1e-10) && all(rr$S[!z0] > f$z[!z0]^2) && all(rr$S_het >= 0) && near(rr$S, rr$S_mean + rr$S_het), "RE2 on 200 variants: S = z_FE^2 where tau2 = 0, larger where tau2 > 0; S = S_mean + S_het")
ml <- meta_re_ml(B, V)
if (ss_has_pkg("metafor")) {
    mf <- t(vapply(seq_len(M), function(i) { o <- !is.na(B[i, ]); r <- metafor::rma(yi = B[i, o], vi = V[i, o], method = "ML", control = list(threshold = 1e-12, maxiter = 5000)); c(r$tau2, r$beta[1]) }, numeric(2)))
    ok(max(abs(ml$t2 - mf[, 1])) < 1e-6 && max(abs(ml$mu - mf[, 2])) < 1e-6, "the random-effects ML estimates (tau2, mu) agree with metafor::rma(method = 'ML') to 1e-6")
} else skip("RE ML against metafor", "metafor not installed")
op <- vapply(seq_len(40), function(i) { o <- !is.na(B[i, ]); x <- B[i, o]; v <- V[i, o]; nl <- function(t2) { w <- 1 / (v + t2); mu <- sum(w * x) / sum(w); 0.5 * sum(log(v + t2) + (x - mu)^2 / (v + t2)) }
    t <- optimize(nl, c(0, 100), tol = 1e-10)$minimum; if (nl(0) <= nl(t)) 0 else t }, 0)
ok(max(abs(ml$t2[1:40] - op)) < 1e-4, "tau2 agrees with a direct one-dimensional optimiser of the likelihood (40 variants)")
lr <- vapply(seq_len(40), function(i) { o <- !is.na(B[i, ]); x <- B[i, o]; v <- V[i, o]; w <- 1 / (v + ml$t2[i]); 2 * (sum(dnorm(x, ml$mu[i], sqrt(v + ml$t2[i]), log = TRUE)) - sum(dnorm(x, 0, sqrt(v), log = TRUE))) }, 0)
ok(near(rr$S[1:40], lr, 1e-8), "S is the likelihood ratio against mu = 0 and tau2 = 0, computed from normal densities")

# ---------------- RE2: the null distribution ----------------
ok(near(meta_re2_p_asym(c(0, 3.84)), c(1, 0.5 * pchisq(3.84, 1, lower.tail = FALSE) + 0.5 * pchisq(3.84, 2, lower.tail = FALSE))), "asymptotic null: the 50:50 mixture of chi2(1) and chi2(2)")
ok(near(meta_re2_p(c(0, 5, 20), 1L), pchisq(c(0, 5, 20), 1, lower.tail = FALSE)) && near(meta_re2_p(0, 4L), 1), "exact null: one stratum is chi2(1); p(0) = 1")
s <- c(0.5, 2, 5, 10, 20, 40, 80, 150, 390, 399.5, 400.5, 410, 800); pk <- vapply(2:8, function(kk) meta_re2_p(s, kk), numeric(length(s)))
ok(all(apply(pk, 2, function(p) all(diff(p) < 0))) && all(pk > 0) && all(pk <= 1), "exact null: p decreases in S without a break at the table's end (S = 400) and stays positive at S = 800, k = 2..8")
ok(all(pk[s >= 2, ] < meta_re2_p_asym(s[s >= 2])) && all(pk[, 1] < pk[, 7]), "exact null: p below the asymptotic mixture's (the mixture is conservative for few strata, as Han & Eskin report), and it grows with k")
for (kk in c(2L, 5L)) {
    n <- 2e5; X <- matrix(rnorm(n * kk), n, kk); st <- meta_re2_stat(X, matrix(1, n, kk)); p <- meta_re2_p(st$S, kk); a <- c(0.05, 0.01, 0.001); obs <- vapply(a, function(x) mean(p < x), 0)
    ok(all(abs(obs - a) < 4 * sqrt(a * (1 - a) / n)), sprintf("exact null against simulation, k = %d equal-variance strata: rejection rates %s at 0.05 / 0.01 / 0.001 (2e5 draws)", kk, paste(sprintf("%.5f", obs), collapse = " ")))
    oa <- vapply(a, function(x) mean(meta_re2_p_asym(st$S) < x), 0); ok(all(oa < 0.75 * a), sprintf("the asymptotic mixture is conservative at k = %d: %s", kk, paste(sprintf("%.5f", oa), collapse = " ")))
}
n <- 2e5; Vu <- matrix(rep(c(0.2, 1, 5, 1), each = n), n, 4); X <- matrix(rnorm(n * 4, 0, sqrt(Vu)), n, 4); p <- meta_re2_p(meta_re2_stat(X, Vu)$S, 4L); obs <- vapply(c(0.05, 0.01, 0.001), function(x) mean(p < x), 0)
ok(all(obs < c(0.05, 0.01, 0.001) * 1.1) && all(obs > c(0.05, 0.01, 0.001) * 0.7), sprintf("unequal variances (0.2, 1, 5, 1): the equal-variance null stays valid, a little conservative: %s", paste(sprintf("%.5f", obs), collapse = " ")))

# ---------------- the method functions, through the runner ----------------
ds <- quiet(ss_open_dataset(ss_make_fixture(file.path(tmp, "fx"), n = 240L, K = 3L, m_bg = 30L, m_null = 40L, n_causal = 5L, reps = 1L, seed = 5L)))
ids <- ds$variants$variant_id[cmp_test_idx(ds, list())]; m <- length(ids); gs <- c("G1", "G2", "G3", "MIX")
up <- rbindlist(lapply(gs, function(g) data.table(cell_id = ds$cell_id, block = ds$block, rep = 1L, method_id = "eng.strat.base", trait = "quant", mode = "A", analysis = "stratum", stratum = g, variant_id = ids, test = "total",
    df = 1, beta = rnorm(m, 0, 0.2), se = runif(m, 0.1, 0.3), stat = NA_real_, p = 0.5, p_base = NA_real_, n = 60L, mac = 20, mac_events = NA_real_, rule_spa = NA_integer_, rule_firth = NA_integer_, rule_refit = NA_integer_, rule_other = NA_character_, runtime_sec = 0, status = "ok")))
up[stratum == "G3" & variant_id == ids[1], `:=`(status = "failed:x", p = NA_real_)]; up[variant_id == ids[2] & stratum != "G1", `:=`(status = "not_applicable", p = NA_real_)]
up <- rbind(up, up[1][, `:=`(test = "anc1", variant_id = ids[3])])                                                            # a row of another test must be ignored
w <- meta_wide(up); r <- quiet(ss_run_method("meta.fe", ds, "quant", 1L, upstream = up))
ok(r$call$status == "ok" && r$call$method_id == "meta.fe@eng.strat.base" && all(r$results$analysis == "meta") && all(r$results$stratum == "ALL") && identical(sort(unique(r$results$test)), c("fe", "het")), "meta.fe through the runner: id meta.fe@<upstream>, analysis meta, tests fe and het; the table passes the contract's validator")
fe <- r$results[test == "fe"][match(ids, variant_id)]; he <- r$results[test == "het"][match(ids, variant_id)]; f <- meta_fe(w$B, w$V)
ok(near(fe$beta, f$beta) && near(fe$p, f$p) && near(he$stat[-2], f$Q[-2]) && he$status[2] == "not_applicable" && fe$status[2] == "ok" && grepl("k=3", fe$rule_other[1]) && fe$n[1] == 180L && fe$n[3] == 240L, "meta.fe: a failed stratum row is left out (k = 3), one usable stratum gives fe but no het, n summed over the strata used")
r2 <- quiet(ss_run_method("meta.re2", ds, "quant", 1L, upstream = up))$results; st <- meta_re2_stat(w$B, w$V); r2 <- r2[match(ids, variant_id)]
ok(all(r2$test == "re2") && near(r2$stat, st$S) && near(r2$p, meta_re2_p(st$S, st$k)) && near(r2$p_base[-2], meta_re2_p_asym(st$S[-2])) && grepl("null=chisq1", r2$rule_other[2]) && grepl("tau2=", r2$rule_other[1]), "meta.re2: p from the exact null for the variant's number of strata, the asymptotic p as p_base, one stratum = chi2(1)")
ra <- quiet(ss_run_method("meta.re2", ds, "quant", 1L, upstream = up, args = list(re2_null = "asymptotic")))$results[match(ids, variant_id)]; ok(near(ra$p[-2], meta_re2_p_asym(st$S[-2])), "meta.re2 with re2_null=asymptotic reports the mixture p")
same <- copy(up[test == "total" & status == "ok"]); same[, beta := 0.3]; rs <- quiet(ss_run_method("meta.re2", ds, "quant", 1L, upstream = same))$results; fs <- quiet(ss_run_method("meta.fe", ds, "quant", 1L, upstream = same))$results[test == "fe"]
ok(near(rs$stat[match(ids, rs$variant_id)], fs$stat[match(ids, fs$variant_id)]^2) && all(grepl("tau2=0;", rs$rule_other, fixed = TRUE)), "meta.re2 = meta.fe (statistic) when every stratum has the same effect")
ok(quiet(ss_run_method("meta.fe", ds, "quant", 1L, upstream = up[status != "ok"]))$call$status == "not_applicable" && throws(meta_wide(rbind(up, up))), "no usable upstream row: not_applicable; duplicated upstream rows stop")
mg <- up[stratum == "G1" & test == "total"][, `:=`(analysis = "mega", stratum = "ALL", method_id = "eng.mega.base", status = "ok")]; mg[, p := runif(.N)]
rm_ <- quiet(ss_run_method("meta.megare2", ds, "quant", 1L, upstream = list(strat = up, mega = mg))); x <- rm_$results[test == "mega_re2"][match(ids, variant_id)]; ac <- rm_$results[test == "acat"][match(ids, variant_id)]
ok(rm_$call$status == "ok" && near(x$stat, qchisq(mg$p, 1, lower.tail = FALSE) + st$S_het) && near(x$p, meta_re2_p(x$stat, st$k)) && near(x$p[2], mg$p[2]), "meta.megare2: S = the mega test's 1-df statistic + RE2's heterogeneity part; with one stratum it is the mega p")
ok(near(ac$p[-2], cmp_cauchy(cbind(mg$p, f$p_het))[-2]) && near(ac$p[2], mg$p[2]) && grepl("mega_only", ac$rule_other[2]), "meta.megare2 acat: Cauchy combination of the mega p and Cochran's Q p")
x0 <- quiet(ss_run_method("meta.megare2", ds, "quant", 1L, upstream = list(strat = same, mega = mg)))$results[test == "mega_re2"]
ok(near(x0$stat[match(ids, x0$variant_id)], qchisq(mg$p, 1, lower.tail = FALSE)), "meta.megare2 reduces to the mega statistic when the strata show no heterogeneity")
ok(throws(ss_run_method("meta.megare2", ds, "quant", 1L, upstream = list(strat = up))), "meta.megare2 without the mega rows stops (the runner asks for both)")
# MR-MEGA's rules that need no program
if (!is.na(ss_find_tool("MR-MEGA"))) {
    r3 <- quiet(ss_run_method("meta.mrmega", ds, "quant", 1L, upstream = up[stratum != "MIX"])); ok(r3$call$status == "not_applicable", "meta.mrmega with 3 strata: not_applicable (MR-MEGA needs one axis + 3 cohorts)")
} else { Sys.setenv(SS_TOOL_MR_MEGA = "/bin/sh"); ss_cmp_probe("mrmega", refresh = TRUE); r3 <- quiet(ss_meta_mrmega(ds, "quant", "A", list(upstream = up[stratum != "MIX"], tmpdir = tmp))); Sys.unsetenv("SS_TOOL_MR_MEGA"); ss_cmp_probe("mrmega", refresh = TRUE)
    ok(inherits(r3, "ss_status") && r3$status == "not_applicable", "meta.mrmega with 3 strata: not_applicable (MR-MEGA needs one axis + 3 cohorts)") }
Sys.setenv(SS_TOOL_MR_MEGA = file.path(tmp, "absent")); rn <- quiet(ss_run_method("meta.mrmega", ds, "quant", 1L, upstream = up)); Sys.unsetenv("SS_TOOL_MR_MEGA")
ok(rn$call$status == "not_installed", "meta.mrmega without the program: not_installed, recorded by the runner")

# ---------------- the pooled main + heterogeneity test ----------------
U <- matrix(rnorm(60), 20, 3); A <- array(rnorm(20 * 9), c(20, 3, 3)); Mm <- array(0, c(20, 3, 3)); for (i in 1:20) Mm[i, , ] <- crossprod(A[i, , ]) + diag(3)
ok(near(hj_quad(U, Mm), vapply(1:20, function(i) sum(U[i, ] * solve(Mm[i, , ], U[i, ])), 0)) && is.na(hj_quad(matrix(1, 1, 2), array(c(1, 1, 1, 1), c(1, 2, 2)))), "hj_quad(): the batched Cholesky gives U' M^-1 U as solve() does; a singular M gives NA")
tt <- hj_tests(U, Mm, matrix(TRUE, 20, 3)); one <- vapply(1:20, function(i) sum(U[i, ])^2 / sum(Mm[i, , ]), 0)
ok(near(tt$main, one) && all(tt$joint >= tt$main - 1e-10) && near(tt$het, tt$joint - tt$main) && all(tt$df_joint == 3), "main = (1'U)^2 / (1'M1); het = joint - main >= 0 (the exact split)")
own <- matrix(TRUE, 20, 3); own[1:10, 3] <- FALSE; own[1:5, 2] <- FALSE; tc <- hj_tests(U, Mm, own)
col2 <- vapply(6:10, function(i) { Aa <- cbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1)); Aa <- cbind(Aa[, 1:2], Aa[, 3]); u <- U[i, ]; sum(u * solve(Mm[i, , ], u)) }, 0)
ok(near(tc$main, one) && identical(tc$df_joint, c(rep(2, 5), rep(3, 15))) && near(tc$joint[6:10], col2) && near(tc$joint[1:5], vapply(1:5, function(i) { Aa <- cbind(c(1, 0, 0), c(0, 1, 1)); u <- drop(U[i, ] %*% Aa); sum(u * solve(t(Aa) %*% Mm[i, , ] %*% Aa, u)) }, 0)),
   "groups without their own column are collapsed into one 'rest' column: the main test is unchanged, the joint test loses the degrees of freedom")
# against R's own score tests (no relatives): logistic (Rao) and Cox (coxph score at the null)
n <- 500; grp <- sample(1:3, n, TRUE); X <- cbind(rnorm(n), grp == 2, grp == 3) * 1; G <- matrix(rbinom(n * 6, 2, 0.3), n, 6); storage.mode(G) <- "double"; D <- lapply(1:3, function(g) G * (grp == g))
yb <- rbinom(n, 1, plogis(-0.5 + 0.5 * X[, 1] + 0.3 * G[, 1])); nm <- hj_null("binary", X, y = yb); mu <- hj_MU(nm, D); tt <- hj_tests(mu$U, mu$M, matrix(TRUE, 6, 3)); g0 <- glm(yb ~ X, family = binomial())
rao1 <- vapply(1:6, function(j) anova(g0, glm(yb ~ X + G[, j], family = binomial()), test = "Rao")$Rao[2], 0); rao3 <- vapply(1:6, function(j) anova(g0, glm(yb ~ X + D[[1]][, j] + D[[2]][, j] + D[[3]][, j], family = binomial()), test = "Rao")$Rao[2], 0)
ok(near(tt$main, rao1, 1e-6) && near(tt$joint, rao3, 1e-6), "binary: mega_main and mega_joint equal R's Rao score tests of the dose and of the three group-specific doses")
yq <- 0.5 * X[, 1] + 0.2 * G[, 2] + rnorm(n); nm <- hj_null("quantitative", X, y = yq); mu <- hj_MU(nm, D); tt <- hj_tests(mu$U, mu$M, matrix(TRUE, 6, 3)); l0 <- lm(yq ~ X); s2 <- sum(resid(l0)^2) / l0$df.residual
sc <- vapply(1:6, function(j) { rg <- resid(lm(G[, j] ~ X)); sum(rg * resid(l0))^2 / (s2 * sum(rg^2)) }, 0)
ok(near(tt$main, sc, 1e-8) && near(tt$beta_main, vapply(1:6, function(j) coef(lm(yq ~ X + G[, j]))[5], 0), 1e-8), "quantitative: mega_main is the score test with the null model's residual variance; its one-step effect is the least-squares estimate")
tm <- rexp(n) / exp(0.4 * X[, 1] + 0.3 * G[, 3]); cz <- runif(n, 0, quantile(tm, 0.8)); time <- round(pmin(tm, cz), 2) + 0.01; ev <- as.integer(tm <= cz)
nm <- hj_null("tte", X, time = time, event = ev); mu <- hj_MU(nm, D); tt <- hj_tests(mu$U, mu$M, matrix(TRUE, 6, 3)); c0 <- survival::coxph(survival::Surv(time, ev) ~ X, ties = "breslow")
cs1 <- vapply(1:6, function(j) survival::coxph(survival::Surv(time, ev) ~ X + G[, j], ties = "breslow", init = c(coef(c0), 0), iter.max = 0)$score, 0)
cs3 <- vapply(1:6, function(j) survival::coxph(survival::Surv(time, ev) ~ X + D[[1]][, j] + D[[2]][, j] + D[[3]][, j], ties = "breslow", init = c(coef(c0), 0, 0, 0), iter.max = 0)$score, 0)
ok(near(tt$main, cs1, 1e-5) && near(tt$joint, cs3, 1e-5), "time to event (with tied times): mega_main and mega_joint equal coxph's score tests at the null model")
# S10: delayed entry (left truncation): the risk sets are counting-process ones, as coxph(Surv(entry, time, event))
set.seed(17); en <- vapply(seq_len(n), function(i) { c <- time[time < time[i]]; if (runif(1) < 0.4 && length(c)) c[sample.int(length(c), 1)] else 0 }, 0)   # 40 % enter late, at someone else's time (exact ties included)
nm <- hj_null("tte", X, time = time, event = ev, entry = en); mu <- hj_MU(nm, D); tt <- hj_tests(mu$U, mu$M, matrix(TRUE, 6, 3)); c0 <- survival::coxph(survival::Surv(en, time, ev) ~ X, ties = "breslow")
cs1 <- vapply(1:6, function(j) survival::coxph(survival::Surv(en, time, ev) ~ X + G[, j], ties = "breslow", init = c(coef(c0), 0), iter.max = 0)$score, 0)
cs3 <- vapply(1:6, function(j) survival::coxph(survival::Surv(en, time, ev) ~ X + D[[1]][, j] + D[[2]][, j] + D[[3]][, j], ties = "breslow", init = c(coef(c0), 0, 0, 0), iter.max = 0)$score, 0)
nm0 <- hj_null("tte", X, time = time, event = ev); tt0 <- hj_tests(hj_MU(nm0, D)$U, hj_MU(nm0, D)$M, matrix(TRUE, 6, 3))
ok(near(tt$main, cs1, 1e-5) && near(tt$joint, cs3, 1e-5) && max(abs(tt0$main - tt$main)) > 1e-3, "S10, time to event with delayed entry: mega_main and mega_joint equal coxph(Surv(entry, time, event))'s score tests; ignoring the entry gives other statistics")
# the kinship term: K by hand, and type I error with sib pairs
kv <- hj_kin(c(1, 2, 3, 4), c(1, 1, 2, 2), 2L, data.table(i = c(1, 2, 3, 1, 2), j = c(2, 1, 4, 3, 2), kinship = c(0.25, 0.25, 0.25, 0.125, 0.5)))
ok(near(kv$R0, c(5, 25)) && near(kv$K, rbind(c(2 * 1 * 2 * 0.5, 1 * 3 * 0.25), c(1 * 3 * 0.25, 2 * 3 * 4 * 0.5))), "hj_kin(): sum over related pairs of r_i r_j 2 Phi_ij by group (a pair listed twice counts once, self pairs ignored)")
calib <- function(type, nfam = 400L, Bv = 3000L) {
    n <- 2L * nfam; fam <- rep(seq_len(nfam), each = 2L); grp <- rep(rep(1:2, each = 2L), length.out = n); p <- runif(Bv, 0.1, 0.5); G <- matrix(0, n, Bv)
    for (s in 1:2) { par <- matrix(rbinom(nfam * Bv * 2L, 1, rep(p, each = nfam * 2L)), nfam * 2L, Bv); o <- seq(1L, 2L * nfam, 2L)
        for (sib in 1:2) { pick <- matrix(rbinom(nfam * Bv, 1, 0.5), nfam, Bv); G[seq(sib, n, 2L), ] <- G[seq(sib, n, 2L), ] + ifelse(pick == 1, par[o, ], par[o + 1L, ]) } }
    X <- cbind(rnorm(n), grp == 2); lin <- 0.3 * X[, 1] + sqrt(0.5) * (sqrt(0.5) * rnorm(nfam)[fam] + sqrt(0.5) * rnorm(n)) + sqrt(0.3) * rnorm(nfam)[fam]
    nm <- if (type == "quantitative") hj_null(type, X, y = lin + rnorm(n, 0, sqrt(0.2))) else if (type == "binary") hj_null(type, X, y = rbinom(n, 1, plogis(-1 + 1.5 * lin))) else { t <- rexp(n) / exp(lin); cc <- runif(n, 0, quantile(t, 0.7)); hj_null("tte", X, time = pmin(t, cc), event = as.integer(t <= cc)) }
    mu <- hj_MU(nm, list(G * (grp == 1), G * (grp == 2))); kv <- hj_kin(nm$r, grp, 2L, data.table(i = seq(1L, n, 2L), j = seq(2L, n, 2L), kinship = 0.25))
    M2 <- mu$M; sg <- sqrt(cbind(M2[, 1, 1], M2[, 2, 2]) / rep(kv$R0, each = Bv)); for (a in 1:2) for (b in 1:2) M2[, a, b] <- M2[, a, b] + sg[, a] * sg[, b] * kv$K[a, b]
    own <- matrix(TRUE, Bv, 2); rate <- function(t) c(mean(pchisq(t$main, 1, lower.tail = FALSE) < 0.05), mean(pchisq(t$joint, 2, lower.tail = FALSE) < 0.05), mean(pchisq(t$het, 1, lower.tail = FALSE) < 0.05))
    rbind(plain = rate(hj_tests(mu$U, mu$M, own)), kin = rate(hj_tests(mu$U, M2, own)))
}
set.seed(1); cq <- calib("quantitative"); cb <- calib("binary"); ct <- calib("tte"); fmt <- function(x) paste(sprintf("%.3f", x), collapse = " ")
ok(all(cq["plain", ] > 0.065) && all(abs(cq["kin", ] - 0.05) < 0.015), paste0("400 sib pairs, heritable quantitative trait, 3000 null variants: without the kinship term the tests are inflated (main joint het at 0.05: ", fmt(cq["plain", ]), "), with it ", fmt(cq["kin", ])))
ok(all(abs(cb["kin", ] - 0.05) < 0.015) && all(cb["kin", ] <= cb["plain", ]), paste0("the same for a binary trait: plain ", fmt(cb["plain", ]), ", with the kinship term ", fmt(cb["kin", ])))
ok(all(abs(ct["kin", ] - 0.05) < 0.02) && all(ct["kin", ] <= ct["plain", ]), paste0("the same for time to event: plain ", fmt(ct["plain", ]), ", with the kinship term ", fmt(ct["kin", ])))
# S5: residual variance that differs by ancestry group (var_anc_ratio = 4) with allele frequencies that differ by group:
# one pooled s^2 inflates the pooled tests; one residual variance per group (the default for quant / mrd) does not
hv <- function(groupvar, n = 3000L, Bv = 3000L, seed = 7L) {
    set.seed(seed); grp <- rep(1:3, length.out = n); X <- cbind(rnorm(n), grp == 2, grp == 3) * 1
    pb <- runif(Bv, 0.1, 0.4); P <- cbind(pb, pmin(pmax(pb + rnorm(Bv, 0, 0.1), 0.03), 0.97), pmin(pmax(pb + rnorm(Bv, 0, 0.1), 0.03), 0.97))
    G <- matrix(rbinom(n * Bv, 2, P[cbind(rep(seq_len(Bv), each = n), rep(grp, Bv))]), n, Bv); storage.mode(G) <- "double"
    y <- 0.3 * X[, 1] + 0.5 * X[, 2] + rnorm(n) * c(1, 1, 2)[grp]
    nm <- hj_null("quantitative", X, y = y, grp = if (groupvar) grp); mu <- hj_MU(nm, lapply(1:3, function(g) G * (grp == g))); tt <- hj_tests(mu$U, mu$M, matrix(TRUE, Bv, 3))
    list(rate = c(main = mean(pchisq(tt$main, 1, lower.tail = FALSE) < 0.05), joint = mean(pchisq(tt$joint, 3, lower.tail = FALSE) < 0.05), het = mean(pchisq(tt$het, 2, lower.tail = FALSE) < 0.05)), s2 = nm$s2)
}
h0 <- hv(FALSE); h1 <- hv(TRUE); lim05 <- qbinom(c(0.005, 0.995), 3000, 0.05) / 3000; fmt3 <- function(x) paste(sprintf("%.3f", x), collapse = " ")
ok(any(h0$rate > lim05[2]) && all(h1$rate >= lim05[1] & h1$rate <= lim05[2]) && abs(max(h1$s2) / min(h1$s2) - 4) < 0.6,
   paste0("S5, var_anc_ratio 4, 3000 null variants: one pooled s^2 gives main joint het at 0.05 ", fmt3(h0$rate), "; one residual variance per group (WLS, ratio ", sprintf("%.2f", max(h1$s2) / min(h1$s2)), ") gives ", fmt3(h1$rate), " (99 % limits ", fmt3(lim05), ")"))
# through the runner on the fixture, all trait types
for (tr in c("quant", "mrd", "binary", "tte")) {
    r <- quiet(ss_run_method("mega.hetjoint", ds, tr, 1L)); x <- r$results
    a <- x[test == "mega_main"]; j <- x[test == "mega_joint"][match(a$variant_id, variant_id)]; h <- x[test == "mega_het"][match(a$variant_id, variant_id)]; o <- j$status == "ok"
    ok(r$call$status == "ok" && identical(sort(unique(x$test)), c("acat", "mega_het", "mega_joint", "mega_main")) && all(x$analysis == "mega") && nrow(a) == m && all(a$status == "ok") && sum(o) > 0 && near(h$stat[o], j$stat[o] - a$stat[o], 1e-6) && all(h$df[o] == j$df[o] - 1) && all(grepl("^null=(lm|glm|cox)_kinvar;", x$rule_other)),
       paste0("mega.hetjoint through the runner, ", tr, ": four tests per variant, het = joint - main, the table passes the contract's validator"))
}
rq <- quiet(ss_run_method("mega.hetjoint", ds, "quant", 1L))$results; rq0 <- quiet(ss_run_method("mega.hetjoint", ds, "quant", 1L, args = list(groupvar = FALSE)))$results
ok(all(grepl("groupvar=1;s2_ratio=", rq$rule_other)) && all(grepl("groupvar=0", rq0$rule_other)) && !identical(rq$p, rq0$p), "mega.hetjoint, quantitative: one residual variance per group by default (groupvar=1 in rule_other); groupvar=FALSE gives the single-variance null")
r0 <- quiet(ss_run_method("mega.hetjoint", ds, "quant", 1L, args = list(group_min_mac = 1e6)))$results
ok(all(r0[test == "mega_main"]$status == "ok") && all(r0[test %in% c("mega_het", "mega_joint", "acat")]$status == "not_applicable"), "mega.hetjoint when no group has enough minor alleles for its own column: the main test stays, het and joint are not_applicable")
rk <- quiet(ss_run_method("mega.hetjoint", ds, "quant", 1L, args = list(kinship_variance = FALSE)))$results
ok(all(grepl("kin_var_share=0.0000", rk$rule_other)) && any(!grepl("kin_var_share=0.0000", quiet(ss_run_method("mega.hetjoint", ds, "quant", 1L))$results$rule_other)), "mega.hetjoint: the kinship term is recorded per variant and can be switched off (kinship_variance=FALSE)")
finish()
