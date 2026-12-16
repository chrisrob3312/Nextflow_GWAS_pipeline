#!/usr/bin/env python3
"""
sim_evaluate_methods.py - power / type-I error / effect-recovery comparison of analysis
strategies on cohorts from simulate_admixed_cohort.py.

Every simulator option is accepted here too (same names), plus the evaluation options below.
For each replicate the cohort is simulated in memory, every requested method is run under
every requested relatedness handling, and the results are scored against the truth.

Analysis strategies (--methods)
    std            pooled 1-df test of total ALT dosage (covariates + ancestry adjustment)
    std_la         pooled 1-df dosage test conditional on local-ancestry haplotype counts
    tractor        Tractor-GENESIS model: [LA(k-1) | Dose_1..Dose_k], joint k-df test of the
                   dose block conditional on LA, per-ancestry betas, heterogeneity test
    acat           Cauchy (ACAT) combination of the std and tractor joint p-values (omnibus)
    strat_std      std run within each global-ancestry stratum (own PCs/kinship),
                   combined by inverse-variance meta-analysis: fixed (FE) and random (RE,
                   DerSimonian-Laird) effects, Cochran's Q
    strat_tractor  tractor run within each stratum; per-ancestry betas IVW-combined across
                   strata, joint p-values Fisher-combined (what bin/meta_analyze_strata.R does)

Relatedness handling (--relatedness-handling, any subset)
    ignore   GLM / Cox on everyone, kinship not modelled
    prune    GLM / Cox on a maximal unrelated subset (kinship <= --prune-threshold)
    mixed    LMM (quantitative, REML) or logistic GLMM (binary, PQL as in GMMAT) with the
             kinship matrix; for survival there is no frailty model here, so 'mixed' is
             reported as not_available (the R engine uses coxme for that)

Kinship source (--kinship): true (pedigree) or grm (estimated from the simulated genotypes).
Ancestry adjustment (--ancestry-adjust): pcs (PC-AiR-like: PCs on the unrelated set,
related projected), q (true global proportions), none.

Outputs
    <out>.metrics.tsv          long table: scenario_id replicate handling method metric value
    <out>.metrics_summary.tsv  mean and Monte-Carlo SE over replicates
    <out>.variant_results.tsv.gz   per-variant results of the first replicate (--write-variant-results)
    <out>.rep1.*               the first replicate's cohort files for the R engine (--write-files)
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy import linalg as slinalg, optimize, stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simulate_admixed_cohort as sim  # noqa: E402


# ======================================================================================
# Null models: each returns an object with
#   .Py        (N,)  P applied to the (working) response
#   .apply(Z)  (N,m) -> P Z
#   .n, .ok, .note
# ======================================================================================
class NullGLM:
    """Linear or logistic regression; P = W - W X (X'WX)^-1 X'W (W = 1 for gaussian)."""

    def __init__(self, y, X, family):
        self.family = family
        n, p = X.shape
        if family == "gaussian":
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            r = y - X @ beta
            s2 = r @ r / (n - p)
            self.W = np.full(n, 1.0 / s2)
            self.Py = r / s2
        else:
            beta = np.zeros(p)
            for _ in range(50):
                eta = X @ beta
                mu = 1 / (1 + np.exp(-eta))
                W = mu * (1 - mu)
                z = eta + (y - mu) / W
                XtW = X.T * W
                beta_new = np.linalg.solve(XtW @ X + 1e-10 * np.eye(p), XtW @ z)
                if np.max(np.abs(beta_new - beta)) < 1e-8:
                    beta = beta_new
                    break
                beta = beta_new
            eta = X @ beta
            mu = 1 / (1 + np.exp(-eta))
            self.W = mu * (1 - mu)
            self.Py = y - mu
            self.eta = eta
        self.X = X
        self.XtWX_inv = np.linalg.inv((X.T * self.W) @ X)
        self.n = n
        self.ok = True
        self.note = ""

    def apply(self, Z):
        WZ = Z * self.W[:, None]
        return WZ - (self.X * self.W[:, None]) @ (self.XtWX_inv @ (self.X.T @ WZ))


class NullLMM:
    """Gaussian LMM y = Xb + g + e, g ~ N(0, s2g * K2), REML via eigendecomposition of K2."""

    def __init__(self, y, X, K2):
        n, p = X.shape
        lam, U = np.linalg.eigh(K2)
        lam = np.clip(lam, 1e-8, None)
        yt, Xt = U.T @ y, U.T @ X

        def neg_reml(logit_h):
            h = 1 / (1 + np.exp(-logit_h))
            d = h * lam + (1 - h)           # Sigma = s2 * (h K2 + (1-h) I)
            Dinv = 1 / d
            XtDX = (Xt.T * Dinv) @ Xt
            b = np.linalg.solve(XtDX, (Xt.T * Dinv) @ yt)
            r = yt - Xt @ b
            s2 = (r * Dinv) @ r / (n - p)
            ll = -0.5 * ((n - p) * np.log(s2) + np.sum(np.log(d)) + np.linalg.slogdet(XtDX)[1] + (n - p))
            return -ll

        res = optimize.minimize_scalar(neg_reml, bounds=(-12, 12), method="bounded")
        h = 1 / (1 + np.exp(-res.x))
        d = h * lam + (1 - h)
        Dinv = 1 / d
        XtDX = (Xt.T * Dinv) @ Xt
        b = np.linalg.solve(XtDX, (Xt.T * Dinv) @ yt)
        r = yt - Xt @ b
        s2 = (r * Dinv) @ r / (n - p)
        self.h2 = h
        self.Sinv_diag = Dinv / s2       # in rotated space
        self.U, self.Xt = U, Xt
        self.XtSX_inv = np.linalg.inv((Xt.T * self.Sinv_diag) @ Xt)
        self.Py = U @ (self.Sinv_diag * r)
        self.n = n
        self.ok = True
        self.note = f"h2={h:.3f}"

    def apply(self, Z):
        Zt = self.U.T @ Z
        SZ = Zt * self.Sinv_diag[:, None]
        PZt = SZ - (self.Xt * self.Sinv_diag[:, None]) @ (self.XtSX_inv @ (self.Xt.T @ SZ))
        return self.U @ PZt


class NullGLMM:
    """Logistic mixed model by penalised quasi-likelihood (GMMAT-style working model).
    Sigma = tau * K2 + W^-1 on the working response; tau by REML on each working vector."""

    def __init__(self, y, X, K2, max_iter=25):
        n, p = X.shape
        glm = NullGLM(y, X, "binomial")
        eta = glm.eta.copy()                      # start from the fixed-effects fit
        beta = np.zeros(p)
        u = np.zeros(n)
        tau = 0.5
        I = np.eye(n)
        for it in range(max_iter):
            mu = 1 / (1 + np.exp(-eta))
            W = np.clip(mu * (1 - mu), 1e-6, None)
            ytil = eta + (y - mu) / W
            Winv = 1 / W

            def neg_reml(log_tau):
                t = np.exp(log_tau)
                S = t * K2 + np.diag(Winv)
                try:
                    cf = slinalg.cho_factor(S, lower=True, check_finite=False)
                except np.linalg.LinAlgError:
                    return 1e30
                Si_X = slinalg.cho_solve(cf, X, check_finite=False)
                Si_y = slinalg.cho_solve(cf, ytil, check_finite=False)
                XtSX = X.T @ Si_X
                b = np.linalg.solve(XtSX, X.T @ Si_y)
                r = ytil - X @ b
                Si_r = Si_y - Si_X @ b
                ll = -0.5 * (2 * np.sum(np.log(np.diag(cf[0]))) + np.linalg.slogdet(XtSX)[1] + r @ Si_r)
                return -ll

            # bounded search on log(tau), narrowed around the previous estimate after the first pass
            lo, hi = (np.log(1e-4), np.log(50)) if it == 0 else (np.log(tau) - 1.5, np.log(tau) + 1.5)
            res = optimize.minimize_scalar(neg_reml, bounds=(lo, hi), method="bounded", options={"xatol": 0.1})
            tau_new = float(np.exp(res.x))
            S = tau_new * K2 + np.diag(Winv)
            cf = slinalg.cho_factor(S, lower=True, check_finite=False)
            Si = slinalg.cho_solve(cf, I, check_finite=False)
            XtSX_inv = np.linalg.inv(X.T @ Si @ X)
            beta_new = XtSX_inv @ (X.T @ (Si @ ytil))
            r = ytil - X @ beta_new
            u_new = tau_new * (K2 @ (Si @ r))
            eta_new = X @ beta_new + u_new
            # tolerance matches the 1-D search granularity (xatol 0.1 on log tau ~ 5% in tau)
            conv = np.max(np.abs(eta_new - eta)) < 5e-3 and abs(tau_new - tau) < 0.06 * max(tau, 0.01)
            eta, beta, u, tau = eta_new, beta_new, u_new, tau_new
            if conv:
                break
        self.Si, self.X, self.XtSX_inv = Si, X, XtSX_inv
        self.P = Si - Si @ X @ XtSX_inv @ X.T @ Si
        self.Py = self.P @ ytil
        self.tau = tau
        self.n = n
        self.ok = True
        self.note = f"tau={tau:.3f} iters={it + 1}"

    def apply(self, Z):
        return self.P @ Z


class NullCox:
    """Cox model with Breslow ties. Score for a new covariate block uses martingale
    residuals (Py) and the observed-information operator Omega projected on X."""

    def __init__(self, time, status, X):
        n, p = X.shape
        order = np.argsort(time, kind="stable")
        t, d, Xs = time[order], status[order], X[order]
        beta = np.zeros(p)
        for _ in range(30):
            w = np.exp(Xs @ beta)
            # risk set sums (reverse cumulative) : R_i = {j : t_j >= t_i}
            S0 = np.cumsum(w[::-1])[::-1]
            S1 = np.cumsum((w[:, None] * Xs)[::-1], axis=0)[::-1]
            S2 = np.cumsum(np.einsum("i,ij,ik->ijk", w, Xs, Xs)[::-1], axis=0)[::-1]
            # handle ties: use the risk set at the first index of each tied time
            first = np.searchsorted(t, t, side="left")
            S0, S1, S2 = S0[first], S1[first], S2[first]
            xbar = S1 / S0[:, None]
            grad = np.sum(d[:, None] * (Xs - xbar), axis=0)
            info = np.sum(d[:, None, None] * (S2 / S0[:, None, None] - np.einsum("ij,ik->ijk", xbar, xbar)), axis=0)
            step = np.linalg.solve(info + 1e-10 * np.eye(p), grad)
            beta = beta + step
            if np.max(np.abs(step)) < 1e-8:
                break
        w = np.exp(Xs @ beta)
        S0 = np.cumsum(w[::-1])[::-1]
        first = np.searchsorted(t, t, side="left")
        S0 = S0[first]
        # Breslow cumulative hazard at each subject's time: sum over events with t_i <= t_j of 1/S0_i
        inc = np.where(d == 1, 1.0 / S0, 0.0)
        last = np.searchsorted(t, t, side="right") - 1
        H0 = np.cumsum(inc)[last]
        inc2 = np.where(d == 1, 1.0 / S0 ** 2, 0.0)
        S2c = np.cumsum(inc2)[last]            # sum_{events t_i <= t_j} 1/S0_i^2
        mart = d - H0 * w                       # martingale residuals
        # Omega_jk = delta_jk w_j H0_j - w_j w_k S2c(min(t_j,t_k))
        tj = np.arange(n)
        mn = np.minimum.outer(tj, tj)
        Omega = np.diag(w * H0) - np.outer(w, w) * S2c[mn]
        # back to original order
        inv = np.empty(n, dtype=int); inv[order] = np.arange(n)
        self.Omega = Omega[np.ix_(inv, inv)]
        self.Py = mart[inv]
        self.X = X
        OX = self.Omega @ X
        self.OX = OX
        self.XOX_inv = np.linalg.pinv(X.T @ OX)
        self.n = n
        self.ok = True
        self.note = f"events={int(status.sum())}"

    def apply(self, Z):
        OZ = self.Omega @ Z
        return OZ - self.OX @ (self.XOX_inv @ (self.X.T @ OZ))


# ======================================================================================
# Helpers
# ======================================================================================
def prune_unrelated(K, thr):
    """Greedy: repeatedly drop the individual with most related partners above thr."""
    n = K.shape[0]
    adj = (K > thr).astype(int)
    np.fill_diagonal(adj, 0)
    keep = np.ones(n, dtype=bool)
    deg = adj.sum(axis=1)
    while True:
        deg_k = np.where(keep, deg, -1)
        i = int(np.argmax(deg_k))
        if deg_k[i] <= 0:
            break
        keep[i] = False
        deg -= adj[i]
        deg[i] = 0
    return np.where(keep)[0]


def grm_from_genotypes(G):
    p = G.mean(axis=0) / 2
    ok = (p > 0.01) & (p < 0.99)
    Z = (G[:, ok] - 2 * p[ok]) / np.sqrt(2 * p[ok] * (1 - p[ok]))
    return Z @ Z.T / ok.sum()


def compute_pcs(G, n_pcs, unrel_idx=None):
    p = G.mean(axis=0) / 2
    ok = (p > 0.01) & (p < 0.99)
    Z = (G[:, ok] - 2 * p[ok]) / np.sqrt(2 * p[ok] * (1 - p[ok]))
    if unrel_idx is None or len(unrel_idx) < n_pcs + 5:
        U, s, Vt = np.linalg.svd(Z, full_matrices=False)
        return U[:, :n_pcs] * s[:n_pcs]
    Zu = Z[unrel_idx]
    U, s, Vt = np.linalg.svd(Zu, full_matrices=False)
    return Z @ Vt[:n_pcs].T                   # project everyone on the unrelated-set axes


def chi2_sf(stat, df):
    return stats.chi2.sf(stat, df)


def lambda_gc(p, df=1):
    p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
    if len(p) < 10:
        return np.nan
    chi = stats.chi2.isf(p, 1)
    return float(np.median(chi) / stats.chi2.ppf(0.5, 1))


def acat(pvals):
    p = np.clip(np.asarray(pvals, dtype=float), 1e-300, 1 - 1e-16)
    t = np.mean(np.tan((0.5 - p) * np.pi), axis=0)
    return 0.5 - np.arctan(t) / np.pi


# ======================================================================================
# Variant-block score tests, batched over variants
# ======================================================================================
def block_tests(null, Gtot, Dose, LA, mac_min, k, want_tractor=True, want_std=True, want_std_la=True):
    """
    Gtot : (N, M) total dosage
    Dose : (k, N, M) ancestry-specific dosage
    LA   : (k, N, M) haplotype counts
    Returns dict of per-variant arrays.
    """
    N, M = Gtot.shape
    out = {}
    cols = []
    if want_std or want_std_la:
        cols.append(Gtot[:, None, :])                         # (N,1,M)
    if want_tractor:
        cols.append(np.transpose(Dose, (1, 0, 2)))             # (N,k,M)
    if want_tractor or want_std_la:
        cols.append(np.transpose(LA[1:], (1, 0, 2)))          # (N,k-1,M)  (reference = ancestry 0)
    Zb = np.concatenate(cols, axis=1)                          # (N, q, M)
    q = Zb.shape[1]
    Z = Zb.reshape(N, q * M)
    PZ = null.apply(Z).reshape(N, q, M)
    Py = null.Py
    U = np.einsum("nqm,n->mq", Zb, Py)                         # (M, q)
    V = np.einsum("nqm,nrm->mqr", Zb, PZ)                      # (M, q, q)

    idx = 0
    i_g = None
    if want_std or want_std_la:
        i_g = idx; idx += 1
    i_d = None
    if want_tractor:
        i_d = list(range(idx, idx + k)); idx += k
    i_l = None
    if want_tractor or want_std_la:
        i_l = list(range(idx, idx + k - 1)); idx += k - 1

    def cond(Usub, Vsub, test_idx, cond_idx):
        """Schur-complement conditional score pieces for test_idx given cond_idx (per variant)."""
        if not cond_idx:
            return Usub[:, test_idx], Vsub[:, test_idx][:, :, test_idx]
        Vtt = Vsub[:, test_idx][:, :, test_idx]
        Vtc = Vsub[:, test_idx][:, :, cond_idx]
        Vcc = Vsub[:, cond_idx][:, :, cond_idx]
        Vcc_inv = np.linalg.pinv(Vcc + 1e-12 * np.eye(len(cond_idx)))
        Ut = Usub[:, test_idx] - np.einsum("mij,mjk,mk->mi", Vtc, Vcc_inv, Usub[:, cond_idx])
        Vt = Vtt - np.einsum("mij,mjk,mlk->mil", Vtc, Vcc_inv, Vtc)
        return Ut, Vt

    if want_std:
        u = U[:, i_g]; v = V[:, i_g, i_g]
        with np.errstate(divide="ignore", invalid="ignore"):
            stat = u * u / v
            out["std_P"] = chi2_sf(stat, 1)
            out["std_BETA"] = u / v
            out["std_SE"] = 1 / np.sqrt(v)
    if want_std_la:
        Ut, Vt = cond(U, V, [i_g], i_l)
        with np.errstate(divide="ignore", invalid="ignore"):
            stat = Ut[:, 0] ** 2 / Vt[:, 0, 0]
            out["std_la_P"] = chi2_sf(stat, 1)
            out["std_la_BETA"] = Ut[:, 0] / Vt[:, 0, 0]
    if want_tractor:
        # MAC gate per ancestry
        mac = Dose.sum(axis=1).T                               # (M, k)
        keep = mac >= mac_min
        Ut, Vt = cond(U, V, i_d, i_l)                           # (M,k), (M,k,k)
        P_joint = np.full(M, np.nan); df_joint = np.zeros(M, dtype=int)
        beta = np.full((M, k), np.nan); se = np.full((M, k), np.nan)
        P_het = np.full(M, np.nan)
        for m in range(M):
            kk = np.where(keep[m])[0]
            if len(kk) == 0:
                continue
            Um = Ut[m, kk]; Vm = Vt[m][np.ix_(kk, kk)]
            try:
                Vinv = np.linalg.inv(Vm)
            except np.linalg.LinAlgError:
                Vinv = np.linalg.pinv(Vm)
            stat = float(Um @ Vinv @ Um)
            df_joint[m] = len(kk)
            P_joint[m] = chi2_sf(max(stat, 0.0), len(kk))
            b = Vinv @ Um
            beta[m, kk] = b
            se[m, kk] = np.sqrt(np.clip(np.diag(Vinv), 0, None))
            if len(kk) > 1:
                C = np.zeros((len(kk) - 1, len(kk)))
                C[:, 0] = 1; C[np.arange(len(kk) - 1), np.arange(1, len(kk))] = -1
                cb = C @ b
                cov = C @ Vinv @ C.T
                try:
                    qh = float(cb @ np.linalg.solve(cov, cb))
                    P_het[m] = chi2_sf(max(qh, 0.0), len(kk) - 1)
                except np.linalg.LinAlgError:
                    pass
        out["tractor_P"] = P_joint; out["tractor_DF"] = df_joint
        out["tractor_BETA"] = beta; out["tractor_SE"] = se; out["tractor_P_HET"] = P_het
    return out


# ======================================================================================
# Meta-analysis helpers
# ======================================================================================
def ivw_meta(betas, ses):
    """betas, ses: (S, M) with NaN for missing strata. Returns dict FE/RE/Q."""
    b = np.asarray(betas, float); s = np.asarray(ses, float)
    ok = np.isfinite(b) & np.isfinite(s) & (s > 0)
    w = np.where(ok, 1 / s ** 2, 0.0)
    b0 = np.where(ok, b, 0.0)
    sw = w.sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        bfe = (w * b0).sum(axis=0) / sw
        sefe = 1 / np.sqrt(sw)
        Q = (w * (b0 - bfe) ** 2).sum(axis=0)
        kS = ok.sum(axis=0)
        df = np.clip(kS - 1, 0, None)
        Cc = sw - (w ** 2).sum(axis=0) / sw
        tau2 = np.clip((Q - df) / Cc, 0, None)
        wr = np.where(ok, 1 / (s ** 2 + tau2[None, :]), 0.0)
        bre = (wr * b0).sum(axis=0) / wr.sum(axis=0)
        sere = 1 / np.sqrt(wr.sum(axis=0))
        P_fe = chi2_sf((bfe / sefe) ** 2, 1)
        P_re = chi2_sf((bre / sere) ** 2, 1)
        P_Q = np.where(df > 0, chi2_sf(Q, np.maximum(df, 1)), np.nan)
    return dict(BETA_FE=bfe, SE_FE=sefe, P_FE=P_fe, BETA_RE=bre, SE_RE=sere, P_RE=P_re, P_Q=P_Q, K=kS)


def fisher_combine(P):
    P = np.asarray(P, float)
    ok = np.isfinite(P) & (P > 0)
    stat = -2 * np.where(ok, np.log(np.clip(P, 1e-300, 1)), 0).sum(axis=0)
    k = ok.sum(axis=0)
    with np.errstate(invalid="ignore"):
        return np.where(k > 0, chi2_sf(stat, 2 * np.maximum(k, 1)), np.nan)


# ======================================================================================
# One replicate
# ======================================================================================
def design_matrix(c, idx, args, K_sub, kin_available):
    """Covariates [1, age, sex, (stratum dummies), ancestry adjustment] for individuals idx."""
    N = len(idx)
    cols = [np.ones(N), c["age"][idx], c["sex"][idx].astype(float)]
    if args.stratum_covariate:
        st = c["stratum"][idx]
        levels = list(dict.fromkeys(st.tolist()))
        for lv in levels[1:]:
            cols.append((st == lv).astype(float))
    if args.ancestry_adjust == "q":
        Q = c["Q"][idx]
        for a in range(Q.shape[1] - 1):
            cols.append(Q[:, a + 1])
    elif args.ancestry_adjust == "pcs":
        G = c["G"][idx]
        unrel = prune_unrelated(K_sub, args.prune_threshold) if kin_available else None
        n_pcs = min(args.n_pcs, N // 20)
        if n_pcs > 0:
            pcs = compute_pcs(G, n_pcs, unrel)
            cols += [pcs[:, j] for j in range(pcs.shape[1])]
    X = np.column_stack(cols)
    # drop constant / collinear columns
    keep = [0] + [j for j in range(1, X.shape[1]) if np.std(X[:, j]) > 1e-12]
    X = X[:, keep]
    q, r = np.linalg.qr(X)
    ind = np.abs(np.diag(r)) > 1e-8 * np.abs(r[0, 0])
    return X[:, ind]


def fit_null(c, idx, args, handling, K_full):
    """Returns (null, idx_used, note). handling in ignore|prune|mixed."""
    ttype = args.trait_type
    K_sub = K_full[np.ix_(idx, idx)] if K_full is not None else None
    kin_available = K_sub is not None
    if handling == "prune":
        if not kin_available:
            return None, idx, "no kinship for pruning"
        keep = prune_unrelated(K_sub, args.prune_threshold)
        idx = idx[keep]
        K_sub = K_sub[np.ix_(keep, keep)]
    X = design_matrix(c, idx, args, K_sub, kin_available)
    tn = args.trait_name
    if ttype == "survival":
        if handling == "mixed":
            return None, idx, "not_available (no frailty model in the Python evaluator)"
        null = NullCox(c["trait"][f"{tn}_time"][idx].astype(float), c["trait"][f"{tn}_status"][idx].astype(float), X)
    elif ttype == "binary":
        y = c["trait"][tn][idx].astype(float)
        if handling == "mixed":
            if not kin_available:
                return None, idx, "no kinship"
            null = NullGLMM(y, X, 2 * K_sub)
        else:
            null = NullGLM(y, X, "binomial")
    else:
        y = c["trait"][tn][idx].astype(float)
        if handling == "mixed":
            if not kin_available:
                return None, idx, "no kinship"
            null = NullLMM(y, X, 2 * K_sub)
        else:
            null = NullGLM(y, X, "gaussian")
    return null, idx, null.note


def run_methods(c, args, handling, K_full, methods):
    """Run all methods under one relatedness handling. Returns (results dict, notes)."""
    k = len(c["anc_labels"])
    M = len(c["pos"])
    res, notes = {}, {}
    pooled = [m for m in methods if m in ("std", "std_la", "tractor", "acat")]
    N_all = len(c["ids"])
    all_idx = np.arange(N_all)

    if pooled:
        null, idx, note = fit_null(c, all_idx, args, handling, K_full)
        notes["pooled"] = note
        if null is not None:
            t0 = time.time()
            bt = block_tests(null, c["G"][idx], c["ancdose"][:, :, idx].transpose(0, 2, 1).astype(float),
                             c["hapcount"][:, :, idx].transpose(0, 2, 1).astype(float), args.mac_min, k,
                             want_tractor=("tractor" in methods or "acat" in methods),
                             want_std=("std" in methods or "acat" in methods), want_std_la=("std_la" in methods))
            notes["pooled_time"] = time.time() - t0
            notes["pooled_n"] = len(idx)
            for key, val in bt.items():
                res[key] = val
            if "acat" in methods and "std_P" in bt and "tractor_P" in bt:
                res["acat_P"] = acat(np.vstack([bt["std_P"], bt["tractor_P"]]))

    strat_methods = [m for m in methods if m.startswith("strat_")]
    if strat_methods:
        strata = list(dict.fromkeys(c["stratum"].tolist()))
        small = [s for s in strata if (c["stratum"] == s).sum() < args.min_stratum_n]
        groups = {s: np.where(c["stratum"] == s)[0] for s in strata if s not in small}
        if small:
            pooled_idx = np.concatenate([np.where(c["stratum"] == s)[0] for s in small])
            if len(pooled_idx) >= args.min_stratum_n:
                groups["OTHER"] = pooled_idx
        sb, ss, sp_joint, sbeta, sse = [], [], [], [], []
        st_time = 0.0
        for s, idx in groups.items():
            null, idx2, note = fit_null(c, idx, args, handling, K_full)
            notes[f"stratum_{s}"] = f"n={len(idx2)} {note}"
            if null is None:
                continue
            t0 = time.time()
            bt = block_tests(null, c["G"][idx2], c["ancdose"][:, :, idx2].transpose(0, 2, 1).astype(float),
                             c["hapcount"][:, :, idx2].transpose(0, 2, 1).astype(float), args.mac_min, k,
                             want_tractor=("strat_tractor" in methods), want_std=("strat_std" in methods),
                             want_std_la=False)
            st_time += time.time() - t0
            if "strat_std" in methods:
                sb.append(bt["std_BETA"]); ss.append(bt["std_SE"])
            if "strat_tractor" in methods:
                sp_joint.append(bt["tractor_P"]); sbeta.append(bt["tractor_BETA"]); sse.append(bt["tractor_SE"])
        notes["strat_time"] = st_time
        if sb:
            meta = ivw_meta(np.vstack(sb), np.vstack(ss))
            res["strat_std_fe_P"] = meta["P_FE"]; res["strat_std_re_P"] = meta["P_RE"]
            res["strat_std_Q_P"] = meta["P_Q"]; res["strat_std_BETA"] = meta["BETA_FE"]
        if sp_joint:
            res["strat_tractor_P"] = fisher_combine(np.vstack(sp_joint))
            B = np.stack(sbeta); S = np.stack(sse)             # (S, M, k)
            beta_meta = np.full((M, k), np.nan)
            for a in range(k):
                meta = ivw_meta(B[:, :, a], S[:, :, a])
                beta_meta[:, a] = meta["BETA_RE"]
            res["strat_tractor_BETA"] = beta_meta
    return res, notes


# ======================================================================================
# Scoring
# ======================================================================================
def score(c, res, args, alphas):
    """Return list of (method, metric, value)."""
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)   # all-NaN ancestries (MAC gate) are expected
    M = len(c["pos"])
    causal = np.zeros(M, dtype=bool); causal[c["causal"]] = True
    # null set: the unlinked null chromosome when simulated; otherwise variants farther than
    # --null-exclude-mb from every causal variant (admixture LD reaches several cM)
    pos = c["pos"]
    on_null_chrom = c["chrom"] != c["chrom"][0]
    if on_null_chrom.any():
        nullset = on_null_chrom
    else:
        near = np.zeros(M, dtype=bool)
        for m in c["causal"]:
            near |= np.abs(pos - pos[m]) <= args.null_exclude_mb * 1e6
        nullset = ~near
    out = []
    pcols = {
        "std": "std_P", "std_la": "std_la_P", "tractor": "tractor_P", "acat": "acat_P",
        "strat_std_fe": "strat_std_fe_P", "strat_std_re": "strat_std_re_P", "strat_tractor": "strat_tractor_P",
    }
    for method, col in pcols.items():
        if col not in res:
            continue
        P = res[col]
        pc = P[causal]; pn = P[nullset]
        for a in alphas:
            out.append((method, f"power_{a:g}", float(np.nanmean(pc < a)) if len(pc) else np.nan))
            out.append((method, f"t1e_{a:g}", float(np.nanmean(pn < a)) if len(pn) else np.nan))
        out.append((method, "mean_neglog10P_causal", float(np.nanmean(-np.log10(np.clip(pc, 1e-300, 1))))))
        out.append((method, "lambda_gc", lambda_gc(pn)))
        out.append((method, "n_tested", float(np.isfinite(P).sum())))
    # heterogeneity detection
    if "tractor_P_HET" in res:
        ph = res["tractor_P_HET"]
        for a in (0.05, 1e-3):
            out.append(("tractor", f"het_detect_{a:g}", float(np.nanmean(ph[causal] < a))))
            out.append(("tractor", f"het_false_{a:g}", float(np.nanmean(ph[nullset] < a))))
    if "strat_std_Q_P" in res:
        pq = res["strat_std_Q_P"]
        for a in (0.05, 1e-3):
            out.append(("strat_std_fe", f"het_detect_{a:g}", float(np.nanmean(pq[causal] < a))))
            out.append(("strat_std_fe", f"het_false_{a:g}", float(np.nanmean(pq[nullset] < a))))
    # per-ancestry effect recovery at causal variants (truth: B, multiplied by mean stratum multiplier)
    truthB = c["B"]
    for method, col, secol in (("tractor", "tractor_BETA", "tractor_SE"), ("strat_tractor", "strat_tractor_BETA", None)):
        if col not in res:
            continue
        Bhat = res[col][c["causal"]]
        for a, lab in enumerate(c["anc_labels"]):
            err = Bhat[:, a] - truthB[:, a]
            out.append((method, f"beta_bias_{lab}", float(np.nanmean(err))))
            out.append((method, f"beta_rmse_{lab}", float(np.sqrt(np.nanmean(err ** 2)))))
            if secol and secol in res:
                se = res[secol][c["causal"]][:, a]
                cover = np.abs(err) <= 1.96 * se
                out.append((method, f"ci95_coverage_{lab}", float(np.nanmean(cover))))
            # per-ancestry power at 1e-5 for the ancestry-specific test
            if secol and secol in res:
                z = Bhat[:, a] / res[secol][c["causal"]][:, a]
                pa = chi2_sf(z ** 2, 1)
                out.append((method, f"anc_power_1e-05_{lab}", float(np.nanmean(pa < 1e-5))))
    if "std_BETA" in res:
        # pooled 1-df beta vs the ancestry-dose-weighted average true effect
        Bhat = res["std_BETA"][c["causal"]]
        D = c["ancdose"][:, c["causal"], :].astype(float)          # (k, C, N)
        wts = D.sum(axis=2); wts = wts / np.clip(wts.sum(axis=0, keepdims=True), 1, None)
        truth_avg = (truthB.T * wts).sum(axis=0)
        out.append(("std", "beta_bias_vs_avg", float(np.nanmean(Bhat - truth_avg))))
    return out


# ======================================================================================
# Main
# ======================================================================================
def get_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
                                parents=[sim.get_parser(add_help=False, require_out=False)])
    p.add_argument("--scenario-id", default="scenario")
    p.add_argument("--replicates", type=int, default=5)
    p.add_argument("--methods", default="std,std_la,tractor,acat,strat_std,strat_tractor")
    p.add_argument("--relatedness-handling", default="ignore,prune,mixed")
    p.add_argument("--kinship", choices=["true", "grm"], default="true")
    p.add_argument("--prune-threshold", type=float, default=2 ** -4.5, help="kinship above this = related (3rd degree)")
    p.add_argument("--ancestry-adjust", choices=["pcs", "q", "none"], default="pcs")
    p.add_argument("--n-pcs", type=int, default=10)
    p.add_argument("--stratum-covariate", action="store_true", help="add stratum dummies to pooled models")
    p.add_argument("--mac-min", type=int, default=10)
    p.add_argument("--min-stratum-n", type=int, default=30)
    p.add_argument("--alphas", default="5e-8,1e-6,1e-5,1e-4,1e-3,0.01,0.05")
    p.add_argument("--null-exclude-mb", type=float, default=2.0)
    p.add_argument("--write-variant-results", action="store_true")
    p.add_argument("--write-files", action="store_true", help="write the first replicate's cohort files (<out>.rep1.*)")
    p.add_argument("--threads", type=int, default=0, help="BLAS threads (0 = leave as is)")
    return p


def main(argv=None):
    args = get_parser().parse_args(argv)
    if args.out is None:
        sys.exit("--out is required")
    if args.n_null_variants == 0:
        args.n_null_variants = args.n_variants      # evaluator default: an equally sized null chromosome
    if args.threads > 0:
        os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = str(args.threads)
    methods = [m for m in args.methods.split(",") if m]
    handlings = [h for h in args.relatedness_handling.split(",") if h]
    alphas = [float(a) for a in args.alphas.split(",")]
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)

    rows = []       # scenario, rep, handling, method, metric, value
    notes_all = {}
    base_seed = args.seed
    for rep in range(1, args.replicates + 1):
        args.seed = base_seed + rep - 1
        t0 = time.time()
        c = sim.simulate(args, write=False)
        if rep == 1 and args.write_files:
            a2 = argparse.Namespace(**vars(args)); a2.out = f"{args.out}.rep1"
            sim.write_outputs(a2, c)
        K_full = c["K"] if args.kinship == "true" else grm_from_genotypes(c["G"]) / 2.0
        rep_notes = {}
        for h in handlings:
            res, notes = run_methods(c, args, h, K_full, methods)
            rep_notes[h] = notes
            for method, metric, val in score(c, res, args, alphas):
                rows.append((args.scenario_id, rep, h, method, metric, val))
            for key in ("pooled_time", "strat_time", "pooled_n"):
                if key in notes:
                    rows.append((args.scenario_id, rep, h, "_run", key, float(notes[key])))
            if rep == 1 and args.write_variant_results:
                write_variant_results(f"{args.out}.variant_results.{h}.tsv.gz", c, res)
        rows.append((args.scenario_id, rep, "all", "_run", "replicate_seconds", time.time() - t0))
        notes_all[rep] = rep_notes
        if not args.quiet:
            print(f"[{args.scenario_id}] replicate {rep}/{args.replicates} done in {time.time() - t0:.1f}s", flush=True)

    with open(f"{args.out}.metrics.tsv", "w") as fh:
        fh.write("scenario_id\treplicate\thandling\tmethod\tmetric\tvalue\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    summarize(rows, f"{args.out}.metrics_summary.tsv")
    with open(f"{args.out}.run_notes.json", "w") as fh:
        json.dump({"args": {k: v for k, v in vars(args).items()}, "notes": notes_all}, fh, indent=1, default=str)
    if not args.quiet:
        print_summary(rows, alphas)


def summarize(rows, path):
    agg = {}
    for sc, rep, h, m, metric, v in rows:
        agg.setdefault((sc, h, m, metric), []).append(v)
    with open(path, "w") as fh:
        fh.write("scenario_id\thandling\tmethod\tmetric\tmean\tmc_se\tn_rep\n")
        for (sc, h, m, metric), vals in agg.items():
            v = np.array(vals, float); v = v[np.isfinite(v)]
            if len(v) == 0:
                fh.write(f"{sc}\t{h}\t{m}\t{metric}\tnan\tnan\t0\n"); continue
            se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
            fh.write(f"{sc}\t{h}\t{m}\t{metric}\t{v.mean():.6g}\t{se:.3g}\t{len(v)}\n")


def print_summary(rows, alphas):
    a_show = [a for a in (1e-5, 5e-8) if a in alphas] or [alphas[0]]
    agg = {}
    for sc, rep, h, m, metric, v in rows:
        agg.setdefault((h, m, metric), []).append(v)
    methods = sorted({m for (_, m, _) in agg if not m.startswith("_")})
    handlings = sorted({h for (h, _, _) in agg if h != "all"})
    print("\nmethod            handling   " + "  ".join(f"power@{a:g}" for a in a_show) + "   t1e@1e-3   lambda")
    for h in handlings:
        for m in methods:
            def g(metric):
                v = np.array(agg.get((h, m, metric), [np.nan]), float)
                return np.nanmean(v) if np.isfinite(v).any() else np.nan
            if not np.isfinite(g("lambda_gc")):
                continue
            pw = "  ".join(f"{g(f'power_{a:g}'):10.3f}" for a in a_show)
            print(f"{m:17s} {h:10s} {pw}   {g('t1e_0.001'):8.4f}   {g('lambda_gc'):6.3f}")


def write_variant_results(path, c, res):
    import gzip
    k = len(c["anc_labels"])
    cols = ["CHR", "POS", "ID", "causal"]
    vec = {}
    for key, val in res.items():
        if val.ndim == 1:
            vec[key] = val
        else:
            for a in range(val.shape[1]):
                vec[f"{key}_{c['anc_labels'][a]}"] = val[:, a]
    cols += list(vec.keys())
    causal = np.zeros(len(c["pos"]), dtype=int); causal[c["causal"]] = 1
    with gzip.open(path, "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for m in range(len(c["pos"])):
            row = [str(c["chrom"][m]), str(c["pos"][m]), c["var_ids"][m], str(causal[m])] + [f"{vec[kk][m]:.6g}" for kk in vec]
            fh.write("\t".join(row) + "\n")


if __name__ == "__main__":
    main()
