#!/usr/bin/env python3
"""
toy.py: simulated inputs for the MultiSuSiE tests (tests/test_multisusie.sh; docs/methods/MULTISUSIE.md)

    python3 tests/multisusie/toy.py --out DIR [--model quantitative|survival] [--seed 1]

Writes, under DIR, what the GWAS stage would have written for one trait 'toy' on one chromosome (chr22), in the
pipeline's layouts, so the real scripts run on it unchanged:
  handoff/genotypes/chr22.phased.dose.vcf.gz (+ .csi)   phased hard calls of every sample (three strata + 20
                                                        samples that no stratum tested), samples shuffled
  results/gwas/toy/<S>.sumstats.gz                      each stratum's table: the adapter's columns and '## ' lines
  results/gwas/toy/<S>/null_model.rds                   key$samples (the tested samples, in their own order),
                                                        key$model, and the null (GENESIS-like fit$resid.marginal /
                                                        fit$outcome; or the Cox null's type and n_events)
  results/gwas/toy/POOLED.ivw_descriptive.sumstats.gz   the IVW fixed effect, '## method=IVW fixed effect; ...'
  truth.tsv                                             the causal variants and their effects
The three strata (EUR-, AFR- and AMR-like) copy their haplotypes from different founder sets with different
recombination rates, so their LD differs. The trait has one causal variant (--n_causal 2: two, about 1.2 Mb
apart, so two windows are fine-mapped and the merge has overlapping windows to resolve).

The module is also imported by the unit tests and the Cox simulation (tests/multisusie/sim_cox.py) for its
haplotype simulator and its association tests.
"""

import argparse
import gzip
import os
import shutil
import subprocess
import sys

import numpy as np

CHROM = "chr22"
STRATA = {             # name: (N, founders, switch probability between neighbouring variants, drift)
    "EUR": (450, 6, 0.03, 0.10),
    "AFR": (400, 14, 0.12, 0.05),
    "AMR": (550, 9, 0.06, 0.08),
}
BASES = np.array(list("ACGT"))


# ---------------------------------------------------------------------------------------------------
# genotypes
# ---------------------------------------------------------------------------------------------------
def founders(rng, P, n_founders, base_freq, drift, copy=0.3, noise=0.05):
    """Founder haplotypes (n_founders x P, 0/1) with stratum frequencies drifted from base_freq (Balding-Nichols).
    With probability `copy` a variant repeats the previous variant's founder alleles (each changed with probability
    `noise`), which puts blocks of variants in strong LD; the blocks differ between strata (their founders do)."""
    a = base_freq * (1 - drift) / drift
    b = (1 - base_freq) * (1 - drift) / drift
    f = np.clip(rng.beta(a, b), 0.02, 0.98)
    F = (rng.random((n_founders, P)) < f).astype(np.int8)
    rep = rng.random(P) < copy
    flip = (rng.random((n_founders, P)) < noise).astype(np.int8)
    for j in range(1, P):
        if rep[j]:
            F[:, j] = F[:, j - 1] ^ flip[:, j]
    return F


def mosaic(rng, F, n_hap, switch, mutation=0.002):
    """Haplotypes copied from founder rows F as a mosaic: a new founder at each variant with probability switch."""
    n_f, P = F.shape
    sw = rng.random((n_hap, P)) < switch
    sw[:, 0] = True
    pick = rng.integers(0, n_f, size=(n_hap, P))
    last = np.maximum.accumulate(np.where(sw, np.arange(P), 0), axis=1)
    src = np.take_along_axis(pick, last, axis=1)
    H = F[src, np.arange(P)[None, :]]
    H ^= (rng.random((n_hap, P)) < mutation).astype(np.int8)
    return H


def simulate_strata(rng, P, spec=None, base_freq=None):
    """{stratum: haplotypes (2N x P int8)}; the strata share base frequencies but not founders or LD."""
    spec = spec or STRATA
    if base_freq is None:
        base_freq = rng.uniform(0.05, 0.95, size=P)
    out = {}
    for s, (n, nf, sw, drift) in spec.items():
        out[s] = mosaic(rng, founders(rng, P, nf, base_freq, drift), 2 * n, sw)
    return out


def dosage(H):
    """Haplotypes (2N x P) -> ALT counts (N x P)."""
    return (H[0::2] + H[1::2]).astype(np.int8)


def variant_sites(rng, P, start, step):
    pos = start + step * np.arange(P) + rng.integers(0, step // 2, size=P)
    ref = rng.integers(0, 4, size=P)
    alt = (ref + rng.integers(1, 4, size=P)) % 4
    ref, alt = BASES[ref], BASES[alt]
    ids = [f"{CHROM}:{p}:{r}:{a}" for p, r, a in zip(pos, ref, alt)]
    return pos.astype(np.int64), ref, alt, ids


def write_vcf(path, pos, ref, alt, ids, samples, H, bcftools="bcftools"):
    """A phased VCF of haplotypes H (2 * len(samples) x P), bgzipped and indexed (.csi) with bcftools."""
    plain = path[:-3] if path.endswith(".gz") else path
    with open(plain, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={CHROM},length=60000000>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        h1, h2 = H[0::2], H[1::2]
        for j in range(len(pos)):
            gts = "\t".join(f"{a}|{b}" for a, b in zip(h1[:, j], h2[:, j]))
            fh.write(f"{CHROM}\t{pos[j]}\t{ids[j]}\t{ref[j]}\t{alt[j]}\t.\tPASS\t.\tGT\t{gts}\n")
    subprocess.run([bcftools, "view", "-Oz", "-o", path, plain], check=True)
    subprocess.run([bcftools, "index", "-f", "-c", path], check=True)
    os.remove(plain)


# ---------------------------------------------------------------------------------------------------
# association tests
# ---------------------------------------------------------------------------------------------------
def ols_assoc(G, y, C=None):
    """Per-variant linear regression of y on each column of G with covariates C (and an intercept):
    beta, se, two-sided normal p, and the residualized y (y minus its fit on C)."""
    from scipy.stats import norm
    n = len(y)
    X0 = np.ones((n, 1)) if C is None else np.column_stack([np.ones(n), C])
    Q, _ = np.linalg.qr(X0)
    yr = y - Q @ (Q.T @ y)
    Gf = G.astype(float)
    Gr = Gf - Q @ (Q.T @ Gf)
    ss = np.sum(Gr * Gr, axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        beta = (Gr.T @ yr) / ss
        rss = np.sum(yr * yr) - beta ** 2 * ss
        se = np.sqrt(rss / (n - X0.shape[1] - 1) / ss)
        p = 2 * norm.sf(np.abs(beta / se))
    return beta, se, p, yr


def cox_score(G, time, event):
    """The one-step Cox estimate of each variant from the null (no covariates; Breslow, continuous times):
    U = sum over events of (g_i - mean of g over the risk set), I = sum over events of the risk-set variance of g,
    b = U / I, se = 1 / sqrt(I). Exact for the score test; the one Newton step from beta = 0 of the partial
    likelihood, so close to coxph's estimate for the small effects of GWAS loci (checked in sim_cox.py)."""
    order = np.argsort(-time, kind="stable")              # risk set of the i-th largest time: everyone before it
    Gs = G[order].astype(float)
    ev = event[order].astype(bool)
    n_at = np.arange(1, len(time) + 1, dtype=float)[:, None]
    s1 = np.cumsum(Gs, axis=0)
    s2 = np.cumsum(Gs * Gs, axis=0)
    m = s1 / n_at
    v = s2 / n_at - m * m
    U = np.sum((Gs - m)[ev], axis=0)
    I = np.sum(v[ev], axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        b = U / I
        se = 1.0 / np.sqrt(I)
    return b, se


def norm_p(b, se):
    from scipy.stats import norm
    with np.errstate(divide="ignore", invalid="ignore"):
        return 2 * norm.sf(np.abs(b / se))


# ---------------------------------------------------------------------------------------------------
# the pipeline's tables
# ---------------------------------------------------------------------------------------------------
def fmtv(x):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "NA"
    return f"{x:.8g}" if isinstance(x, float) else str(x)


def stratum_table(path, stratum, trait, model, ids, pos, ref, alt, G, beta, se, p, n_events=None, se_p=None,
                  testable=None, extra_meta=()):
    """A stratum's table in the adapter's layout (columns the MultiSuSiE scripts read)."""
    n = G.shape[0]
    ac = G.sum(axis=0).astype(float)
    eaf = ac / (2 * n)
    mac = np.minimum(ac, 2 * n - ac)
    if se_p is None:
        se_p = se
    if testable is None:
        testable = (mac >= 20).astype(int)
    meta = [f"## stratum={stratum}", f"## trait={trait}", f"## model={model}", f"## n={n}"]
    if n_events is not None:
        meta.append(f"## n_events={n_events}")
    meta += ["## sample_exclusion=none", *extra_meta]
    cols = ["STRATUM", "CHR", "POS", "ID", "REF", "ALT", "N", "MAC_STRATUM", "EAF", "BETA_TOTAL", "SE_TOTAL",
            "P_TOTAL", "TESTABLE_TOTAL", "SE_P_TOTAL"]
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(meta) + "\n" + "\t".join(cols) + "\n")
        for j in range(len(ids)):
            ok = np.isfinite(beta[j]) and np.isfinite(se[j]) and mac[j] > 0
            row = [stratum, CHROM, str(pos[j]), ids[j], ref[j], alt[j], str(n), fmtv(float(mac[j])), fmtv(float(eaf[j])),
                   fmtv(float(beta[j])) if ok else "NA", fmtv(float(se[j])) if ok else "NA",
                   fmtv(float(p[j])) if ok else "NA", str(int(testable[j])) if ok else "NA",
                   fmtv(float(se_p[j])) if ok else "NA"]
            fh.write("\t".join(row) + "\n")


def pooled_table(path, trait, ids, pos, ref, alt, per_stratum, method="IVW fixed effect"):
    """The pooled table (bin/meta_analyze_strata.R --method fixed) from {S: (beta, se_p, testable)}."""
    W = np.zeros(len(ids)); WB = np.zeros(len(ids)); K = np.zeros(len(ids)); T = np.ones(len(ids), dtype=bool)
    for b, s, t in per_stratum.values():
        ok = np.isfinite(b) & np.isfinite(s) & (s > 0)
        w = np.where(ok, 1 / np.where(ok, s, 1) ** 2, 0)
        W += w; WB += w * np.where(ok, b, 0); K += ok
        T &= ~ok | (t == 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        beta = WB / W
        se = 1 / np.sqrt(W)
    p = norm_p(beta, se)
    with gzip.open(path, "wt") as fh:
        fh.write(f"## trait={trait}\n## method={method}; a variant with fewer than two stratum estimates is not "
                 "pooled (NA)\n## se_source=SE_P_TOTAL\n")
        fh.write("CHR\tPOS\tID\tREF\tALT\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\tTESTABLE_TOTAL\n")
        for j in np.argsort(np.where(K >= 2, p, 2), kind="stable"):
            ok = K[j] >= 2
            fh.write("\t".join([CHROM, str(pos[j]), ids[j], ref[j], alt[j],
                                fmtv(float(beta[j])) if ok else "NA", fmtv(float(se[j])) if ok else "NA",
                                fmtv(float(p[j])) if ok else "NA", str(int(T[j])) if ok else "NA"]) + "\n")


NULL_R = r"""
args <- commandArgs(TRUE)
d <- read.delim(args[1], stringsAsFactors = FALSE)
model <- args[2]; ev <- if (args[3] == "NA") NA_real_ else as.numeric(args[3])
key <- list(samples = d$sample, model = model, covariates = "sex")
ops <- NULL
if (model == "survival") {
    nm <- list(type = "cox", model = "toy Cox null", martingale = rep(0, nrow(d)), n_events = ev)
    # as bin/tractor_model.R cox_ops: the covariate matrix (Xc) and the Cox strata live in proj_crossprod's environment
    mk <- function(Xc, strata) { force(Xc); force(strata); function(D) crossprod(D) }
    ops <- list(type = "cox", PY = rep(0, nrow(d)), proj_crossprod = mk(cbind(sex = d$sex), NULL))
} else {
    nm <- list(fit = data.frame(outcome = d$y, resid.marginal = d$resid), model.matrix = cbind(1, d$sex))
}
saveRDS(list(key = key, null_ops = ops, nullmod = nm, method = "toy"), args[4])
"""


def null_model(path, samples, model, y=None, resid=None, sex=None, n_events=None, rscript="Rscript"):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tsv = path + ".tmp.tsv"
    rfile = path + ".tmp.R"
    n = len(samples)
    with open(tsv, "w") as fh:
        fh.write("sample\ty\tresid\tsex\n")
        for i in range(n):
            fh.write(f"{samples[i]}\t{(y[i] if y is not None else 0):.10g}\t{(resid[i] if resid is not None else 0):.10g}\t"
                     f"{(sex[i] if sex is not None else 0)}\n")
    with open(rfile, "w") as fh:
        fh.write(NULL_R)
    subprocess.run([rscript, rfile, tsv, model, str(n_events if n_events is not None else "NA"), path], check=True)
    os.remove(tsv)
    os.remove(rfile)


# ---------------------------------------------------------------------------------------------------
def make(out, model="quantitative", seed=1, P=400, n_causal=1, effect=None, bcftools="bcftools", rscript="Rscript",
         start=10_000_001, step=10_000, extra_samples=20):
    rng = np.random.default_rng(seed)
    trait = "toy"
    pos, ref, alt, ids = variant_sites(rng, P, start, step)
    H = simulate_strata(rng, P)
    G = {s: dosage(h) for s, h in H.items()}
    # causal: common in every stratum, in the middle of the region (a 3 Mb window around it fits the data)
    maf = np.min([np.minimum(g.mean(0) / 2, 1 - g.mean(0) / 2) for g in G.values()], axis=0)
    # (two or more: one from each part of the middle 40 %, so they lie in different windows' central Mb)
    edges = np.linspace(0.3, 0.7, n_causal + 1) if n_causal > 1 else np.array([0.3, 0.7])
    causal = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mid = np.flatnonzero((maf > 0.15) & (pos > start + lo * P * step) & (pos < start + hi * P * step))
        causal.append(rng.choice(mid))
    causal = np.sort(np.array(causal))
    if effect is None:
        effect = 0.35 if model == "quantitative" else 0.45
    eff = effect * np.where(rng.random(n_causal) < 0.5, -1, 1)
    gwas = os.path.join(out, "results", "gwas", trait)
    os.makedirs(gwas, exist_ok=True)
    per = {}
    all_samples, all_haps = [], []
    for s, g in G.items():
        n = g.shape[0]
        samples = [f"{s}_{i:04d}" for i in range(n)]
        sex = rng.integers(0, 2, size=n)
        lp = g[:, causal].astype(float) @ eff
        if model == "quantitative":
            y = 0.3 * sex + lp + rng.normal(size=n)
            b, se, p, yr = ols_assoc(g, y, sex[:, None])
            stratum_table(os.path.join(gwas, f"{s}.sumstats.gz"), s, trait, model, ids, pos, ref, alt, g, b, se, p)
            null_model(os.path.join(gwas, s, "null_model.rds"), samples, model, y=y, resid=yr, sex=sex, rscript=rscript)
        else:
            t = rng.exponential(1.0 / np.exp(lp))
            tau = np.quantile(t, 0.3)
            ev = (t <= tau).astype(int)
            t = np.minimum(t, tau)
            b, se = cox_score(g, t, ev)
            p = norm_p(b, se)
            stratum_table(os.path.join(gwas, f"{s}.sumstats.gz"), s, trait, model, ids, pos, ref, alt, g, b, se, p,
                          n_events=int(ev.sum()))
            null_model(os.path.join(gwas, s, "null_model.rds"), samples, model, n_events=int(ev.sum()), sex=sex, rscript=rscript)
        ac = g.sum(0)
        per[s] = (b, se, (np.minimum(ac, 2 * n - ac) >= 20).astype(int))
        all_samples += samples
        all_haps.append(H[s])
    pooled_table(os.path.join(gwas, "POOLED.ivw_descriptive.sumstats.gz"), trait, ids, pos, ref, alt, per)
    # the VCF: every stratum's samples plus some no stratum tested, in a shuffled order
    Hx = mosaic(rng, founders(rng, P, 8, np.full(P, 0.5), 0.2), 2 * extra_samples, 0.05)
    all_samples += [f"NOTTESTED_{i:03d}" for i in range(extra_samples)]
    Hall = np.vstack(all_haps + [Hx])
    perm = rng.permutation(len(all_samples))
    hidx = np.column_stack([2 * perm, 2 * perm + 1]).ravel()
    geno = os.path.join(out, "handoff", "genotypes")
    os.makedirs(geno, exist_ok=True)
    write_vcf(os.path.join(geno, "chr22.phased.dose.vcf.gz"), pos, ref, alt, ids,
              [all_samples[i] for i in perm], Hall[hidx], bcftools=bcftools)
    with open(os.path.join(out, "truth.tsv"), "w") as fh:
        fh.write("ID\tPOS\tEFFECT\n")
        for j, e in zip(causal, eff):
            fh.write(f"{ids[j]}\t{pos[j]}\t{e:.4f}\n")
    return {"ids": ids, "pos": pos, "causal": [ids[j] for j in causal], "G": G, "H": H}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--model", choices=["quantitative", "survival"], default="quantitative")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--n_variants", type=int, default=400)
    ap.add_argument("--n_causal", type=int, default=1)
    ap.add_argument("--bcftools", default=shutil.which("bcftools") or "bcftools")
    ap.add_argument("--rscript", default=shutil.which("Rscript") or "Rscript")
    a = ap.parse_args(argv)
    r = make(a.out, a.model, a.seed, a.n_variants, a.n_causal, bcftools=a.bcftools, rscript=a.rscript)
    print(f"toy ({a.model}, seed {a.seed}): {len(r['ids'])} variants, causal {','.join(r['causal'])}: {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
