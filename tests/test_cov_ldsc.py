#!/usr/bin/env python3
"""
Self-test for bin/cov_ldsc_scores.py (cov-LDSC in-sample, covariate-adjusted LD scores; Luo et al.
2021, PMID 33987664).

Simulates a small two-way admixed cohort: each child has a global ancestry proportion theta, and
each SNP's genotype is drawn from the allele frequency of the child's ancestry mixture, so every pair
of SNPs is correlated through theta (admixture LD) on top of the short-range LD built into blocks of
nearby SNPs. Then checks, against a brute-force numpy computation of the whole correlation matrix:

  * unadjusted in-sample LD scores equal the brute-force sum of r2 - (1 - r2)/(n - 2) over the window;
  * covariate-adjusted LD scores equal the brute force on the OLS residuals of each standardised SNP
    on the covariates (the projection cov-LDSC describes), with missing calls handled as cov-LDSC does;
  * the adjustment lowers the LD scores (admixture LD removed) and leaves them near the
    no-admixture value, while unadjusted scores are inflated;
  * rescaling / shifting the PCs does not change the adjusted scores (the PCs are orthonormalised;
    cov-LDSC's own formula applied to unscaled PCs would give a different, wrong answer);
  * the chunk size changes memory only, not the result;
  * .l2.M / .l2.M_5_50 counts, file names that ldsc --ref-ld-chr reads, and the log;
  * it fails closed: missing covariate row, NA covariate, collinear covariates, a .bed that does not
    match the .bim/.fam, all-zero cM with a cM window, a whole-chromosome window without --yes-really.

    python3 tests/test_cov_ldsc.py           (exit 0 only if every check passed)
Light: 300 samples x 240 SNPs; one process; no R.
"""
import gzip
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "bin", "cov_ldsc_scores.py")
PY = sys.executable

npass = 0
nfail = 0


def ok(msg):
    global npass
    npass += 1
    print("  ok   " + msg)


def bad(msg):
    global nfail
    nfail += 1
    print("  FAIL " + msg)


def check(cond, msg, detail=""):
    if cond:
        ok(msg)
    else:
        bad(msg + (": " + detail if detail else ""))


# ------------------------------------------------------------------ simulation
def simulate(rng, n=300, n_blocks=40, block=3, miss_rate=0.0):
    """Two chromosomes; returns G (n x m allele counts, NaN missing), bim rows, theta."""
    theta = rng.beta(2.0, 2.0, size=n)                        # global ancestry of each child
    cols, bim = [], []
    for chrom in ("1", "2"):
        pos = 10000
        for b in range(n_blocks):
            p1, p2 = rng.uniform(0.05, 0.95, size=2)
            while abs(p1 - p2) < 0.4:                         # strongly differentiated: admixture LD is visible
                p1, p2 = rng.uniform(0.05, 0.95, size=2)
            # haplotype ancestry ~ theta; allele drawn from that ancestry's frequency
            a1 = rng.random(n) < theta
            a2 = rng.random(n) < theta
            h1 = np.where(a1, rng.random(n) < p1, rng.random(n) < p2).astype(float)
            h2 = np.where(a2, rng.random(n) < p1, rng.random(n) < p2).astype(float)
            for k in range(block):
                if k > 0:                                     # short-range LD: copy the haplotypes with 15% resampled
                    flip1 = rng.random(n) < 0.15
                    flip2 = rng.random(n) < 0.15
                    h1 = np.where(flip1, np.where(a1, rng.random(n) < p1, rng.random(n) < p2), h1).astype(float)
                    h2 = np.where(flip2, np.where(a2, rng.random(n) < p1, rng.random(n) < p2), h2).astype(float)
                g = h1 + h2
                cols.append(g)
                pos += int(rng.integers(2000, 30000))
                bim.append((chrom, "%s_%d_%d" % (chrom, b, k), pos / 1e6, pos))   # cM = Mb for the test
    G = np.column_stack(cols)
    # one monomorphic SNP to be dropped by the MAF filter
    G[:, 5] = 0.0
    if miss_rate > 0:
        G[rng.random(G.shape) < miss_rate] = np.nan
    return G, bim, theta


def write_plink(prefix, G, bim, fids):
    n, m = G.shape
    with open(prefix + ".fam", "w") as fh:
        for f in fids:
            fh.write("%s %s 0 0 0 -9\n" % (f, f))
    with open(prefix + ".bim", "w") as fh:
        for (c, s, cm, bp) in bim:
            fh.write("%s\t%s\t%.6f\t%d\tA\tG\n" % (c, s, cm, bp))
    code = {0.0: 0, 1.0: 2, 2.0: 3}
    bps = (n + 3) // 4
    out = bytearray(b"\x6c\x1b\x01")
    for j in range(m):
        row = bytearray(bps)
        for i in range(n):
            v = G[i, j]
            c = 1 if np.isnan(v) else code[float(v)]
            row[i // 4] |= c << (2 * (i % 4))
        out += row
    with open(prefix + ".bed", "wb") as fh:
        fh.write(bytes(out))


# ------------------------------------------------------------------ brute force
def standardise_bf(g):
    miss = np.isnan(g)
    avg = np.nanmean(g)
    y = np.where(miss, avg, g) - avg
    sd = y.std()
    return y / (sd if sd > 0 else 1.0), miss


def brute_force(G, bim, chrom, wind, C=None):
    idx = [j for j, r in enumerate(bim) if r[0] == chrom]
    n = G.shape[0]
    Ys, keep = [], []
    for j in idx:
        g = G[:, j]
        nn = np.sum(~np.isnan(g))
        f = np.nansum(g) / (2.0 * nn)
        het_or_miss = np.sum(np.isnan(g) | (g == 1))
        if not (min(f, 1 - f) > 0 and het_or_miss < n):
            continue
        y, miss = standardise_bf(g)
        if C is not None:
            X = np.column_stack([np.ones(n), C])
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            r = y - X.dot(beta)                              # OLS residual on intercept + covariates
            avg2 = r[~miss].mean()
            r = np.where(miss, avg2, r) - avg2
            r = r / r.std()
            y = r
        Ys.append(y)
        keep.append(j)
    Y = np.column_stack(Ys)
    R = Y.T.dot(Y) / n
    R2 = R * R
    adj = R2 - (1 - R2) / (n - 2)
    pos = np.array([bim[j][2] for j in keep])
    W = np.abs(pos[:, None] - pos[None, :]) <= wind
    return [bim[j][1] for j in keep], (adj * W).sum(axis=1)


def read_l2(path):
    with gzip.open(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in fh]
    return head, [r[1] for r in rows], np.array([float(r[3]) for r in rows])


def run(args):
    p = subprocess.run([PY, "-I", SCRIPT] + args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    return p.returncode, p.stdout, p.stderr


def main():
    rng = np.random.default_rng(20261218)
    W = tempfile.mkdtemp(prefix="covldsc_test_")
    n = 300
    fids = ["K%03d" % i for i in range(n)]
    G, bim, theta = simulate(rng, n=n)
    bf = os.path.join(W, "toy")
    write_plink(bf, G, bim, fids)

    # covariates: PC1 and PC2 from the standardised genotypes (as a GWAS would use), FID IID header
    Gs = np.column_stack([standardise_bf(G[:, j])[0] for j in range(G.shape[1])])
    U, S, _ = np.linalg.svd(Gs, full_matrices=False)
    PCs = U[:, :2] * S[:2]                                   # NOT orthonormal: scaled by singular values
    covf = os.path.join(W, "pcs.txt")
    with open(covf, "w") as fh:
        fh.write("FID IID PC1 PC2\n")
        for f, (a, b) in zip(fids, PCs):
            fh.write("%s %s %.10f %.10f\n" % (f, f, a, b))
    wind = 0.5   # cM (= 500 kb here)

    print("== the toy .bed is read by PLINK as written (an outside check on the 2-bit coding)")
    plink2 = shutil.which("plink2")
    if plink2:
        p = subprocess.run([plink2, "--bfile", bf, "--export", "A", "--threads", "1", "--memory", "640", "--out", os.path.join(W, "raw_export")],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        if p.returncode == 0:
            with open(os.path.join(W, "raw_export.raw")) as fh:
                counted = [h.rsplit("_", 1)[1] for h in fh.readline().split()[6:]]
                A = np.array([[np.nan if v == "NA" else float(v) for v in l.split()[6:]] for l in fh])
            # G counts the .bim column-6 allele ("G"); .raw names the allele it counts after the last "_"
            E = np.column_stack([G[:, j] if a == "G" else 2 - G[:, j] for j, a in enumerate(counted)])
            check(A.shape == G.shape and set(counted) <= {"A", "G"} and np.allclose(E, A),
                  "plink2 --export A reads the toy genotypes back exactly (%d x %d, counted allele %s)" % (A.shape + ("/".join(sorted(set(counted))),)))
        else:
            bad("plink2 --export A failed: " + p.stderr[-400:])
    else:
        print("  skip plink2 not on PATH: the 2-bit coding is checked only through the brute force")

    print("== cov_ldsc_scores.py: unadjusted in-sample LD scores vs brute force")
    rc, out, err = run(["--bfile", bf, "--out", os.path.join(W, "raw."), "--ld-wind-cm", str(wind), "--precision", "8"])
    check(rc == 0, "runs without covariates (rc 0)", err)
    for c in ("1", "2"):
        head, snps, l2 = read_l2(os.path.join(W, "raw.%s.l2.ldscore.gz" % c))
        bsn, bl2 = brute_force(G, bim, c, wind)
        check(head == ["CHR", "SNP", "BP", "L2"], "chr %s: ldscore header is CHR SNP BP L2 (ldsc's own)" % c, str(head))
        check(snps == bsn and np.max(np.abs(l2 - bl2)) < 1e-6,
              "chr %s: %d unadjusted L2 equal the brute force (max |diff| %.2e)" % (c, len(snps), np.max(np.abs(l2 - bl2)) if snps == bsn else -1))
    m1 = open(os.path.join(W, "raw.1.l2.M")).read().strip()
    m550 = open(os.path.join(W, "raw.1.l2.M_5_50")).read().strip()
    keep1 = [j for j, r in enumerate(bim) if r[0] == "1" and j != 5]
    maf = [min(np.nanmean(G[:, j]) / 2, 1 - np.nanmean(G[:, j]) / 2) for j in keep1]
    check(m1 == str(len(keep1)) and m550 == str(sum(1 for v in maf if v > 0.05)),
          ".l2.M = SNPs kept (%s, the monomorphic one dropped), .l2.M_5_50 = those with MAF > 0.05 (%s)" % (m1, m550))
    log = open(os.path.join(W, "raw.1.covld.log")).read()
    check("snps_dropped_maf_or_all_het\t1" in log and "covariates\tnone" in log, "log counts the dropped monomorphic SNP and says no covariates")

    print("== covariate-adjusted (cov-LDSC) LD scores vs brute force")
    rc, out, err = run(["--bfile", bf, "--out", os.path.join(W, "adj."), "--cov", covf, "--ld-wind-cm", str(wind), "--precision", "8"])
    check(rc == 0, "runs with PC1 + PC2 as covariates (rc 0)", err)
    adj_all, raw_all = [], []
    for c in ("1", "2"):
        _, snps, l2 = read_l2(os.path.join(W, "adj.%s.l2.ldscore.gz" % c))
        bsn, bl2 = brute_force(G, bim, c, wind, C=PCs)
        check(snps == bsn and np.max(np.abs(l2 - bl2)) < 1e-6,
              "chr %s: adjusted L2 equal the brute force on OLS residuals (max |diff| %.2e)" % (c, np.max(np.abs(l2 - bl2)) if snps == bsn else -1))
        adj_all.append(l2)
        raw_all.append(read_l2(os.path.join(W, "raw.%s.l2.ldscore.gz" % c))[2])
    adj_all = np.concatenate(adj_all)
    raw_all = np.concatenate(raw_all)
    # what the LD scores would be with no admixture LD: brute force after regressing out the TRUE theta
    true_all = np.concatenate([brute_force(G, bim, c, wind, C=theta[:, None])[1] for c in ("1", "2")])
    check(raw_all.mean() - adj_all.mean() > 0.5,
          "adjustment removes admixture LD: mean L2 %.3f unadjusted -> %.3f adjusted" % (raw_all.mean(), adj_all.mean()))
    check(abs(adj_all.mean() - true_all.mean()) < 0.1 and abs(raw_all.mean() - true_all.mean()) > 0.5,
          "adjusted mean L2 %.3f is near the no-admixture value %.3f (true theta regressed out); unadjusted %.3f is not"
          % (adj_all.mean(), true_all.mean(), raw_all.mean()))
    check(np.corrcoef(adj_all, true_all)[0, 1] > 0.95,
          "adjusted L2 track the no-admixture L2 SNP by SNP (r = %.3f)" % np.corrcoef(adj_all, true_all)[0, 1])

    print("== the PCs' scale does not matter (orthonormalised); cov-LDSC's raw formula on unscaled PCs would")
    covf2 = os.path.join(W, "pcs_scaled.txt")
    with open(covf2, "w") as fh:          # no header this time; PC1 x 1000 + 7, PC2 x 0.001 - 3
        for f, (a, b) in zip(fids, PCs):
            fh.write("%s %s %.12g %.12g\n" % (f, f, a * 1000 + 7, b * 0.001 - 3))
    rc, out, err = run(["--bfile", bf, "--out", os.path.join(W, "adj2."), "--cov", covf2, "--ld-wind-cm", str(wind), "--precision", "8"])
    l2b = read_l2(os.path.join(W, "adj2.1.l2.ldscore.gz"))[2]
    l2a = read_l2(os.path.join(W, "adj.1.l2.ldscore.gz"))[2]
    check(rc == 0 and np.max(np.abs(l2a - l2b)) < 1e-6, "rescaled/shifted PCs (no header) give the same L2 (max |diff| %.2e)" % np.max(np.abs(l2a - l2b)))
    # cov-LDSC's T = sum_i (c_i . y) c_i on the PCs as given is not a projection unless they are orthonormal
    j = [k for k, r in enumerate(bim) if r[0] == "1"][0]
    y, _ = standardise_bf(G[:, j])
    T = sum(np.dot(PCs[:, i], y) * PCs[:, i] for i in range(2))
    yn = y - T
    X = np.column_stack([np.ones(n), PCs])
    yo = y - X.dot(np.linalg.lstsq(X, y, rcond=None)[0])
    check(np.max(np.abs(yn - yo)) > 1.0, "the raw formula on non-orthonormal PCs is not the OLS residual (max |diff| %.1f): why the script orthonormalises" % np.max(np.abs(yn - yo)))

    print("== chunk size is memory only; missing calls; kb window; two chromosomes")
    res = []
    for cs in ("1", "7", "1000"):
        rc, out, err = run(["--bfile", bf, "--out", os.path.join(W, "cs%s." % cs), "--cov", covf, "--ld-wind-cm", str(wind), "--precision", "8", "--chunk-size", cs])
        res.append(read_l2(os.path.join(W, "cs%s.2.l2.ldscore.gz" % cs))[2] if rc == 0 else None)
    check(all(r is not None for r in res) and max(np.max(np.abs(res[0] - r)) for r in res) < 1e-9, "chunk sizes 1, 7, 1000 give identical L2")
    Gm, bimm, _ = simulate(np.random.default_rng(7), n=200, n_blocks=20, miss_rate=0.03)
    bfm = os.path.join(W, "miss")
    fm = ["M%03d" % i for i in range(200)]
    write_plink(bfm, Gm, bimm, fm)
    Cm = np.random.default_rng(8).normal(size=(200, 3))
    covm = os.path.join(W, "covm.txt")
    with open(covm, "w") as fh:
        for f, r in zip(fm, Cm):
            fh.write("%s %s %s\n" % (f, f, " ".join("%.10f" % v for v in r)))
    rc, out, err = run(["--bfile", bfm, "--out", os.path.join(W, "miss."), "--cov", covm, "--ld-wind-kb", "300", "--precision", "8"])
    if rc == 0:
        _, snps, l2 = read_l2(os.path.join(W, "miss.1.l2.ldscore.gz"))
        bimkb = [(c, s, bp / 1000.0, bp) for (c, s, cm, bp) in bimm]
        bsn, bl2 = brute_force(Gm, bimkb, "1", 300.0, C=Cm)
        check(snps == bsn and np.max(np.abs(l2 - bl2)) < 1e-6, "3%% missing calls + 3 covariates + 300 kb window equal the brute force (max |diff| %.2e)"
              % (np.max(np.abs(l2 - bl2)) if snps == bsn else -1))
    else:
        bad("missing-call run failed: " + err)
    check(os.path.exists(os.path.join(W, "miss.2.l2.ldscore.gz")) and os.path.exists(os.path.join(W, "miss.2.l2.M_5_50")),
          "one set of files per chromosome, named <out><chr>.l2.ldscore.gz as ldsc --ref-ld-chr reads them")
    rc, out, err = run(["--bfile", bf, "--out", os.path.join(W, "def."), "--cov", covf, "--chr", "2", "--yes-really"])
    lg = open(os.path.join(W, "def.2.covld.log")).read() if rc == 0 else ""
    check(rc == 0 and "window\t20 cM" in lg and not os.path.exists(os.path.join(W, "def.1.l2.ldscore.gz")),
          "default window is 20 cM (cov-LDSC's); --chr writes only that chromosome")

    print("== fails closed")
    covx = os.path.join(W, "cov_missing_row.txt")
    with open(covx, "w") as fh:
        for f, (a, b) in list(zip(fids, PCs))[:-1]:
            fh.write("%s %s %.6f %.6f\n" % (f, f, a, b))
    rc, out, err = run(["--bfile", bf, "--out", os.path.join(W, "x."), "--cov", covx])
    check(rc == 1 and "no row for 1 of 300 .fam samples" in err, "a .fam sample without a covariate row", err.strip())
    covna = os.path.join(W, "cov_na.txt")
    with open(covna, "w") as fh:
        for i, (f, (a, b)) in enumerate(zip(fids, PCs)):
            fh.write("%s %s %s %.6f\n" % (f, f, "NA" if i == 3 else "%.6f" % a, b))
    rc, out, err = run(["--bfile", bf, "--out", os.path.join(W, "x."), "--cov", covna])
    check(rc == 1 and ("not numeric" in err or "NA/NaN" in err), "an NA covariate", err.strip())
    covcol = os.path.join(W, "cov_col.txt")
    with open(covcol, "w") as fh:
        for f, (a, b) in zip(fids, PCs):
            fh.write("%s %s %.10f %.10f %.10f\n" % (f, f, a, b, 2 * a - b))
    rc, out, err = run(["--bfile", bf, "--out", os.path.join(W, "x."), "--cov", covcol])
    check(rc == 1 and "collinear" in err, "collinear covariates", err.strip())
    with open(os.path.join(W, "short.bed"), "wb") as fh:
        fh.write(open(bf + ".bed", "rb").read()[:-10])
    for ext in (".bim", ".fam"):
        with open(os.path.join(W, "short" + ext), "w") as fh:
            fh.write(open(bf + ext).read())
    rc, out, err = run(["--bfile", os.path.join(W, "short"), "--out", os.path.join(W, "x.")])
    check(rc == 1 and "do not match the .bed" in err, "a .bed whose size does not match the .bim/.fam", err.strip())
    for ext in (".bed", ".fam"):
        with open(os.path.join(W, "nocm" + ext), "wb") as fh:
            fh.write(open(bf + ext, "rb").read())
    with open(os.path.join(W, "nocm.bim"), "w") as fh:
        for (c, s, cm, bp) in bim:
            fh.write("%s\t%s\t0\t%d\tA\tG\n" % (c, s, bp))
    rc, out, err = run(["--bfile", os.path.join(W, "nocm"), "--out", os.path.join(W, "x.")])
    check(rc == 1 and "every cM position" in err, "all-zero cM with a cM window", err.strip())
    rc, out, err = run(["--bfile", bf, "--out", os.path.join(W, "x."), "--ld-wind-cm", "50"])
    check(rc == 1 and "--yes-really" in err, "a window spanning the whole chromosome without --yes-really", err.strip())
    rc, out, err = run(["--bfile", os.path.join(W, "nope"), "--out", os.path.join(W, "x.")])
    check(rc == 1 and "missing .fam" in err, "missing PLINK files", err.strip())

    print("\n%d passed, %d failed" % (npass, nfail))
    if nfail == 0:
        shutil.rmtree(W, ignore_errors=True)
    else:
        print("work files kept in " + W)
    sys.exit(0 if nfail == 0 else 1)


if __name__ == "__main__":
    main()
