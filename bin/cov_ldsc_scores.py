#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cov_ldsc_scores.py: in-sample, covariate-adjusted LD scores (cov-LDSC) for an admixed cohort.

The method is cov-LDSC: Luo Y, Li X, Wang X, Gazal S, Mercader JM, ... Price AL, Finucane HK,
Raychaudhuri S. Estimating heritability and its enrichment in tissue-specific gene sets in admixed
populations. Hum Mol Genet 2021;30(16):1521-1534. PMID 33987664, DOI 10.1093/hmg/ddab130.
Its reference code is github.com/immunogenomics/cov-ldsc (a Python 2.7 fork of bulik/ldsc, GPL-3).
This file is an independent Python 3 / numpy implementation of the same computation; no code from
either repository is copied. What it does, per chromosome, on the genotypes of the GWAS samples
themselves (in-sample LD, not an external panel):

  1. Each SNP's genotype vector is standardised to mean 0 and SD 1 (missing calls set to the mean;
     SD with divisor n, as ldsc does).
  2. With --cov, the covariates (typically the ancestry PCs used in the GWAS) are regressed out of
     each standardised SNP: y <- y - Q Q'y, where Q is an orthonormal basis of the centred covariate
     columns (QR decomposition). This is exactly the OLS residual on the covariates. cov-LDSC's own
     code applies T = sum_i (c_i . y) c_i to the covariate columns as given, which is the same
     projection only when those columns are already orthonormal (EIGENSOFT .evec eigenvectors are);
     orthonormalising here makes the projection correct for any PC scaling. The residual is then
     re-centred (mean over the non-missing calls, missing calls set to it, as cov-LDSC does) and
     re-scaled to SD 1.
  3. r_jk = y_j . y_k / n for SNP pairs within the window, and the ldsc bias correction
     r2_adj = r2 - (1 - r2) / (n - 2) is applied before summing.
  4. L2_j = sum over SNPs k with |pos_k - pos_j| <= window (j itself included) of r2_adj(j, k).

The window is exact per SNP. ldsc and cov-LDSC process SNPs in chunks (--chunk-size, 50) and round
each window up to a multiple of the chunk, so their L2 can include up to chunk-1 SNPs beyond the
window edge; this implementation does not. --chunk-size here only sets memory use, not the result.

SNP filters, as ldsc applies them: a SNP is dropped when its MAF (from non-missing calls) is
<= --maf (default 0: monomorphic SNPs are dropped) or when every sample is heterozygous or missing.
With --cov, a SNP whose residual has SD < 1e-8 (fully explained by the covariates) is dropped too.
Every drop is counted in the log; nothing is dropped silently.

Outputs, one set per chromosome in the .bim (or only --chr), named so that ldsc's
--ref-ld-chr / --w-ld-chr <out> reads them (ldsc appends "<chr>.l2.ldscore.gz" to the prefix):
  <out><chr>.l2.ldscore.gz   CHR SNP BP L2 (tab-separated, L2 to 3 decimals, as ldsc writes)
  <out><chr>.l2.M            number of SNPs kept
  <out><chr>.l2.M_5_50       number of SNPs kept with MAF > 0.05
  <out><chr>.covld.log       what was read, kept, dropped and why; the covariates and the window

Usage:
  cov_ldsc_scores.py --bfile <plink prefix> --out <prefix> [--cov <FID IID C1 C2 ... file>]
                     [--ld-wind-cm 20 | --ld-wind-kb K | --ld-wind-snps N] [--chr C] [--maf 0]
                     [--chunk-size 200] [--yes-really] [--precision 3]

Fails (exit 1, with the reason on stderr) when: an input file is missing or malformed; the .bed is
not SNP-major or its size does not match the .bim/.fam; a .fam sample has no covariate row; a
covariate value is missing or not numeric; the covariates are collinear (rank-deficient); there are
as many covariates as n - 2 or more; --ld-wind-cm is used and every cM position of a chromosome is
0; positions are not sorted within a chromosome; the window spans the whole chromosome without
--yes-really (as ldsc); or no SNP survives the filters.
"""
from __future__ import print_function

import argparse
import gzip
import os
import sys

import numpy as np

DEFAULT_WIND_CM = 20.0   # cov-LDSC README and the published cov-LD scores use a 20 cM window


def die(msg):
    sys.stderr.write("ERROR: cov_ldsc_scores.py: " + msg + "\n")
    sys.exit(1)


# ---------------------------------------------------------------------------------------------
# PLINK 1 binary reader (SNP-major .bed). Two bits per genotype, low bits first within a byte:
# 00 = homozygous for the first .bim allele, 01 = missing, 10 = heterozygous, 11 = homozygous for
# the second allele. Coded here as the count of the second allele (0, 1, 2) and NaN for missing;
# r2 does not depend on which allele is counted.
# ---------------------------------------------------------------------------------------------
_CODE = np.array([0.0, np.nan, 1.0, 2.0])
_LUT = np.array([[_CODE[(b >> (2 * k)) & 3] for k in range(4)] for b in range(256)])


def read_fam(path):
    if not os.path.isfile(path):
        die("missing .fam: %s" % path)
    ids = []
    with open(path) as fh:
        for i, line in enumerate(fh, 1):
            f = line.split()
            if not f:
                continue
            if len(f) < 2:
                die("%s line %d: fewer than 2 columns" % (path, i))
            ids.append((f[0], f[1]))
    if not ids:
        die("%s has no samples" % path)
    if len(set(ids)) != len(ids):
        die("%s has duplicated FID/IID pairs" % path)
    return ids


def read_bim(path):
    if not os.path.isfile(path):
        die("missing .bim: %s" % path)
    chrom, snp, cm, bp = [], [], [], []
    with open(path) as fh:
        for i, line in enumerate(fh, 1):
            f = line.split()
            if not f:
                continue
            if len(f) < 6:
                die("%s line %d: fewer than 6 columns" % (path, i))
            try:
                cm.append(float(f[2]))
                bp.append(int(f[3]))
            except ValueError:
                die("%s line %d: cM or BP is not a number" % (path, i))
            chrom.append(f[0])
            snp.append(f[1])
    if not snp:
        die("%s has no variants" % path)
    return np.array(chrom), np.array(snp), np.array(cm), np.array(bp)


def open_bed(path, n_snp, n_ind):
    if not os.path.isfile(path):
        die("missing .bed: %s" % path)
    bps = (n_ind + 3) // 4
    size = os.path.getsize(path)
    with open(path, "rb") as fh:
        head = fh.read(3)
    if len(head) < 3 or head[0] != 0x6C or head[1] != 0x1B:
        die("%s: not a PLINK 1 .bed (magic number)" % path)
    if head[2] != 0x01:
        die("%s: not SNP-major (individual-major .bed files are not supported; rewrite with plink --make-bed)" % path)
    if size != 3 + bps * n_snp:
        die("%s: %d bytes, expected %d for %d variants x %d samples (.bim/.fam do not match the .bed)"
            % (path, size, 3 + bps * n_snp, n_snp, n_ind))
    return np.memmap(path, dtype=np.uint8, mode="r", offset=3, shape=(n_snp, bps))


def decode(bed, rows, n_ind):
    """n_ind x len(rows) matrix of allele counts (NaN = missing)."""
    raw = np.asarray(bed[rows, :])                     # (b, bytes)
    g = _LUT[raw].reshape(len(rows), -1)[:, :n_ind]    # (b, n)
    return g.T.copy()


# ---------------------------------------------------------------------------------------------
# Covariates
# ---------------------------------------------------------------------------------------------
def read_cov(path, fam_ids):
    if not os.path.isfile(path):
        die("missing covariate file: %s" % path)
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if f:
                rows.append(f)
    if not rows:
        die("covariate file %s is empty" % path)
    ncol = len(rows[0])
    if ncol < 3:
        die("covariate file %s: need FID IID and at least one covariate column" % path)
    header = None

    def numeric(v):
        try:
            float(v)
            return True
        except ValueError:
            return False
    if not all(numeric(v) for v in rows[0][2:]):
        header = rows[0]
        rows = rows[1:]
    names = header[2:] if header else ["C%d" % (i + 1) for i in range(ncol - 2)]
    table = {}
    for i, f in enumerate(rows, 2 if header else 1):
        if len(f) != ncol:
            die("covariate file %s line %d: %d columns, expected %d" % (path, i, len(f), ncol))
        key = (f[0], f[1])
        if key in table:
            die("covariate file %s: FID/IID %s %s appears twice" % (path, f[0], f[1]))
        try:
            vals = [float(v) for v in f[2:]]
        except ValueError:
            die("covariate file %s line %d: a covariate value is not numeric (missing values are not allowed)" % (path, i))
        if not all(np.isfinite(vals)):
            die("covariate file %s line %d: a covariate value is NA/NaN/Inf (missing values are not allowed)" % (path, i))
        table[key] = vals
    missing = [k for k in fam_ids if k not in table]
    if missing:
        die("covariate file %s has no row for %d of %d .fam samples (first: %s %s); the covariates must cover every sample"
            % (path, len(missing), len(fam_ids), missing[0][0], missing[0][1]))
    C = np.array([table[k] for k in fam_ids], dtype=float)
    n_extra = len(table) - len(fam_ids)
    return C, names, n_extra


def orthonormal_basis(C):
    """Q (n x k) with orthonormal columns spanning the centred covariates; fails on collinearity."""
    n, k = C.shape
    if k >= n - 2:
        die("%d covariates for %d samples: need fewer than n - 2" % (k, n))
    Cc = C - C.mean(axis=0)
    sd = Cc.std(axis=0)
    if np.any(sd == 0):
        die("covariate column(s) %s are constant across the samples" % list(np.where(sd == 0)[0] + 1))
    Q, R = np.linalg.qr(Cc / sd)
    d = np.abs(np.diag(R))
    if d.min() < 1e-8 * max(d.max(), 1.0):
        die("the covariates are collinear (rank %d of %d): drop the redundant column(s)" % (int(np.sum(d >= 1e-8 * d.max())), k))
    # self-check: the basis must be orthonormal (the projection is wrong otherwise)
    err = np.abs(Q.T.dot(Q) - np.eye(k)).max()
    if err > 1e-8:
        die("internal: covariate basis not orthonormal (max |Q'Q - I| = %g)" % err)
    return Q


# ---------------------------------------------------------------------------------------------
# Standardisation (+ covariate projection) of a block of SNPs
# ---------------------------------------------------------------------------------------------
def standardise(G, Q):
    """G: n x b allele counts with NaN. Returns (Y n x b standardised [residualised], ok mask)."""
    miss = np.isnan(G)
    cnt = (~miss).sum(axis=0)
    avg = np.where(cnt > 0, np.nansum(G, axis=0) / np.maximum(cnt, 1), 0.0)
    Y = np.where(miss, avg, G)
    Y = Y - avg
    sd = Y.std(axis=0)
    sd[sd == 0] = 1.0
    Y = Y / sd
    ok = np.ones(G.shape[1], dtype=bool)
    if Q is not None:
        Y = Y - Q.dot(Q.T.dot(Y))
        # re-centre on the non-missing calls and set the missing ones to that mean (as cov-LDSC does)
        Ynm = np.where(miss, 0.0, Y)
        avg2 = np.where(cnt > 0, Ynm.sum(axis=0) / np.maximum(cnt, 1), 0.0)
        Y = np.where(miss, avg2, Y) - avg2
        sd2 = Y.std(axis=0)
        ok = sd2 >= 1e-8
        sd2[~ok] = 1.0
        Y = Y / sd2
    return Y, ok


def snp_filter(bed, rows, n, maf_min, chunk):
    """MAF and 'all het or missing' filters, as ldsc applies them. Returns keep mask, maf array."""
    keep = np.zeros(len(rows), dtype=bool)
    maf = np.zeros(len(rows))
    for a in range(0, len(rows), chunk):
        b = min(a + chunk, len(rows))
        G = decode(bed, rows[a:b], n)
        miss = np.isnan(G)
        nn = (~miss).sum(axis=0)
        f = np.where(nn > 0, np.nansum(G, axis=0) / (2.0 * np.maximum(nn, 1)), 0.0)
        m = np.minimum(f, 1 - f)
        het_or_miss = (miss | (G == 1)).sum(axis=0)
        keep[a:b] = (m > maf_min) & (het_or_miss < n)
        maf[a:b] = m
    return keep, maf


def block_lefts(coords, max_dist):
    """left[j] = first k with coords[j] - coords[k] <= max_dist (coords sorted)."""
    return np.searchsorted(coords, coords - max_dist, side="left")


def ld_scores(bed, rows, n, Q, coords, max_dist, chunk):
    """Exact-window, bias-corrected LD scores for the SNPs in `rows` (already filtered, in order).
    Returns (l2, ok) where ok marks SNPs kept after the covariate projection."""
    m = len(rows)
    left = block_lefts(coords, max_dist)
    denom = float(n - 2) if n > 2 else float(n)
    l2 = np.zeros(m)
    # standardise everything once per chunk and keep a sliding buffer of columns [buf_lo, b)
    Ybuf = np.zeros((n, 0))
    buf_lo = 0
    ok_all = np.ones(m, dtype=bool)
    for a in range(0, m, chunk):
        b = min(a + chunk, m)
        Ynew, ok = standardise(decode(bed, rows[a:b], n), Q)
        ok_all[a:b] = ok
        lo = int(left[a])
        if lo > buf_lo:
            Ybuf = Ybuf[:, lo - buf_lo:]
            buf_lo = lo
        Ybuf = np.hstack([Ybuf, Ynew]) if Ybuf.shape[1] else Ynew
        # rows: new SNPs a..b-1 ; columns: SNPs buf_lo..b-1
        r = Ynew.T.dot(Ybuf) / n
        r2 = r * r
        adj = r2 - (1.0 - r2) / denom
        col = buf_lo + np.arange(Ybuf.shape[1])
        row = a + np.arange(b - a)
        lower = (col[None, :] >= left[row][:, None]) & (col[None, :] < row[:, None])   # pairs k < j in window
        diag = (col[None, :] == row[:, None])
        # SNPs dropped by the projection contribute nothing and get no score
        okcol = np.concatenate([ok_all[buf_lo:a], ok])
        w = adj * lower * okcol[None, :] * ok[:, None]
        l2[a:b] += w.sum(axis=1) + (adj * diag).sum(axis=1) * ok
        l2[buf_lo:b] += w.sum(axis=0)
    return l2, ok_all


def main():
    ap = argparse.ArgumentParser(description="cov-LDSC in-sample covariate-adjusted LD scores (Luo et al. 2021, PMID 33987664)")
    ap.add_argument("--bfile", required=True, help="PLINK 1 prefix (.bed/.bim/.fam): the GWAS samples' own genotypes")
    ap.add_argument("--out", required=True, help="output prefix; files are <out><chr>.l2.ldscore.gz etc.")
    ap.add_argument("--cov", default=None, help="whitespace file: FID IID then covariate columns (header optional); every .fam sample needs a row")
    w = ap.add_mutually_exclusive_group()
    w.add_argument("--ld-wind-cm", type=float, default=None, help="window in cM (default %g, as cov-LDSC)" % DEFAULT_WIND_CM)
    w.add_argument("--ld-wind-kb", type=float, default=None, help="window in kb")
    w.add_argument("--ld-wind-snps", type=int, default=None, help="window in SNPs")
    ap.add_argument("--chr", default=None, help="only this chromosome (as written in the .bim)")
    ap.add_argument("--maf", type=float, default=0.0, help="drop SNPs with MAF <= this (default 0: monomorphic dropped)")
    ap.add_argument("--chunk-size", type=int, default=200, help="SNPs per block (memory only; does not change the result)")
    ap.add_argument("--precision", type=int, default=3, help="decimals written for L2 (ldsc writes 3)")
    ap.add_argument("--yes-really", action="store_true", help="allow a window that spans a whole chromosome (as ldsc)")
    a = ap.parse_args()

    if a.chunk_size < 1:
        die("--chunk-size must be >= 1")
    if a.ld_wind_cm is None and a.ld_wind_kb is None and a.ld_wind_snps is None:
        a.ld_wind_cm = DEFAULT_WIND_CM
    for v, nm in ((a.ld_wind_cm, "--ld-wind-cm"), (a.ld_wind_kb, "--ld-wind-kb"), (a.ld_wind_snps, "--ld-wind-snps")):
        if v is not None and not v > 0:
            die("%s must be > 0" % nm)

    fam = read_fam(a.bfile + ".fam")
    n = len(fam)
    if n < 3:
        die("%d samples: at least 3 are needed for the r2 bias correction" % n)
    chrom, snp, cm, bp = read_bim(a.bfile + ".bim")
    bed = open_bed(a.bfile + ".bed", len(snp), n)

    Q, cov_names, n_extra = None, [], 0
    if a.cov:
        C, cov_names, n_extra = read_cov(a.cov, fam)
        Q = orthonormal_basis(C)

    chroms = [a.chr] if a.chr is not None else list(dict.fromkeys(chrom.tolist()))
    if a.chr is not None and a.chr not in set(chrom.tolist()):
        die("--chr %s: no variant on that chromosome in %s.bim" % (a.chr, a.bfile))

    for c in chroms:
        rows_all = np.where(chrom == c)[0]
        if a.ld_wind_cm is not None:
            coord_all, max_dist, unit = cm[rows_all], a.ld_wind_cm, "cM"
            if np.all(coord_all == 0):
                die("chromosome %s: every cM position in %s.bim is 0, so a cM window cannot be used; add a genetic map "
                    "(plink --cm-map) or use --ld-wind-kb" % (c, a.bfile))
        elif a.ld_wind_kb is not None:
            coord_all, max_dist, unit = bp[rows_all].astype(float), a.ld_wind_kb * 1000.0, "kb"
        else:
            coord_all, max_dist, unit = None, float(a.ld_wind_snps), "SNPs"
        if coord_all is not None and np.any(np.diff(coord_all) < 0):
            die("chromosome %s: positions (%s) are not sorted in %s.bim" % (c, unit, a.bfile))

        keep, maf = snp_filter(bed, rows_all, n, a.maf, a.chunk_size)
        n_maf_drop = int((~keep).sum())
        rows = rows_all[keep]
        if len(rows) == 0:
            die("chromosome %s: no SNP left after the MAF / all-het filter" % c)
        coords = coord_all[keep] if coord_all is not None else np.arange(len(rows), dtype=float)
        left = block_lefts(coords, max_dist)
        if left[-1] == 0 and len(rows) > 1 and not a.yes_really:
            die("chromosome %s: the %g %s window spans the whole chromosome; pass --yes-really to compute whole-chromosome "
                "LD scores (as ldsc requires)" % (c, max_dist if unit != "kb" else a.ld_wind_kb, unit))

        l2, ok = ld_scores(bed, rows, n, Q, coords, max_dist, a.chunk_size)
        n_cov_drop = int((~ok).sum())
        rows, l2, mafk = rows[ok], l2[ok], maf[keep][ok]
        if len(rows) == 0:
            die("chromosome %s: no SNP left after regressing out the covariates" % c)

        out_l2 = "%s%s.l2.ldscore.gz" % (a.out, c)
        fmt = "%%.%df" % a.precision
        with gzip.open(out_l2, "wt") as fh:
            fh.write("CHR\tSNP\tBP\tL2\n")
            for i, j in enumerate(rows):
                fh.write("%s\t%s\t%d\t%s\n" % (chrom[j], snp[j], bp[j], fmt % l2[i]))
        with open("%s%s.l2.M" % (a.out, c), "w") as fh:
            fh.write("%d\n" % len(rows))
        with open("%s%s.l2.M_5_50" % (a.out, c), "w") as fh:
            fh.write("%d\n" % int(np.sum(mafk > 0.05)))
        log = [
            "method\tcov-LDSC (Luo et al. 2021, PMID 33987664); independent Python 3 implementation (bin/cov_ldsc_scores.py)",
            "bfile\t%s" % a.bfile,
            "chromosome\t%s" % c,
            "n_samples\t%d" % n,
            "covariates\t%s" % (",".join(cov_names) if cov_names else "none (unadjusted in-sample LD scores)"),
            "covariate_rows_not_in_fam\t%d" % n_extra,
            "window\t%g %s (exact per SNP)" % (max_dist if unit != "kb" else a.ld_wind_kb, unit),
            "maf_min\t%g" % a.maf,
            "snps_in_bim\t%d" % len(rows_all),
            "snps_dropped_maf_or_all_het\t%d" % n_maf_drop,
            "snps_dropped_explained_by_covariates\t%d" % n_cov_drop,
            "snps_written\t%d" % len(rows),
            "M_5_50\t%d" % int(np.sum(mafk > 0.05)),
            "mean_L2\t%.4f" % float(np.mean(l2)),
            "bias_correction\tr2 - (1 - r2) / (n - 2)",
        ]
        with open("%s%s.covld.log" % (a.out, c), "w") as fh:
            fh.write("\n".join(log) + "\n")
        print("cov_ldsc_scores.py: chr %s: %d SNPs written (%d dropped by MAF/all-het, %d explained by covariates), mean L2 %.3f -> %s"
              % (c, len(rows), n_maf_drop, n_cov_drop, float(np.mean(l2)), out_l2))


if __name__ == "__main__":
    main()
