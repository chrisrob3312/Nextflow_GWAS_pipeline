#!/usr/bin/env python3
"""
multisusie_ld.py: in-sample LD of one stratum in one window, for MultiSuSiE (docs/methods/MULTISUSIE.md, "LD")

    multisusie_ld.py --vcf HANDOFF/genotypes/chr6.phased.dose.vcf.gz --region 6:25000001-28000000 \\
        --samples results/multisusie/os/inputs/EUR.samples.txt --ids window_ids.txt --out EUR.ld.npy [--bcftools PATH]

The LD is computed on exactly what the stratum's test was computed on:
  - the samples: the stratum's null model's samples (--samples, one per line; bin/multisusie_inputs.R writes them),
    every one of which must be in the VCF (bcftools refuses otherwise, and so does this script);
  - the genotype: the ALT hard-call count from the phased GT of the bundle's dose VCF (the adapter's dose,
    docs/SUMSTATS_SCHEMA.md "Genotype dose"), coded per ALT allele as the tables are, so r is signed on the ALT dose;
    a missing call is mean-imputed, as the adapter does, and counted;
  - the variants: matched to the tables by chr:pos:ref:alt. A variant whose alleles are the other way round in the VCF
    (chr:pos:alt:ref) stops the run, naming it (no silent flip), and so does a variant the VCF does not have.
The matrix is float32 and dense, checked symmetric with a unit diagonal; a variant monomorphic in these samples has
a NaN row and column (bin/run_multisusie.py allows that only where the stratum has no estimate for it).
bcftools: the gwas-r env's (the SLURM route passes its path with --bcftools), or the Nextflow module's env.

Used as a library by bin/run_multisusie.py (stratum_genotypes); the command line writes one .npy for checking.
"""

import argparse
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multisusie_common import (InputError, chrom_key, ld_from_z, read_bcftools_genotypes,   # noqa: E402
                               split_id, standardize)

QUERY_FMT = "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n"


def vcf_contig(vcf, chrom, bcftools="bcftools"):
    """The VCF's name for chromosome `chrom` ('chr6' or '6'), from its index. InputError when neither is there."""
    p = subprocess.run([bcftools, "index", "-s", vcf], capture_output=True, text=True)
    if p.returncode != 0:
        raise InputError(f"bcftools index -s {vcf} failed (exit {p.returncode}): {p.stderr.strip()} (is the VCF indexed?)")
    names = [line.split("\t")[0] for line in p.stdout.splitlines() if line.strip()]
    for cand in (f"chr{chrom_key(chrom)}", chrom_key(chrom)):
        if cand in names:
            return cand
    raise InputError(f"{vcf}: no contig chr{chrom_key(chrom)} or {chrom_key(chrom)} in its index (contigs: {', '.join(names[:5])}...)")


def read_samples(path):
    with open(path) as fh:
        s = [line.strip() for line in fh if line.strip()]
    if not s:
        raise InputError(f"{path}: no samples")
    if len(set(s)) != len(s):
        raise InputError(f"{path}: a sample is listed twice")
    return s


def query(vcf, region, samples_file, want_keys, bcftools="bcftools"):
    """bcftools query of the region for these samples, read as it streams: (samples, keys, G, n_missing)."""
    cmd = [bcftools, "query", "-H", "-r", region, "-S", samples_file, "-f", QUERY_FMT, vcf]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    try:
        out = read_bcftools_genotypes(f"bcftools query {vcf} {region}", want_ids=set(want_keys), stream=p.stdout)
    except InputError:
        p.kill()
        p.wait()
        raise
    err = p.stderr.read().decode(errors="replace")
    rc = p.wait()
    if rc != 0:
        raise InputError(f"{' '.join(cmd)} failed (exit {rc}): {err.strip()}")
    if err.strip():
        print(f"bcftools said: {err.strip()}", file=sys.stderr)
    return out


def align(want_ids, vcf_keys):
    """Index of each table variant (chr:pos:ref:alt) in the VCF's keys. InputError naming the first variant that is
    there with its alleles swapped, or not there at all."""
    pos_of = {k: i for i, k in enumerate(vcf_keys)}
    idx = np.empty(len(want_ids), dtype=np.int64)
    for j, vid in enumerate(want_ids):
        c, p, r, a = split_id(vid)
        key = f"{c}:{p}:{r}:{a}"
        if key in pos_of:
            idx[j] = pos_of[key]
            continue
        if f"{c}:{p}:{a}:{r}" in pos_of:
            raise InputError(f"allele mismatch: {vid} is REF {r} / ALT {a} in the table but REF {a} / ALT {r} in the "
                             "genotype file: the LD would be sign-flipped for it; the run stops rather than flip silently")
        raise InputError(f"variant {vid} of the table is not in the genotype file (as chr:pos:ref:alt): the genotypes are "
                         "not the ones the GWAS read")
    return idx


def stratum_genotypes(vcf, chrom, start, end, samples_file, want_ids, bcftools="bcftools"):
    """Standardized ALT-dose genotypes of the stratum's tested samples for the variants want_ids, in that order.
    Returns dict(Z (n x P float32), alt_freq, poly, n_samples, n_missing, samples)."""
    samples = read_samples(samples_file)
    contig = vcf_contig(vcf, chrom, bcftools)
    region = f"{contig}:{int(start)}-{int(end)}"
    keys = []
    for vid in want_ids:
        c, p, r, a = split_id(vid)
        keys += [f"{c}:{p}:{r}:{a}", f"{c}:{p}:{a}:{r}"]
    vs, vkeys, G, n_missing = query(vcf, region, samples_file, keys, bcftools)
    if vs != samples:
        raise InputError(f"bcftools returned {len(vs)} samples, not the {len(samples)} of {samples_file} in order")
    idx = align(want_ids, vkeys)
    Z, freq, poly = standardize(G[idx, :])
    return {"Z": Z, "alt_freq": freq, "poly": poly, "n_samples": len(samples), "n_missing": n_missing,
            "samples": samples, "region": region}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--region", required=True, help="chrom:start-end (chrom with or without chr)")
    ap.add_argument("--samples", required=True)
    ap.add_argument("--ids", required=True, help="variant IDs chr:pos:ref:alt, one per line, in the order wanted")
    ap.add_argument("--out", required=True, help=".npy (float32)")
    ap.add_argument("--bcftools", default="bcftools")
    args = ap.parse_args(argv)
    chrom, rng = args.region.rsplit(":", 1)
    start, end = (int(x) for x in rng.split("-"))
    with open(args.ids) as fh:
        ids = [line.strip() for line in fh if line.strip()]
    g = stratum_genotypes(args.vcf, chrom, start, end, args.samples, ids, args.bcftools)
    R = ld_from_z(g["Z"], g["poly"])
    np.save(args.out, R)
    print(f"LD {R.shape[0]} x {R.shape[1]} float32 on {g['n_samples']} samples ({g['region']}); monomorphic "
          f"{int((~g['poly']).sum())}; missing calls mean-imputed {g['n_missing']}; symmetric, unit diagonal: {args.out}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except InputError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(2)
