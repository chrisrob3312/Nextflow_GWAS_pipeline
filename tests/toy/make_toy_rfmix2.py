#!/usr/bin/env python3
"""
make_toy_rfmix2.py: a toy phased VCF and the RFMix v2 .msp.tsv that goes with it (what the bundle's rfmix2 layout holds)

    make_toy_rfmix2.py <out.vcf.gz> <out.msp.tsv> <samples.txt|N> <n_variants> <code_order> [chrom] [seed] [pure=S1,...] [win=10] [hds=1] [dense=1]

code_order: the labels in RFMix v2's code order, e.g. AFR,AMR,EUR -> line 1 '#Subpopulation order/codes: AFR=0<TAB>AMR=1<TAB>EUR=2'
and calls 0 = AFR, 1 = AMR, 2 = EUR. Each haplotype carries one ancestry per window of win sites; the msp has one row
per window (#chm spos epos sgpos egpos n snps, then <ID>.0 <ID>.1 per sample, as RFMix v2 writes it: spos = the
first site's position, epos = the last site's). The VCF is what the bundle's genotypes/chr<N>.phased.dose.vcf.gz
holds for this purpose: phased GT first in FORMAT, then DS; FORMAT/HDS only with hds=1 (an All of Us return has
none). pure=...: samples whose both haplotypes are the first label everywhere. dense=1: the VCF also holds sites RFMix
did not run on, as an imputed dosage VCF does: one 500 bp before the first msp site, and one 500 bp after every msp site
(each with the ancestry of the window of the site before it); the msp is unchanged, so the extra site after a window's
last SNP (epos) falls between two windows. Standard library only.
"""
import gzip
import random
import sys

a = sys.argv[1:]
if len(a) < 5:
    sys.exit(__doc__)
vcf_out, msp_out, who, m, order = a[0], a[1], a[2], int(a[3]), a[4].split(",")
pos_args = [x for x in a[5:] if "=" not in x]
chrom = pos_args[0] if len(pos_args) > 0 else "chr22"
seed = int(pos_args[1]) if len(pos_args) > 1 else 1
opts = dict(x.split("=", 1) for x in a[5:] if "=" in x)
pure = set(opts["pure"].split(",")) if opts.get("pure") else set()
win = int(opts.get("win", 10))
hds = opts.get("hds", "0") == "1"
dense = opts.get("dense", "0") == "1"
random.seed(seed)
try:
    samples = [l.strip() for l in open(who) if l.strip()]
except FileNotFoundError:
    samples = [f"S{i:04d}" for i in range(1, int(who) + 1)]
k = len(order)
nwin = (m + win - 1) // win
pos = [10000 + 1000 * v for v in range(m)]


def calls(sample):
    if sample in pure:
        return [0] * nwin
    out, w = [], 0
    while w < nwin:
        anc = random.randrange(k)
        n = 1 + int(random.expovariate(1 / 3))
        out.extend([anc] * n)
        w += n
    return out[:nwin]


hap = {s: (calls(s), calls(s)) for s in samples}
freq = [[min(0.9, max(0.05, random.uniform(0.1, 0.6) + random.gauss(0, 0.1))) for _ in range(k)] for _ in range(m)]
with open(msp_out, "w") as fh:
    fh.write("#Subpopulation order/codes: " + "\t".join(f"{lab}={i}" for i, lab in enumerate(order)) + "\n")
    fh.write("#chm\tspos\tepos\tsgpos\tegpos\tn snps\t" + "\t".join(f"{s}.{h}" for s in samples for h in (0, 1)) + "\n")
    for w in range(nwin):
        lo, hi = w * win, min(m, (w + 1) * win) - 1
        cells = [str(hap[s][h][w]) for s in samples for h in (0, 1)]
        fh.write(f"{chrom.lstrip('#')}\t{pos[lo]}\t{pos[hi]}\t{lo / 10:.2f}\t{hi / 10:.2f}\t{hi - lo + 1}\t" + "\t".join(cells) + "\n")
with gzip.open(vcf_out, "wt") as fh:
    fh.write("##fileformat=VCFv4.2\n")
    fh.write(f"##contig=<ID={chrom}>\n")
    fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">\n')
    fh.write('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated ALT dose">\n')
    if hds:
        fh.write('##FORMAT=<ID=HDS,Number=2,Type=Float,Description="Estimated ALT dose on each haplotype">\n')
    fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
    sites = [(pos[v], v) for v in range(m)]
    if dense:
        sites = [(pos[0] - 500, 0)] + [x for v in range(m) for x in ((pos[v], v), (pos[v] + 500, v))]
    for p, v in sites:
        w = v // win
        cells = []
        for s in samples:
            a1, a2 = hap[s][0][w], hap[s][1][w]
            g1 = int(random.random() < freq[v][a1])
            g2 = int(random.random() < freq[v][a2])
            cells.append(f"{g1}|{g2}:{g1 + g2}" + (f":{g1},{g2}" if hds else ""))
        fmt = "GT:DS:HDS" if hds else "GT:DS"
        fh.write(f"{chrom}\t{p}\t{chrom}:{p}:A:G\tA\tG\t.\tPASS\t.\t{fmt}\t" + "\t".join(cells) + "\n")
print(f"toy RFMix v2 msp {msp_out} ({nwin} windows of {win} sites) and phased VCF {vcf_out}: {len(samples)} samples, "
      f"{len(sites)} variants ({m} in the msp), codes {', '.join(f'{i}={l}' for i, l in enumerate(order))}")
