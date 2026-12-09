#!/usr/bin/env python3
"""
A stand-in for Tractor's scripts/extract_tracts.py (v1.2.0, Atkinson-Lab/Tractor 2860728), for tests/test_chassis.sh
only (the fixture copies it into the fake lai env as extract_tracts.py).

Same interface and output as the real script as this repo uses it: --vcf and --msp take complete file names (the msp
read as plain text), --num-ancs, --output-dir; per msp code k, <vcf name>.anc<k>.hapcount.txt and
<vcf name>.anc<k>.dosage.txt, header CHROM POS ID REF ALT <samples>. The window rule is the real script's: a site at
spos <= POS < epos takes that window; a site before the next window's spos is skipped; past the last window the last
window's calls are kept. The i-th VCF sample takes msp columns 2i and 2i+1 by position, as the real script does.
FAKE_EXTRACT_DOSAGE_ONLY=1 makes it write dosage files only, the failure the wrapper must catch.
"""
import argparse
import gzip
import os

ap = argparse.ArgumentParser()
ap.add_argument("--vcf", required=True)
ap.add_argument("--msp", required=True)
ap.add_argument("--num-ancs", type=int, required=True)
ap.add_argument("--output-dir", default=".")
ap.add_argument("--output-vcf", action="store_true")
ap.add_argument("--compress-output", action="store_true")
a = ap.parse_args()
base = os.path.basename(a.vcf)
for suf in (".gz", ".vcf"):
    if base.endswith(suf):
        base = base[: -len(suf)]
kinds = ["dosage"] if os.environ.get("FAKE_EXTRACT_DOSAGE_ONLY") == "1" else ["hapcount", "dosage"]
opn = (lambda p: gzip.open(p + ".gz", "wt")) if a.compress_output else (lambda p: open(p, "w"))
outs = {(k, kind): opn(os.path.join(a.output_dir, f"{base}.anc{k}.{kind}.txt")) for k in range(a.num_ancs) for kind in kinds}
window = ("", 0, 0)
calls = []
with open(a.msp) as msp, (gzip.open(a.vcf, "rt") if a.vcf.endswith(".gz") else open(a.vcf)) as fh:
    for line in fh:
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#CHROM"):
            for o in outs.values():
                o.write("CHROM\tPOS\tID\tREF\tALT\t" + "\t".join(f[9:]) + "\n")
            continue
        pos = int(f[1])
        skip = False
        while not (f[0] == window[0] and window[1] <= pos < window[2]):
            if f[0] == window[0] and window[1] > pos:
                skip = True
                break
            w = msp.readline()
            if w.startswith("#"):
                continue
            if not w:
                break
            e = w.rstrip("\n").split("\t")
            calls = e[6:]
            window = (e[0], int(e[1]), int(e[2]))
            if f[0] == window[0] and window[1] > pos:
                skip = True
                break
        if skip:
            continue
        hap = [[0] * len(f[9:]) for _ in range(a.num_ancs)]
        dos = [[0] * len(f[9:]) for _ in range(a.num_ancs)]
        for j, cell in enumerate(f[9:]):
            g = cell.split(":")[0].split("|")
            for allele, anc in ((g[0], calls[2 * j]), (g[1], calls[2 * j + 1])):
                hap[int(anc)][j] += 1
                dos[int(anc)][j] += allele == "1"
        for k in range(a.num_ancs):
            for kind, vals in (("hapcount", hap[k]), ("dosage", dos[k])):
                if (k, kind) in outs:
                    outs[(k, kind)].write("\t".join(f[:5]) + "\t" + "\t".join(str(int(x)) for x in vals) + "\n")
for o in outs.values():
    o.close()
