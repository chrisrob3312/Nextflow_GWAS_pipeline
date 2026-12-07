#!/usr/bin/env python3
"""
flare_to_msp.py - convert FLARE local-ancestry output to RFMix v2 .msp.tsv

FLARE writes a VCF (<prefix>.anc.vcf.gz) with
    ##ANCESTRY=<EUR=0,AFR=1,AMR=2>
    FORMAT  GT:AN1:AN2[:ANP1:ANP2]     AN1/AN2 = ancestry code of haplotype 1 / 2
Tractor (extract_tractor_tracts.py) expects RFMix v2's window format
    #Subpopulation order/codes: EUR=0 AFR=1 AMR=2
    #chm  spos  epos  sgpos  egpos  n snps  <sample>.0  <sample>.1 ...
This script collapses consecutive variants whose ancestry vector (all
haplotypes) is unchanged into one window, so the MSP reproduces FLARE's
per-variant calls exactly. Genetic positions are interpolated from
--genetic-map (PLINK .map: chr id cM pos, or HapMap: pos rate cM) when given,
otherwise written as 0.

Output: one <prefix>.<chrom>.msp.tsv per chromosome present in the input
(RFMix convention: one MSP per chromosome).
"""
import argparse
import bisect
import gzip
import re
import sys

import numpy as np


def open_any(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_genetic_map(path):
    pos, cm = [], []
    with open_any(path) as fh:
        for line in fh:
            t = line.split()
            if not t or not t[0].strip() or t[0].lower().startswith(("chr", "position", "pos")) and not t[0].isdigit():
                # header line of HapMap format ("position COMBINED_rate Genetic_Map") or PLINK with 'chr' prefix
                if len(t) >= 3 and t[0].isdigit():
                    pass
                else:
                    continue
            try:
                if len(t) >= 4:          # PLINK .map: chr id cM pos
                    p, c = int(t[3]), float(t[2])
                else:                    # HapMap: pos rate cM
                    p, c = int(t[0]), float(t[2])
            except ValueError:
                continue
            pos.append(p); cm.append(c)
    order = np.argsort(pos)
    return np.array(pos)[order], np.array(cm)[order]


def interp_cm(gmap, p):
    if gmap is None:
        return 0.0
    pos, cm = gmap
    return float(np.interp(p, pos, cm))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--flare-vcf", required=True, help="FLARE .anc.vcf(.gz)")
    ap.add_argument("--output-prefix", required=True)
    ap.add_argument("--genetic-map", default=None, help="optional PLINK .map or HapMap map for sgpos/egpos")
    ap.add_argument("--rename", default=None,
                    help="optional relabel, e.g. 'NAT=AMR,AFRICAN=AFR' so labels match tractor_lat_pops")
    args = ap.parse_args()

    rename = dict(kv.split("=") for kv in args.rename.split(",")) if args.rename else {}
    gmap = read_genetic_map(args.genetic_map) if args.genetic_map else None

    codes = {}
    with open_any(args.flare_vcf) as fh:
        samples = None
        for line in fh:
            if line.startswith("##ANCESTRY"):
                for lab, code in re.findall(r"([A-Za-z0-9_.-]+)=(\d+)", line):
                    codes[int(code)] = rename.get(lab, lab)
            elif line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                break
        if samples is None:
            sys.exit("ERROR: no #CHROM header")
        if not codes:
            sys.exit("ERROR: no ##ANCESTRY header; is this a FLARE .anc.vcf?")

        code_line = "#Subpopulation order/codes: " + " ".join(f"{codes[c]}={c}" for c in sorted(codes))
        hap_header = "#chm\tspos\tepos\tsgpos\tegpos\tn snps\t" + "\t".join(f"{s}.{h}" for s in samples for h in (0, 1))

        out = None; cur_chrom = None
        seg_vec = None; seg_start = seg_end = None; seg_n = 0
        n_var = n_win = 0

        def flush():
            nonlocal n_win
            if seg_vec is None:
                return
            out.write("\t".join([cur_chrom, str(seg_start), str(seg_end),
                                 f"{interp_cm(gmap, seg_start):.6f}", f"{interp_cm(gmap, seg_end):.6f}",
                                 str(seg_n)] + [str(int(v)) for v in seg_vec]) + "\n")
            n_win += 1

        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom = f[0]; pos = int(f[1])
            fmt = f[8].split(":")
            try:
                i1, i2 = fmt.index("AN1"), fmt.index("AN2")
            except ValueError:
                sys.exit("ERROR: FORMAT lacks AN1/AN2 (FLARE ancestry fields)")
            vec = np.empty(2 * len(samples), dtype=np.int16)
            for j, s in enumerate(f[9:]):
                t = s.split(":")
                vec[2 * j] = int(t[i1]) if t[i1] not in (".", "") else -1
                vec[2 * j + 1] = int(t[i2]) if t[i2] not in (".", "") else -1
            if chrom != cur_chrom:
                flush()
                if out:
                    out.close()
                cur_chrom = chrom
                out = open(f"{args.output_prefix}.{chrom}.msp.tsv", "w")
                out.write(code_line + "\n" + hap_header + "\n")
                seg_vec = None
            if seg_vec is not None and np.array_equal(vec, seg_vec):
                seg_end = pos; seg_n += 1
            else:
                flush()
                seg_vec = vec; seg_start = seg_end = pos; seg_n = 1
            n_var += 1
        flush()
        if out:
            out.close()
    print(f"FLARE -> MSP: {n_var} variants collapsed into {n_win} windows; labels {codes}", file=sys.stderr)


if __name__ == "__main__":
    main()
