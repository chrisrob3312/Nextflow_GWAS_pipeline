#!/usr/bin/env python3
"""
extract_tractor_tracts.py - Tractor step 2: ancestry-specific haplotype counts and dosages

Reads a PHASED VCF (bgzip/gzip or plain) and an RFMix v2 .msp.tsv (or a FLARE
file converted with flare_to_msp.py) and writes, for each requested ancestry LABEL:

    <prefix>.hapcount.<LABEL>.txt.gz   number of haplotypes (0/1/2) of that ancestry at the variant
    <prefix>.dosage.<LABEL>.txt.gz     copies of the ALT allele carried on haplotypes of that ancestry

Columns: CHROM POS ID REF ALT <sample1> <sample2> ...   (one row per biallelic variant;
a missing allele in a phased or haploid GT, '.|.' or '.', is NA in both files; a record with
any '/' GT, './.' included, counts as unphased and is skipped)

These are the names and the header that bin/la_to_tractor.sh writes on the SLURM route (CP-16) and
that every reader takes: bin/tractor_io.R (tractor_genesis_adapter.R, calculate_prs_admixed.R),
bin/run_gxg_interaction.R and bin/la_tractor_check.py. One convention for the whole repo.
This script is the Nextflow route (TRACTOR_EXTRACT_TRACTS); the SLURM route runs Tractor's own
extract_tracts.py through bin/la_to_tractor.sh.
Ancestry labels come from the MSP header line
    #Subpopulation order/codes: EUR=0 AFR=1 AMR=2
and --populations selects/ordering the ones to write (names, not codes).

Window rule: a variant at spos <= POS <= epos takes that window (RFMix v2's epos is the last SNP of
the window). Variants that fall outside every MSP window are skipped and counted, those past the last
window included. Tractor v1.2.0's extract_tracts.py (the SLURM route) differs at the edges: it uses
spos <= POS < epos, so it drops each window's last site, and it gives sites past the last window
that window's calls. The two routes can therefore differ by a few boundary sites per chromosome.
Multi-allelic records and records with unphased genotypes are skipped and counted.
"""
import argparse
import bisect
import gzip
import sys

import numpy as np


def open_any(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def read_msp(path):
    """Return (codes: {int: label}, samples: [id], windows: {chrom: (spos[], epos[], anc[ndarray])})."""
    codes, windows = {}, {}
    with open_any(path) as fh:
        first = fh.readline()
        if first.startswith("#Subpopulation"):
            for tok in first.split(":", 1)[1].split():
                lab, code = tok.rsplit("=", 1)
                codes[int(code)] = lab
            header = fh.readline()
        else:
            header = first
        cols = header.lstrip("#").rstrip("\n").split("\t")
        hap_cols = cols[6:]
        samples = [h[:-2] for h in hap_cols[::2]]           # sample.0 / sample.1
        for line in fh:
            if not line.strip():
                continue
            t = line.rstrip("\n").split("\t")
            chrom = t[0][3:] if t[0].lower().startswith("chr") else t[0]
            w = windows.setdefault(chrom, ([], [], []))
            w[0].append(int(t[1])); w[1].append(int(t[2]))
            w[2].append(np.array(t[6:], dtype=np.int16))
    if not codes:  # no header line: codes are whatever appears
        allc = sorted({int(v) for w in windows.values() for a in w[2] for v in np.unique(a)})
        codes = {c: f"ANC{c}" for c in allc}
    return codes, samples, windows


def window_index(w, pos):
    spos, epos = w[0], w[1]
    i = bisect.bisect_right(spos, pos) - 1
    if i >= 0 and pos <= epos[i]:
        return i
    return -1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True, help="phased VCF (.vcf, .vcf.gz)")
    ap.add_argument("--msp", required=True, help="RFMix v2 .msp.tsv (or flare_to_msp.py output)")
    ap.add_argument("--populations", required=True, help="comma-separated ancestry labels to write, e.g. EUR,AFR,AMR")
    ap.add_argument("--output-prefix", required=True)
    ap.add_argument("--min-call-rate", type=float, default=0.0, help="skip variants with GT missing rate above 1 - this")
    args = ap.parse_args()

    codes, msp_samples, windows = read_msp(args.msp)
    label_to_code = {v: k for k, v in codes.items()}
    pops = [p.strip() for p in args.populations.split(",") if p.strip()]
    missing = [p for p in pops if p not in label_to_code]
    if missing:
        sys.exit(f"ERROR: populations {missing} not in MSP codes {codes}")
    pop_codes = [label_to_code[p] for p in pops]

    # --- VCF header ---------------------------------------------------------
    vcf = open_any(args.vcf)
    for line in vcf:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            vcf_samples = line.rstrip("\n").split("\t")[9:]
            break
    else:
        sys.exit("ERROR: no #CHROM header in VCF")

    msp_index = {s: i for i, s in enumerate(msp_samples)}
    keep = [i for i, s in enumerate(vcf_samples) if s in msp_index]
    if not keep:
        sys.exit("ERROR: no samples shared between VCF and MSP")
    out_samples = [vcf_samples[i] for i in keep]
    hap1_idx = np.array([2 * msp_index[s] for s in out_samples])
    hap2_idx = hap1_idx + 1
    keep = np.array(keep)
    n = len(out_samples)
    print(f"Samples: VCF {len(vcf_samples)}, MSP {len(msp_samples)}, shared {n}", file=sys.stderr)

    # --- outputs -------------------------------------------------------------
    header = "\t".join(["CHROM", "POS", "ID", "REF", "ALT"] + out_samples) + "\n"
    hc_out = {p: gzip.open(f"{args.output_prefix}.hapcount.{p}.txt.gz", "wt") for p in pops}
    ds_out = {p: gzip.open(f"{args.output_prefix}.dosage.{p}.txt.gz", "wt") for p in pops}
    for p in pops:
        hc_out[p].write(header); ds_out[p].write(header)

    n_written = n_multi = n_unphased = n_nowindow = n_lowcall = 0
    cur_chrom = None; w = None

    def parse_gt_fast(gt_fields):
        # 'a|b' for every sample, single digits -> 4-byte stride
        s = "\t".join(gt_fields)
        if len(s) != 4 * len(gt_fields) - 1:
            return None
        arr = np.frombuffer(s.encode(), dtype=np.uint8)
        sep = arr[1::4]
        if not np.all((sep == ord("|")) | (sep == ord("/"))):
            return None
        if np.any(sep == ord("/")):
            return "unphased"
        a1 = arr[0::4].astype(np.int16) - 48
        a2 = arr[2::4].astype(np.int16) - 48
        a1[a1 < 0] = -1; a2[a2 < 0] = -1          # '.' -> missing
        return a1, a2

    def parse_gt_slow(gt_fields):
        a1 = np.full(len(gt_fields), -1, dtype=np.int16); a2 = a1.copy()
        for i, g in enumerate(gt_fields):
            if "/" in g and "|" not in g:
                return "unphased"
            x, y = (g.split("|") + ["."])[:2] if "|" in g else (g, ".")
            a1[i] = int(x) if x.isdigit() else -1
            a2[i] = int(y) if y.isdigit() else -1
        return a1, a2

    for line in vcf:
        f = line.rstrip("\n").split("\t")
        chrom = f[0][3:] if f[0].lower().startswith("chr") else f[0]
        if "," in f[4]:
            n_multi += 1; continue
        if chrom != cur_chrom:
            cur_chrom = chrom; w = windows.get(chrom)
            if w is None:
                print(f"WARNING: chromosome {chrom} absent from MSP; its variants are skipped", file=sys.stderr)
        if w is None:
            n_nowindow += 1; continue
        pos = int(f[1])
        wi = window_index(w, pos)
        if wi < 0:
            n_nowindow += 1; continue

        fmt = f[8].split(":")
        gi = fmt.index("GT") if "GT" in fmt else 0
        samp = f[9:]
        gt = [samp[i] if len(fmt) == 1 else samp[i].split(":")[gi] for i in keep]
        parsed = parse_gt_fast(gt) or parse_gt_slow(gt)
        if parsed == "unphased":
            n_unphased += 1; continue
        a1, a2 = parsed
        miss = (a1 < 0) | (a2 < 0)
        if args.min_call_rate > 0 and miss.mean() > 1 - args.min_call_rate:
            n_lowcall += 1; continue

        anc = w[2][wi]
        anc1 = anc[hap1_idx]; anc2 = anc[hap2_idx]
        prefix_cols = "\t".join(f[0:5])
        for p, c in zip(pops, pop_codes):
            m1 = anc1 == c; m2 = anc2 == c
            hap = m1.astype(np.int16) + m2.astype(np.int16)
            dose = np.where(m1, a1, 0) + np.where(m2, a2, 0)
            hap_s = hap.astype(str); dose_s = dose.astype(str)
            if miss.any():
                hap_s[miss] = "NA"; dose_s[miss] = "NA"
            hc_out[p].write(prefix_cols + "\t" + "\t".join(hap_s) + "\n")
            ds_out[p].write(prefix_cols + "\t" + "\t".join(dose_s) + "\n")
        n_written += 1

    for p in pops:
        hc_out[p].close(); ds_out[p].close()
    print(f"Variants written: {n_written} | skipped: multiallelic {n_multi}, unphased {n_unphased}, "
          f"outside MSP windows {n_nowindow}, low call rate {n_lowcall}", file=sys.stderr)
    for p in pops:
        print(f"  {args.output_prefix}.hapcount.{p}.txt.gz  {args.output_prefix}.dosage.{p}.txt.gz", file=sys.stderr)
    if n_written == 0:
        sys.exit("ERROR: no variants written")


if __name__ == "__main__":
    main()
