#!/usr/bin/env python3
"""
la_rfmix2_msp.py: read and check an RFMix v2 .msp.tsv before Tractor's extraction (CP-16). Standard library only.

codes: the msp's own label -> code numbering, as an index map
    la_rfmix2_msp.py codes <chrN.msp.tsv>
  prints "anc_index<TAB>label" then one row per code, 0..K-1, read from line 1,
  '#Subpopulation order/codes: AFR=0<TAB>AMR=1<TAB>EUR=2' (RFMix v2 numbers the ancestries itself; this is the
  only place that says which number is which label).

precheck: will Tractor's extract_tracts.py read this VCF against this msp correctly?
    la_rfmix2_msp.py precheck --msp <chrN.msp.tsv> --vcf <phased.vcf.gz>
  Tractor's extract_tracts.py (v1.2.0, Atkinson-Lab/Tractor 2860728) takes the i-th VCF sample's calls from msp
  columns 2i and 2i+1 by POSITION, never by name, and matches a VCF record to an msp window by its CHROM string;
  it checks neither. A different sample order would label every haplotype with another person's ancestry, and a
  contig spelt differently ('22' vs 'chr22') would give every site the last window's calls, both silently. So:
  - line 2's haplotype columns are <ID>.0, <ID>.1 for each sample, in pairs, and the IDs are the VCF's samples in
    the VCF's order;
  - the msp's contig (#chm) is the VCF's CHROM on its first record, and the msp has one contig;
  - the VCF's first record has FORMAT starting with GT (Tractor reads the first FORMAT field as GT) and a phased GT.
  Prints one line "ok: ..." with the contig, K and the sample count; exits non-zero naming the first problem.
"""
import argparse
import gzip
import sys

CODE_PREFIX = "#Subpopulation order/codes:"


def die(msg):
    sys.exit(f"ERROR: {msg}")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_codes(path):
    """label -> code from the msp's line 1; codes must be 0..K-1, labels unique."""
    with open(path) as fh:
        first = fh.readline().rstrip("\n")
    if not first.startswith(CODE_PREFIX):
        die(f"{path}: line 1 is not RFMix v2's '{CODE_PREFIX} LABEL=0<TAB>LABEL=1 ...' line (found: {first[:80]!r}); "
            "the bundle's local_ancestry/rfmix2/chr<N>.msp.tsv must be RFMix v2's own output, uncompressed")
    pairs = first[len(CODE_PREFIX):].split()
    codes = {}
    for p in pairs:
        if p.count("=") != 1:
            die(f"{path}: line 1 entry {p!r} is not LABEL=code")
        lab, code = p.split("=")
        if not lab or not code.isdigit():
            die(f"{path}: line 1 entry {p!r} is not LABEL=code with a whole-number code")
        if lab in codes:
            die(f"{path}: label {lab} appears twice on line 1")
        codes[lab] = int(code)
    if not codes:
        die(f"{path}: line 1 names no ancestry")
    if sorted(codes.values()) != list(range(len(codes))):
        die(f"{path}: line 1 codes are {sorted(codes.values())}, not 0..{len(codes) - 1}")
    return codes


def read_msp_header(path):
    """(codes, haplotype column names, first data row's contig, set of contigs over the whole file)."""
    codes = read_codes(path)
    with open(path) as fh:
        fh.readline()
        hdr = fh.readline().rstrip("\n").split("\t")
        if len(hdr) < 7 or hdr[0] not in ("#chm", "#chrom", "#chr") or hdr[1] != "spos" or hdr[2] != "epos":
            die(f"{path}: line 2 is not RFMix v2's '#chm<TAB>spos<TAB>epos<TAB>sgpos<TAB>egpos<TAB>n snps<TAB><ID>.0<TAB><ID>.1 ...' header "
                f"(starts {' '.join(hdr[:3])!r})")
        contigs = set()
        nrow = 0
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            contigs.add(line.split("\t", 1)[0])
            nrow += 1
    if nrow == 0:
        die(f"{path}: no windows (no rows after the two header lines)")
    return codes, hdr[6:], contigs, nrow


def msp_samples(path, haps):
    if len(haps) % 2:
        die(f"{path}: {len(haps)} haplotype columns, an odd number (two per sample)")
    ids = []
    for i in range(0, len(haps), 2):
        a, b = haps[i], haps[i + 1]
        if not (a.endswith(".0") and b.endswith(".1") and a[:-2] == b[:-2]):
            die(f"{path}: haplotype columns {i + 7} and {i + 8} are {a!r} and {b!r}, not <ID>.0 and <ID>.1 of one sample")
        ids.append(a[:-2])
    return ids


def vcf_head(path):
    """(samples, first record's fields) of a VCF; reads only the header and one record."""
    samples, rec = None, None
    with opener(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            rec = line.rstrip("\n").split("\t")
            break
    if samples is None:
        die(f"{path}: no #CHROM header line (not a VCF?)")
    if rec is None:
        die(f"{path}: no records")
    return samples, rec


def codes_cmd(a):
    codes = read_codes(a.msp)
    print("anc_index\tlabel")
    for lab, code in sorted(codes.items(), key=lambda kv: kv[1]):
        print(f"{code}\t{lab}")


def precheck(a):
    codes, haps, contigs, nrow = read_msp_header(a.msp)
    ids = msp_samples(a.msp, haps)
    samples, rec = vcf_head(a.vcf)
    if ids != samples:
        if sorted(ids) == sorted(samples):
            j = next(i for i, (x, y) in enumerate(zip(ids, samples)) if x != y)
            die(f"{a.msp} and {a.vcf} have the same samples in a different order (first difference at sample {j + 1}: "
                f"msp {ids[j]}, VCF {samples[j]}). Tractor pairs them by position, so every haplotype would get another "
                "person's ancestry; the msp must come from RFMix run on this VCF's samples in this order")
        only_m = [s for s in ids if s not in set(samples)]
        only_v = [s for s in samples if s not in set(ids)]
        die(f"{a.msp} has {len(ids)} samples, {a.vcf} {len(samples)}; "
            f"{len(only_m)} only in the msp (e.g. {only_m[0] if only_m else '-'}), {len(only_v)} only in the VCF "
            f"(e.g. {only_v[0] if only_v else '-'}). Tractor pairs them by position: they must be the same samples in the same order")
    if len(contigs) != 1:
        die(f"{a.msp}: windows on {len(contigs)} contigs ({', '.join(sorted(contigs))}); one chromosome per msp")
    contig = next(iter(contigs))
    if rec[0] != contig:
        die(f"{a.msp} spells the contig {contig!r} and {a.vcf} {rec[0]!r}. Tractor matches them as strings, and on a "
            "mismatch gives every site the last window's calls; make them agree (e.g. bcftools annotate --rename-chrs on the VCF)")
    fmt = rec[8].split(":") if len(rec) > 8 else []
    if not fmt or fmt[0] != "GT":
        die(f"{a.vcf}: FORMAT of the first record is {rec[8] if len(rec) > 8 else '(none)'!r}; Tractor reads the first FORMAT "
            "field as the genotype, so it must start with GT")
    gt0 = rec[9].split(":")[0] if len(rec) > 9 else ""
    if "|" not in gt0:
        die(f"{a.vcf}: the first record's GT of {samples[0]} is {gt0!r}, not phased (a|b); Tractor needs phased genotypes")
    labs = ",".join(lab for lab, _ in sorted(codes.items(), key=lambda kv: kv[1]))
    print(f"ok: {a.msp}: contig {contig}, {nrow} windows, K={len(codes)} ({labs} = codes 0..{len(codes) - 1}), "
          f"{len(ids)} samples = the VCF's, in its order; the VCF's GT is first in FORMAT and phased")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="mode", required=True)
    s1 = sub.add_parser("codes")
    s1.add_argument("msp")
    s2 = sub.add_parser("precheck")
    s2.add_argument("--msp", required=True)
    s2.add_argument("--vcf", required=True)
    a = ap.parse_args()
    codes_cmd(a) if a.mode == "codes" else precheck(a)


if __name__ == "__main__":
    main()
