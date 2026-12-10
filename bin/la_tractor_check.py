#!/usr/bin/env python3
"""
la_tractor_check.py: check a chromosome's Tractor files against what the adapter needs (CP-16)

    la_tractor_check.py --prefix data/tractor/cohort/chr22 --labels AFR,AMR,EUR
                        [--vcf chr22.anc.vcf.gz --index_map flare_index_map.tsv --rows 200]

For every label, <prefix>.hapcount.<label>.txt.gz and <prefix>.dosage.<label>.txt.gz must exist with
the header CHROM POS ID REF ALT <samples>, the same samples and the same variants in every file; on
every row and sample the hapcounts sum to 2 across the labels and each dosage is between 0 and its
hapcount. The first --rows records are then recomputed from what the extraction read and must agree, so a
wrong index -> label mapping (or a sample order the extraction did not follow) is caught, not just a malformed file:
  FLARE   --vcf <chrN.anc.vcf.gz> --index_map <flare_index_map.tsv>: from GT and AN1 / AN2 (FLARE's
          per-haplotype ancestry indices, mapped to labels through the index map, which must match the VCF's own
          ##ANCESTRY line);
  RFMix 2 --vcf <phased.vcf.gz> --msp <chrN.msp.tsv>: from the VCF's phased GT and the msp window holding each
          site (haplotype columns <ID>.0 / <ID>.1, codes mapped to labels through the msp's own line 1,
          '#Subpopulation order/codes: AFR=0 ...'), with Tractor's extract_tracts.py window rule (v1.2.0): a site
          at spos <= POS < epos takes that window; a site past the last window takes the last window's calls
          (counted and reported); a site in no window must not be in the files.
Standard library only.
"""

import argparse
import gzip
import os
import sys

INFO = ["CHROM", "POS", "ID", "REF", "ALT"]


def die(msg):
    sys.exit(f"ERROR: {msg}")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def expect_from_msp(a, labels, samples, first_file):
    """Recompute the first --rows rows of the Tractor files from the phased VCF's GT and the RFMix 2 msp windows."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from la_rfmix2_msp import read_codes
    codes = read_codes(a.msp)
    code2lab = {str(c): lab for lab, c in codes.items()}
    if sorted(codes) != sorted(labels):
        die(f"--labels {','.join(labels)} are not the msp's labels ({','.join(sorted(codes))}, line 1 of {a.msp})")
    # the rows to recompute: the first --rows of the extracted files
    keys = []
    with opener(first_file) as fh:
        fh.readline()
        for line in fh:
            keys.append(line.split("\t", 5)[:5])
            if len(keys) >= a.rows:
                break
    msp = open(a.msp)
    msp.readline()
    hdr = msp.readline().rstrip("\n").split("\t")
    if hdr[6:] != [f"{s}.{h}" for s in samples for h in (0, 1)]:
        die(f"{a.msp}: haplotype columns are not <ID>.0, <ID>.1 of the Tractor files' samples in their order")
    win = None          # (chm, spos, epos, calls)
    at_end = False

    def next_window():
        for line in msp:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            return (f[0], int(f[1]), int(f[2]), f[6:])
        return None

    expect = {}
    past_end = 0
    with opener(a.vcf) as vf:
        recs = (l for l in vf if not l.startswith("#"))
        for n, key in enumerate(keys):
            for line in recs:
                f = line.rstrip("\n").split("\t")
                if f[:5] == key:
                    break
            else:
                die(f"{a.vcf}: no record {':'.join(key)} after the previous one, but the Tractor files have it at row {n + 1} "
                    "(were they extracted from this VCF?)")
            chrom, pos = f[0], int(f[1])
            # Tractor's rule: advance while the site is not in [spos, epos); stop on a window that starts after it
            while not at_end and not (win and win[0] == chrom and win[1] <= pos < win[2]):
                if win and win[0] == chrom and win[1] > pos:
                    break
                w = next_window()
                if w is None:
                    at_end = True
                    break
                win = w
            if win is None or win[0] != chrom:
                die(f"{a.vcf}: {chrom}:{pos} has no msp window on contig {chrom} in {a.msp}")
            if win[1] > pos:
                die(f"{chrom}:{pos} is in the Tractor files but in no msp window (next window starts at {win[1]}); "
                    "Tractor's extract_tracts.py skips such sites, so these files did not come from it")
            if not win[1] <= pos < win[2]:
                past_end += 1
            calls = win[3]
            hap = {lab: [0] * len(samples) for lab in labels}
            dos = {lab: [0] * len(samples) for lab in labels}
            for j, cell in enumerate(f[9:]):
                gt = cell.split(":")[0].split("|")
                if len(gt) != 2:
                    die(f"{a.vcf}: {chrom}:{pos} sample {samples[j]}: GT {cell.split(':')[0]!r} is not phased")
                for allele, code in ((gt[0], calls[2 * j]), (gt[1], calls[2 * j + 1])):
                    lab = code2lab.get(code)
                    if lab is None:
                        die(f"{a.msp}: code {code} at {chrom}:{pos} is not on its line 1")
                    hap[lab][j] += 1
                    dos[lab][j] += 1 if allele == "1" else 0
            expect[n] = (chrom, f[1], hap, dos)
    msp.close()
    note = "; codes -> labels from the msp's line 1"
    if past_end:
        note += f"; NOTE: {past_end} of them lie past the last msp window and carry its calls (Tractor's rule)"
    return expect, note


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--labels", required=True)
    ap.add_argument("--vcf")
    ap.add_argument("--index_map")
    ap.add_argument("--msp")
    ap.add_argument("--rows", type=int, default=200)
    a = ap.parse_args()
    labels = a.labels.split(",")
    files = {(lab, kind): f"{a.prefix}.{kind}.{lab}.txt.gz" for lab in labels for kind in ("hapcount", "dosage")}
    handles = {}
    header = None
    for key, path in files.items():
        try:
            fh = opener(path)
        except FileNotFoundError:
            die(f"{path} does not exist (every ancestry needs a hapcount AND a dosage file)")
        h = fh.readline().rstrip("\n").split("\t")
        if h[:5] != INFO:
            die(f"{path}: header starts {' '.join(h[:5])}, not CHROM POS ID REF ALT")
        if header is None:
            header = h
        elif h != header:
            die(f"{path}: samples differ from {files[(labels[0], 'hapcount')]}")
        handles[key] = fh
    samples = header[5:]

    expect = {}
    flare_map = None
    msp_note = ""
    if a.vcf and a.msp:
        if a.index_map:
            die("--msp and --index_map are two methods' label sources (RFMix 2 and FLARE): give one")
        expect, msp_note = expect_from_msp(a, labels, samples, files[(labels[0], "hapcount")])
    elif a.vcf:
        if not a.index_map:
            die("--vcf needs --index_map (a FLARE VCF) or --msp (a phased VCF and its RFMix 2 msp)")
        with open(a.index_map) as fh:
            rows = [l.rstrip("\n").split("\t") for l in fh][1:]
        idx2lab = {r[0]: r[1] for r in rows}
        flare_map = None
        with opener(a.vcf) as fh:
            n = 0
            for line in fh:
                if line.startswith("##ANCESTRY=<"):
                    # FLARE names its indices itself: <EUR=0,AFR=1,...>. The index map must say the same.
                    flare_map = {kv.split("=")[1]: kv.split("=")[0] for kv in line.strip()[len("##ANCESTRY=<"):-1].split(",")}
                    if flare_map != idx2lab:
                        die(f"{a.index_map} maps {sorted(idx2lab.items())}, but the FLARE VCF's own ##ANCESTRY line says "
                            f"{sorted(flare_map.items())}: the files would be labelled with the wrong ancestries")
                    continue
                if line.startswith("##"):
                    continue
                f = line.rstrip("\n").split("\t")
                if line.startswith("#CHROM"):
                    if f[9:] != samples:
                        die(f"{a.vcf}: samples differ from the Tractor files'")
                    continue
                fmt = f[8].split(":")
                try:
                    igt, ia1, ia2 = fmt.index("GT"), fmt.index("AN1"), fmt.index("AN2")
                except ValueError:
                    die(f"{a.vcf}: FORMAT {f[8]} lacks GT, AN1 or AN2 (FLARE's per-haplotype ancestry)")
                hap = {lab: [0] * len(samples) for lab in labels}
                dos = {lab: [0] * len(samples) for lab in labels}
                for j, cell in enumerate(f[9:]):
                    v = cell.split(":")
                    gt = v[igt].replace("/", "|").split("|")
                    for allele, anc in ((gt[0], v[ia1]), (gt[1], v[ia2])):
                        lab = idx2lab.get(anc)
                        if lab is None:
                            die(f"{a.vcf}: ancestry index {anc} is not in {a.index_map}")
                        hap[lab][j] += 1
                        dos[lab][j] += 1 if allele == "1" else 0
                expect[n] = (f[0], f[1], hap, dos)
                n += 1
                if n >= a.rows:
                    break

    nrow = 0
    while True:
        lines = {k: h.readline() for k, h in handles.items()}
        empty = [k for k, l in lines.items() if not l]
        if empty:
            if len(empty) != len(lines):
                die(f"{files[empty[0]]} ends before the other files (row {nrow + 1})")
            break
        parts = {k: l.rstrip("\n").split("\t") for k, l in lines.items()}
        ref = parts[(labels[0], "hapcount")]
        for k, p in parts.items():
            if p[:5] != ref[:5]:
                die(f"{files[k]} row {nrow + 1}: {':'.join(p[:5])} vs {':'.join(ref[:5])} (files out of step)")
        hsum = [0] * len(samples)
        for lab in labels:
            hc = parts[(lab, "hapcount")][5:]
            ds = parts[(lab, "dosage")][5:]
            for j in range(len(samples)):
                h, d = int(hc[j]), int(ds[j])
                if not 0 <= d <= h:
                    die(f"{ref[0]}:{ref[1]} sample {samples[j]}: {lab} dosage {d} outside 0..hapcount {h}")
                hsum[j] += h
            if nrow in expect:
                c, p_, hap, dos = expect[nrow]
                if (c, p_) != (ref[0], ref[1]):
                    die(f"row {nrow + 1}: Tractor files at {ref[0]}:{ref[1]}, the VCF at {c}:{p_}")
                if [int(x) for x in hc] != hap[lab] or [int(x) for x in ds] != dos[lab]:
                    src = "GT + the msp window's calls" if a.msp else "GT + AN1 / AN2 in the VCF"
                    die(f"{ref[0]}:{ref[1]}: the {lab} hapcount / dosage differ from {src} "
                        "(an index -> label mapping that does not follow the "
                        f"{'msp line 1 codes' if a.msp else 'index map'}, or another sample order?)")
        bad = [samples[j] for j in range(len(samples)) if hsum[j] != 2]
        if bad:
            die(f"{ref[0]}:{ref[1]}: hapcounts sum to {hsum[samples.index(bad[0])]} for {bad[0]} (must be 2)")
        nrow += 1
    for h in handles.values():
        h.close()
    note = ""
    if a.vcf and a.msp:
        note = f"; first {len(expect)} records agree with {a.vcf} GT + {a.msp} windows{msp_note}"
    elif a.vcf:
        note = f"; first {len(expect)} records agree with {a.vcf}"
        note += "; the index map matches its ##ANCESTRY line" if flare_map else "; NOTE: no ##ANCESTRY line in the VCF, so the index map was not checked against FLARE's own"
    print(f"ok: {a.prefix}: {nrow} variants x {len(samples)} samples, labels {','.join(labels)}; hapcounts sum to 2, "
          f"0 <= dosage <= hapcount everywhere" + note)


if __name__ == "__main__":
    main()
