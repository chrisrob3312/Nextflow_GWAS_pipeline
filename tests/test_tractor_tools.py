#!/usr/bin/env python3
"""
Self-test for the Tractor input tools:
    bin/flare_to_msp.py           FLARE .anc.vcf -> RFMix v2 .msp.tsv
    bin/extract_tractor_tracts.py phased VCF + MSP -> per-ancestry <prefix>.hapcount.<LABEL>.txt.gz /
                                  <prefix>.dosage.<LABEL>.txt.gz (the names bin/la_to_tractor.sh writes and
                                  bin/tractor_io.R, run_gxg_interaction.R and la_tractor_check.py read)

Builds a toy cohort (4 samples, 3 ancestries, 8 variants, 2 chromosomes) where every
expected number is known, runs both scripts, and checks the outputs exactly.

    python3 tests/test_tractor_tools.py
"""
import gzip
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, "bin")
PY = sys.executable

SAMPLES = ["S1", "S2", "S3", "S4"]
CODES = {"EUR": 0, "AFR": 1, "AMR": 2}

# haplotype ancestry per sample (hap0, hap1) in window A (chr1 1-150) and window B (chr1 151-400)
ANC_A = {"S1": (0, 0), "S2": (0, 1), "S3": (1, 2), "S4": (2, 2)}
ANC_B = {"S1": (0, 2), "S2": (1, 1), "S3": (1, 2), "S4": (2, 0)}
# chr2 single window
ANC_C = {"S1": (1, 1), "S2": (0, 2), "S3": (2, 2), "S4": (0, 1)}

# variants: (chrom, pos, id, genotype per sample as (a0, a1))
VARS = [
    ("1", 100, "v1", {"S1": (0, 1), "S2": (1, 1), "S3": (0, 0), "S4": (1, 0)}),
    ("1", 120, "v2", {"S1": (1, 1), "S2": (0, 1), "S3": (1, 0), "S4": (0, 0)}),
    ("1", 200, "v3", {"S1": (1, 0), "S2": (1, 1), "S3": (0, 1), "S4": (1, 1)}),
    ("1", 300, "v4", {"S1": (0, 0), "S2": (0, 1), "S3": (1, 1), "S4": (1, 0)}),
    ("1", 500, "v5", {"S1": (1, 1), "S2": (1, 1), "S3": (1, 1), "S4": (1, 1)}),   # outside windows -> skipped
    ("2", 50,  "v6", {"S1": (0, 1), "S2": (1, 0), "S3": (1, 1), "S4": (0, 0)}),
    ("2", 60,  "v7", {"S1": (1, 1), "S2": (1, 1), "S3": (0, 1), "S4": (1, 0)}),
]


def window_for(chrom, pos):
    if chrom == "1" and 1 <= pos <= 150: return ANC_A
    if chrom == "1" and 151 <= pos <= 400: return ANC_B
    if chrom == "2": return ANC_C
    return None


def write_phased_vcf(path):
    with gzip.open(path, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES) + "\n")
        for chrom, pos, vid, gts in VARS:
            fh.write(f"{chrom}\t{pos}\t{vid}\tA\tG\t.\tPASS\t.\tGT:DS\t" +
                     "\t".join(f"{gts[s][0]}|{gts[s][1]}:{gts[s][0]+gts[s][1]}" for s in SAMPLES) + "\n")


def write_flare_vcf(path):
    """Per-variant FLARE calls that reproduce the windows above (chr1 and chr2)."""
    with gzip.open(path, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n##ANCESTRY=<EUR=0,AFR=1,AMR=2>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES) + "\n")
        for chrom, pos, vid, gts in VARS:
            w = window_for(chrom, pos)
            if w is None:
                continue
            fh.write(f"{chrom}\t{pos}\t{vid}\tA\tG\t.\tPASS\t.\tGT:AN1:AN2\t" +
                     "\t".join(f"{gts[s][0]}|{gts[s][1]}:{w[s][0]}:{w[s][1]}" for s in SAMPLES) + "\n")


def write_msp(prefix):
    code_line = "#Subpopulation order/codes: EUR=0 AFR=1 AMR=2\n"
    hdr = "#chm\tspos\tepos\tsgpos\tegpos\tn snps\t" + "\t".join(f"{s}.{h}" for s in SAMPLES for h in (0, 1)) + "\n"
    with open(f"{prefix}.chr1.msp.tsv", "w") as fh:
        fh.write(code_line + hdr)
        fh.write("1\t1\t150\t0\t0\t2\t" + "\t".join(str(ANC_A[s][h]) for s in SAMPLES for h in (0, 1)) + "\n")
        fh.write("1\t151\t400\t0\t0\t2\t" + "\t".join(str(ANC_B[s][h]) for s in SAMPLES for h in (0, 1)) + "\n")
    with open(f"{prefix}.chr2.msp.tsv", "w") as fh:
        fh.write(code_line + hdr)
        fh.write("2\t1\t100\t0\t0\t2\t" + "\t".join(str(ANC_C[s][h]) for s in SAMPLES for h in (0, 1)) + "\n")


def read_table(path):
    with gzip.open(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    return head, rows


def expected(vid, anc_label, kind):
    chrom, pos, _, gts = next(v for v in VARS if v[2] == vid)
    w = window_for(chrom, pos); code = CODES[anc_label]; out = []
    for s in SAMPLES:
        hap = sum(1 for h in (0, 1) if w[s][h] == code)
        dose = sum(gts[s][h] for h in (0, 1) if w[s][h] == code)
        out.append(str(hap if kind == "hap" else dose))
    return out


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout); print(r.stderr); raise SystemExit(f"FAILED: {' '.join(cmd)}")
    return r


def check_extraction(prefix):
    for anc in CODES:
        hhead, hrows = read_table(f"{prefix}.hapcount.{anc}.txt.gz")
        dhead, drows = read_table(f"{prefix}.dosage.{anc}.txt.gz")
        assert hhead[5:] == SAMPLES and dhead[5:] == SAMPLES, "sample columns"
        ids = [r[2] for r in hrows]
        assert ids == ["v1", "v2", "v3", "v4", "v6", "v7"], f"variant set/order wrong: {ids}"
        for r in hrows:
            assert r[5:] == expected(r[2], anc, "hap"), f"hapcount {anc} {r[2]}: {r[5:]} vs {expected(r[2], anc, 'hap')}"
        for r in drows:
            assert r[5:] == expected(r[2], anc, "dose"), f"dosage {anc} {r[2]}: {r[5:]} vs {expected(r[2], anc, 'dose')}"
    # hapcounts over ancestries sum to 2 for every sample at every variant
    tables = {anc: read_table(f"{prefix}.hapcount.{anc}.txt.gz")[1] for anc in CODES}
    for i in range(len(tables["EUR"])):
        for j in range(len(SAMPLES)):
            assert sum(int(tables[a][i][5 + j]) for a in CODES) == 2


def main():
    with tempfile.TemporaryDirectory() as d:
        vcf = os.path.join(d, "geno.vcf.gz"); write_phased_vcf(vcf)
        msp = os.path.join(d, "rfmix"); write_msp(msp)

        # 1. RFMix path: extraction per chromosome (as the pipeline runs it)
        for chrom in ("1", "2"):
            run([PY, os.path.join(BIN, "extract_tractor_tracts.py"), "--vcf", vcf, "--msp", f"{msp}.chr{chrom}.msp.tsv",
                 "--populations", "EUR,AFR,AMR", "--output-prefix", os.path.join(d, f"rf.chr{chrom}")])
        # exactly the repo's one naming convention, and nothing else
        made = sorted(f for f in os.listdir(d) if f.startswith("rf.chr1."))
        want = sorted(f"rf.chr1.{kind}.{anc}.txt.gz" for kind in ("hapcount", "dosage") for anc in CODES)
        assert made == want, f"output names {made} != {want}"
        # merge the two chromosomes' outputs to compare against the full expectation
        for anc in CODES:
            for kind in ("hapcount", "dosage"):
                with gzip.open(os.path.join(d, f"rf.{kind}.{anc}.txt.gz"), "wt") as out:
                    for k, chrom in enumerate(("1", "2")):
                        with gzip.open(os.path.join(d, f"rf.chr{chrom}.{kind}.{anc}.txt.gz"), "rt") as fh:
                            lines = fh.readlines()
                            out.writelines(lines if k == 0 else lines[1:])
        check_extraction(os.path.join(d, "rf"))
        print("OK  extract_tractor_tracts.py (RFMix MSP): <prefix>.hapcount/dosage.<LABEL>.txt.gz, exact, variant outside windows skipped")

        # 2. FLARE path: convert, then extract, must give identical results
        flare = os.path.join(d, "flare.anc.vcf.gz"); write_flare_vcf(flare)
        r = run([PY, os.path.join(BIN, "flare_to_msp.py"), "--flare-vcf", flare, "--output-prefix", os.path.join(d, "fl")])
        for chrom in ("1", "2"):
            m = os.path.join(d, f"fl.{chrom}.msp.tsv")
            assert os.path.exists(m), f"missing {m}"
            lines = open(m).read().splitlines()
            assert lines[0].startswith("#Subpopulation order/codes: EUR=0 AFR=1 AMR=2"), lines[0]
            n_windows = len(lines) - 2
            assert n_windows == (2 if chrom == "1" else 1), f"chr{chrom}: {n_windows} windows"
            run([PY, os.path.join(BIN, "extract_tractor_tracts.py"), "--vcf", vcf, "--msp", m,
                 "--populations", "EUR,AFR,AMR", "--output-prefix", os.path.join(d, f"fx.chr{chrom}")])
        for anc in CODES:
            for kind in ("hapcount", "dosage"):
                for chrom in ("1", "2"):
                    a = read_table(os.path.join(d, f"rf.chr{chrom}.{kind}.{anc}.txt.gz"))
                    b = read_table(os.path.join(d, f"fx.chr{chrom}.{kind}.{anc}.txt.gz"))
                    assert a == b, f"FLARE-derived {kind} {anc} chr{chrom} differs from RFMix-derived"
        print("OK  flare_to_msp.py: windows collapse correctly; extraction from converted MSP identical to RFMix path")

        # 3. unphased genotypes are refused, not silently miscounted
        unph = os.path.join(d, "unphased.vcf")
        with open(unph, "w") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES) + "\n")
            fh.write("1\t100\tv1\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0\t1/0\n")
        rr = subprocess.run([PY, os.path.join(BIN, "extract_tractor_tracts.py"), "--vcf", unph, "--msp", f"{msp}.chr1.msp.tsv",
                             "--populations", "EUR,AFR", "--output-prefix", os.path.join(d, "u")], capture_output=True, text=True)
        assert rr.returncode != 0 and "unphased 1" in rr.stderr, "unphased genotypes must be skipped and reported"
        print("OK  unphased genotypes are skipped and reported")
    print("ALL TESTS PASSED")


if __name__ == "__main__":
    main()
