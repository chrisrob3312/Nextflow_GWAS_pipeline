#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
admix_rg_summary.py: admix-kit's <prefix>.summary.json (admix summarize-genet-cor) -> one-row TSV.

admix-kit (Hou et al. 2024, Bioinformatics, PMID 38490256) estimates r_admix, the correlation of
causal effects across local-ancestry backgrounds (Hou et al. 2023, Nat Genet, PMID 36941441).
Its summary.json has the keys n, rg_mode, "rg_hpdi(50%)", "rg_hpdi(95%)", "rg=1_pval" and, only
when summarize-genet-cor was given --weight-file and --freq-file, hsq_est and hsq_stderr (h2 at
rg = 1). An HPDI is [lo, hi], or a list of intervals when the likelihood is multimodal, which
admix-kit itself treats as a sign of a poor fit; that case is written out and flagged, not hidden.
Only numbers present in the JSON are written; anything absent is NA with a note saying why.

  admix_rg_summary.py --json <summary.json> --trait T --ancestry A --output <tsv>
Exits 1 when the JSON is missing or lacks a required key.
"""
import argparse
import json
import math
import os
import sys

REQUIRED = ["n", "rg_mode", "rg_hpdi(50%)", "rg_hpdi(95%)", "rg=1_pval"]
COLS = ["method", "trait", "ancestry", "n", "rg_mode", "rg_hpdi50", "rg_hpdi95_lo", "rg_hpdi95_hi", "rg_hpdi95",
        "p_rg_eq_1", "h2_at_rg1", "h2_at_rg1_se", "status", "note"]


def die(msg):
    sys.stderr.write("ERROR: admix_rg_summary.py: " + msg + "\n")
    sys.exit(1)


def num(v):
    try:
        f = float(v)
    except (TypeError, ValueError):
        die("non-numeric value %r in the admix-kit summary" % (v,))
    if math.isnan(f):
        return "NA"
    return "%.6g" % f


def hpdi(x):
    """(lo, hi, text, multi)"""
    if isinstance(x, list) and len(x) == 2 and not isinstance(x[0], list):
        return num(x[0]), num(x[1]), "[%s, %s]" % (num(x[0]), num(x[1])), False
    if isinstance(x, list) and all(isinstance(i, list) and len(i) == 2 for i in x):
        return "NA", "NA", " ".join("[%s, %s]" % (num(i[0]), num(i[1])) for i in x), True
    die("unrecognised HPDI value %r" % (x,))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", required=True)
    ap.add_argument("--trait", required=True)
    ap.add_argument("--ancestry", required=True)
    ap.add_argument("--output", required=True)
    a = ap.parse_args()
    if not os.path.isfile(a.json):
        die("admix-kit wrote no %s" % a.json)
    with open(a.json) as fh:
        s = json.load(fh)
    miss = [k for k in REQUIRED if k not in s]
    if miss:
        die("%s has no %s (admix-kit summarize-genet-cor output changed?)" % (a.json, ", ".join(miss)))
    lo50, hi50, t50, m50 = hpdi(s["rg_hpdi(50%)"])
    lo95, hi95, t95, m95 = hpdi(s["rg_hpdi(95%)"])
    has_h2 = "hsq_est" in s and "hsq_stderr" in s
    row = {
        "method": "admix_rg", "trait": a.trait, "ancestry": a.ancestry, "n": num(s["n"]),
        "rg_mode": num(s["rg_mode"]), "rg_hpdi50": t50, "rg_hpdi95_lo": lo95, "rg_hpdi95_hi": hi95, "rg_hpdi95": t95,
        "p_rg_eq_1": num(s["rg=1_pval"]),
        "h2_at_rg1": num(s["hsq_est"]) if has_h2 else "NA",
        "h2_at_rg1_se": num(s["hsq_stderr"]) if has_h2 else "NA",
        "status": "multiple HPD intervals: inspect the log-likelihood curve (admix-kit's own warning)" if (m50 or m95) else "ok",
        "note": "" if has_h2 else "h2 at rg=1 not estimated: give --admix_snp_info (admix append-snp-info) for admix-kit's scale factor",
    }
    with open(a.output, "w") as fh:
        fh.write("\t".join(COLS) + "\n" + "\t".join(row[c] for c in COLS) + "\n")
    print("admix_rg_summary.py: r_admix mode %s, 95%% HPDI %s, P(rg = 1) = %s, n = %s -> %s"
          % (row["rg_mode"], t95, row["p_rg_eq_1"], row["n"], a.output))


if __name__ == "__main__":
    main()
