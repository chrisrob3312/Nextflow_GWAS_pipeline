#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
ldsc_helpers.py: the pipeline's side of LDSC (LDSC_MUNGE, LDSC_H2, LDSC_RG). Python 2.7 and 3 (the LDSC
container is Python 2.7): standard library only.

  ldsc_helpers.py munge-prep --input <table[.gz]> --output <clean.tsv> --args-out <munge_args.txt>
                             [--n <N>] [--signed-col COL,NULL] [--p-col COL] [--log <prep.log>]
      Writes the munge input: only the columns LDSC uses, found by name in the table's own header and written
      under munge_sumstats.py's own names (SNP A1 A2 P BETA|Z|OR [N] [FRQ] [INFO]; the leading "## key=value"
      lines left out; P = 10^-LOG10P for REGENIE; A2 = the one of REF/ALT that is not A1 for PLINK2), and, in
      --args-out, the matching explicit flags: --snp --a1 --a2 --p --signed-sumstats --N-col (or --N)
      [--frq --info]. The raw table is not changed.
      Refuses (exit 1, naming the open decision) a Tractor-GENESIS or POOLED / MR-MEGA table unless
      --signed-col and --p-col say which effect and P column to use: which effect column the follow-up
      takes from those tables is the owner's decision, not made here.

  ldsc_helpers.py parse-h2 --log <prefix.h2.log> --trait T --ancestry A --output <h2_results.tsv>
  ldsc_helpers.py parse-rg --log <prefix.rg.log> --trait T --anc1 A --anc2 B --ld-scores <what> --output <rg_results.tsv>
      One-row tables from LDSC's own log (kept and published as written). Numbers may be negative or in
      scientific notation; a value LDSC did not print is NA. parse-rg adds a 'warning' column: rg across
      ancestries with one ancestry's (EUR) LD scores is not a valid cross-ancestry estimate.
"""
from __future__ import print_function

import argparse
import gzip
import io
import math
import os
import re
import sys

NUM = r"(-?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][-+]?[0-9]+)?|-?nan|-?inf|NA)"

RG_WARNING = ("NOT a valid cross-ancestry estimate: LDSC rg here uses one ancestry's LD scores (EUR) for two "
              "different ancestries; the cross-ancestry method (e.g. Popcorn, S-LDXR) is an open owner decision")


def die(msg):
    sys.stderr.write("ERROR: ldsc_helpers: " + msg + "\n")
    sys.exit(1)


def open_text(path):
    if path.endswith(".gz") or path.endswith(".bgz"):
        # io.BufferedReader in between: Python 2.7's GzipFile has no read1() of its own (it inherits
        # BufferedIOBase.read1, which raises UnsupportedOperation) and its TextIOWrapper calls read1(), so a
        # bare TextIOWrapper(gzip.open(...)) fails on the first line of every .gz table in the LDSC container
        return io.TextIOWrapper(io.BufferedReader(gzip.open(path, "rb")))
    return io.open(path, "r")


def read_header(path):
    """(meta lines, column names) of a sumstats table."""
    meta = []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("##"):
                meta.append(line)
                continue
            return meta, line.split("\t")
    die("%s has no header line" % path)


def pick(cols, names):
    for n in names:
        if n in cols:
            return n
    return None


def layout_of(cols, meta):
    tags = [m[2:].lstrip() for m in meta]
    if any(t.startswith("P_JOINT=Fisher") for t in tags) or "N_STRATA" in cols:
        return "pooled"
    if "P-value_association" in cols or "beta_0" in cols:
        return "mr-mega"
    if "P_JOINT" in cols or "P_TOTAL" in cols or "STAT_JOINT" in cols:
        return "tractor"
    return "standard"


def munge_prep(a):
    meta, cols = read_header(a.input)
    layout = layout_of(cols, meta)
    log = []

    snp = pick(cols, ["ID", "SNP", "MarkerID", "variant_id", "rsid", "RSID", "MarkerName", "SNPID"])
    # effect allele / other allele; PLINK2 glm (A1 with REF/ALT): the other allele is the one of REF/ALT not A1
    plink_a1 = "A1" in cols and "REF" in cols and "ALT" in cols
    if plink_a1:
        a1, a2 = "A1", None
    else:
        a1 = pick(cols, ["ALLELE1", "ALT", "Allele2", "EA", "effect_allele", "A1"])
        a2 = pick(cols, ["ALLELE0", "REF", "Allele1", "NEA", "OA", "other_allele", "A2"])
    ncol = pick(cols, ["N", "OBS_CT", "n.obs", "Nsample", "N_total"])
    frq = pick(cols, ["A1FREQ", "A1_FREQ", "AF_Allele2", "EAF", "FRQ"])     # frequency of the effect allele (a1)
    info = pick(cols, ["INFO", "R2", "IMPINFO"])

    if layout in ("tractor", "pooled", "mr-mega"):
        if not (a.signed_col and a.p_col):
            die("%s is a %s table: which effect and P column LDSC takes from it is an open owner decision "
                "(BETA_TOTAL/P_TOTAL, a BETA_<anc>/P_<anc>, ...), not made here. To run LDSC on it, set "
                "params.ldsc_signed_col (e.g. 'BETA_TOTAL,0') and params.ldsc_p_col (e.g. 'P_TOTAL') once decided."
                % (a.input, {"tractor": "Tractor-GENESIS", "pooled": "POOLED (Fisher / IVW)", "mr-mega": "MR-MEGA"}[layout]))
    # the signed statistic: (source column, munge name, null value)
    signed = None
    if a.signed_col:
        parts = a.signed_col.split(",")
        if len(parts) != 2 or parts[0] not in cols:
            die("--signed-col %s: give <column>,<null value> with a column of %s" % (a.signed_col, a.input))
        kind = "OR" if parts[1].strip() in ("1", "1.0") else "BETA"
        signed = (parts[0], kind, parts[1].strip())
    else:
        b = pick(cols, ["BETA", "beta", "Effect", "Est"])
        z = pick(cols, ["Z", "Z_STAT", "Tstat"])
        orc = pick(cols, ["OR"])
        signed = (b, "BETA", "0") if b else (z, "Z", "0") if z else (orc, "OR", "1") if orc else None

    p_from_log10 = False
    pcol = a.p_col
    if pcol and pcol not in cols:
        die("--p-col %s: no such column in %s" % (pcol, a.input))
    if not pcol:
        pcol = pick(cols, ["P", "PVAL", "PVALUE", "P_VALUE", "p.value", "Score.pval", "P_BOLT_LMM"])
        if not pcol and "LOG10P" in cols:
            pcol, p_from_log10 = "LOG10P", True

    missing = []
    if not snp: missing.append("variant ID (ID / SNP / MarkerID / rsid)")
    if not (a1 and (a2 or plink_a1)): missing.append("alleles (ALLELE1+ALLELE0, ALT+REF, Allele2+Allele1, A1 with REF/ALT)")
    if not signed: missing.append("signed effect (BETA / Z / OR, or --signed-col)")
    if not pcol: missing.append("P value (P / LOG10P / ..., or --p-col)")
    if not ncol and not a.n: missing.append("sample size (an N / OBS_CT column, or params.ldsc_n)")
    if missing:
        die("cannot munge %s: no %s column. Header: %s" % (a.input, "; no ".join(missing), " ".join(cols)))

    # The munge input holds ONLY the columns LDSC uses, under munge_sumstats.py's own names, so its automatic
    # column matching cannot pick a second column for the same role (e.g. SAIGE's Allele1, the reference,
    # read as A1); the flags below name them explicitly as well
    out_cols = ["SNP", "A1", "A2", "P", signed[1]] + (["N"] if ncol else []) + (["FRQ"] if frq else []) + (["INFO"] if info else [])
    idx = dict((c, i) for i, c in enumerate(cols))
    stratum_i = idx.get("STRATUM")
    strata = set()
    n_rows = 0
    with open_text(a.input) as fh, io.open(a.output, "w") as out:
        out.write(u"\t".join(out_cols) + u"\n")
        header_seen = False
        for line in fh:
            if not header_seen:
                if line.startswith("##"):
                    continue
                header_seen = True
                continue
            f = line.rstrip("\r\n").split("\t")
            if stratum_i is not None:
                strata.add(f[stratum_i])
            if plink_a1:
                ref, alt, eff = f[idx["REF"]], f[idx["ALT"]], f[idx["A1"]]
                other = alt if eff == ref else ref
            else:
                other = f[idx[a2]]
            pv = f[idx[pcol]]
            if p_from_log10:
                try:
                    pv = repr(10 ** (-float(pv)))
                except ValueError:
                    pv = "NA"
            row = [f[idx[snp]], f[idx[a1]], other, pv, f[idx[signed[0]]]]
            row += ([f[idx[ncol]]] if ncol else []) + ([f[idx[frq]]] if frq else []) + ([f[idx[info]]] if info else [])
            out.write(u"\t".join(row) + u"\n")
            n_rows += 1

    if len(strata) > 1:
        os.remove(a.output)
        die("%s holds %d strata (STRATUM: %s); LDSC takes one row per SNP: run it on one stratum's table"
            % (a.input, len(strata), ", ".join(sorted(strata)[:10])))
    flags = ["--snp", "SNP", "--a1", "A1", "--a2", "A2", "--p", "P", "--signed-sumstats", "%s,%s" % (signed[1], signed[2])]
    flags += (["--N-col", "N"] if ncol else ["--N", str(a.n)])
    if frq:
        flags += ["--frq", "FRQ"]
    if info:
        flags += ["--info", "INFO"]
    with io.open(a.args_out, "w") as fh:
        fh.write(u" ".join(flags) + u"\n")
    log.append("layout: %s; %d rows; %d '##' lines left out of the munge input" % (layout, n_rows, len(meta)))
    log.append("columns: SNP=%s A1=%s A2=%s P=%s%s %s=%s%s%s%s" % (
        snp, a1, "the one of REF/ALT that is not A1 (PLINK2)" if plink_a1 else a2, pcol,
        " (10^-LOG10P, REGENIE)" if p_from_log10 else "", signed[1], signed[0],
        (" N=" + ncol) if ncol else "", (" FRQ=" + frq) if frq else "", (" INFO=" + info) if info else ""))
    log.append("munge_sumstats.py flags: " + " ".join(flags))
    if not ncol:
        log.append("N = %s for every variant (params.ldsc_n): the table has no sample-size column" % a.n)
    for m in log:
        print("ldsc munge-prep: " + m)
    if a.log:
        with io.open(a.log, "w") as fh:
            fh.write(u"\n".join(log) + u"\n")


def grab(pattern, text, groups=1):
    m = re.search(pattern, text)
    if not m:
        return ["NA"] * groups
    return [m.group(i + 1) for i in range(groups)]


def read_log(path):
    with io.open(path, "r") as fh:
        return fh.read()


def parse_h2(a):
    text = read_log(a.log)
    h2, h2se = grab(r"Total Observed scale h2:\s*" + NUM + r"\s*\(\s*" + NUM + r"\s*\)", text, 2)
    lh2, lh2se = grab(r"Total Liability scale h2:\s*" + NUM + r"\s*\(\s*" + NUM + r"\s*\)", text, 2)
    ic, icse = grab(r"Intercept:\s*" + NUM + r"\s*\(\s*" + NUM + r"\s*\)", text, 2)
    lam = grab(r"Lambda GC:\s*" + NUM, text)[0]
    chi = grab(r"Mean Chi\^2:\s*" + NUM, text)[0]
    ratio = grab(r"Ratio:\s*" + NUM, text)[0]
    status = "ok" if h2 != "NA" else "no h2 line in the LDSC log (see the log)"
    cols = ["trait", "ancestry", "h2_observed", "h2_observed_se", "h2_liability", "h2_liability_se",
            "intercept", "intercept_se", "lambda_gc", "mean_chi2", "ratio", "status"]
    vals = [a.trait, a.ancestry, h2, h2se, lh2, lh2se, ic, icse, lam, chi, ratio, status]
    with io.open(a.output, "w") as fh:
        fh.write(u"\t".join(cols) + u"\n" + u"\t".join(vals) + u"\n")
    print("ldsc parse-h2: h2 = %s (%s), liability %s, intercept %s -> %s" % (h2, h2se, lh2, ic, a.output))
    if h2 == "NA":
        die("no 'Total Observed scale h2' line in %s: LDSC did not finish (its log is kept)" % a.log)


def parse_rg(a):
    text = read_log(a.log)
    rg, rgse = grab(r"Genetic Correlation:\s*" + NUM + r"\s*\(\s*" + NUM + r"\s*\)", text, 2)
    z = grab(r"Z-score:\s*" + NUM, text)[0]
    p = grab(r"(?m)^P:\s*" + NUM, text)[0]
    status = "ok" if rg != "NA" else "no rg line in the LDSC log (see the log)"
    cols = ["trait", "ancestry1", "ancestry2", "rg", "rg_se", "z", "p", "ld_scores", "status", "warning"]
    vals = [a.trait, a.anc1, a.anc2, rg, rgse, z, p, a.ld_scores, status, RG_WARNING]
    with io.open(a.output, "w") as fh:
        fh.write(u"\t".join(cols) + u"\n" + u"\t".join(vals) + u"\n")
    print("ldsc parse-rg: rg = %s (%s), P = %s -> %s" % (rg, rgse, p, a.output))
    print("WARNING: " + RG_WARNING)
    if rg == "NA":
        die("no 'Genetic Correlation' line in %s: LDSC did not finish (its log is kept)" % a.log)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    sub = ap.add_subparsers(dest="cmd")
    m = sub.add_parser("munge-prep")
    m.add_argument("--input", required=True); m.add_argument("--output", required=True)
    m.add_argument("--args-out", required=True); m.add_argument("--n", default=None)
    m.add_argument("--signed-col", default=None); m.add_argument("--p-col", default=None)
    m.add_argument("--log", default=None)
    h = sub.add_parser("parse-h2")
    for k in ("--log", "--trait", "--ancestry", "--output"):
        h.add_argument(k, required=True)
    r = sub.add_parser("parse-rg")
    for k in ("--log", "--trait", "--anc1", "--anc2", "--output"):
        r.add_argument(k, required=True)
    r.add_argument("--ld-scores", default="EUR")
    a = ap.parse_args()
    if a.cmd == "munge-prep":
        if a.n is not None:
            try:
                if not (float(a.n) > 0 and not math.isinf(float(a.n))):
                    raise ValueError
            except ValueError:
                die("--n %s is not a positive number" % a.n)
        munge_prep(a)
    elif a.cmd == "parse-h2":
        parse_h2(a)
    elif a.cmd == "parse-rg":
        parse_rg(a)
    else:
        ap.print_help()
        sys.exit(2)


if __name__ == "__main__":
    main()
