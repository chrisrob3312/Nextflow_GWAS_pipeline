#!/usr/bin/env python3
"""
sumstats_to_mrmega.py: one stratum's Tractor-GENESIS sumstats -> MR-MEGA input (CP-19)

    sumstats_to_mrmega.py --input results/gwas/os/EUR.sumstats.gz --output EUR.mrmega_in.tsv
                          [--variants HANDOFF/genotypes/cohort.hardcall.maf01.bim]

MR-MEGA pools ONE effect per variant and cohort. Each stratum's is the total-dose 1-df test
(BETA_TOTAL: the adapter's standard single-effect test; docs/SUMSTATS_SCHEMA.md), with SE_P_TOTAL, the SE that agrees
with the reported (saddlepoint-corrected) P_TOTAL, |BETA| / qnorm(1 - P/2) (decision SP-4, 1 Dec 2026): the saddlepoint
changes P, not BETA / SE, and MR-MEGA weights by 1 / SE^2. A table without SE_P_TOTAL (written before 1 Dec 2026) gives
the model SE_TOTAL, and the header and the log say so.
Output columns, MR-MEGA's names (BETA / SE: run MR-MEGA with --qt):
    MARKERNAME CHROMOSOME POSITION EA NEA EAF N BETA SE
EA is the ALT allele and NEA the REF allele: every effect in this pipeline is per ALT allele.
Rows without BETA_TOTAL / the SE (below the MAC gate, or a failed test) are left out.
The file starts with "## key=value" lines naming the source columns (beta_source=BETA_TOTAL, se_source=SE_P_TOTAL);
MR-MEGA itself must be given a copy without them (slurm/submit_mrmega.sh strips them).

--testable_out FILE: each converted row's validity flag (MARKERNAME, TESTABLE = the input's TESTABLE_TOTAL), with the
input's '## model=' line: bin/mrmega_lead_snps.sh keeps an MR-MEGA lead of a survival or binary trait only when every
stratum's estimate behind it is testable (decision SP-3, 1 Dec 2026).

--variants: the handoff bundle's variant table (.bim, IDs chr:pos:ref:alt). Every output row whose
MARKERNAME is in it must have NEA == its ref and EA == its alt; a row the other way round stops the
run (the round-trip orientation check).

    sumstats_to_mrmega.py --fixed_effect --inputs A.mrmega_in.tsv,B.mrmega_in.tsv --output pooled.tsv

K = 2 strata: an inverse-variance fixed-effect meta-analysis of the two (MR-MEGA needs K >= 3 for
one axis); the header says "pc_axes=0: fixed-effect meta-analysis, not MR-MEGA". A variant in one
stratum only (N_STRATA 1) is not pooled: its BETA, SE and P are NA (the CP-23 rule of
meta_analyze_strata.R; 30 Nov 2026: it used to carry that one stratum's estimate as if pooled).
"""

import argparse
import gzip
import math
import sys

import pandas as pd


def meta_lines(path):
    opener = gzip.open if path.endswith(".gz") else open
    out = []
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            out.append(line.rstrip("\n"))
    return out


def read_table(path):
    return pd.read_csv(path, sep="\t", skiprows=len(meta_lines(path)),
                       compression="gzip" if path.endswith(".gz") else None,
                       dtype={"CHR": str, "ID": str, "REF": str, "ALT": str, "MARKERNAME": str, "EA": str, "NEA": str})


def write_with_meta(df, path, meta):
    with open(path, "w") as fh:
        for m in meta:
            fh.write(m + "\n")
        df.to_csv(fh, sep="\t", index=False, na_rep="NA")


def convert(args):
    ss = read_table(args.input)
    need = ["CHR", "POS", "ID", "REF", "ALT", "N", "EAF", "BETA_TOTAL", "SE_TOTAL"]
    missing = [c for c in need if c not in ss.columns]
    if missing:
        sys.exit(f"ERROR: {args.input} lacks {', '.join(missing)} (written by the adapter since CP-19)")
    se_col = "SE_P_TOTAL" if "SE_P_TOTAL" in ss.columns else "SE_TOTAL"
    if se_col == "SE_TOTAL":
        print(f"NOTE: {args.input} has no SE_P_TOTAL (a table written before 1 Dec 2026): the model SE_TOTAL is MR-MEGA's SE, "
              "which ignores the saddlepoint correction of P_TOTAL")
    ok = ss["BETA_TOTAL"].notna() & ss[se_col].notna() & (ss[se_col] > 0)
    out = pd.DataFrame({
        "MARKERNAME": ss.loc[ok, "ID"],
        "CHROMOSOME": ss.loc[ok, "CHR"].str.replace("^chr", "", regex=True),
        "POSITION": ss.loc[ok, "POS"],
        "EA": ss.loc[ok, "ALT"],
        "NEA": ss.loc[ok, "REF"],
        "EAF": ss.loc[ok, "EAF"],
        "N": ss.loc[ok, "N"],
        "BETA": ss.loc[ok, "BETA_TOTAL"],
        "SE": ss.loc[ok, se_col],
    })
    checked = 0
    if args.variants:
        bim = pd.read_csv(args.variants, sep=r"\s+", header=None, usecols=[1], names=["ID"], dtype=str)
        parts = bim["ID"].str.split(":", expand=True)
        if parts.shape[1] < 4:
            sys.exit(f"ERROR: {args.variants}: variant IDs are not chr:pos:ref:alt (e.g. {bim['ID'].iloc[0]})")
        # keyed by chromosome, position and the unordered allele pair, so a variant written the other
        # way round (ref and alt swapped) is found, and caught
        def key(c, pos, a1, a2):
            return f"{str(c).replace('chr', '')}:{pos}:{':'.join(sorted([str(a1), str(a2)]))}"
        table = {key(c, p_, r, a): (r, a) for c, p_, r, a in zip(parts[0], parts[1], parts[2], parts[3])}
        keys = [key(c, p_, ea, nea) for c, p_, ea, nea in zip(out["CHROMOSOME"], out["POSITION"], out["EA"], out["NEA"])]
        known = pd.Series([k in table for k in keys], index=out.index)
        bad = pd.Series([k in table and (nea != table[k][0] or ea != table[k][1])
                         for k, ea, nea in zip(keys, out["EA"], out["NEA"])], index=out.index)
        if bad.any():
            i = bad.idxmax(); k = keys[out.index.get_loc(i)]; r = out.loc[i]
            sys.exit(f"ERROR: orientation: {int(bad.sum())} row(s) do not match {args.variants}, e.g. {r['MARKERNAME']}: "
                     f"EA {r['EA']} / NEA {r['NEA']}, the variant table has ref {table[k][0]} / alt {table[k][1]}")
        checked = int(known.sum())
        print(f"orientation: {checked} of {len(out)} rows checked against {args.variants}: EA = alt, NEA = ref on all; "
              f"{len(out) - checked} not in the variant table")
    src = {m.split("=", 1)[0][3:].strip(): m.split("=", 1)[1] for m in meta_lines(args.input) if "=" in m}
    se_desc = ("SE_P_TOTAL (the SE that agrees with the corrected P_TOTAL, |BETA| / qnorm(1 - P/2); SP-4)" if se_col == "SE_P_TOTAL"
               else "SE_TOTAL (the model SE: the input has no SE_P_TOTAL)")
    meta = ["## beta_source=BETA_TOTAL", f"## se_source={se_desc}", "## ea=ALT", "## nea=REF",
            f"## input={args.input}", f"## stratum={src.get('stratum', 'unknown')}",
            f"## orientation_checked={checked}" + (f" (against {args.variants})" if args.variants else " (no --variants)")]
    write_with_meta(out, args.output, meta)
    print(f"{args.output}: {len(out)} variants (of {len(ss)}; {int((~ok).sum())} without BETA_TOTAL / {se_col} left out)")
    if args.testable_out:
        flag = ss.loc[ok, "TESTABLE_TOTAL"] if "TESTABLE_TOTAL" in ss.columns else pd.Series(float("nan"), index=out.index)
        tdf = pd.DataFrame({"MARKERNAME": out["MARKERNAME"], "TESTABLE": flag.astype("Int64")})
        write_with_meta(tdf, args.testable_out, [f"## model={src.get('model', 'unknown')}", f"## stratum={src.get('stratum', 'unknown')}",
                                                 "## flag=TESTABLE_TOTAL of the stratum's total-dose test (NA: the input has none)"])


def fixed_effect(args):
    files = args.inputs.split(",")
    if len(files) != 2:
        sys.exit("ERROR: --fixed_effect is for K = 2 strata: give exactly two --inputs")
    tabs = [read_table(f) for f in files]
    a, b = tabs
    m = a.merge(b, on="MARKERNAME", how="outer", suffixes=("_1", "_2"))
    both = m["BETA_1"].notna() & m["BETA_2"].notna()
    flip = both & ((m["EA_1"] != m["EA_2"]) | (m["NEA_1"] != m["NEA_2"]))
    if flip.any():
        sys.exit(f"ERROR: {int(flip.sum())} variant(s) with other EA / NEA in the two strata, e.g. {m.loc[flip, 'MARKERNAME'].iloc[0]}")
    # pooled only where both strata have an estimate (CP-23); one stratum's estimate is never shown as pooled
    w1 = (1 / m["SE_1"] ** 2).where(both)
    w2 = (1 / m["SE_2"] ** 2).where(both)
    sw = w1 + w2
    beta = (m["BETA_1"] * w1 + m["BETA_2"] * w2) / sw
    se = 1 / sw ** 0.5
    z = beta / se
    p = z.abs().map(lambda x: math.erfc(x / math.sqrt(2)) if pd.notna(x) else float("nan"))
    take = lambda c: m[c + "_1"].combine_first(m[c + "_2"])
    out = pd.DataFrame({"MARKERNAME": m["MARKERNAME"], "CHROMOSOME": take("CHROMOSOME"), "POSITION": take("POSITION"),
                        "EA": take("EA"), "NEA": take("NEA"), "N": m["N_1"].fillna(0) + m["N_2"].fillna(0),
                        "BETA": beta, "SE": se, "P": p, "N_STRATA": both.astype(int) + 1})
    out = out.sort_values("P", na_position="last")
    meta = ["## pc_axes=0: fixed-effect meta-analysis, not MR-MEGA",
            "## method=inverse-variance fixed effect of BETA_TOTAL across K=2 strata; a variant in one stratum only is not pooled (NA)",
            f"## strata={args.strata or ','.join(files)}", "## beta_source=BETA_TOTAL",
            "## se_source=the inputs' SE (SE_P_TOTAL, the p-consistent SE, unless an input's header says otherwise)"]
    write_with_meta(out, args.output, meta)
    print(f"{args.output}: {len(out)} variants, {int(both.sum())} in both strata (fixed effect, K=2); "
          f"{int((~both).sum())} in one stratum only, not pooled (NA)")


def main():
    ap = argparse.ArgumentParser(description="Tractor-GENESIS sumstats -> MR-MEGA input; or a K=2 fixed-effect meta-analysis")
    ap.add_argument("--input", help="one stratum's sumstats (results/gwas/<trait>/<S>.sumstats.gz)")
    ap.add_argument("--output", required=True)
    ap.add_argument("--variants", default=None, help="the bundle's .bim (IDs chr:pos:ref:alt) for the orientation check")
    ap.add_argument("--fixed_effect", action="store_true", help="pool two MR-MEGA inputs (K = 2)")
    ap.add_argument("--inputs", default=None, help="with --fixed_effect: two MR-MEGA input files, comma-separated")
    ap.add_argument("--strata", default=None, help="with --fixed_effect: the two strata, for the header")
    ap.add_argument("--testable_out", default=None, help="also write each converted row's TESTABLE_TOTAL (MARKERNAME, TESTABLE), with the model")
    args = ap.parse_args()
    if args.fixed_effect:
        fixed_effect(args)
    elif args.input:
        convert(args)
    else:
        ap.error("--input (or --fixed_effect --inputs A,B) is required")


if __name__ == "__main__":
    main()
