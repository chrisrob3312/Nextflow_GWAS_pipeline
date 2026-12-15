#!/usr/bin/env python3
"""
multisusie_windows.py: the loci MultiSuSiE fine-maps, one trait (docs/methods/MULTISUSIE.md, "Which loci")

    multisusie_windows.py --trait os --strata EUR,AFR,AMR --gwas_dir results/gwas/os \\
        --meta results/gwas/os/POOLED.ivw_descriptive.sumstats.gz --out_dir results/multisusie/os

The rule is the paper's (Rossen et al. 2026, Methods):
  a hit is a variant with
    P_TOTAL < --hit_p (5e-6) in at least one stratum and MAF > --maf (0.01) in that stratum, or
    P_TOTAL < --hit_p in the fixed-effect meta-analysis and MAF > --maf in at least one stratum;
  a hit inside a long-range-LD region (--exclude; GRCh38: chr6 27-34 Mb, chr8 7-13 Mb, chr11 45-58 Mb) is not used
  (the chr6 region is the MHC / HLA: its hits are counted per region, labelled MHC, in the log, the header and the
  verdict, and are NOT fine-mapped unless --exclude leaves that region out: docs/methods/MULTISUSIE.md section 6);
  windows are --window_mb (3) Mb long and start every --step_mb (1) Mb from coordinate 1, so they overlap; a window
  is fine-mapped when its central --step_mb holds a hit (the first window of a chromosome also takes its first Mb).
For a survival (or binary) trait, a P_TOTAL counts only through a test whose TESTABLE_TOTAL is 1 (the pipeline's
validity floor, decision SP-3; the meta-analysis's TESTABLE_TOTAL is 1 only when every stratum estimate in it is):
the variants that would have been hits only through an untestable test are counted, listed in hits.tsv with
STATUS untestable, and said in the header and the log. A quantitative trait is not filtered, and the header says so.

--meta FILE: the pooled table (bin/meta_analyze_strata.R); its '## method=' must be the IVW fixed effect the paper
uses (the launcher's STEP 2 writes that), else the run stops. --meta compute: the IVW fixed effect is computed
here from the strata's BETA_TOTAL and SE_P_TOTAL (SE_TOTAL where SE_P_TOTAL is NA), pooled where two or more strata
have an estimate, as meta_analyze_strata.R does (the Nextflow route; it reads every table whole).

Writes, in --out_dir:
  windows.tsv     one row per window: WINDOW_ID CHR START END CENTRAL_START CENTRAL_END N_HITS LEAD_ID LEAD_P
                  LEAD_SOURCE HIT_IDS REASON ROWS_<stratum>...; '##' lines with every setting and the counts
  hits.tsv        every variant that met a P rule: ID CHR POS P_MIN SOURCE STATUS (hit, excluded_long_range_ld,
                  untestable) WINDOW_ID
  windows/<WINDOW_ID>/<stratum>.sumstats.tsv.gz   the stratum's rows inside the window, its '##' lines first
                  (bin/run_multisusie.py reads these)
Fewer strata than --min_strata (2; the plan leaves out a survival stratum with too few events, bin/multisusie_inputs.R):
the trait is not fine-mapped: an empty windows.tsv and hits.tsv with '## not_fine_mapped=', verdict INFO, exit 0.
Exit 0 with an empty windows.tsv when there is no hit (said in the log); non-zero on any input problem, a variant ID
that appears twice in one stratum's table included (which row would be the estimate cannot be chosen).
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multisusie_common import (DEFAULT_EXCLUDE, InputError, WindowGrid, chrom_key, in_regions, maf_of,   # noqa: E402
                               parse_regions, qc_assert, read_meta, region_label, write_table)

SLICE_COLS = ["STRATUM", "CHR", "POS", "ID", "REF", "ALT", "N", "MAC_STRATUM", "EAF", "BETA_TOTAL", "SE_TOTAL",
              "P_TOTAL", "TESTABLE_TOTAL", "SE_P_TOTAL"]
NEED_COLS = ["CHR", "POS", "ID", "REF", "ALT", "N", "MAC_STRATUM", "EAF", "BETA_TOTAL", "SE_TOTAL", "P_TOTAL"]
CHUNK = 500000


def iter_chunks(path, usecols):
    """The table in chunks (identifier columns as text, the rest numeric)."""
    lines, _ = read_meta(path)
    header = pd.read_csv(path, sep="\t", skiprows=len(lines), nrows=0,
                         compression="gzip" if path.endswith(".gz") else None).columns.tolist()
    cols = [c for c in header if c in set(usecols)]
    dtype = {c: str for c in ("STRATUM", "CHR", "ID", "REF", "ALT") if c in cols}
    for ch in pd.read_csv(path, sep="\t", skiprows=len(lines), usecols=cols, dtype=dtype, chunksize=CHUNK,
                          na_values=["NA", "NaN", "nan", ""], keep_default_na=False,
                          compression="gzip" if path.endswith(".gz") else None):
        for c in ch.columns:
            if c not in dtype:
                ch[c] = pd.to_numeric(ch[c], errors="raise").astype("float64")
        yield ch


def header_cols(path):
    lines, _ = read_meta(path)
    return pd.read_csv(path, sep="\t", skiprows=len(lines), nrows=0,
                       compression="gzip" if path.endswith(".gz") else None).columns.tolist()


def stratum_files(args):
    strata = [s for s in args.strata.split(",") if s]
    if not strata:
        raise InputError("--strata is empty")
    files = {}
    for s in strata:
        f = os.path.join(args.gwas_dir, args.pattern.replace("{stratum}", s))
        if not os.path.exists(f):
            raise InputError(f"stratum {s}: {f} does not exist")
        missing = [c for c in NEED_COLS if c not in header_cols(f)]
        if missing:
            raise InputError(f"stratum {s}: {f} lacks column(s) {', '.join(missing)}")
        files[s] = f
    return strata, files


def check_unique(ids, where):
    """InputError when a variant ID appears more than once (in one stratum's table, or one window's slice of it)."""
    ids = pd.Series(ids)
    dup = ids[ids.duplicated(keep=False)]
    if len(dup):
        v = dup.iloc[0]
        raise InputError(f"{where}: {dup.nunique()} variant ID(s) appear more than once, e.g. {v} x{int((ids == v).sum())}: "
                         "which row is the estimate cannot be chosen (deduplicate the table upstream)")


def trait_model(files):
    models = {}
    for s, f in files.items():
        _, meta = read_meta(f)
        m = meta.get("model")
        if not m:
            raise InputError(f"{f}: no '## model=' line (written by the adapter on every table)")
        models[s] = m
    if len(set(models.values())) != 1:
        raise InputError("the strata disagree on the model: " + ", ".join(f"{s}={m}" for s, m in models.items()))
    return next(iter(models.values()))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait", required=True)
    ap.add_argument("--strata", required=True, help="comma-separated strata to use")
    ap.add_argument("--gwas_dir", required=True, help="directory with <stratum>.sumstats.gz")
    ap.add_argument("--pattern", default="{stratum}.sumstats.gz")
    ap.add_argument("--meta", required=True, help="the pooled table (IVW fixed effect), or 'compute'")
    ap.add_argument("--hit_p", type=float, default=5e-6)
    ap.add_argument("--maf", type=float, default=0.01)
    ap.add_argument("--window_mb", type=float, default=3.0)
    ap.add_argument("--step_mb", type=float, default=1.0)
    ap.add_argument("--exclude", default=DEFAULT_EXCLUDE, help="long-range-LD regions chr:start-end,...; 'none'")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--qc_tag", default=None, help="tag of the QC verdict file (default: trait)")
    ap.add_argument("--min_strata", type=int, default=2, help="fewer strata: not fine-mapped (INFO, empty tables, exit 0)")
    args = ap.parse_args(argv)
    given = [s for s in args.strata.split(",") if s]
    if len(given) < args.min_strata:
        why = (f"{len(given)} stratum(s) ({','.join(given) or 'none'}) after the plan's floors, fewer than {args.min_strata}: "
               "multi-ancestry fine-mapping needs two or more (bin/multisusie_inputs.R: excluded.tsv)")
        head = [f"## trait={args.trait}", f"## strata={','.join(given)}", f"## not_fine_mapped={why}",
                "## counts=hits 0; windows 0"]
        os.makedirs(os.path.join(args.out_dir, "windows"), exist_ok=True)
        wcols = ["WINDOW_ID", "CHR", "START", "END", "CENTRAL_START", "CENTRAL_END", "N_HITS", "LEAD_ID", "LEAD_P",
                 "LEAD_SOURCE", "HIT_IDS", "REASON"]
        write_table(pd.DataFrame(columns=wcols), os.path.join(args.out_dir, "windows.tsv"), head)
        write_table(pd.DataFrame(columns=["ID", "CHR", "POS", "P_MIN", "SOURCE", "STATUS", "WINDOW_ID"]),
                    os.path.join(args.out_dir, "hits.tsv"), head)
        print(f"MultiSuSiE windows {args.trait}: NOT FINE-MAPPED: {why}")
        qc_assert("multisusie_windows", "INFO", 0, f"{args.trait}: not fine-mapped: {why}", tag=args.qc_tag or args.trait)
        return 0

    if not (0 < args.hit_p < 1) or not (0 <= args.maf < 0.5):
        raise InputError(f"--hit_p {args.hit_p} must be in (0, 1) and --maf {args.maf} in [0, 0.5)")
    grid = WindowGrid(round(args.window_mb * 1e6), round(args.step_mb * 1e6))
    regions = parse_regions(args.exclude)
    strata, files = stratum_files(args)
    model = trait_model(files)
    floor = model in ("survival", "binary")
    print(f"MultiSuSiE windows {args.trait}: strata {','.join(strata)}; model {model}; hit P < {args.hit_p:g}, "
          f"MAF > {args.maf:g}; windows {grid.width} bp every {grid.step} bp; exclusions {args.exclude}")

    # --- 1. the meta-analysis's candidates (P < hit_p), from the pooled file or computed here --------------------
    meta_rows = []
    if args.meta == "compute":
        meta_src = "computed here: IVW fixed effect of BETA_TOTAL with SE_P_TOTAL (SE_TOTAL where NA), two or more strata"
        parts = []
        for s in strata:
            n0 = len(parts)
            cols = header_cols(files[s])
            use = ["ID", "CHR", "POS", "BETA_TOTAL", "SE_TOTAL"] + [c for c in ("SE_P_TOTAL", "TESTABLE_TOTAL") if c in cols]
            for ch in iter_chunks(files[s], use):
                se = ch["SE_P_TOTAL"].where(ch["SE_P_TOTAL"].notna(), ch["SE_TOTAL"]) if "SE_P_TOTAL" in ch else ch["SE_TOTAL"]
                ok = ch["BETA_TOTAL"].notna() & se.notna() & (se > 0)
                t = ch.loc[ok, ["ID", "CHR", "POS"]].copy()
                w = 1.0 / se[ok] ** 2
                t["W"] = w.values
                t["WB"] = (w * ch.loc[ok, "BETA_TOTAL"]).values
                t["T"] = (ch.loc[ok, "TESTABLE_TOTAL"].values == 1) if "TESTABLE_TOTAL" in ch else True
                parts.append(t)
            if len(parts) > n0:          # a stratum counted twice for one variant would weigh twice in the pooling
                check_unique(pd.concat([x["ID"] for x in parts[n0:]], ignore_index=True), f"stratum {s} ({files[s]})")
        if parts:
            allr = pd.concat(parts, ignore_index=True)
            g = allr.groupby("ID", sort=False).agg(CHR=("CHR", "first"), POS=("POS", "first"), K=("W", "size"),
                                                   SW=("W", "sum"), SWB=("WB", "sum"), T=("T", "all"))
            g = g[g["K"] >= 2]
            from scipy.stats import norm
            z = (g["SWB"] / g["SW"]) * np.sqrt(g["SW"])
            g["P"] = 2 * norm.sf(np.abs(z))
            g = g[g["P"] < args.hit_p]
            meta_rows = pd.DataFrame({"ID": g.index, "CHR": g["CHR"].values, "POS": g["POS"].values,
                                      "P": g["P"].values, "TESTABLE": g["T"].astype(float).values})
        else:
            meta_rows = pd.DataFrame(columns=["ID", "CHR", "POS", "P", "TESTABLE"])
    else:
        _, mmeta = read_meta(args.meta)
        method = mmeta.get("method", "")
        if not method.startswith("IVW fixed effect") or "random" in method:
            raise InputError(f"{args.meta}: '## method={method}' is not the IVW fixed effect the hit rule uses "
                             "(rerun the pooling with --method fixed, or give --meta compute)")
        mcols = header_cols(args.meta)
        for c in ("ID", "CHR", "POS", "P_TOTAL"):
            if c not in mcols:
                raise InputError(f"{args.meta} lacks column {c}")
        if floor and "TESTABLE_TOTAL" not in mcols:
            raise InputError(f"{args.meta} has no TESTABLE_TOTAL: a {model} trait's hits need the validity flag")
        meta_src = f"{args.meta} ({method.split(';')[0]})"
        keep = []
        for ch in iter_chunks(args.meta, ["ID", "CHR", "POS", "P_TOTAL", "TESTABLE_TOTAL"]):
            ch = ch[ch["P_TOTAL"] < args.hit_p]
            if len(ch):
                keep.append(pd.DataFrame({"ID": ch["ID"], "CHR": ch["CHR"], "POS": ch["POS"], "P": ch["P_TOTAL"],
                                          "TESTABLE": ch["TESTABLE_TOTAL"] if "TESTABLE_TOTAL" in ch else np.nan}))
        meta_rows = pd.concat(keep, ignore_index=True) if keep else pd.DataFrame(columns=["ID", "CHR", "POS", "P", "TESTABLE"])
    meta_ids = set(meta_rows["ID"])

    # --- 2. per stratum: its own candidates, and the MAF of the meta candidates --------------------------------
    cand = []                      # ID CHR POS P SOURCE TESTABLE (one row per route)
    maf_ok_meta = set()
    for s in strata:
        cols = header_cols(files[s])
        if floor and "TESTABLE_TOTAL" not in cols:
            raise InputError(f"{files[s]} has no TESTABLE_TOTAL: a {model} trait's hits need the validity flag")
        for ch in iter_chunks(files[s], ["ID", "CHR", "POS", "EAF", "P_TOTAL", "TESTABLE_TOTAL"]):
            maf_hi = maf_of(ch["EAF"].values) > args.maf
            if meta_ids:
                maf_ok_meta.update(ch.loc[maf_hi & ch["ID"].isin(meta_ids).values, "ID"])
            sel = maf_hi & (ch["P_TOTAL"].values < args.hit_p)
            if sel.any():
                t = ch.loc[sel, ["ID", "CHR", "POS", "P_TOTAL"]].rename(columns={"P_TOTAL": "P"})
                t["SOURCE"] = s
                t["TESTABLE"] = ch.loc[sel, "TESTABLE_TOTAL"].values if "TESTABLE_TOTAL" in ch else np.nan
                cand.append(t)
    if len(meta_rows):
        m = meta_rows[meta_rows["ID"].isin(maf_ok_meta)].copy()
        m["SOURCE"] = "meta"
        cand.append(m[["ID", "CHR", "POS", "P", "SOURCE", "TESTABLE"]])
    cand = pd.concat(cand, ignore_index=True) if cand else pd.DataFrame(columns=["ID", "CHR", "POS", "P", "SOURCE", "TESTABLE"])
    cand["POS"] = cand["POS"].astype(np.int64)
    cand["OK"] = (cand["TESTABLE"].values == 1) if floor else True

    # one row per variant: the routes that count, and the ones left out as untestable
    rows = []
    for vid, g in cand.groupby("ID", sort=False):
        okg = g[g["OK"]]
        if len(okg):
            rows.append((vid, g["CHR"].iloc[0], int(g["POS"].iloc[0]), float(okg["P"].min()),
                         ";".join(okg["SOURCE"]), "hit"))
        else:
            rows.append((vid, g["CHR"].iloc[0], int(g["POS"].iloc[0]), float(g["P"].min()),
                         ";".join(g["SOURCE"]), "untestable"))
    hits = pd.DataFrame(rows, columns=["ID", "CHR", "POS", "P_MIN", "SOURCE", "STATUS"])
    if len(hits):
        excl = in_regions(hits["CHR"], hits["POS"], regions) & (hits["STATUS"] == "hit").values
        hits.loc[excl, "STATUS"] = "excluded_long_range_ld"
    n_hit = int((hits["STATUS"] == "hit").sum())
    n_untestable = int((hits["STATUS"] == "untestable").sum())
    n_excl = int((hits["STATUS"] == "excluded_long_range_ld").sum())
    excl_by = []                 # per region: how many hits it took out (the MHC labelled)
    if n_excl:
        ex = hits[hits["STATUS"] == "excluded_long_range_ld"]
        for r in regions:
            k = int(in_regions(ex["CHR"], ex["POS"], [r]).sum())
            if k:
                excl_by.append(f"{region_label(r)} {k}")
    excl_txt = f"{n_excl}" + (f" ({'; '.join(excl_by)})" if excl_by else "")
    mhc_note = ("; hits in the MHC are NOT fine-mapped by default (docs/methods/MULTISUSIE.md section 6 gives the override)"
                if any("(MHC)" in x for x in excl_by) else "")

    # --- 3. windows --------------------------------------------------------------------------------------------
    use = hits[hits["STATUS"] == "hit"].copy()
    use["CK"] = [chrom_key(c) for c in use["CHR"]]
    use["K"] = grid.index_of(use["POS"].values) if len(use) else np.array([], dtype=np.int64)
    hits["WINDOW_ID"] = "NA"
    wins = []
    for (ck, k), g in use.groupby(["CK", "K"], sort=True):
        start, end, cstart, cend = grid.bounds(int(k))
        wid = f"chr{ck}_{start}_{end}"
        lead = g.sort_values("P_MIN").iloc[0]
        reason = (f"{len(g)} hit(s) in the central {cstart}-{cend}; lead {lead['ID']} P={lead['P_MIN']:.3g} ({lead['SOURCE']})"
                  + (" (the first window of the chromosome: its first Mb is central too)" if k == 0 else ""))
        wins.append({"WINDOW_ID": wid, "CHR": g["CHR"].iloc[0], "CK": ck, "START": start, "END": end,
                     "CENTRAL_START": cstart, "CENTRAL_END": cend, "N_HITS": len(g), "LEAD_ID": lead["ID"],
                     "LEAD_P": lead["P_MIN"], "LEAD_SOURCE": lead["SOURCE"],
                     "HIT_IDS": ",".join(g.sort_values("POS")["ID"]), "REASON": reason})
        hits.loc[hits["ID"].isin(g["ID"]), "WINDOW_ID"] = wid
    wins = sorted(wins, key=lambda w: (int(w["CK"]) if w["CK"].isdigit() else 99, w["START"]))

    # --- 4. per window and stratum: the rows inside the window ----------------------------------------------------
    os.makedirs(os.path.join(args.out_dir, "windows"), exist_ok=True)
    by_chr = {}
    for w in wins:
        by_chr.setdefault(w["CK"], []).append(w)
    for s in strata:
        slices = {w["WINDOW_ID"]: [] for w in wins}
        if wins:
            cols = header_cols(files[s])
            for ch in iter_chunks(files[s], [c for c in SLICE_COLS if c in cols]):
                ck = np.array([chrom_key(c) for c in ch["CHR"]])
                pos = ch["POS"].values
                for c, ws in by_chr.items():
                    on = ck == c
                    if not on.any():
                        continue
                    for w in ws:
                        sel = on & (pos >= w["START"]) & (pos <= w["END"])
                        if sel.any():
                            slices[w["WINDOW_ID"]].append(ch.loc[sel])
        lines, _ = read_meta(files[s])
        for w in wins:
            d = os.path.join(args.out_dir, "windows", w["WINDOW_ID"])
            os.makedirs(d, exist_ok=True)
            df = pd.concat(slices[w["WINDOW_ID"]], ignore_index=True) if slices[w["WINDOW_ID"]] else \
                pd.DataFrame(columns=[c for c in SLICE_COLS if c in header_cols(files[s])])
            check_unique(df["ID"] if "ID" in df else [], f"stratum {s} ({files[s]}), window {w['WINDOW_ID']}")
            if "POS" in df and len(df):
                df["POS"] = df["POS"].astype(np.int64)
                df = df.sort_values("POS", kind="stable")
            w["ROWS_" + s] = len(df)
            write_table(df, os.path.join(d, f"{s}.sumstats.tsv.gz"),
                        list(lines) + [f"## multisusie_window={w['WINDOW_ID']} ({w['CHR']}:{w['START']}-{w['END']}; "
                                       f"rows of {os.path.basename(files[s])} inside it)",
                                       f"## multisusie_source={os.path.abspath(files[s])}"], float_format="%.10g")

    # --- 5. tables and the verdict -------------------------------------------------------------------------------
    rule = (f"hit: P_TOTAL < {args.hit_p:g} in a stratum with MAF > {args.maf:g} there, or P_TOTAL < {args.hit_p:g} in the "
            f"fixed-effect meta-analysis with MAF > {args.maf:g} in at least one stratum (Rossen et al. 2026)")
    floor_txt = (f"applied ({model}): a P counts only through a test with TESTABLE_TOTAL = 1; {n_untestable} variant(s) "
                 "met a P rule only through an untestable test and were left out (hits.tsv STATUS untestable)") if floor \
        else f"not applied ({model} trait)"
    meta_lines = [f"## trait={args.trait}", f"## model={model}", f"## strata={','.join(strata)}", f"## rule={rule}",
                  f"## meta={meta_src}", f"## validity_floor={floor_txt}",
                  f"## windows={grid.width} bp starting every {grid.step} bp from 1; chosen when the central {grid.step} bp "
                  f"({grid.flank} bp in from each end) holds a hit; the first window of a chromosome also takes its first "
                  f"{grid.flank} bp",
                  f"## exclude={args.exclude} (hits inside are not used; windows are not cut)",
                  f"## counts=hits {n_hit}; excluded in long-range LD {excl_txt}{mhc_note}; left out as untestable "
                  f"{n_untestable}; windows {len(wins)}"]
    os.makedirs(args.out_dir, exist_ok=True)
    wcols = ["WINDOW_ID", "CHR", "START", "END", "CENTRAL_START", "CENTRAL_END", "N_HITS", "LEAD_ID", "LEAD_P",
             "LEAD_SOURCE", "HIT_IDS", "REASON"] + [f"ROWS_{s}" for s in strata]
    write_table(pd.DataFrame(wins, columns=wcols), os.path.join(args.out_dir, "windows.tsv"), meta_lines)
    hcols = ["ID", "CHR", "POS", "P_MIN", "SOURCE", "STATUS", "WINDOW_ID"]
    write_table(hits.sort_values(["STATUS", "P_MIN"])[hcols] if len(hits) else pd.DataFrame(columns=hcols),
                os.path.join(args.out_dir, "hits.tsv"), meta_lines)
    print(f"MultiSuSiE windows {args.trait}: {n_hit} hit(s), {excl_txt} in long-range LD{mhc_note}, {n_untestable} left out as untestable "
          f"({'validity floor' if floor else 'no floor: ' + model}); {len(wins)} window(s): {os.path.join(args.out_dir, 'windows.tsv')}")
    qc_assert("multisusie_windows", "PASS" if len(wins) else "INFO", len(wins),
              f"{args.trait}: {len(wins)} window(s) from {n_hit} hit(s); {excl_txt} hit(s) in long-range LD not used{mhc_note}; "
              f"{n_untestable} left out as untestable; meta {meta_src}", tag=args.qc_tag or args.trait)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except InputError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(2)
