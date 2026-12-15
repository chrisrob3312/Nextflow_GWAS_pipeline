#!/usr/bin/env python3
"""
multisusie_merge.py: one MultiSuSiE result per trait from its windows (docs/methods/MULTISUSIE.md, "Outputs")

    multisusie_merge.py --trait os --windows results/multisusie/os/windows.tsv --out_dir results/multisusie/os

The windows overlap (3 Mb every 1 Mb), so a variant can be fine-mapped in up to three windows. Its PIP is the
paper's: the PIP from the window whose central 1 Mb holds it (PIP_RULE central); when no fine-mapped window has it
in its central part, the smallest of its PIPs (PIP_RULE min_of_<k>). The posterior means, SDs, censoring and
credible-set membership come from the same window (PIP_WINDOW).
A credible set is listed with CS_STATUS:
  central   its lead variant is in the central 1 Mb of its window: the set this trait reports
  edge_dup  its lead is outside its window's central part and inside the central part of another fine-mapped window,
            which reports that signal (listed, not counted)
  edge      its lead is outside its window's central part and no fine-mapped window has it centrally (counted, flagged:
            fine-mapped off-centre)
Every window of windows.tsv must have its pip.tsv and credible_sets.tsv (bin/run_multisusie.py), else the merge
stops naming the missing ones. Each window's results must come from THIS windows.tsv (its '## input_sha256=' names
the sha256 of the windows.tsv it was fitted from) and all windows must share one '## settings=' line: a window fitted
from an earlier plan, or with other settings, stops the merge (multisusie_merge FAIL, exit 2) naming it, rather than
being merged as current. A window that did not converge is carried with CONVERGED false in both outputs, and counted
in the header (its verdict, multisusie_converged FAIL, was filed by its task). A window fitted on fewer than two
strata ('## n_strata_fitted=') is a single-stratum SuSiE fit, not a multi-ancestry one: counted and named in the
header; the verdict is INFO when some windows are, FAIL when every window is.

Writes, in --out_dir: pip.tsv.gz (one row per variant) and credible_sets.tsv, each with '##' lines (the rule, the
settings and method line of the windows, the counts), and the QC verdict multisusie_merge.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multisusie_common import InputError, chrom_key, qc_assert, read_table, sha256, write_table   # noqa: E402


def sha_fields(text):
    """'## input_sha256=windows <sha>; inputs <sha>; ...' as a dict."""
    out = {}
    for part in (text or "").split("; "):
        k, _, v = part.strip().partition(" ")
        if k and v:
            out[k] = v.strip()
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--windows_dir", default=None, help="[default: <dir of --windows>/windows]")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--qc_tag", default=None)
    args = ap.parse_args(argv)
    wdir = args.windows_dir or os.path.join(os.path.dirname(os.path.abspath(args.windows)), "windows")
    _, wmeta, wins = read_table(args.windows, required=["WINDOW_ID", "CHR", "CENTRAL_START", "CENTRAL_END"])
    os.makedirs(args.out_dir, exist_ok=True)
    rule = ("PIP from the window whose central part holds the variant (central); else the smallest of its PIPs over the "
            "fine-mapped windows (min_of_<k>) (Rossen et al. 2026)")
    if len(wins) == 0:
        head = [f"## trait={args.trait}", f"## rule={rule}", "## windows=0 (no hit: nothing fine-mapped)"]
        write_table(pd.DataFrame(columns=["ID", "CHR", "POS", "REF", "ALT", "PIP", "PIP_RULE", "PIP_WINDOW", "CS_ID", "CONVERGED"]),
                    os.path.join(args.out_dir, "pip.tsv.gz"), head)
        write_table(pd.DataFrame(columns=["CS_ID", "CS_STATUS"]), os.path.join(args.out_dir, "credible_sets.tsv"), head)
        qc_assert("multisusie_merge", "INFO", 0, f"{args.trait}: no window (no hit)", tag=args.qc_tag or args.trait)
        qc_assert("multisusie_converged", "INFO", 0, f"{args.trait}: no window to converge", tag=f"{args.qc_tag or args.trait}.none")
        return 0

    tag = args.qc_tag or args.trait
    want_sha = sha256(args.windows)
    missing, pips, sets, settings, method, nonconv = [], [], [], None, None, []
    stale, settings_of, single = [], {}, []
    for wid in wins["WINDOW_ID"]:
        fp, fc = os.path.join(wdir, wid, "pip.tsv"), os.path.join(wdir, wid, "credible_sets.tsv")
        if not (os.path.exists(fp) and os.path.exists(fc)):
            missing.append(wid)
            continue
        _, m, p = read_table(fp)
        _, _, c = read_table(fc)
        got = sha_fields(m.get("input_sha256")).get("windows")
        if got != want_sha:
            stale.append(f"{wid} (fitted from windows.tsv {got[:12] if got else 'not recorded'})")
        settings_of.setdefault(m.get("settings", "not recorded"), []).append(wid)
        nfit = m.get("n_strata_fitted")
        if nfit is None or not str(nfit).isdigit():
            stale.append(f"{wid} (no '## n_strata_fitted=': an older run_multisusie.py)")
        elif int(nfit) < 2:
            single.append(f"{wid} ({m.get('strata_fitted', '?')})")
        conv = m.get("converged", "missing")
        if conv != "true":
            nonconv.append(wid)
        p["CONVERGED"] = conv
        c["CONVERGED"] = conv
        pips.append(p)
        sets.append(c)
        settings = settings or m.get("settings")
        method = method or m.get("method")
    if missing:
        qc_assert("multisusie_merge", "FAIL", len(missing), f"{args.trait}: {len(missing)} window(s) without results: "
                  f"{', '.join(missing[:10])}", tag=args.qc_tag or args.trait)
        raise InputError(f"{len(missing)} of {len(wins)} window(s) have no pip.tsv / credible_sets.tsv in {wdir}: "
                         f"{', '.join(missing[:10])}{' ...' if len(missing) > 10 else ''}")
    if stale:
        msg = (f"{len(stale)} window(s) not fitted from this windows.tsv (sha256 {want_sha[:12]}): "
               f"{', '.join(stale[:10])}{' ...' if len(stale) > 10 else ''}; refit them (the plan changed after they ran)")
        qc_assert("multisusie_merge", "FAIL", len(stale), f"{args.trait}: {msg}", tag=tag)
        raise InputError(msg)
    if len(settings_of) > 1:
        parts = [f"{len(w)} window(s) e.g. {', '.join(w[:3])}: {k}" for k, w in settings_of.items()]
        msg = f"the windows were fitted with {len(settings_of)} different settings; refit them with one: " + " | ".join(parts[:10])
        qc_assert("multisusie_merge", "FAIL", len(settings_of), f"{args.trait}: {msg}", tag=tag)
        raise InputError(msg)

    allp = pd.concat(pips, ignore_index=True)
    allp["IN_CENTRAL"] = allp["IN_CENTRAL"].astype(int)
    out = []
    for vid, g in allp.groupby("ID", sort=False):
        cen = g[g["IN_CENTRAL"] == 1]
        if len(cen) > 1:
            raise InputError(f"{vid} is in the central part of {len(cen)} windows ({', '.join(cen['WINDOW_ID'])}): "
                             "the windows overlap in their centres, which the window rule never makes")
        if len(cen) == 1:
            r = cen.iloc[0].copy()
            r["PIP_RULE"] = "central"
        else:
            r = g.loc[g["PIP"].idxmin()].copy()
            r["PIP_RULE"] = f"min_of_{len(g)}"
        r["PIP_WINDOW"] = r["WINDOW_ID"]
        r["N_WINDOWS"] = len(g)
        out.append(r)
    res = pd.DataFrame(out)
    res["CKN"] = [int(chrom_key(c)) if chrom_key(c).isdigit() else 99 for c in res["CHR"]]
    res = res.sort_values(["CKN", "POS"], kind="stable").drop(columns=["CKN", "WINDOW_ID", "IN_CENTRAL"])
    first = ["ID", "CHR", "POS", "REF", "ALT", "PIP", "PIP_RULE", "PIP_WINDOW", "N_WINDOWS", "CS_ID", "CONVERGED"]
    res = res[first + [c for c in res.columns if c not in first]]
    res["POS"] = res["POS"].astype(np.int64)

    cs = pd.concat(sets, ignore_index=True) if sets else pd.DataFrame()
    if len(cs):
        cen = {r["WINDOW_ID"]: (chrom_key(r["CHR"]), int(r["CENTRAL_START"]), int(r["CENTRAL_END"])) for _, r in wins.iterrows()}
        pos_of = dict(zip(allp["ID"], allp["POS"]))
        status = []
        for _, r in cs.iterrows():
            c, p = chrom_key(r["LEAD_ID"].split(":")[0]), int(pos_of[r["LEAD_ID"]])
            own = cen[r["WINDOW_ID"]]
            if own[0] == c and own[1] <= p <= own[2]:
                status.append("central")
            elif any(v[0] == c and v[1] <= p <= v[2] for k, v in cen.items() if k != r["WINDOW_ID"]):
                status.append("edge_dup")
            else:
                status.append("edge")
        cs.insert(2, "CS_STATUS", status)
    n_rep = int((cs["CS_STATUS"] != "edge_dup").sum()) if len(cs) else 0
    n_low = int(((cs["PURITY_FLAG"] == "low") & (cs["CS_STATUS"] != "edge_dup")).sum()) if len(cs) else 0
    head = [f"## trait={args.trait}", f"## rule={rule}",
            "## credible_sets=CS_STATUS central (lead in its window's central part), edge (off-centre, no window has it "
            "centrally: counted, flagged), edge_dup (another window reports it centrally: listed, not counted)",
            f"## method={method}", f"## settings={settings}",
            f"## windows={len(wins)}; not converged {len(nonconv)}{': ' + ','.join(nonconv) if nonconv else ''}",
            f"## windows_sha256={want_sha} (every window was fitted from it)",
            f"## single_stratum_windows={len(single)}{': ' + ', '.join(single) if single else ''} (fitted on one stratum: "
            "SuSiE on that stratum, not multi-ancestry)",
            f"## counts=variants {len(res)}; PIP > 0.5: {int((res['PIP'] > 0.5).sum())}; PIP > 0.9: {int((res['PIP'] > 0.9).sum())}; "
            f"credible sets reported {n_rep} (purity < flag: {n_low})"]
    for k in ("strata", "model", "rule", "meta", "validity_floor", "exclude"):
        if k in wmeta:
            head.append(f"## windows_{k}={wmeta[k]}")
    write_table(res, os.path.join(args.out_dir, "pip.tsv.gz"), head)
    write_table(cs, os.path.join(args.out_dir, "credible_sets.tsv"), head)
    print(f"MultiSuSiE {args.trait}: {len(wins)} window(s), {len(res)} variant(s), {n_rep} credible set(s) reported "
          f"({n_low} low purity); not converged: {len(nonconv)}: {args.out_dir}/pip.tsv.gz, credible_sets.tsv")
    verdict = "FAIL" if len(single) == len(wins) else ("INFO" if single else "PASS")
    if single:
        print(f"WARNING: {args.trait}: {len(single)} of {len(wins)} window(s) fitted on a single stratum (not multi-ancestry): "
              f"{', '.join(single[:10])}{' ...' if len(single) > 10 else ''}", file=sys.stderr)
    qc_assert("multisusie_merge", verdict, len(wins), f"{args.trait}: {len(wins)} window(s) merged; {n_rep} credible set(s); "
              f"{len(nonconv)} window(s) not converged (multisusie_converged); {len(single)} fitted on a single stratum"
              f"{' (every window: no multi-ancestry fine-mapping)' if verdict == 'FAIL' else ''}", tag=tag)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except InputError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(2)
