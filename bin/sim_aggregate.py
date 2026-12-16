#!/usr/bin/env python3
"""
sim_aggregate.py - combine <scenario>.metrics.tsv files from sim_evaluate_methods.py into
one long table, a wide comparison table per metric, and a Markdown report.

    bin/sim_aggregate.py --results results/simulations --out results/simulations/summary \
        [--scenarios sim/scenarios.tsv] [--alpha 1e-5]

Outputs
    <out>.long.tsv        every replicate value (scenario, replicate, handling, method, metric, value)
    <out>.summary.tsv     mean, Monte-Carlo SE and replicate count per scenario/handling/method/metric
    <out>.power.tsv       wide: rows = scenario x handling, columns = method  (power at --alpha)
    <out>.t1e.tsv         wide: type-I error at --t1e-alpha
    <out>.lambda.tsv      wide: genomic inflation
    <out>.report.md       human-readable tables with scenario descriptions and verdicts
    <out>.plots/*.png     bar charts per scenario group, if matplotlib is installed
"""
import argparse
import glob
import math
import os
import sys
from collections import defaultdict

import numpy as np

METHOD_ORDER = ["std", "std_la", "tractor", "acat", "strat_std_fe", "strat_std_re", "strat_tractor"]
HANDLING_ORDER = ["ignore", "prune", "mixed"]


def read_long(results_dir):
    rows = []
    for f in sorted(glob.glob(os.path.join(results_dir, "*.metrics.tsv"))):
        with open(f) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                t = line.rstrip("\n").split("\t")
                if len(t) != len(hdr):
                    continue
                d = dict(zip(hdr, t))
                try:
                    v = float(d["value"])
                except ValueError:
                    v = float("nan")
                rows.append((d["scenario_id"], int(d["replicate"]), d["handling"], d["method"], d["metric"], v))
    return rows


def read_scenarios(path):
    info = {}
    if path and os.path.exists(path):
        with open(path) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                t = line.rstrip("\n").split("\t")
                if len(t) >= 3:
                    info[t[0]] = dict(zip(hdr, t))
    return info


def summarize(rows):
    agg = defaultdict(list)
    for sc, rep, h, m, metric, v in rows:
        if math.isfinite(v):
            agg[(sc, h, m, metric)].append(v)
    out = {}
    for key, vals in agg.items():
        v = np.array(vals)
        out[key] = (v.mean(), v.std(ddof=1) / math.sqrt(len(v)) if len(v) > 1 else float("nan"), len(v))
    return out


def wide(summary, metric, scenarios, methods, handlings):
    lines = ["scenario_id\thandling\t" + "\t".join(methods)]
    for sc in scenarios:
        for h in handlings:
            vals = []
            for m in methods:
                s = summary.get((sc, h, m, metric))
                vals.append(f"{s[0]:.3f}" if s else "")
            if any(vals):
                lines.append(f"{sc}\t{h}\t" + "\t".join(vals))
    return lines


def fmt(summary, sc, h, m, metric, digits=3):
    s = summary.get((sc, h, m, metric))
    if not s:
        return "–"
    se = f" ±{s[1]:.{digits}f}" if math.isfinite(s[1]) else ""
    return f"{s[0]:.{digits}f}{se}"


def verdict(summary, sc, h, alpha):
    """Short text: best method by power, calibration flags."""
    best, bestv = None, -1
    flags = []
    for m in METHOD_ORDER:
        p = summary.get((sc, h, m, f"power_{alpha:g}"))
        if p and p[0] > bestv:
            best, bestv = m, p[0]
        lam = summary.get((sc, h, m, "lambda_gc"))
        if lam and lam[0] > 1.10:
            flags.append(f"{m} inflated (λ={lam[0]:.2f})")
        t = summary.get((sc, h, m, "t1e_0.001"))
        if t and t[0] > 0.002:
            flags.append(f"{m} T1E@1e-3={t[0]:.4f}")
    txt = f"best power: {best} ({bestv:.2f})" if best and bestv > 0 else "no power (null or underpowered)"
    if flags:
        txt += "; " + "; ".join(flags)
    return txt


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--scenarios", default=None)
    ap.add_argument("--alpha", type=float, default=1e-5, help="power threshold reported in the wide tables")
    ap.add_argument("--t1e-alpha", type=float, default=1e-3)
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()

    rows = read_long(args.results)
    if not rows:
        sys.exit(f"no *.metrics.tsv under {args.results}")
    info = read_scenarios(args.scenarios)
    summary = summarize(rows)
    scenarios = list(dict.fromkeys(r[0] for r in rows))
    if info:
        scenarios.sort(key=lambda s: list(info).index(s) if s in info else 1e9)
    handlings = [h for h in HANDLING_ORDER if any(r[2] == h for r in rows)]
    methods = [m for m in METHOD_ORDER if any(r[3] == m for r in rows)]
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)

    with open(f"{args.out}.long.tsv", "w") as fh:
        fh.write("scenario_id\treplicate\thandling\tmethod\tmetric\tvalue\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(f"{args.out}.summary.tsv", "w") as fh:
        fh.write("scenario_id\thandling\tmethod\tmetric\tmean\tmc_se\tn_rep\n")
        for (sc, h, m, metric), (mean, se, n) in sorted(summary.items()):
            fh.write(f"{sc}\t{h}\t{m}\t{metric}\t{mean:.6g}\t{se:.3g}\t{n}\n")
    for metric, name in ((f"power_{args.alpha:g}", "power"), (f"t1e_{args.t1e_alpha:g}", "t1e"), ("lambda_gc", "lambda")):
        with open(f"{args.out}.{name}.tsv", "w") as fh:
            fh.write("\n".join(wide(summary, metric, scenarios, methods, handlings)) + "\n")

    # Markdown report
    md = ["# Simulation summary", "",
          f"Power at α = {args.alpha:g}; type-I error at α = {args.t1e_alpha:g}; λ = genomic inflation on the "
          "unlinked null chromosome. Values are mean ± Monte-Carlo SE over replicates.", ""]
    groups = defaultdict(list)
    for sc in scenarios:
        groups[info.get(sc, {}).get("group", "ungrouped")].append(sc)
    for g, scs in groups.items():
        md += [f"## {g}", ""]
        for sc in scs:
            d = info.get(sc, {})
            n_rep = max((s[2] for k, s in summary.items() if k[0] == sc), default=0)
            md += [f"### {sc}", "", f"{d.get('description', '')}  ", f"`{d.get('args', '')}`  ", f"replicates: {n_rep}", ""]
            md += ["| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |",
                   "|---|---|---|---|---|---|---|"]
            for h in handlings:
                for m in methods:
                    if (sc, h, m, "lambda_gc") not in summary:
                        continue
                    md.append(f"| {h} | {m} | {fmt(summary, sc, h, m, f'power_{args.alpha:g}')} | "
                              f"{fmt(summary, sc, h, m, f't1e_{args.t1e_alpha:g}', 4)} | {fmt(summary, sc, h, m, 'lambda_gc')} | "
                              f"{fmt(summary, sc, h, m, 'het_detect_0.05')} | {fmt(summary, sc, h, m, 'het_false_0.05')} |")
            md.append("")
            for h in handlings:
                md.append(f"- **{h}**: {verdict(summary, sc, h, args.alpha)}")
            # effect recovery
            anc = sorted({k[3].split("beta_rmse_")[1] for k in summary if k[0] == sc and k[3].startswith("beta_rmse_")})
            if anc:
                md += ["", "Per-ancestry effect recovery (Tractor, mixed-model handling where available):", "",
                       "| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |", "|---|---|---|---|---|"]
                hh = "mixed" if (sc, "mixed", "tractor", "lambda_gc") in summary else handlings[0]
                for a in anc:
                    md.append(f"| {a} | {fmt(summary, sc, hh, 'tractor', f'beta_bias_{a}')} | "
                              f"{fmt(summary, sc, hh, 'tractor', f'beta_rmse_{a}')} | "
                              f"{fmt(summary, sc, hh, 'tractor', f'ci95_coverage_{a}', 2)} | "
                              f"{fmt(summary, sc, hh, 'tractor', f'anc_power_1e-05_{a}')} |")
            md.append("")
    with open(f"{args.out}.report.md", "w") as fh:
        fh.write("\n".join(md))

    if not args.no_plots:
        try:
            plots(summary, scenarios, methods, handlings, info, args)
        except ImportError:
            print("matplotlib not installed; plots skipped")
    print(f"wrote {args.out}.report.md ({len(scenarios)} scenarios, {len(rows)} rows)")


def plots(summary, scenarios, methods, handlings, info, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pdir = f"{args.out}.plots"
    os.makedirs(pdir, exist_ok=True)
    groups = defaultdict(list)
    for sc in scenarios:
        groups[info.get(sc, {}).get("group", "ungrouped")].append(sc)
    for g, scs in groups.items():
        for metric, ylabel in ((f"power_{args.alpha:g}", f"power at {args.alpha:g}"), ("lambda_gc", "λ (null chromosome)")):
            fig, axes = plt.subplots(1, len(handlings), figsize=(5 * len(handlings), 3.8), sharey=True, squeeze=False)
            for ax, h in zip(axes[0], handlings):
                x = np.arange(len(scs)); w = 0.8 / max(1, len(methods))
                for i, m in enumerate(methods):
                    vals = [summary.get((sc, h, m, metric), (np.nan,))[0] for sc in scs]
                    errs = [summary.get((sc, h, m, metric), (0, 0))[1] for sc in scs]
                    ax.bar(x + i * w, vals, w, yerr=[0 if not math.isfinite(e) else e for e in errs], label=m)
                ax.set_xticks(x + 0.4 - w / 2); ax.set_xticklabels(scs, rotation=35, ha="right", fontsize=8)
                ax.set_title(h); ax.set_ylabel(ylabel)
                if metric == "lambda_gc":
                    ax.axhline(1.0, color="k", lw=0.8, ls="--")
            axes[0][-1].legend(fontsize=7)
            fig.suptitle(f"{g}: {ylabel}")
            fig.tight_layout()
            fig.savefig(os.path.join(pdir, f"{g}_{metric}.png"), dpi=130)
            plt.close(fig)


if __name__ == "__main__":
    main()
