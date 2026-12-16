#!/usr/bin/env python3
"""
plot_susie_tte.py: the figure of docs/methods/SUSIE_TTE_SIMULATION.md from the two tables sim_susie_tte.py writes.

    python3 tests/sim/plot_susie_tte.py --dir docs/methods/susie_tte

Reads <dir>/susie_tte_results.tsv and <dir>/susie_tte_pip_calibration.tsv, writes <dir>/susie_tte_fig.png.
One row per scenario, one marker per fine-mapping arm; four panels: power, credible-set coverage (95 % interval),
median credible-set size, and the share truly causal among variants with PIP > 0.9. Arms differ by colour AND marker
shape (three colours, first three slots of a colour-blind-checked palette: blue, orange, aqua).
"""

import argparse
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE, ORANGE, AQUA, INK, GREY = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
# arm: (label, colour, marker, filled, vertical offset within the scenario's row)
STYLE = {
    "single_A": ("SuSiE, group A alone", AQUA, "$A$", True, 0.30),
    "single_B": ("SuSiE, group B alone", AQUA, "$B$", True, 0.20),
    "single_C": ("SuSiE, group C alone", AQUA, "$C$", True, 0.10),
    "meta_ldN": ("meta-analysis then SuSiE, LD weighted by N", ORANGE, "s", False, 0.0),
    "meta_ldInfo": ("meta-analysis then SuSiE, LD weighted by information", ORANGE, "s", True, -0.10),
    "multi_events_est": ("MultiSuSiE, n = events, residual variance estimated", BLUE, "o", False, -0.20),
    "multi": ("MultiSuSiE, pipeline settings (n = N, residual variance 1)", BLUE, "o", True, -0.30),
}


def read(path):
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("##")), delimiter="\t"))


def num(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True)
    a = ap.parse_args(argv)
    res = read(os.path.join(a.dir, "susie_tte_results.tsv"))
    cal = {(r["scenario"], r["arm"]): r for r in read(os.path.join(a.dir, "susie_tte_pip_calibration.tsv")) if r["pip_bin"] == "0.9-1"}
    scen = list(dict.fromkeys(r["scenario"] for r in res))
    ylab = {}
    for r in res:
        ylab[r["scenario"]] = (f"{r['label']}\nN {int(r['N_A']):,} / {int(r['N_B']):,} / {int(r['N_C']):,}; "
                               f"events {r['events_A']} / {r['events_B']} / {r['events_C']}")
    reps = sorted({r["replicates"] for r in res})
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": GREY, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})
    fig, axes = plt.subplots(1, 4, figsize=(15, 1.25 * len(scen) + 2.6), sharey=True)
    panels = [("power_cs", "Power: share of causal variants\ninside a 95 % credible set", (-0.03, 1.03)),
              ("coverage", "Coverage: share of credible sets holding\na causal variant (target 0.95; bar = 95 % interval)", (0.5, 1.02)),
              ("cs_median_size", "Median number of variants\nin a credible set (smaller is better)", None),
              ("cal", "Variants with PIP > 0.9: share truly causal\n(marker) and their mean PIP (grey tick)", (0.5, 1.02))]
    for ax, (key, title, xlim) in zip(axes, panels):
        for r in res:
            label, col, mk, filled, dy = STYLE[r["arm"]]
            y = len(scen) - 1 - scen.index(r["scenario"]) + dy
            kw = dict(marker=mk, color=col, markersize=9 if mk[0] == "$" else 7, linestyle="none", markerfacecolor=col if filled else "white",
                      markeredgecolor=col, markeredgewidth=1.4 if mk != "$A$" and mk[0] != "$" else 0.6, zorder=3)
            if key == "cal":
                c = cal.get((r["scenario"], r["arm"]))
                if not c or num(c["variants"]) < 10:          # fewer than 10 such variants: not drawn
                    continue
                ax.plot([num(c["mean_pip"])] * 2, [y - 0.04, y + 0.04], color=GREY, lw=1.2, zorder=2)
                ax.plot(num(c["observed_share_causal"]), y, **kw)
                continue
            x = num(r[key])
            if x != x or (key in ("coverage", "cs_median_size") and num(r["credible_sets"]) < 10):
                continue                                       # fewer than 10 credible sets: not drawn
            if key == "coverage":
                ax.plot([num(r["coverage_lo"]), num(r["coverage_hi"])], [y, y], color=col, lw=1.2, alpha=0.6, zorder=2)
            ax.plot(x, y, **kw)
        if key == "coverage":
            ax.axvline(0.95, color=GREY, lw=1, ls="--", zorder=1)
        if xlim:
            ax.set_xlim(*xlim)
        else:
            ax.set_xscale("log")
            ax.set_xlim(0.8, 60)
            ax.set_xticks([1, 2, 5, 10, 20, 50])
            ax.set_xticklabels(["1", "2", "5", "10", "20", "50"])
        ax.set_xlabel(title)
        ax.grid(axis="x", color="#e5e5e5", lw=0.8, zorder=0)
        for k in range(len(scen) - 1):
            ax.axhline(k + 0.5, color="#e5e5e5", lw=0.8)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(range(len(scen)))
    axes[0].set_yticklabels([ylab[s] for s in reversed(scen)])
    axes[0].set_ylim(-0.5, len(scen) - 0.5)
    handles = [plt.Line2D([], [], marker=mk, color=col, linestyle="none", markersize=7, markerfacecolor=col if filled else "white",
                          markeredgecolor=col, label=label) for label, col, mk, filled, _ in STYLE.values()]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.suptitle("SIMULATED data: fine-mapping a time-to-event (Cox) GWAS locus in three ancestry groups, "
                 f"{' / '.join(reps)} replicates per scenario\n"
                 "A point is left out where an arm made fewer than 10 credible sets (or fewer than 10 variants with PIP > 0.9)",
                 fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0.11, 1, 0.93))
    out = os.path.join(a.dir, "susie_tte_fig.png")
    fig.savefig(out, dpi=160, facecolor="white")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
