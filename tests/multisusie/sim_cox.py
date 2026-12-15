#!/usr/bin/env python3
"""
sim_cox.py: does MultiSuSiE's Cox adaptation keep its PIPs honest? (docs/methods/MULTISUSIE.md, "Survival traits")

    python3 tests/multisusie/sim_cox.py [--reps 40] [--seed 2026] [--out results.tsv] [--time_limit 300]

MultiSuSiE (Rossen et al. 2026) is written for a linear model: it rebuilds X'X and X'y from b, s, the LD, varY and
the sample size n. For a survival trait the pipeline gives it each stratum's Cox log hazard ratio and SE with
varY = 1 and n = the number of events (bin/run_multisusie.py). The reasoning: the Cox score test's information for a
variant is about events x var(g), which is what X'X / sigma2 is in a linear model with n = events observations and
unit residual variance, so the summary statistics MultiSuSiE rebuilds are on the right scale. This simulation checks
that, and runs the same replicates with n = N (every sample) for comparison.

Each replicate: three strata (N 300, 550, 800 by default; --sizes) whose haplotypes are mosaics of different founder
sets (tests/multisusie/toy.py), so their LD differs; one or two causal variants (common in every stratum) with the
same log hazard ratio in every stratum, drawn from +-U(0.20, 0.40); exponential event times with hazard
exp(sum g b), censored at the time that leaves 20 %, 30 % and 40 % of each stratum with an event (--event_frac).
Per stratum and variant: the one-step Cox estimate from the null, b = U / I and SE = 1 / sqrt(I) (U the score, I the
information; toy.cox_score), a fast stand-in for coxph's estimate for the effect sizes of GWAS loci, checked against
R's coxph on one replicate when R with the survival package is there (else that check says SKIP); MAC < 20 in a
stratum censors the variant there, as in the pipeline. LD: the pipeline's own functions on the stratum's genotypes.
The fit: bin/run_multisusie.py's fit_with_fallback (L 10, rho 0.75, coverage 0.95, low_memory_mode; the residual
variance estimated, and fixed at varY in a refit when that fit fails, as in the pipeline; --residual_variance fixed
fixes it from the start). Refits, and fits that failed even then (counted as finding nothing), are reported.

Reported per arm (n = events, the adaptation; n = N, the comparison), pooled over replicates:
  power at PIP > 0.9 (and > 0.5): the share of causal variants above it
  FDR at PIP > 0.9 (and > 0.5): the share of variants above it that are not causal; a calibrated PIP keeps it at or
      below 1 - threshold (0.1 and 0.5); the 95 % Wilson interval is given
  credible sets (purity >= 0.5): how many, the share holding a causal variant (coverage, target 0.95), median size
Exit 1 when, for the adaptation (n = events), the lower end of a FDR interval is above its bound (the PIPs are clearly
too confident), when it finds no causal variant at all, or when the run took longer than --time_limit seconds.
"""

import argparse
import os
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "bin"))
sys.path.insert(0, HERE)

import toy  # noqa: E402
from multisusie_common import ld_from_z, standardize  # noqa: E402
from run_multisusie import FitFailure, cs_purity, fit_with_fallback  # noqa: E402

FOUNDERS = [(6, 0.03, 0.10), (14, 0.12, 0.05), (9, 0.06, 0.08)]       # EUR-, AFR-, AMR-like LD (toy.STRATA)


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def one_replicate(rng, sizes, fracs, P, effect_lo, effect_hi, mac_min=20, keep_data=False):
    spec = {f"S{k + 1}": (n, *FOUNDERS[k % 3]) for k, n in enumerate(sizes)}
    H = toy.simulate_strata(rng, P, spec)
    G = {s: toy.dosage(h) for s, h in H.items()}
    maf_all = np.min([np.minimum(g.mean(0) / 2, 1 - g.mean(0) / 2) for g in G.values()], axis=0)
    cand = np.flatnonzero(maf_all > 0.1)
    n_causal = int(rng.integers(1, 3))
    causal = np.sort(rng.choice(cand, size=n_causal, replace=False))
    beta = rng.uniform(effect_lo, effect_hi, size=n_causal) * np.where(rng.random(n_causal) < 0.5, -1, 1)
    est = {}
    for (s, g), frac in zip(G.items(), fracs):
        lp = g[:, causal].astype(float) @ beta
        t = rng.exponential(np.exp(-lp))
        tau = np.quantile(t, frac)
        ev = (t <= tau).astype(int)
        t = np.minimum(t, tau)
        b, se = toy.cox_score(g, t, ev)
        ac = g.sum(0).astype(float)
        mac = np.minimum(ac, 2 * g.shape[0] - ac)
        est[s] = {"b": b, "se": se, "mac": mac, "events": int(ev.sum()), "n": g.shape[0], "t": t, "ev": ev}
    # the variants: MAF > 0.01 in at least one stratum
    maf_any = np.max([np.minimum(g.mean(0) / 2, 1 - g.mean(0) / 2) for g in G.values()], axis=0)
    keep = np.flatnonzero(maf_any > 0.01)
    out = {"causal_idx": np.searchsorted(keep, causal), "beta": beta, "P": len(keep), "G": G if keep_data else None,
           "est": est}
    b_list, s_list, mac_list, R_list, Z_list, used = [], [], [], [], [], []
    for s, g in G.items():
        e = est[s]
        ok = (e["mac"][keep] >= mac_min) & np.isfinite(e["b"][keep]) & np.isfinite(e["se"][keep])
        b_list.append(np.where(ok, e["b"][keep], np.nan))
        s_list.append(np.where(ok, e["se"][keep], np.nan))
        mac_list.append(np.where(ok, e["mac"][keep], 0.0))
        Z, _, poly = standardize(g[:, keep].T)
        R_list.append(ld_from_z(Z, poly))
        Z_list.append(Z)
        used.append(ok)
    out.update(b_list=b_list, s_list=s_list, mac_list=mac_list, R_list=R_list, Z_list=Z_list, used=used)
    return out


def fit_arm(rep, arm, L=10, rho=0.75, coverage=0.95, mac_min=20, residual_variance="estimate"):
    """(pip, [(purity, members)], converged, how): how is 'estimated', 'fixed' (refit or from the start) or 'failed'
    (MultiSuSiE failed even with the residual variance fixed: no PIP above 0, no set; the pipeline's window exits 4)."""
    pops = [float(rep["est"][s]["events"] if arm == "events" else rep["est"][s]["n"]) for s in rep["est"]]
    macs = [np.minimum(m, p) for m, p in zip(rep["mac_list"], pops)]
    try:
        res = fit_with_fallback(lambda: [r.copy() for r in rep["R_list"]], rep["b_list"], rep["s_list"], [1.0] * len(pops),
                                pops, macs, residual_variance=residual_variance, L=L, rho=rho, coverage=coverage,
                                mac_thresh=mac_min, max_iter=100)
    except FitFailure:
        return np.zeros(rep["P"]), [], True, "failed"
    sets = []
    for st in res["sets"]:
        pur = cs_purity(st["idx"], rep["used"], Z_list=rep["Z_list"])
        sets.append((pur, set(st["idx"].tolist())))
    how = "refit" if res["refit_reason"] else res["residual_variance"]
    return res["pip"], sets, res["converged"], how


def coxph_check(rep, rscript, work):
    """coxph's log HR and SE against the one-step estimate, stratum 1, every variant with MAC >= 20."""
    if not rscript:
        return "SKIP: Rscript is not on PATH"
    s = next(iter(rep["est"]))
    e = rep["est"][s]
    g = rep["G"][s]
    ok = np.flatnonzero(e["mac"] >= 20)
    os.makedirs(work, exist_ok=True)
    f = os.path.join(work, "coxph_input.tsv")
    np.savetxt(f, np.column_stack([e["t"], e["ev"], g[:, ok]]), delimiter="\t", fmt="%.10g")
    rcode = ("suppressPackageStartupMessages(library(survival)); d <- as.matrix(read.delim(commandArgs(TRUE)[1], header = FALSE)); "
             "o <- t(apply(d[, -(1:2), drop = FALSE], 2, function(x) { f <- coxph(Surv(d[, 1], d[, 2]) ~ x, ties = 'breslow'); "
             "c(coef(f), sqrt(vcov(f)[1, 1])) })); write.table(o, commandArgs(TRUE)[2], sep = '\\t', row.names = FALSE, col.names = FALSE)")
    out = os.path.join(work, "coxph_output.tsv")
    p = subprocess.run([rscript, "-e", rcode, f, out], capture_output=True, text=True)
    if p.returncode != 0:
        if "there is no package called" in p.stderr:
            return f"SKIP: R has no survival package ({p.stderr.strip().splitlines()[-1]})"
        return f"FAIL: coxph run failed (exit {p.returncode}): {p.stderr.strip()[-300:]}"
    c = np.loadtxt(out, ndmin=2)
    zb = e["b"][ok] / e["se"][ok]
    zc = c[:, 0] / c[:, 1]
    r = float(np.corrcoef(zb, zc)[0, 1])
    dz = float(np.max(np.abs(zb - zc)))
    small = np.abs(zc) < 3
    rel = float(np.median(np.abs(e["b"][ok][small] - c[small, 0]) / c[small, 1])) if small.any() else float("nan")
    verdict = "PASS" if r > 0.99 else "FAIL"
    return (f"{verdict}: stratum {s}, {len(ok)} variants: corr(z one-step, z coxph) {r:.4f}; max |dz| {dz:.3f}; "
            f"median |b - b_coxph| / SE {rel:.3f} where |z| < 3")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--sizes", default="300,550,800", help="N per stratum")
    ap.add_argument("--event_frac", default="0.2,0.3,0.4", help="share of each stratum with an event")
    ap.add_argument("--n_variants", type=int, default=150, help="simulated variants per replicate (before MAF)")
    ap.add_argument("--effect", default="0.20,0.40", help="|log HR| of a causal variant ~ U(lo, hi)")
    ap.add_argument("--out", default=None, help="write the table here (TSV)")
    ap.add_argument("--work", default=None, help="scratch for the coxph check [default: next to --out, or none]")
    ap.add_argument("--rscript", default=shutil.which("Rscript"))
    ap.add_argument("--time_limit", type=float, default=0, help="exit 1 when the run takes longer (seconds; 0 = no limit)")
    ap.add_argument("--residual_variance", choices=["estimate", "fixed"], default="estimate",
                    help="as bin/run_multisusie.py: estimate (refit fixed when that fails; the pipeline's default) or fixed")
    a = ap.parse_args(argv)
    t0 = time.time()
    sizes = [int(x) for x in a.sizes.split(",")]
    fracs = [float(x) for x in a.event_frac.split(",")]
    lo, hi = (float(x) for x in a.effect.split(","))
    if len(sizes) != len(fracs) or len(sizes) < 2:
        print("ERROR: --sizes and --event_frac need the same length, two or more", file=sys.stderr)
        return 2
    rng = np.random.default_rng(a.seed)
    arms = ("events", "n")
    tally = {arm: {"causal": 0, "tp9": 0, "fp9": 0, "tp5": 0, "fp5": 0, "cs": 0, "cs_hit": 0, "cs_sizes": [], "nonconv": 0,
                   "refit": 0, "failed": 0} for arm in arms}
    ev_total, check = [], None
    for r in range(a.reps):
        rep = one_replicate(rng, sizes, fracs, a.n_variants, lo, hi, keep_data=(r == 0))
        ev_total.append([rep["est"][s]["events"] for s in rep["est"]])
        if r == 0:
            work = a.work or (os.path.join(os.path.dirname(os.path.abspath(a.out)), "sim_cox_work") if a.out else None)
            check = coxph_check(rep, a.rscript, work) if work else "SKIP: no --work or --out directory for the coxph files"
        causal = set(rep["causal_idx"].tolist())
        for arm in arms:
            pip, sets, conv, how = fit_arm(rep, arm, residual_variance=a.residual_variance)
            t = tally[arm]
            t["causal"] += len(causal)
            t["nonconv"] += int(not conv)
            t["refit"] += int(how == "refit")
            t["failed"] += int(how == "failed")
            for thr, tp, fp in ((0.9, "tp9", "fp9"), (0.5, "tp5", "fp5")):
                above = set(np.flatnonzero(pip > thr).tolist())
                t[tp] += len(above & causal)
                t[fp] += len(above - causal)
            for pur, members in sets:
                if pur >= 0.5:
                    t["cs"] += 1
                    t["cs_hit"] += int(bool(members & causal))
                    t["cs_sizes"].append(len(members))
    secs = time.time() - t0
    ev = np.array(ev_total)
    rows = []
    for arm in arms:
        t = tally[arm]
        n9, n5 = t["tp9"] + t["fp9"], t["tp5"] + t["fp5"]
        rows.append({
            "arm": "population size = events (the adaptation)" if arm == "events" else "population size = N (comparison)",
            "key": arm, "causal": t["causal"],
            "power_0.9": t["tp9"] / t["causal"], "fdr_0.9": t["fp9"] / n9 if n9 else 0.0, "fdr_0.9_ci": wilson(t["fp9"], n9), "n_0.9": n9,
            "power_0.5": t["tp5"] / t["causal"], "fdr_0.5": t["fp5"] / n5 if n5 else 0.0, "fdr_0.5_ci": wilson(t["fp5"], n5), "n_0.5": n5,
            "cs": t["cs"], "cs_coverage": t["cs_hit"] / t["cs"] if t["cs"] else float("nan"),
            "cs_median_size": float(np.median(t["cs_sizes"])) if t["cs_sizes"] else float("nan"), "nonconverged": t["nonconv"],
            "refit": t["refit"], "failed": t["failed"]})
    print(f"MultiSuSiE Cox simulation: {a.reps} replicates, seed {a.seed}; strata N {a.sizes}; events "
          + ", ".join(f"{int(m)} ({m / n:.0%})" for m, n in zip(ev.mean(0), sizes)) + " on average; "
          f"|log HR| U({lo}, {hi}); {a.n_variants} variants simulated per replicate; residual variance "
          f"{a.residual_variance}; {secs:.0f} s")
    print(f"coxph check: {check}")
    hdr = ["arm", "causal", "power PIP>0.9", "FDR PIP>0.9 [95% CI] (bound 0.1)", "power PIP>0.5", "FDR PIP>0.5 [95% CI] (bound 0.5)",
           "CS (purity>=0.5)", "CS coverage", "CS median size", "not converged", "refit (residual variance fixed)",
           "failed after refit"]
    lines = ["\t".join(hdr)]
    for x in rows:
        lines.append("\t".join([x["arm"], str(x["causal"]), f"{x['power_0.9']:.3f}",
                                f"{x['fdr_0.9']:.3f} [{x['fdr_0.9_ci'][0]:.3f}, {x['fdr_0.9_ci'][1]:.3f}] of {x['n_0.9']}",
                                f"{x['power_0.5']:.3f}",
                                f"{x['fdr_0.5']:.3f} [{x['fdr_0.5_ci'][0]:.3f}, {x['fdr_0.5_ci'][1]:.3f}] of {x['n_0.5']}",
                                str(x["cs"]), f"{x['cs_coverage']:.3f}", f"{x['cs_median_size']:.0f}", str(x["nonconverged"]),
                                f"{x['refit']} of {a.reps}", f"{x['failed']} of {a.reps}"]))
    print("\n".join(lines))
    if a.out:
        with open(a.out, "w") as fh:
            fh.write(f"## reps={a.reps}; seed={a.seed}; sizes={a.sizes}; event_frac={a.event_frac}; effect={a.effect}; "
                     f"n_variants={a.n_variants}; residual_variance={a.residual_variance}; seconds={secs:.0f}\n"
                     f"## coxph_check={check}\n")
            fh.write("\n".join(lines) + "\n")
    bad = []
    x = rows[0]
    if x["fdr_0.9_ci"][0] > 0.1:
        bad.append(f"FDR at PIP > 0.9 is {x['fdr_0.9']:.3f}, its interval above 0.1")
    if x["fdr_0.5_ci"][0] > 0.5:
        bad.append(f"FDR at PIP > 0.5 is {x['fdr_0.5']:.3f}, its interval above 0.5")
    if x["power_0.5"] == 0:
        bad.append("no causal variant reached PIP > 0.5")
    if x["failed"] > 0.05 * a.reps:
        bad.append(f"MultiSuSiE failed even after the refit in {x['failed']} of {a.reps} replicates (> 5 %)")
    if check and check.startswith("FAIL"):
        bad.append("the coxph check failed")
    if a.time_limit and secs > a.time_limit:
        bad.append(f"took {secs:.0f} s > {a.time_limit:.0f} s")
    for b in bad:
        print(f"FAIL: {b}")
    print("sim_cox: " + ("FAIL" if bad else "PASS"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
