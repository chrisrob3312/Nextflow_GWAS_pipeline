#!/usr/bin/env python3
"""
sim_cox.py: are MultiSuSiE's PIPs honest on Cox estimates, with the pipeline's settings? (docs/methods/MULTISUSIE.md
section 5)

    python3 tests/multisusie/sim_cox.py [--reps 100] [--seed 2026] [--out results.tsv] [--time_limit 300]
        [--sizes 300,550,800] [--event_frac 0.2,0.3,0.4] [--effect 0.2,0.4] [--causal_in 1,0,0] [--causal_rare_in 1]
        [--compare events:estimate,n:estimate]

MultiSuSiE (Rossen et al. 2026) is written for a linear model: from b, s, the LD, varY and the population size n it
rebuilds, per variant, sigma2_j = varY (n - 1) / (z^2 + n - 2), X'X_jj = sigma2_j / s^2 and X'y_j = sigma2_j b / s^2.
A Cox partial likelihood's quadratic expansion is U'beta - beta' I beta / 2 with U = b / s^2 and I = D^1/2 R D^1/2
(D = diag 1 / s^2): the linear model with X'X = I, X'y = U and the residual variance FIXED at 1. The pipeline's
adaptation (bin/run_multisusie.py defaults, --survival_n n and --residual_variance auto) is therefore varY = 1,
n = N and the residual variance fixed at varY. This simulation runs exactly that (the 'pipeline' arm: the same
helpers, residual_variance_policy, survival_population_size and mac_for_package, so a change of default is what is
simulated) and, beside it, comparison arms (--compare, 'survival_n:residual_variance'; default events:estimate, the
earlier adaptation, which is over-confident when a strong variant's z^2 is a large share of the events).

Each replicate: K strata (--sizes; haplotypes from different founder sets, tests/multisusie/toy.py, so their LD
differs); one or two causal variants with log hazard ratio +-U(--effect) times the stratum's multiplier (--causal_in,
default 1 in every stratum; 1,0,0: the effect in the first stratum only); with --causal_rare_in k the causal variants
have MAF < 0.02 in stratum k and > 0.05 in the others (a replicate without such a variant is drawn again).
Exponential event times with hazard exp(sum g b), censored so that --event_frac of each stratum has an event. A
stratum with fewer events than --mac_min is left out, as the plan does. Per stratum and variant: the one-step Cox
estimate from the null, b = U / I and SE = 1 / sqrt(I) (toy.cox_score), checked against R's coxph on one replicate
when R with the survival package is there (else that check says SKIP); MAC < --mac_min censors the variant there.
LD: the pipeline's own functions on the stratum's genotypes. Fit: fit_with_fallback (L 10, rho 0.75, coverage 0.95).

Reported per arm, pooled over replicates: power and FDR at PIP > 0.9 and > 0.5 (95 % Wilson interval); the expected
false discoveries at PIP > 0.9 if the PIPs were calibrated (E = sum of 1 - PIP over them) and the one-sided Poisson
P(F >= observed | E); credible sets with purity >= 0.5: their number, coverage (share holding a causal variant; the
target is 0.95) and median size; refits and failures; and the scope of the scenario: z^2 / events of the causal
variants (median and 90th percentile over causal variant x stratum) and the share of events per stratum.

Gate (each arm prints 'gate(<arm>): PASS' or 'FAIL ...'; the exit follows the PIPELINE arm only):
  FDR at PIP > 0.9 above 0.10, or at PIP > 0.5 above 0.5 (point estimates)
  observed false discoveries at PIP > 0.9 improbable under calibrated PIPs (Poisson P < 0.001)
  credible-set coverage below 0.90, or fewer than --min_sets (50) sets to judge it on
  fewer than --min_disc (30) discoveries at PIP > 0.9 (too few to judge the FDR on)
  MultiSuSiE failed after the refit in more than 5 % of replicates; the coxph check failed; the run took longer than
  --time_limit seconds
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
from run_multisusie import (DEFAULT_RESIDUAL_VARIANCE, DEFAULT_SURVIVAL_N, FitFailure, cs_purity,  # noqa: E402
                            fit_with_fallback, mac_for_package, residual_variance_policy, survival_population_size)

FOUNDERS = [(6, 0.03, 0.10), (14, 0.12, 0.05), (9, 0.06, 0.08)]       # EUR-, AFR-, AMR-like LD (toy.STRATA)
GATE = {"fdr9": 0.10, "fdr5": 0.5, "poisson_p": 0.001, "coverage": 0.90, "failed_share": 0.05}


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def poisson_sf(f, mu):
    """P(X >= f) for X ~ Poisson(mu)."""
    from scipy.stats import poisson
    return float(poisson.sf(f - 1, mu)) if f > 0 else 1.0


def maf_of(g):
    f = g.mean(0) / 2
    return np.minimum(f, 1 - f)


def pick_causal(rng, G, rare_in=None):
    """Indices of the causal variants: common (MAF > 0.1) in every stratum; with rare_in (0-based), MAF < 0.02 in that
    stratum and > 0.05 in every other. None when no variant qualifies."""
    mafs = [maf_of(g) for g in G.values()]
    if rare_in is None:
        cand = np.flatnonzero(np.min(mafs, axis=0) > 0.1)
    else:
        others = [m for k, m in enumerate(mafs) if k != rare_in]
        cand = np.flatnonzero((mafs[rare_in] < 0.02) & (np.min(others, axis=0) > 0.05))
    if len(cand) == 0:
        return None
    n_causal = min(int(rng.integers(1, 3)), len(cand))
    return np.sort(rng.choice(cand, size=n_causal, replace=False))


def one_replicate(rng, sizes, fracs, P, effect_lo, effect_hi, mult, mac_min=20, rare_in=None, keep_data=False):
    spec = {f"S{k + 1}": (n, *FOUNDERS[k % 3]) for k, n in enumerate(sizes)}
    for _ in range(50):
        H = toy.simulate_strata(rng, P, spec)
        G = {s: toy.dosage(h) for s, h in H.items()}
        causal = pick_causal(rng, G, rare_in)
        if causal is not None:
            break
    else:
        raise RuntimeError(f"no variant with MAF < 0.02 in stratum {rare_in + 1} and > 0.05 elsewhere in 50 draws")
    n_causal = len(causal)
    beta = rng.uniform(effect_lo, effect_hi, size=n_causal) * np.where(rng.random(n_causal) < 0.5, -1, 1)
    est = {}
    for (s, g), frac, m in zip(G.items(), fracs, mult):
        lp = g[:, causal].astype(float) @ (beta * m)
        t = rng.exponential(np.exp(-lp))
        tau = np.quantile(t, frac)
        ev = (t <= tau).astype(int)
        t = np.minimum(t, tau)
        b, se = toy.cox_score(g, t, ev)
        ac = g.sum(0).astype(float)
        mac = np.minimum(ac, 2 * g.shape[0] - ac)
        est[s] = {"b": b, "se": se, "mac": mac, "events": int(ev.sum()), "n": g.shape[0], "t": t, "ev": ev}
    # a stratum with fewer events than mac_min is left out, as bin/multisusie_inputs.R does
    kept = [s for s in G if est[s]["events"] >= mac_min]
    maf_any = np.max([maf_of(G[s]) for s in kept], axis=0) if kept else np.zeros(P)
    keep = np.flatnonzero(maf_any > 0.01)
    out = {"causal_idx": np.searchsorted(keep, causal[np.isin(causal, keep)]), "beta": beta,
           "P": len(keep), "G": G if keep_data else None, "est": est, "kept": kept, "dropped": len(G) - len(kept)}
    # the scope: z^2 / events of each causal variant in each kept stratum
    out["z2_per_event"] = [float((est[s]["b"][j] / est[s]["se"][j]) ** 2 / est[s]["events"]) for s in kept for j in causal
                           if np.isfinite(est[s]["b"][j]) and np.isfinite(est[s]["se"][j]) and est[s]["se"][j] > 0]
    b_list, s_list, mac_list, R_list, Z_list, used = [], [], [], [], [], []
    for s in kept:
        e, g = est[s], G[s]
        ok = (e["mac"][keep] >= mac_min) & np.isfinite(e["b"][keep]) & np.isfinite(e["se"][keep]) & (e["se"][keep] > 0)
        b_list.append(np.where(ok, e["b"][keep], np.nan))
        s_list.append(np.where(ok, e["se"][keep], np.nan))
        mac_list.append(np.where(ok, e["mac"][keep], 0.0))
        Z, _, poly = standardize(g[:, keep].T)
        R_list.append(ld_from_z(Z, poly))
        Z_list.append(Z)
        used.append(ok)
    out.update(b_list=b_list, s_list=s_list, mac_list=mac_list, R_list=R_list, Z_list=Z_list, used=used)
    return out


def parse_arm(text):
    sn, _, rv = text.partition(":")
    if sn not in ("n", "events") or rv not in ("auto", "estimate", "fixed"):
        raise ValueError(f"arm {text!r}: write survival_n:residual_variance, e.g. events:estimate")
    return sn, rv


def fit_arm(rep, survival_n, rv, L=10, rho=0.75, coverage=0.95, mac_min=20):
    """(pip, [(purity, members)], converged, how) as bin/run_multisusie.py fits a survival window with
    --survival_n survival_n --residual_variance rv. how: 'estimated', 'fixed', 'refit' or 'failed' (MultiSuSiE
    failed even with the residual variance fixed: no PIP above 0, no set; the pipeline's window exits 4)."""
    if not rep["kept"]:
        return np.zeros(rep["P"]), [], True, "failed"
    pops = [survival_population_size(rep["est"][s]["n"], rep["est"][s]["events"], survival_n) for s in rep["kept"]]
    macs = [mac_for_package(m, p, survival_n) for m, p in zip(rep["mac_list"], pops)]
    try:
        res = fit_with_fallback(lambda: [r.copy() for r in rep["R_list"]], rep["b_list"], rep["s_list"], [1.0] * len(pops),
                                pops, macs, residual_variance=residual_variance_policy(rv, True), L=L, rho=rho,
                                coverage=coverage, mac_thresh=mac_min, max_iter=100)
    except FitFailure:
        return np.zeros(rep["P"]), [], True, "failed"
    sets = []
    for st in res["sets"]:
        pur = cs_purity(st["idx"], rep["used"], Z_list=rep["Z_list"])
        sets.append((pur, set(st["idx"].tolist())))
    how = "refit" if res["refit_reason"] else res["residual_variance"]
    return res["pip"], sets, res["converged"], how


def coxph_check(rep, rscript, work, mac_min=20):
    """coxph's log HR and SE against the one-step estimate, stratum 1, every variant with MAC >= mac_min."""
    if not rscript:
        return "SKIP: Rscript is not on PATH"
    s = next(iter(rep["est"]))
    e = rep["est"][s]
    g = rep["G"][s]
    ok = np.flatnonzero(e["mac"] >= mac_min)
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


def gate(x, reps, min_sets, min_disc):
    """The reasons an arm's PIPs or credible sets are not honest (empty: PASS)."""
    bad = []
    if x["n_0.9"] < min_disc:
        bad.append(f"{x['n_0.9']} discoveries at PIP > 0.9 (< {min_disc}: too few to judge the FDR)")
    if x["fdr_0.9"] > GATE["fdr9"]:
        bad.append(f"FDR at PIP > 0.9 {x['fdr_0.9']:.3f} > {GATE['fdr9']}")
    if x["fdr_0.5"] > GATE["fdr5"]:
        bad.append(f"FDR at PIP > 0.5 {x['fdr_0.5']:.3f} > {GATE['fdr5']}")
    if x["poisson_p"] < GATE["poisson_p"]:
        bad.append(f"{x['fp9']} false discoveries at PIP > 0.9 where calibrated PIPs expect {x['expected_fp9']:.2f} "
                   f"(Poisson P {x['poisson_p']:.2g} < {GATE['poisson_p']})")
    if x["cs"] < min_sets:
        bad.append(f"{x['cs']} credible sets with purity >= 0.5 (< {min_sets}: too few to judge coverage)")
    elif x["cs_coverage"] < GATE["coverage"]:
        bad.append(f"credible-set coverage {x['cs_coverage']:.3f} < {GATE['coverage']}")
    if x["failed"] > GATE["failed_share"] * reps:
        bad.append(f"MultiSuSiE failed even after the refit in {x['failed']} of {reps} replicates (> 5 %)")
    return bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--sizes", default="300,550,800", help="N per stratum")
    ap.add_argument("--event_frac", default="0.2,0.3,0.4", help="share of each stratum with an event")
    ap.add_argument("--n_variants", type=int, default=150, help="simulated variants per replicate (before MAF)")
    ap.add_argument("--effect", default="0.20,0.40", help="|log HR| of a causal variant ~ U(lo, hi)")
    ap.add_argument("--causal_in", default=None, help="per-stratum multiplier of the effect, e.g. 1,0,0 [default: 1 each]")
    ap.add_argument("--causal_rare_in", type=int, default=None, help="k: causal MAF < 0.02 in stratum k (1-based), > 0.05 elsewhere")
    ap.add_argument("--mac_min", type=float, default=20)
    ap.add_argument("--pipeline", default=f"{DEFAULT_SURVIVAL_N}:{DEFAULT_RESIDUAL_VARIANCE}",
                    help="the arm the exit follows [default: bin/run_multisusie.py's defaults]")
    ap.add_argument("--compare", default="events:estimate", help="comparison arms, comma-separated ('' = none)")
    ap.add_argument("--min_sets", type=int, default=50)
    ap.add_argument("--min_disc", type=int, default=30)
    ap.add_argument("--out", default=None, help="write the table here (TSV)")
    ap.add_argument("--work", default=None, help="scratch for the coxph check [default: next to --out, or none]")
    ap.add_argument("--rscript", default=shutil.which("Rscript"))
    ap.add_argument("--time_limit", type=float, default=0, help="exit 1 when the run takes longer (seconds; 0 = no limit)")
    a = ap.parse_args(argv)
    t0 = time.time()
    sizes = [int(x) for x in a.sizes.split(",")]
    fracs = [float(x) for x in a.event_frac.split(",")]
    lo, hi = (float(x) for x in a.effect.split(","))
    mult = [float(x) for x in a.causal_in.split(",")] if a.causal_in else [1.0] * len(sizes)
    rare_in = a.causal_rare_in - 1 if a.causal_rare_in else None
    if len(sizes) != len(fracs) or len(sizes) < 2 or len(mult) != len(sizes):
        print("ERROR: --sizes, --event_frac (and --causal_in) need the same length, two or more", file=sys.stderr)
        return 2
    if rare_in is not None and not (0 <= rare_in < len(sizes)):
        print(f"ERROR: --causal_rare_in {a.causal_rare_in}: a stratum from 1 to {len(sizes)}", file=sys.stderr)
        return 2
    try:
        arms = [parse_arm(a.pipeline)] + [parse_arm(x) for x in a.compare.split(",") if x]
    except ValueError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    arms = list(dict.fromkeys(arms))
    name = {arm: f"{arm[0]}:{arm[1]}" + (" (pipeline)" if k == 0 else "") for k, arm in enumerate(arms)}
    rng = np.random.default_rng(a.seed)
    tally = {arm: {"causal": 0, "tp9": 0, "fp9": 0, "tp5": 0, "fp5": 0, "efp9": 0.0, "cs": 0, "cs_hit": 0, "cs_sizes": [],
                   "nonconv": 0, "refit": 0, "failed": 0} for arm in arms}
    ev_total, z2e, dropped, check = [], [], 0, None
    for r in range(a.reps):
        rep = one_replicate(rng, sizes, fracs, a.n_variants, lo, hi, mult, mac_min=a.mac_min, rare_in=rare_in,
                            keep_data=(r == 0))
        ev_total.append([rep["est"][s]["events"] for s in rep["est"]])
        z2e += rep["z2_per_event"]
        dropped += rep["dropped"]
        if r == 0:
            work = a.work or (os.path.join(os.path.dirname(os.path.abspath(a.out)), "sim_cox_work") if a.out else None)
            check = coxph_check(rep, a.rscript, work, a.mac_min) if work else "SKIP: no --work or --out directory for the coxph files"
        # a causal variant whose MAF is <= 0.01 in every kept stratum is not fine-mapped (not in the variants), but counts
        causal = set(rep["causal_idx"].tolist())
        n_causal = len(rep["beta"])
        for arm in arms:
            pip, sets, conv, how = fit_arm(rep, *arm, mac_min=a.mac_min)
            t = tally[arm]
            t["causal"] += n_causal
            t["nonconv"] += int(not conv)
            t["refit"] += int(how == "refit")
            t["failed"] += int(how == "failed")
            for thr, tp, fp in ((0.9, "tp9", "fp9"), (0.5, "tp5", "fp5")):
                above = set(np.flatnonzero(pip > thr).tolist())
                t[tp] += len(above & causal)
                t[fp] += len(above - causal)
            t["efp9"] += float(np.sum(1 - pip[pip > 0.9]))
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
            "arm": name[arm], "causal": t["causal"],
            "power_0.9": t["tp9"] / t["causal"], "fdr_0.9": t["fp9"] / n9 if n9 else 0.0, "fdr_0.9_ci": wilson(t["fp9"], n9),
            "n_0.9": n9, "fp9": t["fp9"], "expected_fp9": t["efp9"], "poisson_p": poisson_sf(t["fp9"], t["efp9"]),
            "power_0.5": t["tp5"] / t["causal"], "fdr_0.5": t["fp5"] / n5 if n5 else 0.0, "fdr_0.5_ci": wilson(t["fp5"], n5),
            "n_0.5": n5, "cs": t["cs"], "cs_coverage": t["cs_hit"] / t["cs"] if t["cs"] else float("nan"),
            "cs_median_size": float(np.median(t["cs_sizes"])) if t["cs_sizes"] else float("nan"), "nonconverged": t["nonconv"],
            "refit": t["refit"], "failed": t["failed"]})
    z2e = np.array(z2e) if z2e else np.array([np.nan])
    scope = (f"events {', '.join(f'{int(m)} ({m / n:.0%})' for m, n in zip(ev.mean(0), sizes))} on average; "
             f"z^2/events of the causal variants: median {np.nanmedian(z2e):.3f}, 90th percentile {np.nanpercentile(z2e, 90):.3f}"
             f"; strata left out (events < {a.mac_min:g}): {dropped}")
    print(f"MultiSuSiE Cox simulation: {a.reps} replicates, seed {a.seed}; strata N {a.sizes}; event share {a.event_frac}; "
          f"|log HR| U({lo}, {hi}) x {','.join(f'{m:g}' for m in mult)}"
          f"{f'; causal rare in stratum {a.causal_rare_in}' if rare_in is not None else ''}; {a.n_variants} variants "
          f"simulated per replicate; {secs:.0f} s")
    print(f"scope: {scope}")
    print(f"coxph check: {check}")
    hdr = ["arm (survival_n:residual_variance)", "causal", "power PIP>0.9", "FDR PIP>0.9 [95% CI]", "expected FD if calibrated",
           "Poisson P", "power PIP>0.5", "FDR PIP>0.5 [95% CI]", "CS (purity>=0.5)", "CS coverage", "CS median size",
           "not converged", "refit", "failed after refit"]
    lines = ["\t".join(hdr)]
    for x in rows:
        lines.append("\t".join([x["arm"], str(x["causal"]), f"{x['power_0.9']:.3f}",
                                f"{x['fdr_0.9']:.3f} [{x['fdr_0.9_ci'][0]:.3f}, {x['fdr_0.9_ci'][1]:.3f}] ({x['fp9']} of {x['n_0.9']})",
                                f"{x['expected_fp9']:.2f}", f"{x['poisson_p']:.3g}", f"{x['power_0.5']:.3f}",
                                f"{x['fdr_0.5']:.3f} [{x['fdr_0.5_ci'][0]:.3f}, {x['fdr_0.5_ci'][1]:.3f}] of {x['n_0.5']}",
                                str(x["cs"]), f"{x['cs_coverage']:.3f}", f"{x['cs_median_size']:.0f}", str(x["nonconverged"]),
                                f"{x['refit']} of {a.reps}", f"{x['failed']} of {a.reps}"]))
    print("\n".join(lines))
    verdicts = {}
    for x in rows:
        bad = gate(x, a.reps, a.min_sets, a.min_disc)
        verdicts[x["arm"]] = bad
        print(f"gate({x['arm']}): " + ("PASS" if not bad else "FAIL: " + "; ".join(bad)))
    if a.out:
        with open(a.out, "w") as fh:
            fh.write(f"## reps={a.reps}; seed={a.seed}; sizes={a.sizes}; event_frac={a.event_frac}; effect={a.effect}; "
                     f"causal_in={','.join(f'{m:g}' for m in mult)}; causal_rare_in={a.causal_rare_in or 'none'}; "
                     f"n_variants={a.n_variants}; mac_min={a.mac_min:g}; seconds={secs:.0f}\n"
                     f"## scope={scope}\n## coxph_check={check}\n")
            for x in rows:
                fh.write(f"## gate={x['arm']}: " + ("PASS" if not verdicts[x['arm']] else "FAIL: " + "; ".join(verdicts[x['arm']])) + "\n")
            fh.write("\n".join(lines) + "\n")
    bad = list(verdicts[rows[0]["arm"]])
    if check and check.startswith("FAIL"):
        bad.append("the coxph check failed")
    if a.time_limit and secs > a.time_limit:
        bad.append(f"took {secs:.0f} s > {a.time_limit:.0f} s")
    print(f"sim_cox ({rows[0]['arm']}): " + ("PASS" if not bad else "FAIL: " + "; ".join(bad)))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
