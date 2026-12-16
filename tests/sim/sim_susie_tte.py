#!/usr/bin/env python3
"""
sim_susie_tte.py: multi-ancestry SuSiE fine-mapping of TIME-TO-EVENT GWAS results, compared by simulation with
single-ancestry SuSiE and with meta-analysis-then-SuSiE (docs/methods/SUSIE_TTE_SIMULATION.md).

    python3 tests/sim/sim_susie_tte.py --out_dir <dir> [--reps 200] [--scenarios all] [--jobs 4]
    python3 tests/sim/sim_susie_tte.py --list            # the scenarios

Everything is simulated; no cohort data, counts or paths are read. Group sizes are round, illustrative numbers.

One replicate (the data come from tests/multisusie/sim_cox.py, one_replicate, unchanged):
  1. three ancestry groups A, B, C with different LD and allele frequencies at one locus of 150 variants
     (haplotype mosaics of different founder sets, tests/multisusie/toy.py);
  2. one or two causal variants (MAF > 0.1 in every group), log hazard ratio +-U(lo, hi) times a per-group multiplier
     (1,1,1 = shared effect; 0,1,0 = an effect in group B only);
  3. exponential event times under a Cox proportional-hazards model, censored so a set share of each group has an event;
  4. per group and variant: the Cox score test from the null model (U, I), reported as log HR = U / I, SE = 1 / sqrt(I),
     z = U / sqrt(I); a variant with minor allele count < 20 in a group has no estimate there;
  5. per group: in-sample LD (signed correlation of the allele counts).

Fine-mapping arms (every fit is the MultiSuSiE package, commit bin/multisusie_common.MULTISUSIE_COMMIT, called through
bin/run_multisusie.py's own fit function; L = 10, coverage 0.95; a credible set counts when its purity >= 0.5):
  single_A, single_B, single_C   SuSiE-RSS on one group alone: MultiSuSiE with ONE population, which is the SuSiE model
                                 (tests/multisusie/test_susie_tte.py compares it with R's susieR::susie_rss)
  multi                          MultiSuSiE across the three groups with the pipeline's survival settings:
                                 varY = 1, n = N, residual variance fixed at 1, rho = 0.75
  multi_events_est               the same with n = number of events and the residual variance estimated
                                 (the "events as effective sample size" variant; a comparison arm)
  meta_ldN                       inverse-variance fixed-effect meta-analysis of the groups, then one SuSiE-RSS fit on an
                                 LD matrix averaged over groups with weights = N (the common shortcut)
  meta_ldInfo                    the same meta-analysis, LD averaged with weights = the Cox information 1 / SE^2 of each
                                 variant in each group (about events x genotype variance)

Truth: for multi and meta arms a variant is causal when it has an effect in at least one group; for single_<g> when it
has an effect in group g. Reported per scenario and arm, pooled over replicates:
  power_cs      share of causal variants inside a 95 % credible set (purity >= 0.5)
  coverage      share of those credible sets that hold a causal variant (target 0.95)
  cs_median     median number of variants in a set
  power/FDR at PIP > 0.9, the false discoveries expected if the PIPs were calibrated (sum of 1 - PIP)
  calibration   PIP bins: mean PIP against the observed share causal (second file)
and per scenario the effective sample size seen in the data: 1 / (SE^2 x var(genotype)) relative to events and to N.
"""

import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "bin"))
sys.path.insert(0, os.path.join(REPO, "tests", "multisusie"))

import sim_cox  # noqa: E402
from run_multisusie import FitFailure, cs_purity, fit_with_fallback  # noqa: E402

GROUPS = ("A", "B", "C")          # LD like sim_cox.FOUNDERS: A few founders (long LD), B many (short LD), C between
PIP_BINS = (0.0, 0.01, 0.1, 0.5, 0.9, 1.0000001)
ARMS = ("single_A", "single_B", "single_C", "multi", "multi_events_est", "meta_ldN", "meta_ldInfo")

# Round illustrative numbers. sizes = N per group (A, B, C); frac = share with an event; effect = |log HR| range;
# mult = per-group multiplier of the effect.
SCENARIOS = {
    "shared_20": dict(sizes=(2000, 1200, 500), frac=(0.20, 0.20, 0.20), effect=(0.25, 0.45), mult=(1, 1, 1), seed=101,
                      label="shared effect, 20 % events"),
    "shared_11": dict(sizes=(2000, 1200, 500), frac=(0.11, 0.11, 0.11), effect=(0.25, 0.45), mult=(1, 1, 1), seed=102,
                      label="shared effect, 11 % events"),
    "specific_20": dict(sizes=(2000, 1200, 500), frac=(0.20, 0.20, 0.20), effect=(0.35, 0.55), mult=(0, 1, 0), seed=103,
                        label="effect in group B only, 20 % events"),
    "specific_11": dict(sizes=(2000, 1200, 500), frac=(0.11, 0.11, 0.11), effect=(0.35, 0.55), mult=(0, 1, 0), seed=104,
                        label="effect in group B only, 11 % events"),
    "unequal_rates": dict(sizes=(2000, 1200, 500), frac=(0.10, 0.20, 0.30), effect=(0.25, 0.45), mult=(1, 1, 1), seed=105,
                          label="shared effect, 10 / 20 / 30 % events"),
    "few_events": dict(sizes=(600, 400, 200), frac=(0.11, 0.11, 0.11), effect=(0.60, 0.90), mult=(1, 1, 1), seed=106,
                       label="shared strong effect, 11 % events, small groups"),
}


# ---------------------------------------------------------------------------------------------------
# the pieces that are specific to time-to-event summary statistics
# ---------------------------------------------------------------------------------------------------
def effective_n(se, var_g):
    """The sample size a linear model with residual variance 1 would need for this SE: 1 / (SE^2 var(g)).
    For a Cox score test this is close to the number of EVENTS, not N."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return 1.0 / (np.asarray(se, float) ** 2 * np.asarray(var_g, float))


def ivw_meta(b_list, s_list):
    """Inverse-variance fixed-effect meta-analysis per variant over the groups that have an estimate (NaN = none)."""
    b = np.array(b_list, dtype=float)
    w = 1.0 / np.array(s_list, dtype=float) ** 2
    ok = np.isfinite(b) & np.isfinite(w)
    w = np.where(ok, w, 0.0)
    tot = w.sum(0)
    with np.errstate(divide="ignore", invalid="ignore"):
        bm = (np.where(ok, b, 0.0) * w).sum(0) / tot
        sm = 1.0 / np.sqrt(tot)
    bm[tot == 0] = np.nan
    sm[tot == 0] = np.nan
    return bm, sm


def meta_ld(R_list, weights=None, s_list=None):
    """One LD matrix for the meta-analysis. weights: one number per group (e.g. N), the same for every variant.
    s_list instead: information weights, R = D^-1/2 (sum_k D_k^1/2 R_k D_k^1/2) D^-1/2 with D_k = diag(1 / SE_k^2)
    (0 where a group has no estimate), D = the diagonal of the sum: the correlation matrix of the summed Cox scores."""
    P = R_list[0].shape[0]
    acc = np.zeros((P, P))
    if s_list is None:
        w = np.asarray(weights, float) / np.sum(weights)
        for wk, R in zip(w, R_list):
            acc += wk * np.nan_to_num(np.asarray(R, float))
    else:
        for s, R in zip(s_list, R_list):
            d = np.where(np.isfinite(s), 1.0 / np.asarray(s, float), 0.0)
            acc += d[:, None] * np.nan_to_num(np.asarray(R, float)) * d[None, :]
    dg = np.sqrt(np.diag(acc))
    dg[dg == 0] = 1.0
    acc = acc / dg[:, None] / dg[None, :]
    np.fill_diagonal(acc, 1.0)
    return acc.astype(np.float32)


# ---------------------------------------------------------------------------------------------------
# fits
# ---------------------------------------------------------------------------------------------------
def _fit(R_list, b_list, s_list, pops, macs, rv, used, Z_list, P, L=10):
    """(pip, [(purity, members)], status) for one MultiSuSiE call; status 'ok', 'refit' or 'failed'."""
    try:
        res = fit_with_fallback(lambda: [np.array(r, dtype=np.float32) for r in R_list], b_list, s_list,
                                [1.0] * len(pops), pops, macs, residual_variance=rv, L=L, rho=0.75, coverage=0.95,
                                mac_thresh=20, max_iter=100)
    except FitFailure:
        return np.zeros(P), [], "failed"
    sets = [(cs_purity(st["idx"], used, Z_list=Z_list), set(st["idx"].tolist())) for st in res["sets"]]
    return res["pip"], sets, ("refit" if res["refit_reason"] else "ok")


def fit_arms(rep, arms=ARMS):
    """{arm: (pip, sets, status)} for one replicate from sim_cox.one_replicate. A group left out by one_replicate
    (fewer events than the minor-allele-count floor) has no single_<g> fit: status 'no_group'."""
    kept, P = rep["kept"], rep["P"]
    N = [rep["est"][s]["n"] for s in kept]
    D = [rep["est"][s]["events"] for s in kept]
    out = {}
    for g_k, g in enumerate(GROUPS):
        arm = f"single_{g}"
        if arm not in arms:
            continue
        s = f"S{g_k + 1}"
        if s not in kept:
            out[arm] = (np.zeros(P), [], "no_group")
            continue
        k = kept.index(s)
        out[arm] = _fit([rep["R_list"][k]], [rep["b_list"][k]], [rep["s_list"][k]], [N[k]], [rep["mac_list"][k]], "fixed",
                        [rep["used"][k]], [rep["Z_list"][k]], P)
    if not kept:
        return {a: out.get(a, (np.zeros(P), [], "no_group")) for a in arms}
    if "multi" in arms:
        out["multi"] = _fit(rep["R_list"], rep["b_list"], rep["s_list"], N, rep["mac_list"], "fixed", rep["used"],
                            rep["Z_list"], P)
    if "multi_events_est" in arms:
        # the package censors on min(mac, 2n - mac): with n = events the count is capped so that it stays the MAC
        macs = [np.minimum(m, d) for m, d in zip(rep["mac_list"], D)]
        out["multi_events_est"] = _fit(rep["R_list"], rep["b_list"], rep["s_list"], D, macs, "estimate", rep["used"],
                                       rep["Z_list"], P)
    if "meta_ldN" in arms or "meta_ldInfo" in arms:
        bm, sm = ivw_meta(rep["b_list"], rep["s_list"])
        mac = np.sum(rep["mac_list"], axis=0)
        for arm, R in (("meta_ldN", lambda: meta_ld(rep["R_list"], weights=N)),
                       ("meta_ldInfo", lambda: meta_ld(rep["R_list"], s_list=rep["s_list"]))):
            if arm in arms:
                # purity of a meta set: as for multi (the best group's |r| per pair)
                out[arm] = _fit([R()], [bm], [sm], [float(sum(N))], [mac], "fixed", rep["used"], rep["Z_list"], P)
    return out


def new_tally():
    return {"causal": 0, "in_cs": 0, "cs": 0, "cs_hit": 0, "sizes": [], "tp9": 0, "fp9": 0, "efp9": 0.0, "impure": 0,
            "refit": 0, "failed": 0, "fits": 0,
            "bin_n": np.zeros(len(PIP_BINS) - 1), "bin_pip": np.zeros(len(PIP_BINS) - 1), "bin_causal": np.zeros(len(PIP_BINS) - 1)}


def score(t, pip, sets, status, causal):
    """Add one fit to a tally. causal: the set of variant indices that are truly causal for this arm."""
    t["causal"] += len(causal)
    if status == "no_group":
        return
    t["fits"] += 1
    t["refit"] += int(status == "refit")
    t["failed"] += int(status == "failed")
    pure = [m for pur, m in sets if pur >= 0.5]
    t["impure"] += len(sets) - len(pure)
    covered = set().union(*pure) if pure else set()
    t["in_cs"] += len(covered & causal)
    for m in pure:
        t["cs"] += 1
        t["cs_hit"] += int(bool(m & causal))
        t["sizes"].append(len(m))
    hi = set(np.flatnonzero(pip > 0.9).tolist())
    t["tp9"] += len(hi & causal)
    t["fp9"] += len(hi - causal)
    t["efp9"] += float(np.sum(1 - pip[pip > 0.9]))
    is_c = np.zeros(len(pip), bool)
    is_c[list(causal)] = True
    b = np.digitize(pip, PIP_BINS) - 1
    for k in range(len(PIP_BINS) - 1):
        sel = b == k
        t["bin_n"][k] += sel.sum()
        t["bin_pip"][k] += pip[sel].sum()
        t["bin_causal"][k] += is_c[sel].sum()


def run_scenario(name, reps, arms=ARMS, n_variants=150):
    sc = SCENARIOS[name]
    rng = np.random.default_rng(sc["seed"])
    tally = {a: new_tally() for a in arms}
    neff_ev, neff_n, events, dropped = [], [], [], 0
    t0 = time.time()
    for _ in range(reps):
        rep = sim_cox.one_replicate(rng, list(sc["sizes"]), list(sc["frac"]), n_variants, sc["effect"][0], sc["effect"][1],
                                    list(sc["mult"]), keep_data=True)
        events.append([rep["est"][f"S{k + 1}"]["events"] for k in range(3)])
        dropped += rep["dropped"]
        for k, s in enumerate(rep["kept"]):
            e = rep["est"][s]
            ne = effective_n(e["se"], rep["G"][s].var(0))
            ok = np.isfinite(ne) & (e["mac"] >= 20)
            neff_ev.append(np.median(ne[ok]) / e["events"])
            neff_n.append(np.median(ne[ok]) / e["n"])
        causal_all = set(rep["causal_idx"].tolist())
        fits = fit_arms(rep, arms)
        for a in arms:
            if a.startswith("single_"):
                m = sc["mult"][GROUPS.index(a[-1])]
                causal = causal_all if m != 0 else set()
            else:
                causal = causal_all
            score(tally[a], *fits[a], causal)
    return {"name": name, "reps": reps, "tally": tally, "seconds": time.time() - t0,
            "events": np.mean(events, axis=0), "dropped": dropped,
            "neff_per_event": float(np.median(neff_ev)), "neff_per_n": float(np.median(neff_n))}


def _job(args):
    return run_scenario(*args)


RESULT_COLS = ["scenario", "label", "N_A", "N_B", "N_C", "events_A", "events_B", "events_C", "replicates", "arm",
               "causal_variants", "power_cs", "credible_sets", "coverage", "coverage_lo", "coverage_hi", "cs_median_size",
               "power_pip0.9", "false_pip0.9", "expected_false_pip0.9", "impure_sets_dropped", "fits", "refit", "failed",
               "neff_per_event", "neff_per_N"]


def write_results(results, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    f1 = os.path.join(out_dir, "susie_tte_results.tsv")
    f2 = os.path.join(out_dir, "susie_tte_pip_calibration.tsv")
    with open(f1, "w") as fh, open(f2, "w") as fc:
        head = ("## simulated data only (tests/sim/sim_susie_tte.py); MultiSuSiE commit as bin/multisusie_common.py; "
                "single_* = MultiSuSiE with one population\n")
        fh.write(head + "\t".join(RESULT_COLS) + "\n")
        fc.write(head + "scenario\tarm\tpip_bin\tvariants\tmean_pip\tobserved_share_causal\n")
        for r in results:
            sc = SCENARIOS[r["name"]]
            for a, t in r["tally"].items():
                lo, hi = sim_cox.wilson(t["cs_hit"], t["cs"])
                row = [r["name"], sc["label"], *sc["sizes"], *(f"{e:.0f}" for e in r["events"]), r["reps"], a, t["causal"],
                       f"{t['in_cs'] / t['causal']:.3f}" if t["causal"] else "NA", t["cs"],
                       f"{t['cs_hit'] / t['cs']:.3f}" if t["cs"] else "NA", f"{lo:.3f}", f"{hi:.3f}",
                       f"{np.median(t['sizes']):.0f}" if t["sizes"] else "NA",
                       f"{t['tp9'] / t['causal']:.3f}" if t["causal"] else "NA", t["fp9"], f"{t['efp9']:.2f}", t["impure"],
                       t["fits"], t["refit"], t["failed"], f"{r['neff_per_event']:.3f}", f"{r['neff_per_n']:.3f}"]
                fh.write("\t".join(map(str, row)) + "\n")
                for k in range(len(PIP_BINS) - 1):
                    n = t["bin_n"][k]
                    fc.write(f"{r['name']}\t{a}\t{PIP_BINS[k]:g}-{min(PIP_BINS[k + 1], 1):g}\t{n:.0f}\t"
                             f"{t['bin_pip'][k] / n if n else float('nan'):.4f}\t"
                             f"{t['bin_causal'][k] / n if n else float('nan'):.4f}\n")
    return f1, f2


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reps", type=int, default=200, help="replicates per scenario")
    ap.add_argument("--scenarios", default="all", help="comma-separated names, or all")
    ap.add_argument("--jobs", type=int, default=1, help="scenarios run side by side")
    ap.add_argument("--out_dir", default=None)
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args(argv)
    if a.list:
        for k, v in SCENARIOS.items():
            print(f"{k}\tN {v['sizes']}\tevents {v['frac']}\t|log HR| {v['effect']} x {v['mult']}\tseed {v['seed']}")
        return 0
    names = list(SCENARIOS) if a.scenarios == "all" else a.scenarios.split(",")
    bad = [n for n in names if n not in SCENARIOS]
    if bad or not a.out_dir:
        print(f"ERROR: unknown scenario {bad}" if bad else "ERROR: --out_dir is needed", file=sys.stderr)
        return 2
    t0 = time.time()
    jobs = [(n, a.reps) for n in names]
    if a.jobs > 1:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(a.jobs) as pool:
            results = pool.map(_job, jobs, chunksize=1)
    else:
        results = [_job(j) for j in jobs]
    f1, f2 = write_results(results, a.out_dir)
    for r in results:
        m = r["tally"].get("multi")
        print(f"{r['name']}: {r['reps']} replicates in {r['seconds']:.0f} s; events {', '.join(f'{e:.0f}' for e in r['events'])}; "
              f"N_eff / events {r['neff_per_event']:.2f}, N_eff / N {r['neff_per_n']:.2f}"
              + (f"; multi: power {m['in_cs'] / max(m['causal'], 1):.2f}, coverage {m['cs_hit'] / max(m['cs'], 1):.2f}" if m else ""))
    print(f"wrote {f1} and {f2} ({time.time() - t0:.0f} s in all)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
