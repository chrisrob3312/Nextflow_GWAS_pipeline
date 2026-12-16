#!/usr/bin/env python3
"""
test_susie_tte.py: checks of the time-to-event fine-mapping simulation (tests/sim/sim_susie_tte.py).

    python3 tests/multisusie/test_susie_tte.py --work DIR [--rscript PATH]

Each check prints PASS, FAIL or SKIP (with the reason); the last line counts them; the exit is 1 when any FAILed.
  scenarios   group sizes are round illustrative numbers (multiples of 100), event shares between 5 and 50 %
  meta        the inverse-variance meta-analysis against hand numbers; a group with no estimate is left out
  meta LD     N weights against a hand mix; information weights = the correlation of the summed scores; unit diagonal
  N_eff       on simulated Cox data, 1 / (SE^2 var(g)) is the number of EVENTS (within 15 %), not N
  coxph       the Cox score estimate against R's survival::coxph (SKIP without R + survival)
  susieR      MultiSuSiE with one population against R's susieR::susie_rss on the same z and LD (SKIP without susieR)
  run         a small run: every arm reports, the files have their columns, MultiSuSiE finds at least as many causal
              variants as the best single group when the effect is shared
"""

import argparse
import os
import shutil
import subprocess
import sys
import traceback

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "tests", "sim"))
sys.path.insert(0, os.path.join(REPO, "bin"))
sys.path.insert(0, HERE)

import sim_cox  # noqa: E402
import sim_susie_tte as st  # noqa: E402

COUNT = {"PASS": 0, "FAIL": 0, "SKIP": 0}


def say(verdict, what):
    COUNT[verdict] += 1
    print(f"  {verdict} {what}")


def check(cond, what):
    say("PASS" if cond else "FAIL", what)


def t_scenarios(a):
    for name, sc in st.SCENARIOS.items():
        check(all(n % 100 == 0 for n in sc["sizes"]) and all(0.05 <= f <= 0.5 for f in sc["frac"]) and len(sc["sizes"]) == 3,
              f"scenario {name}: three groups, N in round hundreds {sc['sizes']}, event shares {sc['frac']}")
    check(len({sc["seed"] for sc in st.SCENARIOS.values()}) == len(st.SCENARIOS), "each scenario has its own seed")


def t_meta(a):
    b, s = st.ivw_meta([np.array([0.2, 0.4, np.nan]), np.array([0.4, np.nan, np.nan])],
                       [np.array([0.1, 0.2, np.nan]), np.array([0.2, np.nan, np.nan])])
    # variant 1: weights 100 and 25 -> (20 + 10) / 125 = 0.24, SE 1 / sqrt(125)
    check(abs(b[0] - 0.24) < 1e-12 and abs(s[0] - 125 ** -0.5) < 1e-12, f"meta of two groups: b {b[0]:.4f} (0.24), SE {s[0]:.5f} (0.08944)")
    check(abs(b[1] - 0.4) < 1e-12 and abs(s[1] - 0.2) < 1e-12, "a variant with one group's estimate keeps that estimate")
    check(np.isnan(b[2]) and np.isnan(s[2]), "a variant with no estimate stays without one (NaN)")


def t_meta_ld(a):
    R1 = np.array([[1, 0.8], [0.8, 1]], dtype=np.float32)
    R2 = np.array([[1, -0.2], [-0.2, 1]], dtype=np.float32)
    R = st.meta_ld([R1, R2], weights=[300, 100])
    check(abs(R[0, 1] - 0.55) < 1e-6 and R[0, 0] == 1 and R[0, 1] == R[1, 0], f"N-weighted LD: r {R[0, 1]:.3f} (0.75 x 0.8 - 0.25 x 0.2 = 0.55)")
    s1, s2 = np.array([0.1, 0.2]), np.array([0.2, 0.1])
    R = st.meta_ld([R1, R2], s_list=[s1, s2])
    # sum of D^1/2 R D^1/2: off-diagonal 0.8 * 10 * 5 - 0.2 * 5 * 10 = 30; diagonals 100 + 25 = 125 each
    check(abs(R[0, 1] - 30 / 125) < 1e-6, f"information-weighted LD: r {R[0, 1]:.3f} (30 / 125 = 0.24)")
    R = st.meta_ld([R1, R2], s_list=[s1, np.array([np.nan, 0.1])])
    check(abs(R[0, 1] - 0.8 * 10 * 5 / np.sqrt(100 * 125)) < 1e-6 and R[0, 0] == 1,
          "a variant with no estimate in a group takes its LD from the other group only")
    check(np.allclose(st.meta_ld([R1, R1], weights=[1, 5]), R1) and np.allclose(st.meta_ld([R1, R1], s_list=[s1, 2 * s1]), R1, atol=1e-6),
          "groups with the same LD give that LD back (N weights; information weights with proportional SEs)")


def _replicate(seed=7, sizes=(1000, 600, 300), frac=(0.2, 0.2, 0.2), effect=(0.3, 0.5)):
    rng = np.random.default_rng(seed)
    return sim_cox.one_replicate(rng, list(sizes), list(frac), 150, effect[0], effect[1], [1, 1, 1], keep_data=True)


def t_neff(a):
    for frac in (0.2, 0.11):
        rep = _replicate(frac=(frac,) * 3)
        for s in rep["kept"]:
            e = rep["est"][s]
            ne = st.effective_n(e["se"], rep["G"][s].var(0))
            ok = np.isfinite(ne) & (e["mac"] >= 20)
            r_ev, r_n = np.median(ne[ok]) / e["events"], np.median(ne[ok]) / e["n"]
            check(0.85 < r_ev < 1.15 and abs(r_n - frac) < 0.04,
                  f"{frac:.0%} events, group {s} (N {e['n']}, {e['events']} events): N_eff / events {r_ev:.2f}, N_eff / N {r_n:.2f}")


def t_coxph(a):
    rep = _replicate()
    msg = sim_cox.coxph_check(rep, a.rscript, os.path.join(a.work, "coxph"))
    say(msg.split(":")[0] if msg.split(":")[0] in COUNT else "FAIL", f"Cox score estimate against coxph: {msg}")


def t_susier(a):
    if not a.rscript:
        return say("SKIP", "susieR comparison: Rscript is not on PATH")
    work = os.path.join(a.work, "susier")
    os.makedirs(work, exist_ok=True)
    cors, tops, n_fit, n_strong, weak_gap = [], 0, 0, 0, 0.0
    for seed in (11, 12, 13, 14, 15, 16):
        rep = _replicate(seed=seed, effect=(0.4, 0.6))
        k = 0
        z = rep["b_list"][k] / rep["s_list"][k]
        ok = np.isfinite(z)
        idx = np.flatnonzero(ok)
        R = np.asarray(rep["R_list"][k], float)[np.ix_(idx, idx)]
        n = rep["est"][rep["kept"][k]]["n"]
        np.savetxt(os.path.join(work, "z.txt"), z[ok])
        np.savetxt(os.path.join(work, "R.txt"), R)
        rcode = ("suppressPackageStartupMessages(library(susieR)); a <- commandArgs(TRUE); z <- scan(a[1], quiet = TRUE); "
                 "R <- as.matrix(read.table(a[2])); f <- susie_rss(z = z, R = R, n = as.numeric(a[3]), L = 10, "
                 "estimate_residual_variance = FALSE, estimate_prior_method = 'EM'); write(f$pip, a[4], ncolumns = 1); cat(as.character(packageVersion('susieR')))")
        p = subprocess.run([a.rscript, "-e", rcode, os.path.join(work, "z.txt"), os.path.join(work, "R.txt"), str(n),
                            os.path.join(work, "pip.txt")], capture_output=True, text=True)
        if p.returncode != 0:
            if "there is no package called" in p.stderr:
                return say("SKIP", "susieR comparison: R has no susieR package")
            return say("FAIL", f"susieR run failed: {p.stderr.strip()[-300:]}")
        version = p.stdout.strip().split()[-1]
        pip_r = np.loadtxt(os.path.join(work, "pip.txt"))
        pip_m, _, how = st._fit([rep["R_list"][k]], [rep["b_list"][k]], [rep["s_list"][k]], [n], [rep["mac_list"][k]], "fixed",
                                [rep["used"][k]], [rep["Z_list"][k]], rep["P"])
        if how == "failed":
            continue
        n_fit += 1
        pip_m = pip_m[ok]
        strong = max(pip_m.max(), pip_r.max()) > 0.5
        if strong:
            n_strong += 1
            cors.append(float(np.corrcoef(pip_m, pip_r)[0, 1]))
            tops += int(np.argmax(pip_m) == np.argmax(pip_r))
        else:
            weak_gap = max(weak_gap, float(np.max(np.abs(pip_m - pip_r))))
        print(f"    seed {seed}: max PIP MultiSuSiE {pip_m.max():.3f}, susieR {pip_r.max():.3f}; max |difference| "
              f"{np.max(np.abs(pip_m - pip_r)):.3f}" + (f"; corr(PIP) {cors[-1]:.3f}" if strong else "; no PIP above 0.5 in either"))
    check(n_fit >= 5 and n_strong >= 3 and np.median(cors) > 0.9 and tops >= n_strong - 1,
          f"MultiSuSiE with one population against susieR {version} susie_rss (group A, {n_fit} replicates): where either has "
          f"a PIP > 0.5 ({n_strong} replicates) median corr(PIP) {np.median(cors):.3f}, same top variant in {tops}; "
          f"elsewhere the largest PIP difference is {weak_gap:.3f}")


def t_run(a):
    out = os.path.join(a.work, "run")
    res = [st.run_scenario("shared_20", 8)]
    f1, f2 = st.write_results(res, out)
    rows = [l.rstrip("\n").split("\t") for l in open(f1) if not l.startswith("##")]
    check(rows[0] == st.RESULT_COLS and len(rows) == 1 + len(st.ARMS), f"results file: {len(rows) - 1} arms, the documented columns")
    cal = [l.split("\t") for l in open(f2) if not l.startswith("##")]
    check(len(cal) == 1 + len(st.ARMS) * (len(st.PIP_BINS) - 1), "calibration file: one row per arm and PIP bin")
    t = res[0]["tally"]
    best_single = max(t[f"single_{g}"]["in_cs"] for g in st.GROUPS)
    check(t["multi"]["in_cs"] >= best_single and t["multi"]["in_cs"] > 0,
          f"shared effect, 8 replicates: MultiSuSiE has {t['multi']['in_cs']} of {t['multi']['causal']} causal variants in a "
          f"credible set, the best single group {best_single}")
    check(all(v["failed"] == 0 for v in t.values()), "no fit failed")
    check(abs(res[0]["neff_per_event"] - 1) < 0.15, f"N_eff / events {res[0]['neff_per_event']:.2f} in the run")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True)
    ap.add_argument("--rscript", default=shutil.which("Rscript"))
    a = ap.parse_args(argv)
    os.makedirs(a.work, exist_ok=True)
    for name, fn in (("scenarios", t_scenarios), ("meta", t_meta), ("meta LD", t_meta_ld), ("N_eff", t_neff),
                     ("coxph", t_coxph), ("susieR", t_susier), ("run", t_run)):
        print(f"{name}:")
        try:
            fn(a)
        except Exception:
            say("FAIL", f"{name} stopped: {traceback.format_exc().strip().splitlines()[-1]}")
            traceback.print_exc()
    print(f"test_susie_tte: {COUNT['PASS']} PASS, {COUNT['FAIL']} FAIL, {COUNT['SKIP']} SKIP")
    return 1 if COUNT["FAIL"] else 0


if __name__ == "__main__":
    sys.exit(main())
