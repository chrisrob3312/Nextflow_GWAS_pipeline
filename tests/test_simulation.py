#!/usr/bin/env python3
"""
Self-test for the simulation framework:
    bin/simulate_admixed_cohort.py   cohort generator
    bin/sim_evaluate_methods.py      method comparison (null models, block score tests, meta-analysis)

Checks (all exact or with generous Monte-Carlo tolerances):
  1. Tractor files written directly by the simulator equal those produced by
     extract_tractor_tracts.py from the simulator's VCF + MSP (two chromosomes).
  2. Haplotype counts sum to 2 at every variant; ancestry dosages sum to the total dosage.
  3. Pedigree kinship: sib pairs 0.25, parent-offspring 0.25, first cousins 0.0625, trio parents 0.
  4. Causal variants never lie on the null chromosome.
  5. Null calibration: with no causal effects, type-I error at alpha=0.05 is within [0.03, 0.07]
     for every method under the mixed-model handling (binary trait, 30% relateds).
  6. Effect recovery: a strong homogeneous quantitative effect is estimated with |bias| < 0.1, the
     one-step Tractor estimates equal exact OLS coefficients, and the std test reaches P < 1e-5 for
     most causal variants.
  7. The Cox null model's score test matches the standard log-rank/score logic on a simple case
     (its type-I error at 0.05 is within tolerance under a null survival simulation).

    python3 tests/test_simulation.py
"""
import gzip
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.path.join(ROOT, "bin")
sys.path.insert(0, BIN)
import simulate_admixed_cohort as sim           # noqa: E402
import sim_evaluate_methods as ev               # noqa: E402

PY = sys.executable
fails = []


def check(cond, msg):
    print(("  ok   " if cond else "  FAIL ") + msg)
    if not cond:
        fails.append(msg)


def read_tsv_gz(path):
    with gzip.open(path, "rt") as fh:
        return [l.rstrip("\n") for l in fh]


def main():
    tmp = tempfile.mkdtemp(prefix="simtest_")
    print("1-4. simulator outputs")
    pre = os.path.join(tmp, "c1")
    args = sim.get_parser().parse_args([
        "--out", pre, "--seed", "11", "--n-variants", "300", "--n-null-variants", "200",
        "--related-fraction", "0.4", "--family-types", "sibpair,trio,cousin",
        "--strata", "EUR:60:0.96,0.02,0.02;LAT1:80:0.45,0.08,0.47", "--trait-type", "binary", "--quiet"])
    c = sim.simulate(args, write=True)
    subprocess.run([PY, os.path.join(BIN, "extract_tractor_tracts.py"), "--vcf", pre + ".vcf.gz", "--msp", pre + ".msp.tsv",
                    "--populations", "EUR,AFR,AMR", "--output-prefix", pre + "x"], check=True, capture_output=True)
    same = all(read_tsv_gz(f"{pre}.{t}.{a}.tsv.gz") == read_tsv_gz(f"{pre}x.{t}.{a}.tsv.gz")
               for a in ("EUR", "AFR", "AMR") for t in ("hapcount", "ancdose"))
    check(same, "simulator Tractor files identical to extract_tractor_tracts.py output (2 chromosomes)")
    check(np.all(c["hapcount"].sum(axis=0) == 2), "haplotype counts sum to 2 everywhere")
    check(np.all(c["ancdose"].sum(axis=0) == c["G"].T), "ancestry dosages sum to total dosage")
    check(np.all(c["chrom"][c["causal"]] == "1"), "causal variants only on chromosome 1")

    # kinship by family type
    K = c["K"]; ids = c["ids"]
    ped = {r[0]: r for r in c["ped"]}
    idx = {s: i for i, s in enumerate(ids)}
    sib_ok = po_ok = cous_ok = spouse_ok = True
    n_sib = n_po = n_cous = 0
    fam = {}
    for r in c["ped"]:
        if r[5] == 1:
            fam.setdefault(r[1], []).append(r[0])
    for fid, members in fam.items():
        ftype = ped[members[0]][4]
        if ftype == "unrelated":
            continue
        for a in members:
            for b in members:
                if a >= b:
                    continue
                kv = K[idx[a], idx[b]]
                pa, pb = ped[a], ped[b]
                if ftype == "sibpair":
                    sib_ok &= abs(kv - 0.25) < 1e-9; n_sib += 1
                elif ftype == "cousin":
                    cous_ok &= abs(kv - 0.0625) < 1e-9; n_cous += 1
                elif ftype == "trio":
                    if pa[2] == "0" and pb[2] == "0":
                        spouse_ok &= kv == 0.0
                    else:
                        po_ok &= abs(kv - 0.25) < 1e-9; n_po += 1
    check(sib_ok and n_sib > 0, f"sib-pair kinship = 0.25 ({n_sib} pairs)")
    check(po_ok and n_po > 0, f"parent-offspring kinship = 0.25 ({n_po} pairs)")
    check(cous_ok and n_cous > 0, f"first-cousin kinship = 0.0625 ({n_cous} pairs)")
    check(spouse_ok, "trio parents unrelated")
    # kinship file round trip
    trip = [l.split("\t") for l in open(pre + ".kinship.tsv").read().strip().split("\n")[1:]]
    n_pos = int((np.triu(K) > 0).sum())
    check(len(trip) == n_pos, "kinship triplet file has every positive entry")

    print("5. null calibration (binary, 30% relateds, mixed model)")
    args = ev.get_parser().parse_args([
        "--out", os.path.join(tmp, "null"), "--seed", "21", "--replicates", "2", "--n-variants", "200",
        "--n-null-variants", "2500", "--related-fraction", "0.3", "--n-causal", "1", "--effect", "0",
        "--trait-type", "binary", "--relatedness-handling", "mixed", "--quiet"])
    rows = run_eval(args)
    for m in ("std", "std_la", "tractor", "strat_std_fe", "strat_tractor"):
        v = np.mean([r[5] for r in rows if r[3] == m and r[4] == "t1e_0.05"])
        check(0.03 <= v <= 0.07, f"{m}: type-I error at 0.05 = {v:.3f}")
    lam = np.mean([r[5] for r in rows if r[3] == "tractor" and r[4] == "lambda_gc"])
    check(0.85 <= lam <= 1.15, f"tractor joint test lambda = {lam:.3f}")

    print("6. effect recovery (quantitative, homogeneous, strong effect)")
    args = ev.get_parser().parse_args([
        "--out", os.path.join(tmp, "eff"), "--seed", "31", "--replicates", "3", "--n-variants", "300",
        "--n-null-variants", "100", "--related-fraction", "0.0", "--n-causal", "10", "--effect", "0.6",
        "--trait-type", "quantitative", "--relatedness-handling", "ignore", "--methods", "std,tractor", "--quiet"])
    rows = run_eval(args)
    bias = [np.mean([r[5] for r in rows if r[3] == "tractor" and r[4] == f"beta_bias_{a}"]) for a in ("EUR", "AFR", "AMR")]
    check(all(abs(b) < 0.1 for b in bias), f"per-ancestry Tractor betas unbiased over 30 causal variants (bias {np.round(bias, 3).tolist()})")
    # exactness: for a gaussian trait the one-step score estimate must equal the exact OLS coefficient
    c6 = sim.simulate(args, write=False)
    res6, _ = ev.run_methods(c6, args, "ignore", c6["K"], ["tractor"])
    y6 = c6["trait"]["TRAIT"]; X6 = ev.design_matrix(c6, np.arange(len(y6)), args, c6["K"], True)
    maxdiff = 0.0
    for m in c6["causal"]:
        D = np.column_stack([X6, c6["hapcount"][1, m], c6["hapcount"][2, m],
                             c6["ancdose"][0, m], c6["ancdose"][1, m], c6["ancdose"][2, m]])
        b_ols = np.linalg.lstsq(D, y6, rcond=None)[0][-3:]
        b_one = res6["tractor_BETA"][m]
        if not np.all(np.isfinite(b_one)):      # an ancestry failed the MAC gate: different model, skip
            continue
        maxdiff = max(maxdiff, float(np.abs(b_ols - b_one).max()))
    check(maxdiff < 1e-6, f"Tractor one-step estimates equal exact OLS coefficients (max diff {maxdiff:.1e})")
    pw = [r[5] for r in rows if r[3] == "std" and r[4] == "power_1e-05"][0]
    check(pw >= 0.6, f"std power at 1e-5 for a 0.6 SD effect = {pw:.2f}")
    pwt = [r[5] for r in rows if r[3] == "tractor" and r[4] == "power_1e-05"][0]
    check(pwt >= 0.4, f"tractor joint power at 1e-5 = {pwt:.2f}")

    print("7. Cox null model calibration (survival, unrelated)")
    args = ev.get_parser().parse_args([
        "--out", os.path.join(tmp, "cox"), "--seed", "41", "--replicates", "2", "--n-variants", "100",
        "--n-null-variants", "2000", "--related-fraction", "0.0", "--n-causal", "1", "--effect", "0",
        "--trait-type", "survival", "--relatedness-handling", "ignore", "--methods", "std,tractor", "--quiet"])
    rows = run_eval(args)
    for m in ("std", "tractor"):
        v = np.mean([r[5] for r in rows if r[3] == m and r[4] == "t1e_0.05"])
        check(0.03 <= v <= 0.07, f"Cox {m}: type-I error at 0.05 = {v:.3f}")
    # hand check of the Cox score operator: Omega must be symmetric PSD and annihilate constants' projection
    cc = sim.simulate(sim.get_parser().parse_args(["--out", "x", "--seed", "5", "--n-variants", "50", "--trait-type", "survival",
                                                   "--strata", "EUR:120:0.96,0.02,0.02", "--quiet"]), write=False)
    X = np.column_stack([np.ones(120), cc["age"], cc["sex"]])
    cox = ev.NullCox(cc["trait"]["TRAIT_time"].astype(float), cc["trait"]["TRAIT_status"].astype(float), X)
    sym = np.allclose(cox.Omega, cox.Omega.T)
    eig = np.linalg.eigvalsh(cox.Omega).min()
    proj = np.abs(cox.apply(X)).max()
    check(sym and eig > -1e-8, f"Cox information operator symmetric PSD (min eig {eig:.2e})")
    check(proj < 1e-6, f"Cox operator annihilates the null covariates (max {proj:.1e})")
    check(abs(cox.Py.sum()) < 1e-6, "martingale residuals sum to zero")

    print()
    if fails:
        print(f"{len(fails)} FAILURE(S):"); [print("  -", f) for f in fails]
        sys.exit(1)
    print("ALL TESTS PASSED")


def run_eval(args):
    """Run the evaluator in-process and return its rows."""
    if args.n_null_variants == 0:
        args.n_null_variants = args.n_variants
    methods = args.methods.split(",")
    handlings = args.relatedness_handling.split(",")
    alphas = [float(a) for a in args.alphas.split(",")]
    rows = []
    base = args.seed
    for rep in range(1, args.replicates + 1):
        args.seed = base + rep - 1
        c = sim.simulate(args, write=False)
        K = c["K"]
        for h in handlings:
            res, _ = ev.run_methods(c, args, h, K, methods)
            for method, metric, val in ev.score(c, res, args, alphas):
                rows.append((args.scenario_id, rep, h, method, metric, val))
    return rows


if __name__ == "__main__":
    main()
