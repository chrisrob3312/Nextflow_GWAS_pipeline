#!/usr/bin/env python3
"""
test_units.py: checks of the MultiSuSiE scripts (bin/multisusie_*.py, bin/run_multisusie.py), run by
tests/test_multisusie.sh

    python3 tests/multisusie/test_units.py --work DIR [--bcftools PATH] [--rscript PATH] [--plink2 PATH]

Each check prints PASS, FAIL or SKIP (with the reason) and the last line counts them; the exit is 1 when any FAILed.
A check SKIPs only when a tool it needs is missing, and says which. What is checked:
  windows   the 3 Mb / 1 Mb grid, the central-1 Mb rule and the first window; the hit rule (stratum MAF, meta MAF in
            any stratum, P threshold); the validity floor (TESTABLE_TOTAL) for a survival trait, counted; the
            long-range-LD exclusions ('none' turns them off); the meta's '## method=' check; --meta compute
  LD        signed r equal to numpy's corrcoef on the tested samples (the VCF also has untested samples, in another
            order); float32, symmetric, unit diagonal; check_ld refuses a matrix that is not; plink2 cross-check
  alleles   a table variant coded the other way round from the VCF stops the run, naming it
  e2e       a quantitative toy (three strata with different LD, one causal variant): inputs -> windows -> MultiSuSiE
            -> merge; the causal variant's PIP > 0.9 and it is the lead of a pure credible set
  refusals  wrong samples (EAF disagrees), a binary trait, a stratum N that disagrees with its null model
  converge  max_iter 1: '## converged=false', the QC verdict FAIL, exit 0 (exit 3 with --fail_nonconverged)
  merge     the central-1 Mb rule across two overlapping windows, else the smallest PIP
"""

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import traceback

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
BIN = os.path.join(REPO, "bin")
sys.path.insert(0, BIN)
sys.path.insert(0, HERE)

from multisusie_common import InputError, WindowGrid, check_ld, ld_from_z, read_table, standardize  # noqa: E402
import toy  # noqa: E402

RESULTS = {"PASS": 0, "FAIL": 0, "SKIP": 0}


def report(name, verdict, detail=""):
    RESULTS[verdict] += 1
    print(f"  {verdict:<4} {name}" + (f": {detail}" if detail else ""), flush=True)


def check(name, fn):
    try:
        out = fn()
        if isinstance(out, tuple) and out and out[0] == "SKIP":
            report(name, "SKIP", out[1])
        else:
            report(name, "PASS", out if isinstance(out, str) else "")
    except AssertionError as e:
        report(name, "FAIL", str(e))
    except Exception as e:                                   # a crash is a FAIL, with where it happened
        report(name, "FAIL", f"{type(e).__name__}: {e} | {traceback.format_exc().splitlines()[-3].strip()}")


def run(args, env=None, expect=0):
    p = subprocess.run([sys.executable] + args, capture_output=True, text=True, env=env)
    assert p.returncode == expect, (f"exit {p.returncode} (expected {expect}) from {' '.join(os.path.basename(a) for a in args[:1])}: "
                                    f"{(p.stderr or p.stdout).strip()[-600:]}")
    return p


def rows(path):
    return read_table(path)[2]


# ---------------------------------------------------------------------------------------------------
# windows
# ---------------------------------------------------------------------------------------------------
def t_grid():
    g = WindowGrid(3_000_000, 1_000_000)
    assert g.bounds(0) == (1, 3_000_000, 1, 2_000_000), g.bounds(0)
    assert g.bounds(1) == (1_000_001, 4_000_000, 2_000_001, 3_000_000), g.bounds(1)
    assert g.bounds(7) == (7_000_001, 10_000_000, 8_000_001, 9_000_000), g.bounds(7)
    pos = np.array([1, 1_999_999, 2_000_000, 2_000_001, 3_000_000, 3_000_001, 8_500_000])
    assert list(g.index_of(pos)) == [0, 0, 0, 1, 1, 2, 7], list(g.index_of(pos))
    # every position is central in exactly one window, and that window holds it
    for p in np.random.default_rng(3).integers(1, 50_000_000, size=2000):
        k = int(g.index_of([p])[0])
        s, e, cs, ce = g.bounds(k)
        assert s <= cs <= p <= ce <= e, (p, k, g.bounds(k))
    try:
        WindowGrid(3_000_000, 2_000_001)
        raise AssertionError("an odd flank was accepted")
    except InputError:
        pass


def write_crafted(d, model, strata_rows, meta_rows, meta_method="IVW fixed effect"):
    """Small stratum tables and a pooled table with exactly the rows given (no genotypes)."""
    os.makedirs(d, exist_ok=True)
    cols = ["STRATUM", "CHR", "POS", "ID", "REF", "ALT", "N", "MAC_STRATUM", "EAF", "BETA_TOTAL", "SE_TOTAL", "P_TOTAL",
            "TESTABLE_TOTAL", "SE_P_TOTAL"]
    for s, rs in strata_rows.items():
        with gzip.open(os.path.join(d, f"{s}.sumstats.gz"), "wt") as fh:
            fh.write(f"## stratum={s}\n## model={model}\n## n=1000\n" + ("## n_events=300\n" if model == "survival" else ""))
            fh.write("\t".join(cols) + "\n")
            for (c, p, pv, eaf, t) in rs:
                fh.write("\t".join(map(str, [s, c, p, f"{c}:{p}:A:G", "A", "G", 1000, round(2000 * min(eaf, 1 - eaf)), eaf,
                                             0.1, 0.05, pv, t, 0.05])) + "\n")
    with gzip.open(os.path.join(d, "POOLED.sumstats.gz"), "wt") as fh:
        fh.write(f"## method={meta_method}; a variant with fewer than two stratum estimates is not pooled (NA)\n")
        fh.write("CHR\tPOS\tID\tREF\tALT\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\tTESTABLE_TOTAL\n")
        for (c, p, pv, t) in meta_rows:
            fh.write(f"{c}\t{p}\t{c}:{p}:A:G\tA\tG\t0.1\t0.03\t{pv}\t{t}\n")


# chr, pos, P, EAF, TESTABLE per stratum; meta: chr, pos, P, TESTABLE
CRAFT_A = [("chr1", 1_500_000, 1e-8, 0.2, 1),       # v1 hit via A, the first window (central 1-2 Mb)
           ("chr1", 2_500_000, 1e-7, 0.005, 1),     # v2 below the MAF in A; a hit through the meta (MAF ok in B)
           ("chr1", 2_600_000, 1e-9, 0.3, 0),       # v3 untestable in A and in the meta
           ("chr1", 2_700_000, 0.5, 0.005, 1),      # v4 meta P small but MAF <= 0.01 in every stratum
           ("chr2", 4_500_000, 4e-6, 0.1, 1),       # v6 hit (P just under 5e-6)
           ("chr2", 8_000_000, 6e-6, 0.1, 1)]       # v8 P just over: not a hit
CRAFT_B = [("chr1", 2_500_000, 0.5, 0.3, 1),
           ("chr1", 2_700_000, 0.5, 0.995, 1),
           ("chr2", 4_900_000, 1e-6, 0.2, 1),       # v7 the second hit of v6's window
           ("chr6", 30_000_000, 1e-10, 0.4, 1)]     # v5 inside chr6 27-34 Mb
CRAFT_META = [("chr1", 2_500_000, 1e-7, 1), ("chr1", 2_600_000, 1e-9, 0), ("chr1", 2_700_000, 1e-9, 1)]


def windows_run(work, name, model, extra=(), meta_method="IVW fixed effect", expect=0):
    d = os.path.join(work, name)
    write_crafted(d, model, {"A": CRAFT_A, "B": CRAFT_B}, CRAFT_META, meta_method)
    p = run([os.path.join(BIN, "multisusie_windows.py"), "--trait", "t", "--strata", "A,B", "--gwas_dir", d,
             "--meta", os.path.join(d, "POOLED.sumstats.gz"), "--out_dir", os.path.join(d, "out"), *extra], expect=expect)
    if expect:
        return p, None, None
    return p, rows(os.path.join(d, "out", "windows.tsv")), read_table(os.path.join(d, "out", "hits.tsv"))


def t_windows_survival(work):
    p, w, (_, meta, h) = windows_run(work, "w_surv", "survival")
    got = list(w["WINDOW_ID"])
    want = ["chr1_1_3000000", "chr1_1000001_4000000", "chr2_3000001_6000000"]
    assert got == want, f"windows {got}, expected {want}"
    assert list(w["N_HITS"]) == [1, 1, 2], list(w["N_HITS"])
    assert list(w["CENTRAL_START"]) == [1, 2_000_001, 4_000_001] and list(w["CENTRAL_END"]) == [2_000_000, 3_000_000, 5_000_000]
    st = dict(zip(h["ID"], h["STATUS"]))
    assert st.get("chr1:2500000:A:G") == "hit" and "meta" in dict(zip(h["ID"], h["SOURCE"]))["chr1:2500000:A:G"], st
    assert st.get("chr1:2600000:A:G") == "untestable", st
    assert st.get("chr6:30000000:A:G") == "excluded_long_range_ld", st
    for absent in ("chr1:2700000:A:G", "chr2:8000000:A:G"):
        assert absent not in st, f"{absent} should not be a candidate: {st}"
    assert "left out as untestable 1" in meta["counts"] and "excluded in long-range LD 1" in meta["counts"], meta["counts"]
    assert meta["validity_floor"].startswith("applied (survival)"), meta["validity_floor"]
    assert "1 left out as untestable" in p.stdout, p.stdout
    assert "first window" in w["REASON"].iloc[0], w["REASON"].iloc[0]
    return "3 windows; untestable 1 and long-range LD 1 counted"


def t_windows_quantitative_none(work):
    _, w, (_, meta, h) = windows_run(work, "w_quant", "quantitative", extra=("--exclude", "none"))
    got = list(w["WINDOW_ID"])
    want = ["chr1_1_3000000", "chr1_1000001_4000000", "chr2_3000001_6000000", "chr6_28000001_31000000"]
    assert got == want, f"windows {got}, expected {want}"
    assert list(w["N_HITS"]) == [1, 2, 2, 1], list(w["N_HITS"])         # v3 counts: no floor for a quantitative trait
    assert meta["validity_floor"] == "not applied (quantitative trait)", meta["validity_floor"]


def t_windows_meta_method(work):
    p, _, _ = windows_run(work, "w_random", "survival", meta_method="random effects (DerSimonian-Laird)", expect=2)
    assert "is not the IVW fixed effect" in p.stderr, p.stderr


def t_windows_slices(work):
    d = os.path.join(work, "w_surv", "out", "windows", "chr2_3000001_6000000")
    lines, meta, df = read_table(os.path.join(d, "B.sumstats.tsv.gz"))
    assert meta.get("stratum") == "B" and "multisusie_window" in meta, meta
    assert list(df["POS"]) == [4_900_000], list(df["POS"])


# ---------------------------------------------------------------------------------------------------
# LD and alleles
# ---------------------------------------------------------------------------------------------------
def t_ld_corrcoef(q, bcftools):
    from multisusie_ld import stratum_genotypes
    sf = os.path.join(q, "results", "multisusie", "toy", "inputs", "AFR.samples.txt")
    want = toy_slice_ids(q, "AFR")[:120]
    g = stratum_genotypes(os.path.join(q, "handoff", "genotypes", "chr22.phased.dose.vcf.gz"), "chr22", 10_000_001,
                          13_000_000, sf, want, bcftools)
    R = ld_from_z(g["Z"], g["poly"])
    assert R.dtype == np.float32, R.dtype
    D = genotypes_of(q, "AFR", want)
    poly = D.std(axis=0) > 0
    assert np.array_equal(poly, g["poly"]), "monomorphic variants differ"
    C = np.corrcoef(D[:, poly].astype(float), rowvar=False)
    diff = float(np.max(np.abs(R[np.ix_(poly, poly)] - C)))
    assert diff < 1e-5, f"max |R - corrcoef| = {diff}"
    assert np.array_equal(R[np.ix_(poly, poly)], R[np.ix_(poly, poly)].T), "not exactly symmetric"
    assert np.all(np.diag(R)[poly] == 1.0), "diagonal is not 1"
    assert np.all(np.isnan(R[~poly, :])) and np.all(np.isnan(np.diag(R)[~poly])), "monomorphic rows are not NaN"
    assert np.allclose(g["alt_freq"], D.mean(axis=0) / 2, atol=1e-6), "ALT frequency differs"
    return f"{int(poly.sum())} polymorphic variants, max |R - corrcoef| {diff:.2e}"


def t_check_ld_refuses():
    R = np.eye(3, dtype=np.float32)
    R[0, 1] = 0.5
    for bad, why in ((R, "symmetric"), (np.diag([1.0, 0.9, 1.0]).astype(np.float32), "diagonal")):
        try:
            check_ld(bad)
            raise AssertionError(f"a matrix that is not {why} was accepted")
        except InputError as e:
            assert why in str(e), str(e)


def t_plink2(q, bcftools, plink2):
    if not plink2:
        return ("SKIP", "plink2 is not on PATH")
    from multisusie_ld import stratum_genotypes
    d = os.path.join(WORK, "plink2")
    os.makedirs(d, exist_ok=True)
    sf = os.path.join(q, "results", "multisusie", "toy", "inputs", "EUR.samples.txt")
    want = toy_slice_ids(q, "EUR")[:60]
    g = stratum_genotypes(os.path.join(q, "handoff", "genotypes", "chr22.phased.dose.vcf.gz"), "chr22", 10_000_001,
                          13_000_000, sf, want, bcftools)
    R = ld_from_z(g["Z"], g["poly"])
    keep = [w for w, p in zip(want, g["poly"]) if p]
    with open(os.path.join(d, "ids.txt"), "w") as fh:
        fh.write("\n".join(keep) + "\n")
    with open(sf) as fh, open(os.path.join(d, "keep.txt"), "w") as out:
        out.write("#IID\n" + fh.read())
    cmd = [plink2, "--vcf", os.path.join(q, "handoff", "genotypes", "chr22.phased.dose.vcf.gz"), "--keep",
           os.path.join(d, "keep.txt"), "--extract", os.path.join(d, "ids.txt"), "--r-unphased", "square", "--threads", "1",
           "--memory", "640", "--out", os.path.join(d, "r")]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        log = open(os.path.join(d, "r.log")).read() if os.path.exists(os.path.join(d, "r.log")) else p.stdout + p.stderr
        return ("SKIP", f"this plink2 cannot write a square r matrix (exit {p.returncode}): {log.strip().splitlines()[-1][:160]}")
    f = [x for x in os.listdir(d) if x.startswith("r.") and x.endswith(("unphased.vcor1", "vcor1", "ld"))]
    assert f, f"plink2 wrote no matrix: {os.listdir(d)}"
    P = np.loadtxt(os.path.join(d, f[0]))
    vars_ = open(os.path.join(d, f[0] + ".vars")).read().split()
    assert vars_ == keep, "plink2's variant order differs"
    idx = [want.index(k) for k in keep]
    Rk = R[np.ix_(idx, idx)]
    # plink2 2.00a6 signs r on the minor allele; ours is on the ALT allele (the tables' coding): the same up to the
    # sign of the variants whose ALT allele is the major one
    sgn = np.where(g["alt_freq"][idx] > 0.5, -1.0, 1.0)
    diff = float(np.max(np.abs(np.outer(sgn, sgn) * Rk - P)))
    assert diff < 1e-4, f"max |R - plink2 r| after the minor-allele sign = {diff}"
    flipped = int(np.sum((np.sign(Rk) != np.sign(P)) & (np.abs(P) > 0.05)) // 2)
    return f"{len(keep)} variants, max |R - plink2| {diff:.2e} on plink2's minor-allele sign ({flipped} pairs differ in sign as written)"


def t_allele_mismatch(q, bcftools):
    o = os.path.join(q, "results", "multisusie", "toy")
    wid = first_window(q)
    src = os.path.join(o, "windows", wid)
    bad = os.path.join(WORK, "flip_slices")
    shutil.rmtree(bad, ignore_errors=True)
    shutil.copytree(src, bad)
    f = os.path.join(bad, "EUR.sumstats.tsv.gz")
    lines, meta, df = read_table(f)
    j = int(np.flatnonzero((df["EAF"] > 0.2) & (df["EAF"] < 0.8))[0])
    vid = df.loc[j, "ID"]
    c, p_, r, a = vid.split(":")
    df.loc[j, ["ID", "REF", "ALT"]] = [f"{c}:{p_}:{a}:{r}", a, r]
    df.loc[j, "BETA_TOTAL"] = -df.loc[j, "BETA_TOTAL"]
    df.loc[j, "EAF"] = 1 - df.loc[j, "EAF"]
    df["POS"] = df["POS"].astype(np.int64)
    from multisusie_common import write_table
    write_table(df, f, lines)
    p = run([os.path.join(BIN, "run_multisusie.py"), "--trait", "toy", "--windows", os.path.join(o, "windows.tsv"),
             "--window_id", wid, "--slices_dir", bad, "--inputs", os.path.join(o, "inputs", "strata.tsv"),
             "--geno_template", os.path.join(q, "handoff", "genotypes", "chr{chr}.phased.dose.vcf.gz"),
             "--bcftools", bcftools, "--out_dir", os.path.join(WORK, "flip_out")], expect=2)
    want = f"allele mismatch: {c}:{p_}:{a}:{r}"
    assert want in p.stderr, f"stderr does not name the variant ({want}): {p.stderr.strip()[-300:]}"
    assert not os.path.exists(os.path.join(WORK, "flip_out", "pip.tsv")), "outputs were written"
    return f"stopped on {c}:{p_}:{a}:{r}"


# ---------------------------------------------------------------------------------------------------
# end to end (quantitative toy)
# ---------------------------------------------------------------------------------------------------
def build_toy(work, bcftools, rscript):
    q = os.path.join(work, "toy_q")
    shutil.rmtree(q, ignore_errors=True)
    r = toy.make(q, "quantitative", seed=11, bcftools=bcftools, rscript=rscript)
    g = os.path.join(q, "results", "gwas", "toy")
    o = os.path.join(q, "results", "multisusie", "toy")
    env = dict(os.environ, GWAS_QC_DIR=os.path.join(q, "qc"))
    p = subprocess.run([rscript, os.path.join(BIN, "multisusie_inputs.R"), "--trait", "toy", "--strata", "EUR,AFR,AMR",
                        "--gwas_dir", g, "--out_dir", os.path.join(o, "inputs")], capture_output=True, text=True, env=env)
    assert p.returncode == 0, f"multisusie_inputs.R exit {p.returncode}: {p.stderr[-500:]}"
    run([os.path.join(BIN, "multisusie_windows.py"), "--trait", "toy", "--strata", "EUR,AFR,AMR", "--gwas_dir", g,
         "--meta", os.path.join(g, "POOLED.ivw_descriptive.sumstats.gz"), "--out_dir", o], env=env)
    return q, r


TOY = {}


def first_window(q):
    return rows(os.path.join(q, "results", "multisusie", "toy", "windows.tsv"))["WINDOW_ID"].iloc[0]


def toy_slice_ids(q, s):
    o = os.path.join(q, "results", "multisusie", "toy", "windows", first_window(q))
    return list(read_table(os.path.join(o, f"{s}.sumstats.tsv.gz"))[2]["ID"])


def genotypes_of(q, s, ids):
    """The stratum's dosages of these variants, from the simulation itself (not the VCF)."""
    r = TOY["r"]
    col = [r["ids"].index(v) for v in ids]
    return r["G"][s][:, col]


def t_e2e(q, bcftools):
    o = os.path.join(q, "results", "multisusie", "toy")
    env = dict(os.environ, GWAS_QC_DIR=os.path.join(q, "qc"))
    w = rows(os.path.join(o, "windows.tsv"))
    for wid in w["WINDOW_ID"]:
        run([os.path.join(BIN, "run_multisusie.py"), "--trait", "toy", "--windows", os.path.join(o, "windows.tsv"),
             "--window_id", wid, "--inputs", os.path.join(o, "inputs", "strata.tsv"),
             "--geno_template", os.path.join(q, "handoff", "genotypes", "chr{chr}.phased.dose.vcf.gz"),
             "--bcftools", bcftools, "--out_dir", os.path.join(o, "windows", wid)], env=env)
    run([os.path.join(BIN, "multisusie_merge.py"), "--trait", "toy", "--windows", os.path.join(o, "windows.tsv"),
         "--out_dir", o], env=env)
    _, meta, pip = read_table(os.path.join(o, "pip.tsv.gz"))
    cs = rows(os.path.join(o, "credible_sets.tsv"))
    causal = TOY["r"]["causal"][0]
    pc = float(pip.loc[pip["ID"] == causal, "PIP"].iloc[0])
    assert pc > 0.9, f"causal {causal} PIP {pc:.3f} <= 0.9"
    top = cs[cs["PURITY"] >= 0.5]
    assert causal in set(top["LEAD_ID"]), f"the causal variant leads no pure credible set: {cs[['CS_ID', 'LEAD_ID', 'PURITY']].to_dict('records')}"
    other = pip[(pip["ID"] != causal) & (pip["PIP"] > 0.5)]
    assert other.empty, f"non-causal variants with PIP > 0.5: {list(other['ID'])}"
    for s in ("EUR", "AFR", "AMR"):
        assert f"POST_MEAN_{s}" in pip and f"CENSORED_{s}" in pip, f"no columns for stratum {s}"
    wl, wmeta, _ = read_table(os.path.join(o, "windows", w["WINDOW_ID"].iloc[0], "pip.tsv"))
    for k in ("method", "settings", "converged", "niter", "input_sha256", "stratum_EUR", "quantitative"):
        assert k in wmeta, f"the window header has no '## {k}='"
    assert "a89e091d45297d983118438f116c3eb5bc1219ed" in wmeta["method"], wmeta["method"]
    assert "L=10" in wmeta["settings"] and "rho=0.75" in wmeta["settings"], wmeta["settings"]
    assert wmeta["converged"] == "true", wmeta["converged"]
    vr = float(wmeta["stratum_EUR"].split("varY ")[1].split(" ")[0])
    assert 0.5 < vr < 2, f"EUR varY {vr}"
    qc = os.listdir(os.path.join(q, "qc", "assertions.d"))
    for cid in ("multisusie_inputs", "multisusie_windows", "multisusie_converged", "multisusie_merge"):
        assert any(x.startswith(cid + ".") for x in qc), f"no QC verdict {cid}: {qc}"
    return f"causal {causal} PIP {pc:.3f}; {len(w)} window(s), {len(cs)} credible set(s) ({int((cs['PURITY'] < 0.5).sum())} low purity)"


def t_meta_compute(q):
    o = os.path.join(q, "results", "multisusie", "toy")
    g = os.path.join(q, "results", "gwas", "toy")
    oc = os.path.join(WORK, "meta_compute")
    run([os.path.join(BIN, "multisusie_windows.py"), "--trait", "toy", "--strata", "EUR,AFR,AMR", "--gwas_dir", g,
         "--meta", "compute", "--out_dir", oc])
    a = rows(os.path.join(o, "windows.tsv"))
    b = rows(os.path.join(oc, "windows.tsv"))
    assert list(a["WINDOW_ID"]) == list(b["WINDOW_ID"]) and list(a["HIT_IDS"]) == list(b["HIT_IDS"]), \
        f"file {list(a['HIT_IDS'])} vs compute {list(b['HIT_IDS'])}"


def run_window(q, extra=(), expect=0, slices=None, inputs=None, out="x"):
    o = os.path.join(q, "results", "multisusie", "toy")
    wid = first_window(q)
    args = [os.path.join(BIN, "run_multisusie.py"), "--trait", "toy", "--windows", os.path.join(o, "windows.tsv"),
            "--window_id", wid, "--inputs", inputs or os.path.join(o, "inputs", "strata.tsv"),
            "--geno_template", os.path.join(q, "handoff", "genotypes", "chr{chr}.phased.dose.vcf.gz"),
            "--bcftools", BCFTOOLS, "--out_dir", os.path.join(WORK, out), *extra]
    if slices:
        args += ["--slices_dir", slices]
    env = dict(os.environ, GWAS_QC_DIR=os.path.join(WORK, out + "_qc"))
    return run(args, env=env, expect=expect)


def edit_inputs(q, name, fn):
    import pandas as pd
    o = os.path.join(q, "results", "multisusie", "toy", "inputs", "strata.tsv")
    df = pd.read_csv(o, sep="\t", dtype=str, keep_default_na=False)
    fn(df)
    f = os.path.join(WORK, name)
    df.to_csv(f, sep="\t", index=False)
    return f


def t_moved_inputs_geno_stratum(q):
    """The Nextflow route: the inputs folder staged elsewhere (SAMPLES paths that no longer exist, the files beside
    strata.tsv) and one VCF per stratum (--geno_stratum): the same PIPs as the bash route; the refusals."""
    import pandas as pd
    o = os.path.join(q, "results", "multisusie", "toy")
    wid = first_window(q)
    vcf = os.path.join(q, "handoff", "genotypes", "chr22.phased.dose.vcf.gz")
    moved = os.path.join(WORK, "moved_inputs")
    shutil.rmtree(moved, ignore_errors=True)
    shutil.copytree(os.path.join(o, "inputs"), moved)
    df = pd.read_csv(os.path.join(moved, "strata.tsv"), sep="\t", dtype=str, keep_default_na=False)
    df["SAMPLES"] = [os.path.join(WORK, "no_such_dir", os.path.basename(f)) for f in df["SAMPLES"]]
    df.to_csv(os.path.join(moved, "strata.tsv"), sep="\t", index=False)
    strata = list(df["STRATUM"])

    def go(out, geno, inputs=os.path.join(moved, "strata.tsv"), expect=0):
        args = [os.path.join(BIN, "run_multisusie.py"), "--trait", "toy", "--windows", os.path.join(o, "windows.tsv"),
                "--window_id", wid, "--inputs", inputs, "--bcftools", BCFTOOLS, "--out_dir", os.path.join(WORK, out), *geno]
        return run(args, env=dict(os.environ, GWAS_QC_DIR=os.path.join(WORK, out + "_qc")), expect=expect)
    run_window(q, out="ref_template")
    go("moved", [a for s in strata for a in ("--geno_stratum", f"{s}={vcf}")])
    ref = rows(os.path.join(WORK, "ref_template", "pip.tsv"))
    got = rows(os.path.join(WORK, "moved", "pip.tsv"))
    assert list(ref["ID"]) == list(got["ID"]) and np.allclose(ref["PIP"].astype(float), got["PIP"].astype(float), atol=1e-6), \
        "moved inputs + --geno_stratum: PIPs differ from the --geno_template run"
    p = go("one_missing", ["--geno_stratum", f"{strata[0]}={vcf}"], expect=2)
    assert "has no VCF for stratum" in p.stderr, p.stderr[-300:]
    p = go("both", ["--geno_stratum", f"{strata[0]}={vcf}", "--geno_template", vcf], expect=2)
    assert "give exactly one of" in p.stderr, p.stderr[-300:]
    p = go("twice", [a for s in strata + strata[:1] for a in ("--geno_stratum", f"{s}={vcf}")], expect=2)
    assert "given twice" in p.stderr, p.stderr[-300:]
    os.remove(os.path.join(moved, os.path.basename(df["SAMPLES"].iloc[0])))
    p = go("gone", [a for s in strata for a in ("--geno_stratum", f"{s}={vcf}")], expect=2)
    assert "is neither at" in p.stderr, p.stderr[-300:]
    return f"{len(ref)} variants, the same PIPs; a stratum without a VCF, both options, a stratum twice, a samples file nowhere: refused"


def t_refuse_wrong_samples(q):
    def swap(df):                         # the EUR stratum's samples file replaced by another set of the same size
        n = int(df.loc[df["STRATUM"] == "EUR", "N"].iloc[0])
        afr = open(df.loc[df["STRATUM"] == "AFR", "SAMPLES"].iloc[0]).read().split()
        amr = open(df.loc[df["STRATUM"] == "AMR", "SAMPLES"].iloc[0]).read().split()
        f = os.path.join(WORK, "wrong_samples.txt")
        open(f, "w").write("\n".join((afr + amr)[:n]) + "\n")
        df.loc[df["STRATUM"] == "EUR", "SAMPLES"] = f
    p = run_window(q, inputs=edit_inputs(q, "wrong.tsv", swap), expect=2, out="wrong")
    assert "EUR:" in p.stderr and "not the samples or the allele coding" in p.stderr, p.stderr[-400:]


def t_refuse_binary(q):
    def binary(df):
        df["MODEL"] = "binary"
    p = run_window(q, inputs=edit_inputs(q, "binary.tsv", binary), expect=2, out="binary")
    assert "binary" in p.stderr, p.stderr[-300:]


def t_refuse_n(q):
    def n(df):
        df.loc[df["STRATUM"] == "AFR", "N"] = "401"
    p = run_window(q, inputs=edit_inputs(q, "n.tsv", n), expect=2, out="n")
    assert "AFR" in p.stderr and "401" in p.stderr, p.stderr[-300:]


def t_nonconverged(q):
    run_window(q, extra=("--max_iter", "1"), out="nc")
    _, meta, _ = read_table(os.path.join(WORK, "nc", "pip.tsv"))
    assert meta["converged"] == "false", meta["converged"]
    v = open(os.path.join(WORK, "nc_qc", "assertions.d", f"multisusie_converged.toy.{first_window(q)}.tsv")).read().split("\t")
    assert v[1] == "FAIL", v
    run_window(q, extra=("--max_iter", "1", "--fail_nonconverged"), expect=3, out="nc3")


def t_residual_fallback():
    """A case the package cannot fit with its residual-variance estimate: 40 independent variants (R = I), each with
    z = 3 in two strata of n = 30. Ten single effects then 'explain' more than the phenotype's variance, the estimate
    goes below 0 and multisusie_rss stops on an assertion. The pipeline refits with it fixed at varY."""
    sys.path.insert(0, BIN)
    import numpy as np
    import run_multisusie as rm
    P, K = 40, 2
    b = [np.full(P, 0.3) for _ in range(K)]
    se = [np.full(P, 0.1) for _ in range(K)]
    mac = [np.full(P, 1000.0) for _ in range(K)]

    def make():
        return [np.eye(P, dtype=np.float32) for _ in range(K)]
    try:
        rm.fit_multisusie(make(), b, se, [1.0] * K, [30.0] * K, mac, L=10, mac_thresh=0)
        raise AssertionError("the package fitted the inconsistent case with its residual-variance estimate: the test "
                             "case no longer exercises the refit")
    except rm.FitFailure as e:
        why = str(e)
    assert "residual variance below 0" in why or "went below 0" in why, why
    r = rm.fit_with_fallback(make, b, se, [1.0] * K, [30.0] * K, mac, L=10, mac_thresh=0)
    assert r["residual_variance"] == "fixed" and r["refit_reason"], (r["residual_variance"], r["refit_reason"])
    assert np.allclose(r["sigma2"], 1.0) and np.all(np.isfinite(r["pip"])), r["sigma2"]
    r2 = rm.fit_with_fallback(make, b, se, [1.0] * K, [30.0] * K, mac, residual_variance="fixed", L=10, mac_thresh=0)
    assert r2["residual_variance"] == "fixed" and not r2["refit_reason"]
    assert np.allclose(r["pip"], r2["pip"], atol=1e-5), "the refit and a fixed fit differ"
    try:
        rm.fit_with_fallback(make, b, se, [1.0] * K, [30.0] * K, mac, residual_variance="sometimes")
        raise AssertionError("an unknown residual_variance was accepted")
    except ValueError:
        pass
    return f"estimate failed ({why[:60]}...); refit fixed at varY, converged {r['converged']}"


def t_residual_header(q):
    run_window(q, out="rv_est")
    _, m1, p1 = read_table(os.path.join(WORK, "rv_est", "pip.tsv"))
    assert m1["residual_variance"] == "estimated (the package's)", m1["residual_variance"]
    run_window(q, extra=("--residual_variance", "fixed"), out="rv_fix")
    _, m2, p2 = read_table(os.path.join(WORK, "rv_fix", "pip.tsv"))
    assert m2["residual_variance"] == "fixed at varY (--residual_variance fixed)", m2["residual_variance"]
    causal = TOY["r"]["causal"][0]
    pc = float(p2.loc[p2["ID"] == causal, "PIP"].iloc[0])
    assert pc > 0.9, f"causal PIP {pc:.3f} with the residual variance fixed"
    assert "residual_variance=estimate" in m1["settings"], m1["settings"]
    return f"headers say which; causal PIP {pc:.3f} with it fixed"


def t_merge_rule():
    import pandas as pd
    from multisusie_common import write_table
    d = os.path.join(WORK, "merge")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    wcols = ["WINDOW_ID", "CHR", "START", "END", "CENTRAL_START", "CENTRAL_END", "N_HITS", "LEAD_ID", "LEAD_P", "LEAD_SOURCE",
             "HIT_IDS", "REASON"]
    w = pd.DataFrame([["chr1_1000001_4000000", "chr1", 1_000_001, 4_000_000, 2_000_001, 3_000_000, 1, "x", 1e-9, "A", "x", "r"],
                      ["chr1_2000001_5000000", "chr1", 2_000_001, 5_000_000, 3_000_001, 4_000_000, 1, "y", 1e-9, "A", "y", "r"]],
                     columns=wcols)
    write_table(w, os.path.join(d, "windows.tsv"), ["## trait=t", "## model=quantitative", "## strata=A,B"])
    # v1 2.5 Mb: central in window 1 only (also in window 2? no: window 2 starts at 2,000,001 -> it is there, off-centre)
    # v2 3.5 Mb: central in window 2; v3 4.5 Mb: in window 2 only, off-centre (its central window was not run)
    pip = {"chr1_1000001_4000000": [("chr1:2500000:A:G", 2_500_000, 0.80, 1), ("chr1:3500000:A:G", 3_500_000, 0.30, 0)],
           "chr1_2000001_5000000": [("chr1:2500000:A:G", 2_500_000, 0.40, 0), ("chr1:3500000:A:G", 3_500_000, 0.90, 1),
                                    ("chr1:4500000:A:G", 4_500_000, 0.20, 0)]}
    for wid, rs in pip.items():
        os.makedirs(os.path.join(d, "windows", wid))
        df = pd.DataFrame([{"ID": v, "CHR": "chr1", "POS": p, "REF": "A", "ALT": "G", "PIP": x, "POST_MEAN_A": 0.0,
                            "POST_SD_A": 0.1, "CENSORED_A": ".", "POST_MEAN_B": 0.0, "POST_SD_B": 0.1, "CENSORED_B": ".",
                            "CS_ID": ".", "IN_CENTRAL": c, "WINDOW_ID": wid} for v, p, x, c in rs])
        head = ["## trait=t", "## model=quantitative", "## converged=true", "## niter=5", "## method=m", "## settings=s"]
        write_table(df, os.path.join(d, "windows", wid, "pip.tsv"), head)
        write_table(pd.DataFrame(columns=["WINDOW_ID", "CS_ID", "SIZE", "COVERAGE", "PURITY", "PURITY_FLAG", "LEAD_ID",
                                          "LEAD_PIP", "N_IN_CENTRAL", "VARIANTS"]),
                    os.path.join(d, "windows", wid, "credible_sets.tsv"), head)
    run([os.path.join(BIN, "multisusie_merge.py"), "--trait", "t", "--windows", os.path.join(d, "windows.tsv"), "--out_dir", d])
    m = rows(os.path.join(d, "pip.tsv.gz")).set_index("ID")
    assert abs(m.loc["chr1:2500000:A:G", "PIP"] - 0.80) < 1e-9 and m.loc["chr1:2500000:A:G", "PIP_RULE"] == "central", m
    assert abs(m.loc["chr1:3500000:A:G", "PIP"] - 0.90) < 1e-9 and m.loc["chr1:3500000:A:G", "PIP_WINDOW"] == "chr1_2000001_5000000", m
    assert abs(m.loc["chr1:4500000:A:G", "PIP"] - 0.20) < 1e-9 and m.loc["chr1:4500000:A:G", "PIP_RULE"].startswith("min_of_"), m
    # a missing window output stops the merge
    os.remove(os.path.join(d, "windows", "chr1_2000001_5000000", "pip.tsv"))
    run([os.path.join(BIN, "multisusie_merge.py"), "--trait", "t", "--windows", os.path.join(d, "windows.tsv"), "--out_dir", d],
        expect=2)


# ---------------------------------------------------------------------------------------------------
def main():
    global WORK, BCFTOOLS
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True)
    ap.add_argument("--bcftools", default=shutil.which("bcftools"))
    ap.add_argument("--rscript", default=shutil.which("Rscript"))
    ap.add_argument("--plink2", default=shutil.which("plink2"))
    a = ap.parse_args()
    WORK, BCFTOOLS = a.work, a.bcftools
    os.makedirs(WORK, exist_ok=True)
    print("windows")
    check("grid: 3 Mb every 1 Mb, central 1 Mb, first window", t_grid)
    check("hit rule + validity floor + long-range LD (survival)", lambda: t_windows_survival(WORK))
    check("quantitative: no floor; --exclude none", lambda: t_windows_quantitative_none(WORK))
    check("the meta must be the IVW fixed effect", lambda: t_windows_meta_method(WORK))
    check("window slices carry the stratum's rows and ## lines", lambda: t_windows_slices(WORK))
    check("check_ld refuses a non-symmetric matrix and a non-unit diagonal", t_check_ld_refuses)
    missing = [n for n, v in (("bcftools", a.bcftools), ("Rscript", a.rscript)) if not v]
    try:
        import MultiSuSiE  # noqa: F401
        have_msus = True
    except ImportError as e:
        have_msus, msus_err = False, str(e)
    if missing:
        for n in ("toy data", "LD", "alleles", "e2e", "refusals", "converge", "merge"):
            report(n, "SKIP", f"{', '.join(missing)} not on PATH")
    else:
        print("toy data (quantitative, 3 strata, 1 causal)")
        try:
            q, r = build_toy(WORK, a.bcftools, a.rscript)
            TOY["r"] = r
            report("toy built: inputs.R and windows ran", "PASS", f"causal {r['causal'][0]}")
        except Exception as e:
            report("toy built: inputs.R and windows ran", "FAIL", f"{type(e).__name__}: {e}")
            q = None
        if q:
            print("LD")
            check("LD = corrcoef on the tested samples; float32, symmetric, unit diagonal", lambda: t_ld_corrcoef(q, a.bcftools))
            check("LD agrees with plink2 --r-unphased", lambda: t_plink2(q, a.bcftools, a.plink2))
            check("--meta compute chooses the same windows as the pooled file", lambda: t_meta_compute(q))
            print("MultiSuSiE")
            if not have_msus:
                for n in ("alleles", "e2e", "refusals", "converge"):
                    report(n, "SKIP", f"MultiSuSiE does not import in {sys.executable}: {msus_err}")
            else:
                check("allele mismatch stops the run, naming the variant", lambda: t_allele_mismatch(q, a.bcftools))
                check("end to end: causal PIP > 0.9, header, QC verdicts", lambda: t_e2e(q, a.bcftools))
                check("refuses samples that are not the tested ones (EAF check)", lambda: t_refuse_wrong_samples(q))
                check("inputs folder moved + one VCF per stratum (--geno_stratum, the Nextflow route): the same PIPs",
                      lambda: t_moved_inputs_geno_stratum(q))
                check("refuses a binary trait", lambda: t_refuse_binary(q))
                check("refuses a stratum N that disagrees with the null", lambda: t_refuse_n(q))
                check("not converged: header false, QC FAIL, exit 0 / 3", lambda: t_nonconverged(q))
                check("--residual_variance estimate / fixed: said in the header; causal found either way",
                      lambda: t_residual_header(q))
    if have_msus:
        check("residual variance below 0: the fit fails, the refit fixes it at varY (fit_with_fallback)", t_residual_fallback)
    else:
        report("residual-variance refit", "SKIP", f"MultiSuSiE does not import in {sys.executable}")
    print("merge")
    check("central-1 Mb rule, else the smallest PIP; a missing window stops it", t_merge_rule)
    print(f"test_units: {RESULTS['PASS']} PASS, {RESULTS['FAIL']} FAIL, {RESULTS['SKIP']} SKIP")
    return 1 if RESULTS["FAIL"] else 0


if __name__ == "__main__":
    sys.exit(main())
