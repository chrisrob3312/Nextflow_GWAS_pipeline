#!/usr/bin/env python3
"""
Self-test for bin/opera_tools.py (the OPERA wrapper: Wu et al. 2023, Cell Genomics, PMID 37601976).

The real opera_Linux is not run here. A fake `opera` (written below) checks the inputs the way OPERA's
source does (the .ma has 8 columns and starts with SNP; the query file has 14 columns and starts with SNP;
--besd-flist lists BESD prefixes) and writes files with OPERA's own names and headers (OPERA.cpp:
<out>.pi, <out>.var, <out>_<k>_expos_assoc.ppa, <out>_combo.res, <out>.smr; the FDR / FPR log lines).
It records every command line. Checks:

  * make-ma: variant IDs become the LD reference's .bim IDs (alleles matched in either order); unmatched,
    duplicated and incomplete rows counted; a Tractor-style table (BETA_TOTAL only) is refused unless its
    columns are named; no N and no --n is refused;
  * make-query: 14 columns in OPERA's order; probe IDs <dataset>__<gene> with a probe map; gene positions from
    --gene-pos; a gene without a position is left out and named; a table without alleles is refused;
  * make-besd / run: the commands OPERA's README gives (stage 1 --estimate-pi; stage 2 --chr per chromosome
    with --prior-pi-file / --prior-var-file); exposures in --besd-flist order;
  * parse: every exposure of _combo.res mapped to its dataset by position, .ppa rows by probe ID; the .pi
    posterior means and the log's FDR / FPR kept as OPERA wrote them;
  * fail closed (exit 2 / 1, no result table): no opera program, opera exiting non-zero, opera exiting 0
    without its output, a missing BESD file, no LD reference.

    python3 tests/test_opera_tools.py          (exit 0 only if every check passed)
Light: a few toy rows; one process; no R.
"""
import os
import shutil
import stat
import subprocess
import sys
import tempfile

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "bin", "opera_tools.py")
PY = sys.executable
npass = 0
nfail = 0


def check(cond, what, detail=""):
    global npass, nfail
    if cond:
        npass += 1
        print("  ok   " + what)
    else:
        nfail += 1
        print("  FAIL " + what + ("\n       " + detail.replace("\n", "\n       ") if detail else ""))


FAKE_OPERA = r'''#!/usr/bin/env python3
import itertools, os, sys
argv = sys.argv[1:]
with open(os.environ["FAKE_OPERA_LOG"], "a") as fh:
    fh.write(" ".join(argv) + "\n")
mode = os.environ.get("FAKE_OPERA_MODE", "")
if mode == "fail":
    print("ERROR: fake failure"); sys.exit(1)
def arg(k):
    return argv[argv.index(k) + 1] if k in argv else None
out = arg("--out")
if "--make-besd" in argv:
    rows = [l.rstrip("\n").split("\t") for l in open(arg("--qfile"))]
    assert rows[0][0].upper() == "SNP" and all(len(r) == 14 for r in rows), "query file: 14 columns, SNP first"
    probes = {}
    for r in rows[1:]:
        probes[r[6]] = (r[7], r[8], r[9], r[10])
    open(out + ".besd", "w").write("fake")
    open(out + ".esi", "w").write("".join(f"{r[1]}\t{r[0]}\t0\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\n" for r in rows[1:]))
    open(out + ".epi", "w").write("".join(f"{v[0]}\t{p}\t0\t{v[1]}\t{v[2]}\t{v[3]}\n" for p, v in probes.items()))
    sys.exit(0)
ma = [l.split() for l in open(arg("--gwas-summary"))]
assert ma[0][0].upper() == "SNP" and all(len(r) == 8 for r in ma), ".ma: 8 columns, SNP first"
assert ("--bfile" in argv) != ("--mbfile" in argv), "one LD reference flag"
prefixes = [l.strip() for l in open(arg("--besd-flist")) if l.strip()]
m = len(prefixes)
epis = [[l.split() for l in open(p + ".epi")] for p in prefixes]
if "--estimate-pi" in argv:
    if mode == "no_pi":
        sys.exit(0)
    combos = list(itertools.product([0, 1], repeat=m))
    hdr = "Posteriors\t" + "\t".join(f"Pi{i+1}({':'.join(map(str, c))})" for i, c in enumerate(combos))
    mean = [0.6] + [0.4 / (len(combos) - 1)] * (len(combos) - 1)
    open(out + ".pi", "w").write(hdr + "\nMean\t" + "\t".join(f"{x:g}" for x in mean) + "\nSD\t" + "\t".join("0.1" for _ in combos) + "\n")
    open(out + ".var", "w").write("Variance\t" + "\t".join("2.000000e-02" for _ in range(m)) + "\n")
    sys.exit(0)
assert "--prior-pi-file" in argv and "--prior-var-file" in argv and "--chr" in argv
c = arg("--chr")
if mode == "no_combo":
    sys.exit(0)
probes = [[e for e in ep if e[0] == c] for ep in epis]
# one locus per chromosome: the first probe of each exposure on it (NA where an exposure has none)
ids = [(p[0][1], p[0][3]) if p else ("NA", "NA") for p in probes]
marg = [list(s) for k in range(1, m + 1) for s in itertools.combinations(range(1, m + 1), k)]
lab = lambda s: ",".join(map(str, s))
hdr = "Chr\t" + "\t".join(f"Expo{j}_ID\tExpo{j}_bp" for j in range(1, m + 1)) + "\tPPA(0)\t" + "\t".join(f"PPA({lab(s)})" for s in marg) + "\t" + "\t".join(f"p_HEIDI({lab(s)})" for s in marg)
vals = [c] + [x for i in ids for x in i] + ["0.01"] + [f"{0.95 if s == [m] else 0.2:g}" for s in marg] + ["0.5" if s == [m] else "NA" for s in marg]
open(out + "_combo.res", "w").write(hdr + "\n" + "\t".join(vals) + "\n")
# the last exposure alone passes the thresholds: one row in _1_expos_assoc.ppa (Expo1 = that exposure's probe)
for k in range(1, m + 1):
    h = "Chr\t" + "\t".join(f"Expo{j}_ID\tExpo{j}_bp" for j in range(1, k + 1)) + f"\tPPA({lab(range(1, k + 1))})\tp_HEIDI({lab(range(1, k + 1))})"
    body = ""
    if k == 1 and ids[m - 1][0] != "NA":
        body = f"{c}\t{ids[m-1][0]}\t{ids[m-1][1]}\t0.95\t0.5\n"
    open(f"{out}_{k}_expos_assoc.ppa", "w").write(h + "\n" + body)
smr_h = "probeID\tProbeChr\tGene\tProbe_bp\ttopSNP\ttopSNP_chr\ttopSNP_bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_GWAS\tb_eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_HEIDI"
smr = [f"{p[1]}\t{c}\t{p[4]}\t{p[3]}\trsX\t{c}\t1\tA\tG\t0.3\t0.1\t0.01\t1e-3\t0.5\t0.05\t1e-20\t0.2\t0.02\t1e-3\t0.4\t20" for ep in probes for p in ep]
open(out + ".smr", "w").write(smr_h + "\n" + "".join(s + "\n" for s in smr))
print(f"The estimated FDR is 0.0391616 for combinatorial associations between 1 exposure(s) and 1 outcome.")
print(f"The estimated FPR is 0.0168247 for combinatorial associations between 1 exposure(s) and 1 outcome.")
'''


def main():
    W = tempfile.mkdtemp(prefix="opera_tools_")
    fakebin = os.path.join(W, "fakebin")
    os.makedirs(fakebin)
    fake = os.path.join(fakebin, "opera")
    with open(fake, "w") as fh:
        fh.write(FAKE_OPERA.replace("#!/usr/bin/env python3", "#!" + PY, 1))
    os.chmod(fake, os.stat(fake).st_mode | stat.S_IEXEC)
    flog = os.path.join(W, "opera_calls.txt")
    base_env = dict(os.environ, FAKE_OPERA_LOG=flog, PATH=fakebin + os.pathsep + os.environ.get("PATH", ""))
    base_env.pop("OPERA_BIN", None)
    noop_env = dict(base_env, PATH=os.path.dirname(PY) + os.pathsep + "/usr/bin:/bin")

    def run(args, env=None):
        p = subprocess.run([PY, "-I", SCRIPT] + args, capture_output=True, text=True, env=env or base_env, cwd=W)
        return p.returncode, p.stdout, p.stderr

    J = lambda *a: os.path.join(W, *a)
    # LD reference: chr1 (3 SNPs) and chr2 (2 SNPs), one .bim
    with open(J("ld.bim"), "w") as fh:
        fh.write("1\trs1\t0\t100\tA\tG\n1\trs2\t0\t200\tC\tT\n1\trs3\t0\t300\tA\tC\n2\trs4\t0\t100\tG\tT\n2\trs5\t0\t500\tA\tG\n")
    for ext in (".bed", ".fam"):
        open(J("ld" + ext), "w").write("x")
    # GWAS: rs1 alleles in the other order, rs3 not in the reference at this allele pair, one row without SE
    pd.DataFrame({"CHR": [1, 1, 1, 2, 2, 2], "POS": [100, 200, 300, 100, 500, 900], "REF": ["G", "C", "A", "G", "A", "A"],
                  "ALT": ["A", "T", "T", "T", "G", "C"], "BETA": [0.1, -0.2, 0.3, 0.05, 0.2, 0.1],
                  "SE": [0.05, 0.05, 0.05, None, 0.05, 0.05], "P": [0.04, 1e-4, 1e-9, 0.3, 1e-5, 0.05],
                  "EAF": [0.3, 0.2, 0.1, 0.4, 0.5, 0.2], "N": [1000] * 6}).to_csv(J("gwas.tsv"), sep="\t", index=False)

    print("make-ma")
    rc, out, err = run(["make-ma", "--gwas", J("gwas.tsv"), "--bim", J("ld.bim"), "--out", J("g.ma")])
    ma = pd.read_csv(J("g.ma"), sep="\t") if rc == 0 else None
    check(rc == 0 and list(ma.columns) == ["SNP", "A1", "A2", "freq", "b", "se", "p", "N"], "the 8 COJO columns in order", err)
    check(rc == 0 and list(ma["SNP"]) == ["rs1", "rs2", "rs5"] and ma.loc[0, "A1"] == "A" and ma.loc[0, "b"] == 0.1,
          "IDs from the .bim (rs1 matched with its alleles in the other order; A1 stays the effect allele, b unchanged)",
          "" if ma is None else ma.to_string())
    check(rc == 0 and "2 not in the LD reference, 1 without beta / positive se / p / N" in out, "unmatched and incomplete rows counted", out)
    pd.read_csv(J("gwas.tsv"), sep="\t").rename(columns={"BETA": "BETA_TOTAL", "SE": "SE_TOTAL", "P": "P_TOTAL"}).to_csv(J("tractor.tsv"), sep="\t", index=False)
    rc, out, err = run(["make-ma", "--gwas", J("tractor.tsv"), "--bim", J("ld.bim"), "--out", J("t.ma")])
    check(rc == 2 and "REFUSED" in err and "beta / se" in err and not os.path.exists(J("t.ma")),
          "a Tractor table (BETA_TOTAL only) is refused: which effect column OPERA gets is not picked silently", err)
    rc, out, err = run(["make-ma", "--gwas", J("tractor.tsv"), "--bim", J("ld.bim"), "--out", J("t.ma"),
                        "--beta-col", "BETA_TOTAL", "--se-col", "SE_TOTAL", "--p-col", "P_TOTAL"])
    check(rc == 0 and os.path.exists(J("t.ma")), "... and runs when its columns are named", err)
    pd.read_csv(J("gwas.tsv"), sep="\t").drop(columns=["N"]).to_csv(J("non.tsv"), sep="\t", index=False)
    rc, out, err = run(["make-ma", "--gwas", J("non.tsv"), "--bim", J("ld.bim"), "--out", J("n.ma")])
    check(rc == 2 and "no N column and no --n" in err, "no N column and no --n: refused", err)

    print("make-query")
    # two eQTL datasets; S2 has gene positions only through --gene-pos, and GX has none
    q1 = pd.DataFrame({"variant_id": ["a", "b", "c"], "chr": [1, 1, 2], "pos": [100, 200, 500], "ref": ["G", "C", "A"],
                       "alt": ["A", "T", "G"], "gene": ["G1", "G1", "G2"], "beta": [0.5, 0.2, 0.4], "se": [0.05, 0.05, 0.05],
                       "pvalue": [1e-20, 1e-4, 1e-10], "gene_chr": [1, 1, 2], "gene_pos": [150, 150, 450],
                       "qtl_type": "eqtl", "dataset": "S1"})
    q1.to_csv(J("s1.tsv.gz"), sep="\t", index=False, compression="gzip")
    q2 = pd.DataFrame({"variant_id": ["a", "b", "x"], "chr": [1, 1, 1], "pos": [100, 200, 200], "ref": ["G", "C", "C"],
                       "alt": ["A", "T", "T"], "gene": ["G1", "G1", "GX"], "beta": [0.3, 0.1, 0.2], "se": [0.05, 0.05, 0.05],
                       "qtl_type": "mqtl", "dataset": "S2"})
    q2.to_csv(J("s2.tsv.gz"), sep="\t", index=False, compression="gzip")
    pd.DataFrame({"gene": ["G1"], "chr": [1], "bp": [160], "strand": ["+"]}).to_csv(J("genepos.tsv"), sep="\t", index=False)
    rc, out, err = run(["make-query", "--qtl", J("s1.tsv.gz"), "--dataset", "S1", "--qtl-type", "eqtl", "--bim", J("ld.bim"),
                        "--out", J("s1.query"), "--probe-map", J("s1.map")])
    q = pd.read_csv(J("s1.query"), sep="\t") if rc == 0 else None
    check(rc == 0 and list(q.columns) == ["SNP", "Chr", "BP", "A1", "A2", "Freq", "Probe", "Probe_Chr", "Probe_bp", "Gene",
                                          "Orientation", "b", "se", "p"], "the 14 query columns in OPERA's order", err)
    check(rc == 0 and list(q["SNP"]) == ["rs1", "rs2", "rs5"] and list(q["Probe"]) == ["S1__G1", "S1__G1", "S1__G2"]
          and list(q["Probe_bp"]) == [150, 150, 450], "SNP IDs from the .bim; probe IDs per dataset; gene positions from the table",
          "" if q is None else q.to_string())
    pm = pd.read_csv(J("s1.map"), sep="\t") if rc == 0 else None
    check(rc == 0 and list(pm.columns) == ["probe_id", "dataset", "qtl_type", "gene"] and len(pm) == 2, "probe map written", err)
    rc, out, err = run(["make-query", "--qtl", J("s2.tsv.gz"), "--dataset", "S2", "--qtl-type", "mqtl", "--bim", J("ld.bim"),
                        "--gene-pos", J("genepos.tsv"), "--out", J("s2.query"), "--probe-map", J("s2.map")])
    q = pd.read_csv(J("s2.query"), sep="\t") if rc == 0 else None
    check(rc == 0 and list(q["Probe"].unique()) == ["S2__G1"] and list(q["Probe_bp"].unique()) == [160]
          and list(q["Orientation"].unique()) == ["+"] and "1 genes without a position left out (GX)" in out
          and q["p"].notna().all(), "--gene-pos fills positions; GX (no position) left out and named; p from beta / se",
          out + err)
    q2.drop(columns=["ref", "alt"]).to_csv(J("noall.tsv"), sep="\t", index=False)
    rc, out, err = run(["make-query", "--qtl", J("noall.tsv"), "--dataset", "S2", "--bim", J("ld.bim"),
                        "--gene-pos", J("genepos.tsv"), "--out", J("x.query"), "--probe-map", J("x.map")])
    check(rc == 2 and "no ref / alt column" in err and not os.path.exists(J("x.query")), "a QTL table without alleles is refused", err)
    rc, out, err = run(["make-query", "--qtl", J("s2.tsv.gz"), "--dataset", "S2", "--bim", J("ld.bim"),
                        "--out", J("y.query"), "--probe-map", J("y.map")])
    check(rc == 2 and "no gene has a position" in err, "no gene position anywhere: refused", err)

    print("make-besd")
    rc, out, err = run(["make-besd", "--query", J("s1.query"), "--out", J("s1")], env=noop_env)
    check(rc == 2 and "OPERA program is not available" in err and not os.path.exists(J("s1.besd")),
          "no opera program: refused, no BESD written", err)
    for s in ("s1", "s2"):
        rc, out, err = run(["make-besd", "--query", J(s + ".query"), "--out", J(s)])
        check(rc == 0 and all(os.path.exists(J(s + e)) for e in (".besd", ".esi", ".epi")), f"{s}: BESD made by opera --qfile --make-besd", err)
    calls = open(flog).read().splitlines()
    check(calls[:1] == [f"--qfile {J('s1.query')} --make-besd --out {J('s1')}"], "make-besd command as in OPERA's SMR.cpp", calls[:1] and calls[0])

    print("run")
    pd.DataFrame({"besd_prefix": [J("s1"), J("s2")], "dataset": ["S1", "S2"], "qtl_type": ["eqtl", "mqtl"],
                  "probe_map": [J("s1.map"), J("s2.map")]}).to_csv(J("exposures.tsv"), sep="\t", index=False)
    open(flog, "w").close()
    rc, out, err = run(["run", "--exposures", J("exposures.tsv"), "--gwas-ma", J("g.ma"), "--bfile", J("ld"),
                        "--out", J("res"), "--threads", "2"])
    calls = open(flog).read().splitlines()
    fl = J("res.besd_flist.txt")
    check(rc == 0 and len(calls) == 3, "stage 1 then stage 2 on chromosomes 1 and 2 (those with probes)", err + "\n" + "\n".join(calls))
    check(calls and calls[0] == f"--besd-flist {fl} --gwas-summary {J('g.ma')} --bfile {J('ld')} --thread-num 2 --estimate-pi --out {J('res.stage1')}",
          "stage 1 command: --besd-flist --gwas-summary --bfile --estimate-pi --out", calls[0] if calls else "")
    check(len(calls) > 1 and f"--chr 1 --prior-pi-file {J('res.stage1.pi')} --prior-var-file {J('res.stage1.var')} --print-smr-res --print-combo-ppa-res --thresh-ppa 0.9 --thresh-heidi 0.01 --out {J('res.chr1')}" in calls[1],
          "stage 2 command: --chr, the stage-1 .pi / .var, --print-smr-res, --print-combo-ppa-res, thresholds", calls[1] if len(calls) > 1 else "")
    check(open(fl).read().split() == [J("s1"), J("s2")], "--besd-flist in exposures order")
    a = pd.read_csv(J("res.opera.tsv"), sep="\t") if rc == 0 else None
    check(rc == 0 and len(a) == 1 and a.loc[0, "dataset"] == "S2" and a.loc[0, "gene"] == "G1" and a.loc[0, "qtl_type"] == "mqtl"
          and a.loc[0, "ppa"] == 0.95 and a.loc[0, "p_heidi"] == 0.5,
          ".ppa row mapped to its dataset through the probe ID (S2__G1 -> S2, G1, mqtl); PPA and p_HEIDI as OPERA wrote them",
          "" if a is None else a.to_string())
    cb = pd.read_csv(J("res.opera.combo.tsv"), sep="\t") if rc == 0 else None
    r2 = cb[(cb["chr"] == 1) & (cb["combination"] == "PPA(2)")] if cb is not None else None
    r12 = cb[(cb["chr"] == 1) & (cb["combination"] == "PPA(1,2)")] if cb is not None else None
    check(rc == 0 and len(r2) == 1 and r2["dataset"].iloc[0] == "S2" and r2["ppa"].iloc[0] == 0.95 and r2["p_heidi"].iloc[0] == 0.5
          and r12["dataset"].iloc[0] == "S1;S2" and r12["gene"].iloc[0] == "G1;G1",
          "_combo.res: PPA(2) is the 2nd BESD of the list (S2); PPA(1,2) names both datasets",
          "" if cb is None else cb.to_string())
    r2c = cb[(cb["chr"] == 2) & (cb["combination"] == "PPA(1,2)")] if cb is not None else None
    check(rc == 0 and len(r2c) == 1 and r2c["gene"].iloc[0] == "G2;None", "chr 2: an exposure with no probe there stays NA, not invented",
          "" if r2c is None else r2c.to_string())
    pr = pd.read_csv(J("res.opera.priors.tsv"), sep="\t") if rc == 0 else None
    check(rc == 0 and list(pr.loc[pr.parameter == "pi", "pattern"]) == ["0:0", "0:1", "1:0", "1:1"]
          and pr.loc[pr.parameter == "pi", "mean"].iloc[0] == 0.6 and (pr.parameter == "fdr").sum() == 2
          and pr.loc[pr.parameter == "fdr", "pattern"].str.contains("res.chr2").sum() == 1
          and (pr.parameter == "prior_variance").sum() == 2, ".pi means, .var and each chromosome run's FDR lines kept, labelled by run", "" if pr is None else pr.to_string())
    sm = pd.read_csv(J("res.opera.smr.tsv"), sep="\t") if rc == 0 else None
    check(rc == 0 and set(sm["dataset"]) == {"S1", "S2"} and "smr_p" in sm.columns and "p_HEIDI" in sm.columns,
          ".smr rows carry their dataset; p_SMR as smr_p", "" if sm is None else sm.to_string())

    print("fail closed")
    shutil.copy(J("res.stage1.pi"), J("kept.pi")); shutil.copy(J("res.stage1.var"), J("kept.var"))
    for f in os.listdir(W):
        if f.startswith("res.opera"):
            os.remove(J(f))
    rc, out, err = run(["run", "--exposures", J("exposures.tsv"), "--gwas-ma", J("g.ma"), "--bfile", J("ld"), "--out", J("res")],
                       env=dict(base_env, FAKE_OPERA_MODE="fail"))
    check(rc == 1 and "OPERA exited 1" in err and not os.path.exists(J("res.opera.tsv")), "opera exits non-zero: stop, no table", err)
    rc, out, err = run(["run", "--exposures", J("exposures.tsv"), "--gwas-ma", J("g.ma"), "--bfile", J("ld"), "--out", J("res")],
                       env=dict(base_env, FAKE_OPERA_MODE="no_pi"))
    check(rc == 1 and "did not write" in err and ".pi" in err and not os.path.exists(J("res.opera.tsv")), "stage 1 writes no .pi: stop", err)
    rc, out, err = run(["run", "--exposures", J("exposures.tsv"), "--gwas-ma", J("g.ma"), "--bfile", J("ld"), "--out", J("res"),
                        "--prior-pi-file", J("kept.pi"), "--prior-var-file", J("kept.var")],
                       env=dict(base_env, FAKE_OPERA_MODE="no_combo"))
    check(rc == 1 and "_combo.res" in err and not os.path.exists(J("res.opera.tsv")), "stage 2 writes no _combo.res: stop", err)
    rc, out, err = run(["run", "--exposures", J("exposures.tsv"), "--gwas-ma", J("g.ma"), "--out", J("res")])
    check(rc == 2 and "no LD reference" in err, "no --bfile / --mbfile: refused", err)
    rc, out, err = run(["run", "--exposures", J("exposures.tsv"), "--gwas-ma", J("g.ma"), "--bfile", J("ld"), "--out", J("res")], env=noop_env)
    check(rc == 2 and "OPERA program is not available" in err and not os.path.exists(J("res.opera.tsv")), "no opera program: refused", err)
    os.rename(J("s2.esi"), J("s2.esi.bak"))
    rc, out, err = run(["run", "--exposures", J("exposures.tsv"), "--gwas-ma", J("g.ma"), "--bfile", J("ld"), "--out", J("res")])
    check(rc == 2 and "BESD file missing" in err, "a missing BESD file: refused", err)
    os.rename(J("s2.esi.bak"), J("s2.esi"))
    check(not any(f.startswith("res.opera.") and f.endswith(".tsv") for f in os.listdir(W)), "no result table left by any failed run")

    print("\n%d passed, %d failed" % (npass, nfail))
    if nfail == 0:
        shutil.rmtree(W, ignore_errors=True)
    else:
        print("work files kept in " + W)
    sys.exit(0 if nfail == 0 else 1)


if __name__ == "__main__":
    main()
