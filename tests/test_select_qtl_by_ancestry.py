#!/usr/bin/env python3
"""
Self-test for bin/select_qtl_by_ancestry.py (SELECT_QTL_BY_ANCESTRY) against the repository's own
assets/qtl_datasets/curated_qtl_sources.yml and a toy config.

  * AFR: the pooling_strategy.AFR datasets present in the run, primary before secondary; absent ones skipped;
  * LAT1 / LATINO: mapped to HISP through stratum_qtl_group, public_primary / public_secondary read
    (the old inline code read only primary / secondary, so HISP selected nothing);
  * a dataset whose samplesheet ancestry names the stratum is added (declared_ancestry);
  * a stratum without a group (SAS) and with nothing declared: exit 2 and no file (--unmatched fail), or a
    header-only file and a NOTE (--unmatched skip);
  * a group mapped to a missing pooling_strategy entry, repeated dataset names: refused.

    python3 tests/test_select_qtl_by_ancestry.py      (exit 0 only if every check passed)
"""
import os
import shutil
import subprocess
import sys
import tempfile

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "bin", "select_qtl_by_ancestry.py")
CONFIG = os.path.join(ROOT, "assets", "qtl_datasets", "curated_qtl_sources.yml")
PY = sys.executable
npass = nfail = 0


def check(cond, what, detail=""):
    global npass, nfail
    if cond:
        npass += 1
        print("  ok   " + what)
    else:
        nfail += 1
        print("  FAIL " + what + ("\n       " + detail.replace("\n", "\n       ") if detail else ""))


def main():
    W = tempfile.mkdtemp(prefix="selqtl_")
    J = lambda *a: os.path.join(W, *a)

    def run(stratum, avail, extra=(), config=CONFIG):
        out = J(f"{stratum}.tsv")
        if os.path.exists(out):
            os.remove(out)
        p = subprocess.run([PY, "-I", SCRIPT, "--stratum", stratum, "--config", config, "--available", avail, "--out", out] + list(extra),
                           capture_output=True, text=True)
        d = pd.read_csv(out, sep="\t") if os.path.exists(out) else None
        return p.returncode, p.stdout, p.stderr, d

    pd.DataFrame({"dataset": ["onek1k_pbmc", "genoa_eqtl", "afgr_caqtl", "eqtlgen_blood", "gtex_v8", "sushie_mesa_zenodo", "my_latino_eqtl"],
                  "qtl_type": ["eqtl", "eqtl", "caqtl", "eqtl", "eqtl", "eqtl", "eqtl"],
                  "ancestry": ["", "", "", "", "", "", "LAT1"]}).to_csv(J("avail.tsv"), sep="\t", index=False)

    rc, out, err, d = run("AFR", J("avail.tsv"))
    check(rc == 0 and list(d["dataset"]) == ["genoa_eqtl", "afgr_caqtl", "onek1k_pbmc"]
          and list(d["role"]) == ["primary", "primary", "secondary"] and set(d["qtl_group"]) == {"AFR"},
          "AFR: pooling_strategy.AFR datasets present in the run, primary then secondary", out + err + ("" if d is None else d.to_string()))
    check(rc == 0 and list(d["source"])[0] == "pooling_strategy.AFR.primary" and list(d["qtl_type"]) == ["eqtl", "caqtl", "eqtl"],
          "source and QTL type recorded per dataset")

    rc, out, err, d = run("LAT1", J("avail.tsv"))
    check(rc == 0 and list(d["dataset"]) == ["sushie_mesa_zenodo", "eqtlgen_blood", "gtex_v8", "my_latino_eqtl"]
          and list(d["role"]) == ["primary", "primary", "primary", "declared_ancestry"] and set(d["qtl_group"]) == {"HISP"},
          "LAT1 -> HISP: public_primary read; the samplesheet's LAT1 dataset added as declared_ancestry",
          out + err + ("" if d is None else d.to_string()))
    rc, out, err, d = run("LATINO", J("avail.tsv"))
    check(rc == 0 and "my_latino_eqtl" not in set(d["dataset"]) and len(d) == 3,
          "LATINO -> HISP; a dataset declared LAT1 is not taken for LATINO (exact labels only)", "" if d is None else d.to_string())

    rc, out, err, d = run("SAS", J("avail.tsv"))
    check(rc == 2 and d is None and "stratum SAS" in err and "stratum_qtl_group" in err,
          "SAS (no group, nothing declared): refused, no file", err)
    rc, out, err, d = run("SAS", J("avail.tsv"), ["--unmatched", "skip"])
    check(rc == 0 and d is not None and len(d) == 0 and list(d.columns)[:3] == ["stratum", "qtl_group", "dataset"] and "NOTE" in err,
          "--unmatched skip: header-only file and a NOTE", err)
    pd.DataFrame({"dataset": ["sas_eqtl"], "qtl_type": ["eqtl"], "ancestry": ["SAS"]}).to_csv(J("avail_sas.tsv"), sep="\t", index=False)
    rc, out, err, d = run("SAS", J("avail_sas.tsv"))
    check(rc == 0 and list(d["dataset"]) == ["sas_eqtl"] and list(d["role"]) == ["declared_ancestry"] and d["qtl_group"].isna().all(),
          "SAS with a dataset declared SAS: selected through the samplesheet", "" if d is None else d.to_string())

    pd.DataFrame({"dataset": ["genoa_eqtl"], "qtl_type": ["eqtl"]}).to_csv(J("avail_eur.tsv"), sep="\t", index=False)
    rc, out, err, d = run("EUR", J("avail_eur.tsv"))
    check(rc == 2 and "none of the datasets its QTL group EUR lists" in err, "EUR with none of its datasets in the run: refused, the list named", err)

    with open(J("bad.yml"), "w") as fh:
        fh.write("pooling_strategy:\n  AFR:\n    primary: [genoa_eqtl]\nstratum_qtl_group:\n  LAT1: NOPE\n")
    rc, out, err, d = run("LAT1", J("avail.tsv"), config=J("bad.yml"))
    check(rc == 2 and "NOPE" in err, "a stratum mapped to a group with no pooling_strategy entry: refused", err)
    pd.DataFrame({"dataset": ["a", "a"], "qtl_type": ["eqtl", "sqtl"]}).to_csv(J("dup.tsv"), sep="\t", index=False)
    rc, out, err, d = run("AFR", J("dup.tsv"))
    check(rc == 2 and "repeat" in err, "repeated dataset names: refused", err)

    print("\n%d passed, %d failed" % (npass, nfail))
    if nfail == 0:
        shutil.rmtree(W, ignore_errors=True)
    else:
        print("work files kept in " + W)
    sys.exit(0 if nfail == 0 else 1)


if __name__ == "__main__":
    main()
