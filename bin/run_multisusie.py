#!/usr/bin/env python3
"""
run_multisusie.py: MultiSuSiE (Rossen et al. 2026) on one trait x one window (docs/methods/MULTISUSIE.md)

    run_multisusie.py --trait os --windows results/multisusie/os/windows.tsv --window_id chr6_25000001_28000000 \\
        --inputs results/multisusie/os/inputs/strata.tsv \\
        --geno_template 'HANDOFF/genotypes/chr{chr}.phased.dose.vcf.gz' --bcftools /path/to/bcftools \\
        --out_dir results/multisusie/os/windows/chr6_25000001_28000000
    (the Nextflow route, modules/local/multisusie: --geno_stratum AAC=AAC.vcf.gz --geno_stratum LATINO=LATINO.vcf.gz,
     each stratum's own VCF, instead of one --geno_template for every stratum)

What goes in, per stratum (every stratum of the windows step, each with its own estimates and its own LD):
  b       BETA_TOTAL, the stratum's total-dose effect per ALT allele (log hazard ratio for a survival trait)
  s       SE_P_TOTAL, the SE that agrees with the reported (saddlepoint-corrected) P_TOTAL (decision SP-4);
          SE_TOTAL, the model SE, only where SE_P_TOTAL is NA (counted, and said in the header)
  LD      in-sample signed r on the ALT hard-call dose of exactly the stratum's tested samples (bin/multisusie_ld.py),
          the samples listed in strata.tsv's SAMPLES file (looked for beside strata.tsv when that path does not exist:
          the inputs folder staged into another directory, as the Nextflow route does)
  varY    quantitative: the variance of the covariate-residualized phenotype (the null model's marginal residuals,
          bin/multisusie_inputs.R), as the paper recomputed YTY after residualizing the covariates
          survival: 1 (our Cox adaptation, checked by simulation: tests/multisusie/sim_cox.py)
  n       quantitative: N; survival: the number of events (--survival_n events, the default; 'n' for comparison)
  MAC     MAC_STRATUM of the table (mac_list), so MultiSuSiE censors at MAC < --mac_min in that stratum
The variants are the union over strata of the window's variants with MAF > --maf in at least one stratum. A stratum
without an estimate for a variant has it censored there (b and s NaN: MultiSuSiE zeroes its row and column), and so
has one where MAC_STRATUM < --mac_min, or, for a survival trait, TESTABLE_TOTAL is not 1 (the validity floor);
each count is in the header. A survival stratum with fewer than --mac_min events is left out (every variant would be
censored), and the log and header say so.
Settings: rho --rho (0.75) between every two strata, L --L (10), coverage --coverage (0.95), low_memory_mode on,
the package's prior-variance estimation on. Residual variance (--residual_variance): 'estimate' (the default, the
package's own) estimates each stratum's; when that fit fails (the package stops on a matrix that is not positive
definite, or its estimate goes below 0: "mismatch between the correlation matrix and association statistics", seen in
simulation for a stratum with few events), the window is fitted again with it fixed at varY, and the header says so
(## residual_variance=fixed at varY (refit: ...)); 'fixed' fixes it at varY from the start. A window that fails even
then has no outputs and exits 4.
Purity is ours, from the LD: the smallest, over pairs of variants in the set, of the largest |r| over the strata in
which both are uncensored; reported, never used to drop a set; a set below --purity_flag (0.5) is flagged.

Writes, in --out_dir:
  pip.tsv             ID CHR POS REF ALT PIP, POST_MEAN_<S> POST_SD_<S> CENSORED_<S> per stratum, CS_ID, IN_CENTRAL
  credible_sets.tsv   CS_ID SIZE COVERAGE PURITY PURITY_FLAG LEAD_ID LEAD_PIP N_IN_CENTRAL VARIANTS (the lead and the
                      order of VARIANTS: the set's own single-effect probabilities; LEAD_PIP: the lead's PIP)
both with '## ' lines: every setting, the package commit and module sha256, each input's sha256, per stratum N /
events / varY / population size / censoring counts, and converged / niter. Not converged in --max_iter: the outputs
are written with '## converged=false', the QC verdict multisusie_converged is FAIL for the window, and the exit is 0
(the merge job's gate stops on it) unless --fail_nonconverged (exit 3).
Exit 2 on any input problem; 4 when MultiSuSiE fails on the window even with the residual variance fixed.
"""

import argparse
import io
import os
import sys
import time
from contextlib import redirect_stdout

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multisusie_common import (MULTISUSIE_COMMIT, InputError, check_ld, chrom_key, fmt, ld_from_z,   # noqa: E402
                               maf_of, qc_assert, read_table, sha256, split_id)

CENSOR_REASONS = ("absent", "no_estimate", "mac", "untestable")


# ---------------------------------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------------------------------
def load_inputs(path):
    _, _, df = read_table(path, required=["STRATUM", "MODEL", "N", "N_EVENTS", "VARY", "SAMPLES"])
    out = {}
    for _, r in df.iterrows():
        row = r.to_dict()
        f = str(row["SAMPLES"])
        if not os.path.isfile(f):
            # the inputs folder moved (staged into a Nextflow task, copied): its own <S>.samples.txt beside strata.tsv
            here = os.path.join(os.path.dirname(os.path.abspath(path)), os.path.basename(f))
            if not os.path.isfile(here):
                raise InputError(f"{path}: the samples file of {row['STRATUM']} is neither at {f} nor beside it ({here})")
            row["SAMPLES"] = here
        out[row["STRATUM"]] = row
    if not out:
        raise InputError(f"{path}: no strata")
    return out


def window_row(path, wid):
    _, meta, w = read_table(path, required=["WINDOW_ID", "CHR", "START", "END", "CENTRAL_START", "CENTRAL_END"])
    w = w[w["WINDOW_ID"] == wid]
    if len(w) != 1:
        raise InputError(f"{path}: window {wid} is there {len(w)} time(s), not once")
    return w.iloc[0].to_dict(), meta


def union_variants(slices, maf):
    """The union over strata of the variants with MAF > maf in at least one stratum, in position order."""
    keep = []
    for s, df in slices.items():
        sel = maf_of(df["EAF"].values) > maf
        keep.append(df.loc[sel, ["ID", "CHR", "POS", "REF", "ALT"]])
    u = pd.concat(keep, ignore_index=True).drop_duplicates("ID") if keep else pd.DataFrame(columns=["ID", "CHR", "POS", "REF", "ALT"])
    for _, r in u.iterrows():                       # the ID must be what the columns say
        c, p, ref, alt = split_id(r["ID"])
        if p != int(r["POS"]) or ref != r["REF"] or alt != r["ALT"] or c != chrom_key(r["CHR"]):
            raise InputError(f"variant {r['ID']}: its ID disagrees with CHR {r['CHR']} POS {int(r['POS'])} REF {r['REF']} ALT {r['ALT']}")
    u = u.assign(POS=u["POS"].astype(np.int64)).sort_values(["POS", "ID"], kind="stable").reset_index(drop=True)
    return u


def stratum_vectors(df, ids, survival, mac_min):
    """b, s, mac (float arrays over ids; NaN = censored), the censoring reason per variant ('' = used), counts."""
    P = len(ids)
    d = df.drop_duplicates("ID").set_index("ID").reindex(ids)
    present = d["BETA_TOTAL"].index.isin(df["ID"])
    b = d["BETA_TOTAL"].to_numpy(dtype=float)
    se_model = d["SE_TOTAL"].to_numpy(dtype=float)
    if "SE_P_TOTAL" in d:
        se_p = d["SE_P_TOTAL"].to_numpy(dtype=float)
    else:
        se_p = np.full(P, np.nan)
    fallback = np.isnan(se_p) & ~np.isnan(se_model) & ~np.isnan(b)
    s = np.where(np.isnan(se_p), se_model, se_p)
    mac = d["MAC_STRATUM"].to_numpy(dtype=float)
    reason = np.array([""] * P, dtype=object)
    reason[~present] = "absent"
    noest = present & (np.isnan(b) | np.isnan(s) | ~(s > 0))
    reason[noest] = "no_estimate"
    lowmac = present & ~noest & ~(mac >= mac_min)
    reason[lowmac] = "mac"
    if survival:
        t = d["TESTABLE_TOTAL"].to_numpy(dtype=float) if "TESTABLE_TOTAL" in d else np.full(P, np.nan)
        unt = present & ~noest & ~lowmac & ~(t == 1)
        reason[unt] = "untestable"
    used = reason == ""
    b = np.where(used, b, np.nan)
    s = np.where(used, s, np.nan)
    mac = np.where(used, mac, 0.0)
    counts = {r: int(np.sum(reason == r)) for r in CENSOR_REASONS}
    counts["used"] = int(used.sum())
    counts["se_model_fallback"] = int(np.sum(fallback & used))
    return b, s, mac, reason, counts


# ---------------------------------------------------------------------------------------------------
# the fit and purity (also used by the simulations in tests/)
# ---------------------------------------------------------------------------------------------------
def rho_matrix(K, rho):
    m = np.full((K, K), float(rho), dtype=np.float32)
    np.fill_diagonal(m, 1.0)
    return m


class FitFailure(RuntimeError):
    """MultiSuSiE stopped, or its residual variance went below 0: the LD and the estimates do not fit together."""


NEG_SIGMA2 = "minimum residual variance less than 0"      # what multisusie_rss prints (package commit a89e091)


def fit_multisusie(R_list, b_list, s_list, varY_list, pop_sizes, mac_list, L=10, rho=0.75, coverage=0.95,
                   mac_thresh=20, max_iter=100, ids=None, quiet=True, estimate_residual_variance=True):
    """multisusie_rss with the pipeline's settings. R_list is mutated (low_memory_mode). Returns a dict.
    FitFailure when the package stops (an assertion or a linear-algebra error inside it) or reports a residual variance
    below 0 at any iteration (it prints that and carries on; the next iteration then usually stops)."""
    from MultiSuSiE import multisusie_rss
    K = len(R_list)
    buf = io.StringIO()
    kw = dict(R_list=R_list, population_sizes=list(map(float, pop_sizes)),
              b_list=[np.asarray(b, dtype=np.float32) for b in b_list],
              s_list=[np.asarray(s, dtype=np.float32) for s in s_list],
              varY_list=list(map(float, varY_list)), rho=rho_matrix(K, rho), L=int(L), coverage=float(coverage),
              min_abs_corr=0.0, low_memory_mode=True, float_type=np.float32, max_iter=int(max_iter),
              single_population_mac_thresh=float(mac_thresh),
              mac_list=[np.asarray(m, dtype=np.float64) for m in mac_list],
              variant_ids=list(ids) if ids is not None else None,
              estimate_residual_variance=bool(estimate_residual_variance))
    try:
        with redirect_stdout(buf):
            res = multisusie_rss(**kw)
    except (AssertionError, np.linalg.LinAlgError, ZeroDivisionError, FloatingPointError) as e:
        raise FitFailure(f"MultiSuSiE stopped ({type(e).__name__}{': ' + str(e) if str(e) else ''})"
                         f"{'; it printed: residual variance below 0' if NEG_SIGMA2 in buf.getvalue() else ''}") from e
    finally:
        if not quiet:
            sys.stdout.write(buf.getvalue())
    sig = np.asarray(res.sigma2, dtype=float).ravel()
    if NEG_SIGMA2 in buf.getvalue() or np.any(sig < 0) or not np.all(np.isfinite(res.pip)):
        raise FitFailure("the residual variance went below 0 (the package: 'mismatch between the correlation matrix and "
                         "association statistics')" if (NEG_SIGMA2 in buf.getvalue() or np.any(sig < 0))
                         else "PIPs not finite")
    cs_idx, _, cov, include = res.sets[0], res.sets[1], res.sets[2], res.sets[3]
    sets = []
    for l in range(len(include)):
        if include[l]:
            sets.append({"L": l + 1, "idx": np.asarray(cs_idx[l], dtype=np.int64), "coverage": float(cov[l])})
    return {"pip": np.asarray(res.pip, dtype=float), "coef": np.asarray(res.coef, dtype=float).reshape(K, -1),
            "coef_sd": np.asarray(res.coef_sd, dtype=float).reshape(K, -1), "sets": sets,
            "alpha": np.asarray(res.alpha, dtype=float), "converged": bool(res.converged), "niter": int(res.niter),
            "sigma2": sig, "log": buf.getvalue()}


def fit_with_fallback(make_R, b_list, s_list, varY_list, pop_sizes, mac_list, residual_variance="estimate", **kw):
    """fit_multisusie with the residual-variance policy (--residual_variance). make_R() returns a fresh list of LD
    matrices (each fit overwrites its own). 'estimate': the package's estimate; on a FitFailure, again with the
    residual variance fixed at varY. 'fixed': fixed from the start. The result says which ('residual_variance',
    'refit_reason'); a FitFailure of the last fit propagates."""
    if residual_variance not in ("estimate", "fixed"):
        raise ValueError(f"residual_variance {residual_variance!r}: estimate or fixed")
    why = ""
    if residual_variance == "estimate":
        try:
            res = fit_multisusie(make_R(), b_list, s_list, varY_list, pop_sizes, mac_list,
                                 estimate_residual_variance=True, **kw)
            res.update(residual_variance="estimated", refit_reason="")
            return res
        except FitFailure as e:
            why = str(e)
    res = fit_multisusie(make_R(), b_list, s_list, varY_list, pop_sizes, mac_list, estimate_residual_variance=False, **kw)
    res.update(residual_variance="fixed", refit_reason=why)
    return res


def cs_purity(idx, used_list, Z_list=None, R_list=None):
    """min over pairs in the set of max over strata (where both are uncensored) of |r|; 1 for a single variant.
    A pair uncensored together in no stratum counts as |r| 0. From standardized genotypes (Z) or an LD copy (R)."""
    idx = np.asarray(idx, dtype=np.int64)
    if len(idx) <= 1:
        return 1.0
    best = np.zeros((len(idx), len(idx)))
    for k, used in enumerate(used_list):
        if Z_list is not None:
            Z = Z_list[k][:, idx].astype(np.float64)
            r = (Z.T @ Z) / Z.shape[0]
        else:
            r = np.asarray(R_list[k][np.ix_(idx, idx)], dtype=np.float64)
        u = np.asarray(used, dtype=bool)[idx]
        both = np.outer(u, u)
        a = np.where(both, np.abs(np.nan_to_num(r)), 0.0)
        best = np.maximum(best, a)
    off = ~np.eye(len(idx), dtype=bool)
    return float(np.min(best[off]))


# ---------------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait", required=True)
    ap.add_argument("--windows", required=True, help="windows.tsv of bin/multisusie_windows.py")
    ap.add_argument("--window_id", required=True)
    ap.add_argument("--slices_dir", default=None, help="the window's <stratum>.sumstats.tsv.gz [default: <windows dir>/windows/<id>]")
    ap.add_argument("--inputs", required=True, help="strata.tsv of bin/multisusie_inputs.R (N, events, varY, samples)")
    ap.add_argument("--geno_template", default=None, help="per-chromosome VCF, {chr} = the number")
    ap.add_argument("--geno_stratum", action="append", default=None, metavar="S=VCF",
                    help="a stratum's own VCF ({chr} allowed), once per stratum, instead of --geno_template")
    ap.add_argument("--bcftools", default="bcftools")
    ap.add_argument("--ld", default=None, help="precomputed LD instead of the VCF: S=file.npy,... (checks; tests)")
    ap.add_argument("--ld_ids", default=None, help="with --ld: the variant IDs of the matrices, one per line")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--maf", type=float, default=0.01)
    ap.add_argument("--mac_min", type=float, default=20)
    ap.add_argument("--L", type=int, default=10)
    ap.add_argument("--rho", type=float, default=0.75)
    ap.add_argument("--coverage", type=float, default=0.95)
    ap.add_argument("--purity_flag", type=float, default=0.5)
    ap.add_argument("--max_iter", type=int, default=100)
    ap.add_argument("--survival_n", choices=["events", "n"], default="events",
                    help="population size of a survival stratum: its events (the adaptation) or N (comparison only)")
    ap.add_argument("--residual_variance", choices=["estimate", "fixed"], default="estimate",
                    help="estimate (the package's; refit fixed at varY if that fit fails) or fixed at varY")
    ap.add_argument("--fail_nonconverged", action="store_true")
    ap.add_argument("--qc_tag", default=None)
    args = ap.parse_args(argv)
    t0 = time.time()
    if not (0 < args.rho < 1) or args.L < 1 or not (0 < args.coverage < 1):
        raise InputError(f"--rho {args.rho} must be in (0, 1), --L {args.L} >= 1, --coverage {args.coverage} in (0, 1)")
    if sum(x is not None for x in (args.geno_template, args.geno_stratum, args.ld)) != 1:
        raise InputError("give exactly one of --geno_template (the bundle's VCFs), --geno_stratum (each stratum's VCF) "
                         "and --ld (precomputed matrices)")
    geno_of = {}
    for x in args.geno_stratum or []:
        k, sep, v = x.partition("=")
        if not sep or not k or not v:
            raise InputError(f"--geno_stratum {x!r}: use STRATUM=VCF")
        if k in geno_of:
            raise InputError(f"--geno_stratum: stratum {k} given twice")
        geno_of[k] = v
    wid = args.window_id
    win, wmeta = window_row(args.windows, wid)
    slices_dir = args.slices_dir or os.path.join(os.path.dirname(os.path.abspath(args.windows)), "windows", wid)
    inputs = load_inputs(args.inputs)
    strata_all = [s for s in wmeta.get("strata", "").split(",") if s] or list(inputs)
    missing = [s for s in strata_all if s not in inputs]
    if missing:
        raise InputError(f"{args.inputs} has no row for stratum(s) {', '.join(missing)} of {args.windows}")
    models = {inputs[s]["MODEL"] for s in strata_all}
    if len(models) != 1:
        raise InputError(f"{args.inputs}: the strata's models differ ({', '.join(sorted(models))})")
    model = models.pop()
    if model not in ("survival", "quantitative"):
        raise InputError(f"model {model}: MultiSuSiE runs on survival and quantitative traits here (a binary trait needs the "
                         "paper's liability-scale conditions, which this pipeline does not check)")
    survival = model == "survival"
    in_sha = {"windows": sha256(args.windows), "inputs": sha256(args.inputs)}

    # --- the strata's slices, checked against the null models' counts ------------------------------------------
    slices, notes, kept = {}, [], []
    for s in strata_all:
        f = os.path.join(slices_dir, f"{s}.sumstats.tsv.gz")
        _, meta, df = read_table(f, required=["ID", "CHR", "POS", "REF", "ALT", "N", "MAC_STRATUM", "EAF", "BETA_TOTAL", "SE_TOTAL"])
        in_sha[f"slice_{s}"] = sha256(f)
        n_null, ev_null = float(inputs[s]["N"]), float(inputs[s]["N_EVENTS"]) if survival else np.nan
        if "n" in meta and float(meta["n"]) != n_null:
            raise InputError(f"{f}: '## n={meta['n']}' but the null model of {s} has {int(n_null)} samples ({args.inputs})")
        if survival and "n_events" in meta and float(meta["n_events"]) != ev_null:
            raise InputError(f"{f}: '## n_events={meta['n_events']}' but the null model of {s} has {int(ev_null)} events")
        if survival and "TESTABLE_TOTAL" not in df:
            raise InputError(f"{f}: no TESTABLE_TOTAL; a survival stratum's estimates need the validity flag")
        bad_n = df["N"].notna() & (df["N"] != n_null)
        if bad_n.any():
            r = df[bad_n].iloc[0]
            raise InputError(f"{f}: {r['ID']} was tested on N={int(r['N'])}, not the null model's {int(n_null)} samples")
        if survival and ev_null < args.mac_min:
            notes.append(f"{s} left out: {int(ev_null)} events < {args.mac_min:g} (every variant would be censored)")
            continue
        slices[s] = df
        kept.append(s)
    if not kept:
        raise InputError("no stratum left to fine-map: " + "; ".join(notes))

    var = union_variants(slices, args.maf)
    ids = var["ID"].tolist()
    P = len(ids)
    if P == 0:
        raise InputError(f"window {wid}: no variant with MAF > {args.maf} in any stratum")
    cs_lo, cs_hi = int(win["CENTRAL_START"]), int(win["CENTRAL_END"])
    in_central = ((var["POS"] >= cs_lo) & (var["POS"] <= cs_hi)).astype(int).values

    # --- per stratum: b, s, censoring, LD -------------------------------------------------------------------------
    b_list, s_list, mac_list, reasons, counts, R_list, Z_list, used_list, varY, pops, info = ([] for _ in range(11))
    R_src = []      # per stratum: rebuilds its LD (a refit needs fresh matrices: low_memory_mode overwrites them)
    ld_npy = dict(x.split("=", 1) for x in args.ld.split(",")) if args.ld else {}
    if args.ld:
        with open(args.ld_ids) as fh:
            ld_ids = [line.strip() for line in fh if line.strip()]
        pos_of = {v: i for i, v in enumerate(ld_ids)}
        miss = [v for v in ids if v not in pos_of]
        if miss:
            raise InputError(f"{args.ld_ids}: variant {miss[0]} (and {len(miss) - 1} more) not in the LD matrices")
        sel = np.array([pos_of[v] for v in ids])
    final = []
    for s in kept:
        b, se, mac, why, cnt = stratum_vectors(slices[s], ids, survival, args.mac_min)
        if cnt["used"] == 0:
            notes.append(f"{s} left out of this window: no variant uncensored ({cnt})")
            continue
        n_null = float(inputs[s]["N"])
        if args.ld:
            if s not in ld_npy:
                raise InputError(f"--ld has no matrix for stratum {s}")
            def load_R(f=ld_npy[s]):
                return np.load(f, mmap_mode="r")[np.ix_(sel, sel)].astype(np.float32)
            R = load_R()
            make_one = load_R
            poly = ~np.isnan(np.diag(R))
            check_ld(R, poly)
            Z = None
            in_sha[f"ld_{s}"] = sha256(ld_npy[s])
            ld_note = f"precomputed {os.path.basename(ld_npy[s])} (sample and frequency checks not run)"
        else:
            from multisusie_ld import stratum_genotypes
            if geno_of and s not in geno_of:
                raise InputError(f"--geno_stratum has no VCF for stratum {s} (given: {', '.join(sorted(geno_of))})")
            vcf = (geno_of[s] if geno_of else args.geno_template).replace("{chr}", chrom_key(win["CHR"]))
            g = stratum_genotypes(vcf, win["CHR"], int(win["START"]), int(win["END"]), inputs[s]["SAMPLES"], ids, args.bcftools)
            if g["n_samples"] != int(n_null):
                raise InputError(f"{s}: {g['n_samples']} samples in {inputs[s]['SAMPLES']} but the null model has {int(n_null)}")
            # the same samples and coding as the table: the ALT frequency of the genotypes is the table's EAF
            d = slices[s].drop_duplicates("ID").set_index("ID").reindex(ids)
            eaf = d["EAF"].to_numpy(dtype=float)
            tol = 0.25 / n_null + 1e-6
            off = ~np.isnan(eaf) & (np.abs(g["alt_freq"] - eaf) > tol)
            if off.any():
                j = int(np.flatnonzero(off)[0])
                raise InputError(f"{s}: {ids[j]} has ALT frequency {g['alt_freq'][j]:.6f} in the genotypes of the tested samples "
                                 f"but EAF {eaf[j]:.6f} in the table ({int(off.sum())} such variant(s)): not the samples or the "
                                 "allele coding the GWAS used")
            Z, poly = g["Z"], g["poly"]
            R = ld_from_z(Z, poly)
            make_one = (lambda Z=Z, poly=poly: ld_from_z(Z, poly))
            in_sha[f"samples_{s}"] = sha256(inputs[s]["SAMPLES"])
            ld_note = (f"in-sample, {g['n_samples']} samples, {g['region']} of {os.path.basename(vcf)}; "
                       f"missing calls mean-imputed {g['n_missing']}")
        mono_used = (~poly) & (why == "")
        if mono_used.any():
            j = int(np.flatnonzero(mono_used)[0])
            raise InputError(f"{s}: {ids[j]} is monomorphic in the stratum's genotypes but has an estimate in its table")
        if survival:
            pop = float(inputs[s]["N_EVENTS"]) if args.survival_n == "events" else n_null
            vy = 1.0
        else:
            pop = n_null
            vy = float(inputs[s]["VARY"])
            if not (vy > 0):
                raise InputError(f"{s}: varY {inputs[s]['VARY']} is not positive ({args.inputs})")
        # MultiSuSiE's MAC censoring takes min(mac, 2n - mac) with n its population size: with n = events, a count
        # above the events would wrongly read as rare, so it is capped at n (our own censoring above is on MAC_STRATUM)
        mac_in = np.minimum(mac, pop)
        b_list.append(b); s_list.append(se); mac_list.append(mac_in); reasons.append(why); counts.append(cnt)
        R_list.append(R); Z_list.append(Z); used_list.append(why == ""); varY.append(vy); pops.append(pop)
        R_src.append(make_one)
        info.append({"stratum": s, "N": int(n_null), "events": int(inputs[s]["N_EVENTS"]) if survival else None,
                     "varY": vy, "varY_raw": inputs[s].get("VARY_RAW"), "varY_source": inputs[s].get("VARY_SOURCE", "NA"),
                     "pop": pop, "ld": ld_note, "counts": cnt})
        final.append(s)
    if not final:
        raise InputError("no stratum has an uncensored variant in this window: " + "; ".join(notes))

    purity_R = [R.copy() for R in R_list] if args.ld else None     # low_memory_mode overwrites R
    first = [R_list]
    del R_list

    def make_R():
        if first:
            return first.pop()
        return [f() for f in R_src]
    try:
        res = fit_with_fallback(make_R, b_list, s_list, varY, pops, mac_list, residual_variance=args.residual_variance,
                                L=args.L, rho=args.rho, coverage=args.coverage, mac_thresh=args.mac_min,
                                max_iter=args.max_iter, ids=ids, quiet=True)
    except FitFailure as e:
        tag = args.qc_tag or f"{args.trait}.{wid}"
        qc_assert("multisusie_converged", "FAIL", 0, f"{args.trait} {wid}: MultiSuSiE failed even with the residual "
                  f"variance fixed at varY: {e}", tag=tag)
        print(f"ERROR: {args.trait} {wid}: MultiSuSiE failed even with the residual variance fixed at varY: {e}. "
              "No outputs written; the merge refuses a window without them.", file=sys.stderr)
        return 4
    rv_note = ("estimated (the package's)" if res["residual_variance"] == "estimated"
               else f"fixed at varY ({'refit: ' + res['refit_reason'] if res['refit_reason'] else '--residual_variance fixed'})")

    # --- outputs ----------------------------------------------------------------------------------------------
    os.makedirs(args.out_dir, exist_ok=True)
    cs_of = [[] for _ in range(P)]
    cs_rows = []
    for st in res["sets"]:
        cid = f"{wid}_L{st['L']}"
        for j in st["idx"]:
            cs_of[j].append(cid)
        pur = cs_purity(st["idx"], used_list, Z_list=None if args.ld else Z_list, R_list=purity_R)
        a = res["alpha"][st["L"] - 1][st["idx"]]                 # the set's own posterior over its variants
        lead = st["idx"][int(np.argmax(a))]
        order = st["idx"][np.argsort(-a, kind="stable")]
        cs_rows.append({"WINDOW_ID": wid, "CS_ID": cid, "SIZE": len(st["idx"]), "COVERAGE": st["coverage"],
                        "PURITY": pur, "PURITY_FLAG": "low" if pur < args.purity_flag else ".", "LEAD_ID": ids[lead],
                        "LEAD_PIP": res["pip"][lead], "N_IN_CENTRAL": int(in_central[st["idx"]].sum()),
                        "VARIANTS": ",".join(ids[j] for j in order)})
    pip = var[["ID", "CHR", "POS", "REF", "ALT"]].copy()
    pip["PIP"] = res["pip"]
    for k, s in enumerate(final):
        pip[f"POST_MEAN_{s}"] = res["coef"][k]
        pip[f"POST_SD_{s}"] = res["coef_sd"][k]
        pip[f"CENSORED_{s}"] = [w if w else "." for w in reasons[k]]
    for s in [x for x in strata_all if x not in final]:
        pip[f"POST_MEAN_{s}"] = np.nan
        pip[f"POST_SD_{s}"] = np.nan
        pip[f"CENSORED_{s}"] = "stratum_left_out"
    pip["CS_ID"] = [",".join(c) if c else "." for c in cs_of]
    pip["IN_CENTRAL"] = in_central
    pip["WINDOW_ID"] = wid

    import MultiSuSiE.susiepy_ss as mss
    head = [f"## trait={args.trait}", f"## model={model}", f"## window={wid} ({win['CHR']}:{int(win['START'])}-{int(win['END'])}; "
            f"central {cs_lo}-{cs_hi}; {win.get('REASON', '')})",
            f"## method=MultiSuSiE (Rossen et al. 2026, Nat Genet 58:67-76) multisusie_rss, package commit {MULTISUSIE_COMMIT} "
            f"(pinned in envs/gwas-py.yml), susiepy_ss.py sha256 {sha256(mss.__file__)}",
            f"## settings=L={args.L}; rho={args.rho} between every two strata; coverage={args.coverage}; low_memory_mode=True; "
            f"min_abs_corr=0 (purity ours); single_population_mac_thresh={args.mac_min:g} with mac_list from MAC_STRATUM; "
            f"maf>{args.maf:g} in at least one stratum; residual_variance={args.residual_variance} (estimate: refit fixed at "
            f"varY if that fit fails); estimate_prior_variance=True (early_EM); max_iter={args.max_iter}; "
            f"purity_flag<{args.purity_flag}",
            "## inputs_b=BETA_TOTAL; inputs_s=SE_P_TOTAL (the p-consistent SE; SE_TOTAL where NA, counted below)",
            ("## survival=varY 1; population size = events (our Cox adaptation; tests/multisusie/sim_cox.py)" if args.survival_n == "events"
             else "## survival=varY 1; population size = N (--survival_n n: comparison only, not the adaptation)") if survival
            else "## quantitative=varY the variance of the covariate-residualized phenotype; population size = N",
            f"## converged={'true' if res['converged'] else 'false'}", f"## niter={res['niter']}",
            f"## residual_variance={rv_note}",
            f"## n_variants={P}", f"## strata_fitted={','.join(final)}"]
    for k, x in enumerate(info):
        c = x["counts"]
        head.append(f"## stratum_{x['stratum']}=N {x['N']}; events {x['events'] if x['events'] is not None else 'NA'}; "
                    f"varY {fmt(x['varY'])} ({x['varY_source']}; raw {x['varY_raw']}); population_size {fmt(x['pop'])}; "
                    f"residual variance {fmt(res['sigma2'][k])}; used {c['used']}; censored absent {c['absent']}, no estimate "
                    f"{c['no_estimate']}, MAC<{args.mac_min:g} {c['mac']}, untestable {c['untestable']}; SE_TOTAL fallback "
                    f"{c['se_model_fallback']}; LD {x['ld']}")
    for n in notes:
        head.append(f"## note={n}")
    head.append("## input_sha256=" + "; ".join(f"{k} {v}" for k, v in in_sha.items()))
    from multisusie_common import write_table
    write_table(pip, os.path.join(args.out_dir, "pip.tsv"), head)
    cs_cols = ["WINDOW_ID", "CS_ID", "SIZE", "COVERAGE", "PURITY", "PURITY_FLAG", "LEAD_ID", "LEAD_PIP", "N_IN_CENTRAL", "VARIANTS"]
    write_table(pd.DataFrame(cs_rows, columns=cs_cols), os.path.join(args.out_dir, "credible_sets.tsv"), head)
    low = sum(r["PURITY_FLAG"] == "low" for r in cs_rows)
    print(f"MultiSuSiE {args.trait} {wid}: {P} variants, strata {','.join(final)}; {len(cs_rows)} credible set(s) "
          f"({low} with purity < {args.purity_flag}); max PIP {res['pip'].max():.3f}; converged {res['converged']} in "
          f"{res['niter']} iteration(s); residual variance {res['residual_variance']}; {time.time() - t0:.1f} s")
    if res["refit_reason"]:
        print(f"NOTE: refit with the residual variance fixed at varY: {res['refit_reason']}")
    for n in notes:
        print(f"NOTE: {n}")
    tag = args.qc_tag or f"{args.trait}.{wid}"
    qc_assert("multisusie_converged", "PASS" if res["converged"] else "FAIL", res["niter"],
              f"{args.trait} {wid}: {'converged' if res['converged'] else 'NOT converged'} in {res['niter']} of at most "
              f"{args.max_iter} iterations; residual variance {res['residual_variance']}"
              f"{' (refit)' if res['refit_reason'] else ''}", tag=tag)
    if not res["converged"]:
        print(f"WARNING: {args.trait} {wid} did not converge in {args.max_iter} iterations: outputs written with "
              "'## converged=false'", file=sys.stderr)
        if args.fail_nonconverged:
            return 3
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except InputError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(2)
