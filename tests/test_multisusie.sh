#!/usr/bin/env bash
# ============================================================================
# test_multisusie.sh: the MultiSuSiE fine-mapping checks (docs/methods/MULTISUSIE.md)
# ============================================================================
#   tests/test_multisusie.sh [--fast] [work_dir]       exit 0 only if every check passed
#
# Needs: a Python with MultiSuSiE (the commit pinned in envs/gwas-py.yml), numba, numpy, scipy and pandas: MSUS_PYTHON,
# else the python3 on PATH; Rscript with data.table and optparse (survival for the coxph check); bcftools. A missing
# tool is a FAIL, not a skip: set MSUS_ALLOW_SKIP=1 (tests/test_chassis.sh does) to have the parts that need it say
# SKIP, with the reason, instead.
#   1. tests/multisusie/test_units.py: windows and the hit rule, LD (= numpy corrcoef; plink2 when on PATH), allele
#      refusal, the quantitative toy end to end (causal PIP > 0.9), refusals, non-convergence, the merge rule
#   2. tests/multisusie/sim_cox.py: the Cox adaptation, 100 replicates in each of three scenarios (base; few events with
#      strong effects; imbalanced strata), the pipeline's defaults gated (FDR, Poisson calibration, credible-set coverage),
#      and population size = events shown to fail where it is over-confident (about 2 min; skipped with --fast)
#   3. the SLURM route on a toy: slurm/submit_multisusie.sh under fake sbatch / conda (tests/fakes/), the envs pointing
#      at the real tools: the dry run, the plan job submitting the window array and the merge (afterok), the results
#      equal to the scripts run by hand, MSUS_LOCAL=1 inside a Slurm job (one trace row per window), fewer than two
#      strata, the strata counted again after the events floor (survival toy), settings out of their domains
#   4. the Nextflow route (modules/local/multisusie): params.multisusie_* = the MSUS_* defaults, the module's environment
#      pins = envs/*.yml (git there for the pip git+ dependency), the wiring (tests/nf_audit.py included), and its three
#      script blocks
#      (tests/nf_script_extract.py) on the toy of section 3: the same PIPs as the SLURM route; the merge's QC gate
# The launcher's STEP 2c (RUN_MULTISUSIE) is checked by tests/test_chassis.sh, which also runs this file with --fast.
# Everything is written under work_dir (default: a new temporary directory); nothing in this checkout.
# ============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${HERE}/.." && pwd)"
FAST=0; [[ "${1:-}" == --fast ]] && { FAST=1; shift; }
W="${1:-$(mktemp -d)}"; mkdir -p "$W"; W="$(cd "$W" && pwd)"
pass=0; failn=0; skipn=0
ok()      { echo "  ok   $1"; pass=$((pass + 1)); }
bad()     { echo "  FAIL $1"; failn=$((failn + 1)); }
skip()    { if [[ "${MSUS_ALLOW_SKIP:-0}" == 1 ]]; then echo "  SKIP $1"; skipn=$((skipn + 1)); else bad "$1 (MSUS_ALLOW_SKIP=1 to skip)"; fi; }
section() { echo ""; echo "== $*"; }
has()     { grep -qF -- "$2" <<< "$1"; }

PY="${MSUS_PYTHON:-$(command -v python3 || true)}"
RS="$(command -v Rscript || true)"
BCF="$(command -v bcftools || true)"
HAVE_PY=0; PY_WHY=""
if [[ -n "$PY" ]]; then
    if PY_WHY="$("$PY" -c 'import MultiSuSiE, numba, numpy, scipy, pandas' 2>&1)"; then HAVE_PY=1; fi
else
    PY_WHY="no python3"
fi
HAVE_R=0
[[ -n "$RS" ]] && "$RS" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1 && HAVE_R=1
echo "work dir: ${W}"
echo "python: ${PY:-none} (MultiSuSiE $([[ $HAVE_PY == 1 ]] && echo imports || echo "does not import: ${PY_WHY##*$'\n'}"))"
echo "Rscript: ${RS:-none} (data.table + optparse: $([[ $HAVE_R == 1 ]] && echo yes || echo no)); bcftools: ${BCF:-none}"

# ============================================================================
section "1. unit and end-to-end checks (tests/multisusie/test_units.py)"
if [[ -z "$PY" ]]; then
    skip "test_units.py: no python3 (set MSUS_PYTHON)"
else
    out="$("$PY" "${HERE}/multisusie/test_units.py" --work "${W}/units" 2>&1)"; rc=$?
    echo "$out" | sed 's/^/  | /'
    while IFS= read -r line; do
        case "$line" in
            "  PASS "*) ok "${line#  PASS }" ;;
            "  FAIL "*) bad "${line#  FAIL }" ;;
            "  SKIP "*) skip "${line#  SKIP }" ;;
        esac
    done <<< "$out"
    [[ $rc -eq 0 ]] || has "$out" "  FAIL " || bad "test_units.py exited ${rc} without a FAIL line: $(tail -3 <<< "$out")"
fi

# ============================================================================
section "2. the Cox adaptation (tests/multisusie/sim_cox.py)"
if [[ $FAST == 1 ]]; then
    echo "  (--fast: the simulation is not run)"
elif [[ $HAVE_PY != 1 ]]; then
    skip "sim_cox.py: MultiSuSiE does not import in ${PY:-python3}"
else
    # the pipeline's defaults (population size N, residual variance fixed) are gated; the comparison arm
    # (population size = events, residual variance estimated) is printed and, with few events, must fail
    sim() {   # sim <name> <args...>
        local name="$1"; shift
        out="$("$PY" "${HERE}/multisusie/sim_cox.py" --reps 100 --out "${W}/sim_cox.${name}.tsv" --time_limit 300 "$@" 2>&1)"; rc=$?
        echo "$out" | sed 's/^/  | /'
        [[ $rc -eq 0 ]] && has "$out" "sim_cox (n:auto (pipeline)): PASS" \
            && ok "Cox simulation, ${name}: the pipeline's defaults pass (FDR, Poisson calibration, coverage; ${W}/sim_cox.${name}.tsv)" \
            || bad "Cox simulation, ${name}: exit ${rc}: $(grep -m1 'gate(n:auto' <<< "$out")"
    }
    sim base --seed 2026
    sim strong_few --seed 11 --effect 0.6,0.9 --event_frac 0.1,0.15,0.2
    has "$out" "gate(events:estimate): FAIL" \
        && ok "Cox simulation, strong_few: population size = events fails its gate ($(grep -m1 -o 'FDR at PIP > 0.9 [0-9.]*' <<< "$out" || echo 'over-confident'))" \
        || bad "strong_few: the events arm did not fail; the reason for the N default is not shown: $(grep -m1 'gate(events' <<< "$out")"
    sim imbalanced --seed 43 --sizes 200,800,2000 --event_frac 0.1,0.15,0.2 --effect 0.5,0.8
fi

# ============================================================================
section "3. the SLURM route on a toy (fake sbatch runs the jobs; envs point at the real tools)"
if [[ $HAVE_PY != 1 || $HAVE_R != 1 || -z "$BCF" ]]; then
    skip "SLURM route: needs MultiSuSiE in ${PY:-python3} ($HAVE_PY), Rscript with data.table + optparse ($HAVE_R) and bcftools (${BCF:-none})"
else
    T="${W}/slurm_route"; rm -rf "${T:?}"; mkdir -p "$T"
    "$PY" "${HERE}/multisusie/toy.py" --out "${T}/data" --seed 7 --n_causal 2 --bcftools "$BCF" --rscript "$RS" > "${T}/toy.log" 2>&1 \
        || bad "toy.py: $(tail -3 "${T}/toy.log")"
    # the envs: gwas-r with Rscript and bcftools, gwas-py with python3 (the one that imports MultiSuSiE)
    mkdir -p "${T}/envs/"{gwas-r,gwas-py,lai,mrmega}/bin "${T}/scratch" "${T}/fake_slurm"
    printf '#!/bin/sh\nexec "%s" "$@"\n' "$RS" > "${T}/envs/gwas-r/bin/Rscript"
    printf '#!/bin/sh\nexec "%s" "$@"\n' "$BCF" > "${T}/envs/gwas-r/bin/bcftools"
    printf '#!/bin/sh\nexec "%s" "$@"\n' "$PY" > "${T}/envs/gwas-py/bin/python3"
    chmod +x "${T}"/envs/*/bin/*
    run_route() {   # the environment of a launch: results, logs, QC and the handoff in the work dir
        env -u SLURM_ARRAY_TASK_ID -u SLURM_JOB_ID -u MSUS_WINDOW_INDEX \
            PATH="${REPO}/tests/fakes:${PATH}" GWAS_ENVS_DIR="${T}/envs" GWAS_SCRATCH="${T}/scratch" \
            FAKE_SLURM_DIR="${T}/fake_slurm" GWAS_REPO="$REPO" GWAS_RESULTS="${T}/data/results" \
            GWAS_QC_DIR="${T}/qc" LOG_DIR="${T}/logs" HANDOFF_DIR="${T}/data/handoff" STRATA_LIST=EUR,AFR,AMR \
            SLURM_PARTITION=testpart SLURM_ACCOUNT=testacct "$@"
    }
    out="$(cd "$T" && run_route DRY_RUN=1 bash "${REPO}/slurm/submit_multisusie.sh" toy 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "strata with a table and a null model: EUR,AFR,AMR" \
        && has "$out" "--array=1-\<windows\>%50" && has "$out" "--dependency=afterok:\<windows\>" \
        && has "$out" "--partition=testpart" && ! has "$out" "multisusie/toy/windows.tsv written" \
        && ok "DRY_RUN: the strata, the array (50 at a time) and the merge afterok, the site's partition; nothing run" \
        || bad "dry run (rc=${rc}): $(tail -5 <<< "$out")"
    [[ ! -e "${T}/data/results/multisusie" ]] && ok "DRY_RUN wrote no results" || bad "DRY_RUN wrote ${T}/data/results/multisusie"

    out="$(cd "$T" && run_route FAKE_SBATCH_RUN=1 bash "${REPO}/slurm/submit_multisusie.sh" toy 2>&1)"; rc=$?
    O="${T}/data/results/multisusie/toy"
    nw="$(awk '!/^##/' "${O}/windows.tsv" 2>/dev/null | tail -n +2 | grep -c . || true)"
    log="$(cat "${T}/fake_slurm/sbatch.log" 2>/dev/null)"
    [[ $rc -eq 0 ]] && has "$out" "windows array" && has "$log" "--array=1-${nw}%50" && has "$log" "submit_multisusie.sh toy window" \
        && has "$log" "--dependency=afterok:" && has "$log" "submit_multisusie.sh toy merge" \
        && ok "plan job: ${nw} window(s) as one array, the merge afterok on it" \
        || { bad "plan job (rc=${rc}): $(tail -8 <<< "$out")"; echo "$log" | sed 's/^/  | /'; }
    for f in "${O}/pip.tsv.gz" "${O}/credible_sets.tsv" "${O}/windows.tsv" "${O}/hits.tsv" "${O}/inputs/strata.tsv"; do
        [[ -s "$f" ]] && ok "written: ${f#"${T}"/}" || bad "missing: ${f#"${T}"/}"
    done
    if [[ -s "${O}/pip.tsv.gz" ]]; then
        [[ "${nw}" -ge 2 ]] && ok "${nw} windows (two causal variants about 1.2 Mb apart)" || bad "${nw} window(s): expected two or more"
        while IFS= read -r causal; do
            pc="$(zcat "${O}/pip.tsv.gz" | awk -F'\t' -v c="$causal" '/^##/ {next} !h {for (i = 1; i <= NF; i++) if ($i == "PIP") p = i; h = 1; next} $1 == c {print $p}')"
            awk -v p="${pc:-0}" 'BEGIN {exit !(p > 0.9)}' && ok "causal ${causal}: PIP ${pc} > 0.9 (the SLURM route)" || bad "causal ${causal}: PIP ${pc:-none}"
        done < <(awk 'NR > 1 {print $1}' "${T}/data/truth.tsv")
        # the same windows by hand: the route must give the same PIPs
        H="${T}/by_hand"; mkdir -p "$H"
        GWAS_QC_DIR="${H}/qc" "$RS" "${REPO}/bin/multisusie_inputs.R" --trait toy --strata EUR,AFR,AMR --gwas_dir "${T}/data/results/gwas/toy" \
            --out_dir "${H}/inputs" > "${H}/log" 2>&1 \
        && GWAS_QC_DIR="${H}/qc" "$PY" "${REPO}/bin/multisusie_windows.py" --trait toy --strata EUR,AFR,AMR --gwas_dir "${T}/data/results/gwas/toy" \
            --meta "${T}/data/results/gwas/toy/POOLED.ivw_descriptive.sumstats.gz" --out_dir "$H" >> "${H}/log" 2>&1
        hrc=$?
        if [[ $hrc -eq 0 ]]; then
            while IFS= read -r wid; do
                GWAS_QC_DIR="${H}/qc" "$PY" "${REPO}/bin/run_multisusie.py" --trait toy --windows "${H}/windows.tsv" --window_id "$wid" \
                    --inputs "${H}/inputs/strata.tsv" --geno_template "${T}/data/handoff/genotypes/chr{chr}.phased.dose.vcf.gz" \
                    --bcftools "$BCF" --out_dir "${H}/windows/${wid}" >> "${H}/log" 2>&1 || hrc=1
            done < <(awk -F'\t' '/^##/ {next} !h {h = 1; next} {print $1}' "${H}/windows.tsv")
            GWAS_QC_DIR="${H}/qc" "$PY" "${REPO}/bin/multisusie_merge.py" --trait toy --windows "${H}/windows.tsv" --out_dir "$H" >> "${H}/log" 2>&1 || hrc=1
        fi
        if [[ $hrc -eq 0 ]] && diff <(zcat "${O}/pip.tsv.gz" | grep -v '^##' | cut -f1-6) <(zcat "${H}/pip.tsv.gz" | grep -v '^##' | cut -f1-6) > "${T}/diff.txt"; then
            ok "the route's PIPs equal the scripts run by hand ($(zcat "${H}/pip.tsv.gz" | grep -vc '^##') rows)"
        else
            bad "route vs by hand (rc=${hrc}): $(head -5 "${T}/diff.txt" 2>/dev/null) $(tail -3 "${H}/log")"
        fi
    fi
    qc="$(ls "${T}/qc/assertions.d" 2>/dev/null)"
    for id in multisusie_inputs multisusie_windows multisusie_converged multisusie_merge; do
        has "$qc" "${id}." && ok "QC verdict filed: ${id}" || bad "no QC verdict ${id} in ${T}/qc/assertions.d"
    done
    rr="$(cat "${T}"/data/results/run_record/*/jobs.tsv 2>/dev/null)"
    has "$rr" "MultiSuSiE windows toy" && has "$rr" "MultiSuSiE merge toy" && ok "the array and the merge are in the run record's jobs.tsv" \
        || bad "jobs.tsv: ${rr:-none}"

    # MSUS_LOCAL=1: no sbatch at all; the same results
    L="${T}/local"; mkdir -p "$L"; cp -r "${T}/data/results/gwas" "${L}/"
    : > "${T}/fake_slurm/sbatch.log"
    # (inside one Slurm job, as on a compute node: every window's trace row must be its own, not overwritten)
    out="$(cd "$T" && run_route MSUS_LOCAL=1 SLURM_JOB_ID=4242 GWAS_RESULTS="$L" GWAS_QC_DIR="${L}/qc" bash "${REPO}/slurm/submit_multisusie.sh" toy 2>&1)"; rc=$?
    [[ $rc -eq 0 && ! -s "${T}/fake_slurm/sbatch.log" && -s "${L}/multisusie/toy/pip.tsv.gz" ]] \
        && diff <(zcat "${O}/pip.tsv.gz" | grep -v '^##' | cut -f1-6) <(zcat "${L}/multisusie/toy/pip.tsv.gz" | grep -v '^##' | cut -f1-6) >/dev/null \
        && ok "MSUS_LOCAL=1: every window and the merge in the one job, no sbatch, the same PIPs" \
        || bad "MSUS_LOCAL=1 (rc=${rc}): $(tail -5 <<< "$out")"
    tr="$(ls "$L"/run_record/*/trace.d/ 2>&1)"
    nwt="$(grep -c '^multisusie_window_[0-9]*\.4242\.tsv$' <<< "$tr")"
    [[ "$nwt" -eq "$nw" && "$nw" -ge 2 ]] && has "$tr" "multisusie_merge.4242.tsv" \
        && ok "MSUS_LOCAL=1 in one Slurm job: one trace row per window (${nwt} of ${nw}), none overwritten" \
        || bad "MSUS_LOCAL=1 trace rows: ${nwt} window file(s) for ${nw} window(s): ${tr//$'\n'/ }"

    # one stratum: nothing to fine-map across ancestries, exit 0, said; a stratum without its table counts as absent
    : > "${T}/fake_slurm/sbatch.log"
    out="$(cd "$T" && run_route STRATA_LIST=EUR GWAS_RESULTS="${T}/one" bash -c 'mkdir -p "$1/gwas/toy/EUR" && cp "$2/gwas/toy/EUR.sumstats.gz" "$1/gwas/toy/" \
           && cp "$2/gwas/toy/EUR/null_model.rds" "$1/gwas/toy/EUR/" && bash "$3" toy' _ "${T}/one" "${T}/data/results" "${REPO}/slurm/submit_multisusie.sh" 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "K=1 < 2" && [[ ! -e "${T}/one/multisusie" && ! -s "${T}/fake_slurm/sbatch.log" ]] \
        && ok "a trait with one stratum: exit 0, said (K=1 < 2), nothing written or submitted" || bad "K=1 (rc=${rc}): $(tail -3 <<< "$out")"
    out="$(cd "$T" && run_route STRATA_LIST=EUR,AFR GWAS_RESULTS="${T}/one" bash "${REPO}/slurm/submit_multisusie.sh" toy 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "with a table and a null model: EUR; without: AFR" && has "$out" "K=1 < 2" \
        && ok "a stratum without its table or null model is named as absent and not counted" || bad "absent stratum (rc=${rc}): $(tail -3 <<< "$out")"

    # a survival trait: the plan leaves out a stratum with fewer events than MSUS_MAC_MIN and counts the strata again
    # (toy events: EUR 135, AFR 120, AMR 165)
    S="${T}/surv"; rm -rf "${S:?}"
    "$PY" "${HERE}/multisusie/toy.py" --out "$S" --model survival --seed 7 --bcftools "$BCF" --rscript "$RS" > "${T}/toy_surv.log" 2>&1 \
        || bad "toy.py survival: $(tail -3 "${T}/toy_surv.log")"
    : > "${T}/fake_slurm/sbatch.log"
    out="$(cd "$T" && run_route MSUS_MAC_MIN=140 MSUS_LOCAL=1 GWAS_RESULTS="${S}/results" GWAS_QC_DIR="${S}/qc1" \
           bash "${REPO}/slurm/submit_multisusie.sh" toy 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "not fine-mapped: 1 stratum(s) left after the events floor" \
        && [[ ! -e "${S}/results/multisusie/toy/windows.tsv" && ! -s "${T}/fake_slurm/sbatch.log" ]] \
        && ok "survival, MSUS_MAC_MIN=140: two strata below the events floor, one left: not fine-mapped, exit 0, no windows" \
        || bad "events floor, one stratum left (rc=${rc}): $(tail -4 <<< "$out")"
    out="$(cd "$T" && run_route MSUS_MAC_MIN=128 MSUS_LOCAL=1 GWAS_RESULTS="${S}/results" GWAS_QC_DIR="${S}/qc2" \
           bash "${REPO}/slurm/submit_multisusie.sh" toy 2>&1)"; rc=$?
    SO="${S}/results/multisusie/toy"
    [[ $rc -eq 0 ]] && has "$out" "strata fine-mapped: EUR,AMR" && grep -q '^## strata=EUR,AMR$' "${SO}/windows.tsv" \
        && grep -q 'AFR' "${SO}/inputs/excluded.tsv" && [[ -s "${SO}/pip.tsv.gz" ]] && ! zcat "${SO}/pip.tsv.gz" | grep -q 'POST_MEAN_AFR' \
        && ok "survival, MSUS_MAC_MIN=128: AFR (120 events) left out by the plan (excluded.tsv); windows and fits on EUR,AMR" \
        || bad "events floor, AFR left out (rc=${rc}): $(tail -4 <<< "$out")"

    # a bad setting is refused before anything runs
    for bad_setting in MSUS_RHO=1.5 MSUS_RHO=1 MSUS_HIT_P=0 MSUS_MAF=0.6 MSUS_MEM=32X MSUS_TIME=soon MSUS_SURVIVAL_N=cases \
                       MSUS_RESIDUAL_VARIANCE=sometimes; do
        out="$(cd "$T" && run_route "$bad_setting" DRY_RUN=1 bash "${REPO}/slurm/submit_multisusie.sh" toy 2>&1)"; rc=$?
        [[ $rc -ne 0 ]] && has "$out" "${bad_setting%%=*}" && ok "${bad_setting} refused (rr_check_domains)" \
            || bad "${bad_setting} accepted (rc=${rc}): $(tail -3 <<< "$out")"
    done
    out="$(cd "$T" && run_route MSUS_MEM=48G MSUS_TIME=1-12:00:00 MSUS_SURVIVAL_N=events DRY_RUN=1 bash "${REPO}/slurm/submit_multisusie.sh" toy 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "--mem=48G" && ok "MSUS_MEM=48G, MSUS_TIME=1-12:00:00, MSUS_SURVIVAL_N=events accepted" \
        || bad "good settings refused (rc=${rc}): $(tail -3 <<< "$out")"
fi

# ============================================================================
section "4. the Nextflow route (modules/local/multisusie): settings, environment, wiring, and its script blocks on the toy"
NFM="${REPO}/modules/local/multisusie/main.nf"
# 4a. params.multisusie_* defaults equal the SLURM route's MSUS_* (bin/run_record.sh), and the module's environment
# pins equal those of envs/gwas-py.yml and envs/gwas-r.yml
out="$(python3 - "$REPO" <<'PYEOF' 2>&1
import re, sys
repo = sys.argv[1]
sw = dict(re.findall(r'"(MSUS_[A-Z_]+)\|([^|]*)\|', open(f"{repo}/bin/run_record.sh").read()))
nf = {k: (q if q else v) for k, q, v in re.findall(r"^\s*multisusie_(\w+)\s*=\s*(?:'([^']*)'|(\S+))", open(f"{repo}/nextflow.config").read(), re.M)}
pairs = {"hit_p": "MSUS_HIT_P", "maf": "MSUS_MAF", "window_mb": "MSUS_WINDOW_MB", "step_mb": "MSUS_STEP_MB", "exclude": "MSUS_EXCLUDE",
         "L": "MSUS_L", "rho": "MSUS_RHO", "mac_min": "MSUS_MAC_MIN", "coverage": "MSUS_COVERAGE", "purity_flag": "MSUS_PURITY_FLAG",
         "residual_variance": "MSUS_RESIDUAL_VARIANCE", "survival_n": "MSUS_SURVIVAL_N", "max_iter": "MSUS_MAX_ITER"}
bad = []
for p, s in pairs.items():
    a, b = nf.get(p), sw.get(s)
    try:
        same = a is not None and b is not None and float(a) == float(b)
    except ValueError:
        same = a == b
    if not same:
        bad.append(f"multisusie_{p}={a} vs {s}={b}")
print("PARAMS", "ok" if not bad else "; ".join(bad), len(pairs))
def pins(f):
    out = {}
    for line in open(f):
        m = re.match(r'\s*-\s*"?([A-Za-z0-9_.-]+)\s*(?:==|=|\s@\s)\s*([^"\s#]+)', line)
        if m:
            out[m.group(1)] = m.group(2)
    return out
env = pins(f"{repo}/modules/local/multisusie/environment.yml")
ref = {**pins(f"{repo}/envs/gwas-r.yml"), **pins(f"{repo}/envs/gwas-py.yml")}
diff = [f"{k} {v} (envs: {ref.get(k)})" for k, v in env.items() if ref.get(k) != v]
print("PINS", "ok" if not diff and env else "; ".join(diff) or "none read", len(env))
# a pip dependency fetched with git+ needs git in the environment (a fresh conda env has none)
for f in (f"{repo}/envs/gwas-py.yml", f"{repo}/modules/local/multisusie/environment.yml"):
    t = open(f).read()
    if "git+" in t:
        print("GIT", "ok" if re.search(r"^\s*-\s*git\s*(#.*)?$", t, re.M) else f"{f}: a git+ pip dependency but no '- git'")
PYEOF
)"
has "$out" "PARAMS ok" && ok "params.multisusie_* = the MSUS_* defaults of bin/run_record.sh ($(awk '/^PARAMS/ {print $3}' <<< "$out") settings)" \
    || bad "Nextflow params vs MSUS_*: $(grep -m1 PARAMS <<< "$out" || echo "$out")"
has "$out" "PINS ok" && ok "modules/local/multisusie/environment.yml: its $(awk '/^PINS/ {print $3}' <<< "$out") pins are those of envs/gwas-py.yml and envs/gwas-r.yml" \
    || bad "environment.yml pins: $(grep -m1 PINS <<< "$out" || echo "$out")"
[[ "$(grep -c '^GIT ok' <<< "$out")" -eq 2 ]] && ok "envs/gwas-py.yml and the module's environment.yml list git (the MultiSuSiE pip git+ install needs it)" \
    || bad "git in the environments: $(grep GIT <<< "$out" || echo 'no git+ dependency found')"
# 4b. the wiring: the default for one trait at a time, MG-FLASH-FM kept for related traits, no method removed
FM="${REPO}/subworkflows/fine_mapping/main.nf"
grep -qE "^ +single_trait_fm += 'multisusie'" "${REPO}/nextflow.config" && grep -qE "^ +multi_ancestry_fm += 'mg-flash-fm'" "${REPO}/nextflow.config" \
    && grep -q "multi_ancestry_method == 'multisusie'" "$FM" && grep -q "multi_ancestry_method == 'mg-flash-fm'" "$FM" \
    && grep -q "multi_ancestry_method == 'susie-me'" "$FM" && grep -q "MULTISUSIE_MERGE(ch_msus_merge)" "$FM" \
    && ok "single_trait_fm = 'multisusie' (the default), multi_ancestry_fm = 'mg-flash-fm'; FINE_MAPPING keeps MG-FLASH-FM and SuSiE-ME beside it" \
    || bad "fine-mapping wiring"
grep -q -- '--null_model_rds ${prefix}.null_model.rds' "${REPO}/modules/local/tractor_genesis_adapter/main.nf" \
    && grep -q "fm_multi == 'multisusie'" "${REPO}/modules/local/tractor_genesis_adapter/main.nf" \
    && grep -q "tractor_null_models = ch_tractor_null_models" "${REPO}/subworkflows/gwas/main.nf" \
    && grep -q "tractor_vcfs      = ch_tractor_vcfs" "${REPO}/subworkflows/gwas/main.nf" \
    && grep -q "fine-maps the Tractor-GENESIS strata" "${REPO}/main.nf" \
    && ok "TRACTOR_GENESIS keeps its null model when MultiSuSiE is selected; GWAS_WORKFLOW emits the null models and the VCFs; main.nf refuses it without run_tractor" \
    || bad "TRACTOR_GENESIS / GWAS_WORKFLOW / main.nf wiring for MultiSuSiE"
out="$(python3 "${REPO}/tests/nf_audit.py" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "0 problems" && ok "tests/nf_audit.py: $(head -1 <<< "$out"), 0 problems" || bad "nf_audit (rc=${rc}): $(tail -5 <<< "$out")"

# 4c. the three script blocks, on the toy of section 3, with the defaults of nextflow.config: the same PIPs as the
# SLURM route; the merge's QC gate stops on a window that did not converge, and the override proceeds
if [[ ! -s "${O:-/nonexistent}/pip.tsv.gz" ]]; then
    skip "Nextflow script blocks: the SLURM route's results of section 3 are not there to compare with"
else
    N="${T}/nf"; rm -rf "${N:?}"; mkdir -p "$N/plan" "$N/pybin"
    printf '#!/bin/sh\nexec "%s" "$@"\n' "$PY" > "$N/pybin/python3"; chmod +x "$N/pybin/python3"   # a venv's python must be run by its own path
    NFPATH="${REPO}/bin:${N}/pybin:${PATH}"
    G="${T}/data/results/gwas/toy"; VCF="${T}/data/handoff/genotypes/chr22.phased.dose.vcf.gz"
    nfp() { sed -n "s/^ *multisusie_$1 *= *'\{0,1\}\([^' ]*\)'\{0,1\}.*/\1/p" "${REPO}/nextflow.config"; }
    extract() {   # extract <process> <out.sh> name=value ...: the block as the task runs it (indentation stripped, as Nextflow does)
        local p="$1" f="$2"; shift 2
        python3 "${REPO}/tests/nf_script_extract.py" "$NFM" "$p" "${f}.raw" "$@" 2> "${f}.err" \
            && python3 -c 'import sys, textwrap; open(sys.argv[2], "w").write(textwrap.dedent(open(sys.argv[1]).read()))' "${f}.raw" "$f"
    }
    stage=""; sep=""
    for s in EUR AFR AMR; do
        mkdir -p "$N/plan/ss" "$N/plan/nm_${s}"
        ln -sf "${G}/${s}.sumstats.gz" "$N/plan/ss/toy.${s}.toy.tractor_genesis.tsv.gz"
        ln -sf "${G}/${s}/null_model.rds" "$N/plan/nm_${s}/toy.${s}.toy.null_model.rds"
        stage+="${sep}mkdir -p gwas/${s} && ln -sf \$(readlink -f ss/toy.${s}.toy.tractor_genesis.tsv.gz) gwas/${s}.sumstats.gz && ln -sf \$(readlink -f nm_${s}/toy.${s}.toy.null_model.rds) gwas/${s}/null_model.rds"
        sep=$'\n    '
    done
    extract MULTISUSIE_PLAN "$N/plan.sh" stage="$stage" trait=toy strata_csv=EUR,AFR,AMR hit_p="$(nfp hit_p)" maf="$(nfp maf)" \
        window_mb="$(nfp window_mb)" step_mb="$(nfp step_mb)" exclude="$(nfp exclude)" mac_min="$(nfp mac_min)" task.process=MULTISUSIE_PLAN
    out="$(cd "$N/plan" && env PATH="$NFPATH" bash "$N/plan.sh" 2>&1)"; rc=$?
    P="$N/plan/plan"
    [[ ! -s "$N/plan.sh.err" && $rc -eq 0 && -s "$P/windows.tsv" && -s "$P/hits.tsv" && -s "$P/inputs/strata.tsv" && -d "$P/windows" && -s "$N/plan/versions.yml" ]] \
        && ls "$N/plan/qc/assertions.d/" | grep -q '^multisusie_inputs\.' && ls "$N/plan/qc/assertions.d/" | grep -q '^multisusie_windows\.' \
        && ok "MULTISUSIE_PLAN (script block): windows.tsv, hits.tsv, inputs/, windows/, versions.yml and both QC verdicts (its declared outputs)" \
        || bad "MULTISUSIE_PLAN (rc=${rc}): $(cat "$N/plan.sh.err" 2>/dev/null) $(tail -5 <<< "$out")"
    wids="$(awk -F'\t' '/^##/ {next} !h {for (i = 1; i <= NF; i++) if ($i == "WINDOW_ID") c = i; h = 1; next} {print $c}' "$P/windows.tsv" 2>/dev/null)"
    diff <(awk -F'\t' '/^##/ {next} !h {for (i = 1; i <= NF; i++) if ($i == "WINDOW_ID") c = i; h = 1; next} {print $c}' "${O}/windows.tsv") <(echo "$wids") >/dev/null \
        && ok "the plan's windows (--meta compute) are the SLURM route's (the pooled file): $(wc -w <<< "$wids")" || bad "windows differ: NF ${wids//$'\n'/,}"
    M="$N/merge"; mkdir -p "$M/qc_plan" "$M/fitted"; ln -s "$N/plan/qc" "$M/qc_plan/qc"; ln -s "$P/windows.tsv" "$M/windows.tsv"
    i=0; fit_ok=1
    for wid in $wids; do
        i=$((i + 1)); F="$N/fit_${i}"; mkdir -p "$F"
        ln -s "$P/windows.tsv" "$F/windows.tsv"; ln -s "$P/inputs" "$F/inputs"; ln -s "$P/windows" "$F/slices"
        stage=""; sep=""; geno=""
        for s in EUR AFR AMR; do
            mkdir -p "$F/vcf_${s}" "$F/idx_${s}"; ln -s "$VCF" "$F/vcf_${s}/cohort.vcf.gz"; ln -s "${VCF}.csi" "$F/idx_${s}/cohort.vcf.gz.csi"
            stage+="${sep}ln -sf \$(readlink -f vcf_${s}/cohort.vcf.gz) geno/${s}.vcf.gz && ln -sf \$(readlink -f idx_${s}/cohort.vcf.gz.csi) geno/${s}.vcf.gz.csi"
            sep=$'\n    '; geno+=" --geno_stratum ${s}=geno/${s}.vcf.gz"
        done
        extract MULTISUSIE_FIT "$F/fit.sh" stage="$stage" geno_args="${geno# }" trait=toy windows_tsv=windows.tsv window_id="$wid" \
            maf="$(nfp maf)" mac_min="$(nfp mac_min)" L="$(nfp L)" rho="$(nfp rho)" coverage="$(nfp coverage)" purity="$(nfp purity_flag)" \
            resid="$(nfp residual_variance)" surv_n="$(nfp survival_n)" mem_arg="--mem_limit 8000M" max_iter="$(nfp max_iter)" \
            threads=1 task.process=MULTISUSIE_FIT
        out="$(cd "$F" && env PATH="$NFPATH" bash "$F/fit.sh" 2>&1)"; rc=$?
        if [[ ! -s "$F/fit.sh.err" && $rc -eq 0 && -s "$F/${wid}/pip.tsv" && -s "$F/${wid}/credible_sets.tsv" && -s "$F/versions.yml" ]] \
            && grep -q "MultiSuSiE: a89e091" "$F/versions.yml" && ls "$F/qc/assertions.d/" | grep -q "^multisusie_converged\.toy\.${wid}\."; then
            ln -s "$F/${wid}" "$M/fitted/${wid}"; mkdir -p "$M/qc_fit${i}"; ln -s "$F/qc" "$M/qc_fit${i}/qc"
        else
            fit_ok=0; bad "MULTISUSIE_FIT ${wid} (rc=${rc}): $(cat "$F/fit.sh.err" 2>/dev/null) $(tail -5 <<< "$out")"
        fi
    done
    [[ $fit_ok == 1 && $i -gt 0 ]] && ok "MULTISUSIE_FIT (script block, one task per window, a VCF per stratum by --geno_stratum, .csi index): ${i} window(s), pip.tsv, credible_sets.tsv, the commit in versions.yml, the convergence verdict"
    extract MULTISUSIE_MERGE "$N/merge.sh" prefix=toy trait=toy override= windows_tsv=windows.tsv task.process=MULTISUSIE_MERGE
    out="$(cd "$M" && env PATH="$NFPATH" bash "$N/merge.sh" 2>&1)"; rc=$?
    if [[ ! -s "$N/merge.sh.err" && $rc -eq 0 && -s "$M/toy.multisusie.pip.tsv.gz" ]] \
        && diff <(zcat "${O}/pip.tsv.gz" | grep -v '^##' | cut -f1-6) <(zcat "$M/toy.multisusie.pip.tsv.gz" | grep -v '^##' | cut -f1-6) > "$N/diff.txt"; then
        ok "MULTISUSIE_MERGE (script block): the same PIPs as the SLURM route ($(zcat "$M/toy.multisusie.pip.tsv.gz" | grep -vc '^##') rows); its QC gate passed"
    else
        bad "MULTISUSIE_MERGE vs the SLURM route (rc=${rc}): $(cat "$N/merge.sh.err" 2>/dev/null) $(head -3 "$N/diff.txt" 2>/dev/null) $(tail -5 <<< "$out")"
    fi
    [[ -s "$M/toy.multisusie.credible_sets.flat.tsv" ]] && ! grep -q '^##' "$M/toy.multisusie.credible_sets.flat.tsv" \
        && [[ "$(grep -vc '^##' "$M/toy.multisusie.credible_sets.tsv")" -eq "$(wc -l < "$M/toy.multisusie.credible_sets.flat.tsv")" ]] \
        && ok "the credible sets twice: with the '##' lines, and plain for CREDIBLE_SETS (the same rows)" || bad "credible-set outputs of the merge"
    # a window whose fit did not converge (its verdict FAIL): the merge's gate stops; the override proceeds, recorded
    M2="$N/merge_fail"; mkdir -p "$M2/qc_fit99/qc/assertions.d"; cp -a "$M"/qc_plan "$M"/fitted "$M"/windows.tsv "$M2/"
    for d in "$M"/qc_fit[0-9]*; do [[ -e "$d" ]] && cp -a "$d" "$M2/"; done
    printf 'multisusie_converged\tFAIL\t100\ttoy fake: not converged in 100 iterations\n' > "$M2/qc_fit99/qc/assertions.d/multisusie_converged.toy.fake.tsv"
    out="$(cd "$M2" && env PATH="$NFPATH" bash "$N/merge.sh" 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "multisusie_converged" && [[ -s "$M2/toy.multisusie.pip.tsv.gz" ]] \
        && ok "a window not converged: the merge writes its outputs, then its QC gate stops (exit ${rc}), naming multisusie_converged" \
        || bad "merge gate on a FAIL verdict (rc=${rc}): $(tail -3 <<< "$out")"
    extract MULTISUSIE_MERGE "$N/merge_ovr.sh" prefix=toy trait=toy override=multisusie_converged windows_tsv=windows.tsv task.process=MULTISUSIE_MERGE
    out="$(cd "$M2" && env PATH="$NFPATH" bash "$N/merge_ovr.sh" 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && grep -rqs "OVERRIDE" "$M2/qc" \
        && ok "params.multisusie_gate_override = 'multisusie_converged': proceeds, and the override is recorded in qc/" \
        || bad "merge gate override (rc=${rc}): $(tail -3 <<< "$out")"
fi

# ============================================================================
echo ""
echo "passed ${pass}, failed ${failn}, skipped ${skipn}"
[[ $failn -eq 0 ]]
