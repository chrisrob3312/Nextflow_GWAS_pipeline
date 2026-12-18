#!/bin/bash
#SBATCH --job-name=check_envs
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
# --partition, --account and --output come from the sbatch command line (docs/HPC_SITE.md).

# ============================================================================
# check_envs.sh: activate each of the four conda envs and show it can do its job
# ============================================================================
#   gwas-r   library() on every R package the SLURM path loads (bin/check_r_libs.R); bcftools;
#            hyprcoloc and Primo reported (installed by hand; hyprcoloc needed only with RUN_COLOC=true,
#            Primo with lcmix and limma only by the PRIMO module)
#   gwas-py  import pandas, numpy, scipy
#   lai      java -version (FLARE needs Java 11 or later); the imports Tractor's scripts use; bcftools;
#            Tractor's extract_tracts.py (rfmix2) and extract_tracts_flare.py (flare) reported, not failed
#   mrmega   MR-MEGA on PATH
#   and envs.tsv still matches envs/*.yml (bin/envs_tsv.sh --check)
#   and, for each env, its build record (16 Dec 2026; bin/activate_env.sh step 6): an env that a failed
#   rebuild left as it was before, or that was built from another yml than envs.tsv records, FAILS
#   here ("STALE") even when every program in it answers. An env with no record (built by hand, or
#   before 16 Dec 2026) is noted, not failed.
#
# Every failure is a hard failure: all checks run, then the script exits 1 if any failed and
# the last line says FAIL. coxme and metafor get their own message, because without them the
# adapter and the meta-analysis still run, quietly, on a weaker model.
#
# Usage, from the repo root (with the site settings of docs/HPC_SITE.md exported):
#   sbatch --partition="$SLURM_PARTITION" --account="$SLURM_ACCOUNT" \
#          --output="$PWD/logs/check_envs_%j.out" bin/check_envs.sh
#   bash bin/check_envs.sh          # the same checks, on a login node
# ============================================================================
set -uo pipefail     # no -e: every check runs, failures are collected and reported at the end

# Repo root (Slurm runs this file from a spool copy; see docs/HPC_SITE.md)
for REPO in "${GWAS_REPO:-}" "${SLURM_SUBMIT_DIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; do
    [[ -f "${REPO}/bin/activate_env.sh" ]] && break
done
[[ -f "${REPO}/bin/activate_env.sh" ]] || { echo "ERROR: cannot find the repo (run from the repo root, or export GWAS_REPO)" >&2; exit 1; }

# The R packages the SLURM path loads: the 14 of the plan, R.utils (without which
# data.table::fread cannot read a .gz at all), coloc + susieR for colocalization, and GRAB for
# SURVIVAL_RELATEDNESS=spagrm (SPAGRM, 2 Dec 2026).
R_PACKAGES=(GENESIS SeqArray SeqVarTools SNPRelate GWASTools coxme survival metafor
            data.table R.utils optparse argparse qqman ggplot2 Matrix coloc susieR GRAB)
PY_GWAS=(pandas numpy scipy numba MultiSuSiE)   # numba + MultiSuSiE: bin/run_multisusie.py (fine-mapping)
PY_LAI=(numpy pandas argparse contextlib gzip logging re os)   # Tractor's extract_tracts.py / extract_tracts_flare.py: stdlib only

PY_CHECK='import importlib, sys
bad = 0
for m in sys.argv[1:]:
    try:
        mod = importlib.import_module(m)
        print("ok      %-12s %s" % (m, getattr(mod, "__version__", "")))
    except Exception as e:
        print("MISSING %-12s %s" % (m, e))
        bad = 1
print("python %s at %s" % (sys.version.split()[0], sys.executable))
sys.exit(bad)'

FAILED=()

# tool_check NAME [VERSION_FLAG]: NAME comes from this env (a copy elsewhere on PATH, e.g. a
# system install, does not count) and answers VERSION_FLAG (default --version); prints its first line
tool_check() {
    local p v
    p="$(command -v "$1")" || { echo "MISSING $1: not on PATH"; return 1; }
    if [[ "$p" != "${CONDA_PREFIX:-/nonexistent}/"* ]]; then
        echo "MISSING $1: the one on PATH is ${p}, not from this env (${CONDA_PREFIX:-none})"
        return 1
    fi
    v="$("$1" "${2:---version}" 2>&1)" || { echo "MISSING $1: ${v%%$'\n'*}"; return 1; }
    echo "ok      $(printf '%-12s' "$1") ${v%%$'\n'*}"
}

gwas_r_check() {
    local rc=0
    Rscript "${REPO}/bin/check_r_libs.R" "${R_PACKAGES[@]}" || rc=1
    tool_check bcftools || rc=1
    if Rscript "${REPO}/bin/check_r_libs.R" hyprcoloc >/dev/null 2>&1; then
        echo "ok      hyprcoloc    installed (used with RUN_COLOC=true)"
    else
        echo "note    hyprcoloc    not installed: needed only with RUN_COLOC=true (install: envs/gwas-r.yml)"
    fi
    if [[ -n "${COLOC_RT_RLIB:-}" ]] && R_LIBS="${COLOC_RT_RLIB}" Rscript "${REPO}/bin/check_r_libs.R" mvsusieR mashr >/dev/null 2>&1; then
        echo "ok      mvsusieR     installed in COLOC_RT_RLIB (used by --mode related_traits with COLOC_RT_METHOD mvsusie or both)"
    else
        echo "note    mvsusieR     not found in COLOC_RT_RLIB: needed only by --mode related_traits with COLOC_RT_METHOD mvsusie or both (install: bin/install_related_traits_pkgs.sh <dir> mvsusie)"
    fi
    if Rscript "${REPO}/bin/check_r_libs.R" Primo lcmix limma >/dev/null 2>&1; then
        echo "ok      Primo        installed with lcmix and limma (used by the PRIMO module)"
    else
        echo "note    Primo        Primo, lcmix or limma not installed: the PRIMO module stops without them (install: envs/gwas-r.yml)"
    fi
    return "$rc"
}

# check_env ENV COMMAND...: activate ENV in a subshell ( ... ) so the activation does not carry
# over to the next env, then run the check command there. Prints the output; returns its status.
check_env() {
    local env="$1"; shift
    echo ""
    echo "== ${env}"
    (
        source "${REPO}/bin/activate_env.sh" "$env" || exit 10
        rc=0
        "$@" || rc=$?
        case "${GWAS_ENV_BUILD_STATE:-}" in
            current)    echo "ok      build record ${GWAS_ENV_BUILD_NOTE}" ;;
            stale)      echo "STALE   build record ${GWAS_ENV_BUILD_NOTE}"
                        echo "HARD FAIL: ${env} is not the env envs.tsv records; rebuild it (docs/HPC_SITE.md, \"Building the envs\")"
                        [[ $rc -ne 0 ]] || rc=11 ;;
            *)          echo "note    build record ${GWAS_ENV_BUILD_NOTE:-none}" ;;
        esac
        exit "$rc"
    )
}

out="$(check_env gwas-r gwas_r_check 2>&1)"
rc=$?
echo "$out"
if [[ $rc -ne 0 ]]; then
    FAILED+=(gwas-r)
    if grep -q "^MISSING coxme " <<< "$out"; then
        echo "HARD FAIL: coxme is missing; the adapter would fit the Cox null WITHOUT the kinship frailty"
    fi
    if grep -q "^MISSING metafor " <<< "$out"; then
        echo "HARD FAIL: metafor is missing; meta_analyze_strata.R would fall back to fixed-effect IVW"
    fi
    if grep -q "^MISSING GRAB " <<< "$out"; then
        echo "HARD FAIL: GRAB is missing; SURVIVAL_RELATEDNESS=spagrm (ARM=survival_spagrm) stops without it (SPAGRM, bin/spagrm.R)"
    fi
fi

check_env gwas-py python3 -c "$PY_CHECK" "${PY_GWAS[@]}" || FAILED+=(gwas-py)

lai_check() {
    local rc=0
    tool_check java -version || rc=1
    tool_check bcftools || rc=1
    python3 -c "$PY_CHECK" "${PY_LAI[@]}" || rc=1
    # Tractor's extraction scripts are placed in the env by hand (docs/HPC_SITE.md). Reported here, not failed: only
    # RUN_TRACTOR_PREP=true runs them, and the launcher refuses such a launch when the bundle's method's script is
    # missing (slurm/submit_full_pipeline.sh). extract_tracts.py is for lai_method rfmix2 (the default since 9 Dec
    # 2026), extract_tracts_flare.py for flare.
    local x p
    for x in extract_tracts.py extract_tracts_flare.py; do
        if p="$(command -v "$x")"; then echo "ok      $(printf '%-12s' "$x") ${p}"
        else echo "WARNING: Tractor's ${x} is not in the lai env (${GWAS_ENV_PREFIX:-?}/bin): RUN_TRACTOR_PREP=true on a bundle with lai_method $([[ "$x" == extract_tracts.py ]] && echo "rfmix2 (the default)" || echo flare) needs it; copy scripts/${x} from Tractor commit 2860728 there (docs/HPC_SITE.md)"; fi
    done
    return "$rc"
}
check_env lai lai_check || FAILED+=(lai)

mrmega_check() { tool_check MR-MEGA; }
check_env mrmega mrmega_check || FAILED+=(mrmega)

echo ""
echo "== envs.tsv"
bash "${REPO}/bin/envs_tsv.sh" --check || FAILED+=(envs.tsv)

echo ""
if [[ ${#FAILED[@]} -eq 0 ]]; then
    echo "check_envs: PASS (gwas-r, gwas-py, lai, mrmega; envs.tsv matches the ymls)"
    exit 0
fi
echo "check_envs: FAIL (${FAILED[*]})"
exit 1
