#!/bin/bash
#SBATCH --job-name=multisusie
#SBATCH --time=4:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
# --partition, --account, --output and --error come from the sbatch command line
# (slurm/submit_full_pipeline.sh, or the direct-submit form in docs/HPC_SITE.md).

# ============================================================================
# STEP 2c: MultiSuSiE multi-ancestry fine-mapping, one trait (docs/methods/MULTISUSIE.md)    RUN_MULTISUSIE
# ============================================================================
# Rossen et al. 2026 (Nat Genet 58:67-76): one fine-mapping across the strata, each with its own estimates and its
# own in-sample LD. The meta-analysis chooses the loci; the strata are what is fine-mapped (the meta table never is).
# Three steps of this one script:
#   plan    (this job, submitted by the launcher after the trait's combine job)
#           1. bin/multisusie_inputs.R (gwas-r): per stratum, the tested samples, N, events, varY and the covariates
#              from the null model results/gwas/<trait>/<S>/null_model.rds, checked against <S>.sumstats.gz; a survival
#              stratum with fewer than MSUS_MAC_MIN events is left out, and the strata are counted again from its
#              strata.tsv (fewer than two left: not fine-mapped, exit 0)
#           2. bin/multisusie_windows.py (gwas-py): the hits (P_TOTAL < MSUS_HIT_P in a stratum, or in the pooled IVW
#              fixed effect POOLED.ivw_descriptive.sumstats.gz, with MAF > MSUS_MAF; TESTABLE_TOTAL = 1 for a
#              survival trait; hits in MSUS_EXCLUDE not used) and the MSUS_WINDOW_MB windows every MSUS_STEP_MB
#              -> results/multisusie/<trait>/windows.tsv, hits.tsv, windows/<id>/<S>.sumstats.tsv.gz
#           3. the QC gate (multisusie_inputs, multisusie_windows), then one array task per window (at most
#              MSUS_ARRAY_MAX at a time) and the merge job, afterok on the array; both are noted in the run record
#   window  (an array task) bin/run_multisusie.py on window <SLURM_ARRAY_TASK_ID> of windows.tsv: the in-sample LD of
#           each stratum (bcftools from the gwas-r env on the bundle's phased dose VCFs; numpy) and MultiSuSiE
#           -> windows/<id>/pip.tsv, credible_sets.tsv
#   merge   bin/multisusie_merge.py: one PIP per variant (the central-1 Mb rule) -> results/multisusie/<trait>/
#           pip.tsv.gz, credible_sets.tsv; then the QC gate QC_REQUIRE_MULTISUSIE (a window that did not converge
#           stops here, after the outputs are written; QC_GATE_OVERRIDE=multisusie_converged proceeds, recorded)
# Strata: the bundle's strata (STRATA_LIST) with a table and a null model; fewer than two: nothing to do (exit 0).
# The tables must have been made with this launch's sample exclusions (EXCLUDE_SAMPLES), as for MR-MEGA.
#
# Usage (normally submitted by slurm/submit_full_pipeline.sh with RUN_MULTISUSIE=true):
#   sbatch <site args> slurm/submit_multisusie.sh <trait>          the plan job (it submits the rest)
#   DRY_RUN=1 bash slurm/submit_multisusie.sh <trait>              logs the strata, the settings and what it would submit
#   MSUS_LOCAL=1 bash slurm/submit_multisusie.sh <trait>           every step here, one window after another (no sbatch)
# Settings (bin/run_record.sh, config/gwas_settings.txt): MSUS_HIT_P MSUS_MAF MSUS_WINDOW_MB MSUS_STEP_MB MSUS_EXCLUDE
# MSUS_L MSUS_RHO MSUS_MAC_MIN MSUS_COVERAGE MSUS_PURITY_FLAG MSUS_RESIDUAL_VARIANCE MSUS_SURVIVAL_N MSUS_MAX_ITER
# MSUS_ARRAY_MAX MSUS_MEM MSUS_TIME MSUS_CPUS.
# Each window step records its own trace row (step multisusie_window_<index> under MSUS_LOCAL, where every window runs
# in the one plan job; the array task's own id otherwise).
# The window jobs' self-submitted ids are in the run record's jobs.tsv; the launch's finalise job does not wait on
# them (it is submitted before the windows are known), so their trace rows appear when the run record is finalised again.
# ============================================================================
set -euo pipefail

# Repo root (Slurm runs a batch script from a spool copy; see docs/HPC_SITE.md)
for SCRIPT_DIR in "${GWAS_REPO:-}" "${SLURM_SUBMIT_DIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; do
    [[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] && break
done
[[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] || { echo "ERROR: cannot find the repo (submit from the repo root, or export GWAS_REPO)" >&2; exit 1; }
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
DRY_RUN="${DRY_RUN:-0}"
TRAIT="${1:?trait required (efs, os, mrd_level)}"
STEP="${2:-plan}"
case "${STEP}" in plan|window|merge) ;; *) echo "ERROR: step '${STEP}': use plan, window or merge" >&2; exit 2 ;; esac
# a window step run inside another job (MSUS_LOCAL) shares that job's id: its index keeps its trace row its own
[[ "${DRY_RUN}" == 1 ]] || rr_begin "multisusie_${STEP}${MSUS_WINDOW_INDEX:+_${MSUS_WINDOW_INDEX}}"

HIT_P="${MSUS_HIT_P:-$(rr_default MSUS_HIT_P)}"
MAF="${MSUS_MAF:-$(rr_default MSUS_MAF)}"
WINDOW_MB="${MSUS_WINDOW_MB:-$(rr_default MSUS_WINDOW_MB)}"
STEP_MB="${MSUS_STEP_MB:-$(rr_default MSUS_STEP_MB)}"
EXCLUDE="${MSUS_EXCLUDE:-$(rr_default MSUS_EXCLUDE)}"
L="${MSUS_L:-$(rr_default MSUS_L)}"
RHO="${MSUS_RHO:-$(rr_default MSUS_RHO)}"
MAC_MIN="${MSUS_MAC_MIN:-$(rr_default MSUS_MAC_MIN)}"
COVERAGE="${MSUS_COVERAGE:-$(rr_default MSUS_COVERAGE)}"
PURITY_FLAG="${MSUS_PURITY_FLAG:-$(rr_default MSUS_PURITY_FLAG)}"
RESID="${MSUS_RESIDUAL_VARIANCE:-$(rr_default MSUS_RESIDUAL_VARIANCE)}"
SURVIVAL_N="${MSUS_SURVIVAL_N:-$(rr_default MSUS_SURVIVAL_N)}"
MAX_ITER="${MSUS_MAX_ITER:-$(rr_default MSUS_MAX_ITER)}"
ARRAY_MAX="${MSUS_ARRAY_MAX:-$(rr_default MSUS_ARRAY_MAX)}"
MEM="${MSUS_MEM:-$(rr_default MSUS_MEM)}"
TIME="${MSUS_TIME:-$(rr_default MSUS_TIME)}"
CPUS="${MSUS_CPUS:-$(rr_default MSUS_CPUS)}"
LOCAL="${MSUS_LOCAL:-0}"
rr_check_domains MSUS_HIT_P MSUS_MAF MSUS_WINDOW_MB MSUS_STEP_MB MSUS_L MSUS_RHO MSUS_MAC_MIN MSUS_COVERAGE MSUS_PURITY_FLAG \
    MSUS_RESIDUAL_VARIANCE MSUS_SURVIVAL_N MSUS_MAX_ITER MSUS_ARRAY_MAX MSUS_CPUS MSUS_MEM MSUS_TIME || exit 2

GWAS_DIR="${GWAS_RESULTS}/gwas/${TRAIT}"
OUT="${GWAS_RESULTS}/multisusie/${TRAIT}"
WINDOWS="${OUT}/windows.tsv"
INPUTS="${OUT}/inputs/strata.tsv"
GENO_TEMPLATE="${HANDOFF_DIR:-${SCRIPT_DIR}/data/handoff}/genotypes/chr{chr}.phased.dose.vcf.gz"
LOG_DIR="${LOG_DIR:-${SCRIPT_DIR}/logs}"
list() { if [[ $# -gt 0 ]]; then local IFS=,; echo "$*"; else echo none; fi; }
n_windows() { awk '!/^##/' "${WINDOWS}" | tail -n +2 | grep -c . || true; }

# ---------------------------------------------------------------------------------------------------------------
if [[ "${STEP}" == window ]]; then
    IDX="${SLURM_ARRAY_TASK_ID:-${MSUS_WINDOW_INDEX:-}}"
    [[ "${IDX}" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: window step without SLURM_ARRAY_TASK_ID (or MSUS_WINDOW_INDEX)" >&2; exit 2; }
    WID="$(awk -F'\t' '!/^##/' "${WINDOWS}" | awk -F'\t' -v i="${IDX}" 'NR == 1 {for (k = 1; k <= NF; k++) if ($k == "WINDOW_ID") c = k; next} NR - 1 == i {print $c}')"
    [[ -n "${WID}" ]] || { echo "ERROR: ${WINDOWS} has no window ${IDX}" >&2; exit 2; }
    echo "MultiSuSiE ${TRAIT}: window ${IDX} of $(n_windows): ${WID}"
    rr_args "trait=${TRAIT} window=${WID} L=${L} rho=${RHO}" "${WINDOWS}" "${INPUTS}"
    # bcftools lives in the gwas-r env: its path is taken there and handed to the Python step (gwas-py)
    source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r
    BCFTOOLS="$(command -v bcftools)" || { echo "ERROR: no bcftools in the gwas-r env" >&2; exit 1; }
    source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-py
    set_thread_env
    # numba compiles MultiSuSiE's kernels on first use and caches them beside the package by default, which a shared,
    # read-only env refuses: the cache goes to the job's own TMPDIR
    export NUMBA_CACHE_DIR="${TMPDIR:-/tmp}/numba_cache_${USER:-user}"
    mkdir -p "${NUMBA_CACHE_DIR}"
    # the memory pre-check reads the task's limit from SLURM_MEM_PER_NODE / SLURM_MEM_PER_CPU (the plan job's under
    # MSUS_LOCAL, where the windows run inside it)
    python3 "${SCRIPT_DIR}/bin/run_multisusie.py" --trait "${TRAIT}" --windows "${WINDOWS}" --window_id "${WID}" \
        --inputs "${INPUTS}" --geno_template "${GENO_TEMPLATE}" --bcftools "${BCFTOOLS}" --out_dir "${OUT}/windows/${WID}" \
        --maf "${MAF}" --mac_min "${MAC_MIN}" --L "${L}" --rho "${RHO}" --coverage "${COVERAGE}" \
        --purity_flag "${PURITY_FLAG}" --residual_variance "${RESID}" --survival_n "${SURVIVAL_N}" --max_iter "${MAX_ITER}"
    exit 0
fi

if [[ "${STEP}" == merge ]]; then
    rr_args "trait=${TRAIT}" "${WINDOWS}"
    source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-py
    python3 "${SCRIPT_DIR}/bin/multisusie_merge.py" --trait "${TRAIT}" --windows "${WINDOWS}" --out_dir "${OUT}"
    qc_gate_or_exit "${QC_REQUIRE_MULTISUSIE}" "the MultiSuSiE results of ${TRAIT} are used"
    exit 0
fi

# --- plan ------------------------------------------------------------------------------------------------------
STRATA_RUN="${STRATA_LIST:-$(bundle_strata)}" || exit 1
PRESENT=(); ABSENT=()
for s in ${STRATA_RUN//,/ }; do
    if [[ -s "${GWAS_DIR}/${s}.sumstats.gz" && -s "${GWAS_DIR}/${s}/null_model.rds" ]]; then PRESENT+=("$s"); else ABSENT+=("$s"); fi
done
K=${#PRESENT[@]}
echo "MultiSuSiE ${TRAIT}: strata with a table and a null model: $(list ${PRESENT[@]+"${PRESENT[@]}"}); without: $(list ${ABSENT[@]+"${ABSENT[@]}"})"
if (( K < 2 )); then
    echo "MultiSuSiE ${TRAIT}: excluded: K=${K} < 2 (multi-ancestry fine-mapping needs two strata or more)"
    exit 0
fi
POOLED="${GWAS_DIR}/POOLED.ivw_descriptive.sumstats.gz"
if [[ -s "${POOLED}" ]]; then META="${POOLED}"; else META=compute; fi
echo "MultiSuSiE ${TRAIT}: hits P < ${HIT_P} (strata, and the meta-analysis: ${META}), MAF > ${MAF}; windows ${WINDOW_MB} Mb every ${STEP_MB} Mb; exclusions ${EXCLUDE}"
echo "MultiSuSiE ${TRAIT}: L=${L} rho=${RHO} coverage=${COVERAGE} MAC >= ${MAC_MIN} per stratum; purity flag < ${PURITY_FLAG}; residual variance ${RESID}; survival population size ${SURVIVAL_N}; max_iter ${MAX_ITER}"
SELF="${SCRIPT_DIR}/slurm/submit_multisusie.sh"
SITE=(--parsable --export=ALL --kill-on-invalid-dep=yes)
PART="${SLURM_PARTITION:-${SLURM_JOB_PARTITION:-}}"; ACCT="${SLURM_ACCOUNT:-${SLURM_JOB_ACCOUNT:-}}"
[[ -n "${PART}" ]] && SITE+=(--partition="${PART}")
[[ -n "${ACCT}" ]] && SITE+=(--account="${ACCT}")
if [[ "${DRY_RUN}" == 1 ]]; then
    echo "  [DRY-RUN] Rscript bin/multisusie_inputs.R --trait ${TRAIT} --strata $(list "${PRESENT[@]}") --mac_min ${MAC_MIN} -> ${INPUTS}"
    echo "  [DRY-RUN] the strata counted again from ${INPUTS} (a survival stratum with < ${MAC_MIN} events is left out; < 2 left: not fine-mapped)"
    echo "  [DRY-RUN] python3 bin/multisusie_windows.py --strata <the strata of ${INPUTS}> --meta ${META} -> ${WINDOWS}"
    if [[ "${LOCAL}" == 1 ]]; then
        echo "  [DRY-RUN] MSUS_LOCAL=1: every window, then the merge, in this job"
    else
        printf '  [DRY-RUN] windows: sbatch'; printf ' %q' "${SITE[@]}" --array="1-<windows>%${ARRAY_MAX}" --mem="${MEM}" --time="${TIME}" \
            --cpus-per-task="${CPUS}" "${SELF}" "${TRAIT}" window; printf '\n'
        printf '  [DRY-RUN] merge: sbatch'; printf ' %q' "${SITE[@]}" --dependency=afterok:'<windows>' "${SELF}" "${TRAIT}" merge; printf '\n'
    fi
    exit 0
fi

# The owner's sample exclusions (EXCLUDE_SAMPLES): each table must have been made with this launch's list (as STEP 2b)
EXCL_FILE="$(exclusion_file)"; EXCL_MD5=none
if [[ -n "${EXCL_FILE}" ]]; then
    EXCL_MD5="$(exclusion_ids_md5 "${EXCL_FILE}")" || { echo "ERROR: EXCLUDE_SAMPLES list ${EXCL_FILE} cannot be read" >&2; exit 1; }
fi
for s in "${PRESENT[@]}"; do
    line="$( { zcat "${GWAS_DIR}/${s}.sumstats.gz" || true; } | awk '/^## sample_exclusion=/ {print; exit} !/^##/ {exit}')"
    got=none; [[ "$line" == *"(ids md5 "* ]] && { got="${line#*(ids md5 }"; got="${got%%)*}"; }
    [[ "$got" == "${EXCL_MD5}" ]] || { echo "ERROR: ${GWAS_DIR}/${s}.sumstats.gz was not made with this launch's sample exclusions (its list: ${got}; this launch: ${EXCL_MD5}): rerun its GWAS, or remove the file if the stratum is no longer analysed" >&2; exit 1; }
done

SS_FILES=(); for s in "${PRESENT[@]}"; do SS_FILES+=("${GWAS_DIR}/${s}.sumstats.gz" "${GWAS_DIR}/${s}/null_model.rds"); done
rr_args "trait=${TRAIT} K=${K} strata=$(list "${PRESENT[@]}") meta=${META}" "${SS_FILES[@]}"
mkdir -p "${OUT}/inputs" "${LOG_DIR}"
source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r
Rscript "${SCRIPT_DIR}/bin/multisusie_inputs.R" --trait "${TRAIT}" --strata "$(list "${PRESENT[@]}")" \
    --gwas_dir "${GWAS_DIR}" --out_dir "${OUT}/inputs" --mac_min "${MAC_MIN}"
# The strata are counted again: inputs.R leaves out a survival stratum with fewer than MSUS_MAC_MIN events
awk -F'\t' 'NR == 1 {for (k = 1; k <= NF; k++) if ($k == "STRATUM") f = 1; exit} END {exit !f}' "${INPUTS}" \
    || { echo "ERROR: ${INPUTS} has no STRATUM column" >&2; exit 1; }
KEPT="$(awk -F'\t' 'NR == 1 {for (k = 1; k <= NF; k++) if ($k == "STRATUM") c = k; next} {print $c}' "${INPUTS}" | paste -sd, -)"
K2="$(awk 'END {print NR - 1}' "${INPUTS}")"
if (( K2 < 2 )); then
    echo "MultiSuSiE ${TRAIT}: not fine-mapped: ${K2} stratum(s) left after the events floor (MSUS_MAC_MIN=${MAC_MIN}; ${OUT}/inputs/excluded.tsv): multi-ancestry fine-mapping needs two or more"
    exit 0
fi
(( K2 < K )) && echo "MultiSuSiE ${TRAIT}: strata fine-mapped: ${KEPT} (left out: see ${OUT}/inputs/excluded.tsv)"
source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-py
python3 "${SCRIPT_DIR}/bin/multisusie_windows.py" --trait "${TRAIT}" --strata "${KEPT}" \
    --gwas_dir "${GWAS_DIR}" --meta "${META}" --hit_p "${HIT_P}" --maf "${MAF}" --window_mb "${WINDOW_MB}" \
    --step_mb "${STEP_MB}" --exclude "${EXCLUDE}" --out_dir "${OUT}"
qc_gate_or_exit "${QC_REQUIRE_MULTISUSIE_PLAN}" "the MultiSuSiE windows of ${TRAIT}"
N="$(n_windows)"
echo "MultiSuSiE ${TRAIT}: ${N} window(s)"
if (( N == 0 )) || [[ "${LOCAL}" == 1 ]]; then
    for (( i = 1; i <= N; i++ )); do
        MSUS_WINDOW_INDEX="$i" bash "${SELF}" "${TRAIT}" window
    done
    bash "${SELF}" "${TRAIT}" merge
    exit 0
fi
AJ="$(sbatch "${SITE[@]}" --array="1-${N}%${ARRAY_MAX}" --job-name="msus_${TRAIT}" --mem="${MEM}" --time="${TIME}" \
      --cpus-per-task="${CPUS}" --output="${LOG_DIR}/multisusie_${TRAIT}_%A_%a.out" "${SELF}" "${TRAIT}" window)"
AJ="${AJ%%;*}"
MJ="$(sbatch "${SITE[@]}" --dependency=afterok:"${AJ}" --job-name="msus_merge_${TRAIT}" --mem=8G --time=1:00:00 \
      --cpus-per-task=1 --output="${LOG_DIR}/multisusie_merge_${TRAIT}_%j.out" "${SELF}" "${TRAIT}" merge)"
MJ="${MJ%%;*}"
rr_note_job "${GWAS_RUN_DIR}" "MultiSuSiE windows ${TRAIT}" "${AJ}"
rr_note_job "${GWAS_RUN_DIR}" "MultiSuSiE merge ${TRAIT}" "${MJ}"
echo "MultiSuSiE ${TRAIT}: windows array ${AJ} (${N} task(s), ${ARRAY_MAX} at a time), merge ${MJ} (afterok)"
