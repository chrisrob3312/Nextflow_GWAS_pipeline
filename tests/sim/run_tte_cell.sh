#!/bin/bash
# ============================================================================
# run_tte_cell.sh: run ONE cell of the time-to-event simulation grid (one SLURM array task, or one local worker)
# ============================================================================
# Started by slurm/submit_tte_sims.sh, always from the run's code snapshot (<run dir>/code/tests/sim/), never from
# the git checkout, so a git pull during the run cannot change the files under a running job.
#   bash run_tte_cell.sh <rows file> [<task number>]
# <rows file>: one manifest row number per line (the rows this array runs); the task number (1-based line of the
# rows file) is SLURM_ARRAY_TASK_ID inside an array, or the second argument. The manifest is <run dir>/cells.tsv.
# Settings come from the environment the submitter exports: TTE_OUT (the run dir), TTE_MODE (full, quick or smoke),
# TTE_SEED, TTE_ACTIVATE (1 = activate the gwas-r conda env first; the cluster jobs).
# A cell whose output already exists is not run again (so a resubmission only runs what is missing). sim_tte_grid.R
# writes its output under a temporary name and renames it when complete, so an output that exists is whole.
# ============================================================================
set -euo pipefail
ROWS_FILE="${1:?rows file required}"
TASK="${2:-${SLURM_ARRAY_TASK_ID:-}}"
[[ -n "${TASK}" ]] || { echo "ERROR: no task number (SLURM_ARRAY_TASK_ID unset and no second argument)" >&2; exit 2; }
: "${TTE_OUT:?TTE_OUT (the run directory) must be exported by slurm/submit_tte_sims.sh}"
CODE="${TTE_OUT}/code"
MANIFEST="${TTE_OUT}/cells.tsv"
[[ -s "${ROWS_FILE}" ]] || { echo "ERROR: ${ROWS_FILE} is missing or empty" >&2; exit 1; }
[[ -s "${MANIFEST}" ]] || { echo "ERROR: ${MANIFEST} is missing or empty" >&2; exit 1; }

# 1. Which manifest row is this task, and which family / cell is that row
ROW="$(sed -n "${TASK}p" "${ROWS_FILE}")"
[[ "${ROW}" =~ ^[0-9]+$ ]] || { echo "ERROR: line ${TASK} of ${ROWS_FILE} is '${ROW}', not a row number" >&2; exit 1; }
LINE="$(awk -v r="${ROW}" 'NR == r + 1' "${MANIFEST}")"      # +1: the manifest's header line
[[ -n "${LINE}" ]] || { echo "ERROR: ${MANIFEST} has no row ${ROW}" >&2; exit 1; }
FAMILY="$(cut -f1 <<< "${LINE}")"; CELL="$(cut -f2 <<< "${LINE}")"
OUTFILE="${TTE_OUT}/cells/${FAMILY}/$(printf '%s_%04d.rds' "${FAMILY}" "${CELL}")"
echo "task ${TASK} -> manifest row ${ROW}: family ${FAMILY}, cell ${CELL} ($(date '+%F %T'), host $(hostname))"
if [[ -s "${OUTFILE}" ]]; then echo "already done: ${OUTFILE}"; exit 0; fi

# 2. The R environment (cluster jobs): the gwas-r conda env, from the snapshot's own copy of bin/activate_env.sh
# One BLAS/OpenMP thread: the job has one core, and OpenBLAS fails to start under a small memory cap.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ "${TTE_ACTIVATE:-0}" == 1 ]]; then
    # shellcheck disable=SC1091
    source "${CODE}/bin/activate_env.sh" gwas-r
fi

# BLAS / OpenMP: one thread per R process (this task has one core), as bin/slurm_utils.sh single_threaded_math_libs
# does for the house jobs; set after the activation so nothing the env sets can override it
for v in OMP_NUM_THREADS OPENMP_NUM_THREADS MKL_NUM_THREADS OPENBLAS_NUM_THREADS GOTO_NUM_THREADS \
         BLIS_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS; do
    export "${v}=1"
done

# 3. The cell
ARGS=(--family "${FAMILY}" --cell-id "${CELL}" --out "${TTE_OUT}" --seed "${TTE_SEED:-20261210}")
case "${TTE_MODE:-full}" in
    full) ;;
    quick) ARGS+=(--quick) ;;
    smoke) ARGS+=(--smoke) ;;
    *) echo "ERROR: TTE_MODE=${TTE_MODE}: full, quick or smoke" >&2; exit 2 ;;
esac
echo "Rscript ${CODE}/tests/sim/sim_tte_grid.R ${ARGS[*]}"
Rscript "${CODE}/tests/sim/sim_tte_grid.R" "${ARGS[@]}"
[[ -s "${OUTFILE}" ]] || { echo "ERROR: the cell finished but ${OUTFILE} is missing" >&2; exit 1; }
echo "finished $(date '+%F %T')"
