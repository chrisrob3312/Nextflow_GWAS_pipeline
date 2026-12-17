#!/bin/bash
# ============================================================================
# status.sh: where a simulation-study run stands
# ============================================================================
#   bash simstudy/chain/status.sh <run_dir>
# Prints, per stage, the tasks done / running / failed / pending and the estimated CPU-hours left (the estimates of
# tasks/<stage>.tsv: measured when the run was planned with --timing, otherwise the defaults of chain/resources.tsv).
# On a Slurm run with squeue on PATH, "running" means the task's job is still in the queue; a task whose job is gone
# without a done marker counts as failed. Reads only; changes nothing. Uses the run's own code snapshot.
# ============================================================================
set -euo pipefail
if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then sed -n '2,9p' "${BASH_SOURCE[0]}"; exit 0; fi
RUN="${1:?run directory required (see --help)}"
[[ $# -eq 1 ]] || { echo "ERROR: status.sh takes one argument, the run directory" >&2; exit 2; }
[[ -s "${RUN}/config.tsv" && -s "${RUN}/code/simstudy/chain/run_record.R" ]] || { echo "ERROR: ${RUN} is not a run directory (no config.tsv or no code snapshot)" >&2; exit 1; }
RUN="$(cd "${RUN}" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
command -v Rscript > /dev/null 2>&1 || { echo "ERROR: no Rscript on PATH (activate the R env first: source <repo>/bin/activate_env.sh gwas-r)" >&2; exit 1; }
ARGS=(--action status --run_dir "${RUN}")
BACKEND="$(awk -F'\t' '$1 == "backend" {print $2}' "${RUN}/config.tsv")"
if [[ "${BACKEND}" == slurm && -s "${RUN}/record/JOBS" ]] && command -v squeue > /dev/null 2>&1; then
    Q="$(squeue -h -u "${USER:-$(id -un)}" -o '%F')" || { echo "ERROR: squeue failed (its message is above)" >&2; exit 1; }
    LIVE="$(awk -F'\t' 'NR == FNR { if ($1 != "") live[$1] = 1; next } ($2 in live) { print $2 }' <(printf '%s\n' "${Q}") "${RUN}/record/JOBS" | sort -u | paste -sd, -)"
    ARGS+=(--live_jobs "${LIVE:-none}")
    echo "Jobs of this run still in the queue: ${LIVE:-none}"
fi
Rscript "${RUN}/code/simstudy/chain/run_record.R" "${ARGS[@]}"
if [[ -s "${RUN}/record/failures.tsv" ]]; then echo "Last failure table (written by the collect job): ${RUN}/record/failures.tsv ($(( $(wc -l < "${RUN}/record/failures.tsv") - 1 )) task(s) not done at that time)"; fi
