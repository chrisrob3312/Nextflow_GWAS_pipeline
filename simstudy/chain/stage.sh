#!/bin/bash
# ============================================================================
# stage.sh: run ONE task of ONE stage of the simulation study (a Slurm job, a Slurm array task, or a local worker)
# ============================================================================
#   bash stage.sh <stage> <run_dir> <task>
#   bash stage.sh <stage> <run_dir> @<rows file>     the task number is line $SLURM_ARRAY_TASK_ID of the rows file
# <stage>: smoke | simulate | analyse | meta | summarise | report | collect.  <task>: the row of <run_dir>/tasks/<stage>.tsv.
# Started by chain/submit.sh, always from the run's code snapshot (<run_dir>/code), never from the git checkout.
# The same script serves both backends: Slurm submits it with sbatch, the local backend runs it through xargs.
#
# What it does
#   1. finds the task (cell, block, method group) in tasks/<stage>.tsv;
#   2. puts R on PATH: with SS_ACTIVATE=1 (the Slurm jobs) the env of chain/resources.tsv through
#      <run_dir>/code/bin/activate_env.sh, and the comparator programs' env on PATH for the comparator groups;
#   3. pins BLAS / OpenMP threads to the cores of the task: SS_THREADS when set (submit.sh's local workers, also the
#      ones the smoke job starts inside its Slurm allocation), else SLURM_CPUS_PER_TASK, else 1;
#   4. asks chain/run_record.R whether the task is already done (then exits 0 at once) and records the start;
#   5. runs the stage's program (the entry points of simstudy/INTERFACES.md section 6) under /usr/bin/time -v
#      where that exists (else chain/rusage.py, else untimed), stdout and stderr to the job's log;
#   6. records wall time, CPU time, peak memory and the exit status in record/tasks/<stage>/<task_key>.tsv, and writes
#      the done marker for the stages whose program does not write its own.
# Exit status: 0 done (or already done), otherwise the program's status. A non-zero status is what Slurm's
# afterok / aftercorr dependencies read.
# Environment: SS_ACTIVATE (1 = activate conda envs), SS_LOG_TO_FILES (1 = logs/<stage>/<task_key>.out / .err), SS_THREADS, SS_WORKERS (smoke: local workers of the tiny run),
# SS_ENV_<GROUP> (another env name for a method group), SS_TOOL_<NAME> (a comparator program's path; lib/util.R).
# ============================================================================
set -euo pipefail
if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then sed -n '2,25p' "${BASH_SOURCE[0]}"; exit 0; fi
STAGE="${1:?stage required (see --help)}"
RUN="${2:?run directory required (see --help)}"
TASK_ARG="${3:?task number or @rows-file required (see --help)}"
[[ $# -eq 3 ]] || { echo "ERROR: stage.sh takes exactly three arguments (see --help)" >&2; exit 2; }
case "${STAGE}" in smoke|simulate|analyse|meta|summarise|report|collect) ;; *) echo "ERROR: unknown stage '${STAGE}' (see --help)" >&2; exit 2 ;; esac
[[ -d "${RUN}" && -s "${RUN}/config.tsv" ]] || { echo "ERROR: ${RUN} is not a run directory (no config.tsv)" >&2; exit 1; }
RUN="$(cd "${RUN}" && pwd)"
CODE="${RUN}/code"; SS="${CODE}/simstudy"; CHAIN="${SS}/chain"
[[ -s "${CHAIN}/run_record.R" ]] || { echo "ERROR: ${RUN} has no code snapshot (code/simstudy/chain/run_record.R)" >&2; exit 1; }
TASKS="${RUN}/tasks/${STAGE}.tsv"
[[ -s "${TASKS}" ]] || { echo "ERROR: ${TASKS} is missing or empty" >&2; exit 1; }

# 1. the task
if [[ "${TASK_ARG}" == @* ]]; then
    ROWS_FILE="${TASK_ARG#@}"
    [[ -s "${ROWS_FILE}" ]] || { echo "ERROR: rows file ${ROWS_FILE} is missing or empty" >&2; exit 1; }
    : "${SLURM_ARRAY_TASK_ID:?stage.sh @rows-file needs SLURM_ARRAY_TASK_ID (it is for Slurm array tasks)}"
    TASK="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${ROWS_FILE}")"
    [[ "${TASK}" =~ ^[0-9]+$ ]] || { echo "ERROR: line ${SLURM_ARRAY_TASK_ID} of ${ROWS_FILE} is '${TASK}', not a task number" >&2; exit 1; }
else
    TASK="${TASK_ARG}"
    [[ "${TASK}" =~ ^[0-9]+$ ]] || { echo "ERROR: task '${TASK}' is not a number" >&2; exit 2; }
fi
# columns by name (the header line), so a new column never shifts a field
field() { awk -F'\t' -v t="${TASK}" -v c="$1" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == c) k = i; if (!k) exit 3; next } $1 == t { print $k; found = 1; exit } END { if (!found) exit 4 }' "${TASKS}"; }
TASK_KEY="$(field task_key)" || { echo "ERROR: ${TASKS} has no task ${TASK} (or no task_key column)" >&2; exit 1; }
CELL="$(field cell_id)"; BLOCK="$(field block)"; GROUP="$(field method_group)"
cfg() { awk -F'\t' -v k="$1" '$1 == k { print $2; found = 1; exit } END { if (!found) exit 3 }' "${RUN}/config.tsv"; }
LOGDIR="${RUN}/logs/${STAGE}"; mkdir -p "${LOGDIR}" "${RUN}/record/tasks/${STAGE}"
# one log pair per task, named by the task (both backends): logs/<stage>/<task_key>.out / .err, appended on a rerun
if [[ "${SS_LOG_TO_FILES:-0}" == 1 ]]; then
    echo "log: ${LOGDIR}/${TASK_KEY}.out / .err"
    exec >> "${LOGDIR}/${TASK_KEY}.out" 2>> "${LOGDIR}/${TASK_KEY}.err"
    echo "===== $(date '+%F %T') =====" >&2
fi
echo "stage ${STAGE}, task ${TASK} = ${TASK_KEY} ($(date '+%F %T'), host $(hostname), job ${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-none}} array task ${SLURM_ARRAY_TASK_ID:-none})"

# 2. the environment. chain/resources.tsv: env = first of a|b that exists under GWAS_ENVS_DIR; path_envs = envs whose
#    bin/ is appended to PATH (the comparator programs: they have no R of their own).
RES_KEY="${GROUP}"; [[ "${GROUP}" == NA || -z "${GROUP}" ]] && RES_KEY=""
res_field() { awk -F'\t' -v s="${STAGE}" -v g="${RES_KEY}" -v c="$1" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == c) k = i; next } $1 == s && ($2 == g || (g == "" && $2 == "NA")) { print $k; exit }' "${CHAIN}/resources.tsv"; }
ENV_USED="PATH"
if [[ "${SS_ACTIVATE:-0}" == 1 ]]; then
    : "${GWAS_ENVS_DIR:?SS_ACTIVATE=1 needs GWAS_ENVS_DIR (set in ~/gwas_site.sh)}"
    WANT="$(res_field env)"
    OVR="SS_ENV_$(tr '[:lower:]' '[:upper:]' <<< "${RES_KEY:-${STAGE}}")"
    [[ -n "${!OVR:-}" ]] && WANT="${!OVR}"
    ENV_USED=""
    IFS='|' read -r -a CANDS <<< "${WANT}"
    for e in "${CANDS[@]}"; do
        if [[ -d "${GWAS_ENVS_DIR%/}/${e}" ]]; then ENV_USED="${e}"; break; fi
        echo "note: env ${e} is not under ${GWAS_ENVS_DIR}; trying the next of '${WANT}'"
    done
    [[ -n "${ENV_USED}" ]] || { echo "ERROR: none of the envs '${WANT}' exists under ${GWAS_ENVS_DIR} (stage ${STAGE} ${RES_KEY})" >&2; exit 1; }
    if awk -F'\t' -v e="${ENV_USED}" 'NR > 1 && $1 == e { found = 1 } END { exit !found }' "${CODE}/envs.tsv"; then
        # shellcheck disable=SC1091
        source "${CODE}/bin/activate_env.sh" "${ENV_USED}"
    else
        # an env the repository's envs.tsv does not list (the comparators' R env): conda activate by prefix
        if ! declare -F conda > /dev/null 2>&1; then
            if ! command -v conda > /dev/null 2>&1 && [[ -n "${GWAS_CONDA_MODULE:-}" ]] && command -v module > /dev/null 2>&1; then module load "${GWAS_CONDA_MODULE}"; fi
            command -v conda > /dev/null 2>&1 || { echo "ERROR: conda is not on PATH (env ${ENV_USED}); set GWAS_CONDA_MODULE in ~/gwas_site.sh" >&2; exit 1; }
            set +eu; eval "$(conda shell.bash hook)"; set -eu
        fi
        set +eu; conda activate "${GWAS_ENVS_DIR%/}/${ENV_USED}"; ACT_RC=$?; set -eu
        [[ "${ACT_RC}" == 0 ]] || { echo "ERROR: conda activate ${GWAS_ENVS_DIR%/}/${ENV_USED} failed" >&2; exit 1; }
        echo "activated ${ENV_USED} (not in envs.tsv: by prefix)"
    fi
    IFS='|' read -r -a EXTRA <<< "$(res_field path_envs)"
    for e in "${EXTRA[@]}"; do
        [[ -n "${e}" ]] || continue
        if [[ -d "${GWAS_ENVS_DIR%/}/${e}/bin" ]]; then PATH="${PATH}:${GWAS_ENVS_DIR%/}/${e}/bin"; ENV_USED="${ENV_USED}+${e}"
        else echo "note: env ${e} (comparator programs) is not under ${GWAS_ENVS_DIR}: the programs it would bring are recorded as not_installed unless they are on PATH or set through SS_TOOL_<NAME>"; fi
    done
    export PATH
fi
command -v Rscript > /dev/null 2>&1 || { echo "ERROR: no Rscript on PATH (stage ${STAGE}; SS_ACTIVATE=${SS_ACTIVATE:-0})" >&2; exit 1; }
export SS_ENV_USED="${ENV_USED}"

# 3. threads: the cores this task was given, and BLAS / OpenMP pinned to them (set after the activation, so nothing an
#    env sets can override it). One core unless the stage's row of chain/resources.tsv says otherwise.
# SS_THREADS first: a local worker started inside a Slurm job (the smoke job's tiny run) inherits that job's
# SLURM_CPUS_PER_TASK, and must not take every core of the allocation for itself. submit.sh unsets SS_THREADS before
# it calls sbatch, so a Slurm task reads its own SLURM_CPUS_PER_TASK.
THREADS="${SS_THREADS:-${SLURM_CPUS_PER_TASK:-1}}"
[[ "${THREADS}" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: threads '${THREADS}' is not a whole number >= 1" >&2; exit 2; }
BLAS_THREADS="${THREADS}"; [[ "${STAGE}" == smoke ]] && BLAS_THREADS=1      # the smoke job spends its cores on local workers
for v in OMP_NUM_THREADS OPENMP_NUM_THREADS MKL_NUM_THREADS OPENBLAS_NUM_THREADS GOTO_NUM_THREADS BLIS_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS; do
    export "${v}=${BLAS_THREADS}"
done
export SS_THREADS="${THREADS}" SS_STAGE_PID="$$"
echo "threads: ${THREADS} (BLAS / OpenMP ${BLAS_THREADS}); env: ${ENV_USED}; R: $(command -v Rscript)"

# 4. already done? (exit 3 from run_record.R = done)
RC=0
Rscript "${CHAIN}/run_record.R" --action begin --run_dir "${RUN}" --stage "${STAGE}" --task "${TASK}" --env "${ENV_USED}" || RC=$?
if [[ "${RC}" == 3 ]]; then exit 0; fi
[[ "${RC}" == 0 ]] || { echo "ERROR: run_record.R --action begin failed (exit ${RC})" >&2; exit "${RC}"; }

# 5. the program(s) of the stage, as one list of commands run in order (the first failure stops the list)
STEPS="${RUN}/record/tasks/${STAGE}/${TASK_KEY}.steps.sh"
{
    echo "set -euo pipefail"
    case "${STAGE}" in
        smoke)
            printf 'bash %q %q %q\n' "${CHAIN}/smoke_tests.sh" "${SS}" "${RUN}/record"
            printf 'Rscript %q --action software --run_dir %q --tag smoke\n' "${CHAIN}/run_record.R" "${RUN}"
            if [[ "$(cfg smoke_tiny)" == yes ]]; then
                printf 'rm -rf %q\n' "${RUN}/smoke_tiny"
                printf 'SS_ACTIVATE=0 bash %q --preset tiny --backend local --stages simulate,analyse,meta,summarise,report,collect --workers %q --out %q\n' "${CHAIN}/submit.sh" "${SS_WORKERS:-${THREADS}}" "${RUN}/smoke_tiny"
                printf 'Rscript %q --run_dir %q --shallow\n' "${SS}/tests/contract_test.R" "${RUN}/smoke_tiny"
            fi
            printf 'printf "key\\tvalue\\nsmoke\\tpassed\\nfinished\\t%%s\\n" "$(date "+%%F %%T")" > %q\n' "${RUN}/record/smoke.tsv"
            ;;
        simulate)
            printf 'Rscript %q --grid %q --cell_id %q --block %q --out_dir %q\n' "${SS}/sim/simulate_block.R" "${RUN}/grid.tsv" "${CELL}" "${BLOCK}" "${RUN}/data/${CELL}/$(printf 'b%03d' "${BLOCK}")"
            ;;
        analyse)
            printf 'Rscript %q --run_dir %q --cell_id %q --block %q --method_group %q\n' "${CHAIN}/run_analyse.R" "${RUN}" "${CELL}" "${BLOCK}" "${GROUP}"
            ;;
        meta)
            printf 'Rscript %q --run_dir %q --cell_id %q --block %q\n' "${CHAIN}/run_meta.R" "${RUN}" "${CELL}" "${BLOCK}"
            ;;
        summarise)
            printf 'Rscript %q --run_dir %q\n' "${SS}/report/summarise.R" "${RUN}"
            ;;
        report)
            printf 'Rscript %q --run_dir %q\n' "${SS}/report/plots.R" "${RUN}"
            printf 'Rscript %q --run_dir %q\n' "${SS}/report/report.R" "${RUN}"
            ;;
        collect)
            LIVE_ARG=""
            if [[ "$(cfg backend)" == slurm ]] && command -v squeue > /dev/null 2>&1 && [[ -s "${RUN}/record/JOBS" ]]; then
                # the run's jobs still in the queue, this job itself left out; squeue failing is said, not hidden
                if Q="$(squeue -h -u "${USER:-$(id -un)}" -o '%F')"; then
                    LIVE="$(awk -F'\t' -v me="${SLURM_JOB_ID:-}" 'NR == FNR { if ($1 != "" && $1 != me) live[$1] = 1; next } ($2 in live) { print $2 }' <(printf '%s\n' "${Q}") "${RUN}/record/JOBS" | sort -u | paste -sd, -)"
                    LIVE_ARG="--live_jobs ${LIVE:-none}"
                else
                    echo "echo 'WARNING: squeue failed; task states come from the task records alone' >&2"
                fi
            fi
            printf 'Rscript %q --action collect --run_dir %q %s\n' "${CHAIN}/run_record.R" "${RUN}" "${LIVE_ARG}"
            ;;
    esac
} > "${STEPS}"
echo "--- commands:"; sed 's/^/    /' "${STEPS}"; echo "---"
TIME_FILE="${RUN}/record/tasks/${STAGE}/${TASK_KEY}.time"; rm -f "${TIME_FILE}"
STARTED="$(date +%s)"
RC=0
if [[ -x /usr/bin/time ]] && /usr/bin/time -v true > /dev/null 2>&1; then
    /usr/bin/time -v -o "${TIME_FILE}" bash "${STEPS}" || RC=$?
elif command -v python3 > /dev/null 2>&1; then
    python3 "${CHAIN}/rusage.py" "${TIME_FILE}" bash "${STEPS}" || RC=$?
else
    echo "note: neither /usr/bin/time nor python3 here: peak memory of this task is not recorded"
    bash "${STEPS}" || RC=$?
fi

# 6. the record and the done marker
FRC=0
Rscript "${CHAIN}/run_record.R" --action finish --run_dir "${RUN}" --stage "${STAGE}" --task "${TASK}" --exit "${RC}" --started "${STARTED}" --time_file "${TIME_FILE}" --env "${ENV_USED}" || FRC=$?
rm -f "${TIME_FILE}"
if [[ "${RC}" != 0 ]]; then echo "FAILED: stage ${STAGE} task ${TASK_KEY}: exit ${RC} after $(( $(date +%s) - STARTED )) s" >&2; exit "${RC}"; fi
if [[ "${FRC}" != 0 ]]; then echo "FAILED: stage ${STAGE} task ${TASK_KEY}: the program exited 0 but its outputs are not complete (see above)" >&2; exit "${FRC}"; fi
echo "finished ${STAGE} ${TASK_KEY} in $(( $(date +%s) - STARTED )) s ($(date '+%F %T'))"
