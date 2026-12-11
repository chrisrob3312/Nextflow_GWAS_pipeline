#!/bin/bash
# ============================================================================
# submit_tte_sims.sh: the time-to-event Tractor simulations (docs/methods/TTE_SIMULATIONS.md) on SLURM
# ============================================================================
# Run it with bash from a login node (it calls sbatch itself; do not sbatch this file):
#   bash slurm/submit_tte_sims.sh --quick            reduced grid, reps / 10: ends in under ~30 min on the cluster
#   bash slurm/submit_tte_sims.sh                    the full grid (families A-F)
# Options
#   --quick | --full        the grid (default full); --smoke: the quick grid with 3 replicates (tests/test_tte_sims.sh)
#   --families A,C,E        a subset of the families A B C D E F (default all)
#   --dry-run               print what would be copied and every sbatch line; create and submit nothing
#   --local N               no SLURM: run the cells here with N parallel workers (xargs -P), then the summary
#   --out DIR               the run directory (default "$GWAS_SCRATCH/tte_sims_<YYYYMMDD>_<mode>")
#   --resume                reuse an existing run directory: submit only the cells with no output yet, then the summary
#                           (refused while a job of that run is still queued or running: it would run its cells twice)
#   --max-tasks N           submit at most N array tasks now (plus the summary job); the rest wait for a later --resume.
#                           For a site whose per-user submit limit is smaller than the grid (step 4 checks the limit)
#   --mail-user ADDRESS     where Slurm mails the summary job's END / FAIL (default MAIL_USER, else Slurm's default:
#                           the account that submits)
# Environment: THROTTLE (array tasks running at once, per family array; default 50), SEED (default 20261210).
#
# What it does, in order
#   1. sources ~/gwas_site.sh and stops, naming it, if a variable it needs is missing (SLURM_PARTITION,
#      SLURM_ACCOUNT, GWAS_SCRATCH, GWAS_ENVS_DIR, GWAS_CONDA_MODULE; --local needs only GWAS_SCRATCH or --out);
#   2. copies tests/sim, bin, envs.tsv and envs/ into <run dir>/code and runs ONLY from that copy: a git pull
#      while jobs run once replaced files under a running job (10 Dec: "Stale file handle");
#   3. writes the manifest <run dir>/cells.tsv (one row per grid cell, from sim_tte_grid.R --list-cells);
#   4. checks the site's per-user submit limit (sacctmgr: the association's MaxSubmitJobs and its QOS's MaxSubmitPU;
#      every array task counts as one job) against what this run would queue, and STOPS before submitting anything
#      if it does not fit;
#   5. one SLURM array per family (one cell per task, 1 core, --time from the family's measured cost, %THROTTLE),
#      split into several arrays if a family has more cells than the site's MaxArraySize allows. Every job id is
#      appended to <run dir>/JOBS. If sbatch refuses one, it stops there and prints what is already queued and the
#      scancel line (no summary job is submitted then);
#   6. a summary job with --dependency=afterany on every array (it runs even if some cells failed and lists them),
#      --mail-type=END,FAIL (the repo's convention: slurm/make_synthetic_clinical.sbatch);
#   7. prints the job ids, the run directory, the expected wall time, and where SUMMARY.md and sendback_tte.tgz
#      will be.
# ============================================================================
set -Eeuo pipefail
# Any command that fails stops this script (set -e). Name it, so a stop is never silent: on 11 Dec two real submissions
# on mab ended after the activate_env line with nothing printed and nothing submitted.
trap 'rc=$?; echo "STOP: submit_tte_sims.sh line ${LINENO}: \"${BASH_COMMAND}\" exited ${rc}; nothing after it ran (run directory: ${OUT:-not set yet})" >&2' ERR

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MODE=full; FAMILIES="A,B,C,D,E,F"; DRY_RUN=0; LOCAL=0; OUT=""; RESUME=0; MAX_TASKS=0
USER_NAME="${USER:-$(id -un)}"
STAMP="$(date +%Y%m%d_%H%M%S)_$$"     # names this submission's rows files, so a later --resume never overwrites them
MAIL_TO="${MAIL_USER:-}"
THROTTLE="${THROTTLE:-50}"; SEED="${SEED:-20261210}"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --quick) MODE=quick ;;
        --smoke) MODE=smoke ;;
        --full) MODE=full ;;
        --families) FAMILIES="${2:?--families needs a value, e.g. A,C}"; shift ;;
        --dry-run) DRY_RUN=1 ;;
        --local) LOCAL="${2:?--local needs the number of workers}"; shift ;;
        --out) OUT="${2:?--out needs a directory}"; shift ;;
        --resume) RESUME=1 ;;
        --max-tasks) MAX_TASKS="${2:?--max-tasks needs a number}"; shift ;;
        --mail-user) MAIL_TO="${2:?--mail-user needs an address}"; shift ;;
        -h|--help) sed -n '2,33p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "ERROR: unknown option '$1' (see --help)" >&2; exit 2 ;;
    esac
    shift
done
[[ "${LOCAL}" =~ ^[0-9]+$ ]] || { echo "ERROR: --local takes a number of workers, got '${LOCAL}'" >&2; exit 2; }
[[ "${MAX_TASKS}" =~ ^[0-9]+$ ]] || { echo "ERROR: --max-tasks takes a whole number, got '${MAX_TASKS}'" >&2; exit 2; }
[[ "${THROTTLE}" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: THROTTLE=${THROTTLE}: a whole number >= 1" >&2; exit 2; }
for f in ${FAMILIES//,/ }; do
    [[ "$f" =~ ^[A-F]$ ]] || { echo "ERROR: --families: '${f}' is not one of A B C D E F" >&2; exit 2; }
done

# BLAS / OpenMP: one thread per R process, as bin/slurm_utils.sh (single_threaded_math_libs) does for the house jobs.
# The manifest step below runs the gwas-r Rscript (conda R with OpenBLAS) on the login node, where a program gets about
# 1 GB and OpenBLAS can fail at start-up with its default thread pool ("OpenBLAS error: Memory allocation still failed
# after 10 retries", mab, 11 Dec); --local runs N R processes at once, which
# multi-threaded BLAS would oversubscribe (slowing them and inflating the measured timings). Exported, so every Rscript
# below, every --local worker and every SLURM job (--export=ALL) inherits it; the job scripts set it again themselves.
for v in OMP_NUM_THREADS OPENMP_NUM_THREADS MKL_NUM_THREADS OPENBLAS_NUM_THREADS GOTO_NUM_THREADS \
         BLIS_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS; do
    export "${v}=1"
done

# ---------------------------------------------------------------------------
# 1. Site settings
# ---------------------------------------------------------------------------
SITE="${HOME}/gwas_site.sh"
if [[ -f "${SITE}" ]]; then
    # shellcheck disable=SC1090
    source "${SITE}"
elif [[ "${LOCAL}" == 0 ]]; then
    echo "STOP: ${SITE} is missing. It sets SLURM_PARTITION, SLURM_ACCOUNT, GWAS_SCRATCH, GWAS_ENVS_DIR, GWAS_CONDA_MODULE (runbook, GWAS part, G1)." >&2
    exit 1
fi
need=()
if [[ "${LOCAL}" == 0 ]]; then
    for v in SLURM_PARTITION SLURM_ACCOUNT GWAS_SCRATCH GWAS_ENVS_DIR; do [[ -n "${!v:-}" ]] || need+=("$v"); done
    # GWAS_CONDA_MODULE may be empty (conda already on PATH), but the line must be there
    [[ -n "${GWAS_CONDA_MODULE+set}" ]] || need+=(GWAS_CONDA_MODULE)
fi
[[ -n "${OUT}" || -n "${GWAS_SCRATCH:-}" ]] || need+=(GWAS_SCRATCH)
if [[ ${#need[@]} -gt 0 ]]; then
    echo "STOP: not set: ${need[*]}. Add the line(s) 'export NAME=value' to ${SITE}, then run this again." >&2
    exit 1
fi
[[ -n "${OUT}" ]] || OUT="${GWAS_SCRATCH}/tte_sims_$(date +%Y%m%d)_${MODE}"
case "${OUT}" in /*) ;; *) OUT="$(pwd)/${OUT}" ;; esac
CODE="${OUT}/code"
grid_flag() { case "${MODE}" in quick) echo --quick ;; smoke) echo --smoke ;; *) echo --full-grid ;; esac; }

# R for the manifest (here, on the login node: a few seconds, little memory; one BLAS thread, set at the top): the
# pinned gwas-r env when it is installed, as every job uses; otherwise an Rscript already on PATH (a laptop, the tests).
# Activating swaps PATH, so a newer git from the caller's env can be gone afterwards and the system git used instead;
# mab's is older than 1.8.5 and has no `git -C` (11 Dec: code/VERSION held "Unknown option: -C"), so the git calls
# below run as `cd <repo> && git ...`, which every git understands.
if [[ -n "${GWAS_ENVS_DIR:-}" && -d "${GWAS_ENVS_DIR}/gwas-r" ]]; then
    # shellcheck disable=SC1091
    source "${REPO}/bin/activate_env.sh" gwas-r
elif ! command -v Rscript > /dev/null 2>&1; then
    echo "STOP: no gwas-r env under GWAS_ENVS_DIR (${GWAS_ENVS_DIR:-not set}) and no Rscript on PATH" >&2
    exit 1
fi

# rows of the manifest per family (1-based data rows); with --resume only those without output (written whole: the
# cells write to a temporary name and rename it, so a file that exists is complete)
rows_of() {
    local i=0 fam cell rest
    while IFS=$'\t' read -r fam cell rest; do
        i=$(( i + 1 ))
        [[ "${fam}" == "$1" ]] || continue
        if [[ "${RESUME}" == 1 && -s "${OUT}/cells/${fam}/$(printf '%s_%04d.rds' "${fam}" "${cell}")" ]]; then continue; fi
        echo "${i}"
    done < <(tail -n +2 <<< "${MANIFEST_TEXT}")
}
# a family's cost: its largest and its total estimated seconds (column 4, est_sec)
fam_cost() { awk -F'\t' -v f="$1" 'NR > 1 && $1 == f { s += $4; if ($4 > m) m = $4 } END { printf "%d %d\n", m, s }' <<< "${MANIFEST_TEXT}"; }
# the expected wall time of one array: its tasks start in array order, at most CONC at once, each in the slot that
# frees first (Slurm's throttle, without queue time). Arguments: CONC, then the manifest rows of the array's tasks.
array_wall() {
    local conc="$1"; shift
    printf '%s\n' "$@" | awk -F'\t' -v c="${conc}" '
        NR == FNR { want[++k] = $1; next }              # the rows to run, in array order (standard input)
        FNR > 1   { est[FNR - 1] = $4 }                 # manifest data row number -> est_sec
        END {
            for (i = 1; i <= c; i++) slot[i] = 0
            for (j = 1; j <= k; j++) { m = 1; for (i = 2; i <= c; i++) if (slot[i] < slot[m]) m = i; slot[m] += est[want[j]] }
            w = 0; for (i = 1; i <= c; i++) if (slot[i] > w) w = slot[i]
            printf "%d\n", w
        }' - <(printf '%s\n' "${MANIFEST_TEXT}")
}
hms() { printf '%d:%02d:00' $(( $1 / 3600 )) $(( ($1 % 3600) / 60 )); }

# 4. What this run would queue, against the site's per-user submit limit (check_submit_limit, called in step 2-3 before
# anything is created or submitted). Every array task counts as one job, and so do the user's jobs already in the queue.
# Nothing is submitted when the run does not fit: a refusal half-way would leave some families queued and no summary job.
# submit_limits: prints every per-user submit limit sacctmgr reports for this account (the association's MaxSubmitJobs,
# the MaxSubmitPU of its default QOS, or of every QOS it may use when it has no default, and of the partition's QOS),
# one number per line; prints nothing if none is set. sacctmgr's and scontrol's messages are not hidden.
submit_limits() {
    local assoc qos_names part_qos ms dq ql
    assoc="$(sacctmgr -nP show assoc user="${USER_NAME}" account="${SLURM_ACCOUNT}" format=MaxSubmitJobs,DefaultQOS,QOS)" || return 1
    qos_names=""
    while IFS='|' read -r ms dq ql; do
        [[ "${ms}" =~ ^[0-9]+$ ]] && echo "${ms}"
        if [[ -n "${dq}" ]]; then qos_names="${qos_names},${dq}"; else qos_names="${qos_names},${ql}"; fi
    done <<< "${assoc}"
    if command -v scontrol > /dev/null 2>&1; then
        part_qos="$(scontrol show partition "${SLURM_PARTITION}" | tr ' ' '\n' | awk -F= '$1 == "QoS" && $2 != "N/A" {print $2}')" || return 1
        [[ -n "${part_qos}" ]] && qos_names="${qos_names},${part_qos}"
    fi
    qos_names="$(tr ',' '\n' <<< "${qos_names}" | awk 'NF' | sort -u | paste -sd, -)"
    if [[ -n "${qos_names}" ]]; then
        qos_submit_pu "${qos_names}" || return 1
    fi
    return 0
}
# qos_submit_pu NAMES: the per-user submit limit of the named QOS (comma-separated), one number per line. The format= key
# that selects it differs by Slurm version: newer sacctmgr takes MaxSubmitPU, older ones only MaxSubmitJobsPerUser (on mab,
# 11 Dec 2026, MaxSubmitPU stopped the submission with "Unknown field 'maxsubmitpu'"). Each key is tried in turn. A key
# this sacctmgr does not know is said in a NOTE; any other failure returns 1 with sacctmgr's message shown. When no key is
# known, the QOS limit is said, by name, not to be checked, and the run goes on: an sbatch refusal part-way then stops the
# script with the queued ids and the scancel line (step 5), and --resume submits the rest.
qos_submit_pu() {
    local key out
    for key in MaxSubmitPU MaxSubmitJobsPerUser; do
        if out="$(sacctmgr -nP show qos where name="$1" format="${key}" 2>&1)"; then
            awk '$1 ~ /^[0-9]+$/' <<< "${out}"
            return 0
        fi
        if grep -qi 'unknown field' <<< "${out}"; then
            echo "NOTE: this sacctmgr does not know the field ${key} ($(tr '\n' ' ' <<< "${out}" | sed 's/  */ /g; s/ $//')); trying the next name" >&2
            continue
        fi
        echo "${out}" >&2
        return 1
    done
    echo "NOTE: the per-user submit limit of QOS ${1} was not checked: this sacctmgr knows neither MaxSubmitPU nor MaxSubmitJobsPerUser." >&2
    echo "      If sbatch refuses part-way, this script stops and lists the queued ids and the scancel line; --resume submits the rest." >&2
    return 0
}
# check_submit_limit: sets N_TASKS (cells to run), N_NOW (what this call submits: N_TASKS, or --max-tasks if smaller) and
# FAM_COUNTS; stops the script, before anything is created or submitted, if N_NOW + 1 does not fit.
check_submit_limit() {
    local f nf limits limit queued n_queued room fit
    N_TASKS=0; FAM_COUNTS=""
    for f in ${FAMILIES//,/ }; do
        nf=$(rows_of "$f" | wc -l); N_TASKS=$(( N_TASKS + nf )); FAM_COUNTS="${FAM_COUNTS} ${f}:${nf}"
    done
    N_NOW=${N_TASKS}; if (( MAX_TASKS > 0 && MAX_TASKS < N_NOW )); then N_NOW=${MAX_TASKS}; fi
    if ! command -v sacctmgr > /dev/null 2>&1; then
        echo "Submit limit: not checked (no sacctmgr here); this run queues $(( N_NOW + 1 )) jobs (${N_NOW} array tasks + the summary)"
        return 0
    fi
    if ! limits="$(submit_limits)"; then
        echo "STOP: could not read the submit limit (sacctmgr or scontrol failed; their messages are above). Nothing was submitted." >&2
        echo "      This run would queue $(( N_NOW + 1 )) jobs (${N_NOW} array tasks + the summary)." >&2
        exit 1
    fi
    limit="$(awk 'NF' <<< "${limits}" | sort -n | awk 'NR == 1')"     # the smallest (no head: no SIGPIPE under pipefail)
    if [[ -z "${limit}" ]]; then
        echo "Submit limit: none set for ${USER_NAME} / ${SLURM_ACCOUNT} (sacctmgr); this run queues $(( N_NOW + 1 )) jobs"
        return 0
    fi
    if ! queued="$(squeue -h -r -u "${USER_NAME}" -o '%i')"; then echo "STOP: squeue failed (its message is above). Nothing was submitted." >&2; exit 1; fi
    n_queued=$(awk 'NF' <<< "${queued}" | wc -l)
    room=$(( limit - n_queued ))
    echo "Submit limit: ${limit} jobs per user (sacctmgr); ${n_queued} already queued, so room for ${room}; this run queues $(( N_NOW + 1 )) (${N_NOW} array tasks + the summary)"
    if (( N_NOW + 1 > room )); then
        fit=$(( room > 1 ? room - 1 : 0 ))
        echo "STOP: this run would queue $(( N_NOW + 1 )) jobs, more than the ${room} your submit limit leaves room for (limit ${limit}, ${n_queued} queued)." >&2
        echo "      Nothing was submitted$([[ "${RESUME}" == 1 ]] || echo " or created"). Cells to run per family:${FAM_COUNTS}" >&2
        if (( fit == 0 )); then
            echo "      Your queue is full: wait for jobs to end (squeue -u ${USER_NAME}), then run this again." >&2
        elif [[ "${RESUME}" == 1 ]]; then
            echo "      Submit it in parts: add --max-tasks ${fit} to this --resume command, and run it again for the rest once" >&2
            echo "      squeue no longer lists those jobs (each part ends with a summary of what is done so far)." >&2
        else
            echo "      Submit it in parts: add --max-tasks ${fit} to this command; once squeue no longer lists those jobs, submit the rest" >&2
            echo "      with: bash ${REPO}/slurm/submit_tte_sims.sh --resume --out ${OUT}   (add --max-tasks again if it still does not" >&2
            echo "      fit; each part ends with a summary of what is done so far)." >&2
        fi
        exit 1
    fi
}

# ---------------------------------------------------------------------------
# 2-3. The code snapshot and the manifest
# ---------------------------------------------------------------------------
if [[ "${RESUME}" == 1 ]]; then
    [[ -s "${OUT}/cells.tsv" && -d "${CODE}" ]] || { echo "STOP: --resume: ${OUT} has no cells.tsv or code/ (start a new run without --resume)" >&2; exit 1; }
    # Refuse while a job of this run is still queued or running: a cell still running has no output yet, so it would be
    # submitted again and two tasks would write the same file. The run's job ids are in ${OUT}/JOBS (one per sbatch);
    # a run directory without that file (made by an older version) is checked by the grid's job names instead.
    # squeue failing stops here too: a check that cannot run must not read as "nothing is running".
    if [[ "${LOCAL}" == 0 ]] && command -v squeue > /dev/null 2>&1; then
        if [[ -s "${OUT}/JOBS" ]]; then
            if ! Q="$(squeue -h -u "${USER_NAME}" -o '%F')"; then
                echo "STOP: --resume: squeue failed (its message is above), so it is not known whether jobs of ${OUT} still run" >&2; exit 1
            fi
            LIVE="$(awk 'NR == FNR { if ($1 != "") live[$1] = 1; next } ($1 in live) { print $1 }' <(printf '%s\n' "${Q}") "${OUT}/JOBS" | sort -u)"
        else
            if ! LIVE="$(squeue -h -u "${USER_NAME}" -n tte_A,tte_B,tte_C,tte_D,tte_E,tte_F,tte_summary -o '%F')"; then
                echo "STOP: --resume: squeue failed (its message is above), so it is not known whether jobs of ${OUT} still run" >&2; exit 1
            fi
            LIVE="$(sort -u <<< "${LIVE}")"
            [[ -z "${LIVE}" ]] || echo "(${OUT}/JOBS is missing, so every queued job named tte_* counts, even another run's)" >&2
        fi
        if [[ -n "${LIVE}" ]]; then
            LIVE="$(tr '\n' ' ' <<< "${LIVE}")"
            echo "STOP: --resume: jobs of this run are still queued or running: ${LIVE}" >&2
            echo "      Resubmitting now would run their cells a second time. Wait until squeue -u ${USER_NAME} no longer lists them," >&2
            echo "      or cancel them first: scancel ${LIVE}" >&2
            exit 1
        fi
    fi
    MODE="$(cat "${OUT}/MODE")"
    MANIFEST_TEXT="$(cat "${OUT}/cells.tsv")"
    echo "Resuming ${OUT} (mode ${MODE}); its code snapshot: $(head -1 "${CODE}/VERSION")"
    [[ "${LOCAL}" != 0 ]] || check_submit_limit
elif [[ "${DRY_RUN}" == 1 ]]; then
    MANIFEST_TEXT="$(Rscript "${REPO}/tests/sim/sim_tte_grid.R" --list-cells --families "${FAMILIES}" "$(grid_flag)")"
    echo "[DRY-RUN] mkdir -p ${CODE}/tests; cp -R ${REPO}/tests/sim ${CODE}/tests/; cp -R ${REPO}/bin ${REPO}/envs ${REPO}/envs.tsv ${CODE}/"
    echo "[DRY-RUN] manifest -> ${OUT}/cells.tsv"
    [[ "${LOCAL}" != 0 ]] || check_submit_limit
else
    if [[ -s "${OUT}/cells.tsv" ]]; then
        echo "STOP: ${OUT} already holds a run (cells.tsv). Use --resume to finish it, or --out <new directory>." >&2
        exit 1
    elif [[ -e "${OUT}/cells.tsv" || -d "${CODE}" ]]; then
        # an earlier submission stopped before its manifest was written: nothing of it was submitted, so start over here
        echo "NOTE: ${OUT} holds an earlier submission that stopped before its manifest; starting it again (its code/ is replaced)"
        rm -f "${OUT}/cells.tsv" "${OUT}/cells.tsv.tmp"
        rm -rf "${CODE}"
    fi
    # the submit-limit check first, from the checkout's grid, so a run that cannot be submitted leaves nothing behind
    if [[ "${LOCAL}" == 0 ]]; then
        MANIFEST_TEXT="$(Rscript "${REPO}/tests/sim/sim_tte_grid.R" --list-cells --families "${FAMILIES}" "$(grid_flag)")"
        check_submit_limit
    fi
    echo "Run directory: ${OUT} (copying the code, then the manifest)"
    mkdir -p "${CODE}/tests" "${OUT}/logs" "${OUT}/arrays" "${OUT}/cells"
    cp -R "${REPO}/tests/sim" "${CODE}/tests/"
    cp -R "${REPO}/bin" "${REPO}/envs" "${REPO}/envs.tsv" "${CODE}/"
    # provenance only: a git that fails here (none on PATH, a memory cap) is recorded, and does not stop the run
    {
        # each git call sits in an || list, so a failure is written here and never sets off the ERR trap's STOP line
        echo "commit $(cd "${REPO}" && git rev-parse HEAD 2>&1 || echo "(git rev-parse failed: exit $?)") on branch $(cd "${REPO}" && git rev-parse --abbrev-ref HEAD 2>&1 || echo "(failed: exit $?)"), copied $(date '+%F %T')"
        echo "uncommitted changes at copy time:"
        (cd "${REPO}" && git status --porcelain --untracked-files=no) 2>&1 || echo "(git status failed: exit $?; the commit line above is what is known)"
    } > "${CODE}/VERSION"
    echo "${MODE}" > "${OUT}/MODE"
    # written to a temporary name first, so a manifest that failed half-way is never mistaken for a run
    Rscript "${CODE}/tests/sim/sim_tte_grid.R" --list-cells --families "${FAMILIES}" "$(grid_flag)" > "${OUT}/cells.tsv.tmp"
    [[ -s "${OUT}/cells.tsv.tmp" ]] || { echo "STOP: sim_tte_grid.R --list-cells wrote nothing to ${OUT}/cells.tsv.tmp" >&2; exit 1; }
    mv "${OUT}/cells.tsv.tmp" "${OUT}/cells.tsv"
    MANIFEST_TEXT="$(cat "${OUT}/cells.tsv")"
    echo "Code snapshot: ${CODE} ($(head -1 "${CODE}/VERSION"))"
fi
N_CELLS=$(( $(wc -l <<< "${MANIFEST_TEXT}") - 1 ))
echo "Manifest: ${N_CELLS} cells (mode ${MODE}, families ${FAMILIES})"

# ---------------------------------------------------------------------------
# --local: run here
# ---------------------------------------------------------------------------
if [[ "${LOCAL}" -gt 0 ]]; then
    [[ "${DRY_RUN}" == 0 ]] || { echo "[DRY-RUN] --local ${LOCAL}: would run ${N_CELLS} cells with xargs -P ${LOCAL}, then the summary"; exit 0; }
    ROWS="${OUT}/arrays/local_${STAMP}.rows"; : > "${ROWS}"
    for f in ${FAMILIES//,/ }; do rows_of "$f" >> "${ROWS}"; done
    NT=$(wc -l < "${ROWS}")
    echo "Running ${NT} cells here with ${LOCAL} workers; logs ${OUT}/logs/local_<task>.out / .err"
    export TTE_OUT="${OUT}" TTE_MODE="${MODE}" TTE_SEED="${SEED}" TTE_ACTIVATE=0
    t0=$(date +%s); status=0
    seq 1 "${NT}" | xargs -P "${LOCAL}" -I{} sh -c 'bash "$0" "$1" {} > "$2/local_{}.out" 2> "$2/local_{}.err"' \
        "${CODE}/tests/sim/run_tte_cell.sh" "${ROWS}" "${OUT}/logs" || status=$?
    echo "Cells finished in $(( $(date +%s) - t0 )) s (xargs status ${status}: 0 = every cell succeeded)"
    if [[ "${status}" != 0 ]]; then
        echo "Some cells FAILED. Their logs, in full:"
        for i in $(seq 1 "${NT}"); do
            [[ -s "${OUT}/logs/local_${i}.err" ]] || continue
            if grep -q "Error\|ERROR\|FAILED" "${OUT}/logs/local_${i}.err" "${OUT}/logs/local_${i}.out"; then
                echo "--- task ${i}:"; cat "${OUT}/logs/local_${i}.out" "${OUT}/logs/local_${i}.err"
            fi
        done
    fi
    bash "${CODE}/tests/sim/run_tte_summary.sh"
    echo "Run directory: ${OUT}"
    exit "${status}"
fi

# ---------------------------------------------------------------------------
# 4-5. SLURM arrays and the summary job
# ---------------------------------------------------------------------------
command -v sbatch > /dev/null 2>&1 || [[ "${DRY_RUN}" == 1 ]] || { echo "STOP: sbatch not found (not on a SLURM login node?); use --local N to run here" >&2; exit 1; }
ARRAY_MAX=1000
if command -v scontrol > /dev/null 2>&1; then
    m="$(scontrol show config | awk '$1 == "MaxArraySize" {print $3}')"
    [[ "$m" =~ ^[0-9]+$ ]] && (( m > 1 )) && ARRAY_MAX=$(( m - 1 ))
fi
SITE_ARGS=(--parsable --partition="${SLURM_PARTITION}" --account="${SLURM_ACCOUNT}" --cpus-per-task=1)
EXPORTS="ALL,TTE_OUT=${OUT},TTE_MODE=${MODE},TTE_SEED=${SEED},TTE_ACTIVATE=1"

# If sbatch refuses a job: stop at once, say what is already queued for this run and how to cancel or finish it.
# No summary job is submitted then (it would wait on an incomplete set). "${JOBS[*]}" is expanded only when JOBS is not
# empty (bash before 4.4 treats an empty array as unset under set -u).
stop_after_refusal() {
    echo "STOP: sbatch refused $1 (its message is just above). Submitting stopped here; no summary job was submitted." >&2
    if [[ ${#JOBS[@]} -gt 0 ]]; then
        echo "      Already queued for this run (also listed in ${OUT}/JOBS): ${JOBS[*]}" >&2
        echo "      Either cancel them and start again:  scancel ${JOBS[*]}" >&2
        echo "      or keep them and, once squeue no longer lists them, submit the rest and the summary:" >&2
        echo "          bash ${REPO}/slurm/submit_tte_sims.sh --resume --out ${OUT}" >&2
    else
        echo "      Nothing was queued for this run." >&2
    fi
    exit 1
}

JOBS=(); WALL=0; DRY_N=0; BUDGET=${N_NOW}
echo ""
for f in ${FAMILIES//,/ }; do
    mapfile -t R < <(rows_of "$f")
    (( ${#R[@]} > BUDGET )) && { echo "family ${f}: ${#R[@]} cells to run, ${BUDGET} submitted now (--max-tasks); the rest later with --resume"; R=("${R[@]:0:BUDGET}"); }
    [[ ${#R[@]} -gt 0 ]] || { echo "family ${f}: nothing to run now"; continue; }
    BUDGET=$(( BUDGET - ${#R[@]} ))
    read -r MAXS SUMS <<< "$(fam_cost "$f")"
    # --time: 3 x the largest cell's estimate + 15 min (the estimates are from a laptop core; mab's may be slower)
    TSEC=$(( 3 * MAXS + 900 )); [[ "${MODE}" != full ]] && TSEC=1800
    MEM=2G; [[ "$f" == B ]] && MEM=8G
    k=0
    for (( s = 0; s < ${#R[@]}; s += ARRAY_MAX )); do
        k=$(( k + 1 )); CHUNK=("${R[@]:s:ARRAY_MAX}")
        CONC=$(( ${#CHUNK[@]} < THROTTLE ? ${#CHUNK[@]} : THROTTLE ))
        FW=$(array_wall "${CONC}" "${CHUNK[@]}"); (( FW > WALL )) && WALL=${FW}
        # one rows file per submission (the time stamp): a task still pending from an earlier submission keeps reading
        # its own file, never one a later --resume wrote
        RF="${OUT}/arrays/${f}_${k}_${STAMP}.rows"
        [[ "${DRY_RUN}" == 1 ]] || printf '%s\n' "${CHUNK[@]}" > "${RF}"
        ARGS=("${SITE_ARGS[@]}" --job-name="tte_${f}" --array="1-${#CHUNK[@]}%${THROTTLE}" --time="$(hms "${TSEC}")" --mem="${MEM}"
              --output="${OUT}/logs/tte_${f}_%A_%a.out" --error="${OUT}/logs/tte_${f}_%A_%a.err" --export="${EXPORTS}"
              "${CODE}/tests/sim/run_tte_cell.sh" "${RF}")
        if [[ "${DRY_RUN}" == 1 ]]; then
            DRY_N=$(( DRY_N + 1 )); JID="dry${DRY_N}"; printf '[DRY-RUN] sbatch'; printf ' %q' "${ARGS[@]}"; printf '\n'
        else
            if ! JID="$(sbatch "${ARGS[@]}")"; then stop_after_refusal "the array of family ${f} (${#CHUNK[@]} cells)"; fi
            JID="${JID%%;*}"
            echo "${JID} tte_${f} ${#CHUNK[@]} tasks, submitted $(date '+%F %T')" >> "${OUT}/JOBS"
        fi
        JOBS+=("${JID}")
        echo "family ${f}: array ${JID}, ${#CHUNK[@]} cells, --time $(hms "${TSEC}"), --mem ${MEM}, at most ${THROTTLE} at once (expected ~$(( FW / 60 )) min)"
    done
done
SARGS=("${SITE_ARGS[@]}" --job-name=tte_summary --time=1:00:00 --mem=8G --mail-type=END,FAIL
       --output="${OUT}/logs/tte_summary_%j.out" --error="${OUT}/logs/tte_summary_%j.err" --export="${EXPORTS}")
if [[ ${#JOBS[@]} -gt 0 ]]; then
    SARGS+=(--dependency="afterany:$(IFS=:; echo "${JOBS[*]}")")
else
    echo "Nothing left to run: every cell of ${OUT} has its output. Submitting the summary job alone."
fi
[[ -n "${MAIL_TO}" ]] && SARGS+=(--mail-user="${MAIL_TO}")
SARGS+=("${CODE}/tests/sim/run_tte_summary.sh")
if [[ "${DRY_RUN}" == 1 ]]; then
    SJ="dry$(( DRY_N + 1 ))"; printf '[DRY-RUN] sbatch'; printf ' %q' "${SARGS[@]}"; printf '\n'
else
    if ! SJ="$(sbatch "${SARGS[@]}")"; then stop_after_refusal "the summary job"; fi
    SJ="${SJ%%;*}"
    echo "${SJ} tte_summary, submitted $(date '+%F %T')" >> "${OUT}/JOBS"
fi

WALL=$(( WALL + 300 ))
echo ""
echo "=============================================="
if [[ ${#JOBS[@]} -gt 0 ]]; then echo "Arrays:        ${JOBS[*]}"; else echo "Arrays:        none (every cell already had its output)"; fi
MAIL_SHOWN="${MAIL_TO}"; [[ -n "${MAIL_SHOWN}" ]] || MAIL_SHOWN="the Slurm default address of your account"
echo "Summary job:   ${SJ} (runs when every array has ended; mails END / FAIL to ${MAIL_SHOWN})"
echo "Run directory: ${OUT}"
echo "Expected wall time: about $(( WALL / 60 )) min if ${THROTTLE} tasks per array run at once (laptop-core estimate; queue time extra)"
(( N_NOW < N_TASKS )) && echo "Not yet submitted: $(( N_TASKS - N_NOW )) cells (--max-tasks ${MAX_TASKS}). Once these jobs end: bash ${REPO}/slurm/submit_tte_sims.sh --resume --out ${OUT}"
echo "Then:          ${OUT}/SUMMARY.md"
echo "               ${OUT}/sendback_tte.tgz   (tables + figures + SUMMARY.md, small: send this back)"
echo "Logs:          ${OUT}/logs/   (one .out / .err per cell; the summary job's in tte_summary_<job>.out)"
echo "Check:         squeue -u \$USER -n tte_${FAMILIES//,/,tte_},tte_summary   (this run's job ids: ${OUT}/JOBS)"
[[ "${DRY_RUN}" == 1 ]] && echo "(dry run: nothing was created or submitted)"
exit 0
