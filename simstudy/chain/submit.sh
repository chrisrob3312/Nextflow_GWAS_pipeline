#!/bin/bash
# ============================================================================
# submit.sh: the whole simulation study as one chain of dependent jobs (Slurm), or on this machine (local)
# ============================================================================
# Run it with bash from a login node (it calls sbatch itself; do not sbatch this file):
#   bash simstudy/chain/submit.sh --preset smoke                      a few full-size cells: software check and timings
#   bash simstudy/chain/submit.sh --preset stage1 --timing <smoke run>/record/timing.tsv
#   bash simstudy/chain/submit.sh --resume --out <run dir>            after a failure: only what is missing
#   bash simstudy/chain/submit.sh --preset tiny --backend local --workers 4 --out <scratch folder>
#   bash simstudy/chain/status.sh <run dir>                           done / running / failed / pending per stage
# Options (underscores or hyphens: --dry_run and --dry-run are the same)
#   --preset NAME        a design of simstudy/chain/designs/: tiny, smoke, stage1, stage2, full
#   --design FILE        instead of --preset: your own design file (same format)
#   --out DIR            the run directory (default "$GWAS_SCRATCH/simstudy_<YYYYMMDD>_<preset>")
#   --backend slurm|local    default slurm. local: the same stage script for every task through xargs -P, no Slurm
#   --workers N          local: tasks at once (default 2)
#   --stages a,b         only these stages: smoke,simulate,analyse,meta,summarise,report,collect (default all).
#   --only STAGE         the same as --stages STAGE
#   --resume             reuse the run directory: submit only the tasks without a valid done marker. Refused while a
#                        job of the run is still queued or running (its tasks would run twice)
#   --dry_run            print every sbatch line (or the local plan); create nothing, submit nothing
#   --method_groups L    analyse arrays to run: engine_A,engine_B,cmp_r,cmp_ext (default all)
#   --methods L          only these method ids (comma-separated; regular expressions allowed)
#   --traits L           quant,mrd,binary,tte (default all)
#   --max_tasks N        submit at most N array tasks now, whole datasets only; the rest later with --resume
#   --timing FILE        record/timing.tsv of an earlier (smoke) run: sets each array's --time and --mem and the block
#                        size (replicates per dataset) so that one analysis task lasts about --target_min minutes
#   --target_min M       with --timing: minutes per analysis task (default 30; 20-40 is the intended range)
#   --min_blocks N       with --timing: fewest datasets per cell (default 5)
#   --seed N             run seed (default: the design's)
#   --keep_data yes|no   keep the haplotype files after the analysis (default: the design's)
#   --mail_user ADDRESS  where Slurm mails the END / FAIL of the LAST job only (default MAIL_USER, else Slurm's default)
# Environment: SS_THROTTLE (array tasks running at once per array, default 50), SS_EXT_THREADS (cpus of a cmp_ext task,
# default 4), SS_CPUS_<GROUP>, SS_TIME_<STAGE> (minutes or H:MM:SS), SS_MEM_<STAGE> (MB, or 8G), SS_ENV_<GROUP> (conda env
# name of a method group), SS_TOOL_<NAME> (a comparator program's path). Put them in ~/gwas_site.sh to keep them.
# SLURM_MAX_TIME (minutes, H:MM:SS or D-HH:MM:SS) and SLURM_MAX_MEM_MB replace the partition limits sinfo / scontrol report.
#
# What it does, in order
#   1. sources ~/gwas_site.sh and stops, naming it, if a variable it needs is missing (SLURM_PARTITION, SLURM_ACCOUNT,
#      GWAS_SCRATCH, GWAS_ENVS_DIR, GWAS_CONDA_MODULE; --backend local needs only --out or GWAS_SCRATCH);
#   2. reads the partition's limits (time per job: sinfo %l; memory: scontrol MaxMemPerNode, else the largest node of
#      sinfo %m; SLURM_MAX_TIME / SLURM_MAX_MEM_MB of the site file replace them) and STOPS if sinfo fails;
#   3. copies simstudy/, bin/, envs.tsv and envs/ into <run>/code and runs ONLY from that copy;
#   4. plans the run (chain/plan.R): grid.tsv, tasks/<stage>.tsv, config.tsv, record/run.tsv, software.tsv,
#      applicability.tsv; with --resume, reads the done markers and lists what is missing. No job asks for more than
#      the partition's limits: cells whose tasks would run longer get fewer replicates per dataset; a cell where ONE
#      replicate does not fit STOPS the run before anything is submitted, naming the cell and the estimate;
#   5. checks the site's per-user submit limit against what it would queue and STOPS before submitting if it does not fit;
#   6. submits, every array throttled (%SS_THROTTLE) and split identically at the site's MaxArraySize:
#        smoke                               one job: the tests and the tiny design end to end
#        simulate   array, cell x block      --dependency=afterok:smoke
#        analyse    one array per method group, same task order   --dependency=aftercorr:simulate (task i waits for dataset i)
#        meta       array, same task order   --dependency=aftercorr:<every analyse array>
#        summarise  one job                  --dependency=afterany:<every array>  (runs even if tasks failed)
#        report     one job                  --dependency=afterok:summarise
#        collect    one job, the last        --dependency=afterany:<every job>: failure table, timings, status; mail END / FAIL
#      Every job id goes to <run>/record/JOBS. If sbatch refuses a job it stops there and prints the scancel line;
#   7. prints the job ids, the run directory and where the results will be.
# ============================================================================
set -Eeuo pipefail
# shellcheck disable=SC2154  # rc is set inside the trap itself
trap 'rc=$?; echo "STOP: submit.sh line ${LINENO}: \"${BASH_COMMAND}\" exited ${rc}; nothing after it ran (run directory: ${OUT:-not set yet})" >&2' ERR

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${HERE}/../.." && pwd)"
PRESET=""; DESIGN=""; OUT=""; BACKEND=slurm; WORKERS=2; STAGES="smoke,simulate,analyse,meta,summarise,report,collect"; RESUME=0; DRY_RUN=0
GROUPS_SEL=""; METHODS=""; TRAITS=""; MAX_TASKS=0; TIMING=""; TARGET_MIN=30; MIN_BLOCKS=5; SEED=""; KEEP_DATA=""
MAIL_TO="${MAIL_USER:-}"
USER_NAME="${USER:-$(id -un)}"
STAMP="$(date +%Y%m%d_%H%M%S)_$$"
THROTTLE="${SS_THROTTLE:-50}"
while [[ $# -gt 0 ]]; do
    opt="$1"; [[ "${opt}" == --* ]] && opt="${opt//-/_}"      # --dry-run and --dry_run are both __dry_run below
    case "${opt}" in
        __preset) PRESET="${2:?--preset needs a name}"; shift ;;
        __design) DESIGN="${2:?--design needs a file}"; shift ;;
        __out) OUT="${2:?--out needs a directory}"; shift ;;
        __backend) BACKEND="${2:?--backend needs slurm or local}"; shift ;;
        __workers) WORKERS="${2:?--workers needs a number}"; shift ;;
        __stages) STAGES="${2:?--stages needs a list}"; shift ;;
        __only) STAGES="${2:?--only needs a stage}"; shift ;;
        __resume) RESUME=1 ;;
        __dry_run) DRY_RUN=1 ;;
        __method_groups) GROUPS_SEL="${2:?--method_groups needs a list}"; shift ;;
        __methods) METHODS="${2:?--methods needs a list}"; shift ;;
        __traits) TRAITS="${2:?--traits needs a list}"; shift ;;
        __max_tasks) MAX_TASKS="${2:?--max_tasks needs a number}"; shift ;;
        __timing) TIMING="${2:?--timing needs a file}"; shift ;;
        __target_min) TARGET_MIN="${2:?--target_min needs minutes}"; shift ;;
        __min_blocks) MIN_BLOCKS="${2:?--min_blocks needs a number}"; shift ;;
        __seed) SEED="${2:?--seed needs a number}"; shift ;;
        __keep_data) KEEP_DATA="${2:?--keep_data needs yes or no}"; shift ;;
        __mail_user) MAIL_TO="${2:?--mail_user needs an address}"; shift ;;
        -h|__help) sed -n '2,58p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "ERROR: unknown option '$1' (see --help)" >&2; exit 2 ;;
    esac
    shift
done
die2() { echo "ERROR: $*" >&2; exit 2; }
[[ "${BACKEND}" == slurm || "${BACKEND}" == local ]] || die2 "--backend must be slurm or local, got '${BACKEND}'"
[[ "${WORKERS}" =~ ^[1-9][0-9]*$ ]] || die2 "--workers takes a whole number >= 1, got '${WORKERS}'"
[[ "${MAX_TASKS}" =~ ^[0-9]+$ ]] || die2 "--max_tasks takes a whole number, got '${MAX_TASKS}'"
[[ "${THROTTLE}" =~ ^[1-9][0-9]*$ ]] || die2 "SS_THROTTLE=${THROTTLE}: a whole number >= 1"
[[ -z "${SEED}" || "${SEED}" =~ ^[0-9]+$ ]] || die2 "--seed takes a whole number, got '${SEED}'"
for s in ${STAGES//,/ }; do
    case "${s}" in smoke|simulate|analyse|meta|summarise|report|collect) ;; *) die2 "--stages / --only: '${s}' is not a stage (smoke simulate analyse meta summarise report collect)" ;; esac
done
has_stage() { [[ ",${STAGES}," == *",$1,"* ]]; }
if [[ "${RESUME}" == 1 ]]; then
    [[ -z "${PRESET}${DESIGN}" ]] || die2 "--resume takes the design from the run directory: leave out --preset / --design"
    [[ -n "${OUT}" ]] || die2 "--resume needs --out <run directory>"
    [[ -z "${TIMING}${SEED}${KEEP_DATA}${GROUPS_SEL}${METHODS}${TRAITS}" ]] || die2 "--resume keeps the run's own settings: leave out --timing, --seed, --keep_data, --method_groups, --methods, --traits (config.tsv has them)"
else
    [[ -n "${PRESET}" && -z "${DESIGN}" ]] || [[ -z "${PRESET}" && -n "${DESIGN}" ]] || die2 "give exactly one of --preset and --design (see --help)"
    [[ -z "${PRESET}" || -s "${HERE}/designs/${PRESET}.tsv" ]] || die2 "no design '${PRESET}' in ${HERE}/designs ($(cd "${HERE}/designs" && ls | sed 's/\.tsv$//' | paste -sd' ' -))"
    [[ -z "${DESIGN}" || -s "${DESIGN}" ]] || die2 "design file ${DESIGN} is missing or empty"
    [[ -z "${TIMING}" || -s "${TIMING}" ]] || die2 "timing file ${TIMING} is missing or empty"
fi

# one BLAS / OpenMP thread for everything this script runs itself (the planning R on a login node; the local workers)
for v in OMP_NUM_THREADS OPENMP_NUM_THREADS MKL_NUM_THREADS OPENBLAS_NUM_THREADS GOTO_NUM_THREADS BLIS_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS; do
    export "${v}=1"
done

# ---------------------------------------------------------------------------
# 1. Site settings
# ---------------------------------------------------------------------------
SITE="${HOME}/gwas_site.sh"
if [[ -f "${SITE}" ]]; then
    # shellcheck disable=SC1090
    source "${SITE}"
elif [[ "${BACKEND}" == slurm ]]; then
    echo "STOP: ${SITE} is missing. It sets SLURM_PARTITION, SLURM_ACCOUNT, GWAS_SCRATCH, GWAS_ENVS_DIR, GWAS_CONDA_MODULE." >&2
    exit 1
fi
need=()
if [[ "${BACKEND}" == slurm ]]; then
    for v in SLURM_PARTITION SLURM_ACCOUNT GWAS_SCRATCH GWAS_ENVS_DIR; do [[ -n "${!v:-}" ]] || need+=("$v"); done
    [[ -n "${GWAS_CONDA_MODULE+set}" ]] || need+=(GWAS_CONDA_MODULE)
fi
[[ -n "${OUT}" || -n "${GWAS_SCRATCH:-}" ]] || need+=(GWAS_SCRATCH)
if [[ ${#need[@]} -gt 0 ]]; then
    echo "STOP: not set: ${need[*]}. Add the line(s) 'export NAME=value' to ${SITE} (or give --out), then run this again." >&2
    exit 1
fi
[[ -n "${OUT}" ]] || OUT="${GWAS_SCRATCH}/simstudy_$(date +%Y%m%d)_${PRESET:-custom}"
case "${OUT}" in /*) ;; *) OUT="$(pwd)/${OUT}" ;; esac
[[ -z "${TIMING}" ]] || case "${TIMING}" in /*) ;; *) TIMING="$(pwd)/${TIMING}" ;; esac
[[ -z "${DESIGN}" ]] || case "${DESIGN}" in /*) ;; *) DESIGN="$(pwd)/${DESIGN}" ;; esac
CODE="${OUT}/code"

# ---------------------------------------------------------------------------
# 2. Partition limits (O1): the planner never asks for more than these
# ---------------------------------------------------------------------------
# slurm_minutes VALUE: a Slurm time (minutes, MM:SS, H:MM:SS, D-H, D-H:MM, D-H:MM:SS) in whole minutes, rounded down;
# 0 for infinite / UNLIMITED; exit 1 when it is not a time
slurm_minutes() {
    local v="$1" d=0 h=0 m=0 s=0 a b c rest x
    case "${v,,}" in ""|infinite|unlimited|n/a) echo 0; return 0 ;; esac
    if [[ "${v}" == *-* ]]; then
        d="${v%%-*}"; rest="${v#*-}"; IFS=: read -r a b c <<< "${rest}"; h="${a:-0}"; m="${b:-0}"; s="${c:-0}"
    else
        IFS=: read -r a b c <<< "${v}"
        if [[ -n "${c}" ]]; then h="${a}"; m="${b}"; s="${c}"; elif [[ -n "${b}" ]]; then m="${a}"; s="${b}"; else m="${a}"; fi
    fi
    for x in "${d}" "${h}" "${m}" "${s}"; do [[ "${x}" =~ ^[0-9]+$ ]] || return 1; done
    echo $(( 10#${d} * 1440 + 10#${h} * 60 + 10#${m} ))
}
MAX_TIME_MIN=0; MAX_MEM_MB=0; TIME_FROM="none (--backend local)"; MEM_FROM="none (--backend local)"
if [[ "${BACKEND}" == slurm ]]; then
    if [[ -n "${SLURM_MAX_TIME:-}" ]]; then
        MAX_TIME_MIN="$(slurm_minutes "${SLURM_MAX_TIME}")" || { echo "STOP: SLURM_MAX_TIME=${SLURM_MAX_TIME} (${SITE}) is not a time: minutes, H:MM:SS or D-HH:MM:SS" >&2; exit 1; }
        TIME_FROM="SLURM_MAX_TIME of ${SITE}"
    elif command -v sinfo > /dev/null 2>&1; then
        if ! t="$(sinfo -h -p "${SLURM_PARTITION}" -o '%l')"; then
            echo "STOP: sinfo could not report partition ${SLURM_PARTITION} (its message is above), so its time limit is unknown. Nothing was submitted." >&2
            echo "      Check SLURM_PARTITION, or set SLURM_MAX_TIME (e.g. 2-00:00:00) in ${SITE}." >&2; exit 1
        fi
        t="$(awk 'NF { print $1; exit }' <<< "${t}")"
        [[ -n "${t}" ]] || { echo "STOP: sinfo knows no partition ${SLURM_PARTITION}. Check SLURM_PARTITION in ${SITE}. Nothing was submitted." >&2; exit 1; }
        MAX_TIME_MIN="$(slurm_minutes "${t}")" || { echo "STOP: sinfo gave the time limit of ${SLURM_PARTITION} as '${t}', which is not a time; set SLURM_MAX_TIME in ${SITE}" >&2; exit 1; }
        TIME_FROM="sinfo"
    else
        TIME_FROM="not checked (no sinfo here; SLURM_MAX_TIME in ${SITE} sets it)"
    fi
    if [[ -n "${SLURM_MAX_MEM_MB:-}" ]]; then
        [[ "${SLURM_MAX_MEM_MB}" =~ ^[0-9]+$ ]] || { echo "STOP: SLURM_MAX_MEM_MB=${SLURM_MAX_MEM_MB} (${SITE}) must be a whole number of MB" >&2; exit 1; }
        MAX_MEM_MB="${SLURM_MAX_MEM_MB}"; MEM_FROM="SLURM_MAX_MEM_MB of ${SITE}"
    else
        mm=""
        if command -v scontrol > /dev/null 2>&1; then
            if ! pinfo="$(scontrol show partition "${SLURM_PARTITION}")"; then echo "STOP: scontrol show partition ${SLURM_PARTITION} failed (its message is above). Nothing was submitted." >&2; exit 1; fi
            mm="$(tr ' ' '\n' <<< "${pinfo}" | awk -F= '$1 == "MaxMemPerNode" { print $2; exit }')"
            if [[ "${mm}" =~ ^[0-9]+$ ]]; then MAX_MEM_MB="${mm}"; MEM_FROM="scontrol MaxMemPerNode"; else mm=""; fi
        fi
        if [[ -z "${mm}" ]] && command -v sinfo > /dev/null 2>&1; then
            if ! nm="$(sinfo -h -p "${SLURM_PARTITION}" -o '%m')"; then echo "STOP: sinfo could not report the node memory of ${SLURM_PARTITION} (its message is above). Nothing was submitted." >&2; exit 1; fi
            nm="$(tr -d '+' <<< "${nm}" | awk '$1 ~ /^[0-9]+$/ && $1 > m { m = $1 } END { if (m) print m }')"
            if [[ -n "${nm}" ]]; then MAX_MEM_MB="${nm}"; MEM_FROM="sinfo (the largest node of the partition)"; else MEM_FROM="not reported by sinfo"; fi
        elif [[ -z "${mm}" ]]; then MEM_FROM="not checked (no sinfo here; SLURM_MAX_MEM_MB in ${SITE} sets it)"; fi
    fi
    echo "Partition limits: time $( (( MAX_TIME_MIN > 0 )) && printf '%d:%02d:00' $(( MAX_TIME_MIN / 60 )) $(( MAX_TIME_MIN % 60 )) || echo none) per job (${TIME_FROM}); memory $( (( MAX_MEM_MB > 0 )) && echo "${MAX_MEM_MB} MB" || echo none) per job (${MEM_FROM})"
fi
LIMIT_ARGS=(--max_time_min "${MAX_TIME_MIN}" --max_mem_mb "${MAX_MEM_MB}")

# R for the planning: the pinned gwas-r env when it is installed (as every job uses), else an Rscript on PATH.
# SS_ACTIVATE=0 (the smoke job's tiny run, the tests) keeps whatever R is already on PATH.
if [[ "${SS_ACTIVATE:-1}" != 0 && -n "${GWAS_ENVS_DIR:-}" && -d "${GWAS_ENVS_DIR}/gwas-r" ]]; then
    # shellcheck disable=SC1091
    source "${REPO}/bin/activate_env.sh" gwas-r
elif ! command -v Rscript > /dev/null 2>&1; then
    echo "STOP: no gwas-r env under GWAS_ENVS_DIR (${GWAS_ENVS_DIR:-not set}) and no Rscript on PATH" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
hms() { printf '%d:%02d:00' $(( $1 / 60 )) $(( $1 % 60 )); }
# the run's job ids that are still queued or running (one per line). squeue failing stops the script: a check that
# cannot run must not read as "nothing is running".
live_jobs() {
    local q
    [[ -s "${OUT}/record/JOBS" ]] || return 0
    if ! q="$(squeue -h -u "${USER_NAME}" -o '%F')"; then
        echo "STOP: squeue failed (its message is above), so it is not known whether jobs of ${OUT} still run" >&2; exit 1
    fi
    awk -F'\t' 'NR == FNR { if ($1 != "") live[$1] = 1; next } ($2 in live) { print $2 }' <(printf '%s\n' "${q}") "${OUT}/record/JOBS" | sort -u
}
# submit_limits: every per-user submit limit sacctmgr reports for this account, one number per line (as
# slurm/submit_tte_sims.sh: the association's MaxSubmitJobs, the MaxSubmitPU of its QOS and of the partition's QOS)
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
    if [[ -n "${qos_names}" ]]; then qos_submit_pu "${qos_names}" || return 1; fi
    return 0
}
# the field name differs by Slurm version (MaxSubmitPU, or MaxSubmitJobsPerUser on older ones): each is tried
qos_submit_pu() {
    local key out
    for key in MaxSubmitPU MaxSubmitJobsPerUser; do
        if out="$(sacctmgr -nP show qos where name="$1" format="${key}" 2>&1)"; then awk '$1 ~ /^[0-9]+$/' <<< "${out}"; return 0; fi
        if grep -qi 'unknown field' <<< "${out}"; then echo "NOTE: this sacctmgr does not know the field ${key}; trying the next name" >&2; continue; fi
        echo "${out}" >&2; return 1
    done
    echo "NOTE: the per-user submit limit of QOS ${1} was not checked (this sacctmgr knows neither MaxSubmitPU nor MaxSubmitJobsPerUser)." >&2
    echo "      If sbatch refuses part-way, this script stops and lists the queued ids; --resume submits the rest." >&2
    return 0
}
# check_submit_limit N_JOBS: stop, before anything is submitted, if N_JOBS (array tasks + single jobs) does not fit
check_submit_limit() {
    local n="$1" limits limit queued n_queued room per_block fit
    if ! command -v sacctmgr > /dev/null 2>&1; then echo "Submit limit: not checked (no sacctmgr here); this run queues ${n} jobs (array tasks + single jobs)"; return 0; fi
    if ! limits="$(submit_limits)"; then
        echo "STOP: could not read the submit limit (sacctmgr or scontrol failed; their messages are above). Nothing was submitted. This run would queue ${n} jobs." >&2; exit 1
    fi
    limit="$(awk 'NF' <<< "${limits}" | sort -n | awk 'NR == 1')"
    if [[ -z "${limit}" ]]; then echo "Submit limit: none set for this user and account (sacctmgr); this run queues ${n} jobs"; return 0; fi
    if ! queued="$(squeue -h -r -u "${USER_NAME}" -o '%i')"; then echo "STOP: squeue failed (its message is above). Nothing was submitted." >&2; exit 1; fi
    n_queued=$(awk 'NF' <<< "${queued}" | wc -l)
    room=$(( limit - n_queued ))
    echo "Submit limit: ${limit} jobs per user (sacctmgr); ${n_queued} already queued, so room for ${room}; this run queues ${n} (array tasks + single jobs)"
    if (( n > room )); then
        per_block=$(( ARRAY_TASKS / (BLOCKS_NOW > 0 ? BLOCKS_NOW : 1) )); (( per_block > 0 )) || per_block=1
        fit=$(( room > 6 ? room - 6 : 0 ))
        echo "STOP: this run would queue ${n} jobs, more than the ${room} your submit limit leaves room for. Nothing was submitted." >&2
        if (( fit < per_block )); then
            echo "      Your queue is too full for even one dataset (${per_block} array tasks): wait for jobs to end, then run this again." >&2
        else
            echo "      Submit it in parts: add --max_tasks ${fit} to this command; once squeue no longer lists those jobs, submit the rest with:" >&2
            echo "          bash ${REPO}/simstudy/chain/submit.sh --resume --out ${OUT} --max_tasks ${fit}" >&2
            echo "      (or make the tasks longer and fewer: --target_min with --timing; each part ends with a summary of what is done so far)." >&2
        fi
        [[ "${RESUME}" == 1 || "${DRY_RUN}" == 1 ]] || echo "      The run directory ${OUT} was created and planned; submit it with --resume." >&2
        exit 1
    fi
}

# ---------------------------------------------------------------------------
# 2-3. The code snapshot and the plan
# ---------------------------------------------------------------------------
PLAN_RUN="${OUT}"; PLAN_CODE="${CODE}"; DRY_TMP=""
cleanup_dry() { if [[ -n "${DRY_TMP}" && -d "${DRY_TMP}" && "${DRY_TMP}" == */ss_dry_* ]]; then rm -rf "${DRY_TMP}"; fi; }
if [[ "${RESUME}" == 1 ]]; then
    [[ -s "${OUT}/config.tsv" && -d "${CODE}/simstudy" ]] || { echo "STOP: --resume: ${OUT} has no config.tsv or code/ (start a new run without --resume)" >&2; exit 1; }
    BACKEND_RUN="$(awk -F'\t' '$1 == "backend" {print $2}' "${OUT}/config.tsv")"
    if [[ "${BACKEND}" == slurm && "${BACKEND_RUN}" == slurm ]] && command -v squeue > /dev/null 2>&1; then
        LIVE="$(live_jobs | paste -sd' ' -)"
        if [[ -n "${LIVE}" ]]; then
            echo "STOP: --resume: jobs of this run are still queued or running: ${LIVE}" >&2
            echo "      Resubmitting now would run their tasks a second time. Wait until squeue no longer lists them, or cancel them first: scancel ${LIVE}" >&2
            exit 1
        fi
    fi
    echo "Resuming ${OUT} (design $(awk -F'\t' '$1 == "preset" {print $2}' "${OUT}/config.tsv")); its code snapshot: $(head -1 "${CODE}/VERSION" 2> /dev/null || echo unknown)"
    [[ "${DRY_RUN}" == 0 ]] || STAMP="dry_${STAMP}"
else
    if [[ -s "${OUT}/config.tsv" ]]; then
        echo "STOP: ${OUT} already holds a run (config.tsv). Use --resume to finish it, or --out <new directory>." >&2; exit 1
    fi
    INIT=(--action init --backend "${BACKEND}" --target_min "${TARGET_MIN}" --min_blocks "${MIN_BLOCKS}" "${LIMIT_ARGS[@]}")
    if [[ -n "${PRESET}" ]]; then INIT+=(--preset "${PRESET}"); else INIT+=(--design "${DESIGN}"); fi
    [[ -z "${SEED}" ]] || INIT+=(--seed "${SEED}")
    [[ -z "${GROUPS_SEL}" ]] || INIT+=(--method_groups "${GROUPS_SEL}")
    [[ -z "${METHODS}" ]] || INIT+=(--methods "${METHODS}")
    [[ -z "${TRAITS}" ]] || INIT+=(--traits "${TRAITS}")
    [[ -z "${TIMING}" ]] || INIT+=(--timing "${TIMING}")
    [[ -z "${KEEP_DATA}" ]] || INIT+=(--keep_data "${KEEP_DATA}")
    if [[ "${DRY_RUN}" == 1 ]]; then
        # planned in a temporary folder from the checkout's code, removed at the end: nothing is left behind
        DRY_TMP="$(mktemp -d "${TMPDIR:-/tmp}/ss_dry_XXXXXX")"; trap cleanup_dry EXIT
        PLAN_RUN="${DRY_TMP}"; PLAN_CODE="${REPO}"
        echo "[DRY-RUN] mkdir -p ${CODE}; cp -R ${REPO}/simstudy ${REPO}/bin ${REPO}/envs ${REPO}/envs.tsv ${CODE}/"
        Rscript "${REPO}/simstudy/chain/plan.R" "${INIT[@]}" --run_dir "${PLAN_RUN}"
    else
        if [[ -d "${CODE}" ]]; then
            echo "NOTE: ${OUT} holds an earlier submission that stopped before its plan was written; starting it again (its code/ is replaced)"
            rm -rf "${OUT:?}/code"
        fi
        echo "Run directory: ${OUT} (copying the code, then planning)"
        mkdir -p "${CODE}" "${OUT}/logs/slurm" "${OUT}/record"
        cp -R "${REPO}/simstudy" "${REPO}/bin" "${REPO}/envs" "${REPO}/envs.tsv" "${CODE}/"
        if [[ -s "${REPO}/VERSION" ]]; then
            cp "${REPO}/VERSION" "${CODE}/VERSION"          # running from a snapshot (the smoke job's tiny run): keep its record
        else
            {
                echo "commit $(cd "${REPO}" && git rev-parse HEAD 2>&1 || echo "(git rev-parse failed: exit $?)") on branch $(cd "${REPO}" && git rev-parse --abbrev-ref HEAD 2>&1 || echo "(failed: exit $?)"), copied $(date '+%F %T')"
                echo "uncommitted changes at copy time:"
                (cd "${REPO}" && git status --porcelain --untracked-files=no) 2>&1 || echo "(git status failed: exit $?; the commit line above is what is known)"
            } > "${CODE}/VERSION"
        fi
        # tests only (tests/chain/run_tests.sh): stand-ins for the other builders' entry points, laid over the snapshot
        if [[ -n "${SS_CHAIN_STUB_OVERLAY:-}" ]]; then
            [[ -d "${SS_CHAIN_STUB_OVERLAY}" ]] || { echo "STOP: SS_CHAIN_STUB_OVERLAY=${SS_CHAIN_STUB_OVERLAY} is not a directory" >&2; exit 1; }
            cp -R "${SS_CHAIN_STUB_OVERLAY}/." "${CODE}/simstudy/"
            echo "TEST STUBS laid over the snapshot from ${SS_CHAIN_STUB_OVERLAY}: this run's results are not real" | tee -a "${CODE}/VERSION"
        fi
        Rscript "${CODE}/simstudy/chain/plan.R" "${INIT[@]}" --run_dir "${OUT}" --code_version "${CODE}/VERSION"
        echo "Code snapshot: ${CODE} ($(head -1 "${CODE}/VERSION"))"
    fi
fi

ARRAY_MAX=1000
if [[ "${BACKEND}" == slurm ]] && command -v scontrol > /dev/null 2>&1; then
    m="$(scontrol show config | awk '$1 == "MaxArraySize" {print $3}')"
    [[ "$m" =~ ^[0-9]+$ ]] && (( m > 1 )) && ARRAY_MAX=$(( m - 1 ))
fi
[[ "${BACKEND}" == slurm ]] || ARRAY_MAX=1000000
PEND_OUT="$(Rscript "${PLAN_CODE}/simstudy/chain/plan.R" --action pending --run_dir "${PLAN_RUN}" --stamp "${STAMP}" --stages "${STAGES}" --max_tasks "${MAX_TASKS}" --array_max "${ARRAY_MAX}" "${LIMIT_ARGS[@]}")"
PEND_LINE="$(grep '^PENDING' <<< "${PEND_OUT}")"
BLOCKS_NOW="$(sed 's/.*blocks_now=\([0-9]*\).*/\1/' <<< "${PEND_LINE}")"
ARRAY_TASKS="$(sed 's/.*array_tasks=\([0-9]*\).*/\1/' <<< "${PEND_LINE}")"; N_JOBS="$(sed 's/.*jobs=\([0-9]*\).*/\1/' <<< "${PEND_LINE}")"; HELD="$(sed 's/.*held=\([0-9]*\).*/\1/' <<< "${PEND_LINE}")"
ARRAYS="${PLAN_RUN}/tasks/pending/${STAMP}.arrays.tsv"
[[ -s "${ARRAYS}" ]] || { echo "STOP: plan.R wrote no ${ARRAYS}" >&2; exit 1; }
# the plan rows, tab-separated: stage group chunk rows_file n_tasks cpus mem_mb time_min est_sec_max
mapfile -t PLAN < <(tail -n +2 "${ARRAYS}")
if [[ "${RESUME}" == 1 && "${DRY_RUN}" == 1 ]]; then DRY_PENDING="${OUT}/tasks/pending/${STAMP}"; fi
remove_dry_pending() { if [[ -n "${DRY_PENDING:-}" && "${DRY_PENDING}" == */tasks/pending/dry_* ]]; then rm -f "${DRY_PENDING}".*; fi; cleanup_dry; }
trap remove_dry_pending EXIT

# ---------------------------------------------------------------------------
# --backend local: the same stage script for every task, through xargs -P
# ---------------------------------------------------------------------------
if [[ "${BACKEND}" == local ]]; then
    if [[ "${DRY_RUN}" == 1 ]]; then
        for row in "${PLAN[@]}"; do
            IFS=$'\t' read -r st grp chunk rf nt cpus mem tmin _ <<< "${row}"
            echo "[DRY-RUN] local: stage ${st}$([[ "${grp}" == NA ]] || echo " ${grp}"): ${nt} task(s) with xargs -P ${WORKERS}: bash ${CODE}/simstudy/chain/stage.sh ${st} ${OUT} <task>"
        done
        echo "(dry run: nothing was created or run)"; exit 0
    fi
    # local: the R on PATH (already activated above when gwas-r exists); one thread per task, the workers fill the cores
    # SS_THREADS wins over SLURM_CPUS_PER_TASK in stage.sh; the Slurm variable is dropped as well, so a worker started
    # inside a Slurm job (the smoke job's tiny run) cannot read the whole allocation's cores as its own
    export SS_ACTIVATE=0 SS_LOG_TO_FILES=1 SS_THREADS=1 SS_WORKERS="${WORKERS}"
    unset SLURM_CPUS_PER_TASK
    FAILED_STAGES=(); SMOKE_OK=1; SUMMARISE_OK=1; T0=$(date +%s)
    for st in smoke simulate analyse meta summarise report collect; do
        has_stage "${st}" || continue
        TASKS=()
        for row in "${PLAN[@]}"; do
            IFS=$'\t' read -r pst grp chunk rf nt cpus mem tmin _ <<< "${row}"
            [[ "${pst}" == "${st}" ]] || continue
            if [[ "${rf}" == NA ]]; then TASKS+=(1); else mapfile -t -O "${#TASKS[@]}" TASKS < "${rf}"; fi
        done
        [[ ${#TASKS[@]} -gt 0 ]] || { echo "stage ${st}: nothing to run"; continue; }
        if [[ "${SMOKE_OK}" == 0 && "${st}" != collect ]]; then echo "stage ${st}: NOT run (the smoke stage failed)"; FAILED_STAGES+=("${st}"); continue; fi
        if [[ "${st}" == report && "${SUMMARISE_OK}" == 0 ]]; then echo "stage report: NOT run (the summarise stage failed)"; FAILED_STAGES+=(report); continue; fi
        W="${WORKERS}"; [[ "${st}" == smoke ]] && W=1
        t1=$(date +%s); status=0
        printf '%s\n' "${TASKS[@]}" | xargs -P "${W}" -I{} bash "${CODE}/simstudy/chain/stage.sh" "${st}" "${OUT}" {} > /dev/null || status=$?
        echo "stage ${st}: ${#TASKS[@]} task(s) in $(( $(date +%s) - t1 )) s with ${W} worker(s) (xargs status ${status}: 0 = every task succeeded); logs ${OUT}/logs/${st}/"
        if [[ "${status}" != 0 ]]; then
            FAILED_STAGES+=("${st}")
            [[ "${st}" == smoke ]] && SMOKE_OK=0
            [[ "${st}" == summarise ]] && SUMMARISE_OK=0
        fi
    done
    echo ""
    Rscript "${CODE}/simstudy/chain/run_record.R" --action status --run_dir "${OUT}"
    echo "Run directory: ${OUT}   ($(( $(date +%s) - T0 )) s)"
    (( HELD == 0 )) || echo "Not yet run: ${HELD} dataset(s) (--max_tasks ${MAX_TASKS}): bash ${REPO}/simstudy/chain/submit.sh --resume --backend local --out ${OUT}"
    if [[ ${#FAILED_STAGES[@]} -gt 0 ]]; then
        echo "FAILED stage(s): ${FAILED_STAGES[*]}. The table of what is not done: ${OUT}/record/failures.tsv (logs: ${OUT}/logs/<stage>/<task>.err)" >&2
        exit 1
    fi
    exit 0
fi

# ---------------------------------------------------------------------------
# 4-5. Slurm: the dependent arrays
# ---------------------------------------------------------------------------
command -v sbatch > /dev/null 2>&1 || [[ "${DRY_RUN}" == 1 ]] || { echo "STOP: sbatch not found (not on a Slurm login node?); use --backend local to run here" >&2; exit 1; }
check_submit_limit "$(( ARRAY_TASKS + N_JOBS - $(awk -F'\t' 'NR > 1 && $4 != "NA"' "${ARRAYS}" | wc -l) ))"
SITE_ARGS=(--parsable --partition="${SLURM_PARTITION}" --account="${SLURM_ACCOUNT}")
# the jobs get --export=ALL: an SS_THREADS of this shell would override each task's own SLURM_CPUS_PER_TASK in stage.sh
unset SS_THREADS
EXPORTS="ALL,SS_ACTIVATE=1,SS_LOG_TO_FILES=1"
JOBS=(); DRY_N=0
stop_after_refusal() {
    echo "STOP: sbatch refused $1 (its message is just above). Submitting stopped here; the jobs after it were not submitted." >&2
    if [[ ${#JOBS[@]} -gt 0 ]]; then
        echo "      Already queued for this run (also in ${OUT}/record/JOBS): ${JOBS[*]}" >&2
        echo "      Either cancel them and start again:  scancel ${JOBS[*]}" >&2
        echo "      or keep them and, once squeue no longer lists them:  bash ${REPO}/simstudy/chain/submit.sh --resume --out ${OUT}" >&2
    else
        echo "      Nothing was queued for this run." >&2
    fi
    exit 1
}
# submit NAME LABEL DEPENDENCY N_TASKS GROUP ROWS_FILE -- sbatch args...: sets JID; --dry_run prints the line instead
submit() {
    local name="$1" label="$2" dep="$3" nt="$4" grp="$5" rf="$6"; shift 7
    local args=("${SITE_ARGS[@]}" --job-name="${name}" "$@")
    if [[ "${DRY_RUN}" == 1 ]]; then
        DRY_N=$(( DRY_N + 1 )); JID="dry${DRY_N}"; printf '[DRY-RUN] sbatch'; printf ' %q' "${args[@]}"; printf '\n'
    else
        if ! JID="$(sbatch "${args[@]}")"; then stop_after_refusal "${label}"; fi
        JID="${JID%%;*}"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${label%% *}" "${JID}" "$([[ "${rf}" == NA ]] && echo - || echo "1-${nt}")" "${dep:--}" "${grp}" "${rf}" "${nt}" "$(date '+%F %T')" >> "${OUT}/record/JOBS"
    fi
    JOBS+=("${JID}")
}
join_ids() { local IFS=:; echo "$*"; }
STAGE_SH="${CODE}/simstudy/chain/stage.sh"
SMOKE_ID=""; SUMMARISE_ID=""; ARRAY_IDS=(); declare -A SIM_ID=() AN_IDS=()
[[ "${DRY_RUN}" == 1 ]] || mkdir -p "${OUT}/logs/slurm"
echo ""
for row in "${PLAN[@]}"; do
    IFS=$'\t' read -r st grp chunk rf nt cpus mem tmin _ <<< "${row}"
    rf_real="${rf/#${PLAN_RUN}/${OUT}}"
    COMMON=(--cpus-per-task="${cpus}" --mem="${mem}M" --time="$(hms "${tmin}")" --export="${EXPORTS}")
    DEP=""
    case "${st}" in
        smoke)
            submit ss_smoke "smoke job" "" 1 NA NA -- "${COMMON[@]}" --output="${OUT}/logs/slurm/smoke_%j.out" --error="${OUT}/logs/slurm/smoke_%j.err" "${STAGE_SH}" smoke "${OUT}" 1
            SMOKE_ID="${JID}"; echo "smoke:      job ${JID} (${cpus} cpus, --time $(hms "${tmin}"))" ;;
        simulate|analyse|meta)
            case "${st}" in
                simulate) [[ -z "${SMOKE_ID}" ]] || DEP="afterok:${SMOKE_ID}" ;;
                analyse)  if [[ -n "${SIM_ID[${chunk}]:-}" ]]; then DEP="aftercorr:${SIM_ID[${chunk}]}"; elif [[ -n "${SMOKE_ID}" ]]; then DEP="afterok:${SMOKE_ID}"; fi ;;
                meta)     if [[ -n "${AN_IDS[${chunk}]:-}" ]]; then DEP="aftercorr:${AN_IDS[${chunk}]}"; elif [[ -n "${SIM_ID[${chunk}]:-}" ]]; then DEP="aftercorr:${SIM_ID[${chunk}]}"; elif [[ -n "${SMOKE_ID}" ]]; then DEP="afterok:${SMOKE_ID}"; fi ;;
            esac
            name="ss_${st}"; [[ "${grp}" == NA ]] || name="ss_${grp}"
            A=("${COMMON[@]}" --array="1-${nt}%${THROTTLE}" --kill-on-invalid-dep=yes --output="${OUT}/logs/slurm/${name}_%A_%a.out" --error="${OUT}/logs/slurm/${name}_%A_%a.err")
            [[ -z "${DEP}" ]] || A+=(--dependency="${DEP}")
            submit "${name}" "${st} array$([[ "${grp}" == NA ]] || echo " ${grp}") (chunk ${chunk}, ${nt} tasks)" "${DEP}" "${nt}" "${grp}" "${rf_real}" -- "${A[@]}" "${STAGE_SH}" "${st}" "${OUT}" "@${rf_real}"
            ARRAY_IDS+=("${JID}")
            case "${st}" in
                simulate) SIM_ID[${chunk}]="${JID}" ;;
                analyse)  AN_IDS[${chunk}]="${AN_IDS[${chunk}]:+${AN_IDS[${chunk}]}:}${JID}" ;;
            esac
            printf '%-11s array %s, %s task(s), %s cpu(s), --mem %sM, --time %s, at most %s at once%s\n' "${name#ss_}:" "${JID}" "${nt}" "${cpus}" "${mem}" "$(hms "${tmin}")" "${THROTTLE}" "$([[ -z "${DEP}" ]] || echo ", ${DEP}")" ;;
        summarise)
            if [[ ${#ARRAY_IDS[@]} -gt 0 ]]; then DEP="afterany:$(join_ids "${ARRAY_IDS[@]}")"; elif [[ -n "${SMOKE_ID}" ]]; then DEP="afterany:${SMOKE_ID}"; fi
            A=("${COMMON[@]}" --output="${OUT}/logs/slurm/summarise_%j.out" --error="${OUT}/logs/slurm/summarise_%j.err"); [[ -z "${DEP}" ]] || A+=(--dependency="${DEP}")
            submit ss_summarise "summarise job" "${DEP}" 1 NA NA -- "${A[@]}" "${STAGE_SH}" summarise "${OUT}" 1
            SUMMARISE_ID="${JID}"; echo "summarise:  job ${JID} (runs when every array has ended, also after failures)" ;;
        report)
            if [[ -n "${SUMMARISE_ID}" ]]; then DEP="afterok:${SUMMARISE_ID}"; elif [[ ${#ARRAY_IDS[@]} -gt 0 ]]; then DEP="afterany:$(join_ids "${ARRAY_IDS[@]}")"; fi
            A=("${COMMON[@]}" --kill-on-invalid-dep=yes --output="${OUT}/logs/slurm/report_%j.out" --error="${OUT}/logs/slurm/report_%j.err"); [[ -z "${DEP}" ]] || A+=(--dependency="${DEP}")
            submit ss_report "report job" "${DEP}" 1 NA NA -- "${A[@]}" "${STAGE_SH}" report "${OUT}" 1
            echo "report:     job ${JID} (plots and REPORT.md, when the summary succeeded)" ;;
        collect)
            [[ ${#JOBS[@]} -eq 0 ]] || DEP="afterany:$(join_ids "${JOBS[@]}")"
            # shellcheck disable=SC2054  # END,FAIL is one sbatch value, not two array elements
            A=("${COMMON[@]}" --mail-type=END,FAIL --output="${OUT}/logs/slurm/collect_%j.out" --error="${OUT}/logs/slurm/collect_%j.err"); [[ -z "${DEP}" ]] || A+=(--dependency="${DEP}")
            [[ -z "${MAIL_TO}" ]] || A+=(--mail-user="${MAIL_TO}")
            submit ss_collect "collect job" "${DEP}" 1 NA NA -- "${A[@]}" "${STAGE_SH}" collect "${OUT}" 1
            echo "collect:    job ${JID} (the last job, runs whatever happened before: failure table, timings; mails END / FAIL to ${MAIL_TO:-the Slurm default address of your account})" ;;
    esac
done

echo ""
echo "=============================================="
if [[ ${#JOBS[@]} -gt 0 ]]; then echo "Jobs:          ${JOBS[*]}"; else echo "Jobs:          none (nothing left to run for the stages ${STAGES})"; fi
echo "Run directory: ${OUT}"
echo "Datasets:      ${BLOCKS_NOW} submitted now (${ARRAY_TASKS} array tasks)$( (( HELD == 0 )) || echo "; ${HELD} held back by --max_tasks ${MAX_TASKS}: once these jobs end, bash ${REPO}/simstudy/chain/submit.sh --resume --out ${OUT}")"
echo "Status:        bash ${REPO}/simstudy/chain/status.sh ${OUT}"
echo "Then:          ${OUT}/summary/*.tsv  ${OUT}/plots/  ${OUT}/report/REPORT.md"
echo "               ${OUT}/record/failures.tsv (what is not done and why)  ${OUT}/record/timing.tsv (for --timing of the next run)"
echo "Logs:          ${OUT}/logs/<stage>/<task>.out / .err   (Slurm's own: ${OUT}/logs/slurm/)"
echo "After a failure: bash ${REPO}/simstudy/chain/submit.sh --resume --out ${OUT}"
[[ "${DRY_RUN}" == 1 ]] && echo "(dry run: nothing was created or submitted)"
exit 0
