#!/bin/bash
# ============================================================================
# run_tests.sh: the tests of the chain (simstudy/chain/)
# ============================================================================
#   bash simstudy/tests/chain/run_tests.sh [--keep] [--only unit|cli|dry|slurm|local]
# Parts
#   unit    tests/test_chain_lib.R: the grid generator, the planner, the helpers
#   cli     command lines: --help, bad options, missing site file, shell syntax (and shellcheck when it is installed)
#   dry     --dry_run against stub sbatch / squeue / sacctmgr / scontrol on PATH: the dependency graph, array sizes,
#           array splitting, --max_tasks, the submit limit, and that nothing is created or submitted
#   slurm   a real submission to the stub sbatch, then every recorded job is RUN here by a small emulation of Slurm's
#           afterok / aftercorr / afterany rules (a planted failure included), then --resume
#   local   the tiny design end to end through --backend local: results, run record, status, failure table, resume,
#           keep_data = no, a method that throws
# The other builders' entry points (simulator, engine, meta methods, report) are replaced by the stand-ins in
# tests/chain/stubs/code, laid over the run's code snapshot (SS_CHAIN_STUB_OVERLAY), so these tests check the chain and
# nothing else. Slurm's commands are the stubs in tests/chain/stubs/bin. No job is ever submitted anywhere.
# Work files: $SS_TEST_TMP, else a new folder under TMPDIR; removed at the end unless --keep.
# Prints one line per check and "N passed, M failed"; exit 1 on any failure.
# ============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SSDIR="$(cd "${HERE}/../.." && pwd)"; CHAIN="${SSDIR}/chain"
KEEP=0; ONLY=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --keep) KEEP=1 ;;
        --only) ONLY="${2:?--only needs unit, cli, dry, slurm or local}"; shift ;;
        -h|--help) sed -n '2,20p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "ERROR: unknown option '$1' (see --help)" >&2; exit 2 ;;
    esac
    shift
done
case "${ONLY}" in ""|unit|cli|dry|slurm|local) ;; *) echo "ERROR: --only: unit, cli, dry, slurm or local" >&2; exit 2 ;; esac
command -v Rscript > /dev/null 2>&1 || { echo "ERROR: no Rscript on PATH" >&2; exit 1; }
if [[ -n "${SS_TEST_TMP:-}" ]]; then W="${SS_TEST_TMP}/chain_tests_$$"; mkdir -p "${W}"; else W="$(mktemp -d "${TMPDIR:-/tmp}/ss_chain_tests_XXXXXX")"; fi
cleanup() { if [[ "${KEEP}" == 0 && -n "${W}" && -d "${W}" && "${W}" == *chain_tests_* ]]; then rm -rf "${W}"; else echo "(work files kept: ${W})"; fi; }
trap cleanup EXIT
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset SLURM_JOB_ID SLURM_ARRAY_JOB_ID SLURM_ARRAY_TASK_ID SLURM_CPUS_PER_TASK SS_THROTTLE SS_EXT_THREADS MAIL_USER GWAS_SCRATCH GWAS_ENVS_DIR 2> /dev/null || true
NPASS=0; NFAIL=0
ok() { if [[ "$1" == 0 ]]; then NPASS=$(( NPASS + 1 )); echo "ok     $2"; else NFAIL=$(( NFAIL + 1 )); echo "FAIL   $2"; fi; }
# check "what" command...: passes when the command succeeds
check() { local what="$1"; shift; if "$@" > /dev/null 2>&1; then ok 0 "${what}"; else ok 1 "${what}"; fi; }
has() { grep -qE -- "$1" "$2"; }
count() { grep -cE -- "$1" "$2" || true; }
want() { [[ "${ONLY}" == "" || "${ONLY}" == "$1" ]]; }
STUBS="${HERE}/stubs/code"
# a home with a site file for the Slurm tests, and one without
mkdir -p "${W}/home" "${W}/nohome" "${W}/scratch" "${W}/envs"
cat > "${W}/home/gwas_site.sh" << SITE
export SLURM_PARTITION=stubpart
export SLURM_ACCOUNT=stubacct
export GWAS_SCRATCH=${W}/scratch
export GWAS_ENVS_DIR=${W}/envs
export GWAS_CONDA_MODULE=
SITE
slurm_env() { env HOME="${W}/home" PATH="${HERE}/stubs/bin:${PATH}" SS_STUB_DIR="$1" SS_CHAIN_STUB_OVERLAY="${STUBS}" "${@:2}"; }
local_env() { env HOME="${W}/nohome" SS_CHAIN_STUB_OVERLAY="${STUBS}" "$@"; }
SUBMIT="${CHAIN}/submit.sh"

# ----------------------------------------------------------------------------------------------------------------------
if want unit; then
    echo "== unit: tests/test_chain_lib.R"
    Rscript "${HERE}/test_chain_lib.R" > "${W}/unit.out" 2>&1; rc=$?
    tail -n 1 "${W}/unit.out"
    [[ "${rc}" == 0 ]] || grep -E '^FAIL|Error' "${W}/unit.out"
    up="$(sed -n 's/^\([0-9]*\) passed, \([0-9]*\) failed$/\1/p' "${W}/unit.out")"; uf="$(sed -n 's/^\([0-9]*\) passed, \([0-9]*\) failed$/\2/p' "${W}/unit.out")"
    if [[ -n "${up}" && -n "${uf}" ]]; then NPASS=$(( NPASS + up )); NFAIL=$(( NFAIL + uf )); else ok 1 "test_chain_lib.R reached its summary line"; fi
fi

# ----------------------------------------------------------------------------------------------------------------------
if want cli; then
    echo "== cli"
    for f in chain/submit.sh chain/submit_chain.sh chain/stage.sh chain/status.sh chain/smoke_tests.sh tests/chain/run_tests.sh tests/chain/stubs/bin/sbatch tests/chain/stubs/bin/squeue tests/chain/stubs/bin/sacctmgr tests/chain/stubs/bin/scontrol tests/chain/stubs/bin/sacct tests/chain/stubs/bin/sinfo; do
        check "bash -n ${f}" bash -n "${SSDIR}/${f}"
    done
    if command -v shellcheck > /dev/null 2>&1; then
        check "shellcheck (errors and warnings) on the chain's shell scripts" shellcheck -S warning -x "${CHAIN}/submit.sh" "${CHAIN}/stage.sh" "${CHAIN}/status.sh" "${CHAIN}/smoke_tests.sh" "${CHAIN}/submit_chain.sh"
    else
        echo "skip   shellcheck is not installed here: not run (bash -n only)"
    fi
    for f in submit.sh stage.sh status.sh smoke_tests.sh; do
        check "${f}: set -euo pipefail" grep -qE '^set -E?euo pipefail' "${CHAIN}/${f}"
    done
    # every rm -rf in the chain's scripts names a variable that is guarded (":?" or a pattern test on the same line or just before)
    bad=0
    while IFS= read -r line; do
        case "${line}" in *':?}'*|*'DRY_TMP'*|*'smoke_tiny'*) ;; *) bad=1; echo "       unguarded: ${line}" ;; esac
    done < <(grep -hE 'rm -rf' "${CHAIN}/submit.sh" "${CHAIN}/stage.sh" "${CHAIN}/status.sh" "${CHAIN}/smoke_tests.sh")
    ok "${bad}" "every rm -rf in the chain's scripts is on a guarded path"
    for f in submit.sh submit_chain.sh stage.sh status.sh smoke_tests.sh; do
        bash "${CHAIN}/${f}" --help > "${W}/help.out" 2>&1; rc=$?
        [[ "${rc}" == 0 && -s "${W}/help.out" ]]; ok $? "${f} --help: exit 0 with text"
    done
    for f in make_grid.R plan.R run_analyse.R run_meta.R run_record.R; do
        Rscript "${CHAIN}/${f}" --help > "${W}/help.out" 2>&1; rc=$?
        [[ "${rc}" == 0 ]] && has '--' "${W}/help.out"; ok $? "${f} --help: exit 0 with its options"
        Rscript "${CHAIN}/${f}" > "${W}/noarg.out" 2>&1; rc=$?
        [[ "${rc}" != 0 ]]; ok $? "${f} without options: fails"
    done
    python3 "${CHAIN}/rusage.py" "${W}/ru.txt" bash -c 'exit 7' > /dev/null 2>&1; rc=$?
    [[ "${rc}" == 7 ]] && has 'Maximum resident set size' "${W}/ru.txt"; ok $? "rusage.py passes the command's exit status on and writes the peak memory"
    local_env bash "${SUBMIT}" --frobnicate > "${W}/o" 2>&1; [[ $? == 2 ]]; ok $? "submit.sh: an unknown option is exit 2"
    local_env bash "${SUBMIT}" --backend local --out "${W}/x" > "${W}/o" 2>&1; [[ $? == 2 ]]; ok $? "submit.sh without --preset / --design is exit 2"
    local_env bash "${SUBMIT}" --preset nope --backend local --out "${W}/x" > "${W}/o" 2>&1; [[ $? == 2 ]] && has 'tiny' "${W}/o"; ok $? "submit.sh: an unknown preset is exit 2 and the presets are listed"
    local_env bash "${SUBMIT}" --preset tiny --backend cloud --out "${W}/x" > "${W}/o" 2>&1; [[ $? == 2 ]]; ok $? "submit.sh: an unknown backend is exit 2"
    local_env bash "${SUBMIT}" --preset tiny --resume --out "${W}/x" > "${W}/o" 2>&1; [[ $? == 2 ]]; ok $? "submit.sh: --resume with --preset is exit 2"
    local_env bash "${SUBMIT}" --preset tiny --backend local --only cook --out "${W}/x" > "${W}/o" 2>&1; [[ $? == 2 ]]; ok $? "submit.sh: an unknown stage is exit 2"
    local_env bash "${SUBMIT}" --resume --backend local --out "${W}/not_a_run" > "${W}/o" 2>&1; [[ $? == 1 ]] && has 'no config.tsv' "${W}/o"; ok $? "submit.sh --resume on a folder that is not a run: exit 1, says why"
    local_env bash "${SUBMIT}" --preset tiny > "${W}/o" 2>&1; [[ $? == 1 ]] && has 'gwas_site.sh is missing' "${W}/o"; ok $? "submit.sh (Slurm) without ~/gwas_site.sh: exit 1, names the file"
    mkdir -p "${W}/home2"; printf 'export SLURM_PARTITION=p\nexport GWAS_SCRATCH=%s\n' "${W}/scratch" > "${W}/home2/gwas_site.sh"
    env HOME="${W}/home2" bash "${SUBMIT}" --preset tiny > "${W}/o" 2>&1; [[ $? == 1 ]] && has 'not set: SLURM_ACCOUNT GWAS_ENVS_DIR GWAS_CONDA_MODULE' "${W}/o"; ok $? "submit.sh (Slurm) with an incomplete site file: exit 1, names the missing variables"
    local_env bash "${SUBMIT}" --preset tiny --backend local > "${W}/o" 2>&1; [[ $? == 1 ]] && has 'not set: GWAS_SCRATCH' "${W}/o"; ok $? "submit.sh --backend local without --out and without GWAS_SCRATCH: exit 1"
    [[ ! -e "${W}/x" ]]; ok $? "none of the refused command lines created a run directory"
    bash "${CHAIN}/stage.sh" cook "${W}" 1 > "${W}/o" 2>&1; [[ $? == 2 ]]; ok $? "stage.sh: an unknown stage is exit 2"
    bash "${CHAIN}/stage.sh" simulate "${W}/nohome" 1 > "${W}/o" 2>&1; [[ $? == 1 ]] && has 'not a run directory' "${W}/o"; ok $? "stage.sh on a folder that is not a run: exit 1"
    bash "${CHAIN}/status.sh" "${W}/nohome" > "${W}/o" 2>&1; [[ $? == 1 ]]; ok $? "status.sh on a folder that is not a run: exit 1"
    # O7: README "Run it" step 1 loads the conda module only when GWAS_CONDA_MODULE is not empty (submit.sh allows empty)
    ML="$(grep -E 'module load "\$GWAS_CONDA_MODULE"' "${SSDIR}/README.md")"
    [[ -n "${ML}" ]] && ! grep -E 'module load "\$GWAS_CONDA_MODULE"' "${SSDIR}/README.md" | grep -vq 'GWAS_CONDA_MODULE:-'; ok $? "README step 1: every 'module load \$GWAS_CONDA_MODULE' is guarded by a test for an empty value"
    env GWAS_CONDA_MODULE= bash -euc "module() { echo CALLED; exit 9; }; ${ML}" > "${W}/o" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && ! has CALLED "${W}/o"; ok $? "README step 1 with GWAS_CONDA_MODULE empty: module load is skipped, no error (set -eu)"
    env GWAS_CONDA_MODULE=conda/x bash -euc "module() { echo \"CALLED \$*\"; }; ${ML}" > "${W}/o" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && has 'CALLED load conda/x' "${W}/o"; ok $? "README step 1 with GWAS_CONDA_MODULE set: module load runs"
fi

# ----------------------------------------------------------------------------------------------------------------------
if want dry; then
    echo "== dry: --dry_run against the Slurm stubs"
    S="${W}/stub_dry"; mkdir -p "${S}"; D="${W}/dry.out"
    slurm_env "${S}" bash "${SUBMIT}" --preset tiny --dry_run --out "${W}/run_dry" --mail_user someone@example.org > "${D}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]]; ok $? "--dry_run (tiny, Slurm): exit 0"
    [[ ! -e "${W}/run_dry" ]]; ok $? "--dry_run creates no run directory"
    [[ ! -e "${S}/sbatch.log" ]]; ok $? "--dry_run never calls sbatch"
    [[ -z "$(find "${TMPDIR:-/tmp}" -maxdepth 1 -name 'ss_dry_*' -newer "${S}" 2> /dev/null)" ]]; ok $? "--dry_run removes its temporary plan"
    grep -E '^\[DRY-RUN\] sbatch' "${D}" > "${W}/dry.lines"
    [[ "$(wc -l < "${W}/dry.lines")" == 10 ]]; ok $? "--dry_run prints 10 sbatch lines: smoke, simulate, 4 analyse arrays, meta, summarise, report, collect"
    line() { sed -n "${1}p" "${W}/dry.lines"; }
    [[ "$(count '--partition=stubpart --account=stubacct' "${W}/dry.lines")" == 10 ]]; ok $? "every job carries the site's partition and account"
    [[ "$(count '--array=1-8%50' "${W}/dry.lines")" == 6 ]]; ok $? "six arrays of 8 tasks (4 cells x 2 blocks), throttled at 50"
    [[ "$(count '--kill-on-invalid-dep=yes' "${W}/dry.lines")" == 7 ]]; ok $? "the arrays and the report job are killed when their dependency can never be met"
    line 1 | grep -q -- '--job-name=ss_smoke' && ! line 1 | grep -q -- '--dependency'; ok $? "job 1: smoke, no dependency"
    line 2 | grep -q -- '--job-name=ss_simulate' && line 2 | grep -q -- '--dependency=afterok:dry1 '; ok $? "job 2: simulate array, afterok:smoke"
    a_ok=0; for i in 3 4 5 6; do line "${i}" | grep -q -- '--dependency=aftercorr:dry2 ' || a_ok=1; done
    ok "${a_ok}" "jobs 3-6: the analyse arrays, each aftercorr:simulate"
    line 3 | grep -q -- 'ss_engine_A' && line 4 | grep -q -- 'ss_engine_B' && line 5 | grep -q -- 'ss_cmp_r' && line 6 | grep -q -- 'ss_cmp_ext'; ok $? "one analyse array per method group: engine_A, engine_B, cmp_r, cmp_ext"
    line 7 | grep -q -- '--job-name=ss_meta' && line 7 | grep -q -- '--dependency=aftercorr:dry3:dry4:dry5:dry6 '; ok $? "job 7: meta array, aftercorr on every analyse array"
    line 8 | grep -q -- '--job-name=ss_summarise' && line 8 | grep -q -- '--dependency=afterany:dry2:dry3:dry4:dry5:dry6:dry7 '; ok $? "job 8: summarise, afterany on every array (runs after failures too)"
    line 9 | grep -q -- '--job-name=ss_report' && line 9 | grep -q -- '--dependency=afterok:dry8 '; ok $? "job 9: report, afterok:summarise"
    line 10 | grep -q -- '--job-name=ss_collect' && line 10 | grep -q -- '--dependency=afterany:dry1:dry2:dry3:dry4:dry5:dry6:dry7:dry8:dry9 '; ok $? "job 10: collect, afterany on every job before it"
    [[ "$(count '--mail-type' "${W}/dry.lines")" == 1 ]] && line 10 | grep -qE -- '--mail-type=END.{1,2}FAIL' && line 10 | grep -q -- '--mail-user=someone@example.org'; ok $? "mail only from the last job (collect), to --mail_user"
    line 6 | grep -q -- '--cpus-per-task=4' && [[ "$(grep -c -- '--cpus-per-task=1 ' "${W}/dry.lines")" == 7 ]]; ok $? "one core per task except cmp_ext (4) and the smoke and summarise jobs"
    [[ "$(grep -c -- 'SS_ACTIVATE=1' "${W}/dry.lines")" == 10 ]]; ok $? "every job activates its env (SS_ACTIVATE=1)"
    line 2 | grep -q -- "${W}/run_dry/code/simstudy/chain/stage.sh simulate ${W}/run_dry @${W}/run_dry/tasks/pending/"; ok $? "jobs run stage.sh from the run's code snapshot, with the run's own rows file"
    # hyphen spelling, --only, cmp_ext threads, throttle
    SS_THROTTLE=7 SS_EXT_THREADS=8 slurm_env "${S}" bash "${SUBMIT}" --preset tiny --dry-run --only analyse --method-groups engine_B,cmp_ext --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    grep -E '^\[DRY-RUN\] sbatch' "${D}" > "${W}/dry.lines"
    [[ "${rc}" == 0 && "$(wc -l < "${W}/dry.lines")" == 2 ]] && ! has '--dependency' "${W}/dry.lines"; ok $? "--dry-run --only analyse --method-groups engine_B,cmp_ext: two arrays, no dependency"
    [[ "$(count '--array=1-8%7' "${W}/dry.lines")" == 2 ]] && line 2 | grep -q -- '--cpus-per-task=8'; ok $? "SS_THROTTLE and SS_EXT_THREADS are honoured"
    SS_TIME_SIMULATE=0:45:00 SS_MEM_ANALYSE=3G slurm_env "${S}" bash "${SUBMIT}" --preset tiny --dry_run --stages simulate,analyse --out "${W}/run_dry" > "${D}" 2>&1
    grep -E '^\[DRY-RUN\] sbatch' "${D}" > "${W}/dry.lines"
    line 1 | grep -q -- '--time=0:45:00' && [[ "$(count '--mem=3072M' "${W}/dry.lines")" == 4 ]]; ok $? "SS_TIME_<STAGE> and SS_MEM_<STAGE> are honoured"
    # arrays split at the site's MaxArraySize, identically across stages
    SS_STUB_MAXARRAY=4 slurm_env "${S}" bash "${SUBMIT}" --preset tiny --dry_run --out "${W}/run_dry" > "${D}" 2>&1
    grep -E '^\[DRY-RUN\] sbatch' "${D}" > "${W}/dry.lines"
    [[ "$(wc -l < "${W}/dry.lines")" == 22 && "$(count '--array=1-3%50' "${W}/dry.lines")" == 12 && "$(count '--array=1-2%50' "${W}/dry.lines")" == 6 ]]; ok $? "MaxArraySize 4: 8 datasets become chunks of 3, 3, 2 in every stage (18 arrays)"
    line 9 | grep -q -- 'ss_engine_A' && line 9 | grep -q -- '--dependency=aftercorr:dry8 ' && line 13 | grep -q -- '--dependency=aftercorr:dry9:dry10:dry11:dry12 '; ok $? "each chunk's analyse arrays wait for the SAME chunk's simulate array, its meta array for its analyse arrays"
    # --max_tasks, the submit limit
    slurm_env "${S}" bash "${SUBMIT}" --preset tiny --dry_run --max_tasks 13 --out "${W}/run_dry" > "${D}" 2>&1
    [[ "$(count '--array=1-2%50' "${D}")" == 6 ]] && has '6 held back by --max_tasks' "${D}"; ok $? "--max_tasks 13: two whole datasets now (6 arrays of 2), the other six held for --resume"
    slurm_env "${S}" bash "${SUBMIT}" --preset tiny --dry_run --max_tasks 3 --out "${W}/run_dry" > "${D}" 2>&1; [[ $? != 0 ]]; ok $? "--max_tasks below one dataset's tasks is refused"
    SS_STUB_MAXSUBMIT=30 slurm_env "${S}" bash "${SUBMIT}" --preset tiny --dry_run --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    [[ "${rc}" == 1 ]] && has 'would queue 52 jobs' "${D}" && has '--max_tasks 24' "${D}" && ! has '^\[DRY-RUN\] sbatch' "${D}"; ok $? "a per-user submit limit of 30: STOP before any sbatch, 52 jobs counted, --max_tasks 24 suggested"
    SS_STUB_MAXSUBMIT=60 slurm_env "${S}" bash "${SUBMIT}" --preset tiny --dry_run --out "${W}/run_dry" > "${D}" 2>&1; [[ $? == 0 ]] && has 'room for 60' "${D}"; ok $? "a submit limit of 60 leaves room: goes on"
    # --timing sets --time and --mem
    printf 'stage\tmethod_group\ttask_key\tcell_id\tblock\tn\tk_anc\tm_all\tm_tested\treps\tcpus\twall_sec\tmax_rss_kb\texit\n' > "${W}/timing.tsv"
    printf 'simulate\tNA\tx\tc1\t1\t300\t3\t110\t50\t2\t1\t100\t1000000\t0\nanalyse\tengine_A\tx\tc1\t1\t300\t3\t110\t50\t2\t1\t3000\t4000000\t0\nmeta\tNA\tx\tc1\t1\t300\t3\t110\t50\t2\t1\t60\t500000\t0\n' >> "${W}/timing.tsv"
    slurm_env "${S}" bash "${SUBMIT}" --preset tiny --dry_run --method_groups engine_A --timing "${W}/timing.tsv" --target_min 30 --min_blocks 1 --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    grep -E '^\[DRY-RUN\] sbatch' "${D}" > "${W}/dry.lines"
    [[ "${rc}" == 0 ]] && has 'block size from' "${D}"; ok $? "--timing: the block size is set from the measured times"
    # 1500 s per replicate -> 1 replicate per dataset, 4 datasets per cell = 16 tasks; time = 2 x the slowest task + 10 min, the slowest
    # being the centre cell with its sweeps (1500 s x the sweep factor of engine_A: 85 calls / 21 ids with the robust ids); memory 1.5 x 3906 MB -> 6000
    line 3 | grep -q -- 'ss_engine_A' && line 3 | grep -q -- '--array=1-16%50' && line 3 | grep -q -- '--time=3:33:00' && line 3 | grep -q -- '--mem=6000M'; ok $? "--timing: 1500 s per replicate -> 1 replicate per dataset (16 tasks); --time 3:33:00 = twice the slowest task (the centre cell with its sweeps, 1500 s x 85/21) + 10 min; --mem 6000M"
    # O1: partition limits. The planner never asks for more than the partition gives; it splits replicates where that
    # makes a task fit, and stops, naming the cell, where one replicate does not fit.
    tdry() { slurm_env "${S}" "$@" bash "${SUBMIT}" --preset tiny --dry_run --method_groups engine_A --timing "${W}/timing.tsv" --target_min 30 --min_blocks 1 --out "${W}/run_dry" > "${D}" 2>&1; }
    maxtime() { grep -E '^\[DRY-RUN\] sbatch' "${D}" | grep -oE -- '--time=[0-9]+:[0-9]+:[0-9]+' | sed 's/--time=//' | awk -F: '{ m = $1 * 60 + $2; if (m > x) x = m } END { print x + 0 }'; }
    tdry SS_STUB_MAXTIME=3:00:00; rc=$?; grep -E '^\[DRY-RUN\] sbatch' "${D}" > "${W}/dry.lines"
    [[ "${rc}" == 0 ]] && has 'Partition limits: time 3:00:00 per job \(sinfo\)' "${D}" && [[ "$(maxtime)" == 180 ]] && line 3 | grep -q -- '--time=3:00:00'; ok $? "O1: sinfo time limit 3:00:00: no job asks for more; engine_A (estimate 3:33:00, fits with the margin) asks for 3:00:00"
    has 'NOTE: summarise: default --time 8:00:00 lowered' "${D}"; ok $? "O1: a stage without a measurement keeps its default time only up to the limit, and says so"
    tdry SS_STUB_MAXTIME=1:30:00; rc=$?
    [[ "${rc}" != 0 ]] && has 'do not fit the partition' "${D}" && has 'c00001 \(n 300, K 3\) engine_A: about 1.7 h' "${D}" && ! has '^\[DRY-RUN\] sbatch' "${D}"; ok $? "O1: time limit 1:30:00: STOP before any sbatch, naming the cell, the method group and the estimate of one replicate"
    tdry SS_STUB_MAXTIME=4-00:00:00 SS_STUB_MAXMEMPERNODE=4000; rc=$?
    [[ "${rc}" != 0 ]] && has 'memory 4000 MB' "${D}" && has 'engine_A: about .* and 3.8 GB for ONE replicate' "${D}" && ! has '^\[DRY-RUN\] sbatch' "${D}"; ok $? "O1: scontrol MaxMemPerNode 4000 MB < 1.1 x the 3906 MB estimate: STOP before any sbatch"
    tdry SS_STUB_MAXTIME=4-00:00:00 SS_STUB_MAXMEMPERNODE=4500; rc=$?; grep -E '^\[DRY-RUN\] sbatch' "${D}" > "${W}/dry.lines"
    [[ "${rc}" == 0 ]] && has 'memory 4500 MB per job \(scontrol MaxMemPerNode\)' "${D}" && line 3 | grep -q -- '--mem=4500M' && ! grep -qE -- '--mem=([5-9][0-9]{3}|[0-9]{5,})M' "${W}/dry.lines"; ok $? "O1: MaxMemPerNode 4500 MB: engine_A asks for 4500M, not 6000M; no job asks for more"
    tdry SS_STUB_MAXTIME=infinite SS_STUB_NODEMEM="64000 128000+"; grep -E '^\[DRY-RUN\] sbatch' "${D}" > "${W}/dry.lines"
    has 'memory 128000 MB per job \(sinfo' "${D}" && line 3 | grep -q -- '--time=3:33:00'; ok $? "O1: no MaxMemPerNode: the largest node of sinfo %m (128000+ read as 128000); an infinite time limit changes nothing"
    slurm_env "${S}" SS_STUB_SINFO_FAIL=1 bash "${SUBMIT}" --preset tiny --dry_run --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    [[ "${rc}" == 1 ]] && has 'STOP: sinfo could not report partition stubpart' "${D}" && ! has '^\[DRY-RUN\] sbatch' "${D}"; ok $? "O1: sinfo failing is a STOP (its limit is unknown), not a silent pass"
    cp "${W}/home/gwas_site.sh" "${W}/site_saved.sh"; printf 'export SLURM_MAX_TIME=0-03:00\nexport SLURM_MAX_MEM_MB=5000\n' >> "${W}/home/gwas_site.sh"
    tdry SS_STUB_MAXTIME=4-00:00:00; rc=$?; grep -E '^\[DRY-RUN\] sbatch' "${D}" > "${W}/dry.lines"
    cp "${W}/site_saved.sh" "${W}/home/gwas_site.sh"
    [[ "${rc}" == 0 ]] && has 'time 3:00:00 per job \(SLURM_MAX_TIME of' "${D}" && has 'memory 5000 MB per job \(SLURM_MAX_MEM_MB of' "${D}" && [[ "$(maxtime)" == 180 ]] && line 3 | grep -q -- '--mem=5000M'; ok $? "O1: SLURM_MAX_TIME / SLURM_MAX_MEM_MB of the site file (0-03:00 = 3 h) replace what sinfo reports"
    SS_TIME_ANALYSE=5:00:00 slurm_env "${S}" SS_STUB_MAXTIME=4:00:00 bash "${SUBMIT}" --preset tiny --dry_run --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    [[ "${rc}" != 0 ]] && has 'SS_TIME_ANALYSE asks for 5:00:00, the partition gives 4:00:00' "${D}" && ! has '^\[DRY-RUN\] sbatch' "${D}"; ok $? "O1: SS_TIME_ANALYSE above the partition limit: STOP naming the variable"
    slurm_env "${S}" SS_STUB_MAXTIME=3:00:00 bash "${SUBMIT}" --preset tiny --dry_run --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && [[ "$(maxtime)" == 180 ]] && has 'NOTE: analyse / cmp_ext: default --time 6:00:00 lowered' "${D}"; ok $? "O1: without timings: the default times are lowered to the limit with a NOTE"
    # a task of 4 replicates (--target_min 600) does not fit 3 hours (2 x 4 x 1500 s + 10 min); 3 replicates do -> 2 datasets
    slurm_env "${S}" SS_STUB_MAXTIME=3:00:00 bash "${SUBMIT}" --preset tiny --dry_run --method_groups engine_A --timing "${W}/timing.tsv" --target_min 600 --min_blocks 1 --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && has 'split into more datasets with fewer replicates each .*c00002 4 -> 3 per dataset' "${D}" && [[ "$(maxtime)" -le 180 ]]; ok $? "O1: a cell whose task would exceed the limit is split: 4 replicates per dataset -> 3 (2 datasets), same replicates in all"
    # the smoke design: estimates from the reference timing; its n 10,000 cells against a 2-day and a 4-hour limit
    slurm_env "${S}" bash "${SUBMIT}" --preset smoke --dry_run --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && has 'about [0-9]+ CPU-hours, slowest task c0000[36].b001.engine_[AB] about [0-9.]+ h \(scaled from the reference timing chain/timing_reference.tsv' "${D}" && ! has 'DEFAULT times' "${D}"; ok $? "smoke --dry_run: the CPU-hour estimate is scaled from the reference timing, not the default times"
    slurm_env "${S}" SS_STUB_MAXTIME=2-00:00:00 bash "${SUBMIT}" --preset smoke --dry_run --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && has 'c00003 2 -> 1 per dataset, c00006 2 -> 1 per dataset' "${D}" && has 'grid: 6 cells, 8 datasets' "${D}" && [[ "$(maxtime)" -le 2880 ]]; ok $? "O1: smoke under a 2-day limit: the two n 10,000 cells become 2 datasets of 1 replicate; no job asks for more than 2 days"
    slurm_env "${S}" SS_STUB_MAXTIME=4:00:00 bash "${SUBMIT}" --preset smoke --dry_run --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    [[ "${rc}" != 0 ]] && has 'c00003 \(n 10000, K 3\) engine_A: about [0-9.]+ h' "${D}" && has 'c00006 \(n 10000' "${D}" && ! has '^\[DRY-RUN\] sbatch' "${D}"; ok $? "O1: smoke under a 4-hour limit: STOP before any sbatch, naming the n 10,000 cells and their estimate"
    # stage 1 plans from the same reference timing (before, with no timing, its n 10,000 cells were sized at the 4 h default)
    slurm_env "${S}" SS_STUB_MAXTIME=2-00:00:00 bash "${SUBMIT}" --preset stage1 --dry_run --out "${W}/run_dry" > "${D}" 2>&1; rc=$?
    [[ "${rc}" != 0 ]] && has 'c00171 \(n 10000, K 3\) engine_B: about [0-9.]+ h' "${D}" && has 'c00172 \(n 10000' "${D}" && has 'scaled from the reference timing chain/timing_reference.tsv' "${D}" && ! has '^\[DRY-RUN\] sbatch' "${D}"; ok $? "stage1 under a 2-day limit: estimates from the reference timing; STOP naming the n 10,000 cells (c00171, c00172)"
    [[ ! -e "${S}/sbatch.log" && ! -e "${W}/run_dry" ]]; ok $? "after every dry run: still nothing submitted, nothing created"
fi

# ----------------------------------------------------------------------------------------------------------------------
# A small emulation of Slurm for the stub's recorded jobs: run_jobs <stub dir> <first id> <last id> runs each job's
# command here (array tasks one by one, SLURM_ARRAY_TASK_ID set) and applies its dependency: afterok (every task of the
# named jobs exited 0), aftercorr (task i of every named job exited 0), afterany (always). A job or task whose
# dependency fails is not run and counts as failed (what --kill-on-invalid-dep=yes does). Exit statuses: <stub>/rc/<id>.<i>
run_jobs() {
    local s="$1" first="$2" last="$3" id n dep kind ids cmd i runit d rc a
    mkdir -p "${s}/rc"
    for (( id = first; id <= last; id++ )); do
        [[ -s "${s}/job_${id}.args" ]] || continue
        n=1; dep=""; cmd=()
        while IFS= read -r a; do
            case "${a}" in
                --array=*) n="${a#--array=1-}"; n="${n%%%*}" ;;
                --dependency=*) dep="${a#--dependency=}" ;;
                --*) ;;
                *) cmd+=("${a}") ;;
            esac
        done < "${s}/job_${id}.args"
        kind="${dep%%:*}"; ids="${dep#*:}"
        for (( i = 1; i <= n; i++ )); do
            runit=1
            if [[ -n "${dep}" ]]; then
                for d in ${ids//:/ }; do
                    case "${kind}" in
                        afterok) if grep -qvx 0 "${s}"/rc/"${d}".* 2> /dev/null; then runit=0; fi ;;
                        aftercorr) [[ "$(cat "${s}/rc/${d}.${i}" 2> /dev/null)" == 0 ]] || runit=0 ;;
                        afterany) ;;
                    esac
                done
            fi
            if [[ "${runit}" == 1 ]]; then
                rc=0
                env SLURM_ARRAY_JOB_ID="${id}" SLURM_JOB_ID="${id}" SLURM_ARRAY_TASK_ID="${i}" SS_ACTIVATE=0 SS_LOG_TO_FILES=1 SS_STUB_FAIL_SIM="${SS_STUB_FAIL_SIM:-}" bash "${cmd[@]}" > /dev/null 2>&1 || rc=$?
            else rc=-1; fi
            echo "${rc}" > "${s}/rc/${id}.${i}"
        done
    done
}
if want slurm; then
    echo "== slurm: a submission to the stub sbatch, its jobs run here under afterok / aftercorr / afterany"
    S="${W}/stub_slurm"; mkdir -p "${S}"; R="${W}/run_slurm"; O="${W}/slurm.out"
    slurm_env "${S}" bash "${SUBMIT}" --preset tiny --method_groups engine_A,cmp_r --traits quant,tte --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]]; ok $? "submission to the stub sbatch: exit 0"
    [[ "$(wc -l < "${S}/sbatch.log")" == 8 && "$(wc -l < "${R}/record/JOBS")" == 8 ]]; ok $? "8 jobs submitted and recorded in record/JOBS (smoke, simulate, 2 analyse arrays, meta, summarise, report, collect)"
    [[ -s "${R}/code/simstudy/chain/stage.sh" && -s "${R}/code/bin/activate_env.sh" && -s "${R}/code/envs.tsv" && -s "${R}/code/VERSION" ]]; ok $? "the code snapshot holds simstudy/, bin/, envs.tsv and its VERSION"
    has '^commit [0-9a-f]{40} ' "${R}/code/VERSION"; ok $? "code/VERSION records the commit"
    awk -F'\t' '$1 == "meta" && $4 == "aftercorr:1003:1004" { f = 1 } END { exit !f }' "${R}/record/JOBS"; ok $? "record/JOBS: the meta array waits (aftercorr) for both analyse arrays"
    grep -qx -- '--dependency=afterany:1001:1002:1003:1004:1005:1006:1007' "${S}/job_1008.args"; ok $? "the collect job waits (afterany) for every job of the run"
    # run the chain with one planted simulate failure: dataset c00002.b001 (task 3)
    SS_STUB_FAIL_SIM=c00002.b001 run_jobs "${S}" 1001 1008
    [[ "$(cat "${S}/rc/1001.1")" == 0 ]]; ok $? "the smoke job passes (tests + the tiny design end to end inside it would run on a real design; tiny runs the tests only)"
    [[ "$(cat "${S}/rc/1002.3")" != 0 && "$(grep -lx 0 "${S}"/rc/1002.* | wc -l)" == 7 ]]; ok $? "simulate: 7 tasks done, the planted failure exits non-zero"
    [[ "$(cat "${S}/rc/1003.3")" == -1 && "$(cat "${S}/rc/1004.3")" == -1 && "$(cat "${S}/rc/1005.3")" == -1 ]]; ok $? "aftercorr: the failed dataset's analyse and meta tasks are not run; the others are"
    [[ "$(grep -lx 0 "${S}"/rc/1003.* | wc -l)" == 7 && "$(grep -lx 0 "${S}"/rc/1005.* | wc -l)" == 7 ]]; ok $? "the 7 other datasets go through analyse and meta"
    [[ "$(cat "${S}/rc/1006.1")" == 0 && "$(cat "${S}/rc/1007.1")" == 0 && "$(cat "${S}/rc/1008.1")" == 0 ]]; ok $? "summarise, report and collect run although a task failed"
    F="${R}/record/failures.tsv"
    [[ -s "${F}" && "$(( $(wc -l < "${F}") - 1 ))" == 4 ]]; ok $? "record/failures.tsv lists 4 tasks: the failed simulate task and the 3 that waited for it"
    awk -F'\t' '$1 == "simulate" && $3 == "c00002.b001" && $7 == "failed" && $8 == 1 { f = 1 } END { exit !f }' "${F}" && has 'planted failure' "${F}"; ok $? "the failure table gives the failed task's exit status and the last line of its log"
    [[ "$(awk -F'\t' '$7 == "pending" && $10 ~ /never started/' "${F}" | wc -l)" == 3 ]]; ok $? "the failure table says the downstream tasks never started"
    slurm_env "${S}" bash "${CHAIN}/status.sh" "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && grep -Eq '^simulate +8 +7 +0 +1 +0' "${O}" && grep -Eq '^analyse +16 +14 +0 +0 +2' "${O}" && grep -Eq '^meta +8 +7 +0 +0 +1' "${O}"; ok $? "status.sh: simulate 7 done 1 failed; analyse 14 done 2 pending; meta 7 done 1 pending"
    has 'Jobs of this run still in the queue: none' "${O}"; ok $? "status.sh reads the queue (stub squeue) for the run's job ids"
    [[ -s "${R}/record/timing.tsv" ]] && awk -F'\t' 'NR > 1 && $1 == "analyse" && $12 > 0 && $13 > 0 { n++ } END { exit !(n == 14) }' "${R}/record/timing.tsv"; ok $? "record/timing.tsv: wall time and peak memory of the 14 finished analyse tasks"
    awk -F'\t' '$1 == "job_id" && $2 == "1003" { a = 1 } $1 == "array_task" && $2 == "1" { b = 1 } $1 == "exit" && $2 == "0" { c = 1 } END { exit !(a && b && c) }' "${R}/record/tasks/analyse/c00001.b001.engine_A.tsv"; ok $? "a task's record holds its Slurm job id, array task, and exit status"
    # --resume is refused while a job of the run is in the queue
    echo 1005 > "${S}/squeue.txt"
    slurm_env "${S}" bash "${SUBMIT}" --resume --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 1 ]] && has 'still queued or running: 1005' "${O}" && [[ "$(wc -l < "${S}/sbatch.log")" == 8 ]]; ok $? "--resume while job 1005 is still queued: refused, nothing submitted"
    SS_STUB_SQUEUE_FAIL=1 slurm_env "${S}" bash "${SUBMIT}" --resume --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 1 ]] && has 'squeue failed' "${O}" && [[ "$(wc -l < "${S}/sbatch.log")" == 8 ]]; ok $? "--resume when squeue fails: refused (a check that cannot run is not a pass)"
    rm -f "${S}/squeue.txt"
    # --resume: only the failed dataset comes back
    slurm_env "${S}" bash "${SUBMIT}" --resume --dry_run --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 && "$(wc -l < "${S}/sbatch.log")" == 8 && -z "$(ls "${R}/tasks/pending" | grep '^dry_' || true)" ]]; ok $? "--resume --dry_run: submits nothing and leaves no file in the run directory"
    [[ "$(count '^\[DRY-RUN\] sbatch' "${O}")" == 7 && "$(count '--array=1-1%50' "${O}")" == 4 ]] && ! has 'ss_smoke' "${O}"; ok $? "--resume --dry_run: 4 arrays of ONE task (the failed dataset), no smoke job, then summarise, report, collect"
    slurm_env "${S}" bash "${SUBMIT}" --resume --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 && "$(wc -l < "${S}/sbatch.log")" == 15 ]]; ok $? "--resume: 7 more jobs submitted"
    RF="$(sed -n 's/^@//p' "${S}/job_1009.args")"
    [[ "$(cat "${RF}")" == 3 ]]; ok $? "the resubmitted simulate array holds exactly task 3 (c00002.b001)"
    run_jobs "${S}" 1009 1015
    [[ -z "$(grep -Lx 0 "${S}"/rc/1009.* "${S}"/rc/101[0-5].*)" ]]; ok $? "every resubmitted task exits 0"
    slurm_env "${S}" bash "${CHAIN}/status.sh" "${R}" > "${O}" 2>&1
    grep -Eq '^all +36 +36 +0 +0 +0' "${O}"; ok $? "status.sh after the resume: 36 of 36 tasks done"
    [[ "$(( $(wc -l < "${R}/record/failures.tsv") - 1 ))" == 0 ]]; ok $? "the failure table is now empty"
    n1="$(stat -c %Y "${R}/results/c00001/b001/engine_A.results.tsv.gz")"
    slurm_env "${S}" bash "${SUBMIT}" --resume --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 && "$(wc -l < "${S}/sbatch.log")" == 18 ]] && ! has '--array' "${S}/job_1016.args"; ok $? "a second --resume: no array left, only summarise, report and collect"
    run_jobs "${S}" 1016 1018
    [[ "$(stat -c %Y "${R}/results/c00001/b001/engine_A.results.tsv.gz")" == "${n1}" ]]; ok $? "finished results are not written again"
    # sbatch refuses part-way
    S2="${W}/stub_refuse"; mkdir -p "${S2}"
    SS_STUB_SBATCH_FAIL_AT=3 slurm_env "${S2}" bash "${SUBMIT}" --preset tiny --method_groups engine_A --out "${W}/run_refuse" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 1 ]] && has 'sbatch refused' "${O}" && has 'scancel 1001 1002' "${O}" && [[ "$(wc -l < "${W}/run_refuse/record/JOBS")" == 2 ]]; ok $? "sbatch refusing the third job: stops at once, lists the two queued ids and the scancel line"
    # a real submission never calls sacct, and the task under @rows needs its array index
    [[ ! -e "${S}/sacct.calls" ]]; ok $? "the chain never called sacct"
    env -u SLURM_ARRAY_TASK_ID bash "${R}/code/simstudy/chain/stage.sh" simulate "${R}" "@${RF}" > "${O}" 2>&1; [[ $? != 0 ]] && has 'SLURM_ARRAY_TASK_ID' "${O}"; ok $? "stage.sh @rows-file outside an array task fails and says why"
fi

# ----------------------------------------------------------------------------------------------------------------------
if want local; then
    echo "== local: the tiny design end to end on this machine"
    R="${W}/run_local"; O="${W}/local.out"
    mkdir -p "${W}/tmpd"
    SS_STUB_FAIL_METHOD=eng.strat.spa local_env TMPDIR="${W}/tmpd" bash "${SUBMIT}" --preset tiny --backend local --workers 4 --method_groups engine_A,engine_B --traits quant,binary --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]]; ok $? "tiny, --backend local --workers 4: exit 0"
    [[ "${rc}" == 0 ]] || tail -n 30 "${O}"
    grep -Eq '^all +36 +36 +0 +0 +0' "${O}"; ok $? "all 36 tasks done (smoke, 8 simulate, 16 analyse, 8 meta, summarise, report, collect)"
    [[ "$(ls "${R}"/data/c*/b*/_DONE | wc -l)" == 8 && "$(ls "${R}"/results/c*/b*/*.results.tsv.gz | wc -l)" == 24 && "$(ls "${R}"/results/c*/b*/*.calls.tsv | wc -l)" == 24 ]]; ok $? "8 datasets; a result table and a calls table per dataset and group, and for the meta layer"
    [[ -s "${R}/summary/type1.tsv" || -e "${R}/summary/type1.tsv" ]] && [[ -s "${R}/report/REPORT.md" ]]; ok $? "summary tables and report/REPORT.md are there"
    Rscript "${SSDIR}/tests/contract_test.R" --run_dir "${R}" > "${W}/contract.out" 2>&1; rc=$?
    [[ "${rc}" == 0 ]]; ok $? "tests/contract_test.R --run_dir: $(tail -n 1 "${W}/contract.out")"
    C="${R}/results/c00001/b001/engine_A.calls.tsv"
    awk -F'\t' '$4 == "eng.strat.spa" && $8 ~ /^failed:planted method failure/ { n++ } END { exit !(n == 4) }' "${C}"; ok $? "a method that throws is recorded as failed:<reason> for each of its 4 calls, and the task still finishes"
    awk -F'\t' 'NR > 1 && $4 ~ /#c1.5$/ { n++ } END { exit !(n > 0) }' "${C}"; ok $? "the centre cell also ran the rule-cutoff sweeps (method ids <id>#<tag>)"
    ! grep -q '#' "${R}/results/c00002/b001/engine_A.calls.tsv"; ok $? "a cell outside the design's sweeps setting ran no sweep"
    awk -F'\t' 'NR > 1 && $5 == "tte"' "${C}" | grep -q . && rc=1 || rc=0; ok "${rc}" "--traits quant,binary: no call for another trait"
    M="${R}/results/c00001/b001/meta.calls.tsv"
    awk -F'\t' '$4 == "meta.fe@eng.strat.base" && $8 == "ok" { a = 1 } $4 == "meta.megare2@eng.strat.melded" && $8 == "ok" { b = 1 } $4 == "meta.re2@eng.strat.spa" && $8 ~ /^failed:upstream_failed/ { c = 1 } END { exit !(a && b && c) }' "${M}"
    ok $? "meta layer: meta.fe@<strat>, meta.megare2 with its pooled partner, and a recorded status where the upstream method failed"
    awk -F'\t' '$4 ~ /^meta.mrmega@/ && $8 == "not_installed" { n++ } $4 ~ /^meta.mrmega@/ && $8 != "not_installed" && $8 != "not_applicable" && $8 !~ /^failed:upstream/ { bad = 1 } END { exit !(n > 0 && !bad) }' "${M}"; ok $? "a meta method whose program is not installed is recorded not_installed (or not_applicable, or its upstream failure), never dropped"
    [[ "$(awk -F'\t' 'NR > 1' "${R}/record/failures.tsv" | wc -l)" == 0 ]]; ok $? "record/failures.tsv is empty"
    [[ -z "$(find "${W}/tmpd" -mindepth 1 -maxdepth 1 -name 'ss_*')" ]]; ok $? "analyse tasks leave no scratch folder (ss_<task>_<pid>) in TMPDIR (top-level on.exit never ran; an exit finalizer does)"
    for f in run.tsv software.tsv applicability.tsv software.smoke.tsv smoke.tsv timing.tsv status.tsv contract_check.txt; do [[ -s "${R}/record/${f}" ]] || { echo "       missing record/${f}"; false; }; done; ok $? "the run record: run.tsv, software.tsv, applicability.tsv, software.smoke.tsv, timing.tsv, status.tsv, contract_check.txt"
    awk -F'\t' '$1 == "wall_sec" && $2 > 0 { a = 1 } $1 == "max_rss_kb" && $2 > 0 { b = 1 } $1 == "seed" && $2 > 0 { c = 1 } $1 == "R_version" { d = 1 } $1 == "input_hash" { e = 1 } END { exit !(a && b && c && d && e) }' "${R}/record/tasks/simulate/c00003.b002.tsv"
    ok $? "a task record: wall time, peak memory, seed, R version, input hash"
    awk -F'\t' '$1 == "test_stubs" && $2 == "yes" { f = 1 } END { exit !f }' "${R}/record/run.tsv"; ok $? "record/run.tsv says that this run used the test stand-ins"
    [[ -s "${R}/logs/analyse/c00001.b001.engine_A.out" && -s "${R}/logs/analyse/c00001.b001.engine_A.err" ]]; ok $? "one log pair per task, named by the task"
    has 'engine null cache .*/cache/c00001/b001' "${R}/logs/analyse/c00001.b001.engine_A.err" && has 'engine null cache .*/cache/c00001/b001' "${R}/logs/analyse/c00001.b001.engine_B.err"; ok $? "both engine groups of a dataset use its disk null cache <run>/cache/<cell>/b<BBB>"
    # The stub engine overlay writes rule_other "stub=1;features=..." and has no null model, so the
    # null_cache=fit|memory|disk tag cannot appear here; tests/engine/test_engine.R checks that tag on
    # the real engine. What this run can check is that the rows came from the stand-in, not a real fit.
    [[ "$(zcat "${R}/results/c00001/b001/engine_B.results.tsv.gz" | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "rule_other") c = i; next } c && $c ~ /^stub=1;features=/ { n++ } END { print n + 0 }')" -gt 0 ]]; ok $? "engine rows in this run come from the stub engine (rule_other stub=1; the real engine's null_cache tag is tested in test_engine.R)"
    [[ -z "$(find "${R}/cache" -mindepth 1 2> /dev/null)" ]] && has 'removed the engine null cache of c00001.b001' "${R}/logs/meta/c00001.b001.err"; ok $? "meta removes the block's engine null cache (and the emptied folders) once every analysis of the block is done"
    # resume with nothing to do: fast, block stages untouched
    n1="$(stat -c %Y "${R}/results/c00001/b001/engine_A.results.tsv.gz")"
    local_env bash "${SUBMIT}" --resume --backend local --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && has 'this submission: 0 dataset' "${O}" && [[ "$(stat -c %Y "${R}/results/c00001/b001/engine_A.results.tsv.gz")" == "${n1}" ]]; ok $? "--resume on a finished run: no dataset resubmitted, results untouched"
    # an output that changed, or a marker from other inputs, is run again
    rm -f "${R}/results/c00003/b001/engine_B.results.tsv.gz"
    sed -i 's/^input_hash\t.*/input_hash\tsomething_else/' "${R}/done/meta/c00004.b002.done"
    local_env bash "${SUBMIT}" --resume --backend local --stages analyse,meta,collect --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && has 'to do: simulate 0, analyse 1, meta 2 task' "${O}" && [[ -s "${R}/results/c00003/b001/engine_B.results.tsv.gz" ]]; ok $? "--resume reruns a task whose output is gone, the meta task that read it, and a task whose marker has another input hash (and only those)"
    has 'already done' "${R}/logs/analyse/c00003.b001.engine_A.err"; ok $? "a finished task of a resubmitted dataset exits at once (\"already done\")"
    # O5: a meta result is stale once an analyse result file it read is gone or written again
    rm -f "${R}/results/c00002/b001/engine_A.results.tsv.gz"
    local_env bash "${SUBMIT}" --resume --backend local --dry_run --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && has 'to do: simulate 0, analyse 1, meta 1 task' "${O}"; ok $? "O5: an analyse result file deleted after meta ran: --resume plans that analysis AND the block's meta task"
    local_env bash "${SUBMIT}" --resume --backend local --stages analyse,meta --out "${R}" > "${O}" 2>&1; rc=$?
    local_env bash "${SUBMIT}" --resume --backend local --dry_run --out "${R}" > "${O}" 2>&1
    [[ "${rc}" == 0 ]] && has 'to do: simulate 0, analyse 0, meta 0 task' "${O}"; ok $? "O5: after the rerun of both, nothing is left to do"
    touch -d '2001-01-01 00:00:00' "${R}/results/c00001/b002/engine_B.results.tsv.gz"
    local_env bash "${SUBMIT}" --resume --backend local --dry_run --out "${R}" > "${O}" 2>&1
    has 'to do: simulate 0, analyse 0, meta 1 task' "${O}"; ok $? "O5: an analyse result written again (other modification time, analysis still done): its block's meta task is pending"
    awk -F'\t' '$1 == "upstream_fp" && length($2) == 32 { f = 1 } END { exit !f }' "${R}/done/meta/c00001.b001.done"; ok $? "O5: the meta done marker carries the fingerprint of the result files it read (upstream_fp)"
    local_env bash "${SUBMIT}" --resume --backend local --stages meta --out "${R}" > /dev/null 2>&1
    # O4: a grid edited after planning is refused on --resume, nothing run
    cp "${R}/grid.tsv" "${W}/grid.planned"
    awk -F'\t' 'BEGIN { OFS = "\t" } NR == 1 { for (i = 1; i <= NF; i++) if ($i == "n") c = i } NR > 1 && $1 == "c00001" { $c = $c + 1 } { print }' "${W}/grid.planned" > "${R}/grid.tsv"
    ! cmp -s "${W}/grid.planned" "${R}/grid.tsv"; ok $? "O4 setup: n of c00001 changed by hand in grid.tsv"
    local_env bash "${SUBMIT}" --resume --backend local --dry_run --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" != 0 ]] && has 'is not the grid this run was planned with' "${O}" && ! has 'to do:' "${O}"; ok $? "O4: --resume --dry_run with an edited grid.tsv STOPS and says why (no plan, no silent reuse)"
    local_env bash "${SUBMIT}" --resume --backend local --stages collect --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" != 0 ]] && has 'is not the grid this run was planned with' "${O}"; ok $? "O4: --resume (not dry) with an edited grid.tsv STOPS too"
    cp "${W}/grid.planned" "${R}/grid.tsv"
    local_env bash "${SUBMIT}" --resume --backend local --dry_run --out "${R}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && has 'to do: simulate 0, analyse 0, meta 0 task' "${O}"; ok $? "O4: the planned grid put back: --resume goes on, nothing to do"
    # a planted failure: exit 1, failure table, then resume
    R2="${W}/run_fail"
    SS_STUB_FAIL_SIM=c00001.b002 local_env bash "${SUBMIT}" --preset tiny --backend local --workers 4 --stages simulate,analyse,meta,summarise,report,collect --method_groups cmp_r --traits quant --out "${R2}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 1 ]] && has 'FAILED stage\(s\): simulate analyse meta' "${O}"; ok $? "a failing simulate task: submit.sh exits 1 and names the stages with failures"
    [[ "$(awk -F'\t' '$7 == "failed"' "${R2}/record/failures.tsv" | wc -l)" == 3 ]] && has 'the dataset of c00001.b002.cmp_r is not there' "${R2}/record/failures.tsv"; ok $? "failures.tsv: the simulate task and the analyse and meta tasks that needed its dataset, each with its reason"
    [[ -s "${R2}/report/REPORT.md" ]]; ok $? "summary and report are still written from the datasets that worked"
    local_env bash "${SUBMIT}" --resume --backend local --workers 4 --out "${R2}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 ]] && grep -Eq '^all +28 +28 +0 +0 +0' "${O}" && [[ "$(awk -F'\t' 'NR > 1' "${R2}/record/failures.tsv" | wc -l)" == 0 ]]; ok $? "--resume (all stages) finishes it: 28 of 28 done, the failure table empty"
    # every comparator call carries a status, and a tool missing here is not_installed (an installed one, e.g. GENESIS
    # in the R environment, may be ok: the check does not depend on what this machine has)
    awk -F'\t' '$4 ~ /^cmp\./ { n++; if ($8 == "" || $8 == "NA") bad = 1; if ($8 == "not_installed") ni++ } END { exit !(n > 0 && ni > 0 && !bad) }' "${R2}/results/c00001/b001/cmp_r.calls.tsv"; ok $? "comparators without code or software here are recorded (not_installed / not_applicable / failed:not_implemented), none lost"
    # keep_data = no
    R3="${W}/run_release"
    local_env bash "${SUBMIT}" --preset tiny --backend local --workers 4 --stages simulate,analyse,meta,collect --method_groups engine_A --traits quant --keep_data no --out "${R3}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 && -z "$(ls "${R3}"/data/c*/b*/hap_*.bin 2> /dev/null)" && "$(ls "${R3}"/done/simulate/*.released | wc -l)" == 8 && "$(ls "${R3}"/data/c*/b*/samples.tsv | wc -l)" == 8 ]]; ok $? "--keep_data no: the haplotype files are deleted once a dataset is analysed, its small tables stay"
    grep -Eq '^simulate +8 +8 +0 +0 +0' "${O}"; ok $? "released datasets still count as done"
    local_env bash "${SUBMIT}" --resume --backend local --stages simulate,analyse,meta,collect --out "${R3}" > "${O}" 2>&1
    has 'this submission: 0 dataset' "${O}"; ok $? "--resume does not simulate a released dataset again"
    # the smoke stage of a design with smoke_tiny = yes runs the tiny design inside the job
    R4="${W}/run_smoke"; printf 'key\tvalue\twhat\nset.n\t200\t\nset.m_null\t20\t\nset.m_bg\t30\t\nset.n_blocks\t1\t\nset.reps_per_block\t1\t\nsmoke_tiny\tyes\t\n' > "${W}/d_smoke.tsv"
    local_env bash "${SUBMIT}" --design "${W}/d_smoke.tsv" --backend local --workers 4 --only smoke --out "${R4}" > "${O}" 2>&1; rc=$?
    [[ "${rc}" == 0 && -s "${R4}/smoke_tiny/report/REPORT.md" && -s "${R4}/record/smoke.tsv" ]] && has 'smoke tests passed' "${R4}/logs/smoke/smoke.out"; ok $? "the smoke stage: both test scripts, then the tiny design end to end inside the run (smoke_tiny/)"
    has 'TEST STUBS' "${R4}/smoke_tiny/code/VERSION"; ok $? "the nested tiny run uses the run's own code snapshot"
    # O3: a local worker never takes the cores of a Slurm allocation it was started in
    env SLURM_CPUS_PER_TASK=4 SS_THREADS=1 SS_ACTIVATE=0 bash "${R}/code/simstudy/chain/stage.sh" simulate "${R}" 1 > "${O}" 2>&1
    has '^threads: 1 \(BLAS / OpenMP 1\)' "${O}"; ok $? "stage.sh with SLURM_CPUS_PER_TASK=4 SS_THREADS=1 (the reproduction of O3): threads 1, not 4"
    env -u SS_THREADS SLURM_CPUS_PER_TASK=3 SS_ACTIVATE=0 bash "${R}/code/simstudy/chain/stage.sh" simulate "${R}" 1 > "${O}" 2>&1
    has '^threads: 3 \(BLAS / OpenMP 3\)' "${O}"; ok $? "stage.sh in a Slurm task (no SS_THREADS): its SLURM_CPUS_PER_TASK"
    # the smoke job as Slurm starts it (4 cpus, no SS_THREADS): its own BLAS at 1, its tiny run's workers at 1 thread each
    rm -f "${R4}/done/smoke/smoke.done"
    env -u SS_THREADS SLURM_CPUS_PER_TASK=4 SLURM_JOB_ID=4242 SS_ACTIVATE=0 SS_LOG_TO_FILES=1 HOME="${W}/nohome" SS_CHAIN_STUB_OVERLAY="${STUBS}" bash "${R4}/code/simstudy/chain/stage.sh" smoke "${R4}" 1 > "${O}" 2>&1; rc=$?
    nw="$(cat "${R4}"/smoke_tiny/logs/simulate/*.out "${R4}"/smoke_tiny/logs/analyse/*.out 2> /dev/null | grep -c '^threads: ' || true)"
    n1="$(cat "${R4}"/smoke_tiny/logs/simulate/*.out "${R4}"/smoke_tiny/logs/analyse/*.out 2> /dev/null | grep -c '^threads: 1 (BLAS / OpenMP 1)' || true)"
    [[ "${rc}" == 0 && "${nw}" -gt 0 && "${nw}" == "${n1}" ]] && grep -q '^threads: 4 (BLAS / OpenMP 1)' "${R4}/logs/smoke/smoke.out"; ok $? "the smoke job inside a 4-cpu Slurm allocation: smoke itself 4 cores (BLAS 1); every worker of its tiny run 1 thread (${n1} of ${nw})"
    ! has '^SS_THREADS=|unset SS_THREADS' "${CHAIN}/stage.sh" && grep -q '^unset SS_THREADS' "${CHAIN}/submit.sh"; ok $? "submit.sh clears SS_THREADS before sbatch, so a Slurm task reads its own SLURM_CPUS_PER_TASK"
fi

echo ""
echo "${NPASS} passed, ${NFAIL} failed"
[[ "${NFAIL}" == 0 ]]
