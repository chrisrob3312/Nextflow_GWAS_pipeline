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
#   4. one SLURM array per family (one cell per task, 1 core, --time from the family's measured cost, %THROTTLE),
#      split into several arrays if a family has more cells than the site's MaxArraySize allows;
#   5. a summary job with --dependency=afterany on every array (it runs even if some cells failed and lists them),
#      --mail-type=END,FAIL (the repo's convention: slurm/make_synthetic_clinical.sbatch);
#   6. prints the job ids, the run directory, the expected wall time, and where SUMMARY.md and sendback_tte.tgz
#      will be.
# ============================================================================
set -Eeuo pipefail
# Any command that fails stops this script (set -e). Name it, so a stop is never silent: on 11 Dec two real submissions
# on mab ended after the activate_env line with nothing printed and nothing submitted.
trap 'rc=$?; echo "STOP: submit_tte_sims.sh line ${LINENO}: \"${BASH_COMMAND}\" exited ${rc}; nothing after it ran (run directory: ${OUT:-not set yet})" >&2' ERR

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MODE=full; FAMILIES="A,B,C,D,E,F"; DRY_RUN=0; LOCAL=0; OUT=""; RESUME=0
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
        --mail-user) MAIL_TO="${2:?--mail-user needs an address}"; shift ;;
        -h|--help) sed -n '2,33p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "ERROR: unknown option '$1' (see --help)" >&2; exit 2 ;;
    esac
    shift
done
[[ "${LOCAL}" =~ ^[0-9]+$ ]] || { echo "ERROR: --local takes a number of workers, got '${LOCAL}'" >&2; exit 2; }
[[ "${THROTTLE}" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: THROTTLE=${THROTTLE}: a whole number >= 1" >&2; exit 2; }
for f in ${FAMILIES//,/ }; do
    [[ "$f" =~ ^[A-F]$ ]] || { echo "ERROR: --families: '${f}' is not one of A B C D E F" >&2; exit 2; }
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

# R for the manifest (here, on the login node: a few seconds, little memory)
# One BLAS/OpenMP thread: mab's login node caps each program at about 1 GB of address space, and OpenBLAS's
# default per-thread buffers do not fit there ("OpenBLAS error: Memory allocation still failed after 10
# retries", 11 Dec). Listing the cells needs no threads; exported, so the cell and summary jobs (1 core each) inherit it.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if ! command -v Rscript > /dev/null 2>&1; then
    [[ -n "${GWAS_ENVS_DIR:-}" ]] || { echo "STOP: no Rscript on PATH and GWAS_ENVS_DIR is not set" >&2; exit 1; }
    # shellcheck disable=SC1091
    source "${REPO}/bin/activate_env.sh" gwas-r
fi

# ---------------------------------------------------------------------------
# 2-3. The code snapshot and the manifest
# ---------------------------------------------------------------------------
if [[ "${RESUME}" == 1 ]]; then
    [[ -s "${OUT}/cells.tsv" && -d "${CODE}" ]] || { echo "STOP: --resume: ${OUT} has no cells.tsv or code/ (start a new run without --resume)" >&2; exit 1; }
    MODE="$(cat "${OUT}/MODE")"
    MANIFEST_TEXT="$(cat "${OUT}/cells.tsv")"
    echo "Resuming ${OUT} (mode ${MODE}); its code snapshot: $(head -1 "${CODE}/VERSION")"
elif [[ "${DRY_RUN}" == 1 ]]; then
    MANIFEST_TEXT="$(Rscript "${REPO}/tests/sim/sim_tte_grid.R" --list-cells --families "${FAMILIES}" "$(grid_flag)")"
    echo "[DRY-RUN] mkdir -p ${CODE}/tests; cp -R ${REPO}/tests/sim ${CODE}/tests/; cp -R ${REPO}/bin ${REPO}/envs ${REPO}/envs.tsv ${CODE}/"
    echo "[DRY-RUN] manifest -> ${OUT}/cells.tsv"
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
    echo "Run directory: ${OUT} (copying the code, then the manifest)"
    mkdir -p "${CODE}/tests" "${OUT}/logs" "${OUT}/arrays" "${OUT}/cells"
    cp -R "${REPO}/tests/sim" "${CODE}/tests/"
    cp -R "${REPO}/bin" "${REPO}/envs" "${REPO}/envs.tsv" "${CODE}/"
    # provenance only: a git that fails here (none on PATH, a memory cap) is recorded, and does not stop the run
    {
        echo "commit $(git -C "${REPO}" rev-parse HEAD 2>&1) on branch $(git -C "${REPO}" rev-parse --abbrev-ref HEAD 2>&1), copied $(date '+%F %T')"
        echo "uncommitted changes at copy time:"
        git -C "${REPO}" status --porcelain --untracked-files=no 2>&1 || echo "(git status failed: exit $?; the commit line above is what is known)"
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

# rows of the manifest per family (1-based data rows); with --resume only those without output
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
hms() { printf '%d:%02d:00' $(( $1 / 3600 )) $(( ($1 % 3600) / 60 )); }

# ---------------------------------------------------------------------------
# --local: run here
# ---------------------------------------------------------------------------
if [[ "${LOCAL}" -gt 0 ]]; then
    [[ "${DRY_RUN}" == 0 ]] || { echo "[DRY-RUN] --local ${LOCAL}: would run ${N_CELLS} cells with xargs -P ${LOCAL}, then the summary"; exit 0; }
    ROWS="${OUT}/arrays/local.rows"; : > "${ROWS}"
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
JOBS=(); WALL=0; DRY_N=0
echo ""
for f in ${FAMILIES//,/ }; do
    mapfile -t R < <(rows_of "$f")
    [[ ${#R[@]} -gt 0 ]] || { echo "family ${f}: nothing to run"; continue; }
    read -r MAXS SUMS <<< "$(fam_cost "$f")"
    # --time: 3 x the largest cell's estimate + 15 min (the estimates are from a laptop core; mab's may be slower)
    TSEC=$(( 3 * MAXS + 900 )); [[ "${MODE}" != full ]] && TSEC=1800
    MEM=2G; [[ "$f" == B ]] && MEM=8G
    CONC=$(( ${#R[@]} < THROTTLE ? ${#R[@]} : THROTTLE ))
    FW=$(( SUMS / CONC > MAXS ? SUMS / CONC : MAXS )); (( FW > WALL )) && WALL=${FW}
    k=0
    for (( s = 0; s < ${#R[@]}; s += ARRAY_MAX )); do
        k=$(( k + 1 )); CHUNK=("${R[@]:s:ARRAY_MAX}")
        RF="${OUT}/arrays/${f}_${k}.rows"
        [[ "${DRY_RUN}" == 1 ]] || printf '%s\n' "${CHUNK[@]}" > "${RF}"
        ARGS=("${SITE_ARGS[@]}" --job-name="tte_${f}" --array="1-${#CHUNK[@]}%${THROTTLE}" --time="$(hms "${TSEC}")" --mem="${MEM}"
              --output="${OUT}/logs/tte_${f}_%A_%a.out" --error="${OUT}/logs/tte_${f}_%A_%a.err" --export="${EXPORTS}"
              "${CODE}/tests/sim/run_tte_cell.sh" "${RF}")
        if [[ "${DRY_RUN}" == 1 ]]; then
            DRY_N=$(( DRY_N + 1 )); JID="dry${DRY_N}"; printf '[DRY-RUN] sbatch'; printf ' %q' "${ARGS[@]}"; printf '\n'
        else
            JID="$(sbatch "${ARGS[@]}")"; JID="${JID%%;*}"
        fi
        JOBS+=("${JID}")
        echo "family ${f}: array ${JID}, ${#CHUNK[@]} cells, --time $(hms "${TSEC}"), --mem ${MEM}, at most ${THROTTLE} at once (expected ~$(( FW / 60 )) min)"
    done
done
[[ ${#JOBS[@]} -gt 0 ]] || { echo "Nothing to submit: every cell of ${OUT} has its output. Summary only: bash ${CODE}/tests/sim/run_tte_summary.sh (with TTE_OUT=${OUT})"; exit 0; }
DEP="afterany:$(IFS=:; echo "${JOBS[*]}")"
SARGS=("${SITE_ARGS[@]}" --job-name=tte_summary --time=1:00:00 --mem=8G --dependency="${DEP}" --mail-type=END,FAIL
       --output="${OUT}/logs/tte_summary_%j.out" --error="${OUT}/logs/tte_summary_%j.err" --export="${EXPORTS}")
[[ -n "${MAIL_TO}" ]] && SARGS+=(--mail-user="${MAIL_TO}")
SARGS+=("${CODE}/tests/sim/run_tte_summary.sh")
if [[ "${DRY_RUN}" == 1 ]]; then
    SJ="dry$(( DRY_N + 1 ))"; printf '[DRY-RUN] sbatch'; printf ' %q' "${SARGS[@]}"; printf '\n'
else
    SJ="$(sbatch "${SARGS[@]}")"; SJ="${SJ%%;*}"
fi

WALL=$(( WALL + 300 ))
echo ""
echo "=============================================="
echo "Arrays:        ${JOBS[*]}"
MAIL_SHOWN="${MAIL_TO}"; [[ -n "${MAIL_SHOWN}" ]] || MAIL_SHOWN="the Slurm default address of your account"
echo "Summary job:   ${SJ} (runs when every array has ended; mails END / FAIL to ${MAIL_SHOWN})"
echo "Run directory: ${OUT}"
echo "Expected wall time: about $(( WALL / 60 )) min if ${THROTTLE} tasks per family run at once (laptop-core estimate; queue time extra)"
echo "Then:          ${OUT}/SUMMARY.md"
echo "               ${OUT}/sendback_tte.tgz   (tables + figures + SUMMARY.md, small: send this back)"
echo "Logs:          ${OUT}/logs/   (one .out / .err per cell; the summary job's in tte_summary_<job>.out)"
echo "Check:         squeue -u \$USER -n tte_${FAMILIES//,/,tte_},tte_summary"
[[ "${DRY_RUN}" == 1 ]] && echo "(dry run: nothing was created or submitted)"
exit 0
