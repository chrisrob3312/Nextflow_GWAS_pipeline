#!/bin/bash
#SBATCH --job-name=msus_sim
#SBATCH --time=2:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
# --partition, --account, --output and --error come from the sbatch command line (see Usage).

# ============================================================================
# sim_multisusie_cox.sh: the MultiSuSiE Cox-adaptation simulation at cluster scale (optional)
# ============================================================================
# tests/multisusie/sim_cox.py checks, in 100 small replicates (~1 min; tests/test_multisusie.sh), that MultiSuSiE fed
# Cox estimates with varY = 1 and population size = events keeps its PIPs calibrated (docs/methods/MULTISUSIE.md).
# This runs the same simulation larger: 500 replicates of 400 variants per scenario, in six scenarios (strata sizes,
# event shares, effect sizes, four strata), each with the residual variance estimated (the pipeline's default) and
# fixed at varY (MSUS_RESIDUAL_VARIANCE=fixed): twelve array tasks. Each task writes <out_dir>/<task>_<name>_<rv>.tsv
# and its log; --summary prints every table.
#
# Usage
#   bash tests/sim/sim_multisusie_cox.sh --list                              the twelve tasks
#   sbatch --partition=<p> --account=<a> --array=1-12 --output=<out_dir>/slurm_%A_%a.out \
#          tests/sim/sim_multisusie_cox.sh <out_dir>                           one task per array index (the cluster)
#   bash tests/sim/sim_multisusie_cox.sh --local <out_dir> [task ...]        tasks here, one after another (all if none)
#   bash tests/sim/sim_multisusie_cox.sh --summary <out_dir>                 the tables, and which tasks have none
# Environment: MSUS_SIM_REPS (replicates per task, default 500), MSUS_SIM_SEED (default 20261213), MSUS_SIM_VARIANTS
# (variants per replicate, default 400), GWAS_REPO (the checkout, when sbatch runs a spool copy of this file).
# The jobs activate the gwas-py env (bin/activate_env.sh: MultiSuSiE, numba) and take Rscript from gwas-r for the
# coxph cross-check of replicate 0 (survival package; without it that check says SKIP and the task still runs).
#
# Expected run time (measured on one core of a laptop-class CPU, 15 Dec 2026; cluster cores are similar or faster):
# about 1.5 s per replicate at 400 variants and strata of 300-2,000 (both arms: n = events and n = N), 2.3 s with
# strata of 1,000-3,000, 4 s with four strata; so 500 replicates take 12-35 min per task, and the twelve tasks, run
# side by side, about 40 min of wall time (2 h limit per task). Memory well under 1 GB.
# Outputs are small text tables (a few kB each); nothing else is written.
# ============================================================================
set -euo pipefail

for REPO in "${GWAS_REPO:-}" "${SLURM_SUBMIT_DIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; do
    [[ -f "${REPO}/tests/multisusie/sim_cox.py" ]] && break
done
[[ -f "${REPO}/tests/multisusie/sim_cox.py" ]] || { echo "ERROR: cannot find the repo (submit from the repo root, or export GWAS_REPO)" >&2; exit 1; }

# name | sizes | event shares | |log HR| range
SCENARIOS=(
    "base|300,550,800|0.2,0.3,0.4|0.20,0.40"
    "imbalanced|200,800,2000|0.1,0.3,0.5|0.20,0.40"
    "few_events|300,550,800|0.08,0.12,0.15|0.20,0.40"
    "large|1000,1500,3000|0.15,0.2,0.25|0.20,0.40"
    "weak|300,550,800|0.2,0.3,0.4|0.10,0.25"
    "four_strata|300,550,800,1500|0.2,0.2,0.2,0.2|0.20,0.40"
)
RVS=(estimate fixed)
NT=$(( ${#SCENARIOS[@]} * ${#RVS[@]} ))
REPS="${MSUS_SIM_REPS:-500}"; SEED="${MSUS_SIM_SEED:-20261213}"; NV="${MSUS_SIM_VARIANTS:-400}"

task_line() {   # task_line <1..NT>: name sizes fracs effect rv
    local i="$1" s r
    [[ "$i" =~ ^[0-9]+$ ]] && (( i >= 1 && i <= NT )) || { echo "ERROR: task '${i}': 1 to ${NT}" >&2; return 2; }
    s="${SCENARIOS[$(( (i - 1) / ${#RVS[@]} ))]}"; r="${RVS[$(( (i - 1) % ${#RVS[@]} ))]}"
    IFS='|' read -r name sizes fracs effect <<< "$s"
    echo "${name} ${sizes} ${fracs} ${effect} ${r}"
}

run_task() {    # run_task <out_dir> <task>
    local out="$1" i="$2" name sizes fracs effect rv tag rs="" line
    line="$(task_line "$i")" || return 2
    read -r name sizes fracs effect rv <<< "$line"
    tag="$(printf '%02d' "$i")_${name}_${rv}"
    if [[ -n "${GWAS_ENVS_DIR:-}" && -f "${REPO}/bin/activate_env.sh" ]]; then
        # shellcheck disable=SC1091
        source "${REPO}/bin/activate_env.sh" gwas-r
        rs="$(command -v Rscript || true)"
        # shellcheck disable=SC1091
        source "${REPO}/bin/activate_env.sh" gwas-py
    else
        rs="$(command -v Rscript || true)"
        echo "note: GWAS_ENVS_DIR is not set: python3 and Rscript from PATH ($(command -v python3 || echo none), ${rs:-none})"
    fi
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
    echo "task ${i}/${NT} ${tag}: sizes ${sizes}; events ${fracs}; |log HR| U(${effect}); residual variance ${rv}; ${REPS} replicates of ${NV} variants; seed $(( SEED + i )) ($(date '+%F %T'), host $(hostname))"
    local rc=0
    python3 "${REPO}/tests/multisusie/sim_cox.py" --reps "${REPS}" --seed "$(( SEED + i ))" --sizes "${sizes}" \
        --event_frac "${fracs}" --effect "${effect}" --n_variants "${NV}" --residual_variance "${rv}" \
        --out "${out}/${tag}.tsv" --work "${out}/${tag}_work" --rscript "${rs}" || rc=$?
    echo "task ${i} ${tag}: exit ${rc} ($(date '+%F %T'))"
    return "$rc"
}

case "${1:-}" in
    --list)
        for (( i = 1; i <= NT; i++ )); do echo "$i $(task_line "$i")"; done
        ;;
    --summary)
        out="${2:?--summary <out_dir>}"; miss=()
        for (( i = 1; i <= NT; i++ )); do
            read -r name _ _ _ rv <<< "$(task_line "$i")"
            f="${out}/$(printf '%02d' "$i")_${name}_${rv}.tsv"
            if [[ -s "$f" ]]; then echo ""; echo "== ${f##*/}"; cat "$f"; else miss+=("$i"); fi
        done
        [[ ${#miss[@]} -eq 0 ]] && echo "" && echo "all ${NT} tasks have a table" || { echo ""; echo "tasks without a table: ${miss[*]} (their .out logs say why)"; exit 1; }
        ;;
    --local)
        out="${2:?--local <out_dir> [task ...]}"; shift 2; mkdir -p "$out"
        tasks=("$@"); [[ ${#tasks[@]} -gt 0 ]] || tasks=($(seq 1 "${NT}"))
        bad=0; for i in "${tasks[@]}"; do run_task "$out" "$i" || bad=1; done
        exit "$bad"
        ;;
    ""|-h|--help)
        sed -n '9,30p' "${BASH_SOURCE[0]}"; exit 2
        ;;
    *)
        out="$1"; mkdir -p "$out"
        [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]] || { echo "ERROR: no SLURM_ARRAY_TASK_ID: submit with sbatch --array=1-${NT}, or use --local" >&2; exit 2; }
        run_task "$out" "${SLURM_ARRAY_TASK_ID}"
        ;;
esac
