#!/usr/bin/env bash
# sim_run_scenarios.sh - run rows of sim/scenarios.tsv through bin/sim_evaluate_methods.py
#
#   bin/sim_run_scenarios.sh [-s scenarios.tsv] [-o outdir] [-r replicates] [-i id1,id2,...] [-- extra evaluator args]
#
# Inside a SLURM array (SLURM_ARRAY_TASK_ID set) only that row is run (row 1 = first scenario).
# Otherwise every row (or the ids given with -i) is run sequentially.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCEN="${HERE}/../sim/scenarios.tsv"
OUTDIR="results/simulations"
REPS=50
IDS=""
while getopts "s:o:r:i:" opt; do
    case $opt in
        s) SCEN=$OPTARG ;;
        o) OUTDIR=$OPTARG ;;
        r) REPS=$OPTARG ;;
        i) IDS=$OPTARG ;;
        *) echo "usage: $0 [-s scenarios.tsv] [-o outdir] [-r replicates] [-i ids] [-- extra args]" >&2; exit 2 ;;
    esac
done
shift $((OPTIND - 1))
EXTRA=("$@")
mkdir -p "$OUTDIR"

run_row() {
    local line="$1"
    local id group desc args
    IFS=$'\t' read -r id group desc args <<< "$line"
    [[ -z "$id" || "$id" == "scenario_id" ]] && return 0
    if [[ -n "$IDS" ]] && ! grep -qx "$id" <<< "${IDS//,/$'\n'}"; then return 0; fi
    echo "=== $id ($group): $desc"
    # shellcheck disable=SC2086
    python3 "${HERE}/sim_evaluate_methods.py" --scenario-id "$id" --out "${OUTDIR}/${id}" \
        --replicates "$REPS" $args "${EXTRA[@]}" --quiet
    echo "    -> ${OUTDIR}/${id}.metrics_summary.tsv"
}

if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    line=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1' "$SCEN")
    [[ -z "$line" ]] && { echo "no scenario row $SLURM_ARRAY_TASK_ID in $SCEN" >&2; exit 1; }
    run_row "$line"
else
    while IFS= read -r line; do run_row "$line"; done < <(tail -n +2 "$SCEN")
fi
