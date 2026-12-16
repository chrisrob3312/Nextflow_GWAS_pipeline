#!/bin/bash
#SBATCH --job-name=gwas_sim
#SBATCH --array=1-40%12
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=logs/sim_%A_%a.out
#SBATCH --error=logs/sim_%A_%a.err
#
# Simulation study for the Tractor-GENESIS GWAS package.
# One array task = one row of sim/scenarios.tsv (row 1 = first scenario after the header).
#
#   mkdir -p logs
#   sbatch slurm/submit_simulations.sh                      # all scenarios, 50 replicates each
#   REPS=200 sbatch slurm/submit_simulations.sh             # more replicates
#   sbatch --array=8-16 slurm/submit_simulations.sh         # only the heterogeneity block
#   SCENARIOS=sim/my_grid.tsv sbatch --array=1-$(($(wc -l < sim/my_grid.tsv)-1)) slurm/submit_simulations.sh
#
# Afterwards:
#   bin/sim_aggregate.py --results results/simulations --out results/simulations/summary --scenarios sim/scenarios.tsv
#
# Optional second stage (R engine on the first replicate's files, needs R + GENESIS/coxme):
#   SIM_WRITE_FILES=1 sbatch slurm/submit_simulations.sh     then
#   sbatch slurm/submit_simulations_engine.sh (see docs/SIMULATION_DESIGN.md)
set -euo pipefail

PIPELINE_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
SCENARIOS="${SCENARIOS:-${PIPELINE_DIR}/sim/scenarios.tsv}"
OUTDIR="${OUTDIR:-${PIPELINE_DIR}/results/simulations}"
REPS="${REPS:-50}"
EXTRA="${SIM_EXTRA_ARGS:-}"
if [[ "${SIM_WRITE_FILES:-0}" == "1" ]]; then EXTRA="$EXTRA --write-files --write-variant-results"; fi

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"

# shellcheck disable=SC1091
[[ -f "${PIPELINE_DIR}/bin/slurm_utils.sh" ]] && source "${PIPELINE_DIR}/bin/slurm_utils.sh" || true
command -v module >/dev/null 2>&1 && module load python/3 2>/dev/null || true
python3 -c "import numpy, scipy" 2>/dev/null || { echo "python3 with numpy and scipy is required" >&2; exit 1; }

mkdir -p "$OUTDIR"
echo "scenario row ${SLURM_ARRAY_TASK_ID} of $(( $(wc -l < "$SCENARIOS") - 1 )); replicates=${REPS}; out=${OUTDIR}"
# shellcheck disable=SC2086
"${PIPELINE_DIR}/bin/sim_run_scenarios.sh" -s "$SCENARIOS" -o "$OUTDIR" -r "$REPS" -- $EXTRA
