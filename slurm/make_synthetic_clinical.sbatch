#!/bin/bash
#SBATCH --job-name=synthetic_clinical
#SBATCH --time=0:30:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --mail-type=END,FAIL
# --partition, --account, --output, --error and --mail-user come from the sbatch command line
# (the direct-submit form in docs/HPC_SITE.md).

# ============================================================================
# SYNTHETIC - NOT CLINICAL DATA: a synthetic phenotype + covariate file for benchmarking (bin/make_synthetic_clinical.R)
# ============================================================================
# A thin wrapper: every argument goes to bin/make_synthetic_clinical.R unchanged. docs/SYNTHETIC_CLINICAL.md has
# the columns, the defaults and example commands for the smoke and benchmark cohorts. From the repo root:
#   sbatch <site args> slurm/make_synthetic_clinical.sbatch \
#       --samples <cohort>.fam --groups <cohort_strata_major.tsv> --kinship <cohort>.kin0 \
#       --seed 20261209 --out results/synthetic/benchmark
# DRY_RUN=1 prints the command and stops; nothing is activated or run:
#   DRY_RUN=1 bash slurm/make_synthetic_clinical.sbatch --samples x.fam --groups g.tsv --seed 1 --out o
# ============================================================================

set -euo pipefail

# Repo root (Slurm runs a batch script from a copy in its spool directory; see submit_gwas_array.sh)
for SCRIPT_DIR in "${GWAS_REPO:-}" "${SLURM_SUBMIT_DIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; do
    [[ -f "${SCRIPT_DIR}/bin/make_synthetic_clinical.R" ]] && break
done
[[ -f "${SCRIPT_DIR}/bin/make_synthetic_clinical.R" ]] || { echo "ERROR: cannot find the repo (submit from the repo root, or export GWAS_REPO)" >&2; exit 1; }
[[ $# -gt 0 ]] || { echo "ERROR: no arguments; they go to bin/make_synthetic_clinical.R (--samples --groups --seed --out ...)" >&2; exit 2; }

DRY_RUN="${DRY_RUN:-0}"
if [[ "${DRY_RUN}" != 1 ]]; then
    source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r     # conda env gwas-r (data.table, optparse, survival, Matrix)
fi
CMD=(Rscript "${SCRIPT_DIR}/bin/make_synthetic_clinical.R" "$@")
if [[ "${DRY_RUN}" == 1 ]]; then
    printf '[DRY-RUN]'; printf ' %q' "${CMD[@]}"; printf '\n'
    exit 0
fi
"${CMD[@]}"
