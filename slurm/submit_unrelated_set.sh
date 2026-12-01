#!/bin/bash
#SBATCH --job-name=unrelated_set
#SBATCH --time=2:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
# --partition, --account, --output and --error come from the sbatch command line
# (slurm/submit_full_pipeline.sh, or the direct-submit form in docs/HPC_SITE.md).

# ============================================================================
# STEP 1a: one cohort-wide unrelated set for the survival traits (decision GW-11, 30 Nov 2026)
# ============================================================================
# The primary survival analysis (SURVIVAL_RELATEDNESS=unrelated, the default) is a standard Cox model
# on unrelated people. Once per launch, after step 0 and before any survival fit, bin/unrelated_set.R
# removes one of each pair whose PC-Relate kinship (step 0's results/pcair/cohort.pcrelate.kinship.rds,
# the bundle's, unchanged) is above SURVIVAL_KIN_THRESH: repeatedly the person with the most relatives
# still in the set; ties: the lower call rate (the bundle's .bed), then the later ID. It never reads an
# outcome or a phenotype. Step 0's duplicates / MZ twins are not candidates.
# Writes <results>/relatedness/unrelated.{kept.txt,removed.tsv,counts.tsv} (results/<RUN_LABEL>/ for a
# labelled run), the run record's relatedness.tsv, one sample-accounting row per stratum, and the verdict
# unrelated_set, which every survival GWAS task's QC gate requires (QC_REQUIRE_UNRELATED). More than
# SURVIVAL_REMOVED_WARN_SHARE of the cohort removed: a WARNING in the log and the run record (consider
# the frailty analysis, ARM=survival_frailty, as primary).
#
# Usage (normally submitted by slurm/submit_full_pipeline.sh when a survival trait runs with
# SURVIVAL_RELATEDNESS=unrelated; by hand, from the repo root, after step 0, with the site arguments of
# docs/HPC_SITE.md "Submitting one script by hand"):
#   sbatch <site args> slurm/submit_unrelated_set.sh
# DRY_RUN=1 prints the command and stops; nothing is activated, created or run:
#   DRY_RUN=1 bash slurm/submit_unrelated_set.sh
# ============================================================================

set -euo pipefail

# Repo root (Slurm runs a batch script from a copy in its spool directory; see submit_gwas_array.sh)
for SCRIPT_DIR in "${GWAS_REPO:-}" "${SLURM_SUBMIT_DIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; do
    [[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] && break
done
[[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] || { echo "ERROR: cannot find the repo (submit from the repo root, or export GWAS_REPO)" >&2; exit 1; }
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
DRY_RUN="${DRY_RUN:-0}"
if [[ "${DRY_RUN}" != 1 ]]; then
    rr_begin unrelated_set     # run record row first, so a failure from here on is recorded too
    source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r     # conda env gwas-r, TMPDIR on disk (docs/HPC_SITE.md)
    print_slurm_info
fi

HANDOFF_DIR="${HANDOFF_DIR:-${SCRIPT_DIR}/data/handoff}"
PCAIR_DIR="${SCRIPT_DIR}/results/pcair"                 # step 0's output, shared by every RUN_LABEL
OUT_DIR="${GWAS_RESULTS}/relatedness"                   # this launch's (results/<RUN_LABEL>/relatedness)
KIN="${PCAIR_DIR}/cohort.pcrelate.kinship.rds"          # PC-Relate kinship, scaleKin = 1 (not the GRM)
DUPS="${PCAIR_DIR}/cohort.removed_duplicates.tsv"       # step 0's duplicates / MZ twins (CP-13)
STRATA_FILE="${STRATA_FILE:-${HANDOFF_DIR}/ancestry/strata.tsv}"
GENO_PREFIX="${GENO:-${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01}"   # its .bed: the call rates of the tie-break

CMD=(Rscript "${SCRIPT_DIR}/bin/unrelated_set.R"
    --kinship "${KIN}"
    --exclude "${DUPS}"
    --thresh "${SURVIVAL_KIN_THRESH:-$(rr_default SURVIVAL_KIN_THRESH)}"
    --warn_share "${SURVIVAL_REMOVED_WARN_SHARE:-$(rr_default SURVIVAL_REMOVED_WARN_SHARE)}"
    --call_rate_bed "${GENO_PREFIX}"
    --out_prefix "${OUT_DIR}/unrelated")
[[ -f "${STRATA_FILE}" ]] && CMD+=(--strata_file "${STRATA_FILE}")

if [[ "${DRY_RUN}" == 1 ]]; then
    echo "[DRY-RUN] QC gate: bin/qc_gate.sh --require ${QC_REQUIRE_STRUCTURE} --dir ${GWAS_QC_DIR}"
    echo "[DRY-RUN] $(print_cmd "${CMD[@]}")"
    exit 0
fi
# QC gate (CP-11): the structure step's verdicts (its duplicates list is read here)
qc_gate_or_exit "${QC_REQUIRE_STRUCTURE}" "the unrelated set"
for f in "${KIN}" "${DUPS}"; do
    [[ -e "$f" ]] || { echo "ERROR: ${f} is missing (step 0, slurm/submit_pcair.sh, writes it)" >&2; exit 1; }
done
mkdir -p "${OUT_DIR}"
INPUTS=("${KIN}" "${DUPS}" "${GENO_PREFIX}.fam")
[[ -f "${STRATA_FILE}" ]] && INPUTS+=("${STRATA_FILE}")
rr_args "$(print_cmd "${CMD[@]}")" "${INPUTS[@]}"
"${CMD[@]}"

echo "Completed: the unrelated set for the survival traits -> ${OUT_DIR}/unrelated.kept.txt"
