#!/bin/bash
#SBATCH --job-name=prs_admixed
#SBATCH --array=1-6
#SBATCH --time=48:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
# --partition, --account, --output and --error come from the sbatch command line
# (slurm/submit_full_pipeline.sh, or the direct-submit form in docs/HPC_SITE.md).

# ============================================================================
# SLURM Array Job: Multi-Method PRS Calculation
# ============================================================================
# Runs 6 PRS methods in parallel:
#   1. PRS-CSx (primary)
#   2. GAUDI
#   3. DiscoDivas
#   4. SDPR_admix
#   5. MUSSEL
#   6. PROSPER
#
# Usage (normally submitted by slurm/submit_full_pipeline.sh; by hand, from the repo root,
# with the site arguments of docs/HPC_SITE.md "Submitting one script by hand"):
#   sbatch <site args> slurm/submit_prs_array.sh <trait>
#
# Example:
#   sbatch <site args> slurm/submit_prs_array.sh os
#   sbatch <site args> slurm/submit_prs_array.sh efs
#   sbatch <site args> slurm/submit_prs_array.sh mrd_level
# ============================================================================

set -euo pipefail

# Repo root. Slurm runs a batch script from a copy in its spool directory, so this file's own
# path does not lead back to the repo inside a job. The launcher exports GWAS_REPO; a direct
# sbatch from the repo root leaves the repo in SLURM_SUBMIT_DIR; `bash slurm/...` uses the path.
for SCRIPT_DIR in "${GWAS_REPO:-}" "${SLURM_SUBMIT_DIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; do
    [[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] && break
done
[[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] || { echo "ERROR: cannot find the repo (submit from the repo root, or export GWAS_REPO)" >&2; exit 1; }

# Load utilities
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
rr_begin prs              # run record row first, so a failure from here on is recorded too
source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r     # conda env gwas-r, TMPDIR on disk (docs/HPC_SITE.md)

# Print job info
print_slurm_info
set_thread_env

# Map array task ID to method
declare -a METHODS=("prs_csx" "gaudi" "disco_divas" "sdpr_admix" "mussel" "prosper")
METHOD="${METHODS[$((SLURM_ARRAY_TASK_ID - 1))]}"

TRAIT="${1:?trait required (a trait.<name> of the settings file; this study: mrd_level, efs, os)}"
# A survival trait's validation uses its own columns (<trait>_time, <trait>_event)
# and the GWAS's clock (TIME_ORIGIN, EOI_COL) and sub-cohort (SAMPLE_SUBSET), so the validation
# analyses what the GWAS analysed
SURV_ARGS=()
if trait_is_survival "${TRAIT}"; then
    SURV_ARGS=(--trait_type survival --time_col "$(trait_time_col "${TRAIT}")" --event_col "$(trait_event_col "${TRAIT}")"
               --time_origin "${TIME_ORIGIN:-$(rr_default TIME_ORIGIN)}" --eoi_col "${EOI_COL:-$(rr_default EOI_COL)}")
fi
SAMPLE_SUBSET="${SAMPLE_SUBSET-$(rr_default SAMPLE_SUBSET)}"
[[ -n "${SAMPLE_SUBSET}" ]] && SURV_ARGS+=(--sample_subset "${SAMPLE_SUBSET}")
# The survival GWAS's children (RL-3, decided 1 Dec 2026): the validation of a survival trait keeps the children of the
# primary survival model of the whole-cohort analysis (POOLED in step 1a's decision table): its unrelated set where
# that model is Cox on it, everyone where it is the frailty model or SURVIVAL_RELATEDNESS=spagrm (the validation has no
# kinship model, and says so)
REL_IN=()
# A binary trait (BINARY_RELATEDNESS, decided 2 Dec 2026): the binary GWAS's children of POOLED the same way
if ! trait_is_survival "${TRAIT}" && ! trait_is_quantitative "${TRAIT}"; then
    BIN_REL="${BINARY_RELATEDNESS:-$(rr_default BINARY_RELATEDNESS)}"
    SURV_ARGS+=(--binary_relatedness "${BIN_REL}")
    if [[ "${BIN_REL}" != grm ]]; then
        REL_DECISION="${GWAS_RESULTS}/relatedness/unrelated.counts.tsv"
        [[ -s "${REL_DECISION}" ]] || { echo "ERROR: ${REL_DECISION} is missing (step 1a writes it; BINARY_RELATEDNESS=${BIN_REL})" >&2; exit 1; }
        SURV_ARGS+=(--relatedness_decision "${REL_DECISION}" --relatedness_analysis POOLED); REL_IN=("${REL_DECISION}")
    fi
fi
if trait_is_survival "${TRAIT}"; then
    SURV_REL="${SURVIVAL_RELATEDNESS:-$(rr_default SURVIVAL_RELATEDNESS)}"
    SURV_ARGS+=(--survival_relatedness "${SURV_REL}")
    if [[ "${SURV_REL}" != frailty && "${SURV_REL}" != spagrm ]]; then
        REL_DECISION="${GWAS_RESULTS}/relatedness/unrelated.counts.tsv"
        [[ -s "${REL_DECISION}" ]] || { echo "ERROR: ${REL_DECISION} is missing (step 1a writes it; SURVIVAL_RELATEDNESS=${SURV_REL})" >&2; exit 1; }
        SURV_ARGS+=(--relatedness_decision "${REL_DECISION}" --relatedness_analysis POOLED); REL_IN=("${REL_DECISION}")
    fi
fi
# Heterozygosity outliers (QC-3): left out of the validation as of the GWAS (HET_OUTLIERS=exclude)
HET_OUTLIERS="${HET_OUTLIERS:-$(rr_default HET_OUTLIERS)}"
HET_FLAGS="${HANDOFF_DIR:-${SCRIPT_DIR}/data/handoff}/qc/heterozygosity_flags.tsv"
if [[ "${HET_OUTLIERS}" == exclude ]]; then SURV_ARGS+=(--het_flags "${HET_FLAGS}" --het_exclude outliers); REL_IN+=("${HET_FLAGS}")
elif [[ -s "${HET_FLAGS}" ]]; then SURV_ARGS+=(--het_flags "${HET_FLAGS}" --het_exclude none); fi
# The owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026): left out of the validation, as of the GWAS
EXCL_FILE="$(exclusion_file)"
if [[ -n "${EXCL_FILE}" ]]; then SURV_ARGS+=(--sample_exclusions "${EXCL_FILE}"); REL_IN+=("${EXCL_FILE}"); fi

echo "=============================================="
echo "Trait: ${TRAIT}"
echo "Method: ${METHOD}"
echo "=============================================="

# Configuration
DATA_DIR="${SCRIPT_DIR}/data"
RESULTS_DIR="${GWAS_RESULTS}/prs/${TRAIT}"
mkdir -p "${RESULTS_DIR}"

# GWAS summary statistics directory (ancestry-specific for PRS-CSx)
SUMSTATS_DIR="${GWAS_RESULTS}/gwas/sumstats_for_prs"

# LD reference (ancestry-matched)
LD_REF="${DATA_DIR}/ld_reference"

# Genotypes
GENO="${DATA_DIR}/genotypes/cohort"

# Local ancestry (for LA-aware methods)
LOCAL_ANC="${DATA_DIR}/local_ancestry/cohort.msp.tsv.gz"

# Phenotype for validation
PHENO="${PHENO_IN:-${HANDOFF_DIR:-${SCRIPT_DIR}/data/handoff}/phenotypes/phenotypes.tsv}"

# Ancestries: the cohort's list, next to the cohort-wide Tractor files (data/tractor/ancestries.txt).
# PRS_ANCESTRY_PROPS (global ancestry proportions for the weighted combined score) must name exactly
# the same ancestries; a mismatch stops here instead of weighting the wrong backgrounds.
ANC_FILE="${DATA_DIR}/tractor/ancestries.txt"
PRS_ANCESTRIES="$(read_stratum_ancestries "${ANC_FILE}")" || exit 1
PRS_ANCESTRY_PROPS="${PRS_ANCESTRY_PROPS:-$(rr_default PRS_ANCESTRY_PROPS)}"
props_labels="$(tr ',' '\n' <<< "${PRS_ANCESTRY_PROPS}" | cut -d: -f1 | sort | paste -sd, -)"
if [[ "${props_labels}" != "$(tr ',' '\n' <<< "${PRS_ANCESTRIES}" | sort | paste -sd, -)" ]]; then
    echo "ERROR: PRS_ANCESTRY_PROPS (${PRS_ANCESTRY_PROPS}) names ${props_labels}, but ${ANC_FILE} lists ${PRS_ANCESTRIES}; set PRS_ANCESTRY_PROPS to match" >&2
    exit 1
fi
ANC_INDEX_MAP="${ANC_INDEX_MAP:-${DATA_DIR}/tractor/flare_index_map.tsv}"

# Run PRS calculation
rr_args "${TRAIT} ${METHOD} ancestries=${PRS_ANCESTRIES} props=${PRS_ANCESTRY_PROPS}" "${PHENO}" "${ANC_FILE}" ${REL_IN[@]+"${REL_IN[@]}"}
Rscript "${SCRIPT_DIR}/bin/calculate_prs_admixed.R" \
    --method "${METHOD}" \
    --sumstats_dir "${SUMSTATS_DIR}" \
    --ld_ref "${LD_REF}" \
    --geno "${GENO}" \
    --local_ancestry "${LOCAL_ANC}" \
    --ancestries "${PRS_ANCESTRIES}" \
    --ancestry_props "${PRS_ANCESTRY_PROPS}" \
    --phenotype "${PHENO}" \
    --trait "${TRAIT}" \
    ${SURV_ARGS[@]+"${SURV_ARGS[@]}"} \
    --ancestry_col "GRAF_ANC" \
    --validate \
    --stratify_validation \
    --output_prefix "${RESULTS_DIR}/${METHOD}" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --verbose

# ----------------------------------------------------------------------------
# Local-ancestry PARTIAL scores: run in the PRS-CSx task once its shrunk
# per-ancestry posterior weights exist (preferred); fall back to Tractor-GENESIS
# betas from results/gwas/<trait>/POOLED.ivw_descriptive.sumstats.gz if PRS-CSx produced none.
# ----------------------------------------------------------------------------
if [[ "${METHOD}" == "prs_csx" && -d "${DATA_DIR}/tractor" ]]; then
    if ls "${RESULTS_DIR}"/prs_csx*.weights.tsv.gz >/dev/null 2>&1; then
        LA_WEIGHTS="${RESULTS_DIR}"                  # directory of <..>.<anc>.weights.tsv.gz
        echo "LA partial scores: using PRS-CSx per-ancestry weights"
    else
        LA_WEIGHTS="${GWAS_RESULTS}/gwas/${TRAIT}/POOLED.ivw_descriptive.sumstats.gz"
        echo "LA partial scores: PRS-CSx weights not found, falling back to Tractor-GENESIS betas (no shrinkage)"
    fi
    INDEX_MAP_ARGS=()
    [[ -f "${ANC_INDEX_MAP}" ]] && INDEX_MAP_ARGS=(--ancestry_index_map "${ANC_INDEX_MAP}")
    Rscript "${SCRIPT_DIR}/bin/calculate_prs_admixed.R" \
        --method la_partial \
        --weights "${LA_WEIGHTS}" \
        --tractor_prefix "${DATA_DIR}/tractor/all_chr" \
        ${INDEX_MAP_ARGS[@]+"${INDEX_MAP_ARGS[@]}"} \
        --ancestries "${PRS_ANCESTRIES}" \
        --phenotype "${PHENO}" \
        --trait "${TRAIT}" \
        --output_prefix "${RESULTS_DIR}/${TRAIT}" \
        --threads "${SLURM_CPUS_PER_TASK}" \
        --verbose
fi

echo "Completed PRS method ${METHOD} for trait ${TRAIT}"
