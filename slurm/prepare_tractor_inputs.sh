#!/bin/bash
#SBATCH --job-name=tractor_inputs
#SBATCH --array=1-22
#SBATCH --time=8:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
# --partition, --account, --output and --error come from the sbatch command line

# ============================================================================
# NOT CALLED BY slurm/submit_full_pipeline.sh. The SLURM route to the Tractor files is
# steps 0b-0d there (CP-16, RUN_TRACTOR_PREP=true): slurm/submit_la_extract.sh
# (bin/la_to_tractor.sh, from the bundle's local ancestry) then slurm/submit_tractor_layout.sh
# (per stratum). This script came with the base branch's Tractor tools (7 Dec 2026) and is kept
# as a by-hand helper only. As written it does not fit this repo's SLURM chassis:
#   - it finds the repo from its own path, which under sbatch is Slurm's spool copy (the chassis
#     scripts use GWAS_REPO / SLURM_SUBMIT_DIR), so a plain sbatch stops at the 'source' line;
#   - it activates no environment (extract_tractor_tracts.py needs a Python with numpy, and both
#     scripts must be on PATH); give --partition, --account, --output and --error to sbatch;
#   - it reads data/lai/chr<N>.{msp.tsv,anc.vcf.gz} and data/vcf/<stratum>/chr<N>.vcf.gz, which
#     nothing in the chassis writes, and fixes each stratum's ancestries (AAC: EUR,AFR; else
#     EUR,AFR,AMR) instead of reading its ancestries.txt (step 0c).
# Its output names are the repo's one convention (as bin/la_to_tractor.sh writes them).
# ============================================================================
# Tractor inputs per stratum x chromosome (by hand)
# ============================================================================
# Local ancestry comes from the genotyping pipeline:
#   RFMix v2 (default)  data/lai/chr<N>.msp.tsv
#   FLARE               data/lai/chr<N>.anc.vcf.gz   (converted here to .msp.tsv)
# Phased genotypes per stratum:  data/vcf/<stratum>/chr<N>.vcf.gz
# Output (read by submit_gwas_array.sh / Tractor-GENESIS, PRS LA-partial, GxG):
#   data/tractor/<stratum>/chr<N>.dosage.<anc>.txt.gz
#   data/tractor/<stratum>/chr<N>.hapcount.<anc>.txt.gz
#
# Usage:
#   sbatch prepare_tractor_inputs.sh <stratum> [rfmix|flare]
#   LAI_FORMAT=flare LAI_RENAME='NAT=AMR' sbatch prepare_tractor_inputs.sh LAT1
# ============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
print_slurm_info
set_thread_env

STRATUM="${1:?stratum required (AAC, LAT1, LAT2, LATINO, POOLED, ...)}"
LAI_FORMAT="${2:-${LAI_FORMAT:-rfmix}}"          # rfmix (default) | flare
CHR="${SLURM_ARRAY_TASK_ID}"

DATA_DIR="${SCRIPT_DIR}/data"
LAI_DIR="${LAI_DIR:-${DATA_DIR}/lai}"
VCF="${VCF:-${DATA_DIR}/vcf/${STRATUM}/chr${CHR}.vcf.gz}"
OUT_DIR="${DATA_DIR}/tractor/${STRATUM}"
mkdir -p "${OUT_DIR}"

case "${STRATUM}" in
    AAC)  ANCESTRIES="${ANCESTRIES:-EUR,AFR}" ;;
    *)    ANCESTRIES="${ANCESTRIES:-EUR,AFR,AMR}" ;;
esac

echo "Stratum ${STRATUM} | chr${CHR} | LAI format ${LAI_FORMAT} | populations ${ANCESTRIES}"
[[ -f "${VCF}" ]] || { echo "ERROR: phased VCF not found: ${VCF}"; exit 1; }

if [[ "${LAI_FORMAT}" == "flare" ]]; then
    FLARE="${LAI_DIR}/chr${CHR}.anc.vcf.gz"
    [[ -f "${FLARE}" ]] || { echo "ERROR: FLARE output not found: ${FLARE}"; exit 1; }
    MAP_ARG=""; [[ -n "${LAI_GENETIC_MAP:-}" ]] && MAP_ARG="--genetic-map ${LAI_GENETIC_MAP}"
    RENAME_ARG=""; [[ -n "${LAI_RENAME:-}" ]] && RENAME_ARG="--rename ${LAI_RENAME}"
    flare_to_msp.py --flare-vcf "${FLARE}" --output-prefix "${OUT_DIR}/chr${CHR}.flare" ${MAP_ARG} ${RENAME_ARG}
    MSP=$(ls "${OUT_DIR}"/chr${CHR}.flare.*.msp.tsv | head -1)
else
    MSP="${LAI_DIR}/chr${CHR}.msp.tsv"
    [[ -f "${MSP}" ]] || MSP="${LAI_DIR}/chr${CHR}.rfmix.msp.tsv"
    [[ -f "${MSP}" ]] || { echo "ERROR: RFMix MSP not found: ${LAI_DIR}/chr${CHR}.msp.tsv"; exit 1; }
fi

extract_tractor_tracts.py \
    --vcf "${VCF}" \
    --msp "${MSP}" \
    --populations "${ANCESTRIES}" \
    --output-prefix "${OUT_DIR}/chr${CHR}"

echo "Tractor inputs ready: ${OUT_DIR}/chr${CHR}.{dosage,hapcount}.{${ANCESTRIES}}.txt.gz"
