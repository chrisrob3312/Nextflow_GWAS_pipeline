#!/bin/bash
#SBATCH --job-name=tractor_inputs
#SBATCH --array=1-22
#SBATCH --partition=normal
#SBATCH --time=8:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/tractor_inputs_%A_%a.out
#SBATCH --error=logs/tractor_inputs_%A_%a.err

# ============================================================================
# STEP 0b: Tractor inputs per stratum x chromosome
# ============================================================================
# Local ancestry comes from the genotyping pipeline:
#   RFMix v2 (default)  data/lai/chr<N>.msp.tsv
#   FLARE               data/lai/chr<N>.anc.vcf.gz   (converted here to .msp.tsv)
# Phased genotypes per stratum:  data/vcf/<stratum>/chr<N>.vcf.gz
# Output (read by submit_gwas_array.sh / Tractor-GENESIS, PRS LA-partial, GxG):
#   data/tractor/<stratum>/chr<N>.ancdose.<anc>.tsv.gz
#   data/tractor/<stratum>/chr<N>.hapcount.<anc>.tsv.gz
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

echo "Tractor inputs ready: ${OUT_DIR}/chr${CHR}.{ancdose,hapcount}.{$(echo ${ANCESTRIES} | tr ',' ',')}.tsv.gz"
