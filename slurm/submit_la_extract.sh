#!/bin/bash
#SBATCH --job-name=la_extract
#SBATCH --array=1-22
#SBATCH --time=6:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
# --partition, --account, --output and --error come from the sbatch command line
# (slurm/submit_full_pipeline.sh, or the direct-submit form in docs/HPC_SITE.md).

# ============================================================================
# Local ancestry -> Tractor files, one chromosome per array task, in the lai env (CP-16)
# ============================================================================
# The bundle's manifest says which caller made its local ancestry ('# lai_method'; bin/slurm_utils.sh
# bundle_lai_method): rfmix2 (RFMix v2, the default since 9 Dec 2026) or flare (absent = flare). Either way it
# writes the cohort's Tractor files
#   data/tractor/cohort/chr<N>.hapcount.<LABEL>.txt.gz, data/tractor/cohort/chr<N>.dosage.<LABEL>.txt.gz
# with bin/la_to_tractor.sh (Tractor's own extraction, labels, then bin/la_tractor_check.py):
#   rfmix2: HANDOFF_DIR/genotypes/chr<N>.phased.dose.vcf.gz (phased GT; DS and HDS are not read) restricted to the
#           positions of HANDOFF_DIR/genotypes/cohort.hardcall.maf01.bim, with HANDOFF_DIR/local_ancestry/rfmix2/
#           chr<N>.msp.tsv, through extract_tracts.py; labels from the msp's own code line;
#   flare:  HANDOFF_DIR/local_ancestry/flare/chr<N>.anc.vcf.gz through extract_tracts_flare.py; labels from
#           HANDOFF_DIR/local_ancestry/flare_index_map.tsv.
# The extraction is single-threaded: one CPU per task. slurm/submit_tractor_layout.sh then splits these per stratum.
#
#   sbatch <site args> slurm/submit_la_extract.sh
#   DRY_RUN=1 bash slurm/submit_la_extract.sh        prints the command for chromosome 1; runs nothing
# ============================================================================
set -euo pipefail
for SCRIPT_DIR in "${GWAS_REPO:-}" "${SLURM_SUBMIT_DIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; do
    [[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] && break
done
[[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] || { echo "ERROR: cannot find the repo (submit from the repo root, or export GWAS_REPO)" >&2; exit 1; }
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
DRY_RUN="${DRY_RUN:-0}"
if [[ "${DRY_RUN}" != 1 ]]; then
    rr_begin la_extract
    source "${SCRIPT_DIR}/bin/activate_env.sh" lai
fi

CHR="${SLURM_ARRAY_TASK_ID:-1}"
HANDOFF_DIR="${HANDOFF_DIR:-${SCRIPT_DIR}/data/handoff}"
LAI_METHOD="$(bundle_lai_method)" || exit 1
OUT="${SCRIPT_DIR}/data/tractor/cohort/chr${CHR}"
if [[ "${LAI_METHOD}" == rfmix2 ]]; then
    VCF="${HANDOFF_DIR}/genotypes/chr${CHR}.phased.dose.vcf.gz"
    LAI="${HANDOFF_DIR}/local_ancestry/rfmix2/chr${CHR}.msp.tsv"
    SITES="${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01.bim"
    CMD=(bash "${SCRIPT_DIR}/bin/la_to_tractor.sh" rfmix2 "${VCF}" "${LAI}" "${OUT}" --sites "${SITES}")
    INPUTS=("${VCF}" "${LAI}" "${SITES}")
else
    VCF="${HANDOFF_DIR}/local_ancestry/flare/chr${CHR}.anc.vcf.gz"
    LAI="${HANDOFF_DIR}/local_ancestry/flare_index_map.tsv"
    CMD=(bash "${SCRIPT_DIR}/bin/la_to_tractor.sh" flare "${VCF}" "${LAI}" "${OUT}")
    INPUTS=("${VCF}" "${LAI}")
fi
echo "Local ancestry: lai_method ${LAI_METHOD} (the bundle's manifest)"
if [[ "${DRY_RUN}" == 1 ]]; then echo "[DRY-RUN] $(print_cmd "${CMD[@]}")"; exit 0; fi
rr_args "$(print_cmd "${CMD[@]}")" "${INPUTS[@]}"
"${CMD[@]}"
echo "Completed chr${CHR}: ${OUT}.{hapcount,dosage}.<label>.txt.gz"
