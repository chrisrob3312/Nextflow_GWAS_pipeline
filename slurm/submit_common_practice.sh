#!/bin/bash
#SBATCH --job-name=common_practice
#SBATCH --time=48:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
# --partition, --account, --output and --error come from the sbatch command line (docs/HPC_SITE.md).

# ============================================================================
# SLURM job: the COMMON-PRACTICE association engine (10 Dec 2026; docs/COMMON_PRACTICE_2X2.md)
# ============================================================================
# The comparator of the 2 x 2 design: harmonization {naive merge-first, ours} x engine {common practice, ours}.
# Per GrafAnc stratum: SAIGE (binary and quantitative traits: step 1 null GLMM with the GRM of LD-pruned SNPs, step 2
# saddlepoint tests) or SPACox (time-to-event, after one of each related pair is removed), with CP_COVARIATES (this
# study: sex, age at diagnosis) and CP_N_PCS PCs computed within the stratum; then, per trait, a fixed-effect IVW
# meta-analysis across the strata (METAL's STDERR weighting; a variant needs 2 contributing strata). The tables have our engine's columns (docs/SUMSTATS_SCHEMA.md,
# --assoc_model standard), so bin/compare_2x2.R and every reader downstream take them as they are.
#
#   sbatch <site args> slurm/submit_common_practice.sh <stratum> <trait> <model>     one stratum x trait (all chromosomes)
#   sbatch <site args> slurm/submit_common_practice.sh meta <trait> [STRATA]          the strata of one trait, pooled
#
#   sbatch <site args> slurm/submit_common_practice.sh EUR  mrd_level quantitative
#   sbatch <site args> slurm/submit_common_practice.sh LAT1 os  survival
#   sbatch <site args> --dependency=afterok:<ids> slurm/submit_common_practice.sh meta os EUR,AAC,LAT1,LAT2
#
# Inputs: CP_GENO (PLINK hard calls; default the bundle's cohort.hardcall.maf01, or the naive route's set for the naive
# arm), PHENO_IN (default the bundle's phenotypes/phenotypes.tsv), STRATA_FILE (default the bundle's ancestry/strata.tsv,
# or the naive route's GrafAnc strata), CP_DOSAGE_VCF (optional dosages). A survival trait reads <trait>_time /
# <trait>_event (TIME_COL_<trait> / EVENT_COL_<trait>), from TIME_ORIGIN (eoi: minus EOI_COL), as our engine.
# Tools: plink2, Rscript, and SAIGE's step1_fitNULLGLMM.R / step2_SPAtests.R (on PATH, or SAIGE_STEP1 / SAIGE_STEP2:
# e.g. wrappers that run them in the wzhou88/saige image) or the R package SPACox; a missing one stops the job, named.
# Output: <results>/gwas_common_practice/<trait>/<stratum>.sumstats.gz, the tools' raw output in
# <results>/gwas_common_practice/<trait>/<stratum>/raw/, and <results>/gwas_common_practice/<trait>/POOLED.ivw_descriptive.sumstats.gz.
# DRY_RUN=1 prints the command and stops; nothing is activated, created or run.
# ============================================================================
set -euo pipefail
for SCRIPT_DIR in "${GWAS_REPO:-}" "${SLURM_SUBMIT_DIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; do
    [[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] && break
done
[[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] || { echo "ERROR: cannot find the repo (submit from the repo root, or export GWAS_REPO)" >&2; exit 1; }
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
DRY_RUN="${DRY_RUN:-0}"

MODE="${1:?usage: submit_common_practice.sh <stratum> <trait> <model> | meta <trait> [strata]}"
HANDOFF_DIR="${HANDOFF_DIR:-${SCRIPT_DIR}/data/handoff}"
OUT_ROOT="${GWAS_RESULTS}/gwas_common_practice"
THREADS="${SLURM_CPUS_PER_TASK:-1}"

if [[ "${MODE}" == meta ]]; then
    TRAIT="${2:?trait required}"
    STRATA="${3:-}"
    DIR="${OUT_ROOT}/${TRAIT}"
    if [[ "${DRY_RUN}" != 1 ]]; then      # the environment first (as submit_tractor_layout.sh); a dry run activates nothing
        rr_begin common_practice_meta
        source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r
    fi
    if [[ -z "${STRATA}" && "${DRY_RUN}" != 1 ]]; then      # every stratum this trait has a table for
        STRATA="$(find "${DIR}" -maxdepth 1 -name '*.sumstats.gz' ! -name 'POOLED*' -printf '%f\n' 2>/dev/null | sed 's/\.sumstats\.gz$//' | sort | paste -sd, -)"
        [[ -n "${STRATA}" ]] || { echo "ERROR: no <stratum>.sumstats.gz in ${DIR} (run the strata first)" >&2; exit 1; }
    fi
    SKIPPED=""
    if [[ "${DRY_RUN}" != 1 ]]; then
        for s in ${STRATA//,/ }; do
            if [[ ! -s "${DIR}/${s}.sumstats.gz" ]] && grep -qP '^status\tskipped' "${DIR}/${s}/run_counts.tsv" 2>/dev/null; then SKIPPED="${SKIPPED:+${SKIPPED},}${s}"; fi
        done
        if [[ -n "${SKIPPED}" ]]; then
            echo "Strata skipped below MIN_STRATUM_N, left out: ${SKIPPED}"
            STRATA="$(tr ',' '\n' <<< "${STRATA}" | grep -vxF -f <(tr ',' '\n' <<< "${SKIPPED}") | paste -sd, -)"
        fi
    fi
    CMD=(Rscript "${SCRIPT_DIR}/bin/meta_analyze_strata.R" --input_dir "${DIR}" --strata "${STRATA:-<every stratum with a table>}"
         --method fixed --se_source "${CP_META_SE:-$(rr_default CP_META_SE)}" --min_strata 2
         --output "${DIR}/POOLED.ivw_descriptive.sumstats.gz" --threads "${THREADS}")
    [[ -n "${SKIPPED}" ]] && CMD+=(--strata_skipped "${SKIPPED}")
    if [[ "${DRY_RUN}" == 1 ]]; then echo "[DRY-RUN] $(print_cmd "${CMD[@]}")"; exit 0; fi
    rr_args "$(print_cmd "${CMD[@]}")" "${DIR}"/*.sumstats.gz
    "${CMD[@]}"
    echo "Completed the common-practice meta-analysis of ${TRAIT}: ${DIR}/POOLED.ivw_descriptive.sumstats.gz"
    exit 0
fi

STRATUM="${MODE}"
TRAIT="${2:?trait required (a trait.<name> of the settings file; this study: mrd_level, efs, os)}"
MODEL="${3:?model required (binary, quantitative, survival)}"
case "${MODEL}" in binary|quantitative|survival) ;; *) echo "ERROR: model must be binary, quantitative or survival (got ${MODEL})" >&2; exit 1 ;; esac
CP_GENO="${CP_GENO:-${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01}"
PHENO_IN="${PHENO_IN:-${HANDOFF_DIR}/phenotypes/phenotypes.tsv}"
STRATA_FILE="${STRATA_FILE:-${HANDOFF_DIR}/ancestry/strata.tsv}"
CP_DOSAGE_VCF="${CP_DOSAGE_VCF-$(rr_default CP_DOSAGE_VCF)}"

CMD=(bash "${SCRIPT_DIR}/bin/common_practice_gwas.sh"
    --bfile "${CP_GENO}" --pheno "${PHENO_IN}" --trait "${TRAIT}" --model "${MODEL}"
    --stratum "${STRATUM}" --covariates "${CP_COVARIATES-$(rr_default CP_COVARIATES)}" --n_pcs "${CP_N_PCS:-$(rr_default CP_N_PCS)}"
    --out_dir "${OUT_ROOT}/${TRAIT}" --chroms "${CP_CHROMS:-$(rr_default CP_CHROMS)}"
    --min_mac "${CP_MIN_MAC:-$(rr_default CP_MIN_MAC)}" --king_cutoff "${CP_KING_CUTOFF:-$(rr_default CP_KING_CUTOFF)}"
    --min_stratum_n "${MIN_STRATUM_N:-$(rr_default MIN_STRATUM_N)}"
    --valid_mac_min "${VALID_MAC_MIN:-$(rr_default VALID_MAC_MIN)}" --valid_events_min "${VALID_EVENTS_MIN:-$(rr_default VALID_EVENTS_MIN)}"
    --threads "${THREADS}")
CP_FACTOR_COVARIATES="${CP_FACTOR_COVARIATES-$(rr_default CP_FACTOR_COVARIATES)}"
[[ -n "${CP_FACTOR_COVARIATES}" ]] && CMD+=(--factor_covariates "${CP_FACTOR_COVARIATES}")
[[ "${STRATUM}" != POOLED ]] && CMD+=(--strata_file "${STRATA_FILE}")     # POOLED: every sample, no stratum restriction
if [[ "${MODEL}" == survival ]]; then
    CMD+=(--time_col "$(trait_time_col "${TRAIT}")" --event_col "$(trait_event_col "${TRAIT}")"
          --time_origin "${TIME_ORIGIN:-$(rr_default TIME_ORIGIN)}" --eoi_col "${EOI_COL:-$(rr_default EOI_COL)}")
    CP_COX_STRATA="${CP_COX_STRATA-$(rr_default CP_COX_STRATA)}"
    [[ -n "${CP_COX_STRATA}" ]] && CMD+=(--cox_strata "${CP_COX_STRATA}")
fi
[[ -n "${CP_DOSAGE_VCF}" ]] && CMD+=(--dosage_vcf "${CP_DOSAGE_VCF}")

echo "=============================================="
echo "Common practice: stratum ${STRATUM}   trait ${TRAIT}   model ${MODEL}"
echo "=============================================="
if [[ "${DRY_RUN}" == 1 ]]; then echo "[DRY-RUN] $(print_cmd "${CMD[@]}")"; exit 0; fi
rr_begin common_practice
source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r
print_slurm_info
set_thread_env
mkdir -p "${OUT_ROOT}/${TRAIT}"
rr_args "$(print_cmd "${CMD[@]}")" "${PHENO_IN}" "${CP_GENO}.bim" "${CP_GENO}.fam" "${STRATA_FILE}"
rr_sidecar "${OUT_ROOT}/${TRAIT}/${STRATUM}/run_counts.tsv"
"${CMD[@]}"
echo "Completed ${TRAIT} (${MODEL}) | ${STRATUM} | common practice"
