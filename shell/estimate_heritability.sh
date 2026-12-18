#!/bin/bash
# DEBUG-ONLY, not the execution path: an interactive wrapper; production runs use slurm/ or main.nf (shell/README.md)
# Heritability Estimation Shell Wrapper
# Passes its options to bin/estimate_heritability.R

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN_DIR="${SCRIPT_DIR}/../bin"
H2_SCRIPT="${BIN_DIR}/estimate_heritability.R"

usage() {
    cat <<EOF
Heritability and genetic correlation (wraps bin/estimate_heritability.R; see docs/methods/HERITABILITY.md)

Usage: $(basename "$0") --method METHOD [-o PREFIX] [-d DIR] [options of bin/estimate_heritability.R]

Every option other than -o/--output_prefix and -d/--output_dir is passed to the R script as given;
'Rscript bin/estimate_heritability.R --help' lists them all.

METHODS:
    cov_ldsc   cov-LDSC (Luo et al. 2021): in-sample LD scores with the PCs regressed out
               (bin/cov_ldsc_scores.py), then ldsc --h2. Needs --sumstats, --bfile, --cov_file.
    ldsc       Standard LDSC with external LD scores (--ld_scores). Biased for admixed samples.
    greml      GCTA-GREML (--grm, --phenotype, --trait).
    bolt_reml  BOLT-REML (--plink, --phenotype, --trait).
    admix_rg   r_admix with admix-kit (Hou et al. 2023), two-way admixed, quantitative traits only
               (--admix_pfile with .lanc, --phenotype, --trait, --trait_type quantitative).
    s_ldxr     S-LDXR (Shi et al. 2021) between two homogeneous ancestry strata; admixed strata refused.
    A missing tool or input stops the run; no method falls back to another.
    local_ancestry_h2 was removed (it summed squared Tractor betas; not a heritability estimate).

EXAMPLES:
    $(basename "$0") --method cov_ldsc --sumstats LAT1.efs.sumstats.gz --bfile LAT1 \\
        --cov_file LAT1.pcs.txt --trait efs --ancestry LAT1 -o LAT1.efs
    $(basename "$0") --method admix_rg --admix_pfile AAC.chr@ --phenotype pheno.tsv \\
        --trait mrd_level --trait_type quantitative --covariates age,sex -o AAC.mrd

EOF
}

OUTPUT_PREFIX="heritability"
OUTPUT_DIR="."
PASS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        -o|--output_prefix) OUTPUT_PREFIX="$2"; shift 2 ;;
        -d|--output_dir) OUTPUT_DIR="$2"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) PASS+=("$1"); shift ;;
    esac
done

if [[ ! -f "$H2_SCRIPT" ]]; then
    echo "Error: Core R script not found: $H2_SCRIPT" >&2
    exit 1
fi
mkdir -p "$OUTPUT_DIR"
LOG_FILE="${OUTPUT_DIR}/${OUTPUT_PREFIX}.log"
echo "Heritability: Rscript ${H2_SCRIPT} ${PASS[*]} --output_prefix ${OUTPUT_DIR}/${OUTPUT_PREFIX}"
Rscript "$H2_SCRIPT" "${PASS[@]}" --output_prefix "${OUTPUT_DIR}/${OUTPUT_PREFIX}" 2>&1 | tee "$LOG_FILE"
exit "${PIPESTATUS[0]}"
