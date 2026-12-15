#!/bin/bash
#SBATCH --job-name=unrelated_set
#SBATCH --time=2:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
# --partition, --account, --output and --error come from the sbatch command line
# (slurm/submit_full_pipeline.sh, or the direct-submit form in docs/HPC_SITE.md).

# ============================================================================
# STEP 1a: the survival and binary traits' unrelated set of each analysis, and the primary models it implies
# ============================================================================
# Decisions GW-11 (30 Nov 2026) and RL-1, RL-2, the auto switch (1 Dec 2026). Once per launch, after step 0 and
# before any survival fit, bin/unrelated_set.R chooses one unrelated set PER ANALYSIS: each stratum of
# STRATA_LIST (its members in the bundle's strata.tsv) and POOLED (everyone), within this launch's SAMPLE_SUBSET
# and without the heterozygosity outliers it leaves out (HET_OUTLIERS=exclude) or the samples of EXCLUDE_SAMPLES, so
# nobody is dropped for a relative who is not in that analysis. Of each pair whose PC-Relate kinship (step 0's
# results/pcair/cohort.pcrelate.kinship.rds, the bundle's, unchanged) is above SURVIVAL_KIN_THRESH, repeatedly
# the person with the most relatives still in the set goes; ties: the lower call rate (the bundle's .bed), then a
# seeded random pick (SURVIVAL_TIE_SEED), never the ID. It reads no outcome; the phenotype file only when
# SAMPLE_SUBSET is set (its ID and subset columns). Step 0's duplicates / MZ twins are not candidates.
# SURVIVAL_RELATEDNESS=auto: per analysis, the primary survival model is Cox on its unrelated set when at most
# SURVIVAL_REMOVED_WARN_SHARE of its candidates leave it, else the Cox frailty model on everyone with the GRM;
# unrelated: Cox on the unrelated set everywhere (a WARNING above the share). The binary traits (BINARY_RELATEDNESS,
# decided 2 Dec 2026) read the same sets: auto = logistic regression on the set at most the same share, else the
# GENESIS logistic mixed model with the GRM on everyone; unrelated = the set everywhere.
# Writes <results>/relatedness/unrelated.<analysis>.kept.txt, unrelated.removed.tsv and unrelated.counts.tsv (the
# decision table every survival GWAS task, GxG and PRS validation read; results/<RUN_LABEL>/ for a labelled run),
# the run record's relatedness.tsv, one sample-accounting row per analysis, and the verdict unrelated_set, which
# every survival GWAS task's QC gate requires (QC_REQUIRE_UNRELATED).
#
# Usage (normally submitted by slurm/submit_full_pipeline.sh when a survival trait runs with
# SURVIVAL_RELATEDNESS=auto or unrelated, or a binary trait with BINARY_RELATEDNESS=auto or unrelated; by hand, from
# the repo root, after step 0, with the site arguments of docs/HPC_SITE.md "Submitting one script by hand"):
#   sbatch <site args> slurm/submit_unrelated_set.sh [<survival mode> <binary mode>]
# The two modes (auto | unrelated | none) say which decisions the table carries; the launcher passes them (none for
# a trait type this launch does not run, or whose rule keeps everyone). Without them: SURVIVAL_RELATEDNESS and
# BINARY_RELATEDNESS, each none unless auto or unrelated.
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
OUT_DIR="${GWAS_RESULTS:-${SCRIPT_DIR}/results}/relatedness"   # this launch's (results/<RUN_LABEL>/relatedness)
KIN="${PCAIR_DIR}/cohort.pcrelate.kinship.rds"          # PC-Relate kinship, scaleKin = 1 (not the GRM)
DUPS="${PCAIR_DIR}/cohort.removed_duplicates.tsv"       # step 0's duplicates / MZ twins (CP-13)
STRATA_FILE="${STRATA_FILE:-${HANDOFF_DIR}/ancestry/strata.tsv}"
GENO_PREFIX="${GENO:-${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01}"   # its .bed: the call rates of the tie-break
_set_mode() { [[ "$1" == auto || "$1" == unrelated ]] && echo "$1" || echo none; }
MODE="${1:-$(_set_mode "${SURVIVAL_RELATEDNESS:-$(rr_default SURVIVAL_RELATEDNESS)}")}"              # the survival traits
BINARY_MODE="${2:-$(_set_mode "${BINARY_RELATEDNESS:-$(rr_default BINARY_RELATEDNESS)}")}"           # the binary traits (2 Dec 2026)
for m in "${MODE}" "${BINARY_MODE}"; do
    [[ "$m" == auto || "$m" == unrelated || "$m" == none ]] || { echo "ERROR: step 1a mode '${m}': auto, unrelated or none" >&2; exit 2; }
done
[[ "${MODE}" != none || "${BINARY_MODE}" != none ]] \
    || { echo "ERROR: SURVIVAL_RELATEDNESS=${SURVIVAL_RELATEDNESS:-$(rr_default SURVIVAL_RELATEDNESS)}, BINARY_RELATEDNESS=${BINARY_RELATEDNESS:-$(rr_default BINARY_RELATEDNESS)}: step 1a chooses unrelated sets for auto or unrelated only (frailty, spagrm and grm keep everyone)" >&2; exit 2; }
# The analyses: every stratum of this launch, and POOLED (everyone: STRATA_LIST=POOLED, GxG's pooled task, PRS
# validation). STRATA_LIST=POOLED alone: POOLED only.
STRATA_RUN="${STRATA_LIST:-$(bundle_strata)}" || exit 1
ANALYSES="${STRATA_RUN}"; [[ ",${STRATA_RUN}," == *,POOLED,* ]] || ANALYSES="${STRATA_RUN},POOLED"
SAMPLE_SUBSET="${SAMPLE_SUBSET-$(rr_default SAMPLE_SUBSET)}"
HET_OUTLIERS="${HET_OUTLIERS:-$(rr_default HET_OUTLIERS)}"
HET_FLAGS="${HANDOFF_DIR}/qc/heterozygosity_flags.tsv"

CMD=(Rscript "${SCRIPT_DIR}/bin/unrelated_set.R"
    --kinship "${KIN}"
    --exclude "${DUPS}"
    --thresh "${SURVIVAL_KIN_THRESH:-$(rr_default SURVIVAL_KIN_THRESH)}"
    --warn_share "${SURVIVAL_REMOVED_WARN_SHARE:-$(rr_default SURVIVAL_REMOVED_WARN_SHARE)}"
    --seed "${SURVIVAL_TIE_SEED:-$(rr_default SURVIVAL_TIE_SEED)}"
    --mode "${MODE}"
    --binary_mode "${BINARY_MODE}"
    --analyses "${ANALYSES}"
    --call_rate_bed "${GENO_PREFIX}"
    --out_prefix "${OUT_DIR}/unrelated")
[[ -f "${STRATA_FILE}" || "${ANALYSES}" == POOLED ]] || { [[ "${DRY_RUN}" == 1 ]] || { echo "ERROR: ${STRATA_FILE} is missing (the strata of ${ANALYSES})" >&2; exit 1; }; }
[[ -f "${STRATA_FILE}" ]] && CMD+=(--strata_file "${STRATA_FILE}")
INPUTS=("${KIN}" "${DUPS}" "${GENO_PREFIX}.fam")
[[ -f "${STRATA_FILE}" ]] && INPUTS+=("${STRATA_FILE}")
# The analysis's people: SAMPLE_SUBSET (its column of the phenotype file: the ID and that column are all that is
# read), and the heterozygosity outliers (QC-3: left out with HET_OUTLIERS=exclude, so they never cost a relative
# a place)
if [[ -n "${SAMPLE_SUBSET}" ]]; then
    SUBSET_PHENO="${PHENO_IN:-${HANDOFF_DIR}/phenotypes/phenotypes.tsv}"
    CMD+=(--sample_subset "${SAMPLE_SUBSET}" --phenotype "${SUBSET_PHENO}"); INPUTS+=("${SUBSET_PHENO}")
fi
if [[ "${HET_OUTLIERS}" == exclude ]]; then
    CMD+=(--het_flags "${HET_FLAGS}" --het_exclude outliers); INPUTS+=("${HET_FLAGS}")
fi
# The owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026): no listed sample is a candidate, so none costs a relative a place
EXCL_FILE="$(exclusion_file)"
if [[ -n "${EXCL_FILE}" ]]; then CMD+=(--sample_exclusions "${EXCL_FILE}"); INPUTS+=("${EXCL_FILE}"); fi

if [[ "${DRY_RUN}" == 1 ]]; then
    echo "[DRY-RUN] QC gate: bin/qc_gate.sh --require ${QC_REQUIRE_STRUCTURE} --dir ${GWAS_QC_DIR:-}"
    echo "[DRY-RUN] $(print_cmd "${CMD[@]}")"
    exit 0
fi
# QC gate (CP-11): the structure step's verdicts (its duplicates list is read here)
qc_gate_or_exit "${QC_REQUIRE_STRUCTURE}" "the unrelated sets"
for f in "${KIN}" "${DUPS}"; do
    [[ -e "$f" ]] || { echo "ERROR: ${f} is missing (step 0, slurm/submit_pcair.sh, writes it)" >&2; exit 1; }
done
if [[ "${HET_OUTLIERS}" == exclude && ! -s "${HET_FLAGS}" ]]; then
    echo "ERROR: HET_OUTLIERS=exclude, but ${HET_FLAGS} is missing (the bundle's heterozygosity flags; HET_OUTLIERS=keep, with a RUN_LABEL, keeps everyone)" >&2; exit 1
fi
mkdir -p "${OUT_DIR}"
rr_args "$(print_cmd "${CMD[@]}")" "${INPUTS[@]}"
"${CMD[@]}"

echo "Completed: the unrelated sets and models (survival ${MODE}, binary ${BINARY_MODE}) of ${ANALYSES} -> ${OUT_DIR}/unrelated.counts.tsv"
