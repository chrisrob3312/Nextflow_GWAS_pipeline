#!/bin/bash
#SBATCH --job-name=tractor_genesis
#SBATCH --array=1-22
#SBATCH --time=24:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
# --partition, --account, --output and --error come from the sbatch command line
# (slurm/submit_full_pipeline.sh, or the direct-submit form in docs/HPC_SITE.md).

# ============================================================================
# SLURM Array Job: Tractor-GENESIS GWAS by Chromosome
# ============================================================================
# ALL traits go through the same Tractor-GENESIS adapter so results are
# comparable. This study's traits (config/gwas_settings.txt):
#   mrd_level -> quantitative (GENESIS linear mixed model null; the four end-of-induction MRD levels,
#                              1 < 0.01%, 2 0.01-0.099%, 3 0.1-0.99%, 4 >= 1%, as a linear trend)
#   efs       -> survival     (time-to-event; SURVIVAL_RELATEDNESS, below)
#   os        -> survival
# A binary (0/1) trait runs the GENESIS logistic null (BINARY_RELATEDNESS, below). This study has none since 11 Dec 2026
# (owner decision D1: binary end-of-induction MRD, mrd, is not analysed; MRD enters as mrd_level); the model stays.
# Relatives (decisions GW-11, 30 Nov 2026; RL-1 and the auto switch, 1 Dec 2026): a quantitative trait keeps the GRM in
# its GENESIS linear null. A binary trait (BINARY_RELATEDNESS, decided 2 Dec 2026: the survival rule) reads step 1a's
# binary decision for its analysis: auto (this study) = logistic regression (the GENESIS null without the GRM) on the
# analysis's unrelated set when at most SURVIVAL_REMOVED_WARN_SHARE of its candidates left it, else the GENESIS logistic
# mixed model with the GRM, everyone (P_JOINT then the uncorrected score test, said in its table); unrelated = the set;
# grm = the GRM, everyone (ARM=binary_grm). A survival trait reads, when it runs, step 1a's decision for its analysis
# (this stratum; <results>/relatedness/unrelated.counts.tsv, slurm/submit_unrelated_set.sh): with
# SURVIVAL_RELATEDNESS=auto (this study) the task gets BOTH inputs, the analysis's unrelated set
# (unrelated.<stratum>.kept.txt, re-checked against the PC-Relate kinship) and the GRM, and the adapter fits Cox
# (coxph) on the set when at most SURVIVAL_REMOVED_WARN_SHARE of the analysis's candidates left it, else coxme on
# the GRM, everyone; with unrelated, Cox on the set; its QC gate also requires step 1a's verdict (unrelated_set).
# With SURVIVAL_RELATEDNESS=frailty (ARM=survival_frailty) it gets the GRM and a coxme frailty on every sample.
# Either coxme route stops if coxme is not installed. With SURVIVAL_RELATEDNESS=spagrm (2 Dec 2026; ARM=survival_spagrm)
# it gets the GRM (SPAGRM's sparse GRM) and the bundle's PLINK hard calls (GENO, default
# $HANDOFF_DIR/genotypes/cohort.hardcall.maf01: the related pairs' pairwise IBD probabilities), Cox on every sample
# without a frailty, and P_TOTAL by SPAGRM (it stops if the R package GRAB is not installed); no step 1a.
# Heterozygosity outliers (QC-3, 1 Dec 2026): HET_OUTLIERS=exclude leaves the bundle's |z| > 4 outliers
# (qc/heterozygosity_flags.tsv) out of every trait, the review group stays; keep (ARM=het_keep_all) keeps everyone.
# The owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026): every sample of the list leaves every trait.
#
# Usage (normally submitted by slurm/submit_full_pipeline.sh; by hand, from the repo root,
# with the site arguments of docs/HPC_SITE.md "Submitting one script by hand"):
#   sbatch <site args> slurm/submit_gwas_array.sh <stratum> <trait> <model>
#
#   sbatch <site args> slurm/submit_gwas_array.sh LAT1 os  survival
#   sbatch <site args> slurm/submit_gwas_array.sh LAT1 efs survival
#   sbatch <site args> slurm/submit_gwas_array.sh LAT1 <binary trait> binary   (another study's; this study declares none since 11 Dec 2026, D1)
#   sbatch <site args> slurm/submit_gwas_array.sh LAT1 mrd_level quantitative
#
# A survival trait reads columns <trait>_time and <trait>_event (efs_time/efs_event, os_time/os_event,
# as docs/HANDOFF_CONTRACT.md names them); TIME_COL_<trait> / EVENT_COL_<trait> override one trait.
# Survival traits: TIME_ORIGIN=eoi counts time from the landmark in EOI_COL (time - EOI_COL; a
# sample with its event or censoring at or before it is left out); COX_STRATA gives each level of a
# column its own baseline hazard; COX_EXTRA_COVARIATES adds covariates for the survival traits only
# (this study: mrd_level, one trend term, whole cohort); COX_STUDY_TERM (this study: strata) puts the study
# group (STUDY_GROUP_COL) into every survival model, as Cox strata or as a factor covariate, the other form
# for the lead SNPs, small study groups merged per MIN_EVENTS_PER_STUDY and STUDY_PERIODS (decided 1 Dec 2026;
# a FACTOR_COVARIATES entry on the same column is left out of a survival task). FACTOR_COVARIATES (column:reference) are
# categorical covariates; SAMPLE_SUBSET (column=value[,value...]) restricts every trait to a
# sub-cohort; VARIANT_INCLUDE tests only the listed variants. Values: the settings file
# (config/gwas_settings.txt), else the environment the launcher exported (bin/run_record.sh).
# STRATUM=POOLED is the whole cohort: the cohort PCs, data/tractor/cohort/chr<N> and
# data/tractor/ancestries.txt.
# The adapter checks every sample in the stratum's Tractor files against STRATA_FILE
# (default $HANDOFF_DIR/ancestry/strata.tsv) when it exists, and
# skips the stratum (exit 0, no results) below MIN_STRATUM_N analysable samples; the run
# record reads its counts from results/gwas/<trait>/<stratum>/chr<N>.run_counts.tsv.
# Numbered Tractor files (anc0, ...) are read only with ANC_INDEX_MAP (default
# $HANDOFF_DIR/local_ancestry/flare_index_map.tsv).
# The ancestries come from data/tractor/<stratum>/ancestries.txt; a stratum without
# that file is refused (docs/HANDOFF_CONTRACT.md).
# Output: results/gwas/<trait>/<stratum>/chr<N>.tractor_genesis.tsv.gz
#
# DRY_RUN=1 prints the Rscript command one task would run and stops; nothing is
# activated, created or run. Outside an array it shows chromosome 1:
#   DRY_RUN=1 bash slurm/submit_gwas_array.sh EUR os survival
# ============================================================================

set -euo pipefail

# Repo root. Slurm runs a batch script from a copy in its spool directory, so this file's own
# path does not lead back to the repo inside a job. The launcher exports GWAS_REPO; a direct
# sbatch from the repo root leaves the repo in SLURM_SUBMIT_DIR; `bash slurm/...` uses the path.
for SCRIPT_DIR in "${GWAS_REPO:-}" "${SLURM_SUBMIT_DIR:-}" "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; do
    [[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] && break
done
[[ -f "${SCRIPT_DIR}/bin/slurm_utils.sh" ]] || { echo "ERROR: cannot find the repo (submit from the repo root, or export GWAS_REPO)" >&2; exit 1; }
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
DRY_RUN="${DRY_RUN:-0}"
if [[ "${DRY_RUN}" != 1 ]]; then
    rr_begin gwas         # run record row first, so a failure from here on is recorded too
    source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r     # conda env gwas-r, TMPDIR on disk (docs/HPC_SITE.md)
    print_slurm_info
    set_thread_env
    # The adapter forks --threads (SLURM_CPUS_PER_TASK) workers: each runs single-threaded BLAS /
    # OpenMP, or the workers' BLAS threads oversubscribe the cores (30 Nov 2026)
    single_threaded_math_libs "${SLURM_CPUS_PER_TASK:-1}"
fi

STRATUM="${1:?stratum required (EUR, AAC, LAT1, LAT2, EAS, SAS, OTHER, POOLED)}"
TRAIT="${2:?trait required (a trait.<name> of the settings file; this study: mrd_level, efs, os)}"
MODEL="${3:-survival}"
CHR="${SLURM_ARRAY_TASK_ID:-}"
if [[ -z "${CHR}" ]]; then
    if [[ "${DRY_RUN}" == 1 ]]; then
        CHR=1; echo "(dry run outside an array: showing chromosome 1 of 1-22)"
    else
        echo "ERROR: SLURM_ARRAY_TASK_ID is empty; this script runs as a 22-task array (chromosome = task id)" >&2
        exit 1
    fi
fi

echo "=============================================="
echo "Stratum: ${STRATUM}   Trait: ${TRAIT}   Model: ${MODEL}   Chr: ${CHR}"
echo "=============================================="

DATA_DIR="${SCRIPT_DIR}/data"
RESULTS_DIR="${GWAS_RESULTS}/gwas/${TRAIT}/${STRATUM}"
[[ "${DRY_RUN}" == 1 ]] || mkdir -p "${RESULTS_DIR}"

# Phenotype with PCs and the GRM come from step 0 (slurm/submit_pcair.sh): this stratum's
# within-stratum PCs (results/pcair/<S>.phenotypes.with_pcs.tsv), the cohort PCs for POOLED, and
# the shipped GRM, unchanged. No silent fallback: without step 0's output the task stops. PHENO /
# KINSHIP set explicitly win. With STRUCTURE_SOURCE=compute only cohort PCs exist, and every
# stratum uses them (logged).
PCAIR_DIR="${SCRIPT_DIR}/results/pcair"
HANDOFF_DIR="${HANDOFF_DIR:-${SCRIPT_DIR}/data/handoff}"
# PC_SCALE (B-05): stratum (default) = the stratum's within-stratum PCs; cohort = the cohort PCs
PC_SCALE="${PC_SCALE:-$(rr_default PC_SCALE)}"
USE_COHORT_PCS=0
[[ "${STRATUM}" == POOLED || "${PC_SCALE}" == cohort ]] && USE_COHORT_PCS=1
if [[ -z "${PHENO:-}" ]]; then
    if [[ ${USE_COHORT_PCS} == 0 && -f "${PCAIR_DIR}/${STRATUM}.phenotypes.with_pcs.tsv" ]]; then
        PHENO="${PCAIR_DIR}/${STRATUM}.phenotypes.with_pcs.tsv"
    elif [[ ( ${USE_COHORT_PCS} == 1 || "${STRUCTURE_SOURCE:-$(rr_default STRUCTURE_SOURCE)}" == compute ) && -f "${PCAIR_DIR}/cohort.phenotypes.with_pcs.tsv" ]]; then
        PHENO="${PCAIR_DIR}/cohort.phenotypes.with_pcs.tsv"
        if [[ "${STRATUM}" != POOLED ]]; then
            if [[ "${PC_SCALE}" == cohort ]]; then echo "Note: PC_SCALE=cohort, so ${STRATUM} uses cohort-scale PCs"
            else echo "Note: STRUCTURE_SOURCE=compute, so ${STRATUM} uses cohort-scale PCs"; fi
        fi
    elif [[ "${DRY_RUN}" == 1 ]]; then
        PHENO="${PCAIR_DIR}/$([[ ${USE_COHORT_PCS} == 1 ]] && echo cohort || echo "${STRATUM}").phenotypes.with_pcs.tsv"
        echo "(dry run: ${PHENO} is written by step 0, which has not run)"
    else
        echo "ERROR: no phenotype with PCs for ${STRATUM} in ${PCAIR_DIR} (run step 0, slurm/submit_pcair.sh, first)" >&2
        exit 1
    fi
fi
# Relatives in a survival trait (SURVIVAL_RELATEDNESS): unrelated fits no GRM, so KINSHIP is not read; auto passes
# the GRM too (the adapter uses it when step 1a's decision for this analysis is the frailty model); the unrelated
# set and the decision come from step 1a. Every other task: the GRM.
SURV_REL=""
if [[ "${MODEL}" == survival ]]; then SURV_REL="${SURVIVAL_RELATEDNESS:-$(rr_default SURVIVAL_RELATEDNESS)}"; fi
# A binary trait (2 Dec 2026): the same step 1a inputs under its own setting; REL_OPT is the adapter's option for this trait
BIN_REL=""; REL_OPT="--survival_relatedness"; REL_VAR=SURVIVAL_RELATEDNESS
if [[ "${MODEL}" == binary ]]; then
    BIN_REL="${BINARY_RELATEDNESS:-$(rr_default BINARY_RELATEDNESS)}"; REL_OPT="--binary_relatedness"; REL_VAR=BINARY_RELATEDNESS
    [[ "${BIN_REL}" == grm ]] || SURV_REL="${BIN_REL}"      # auto / unrelated: the same inputs and gate as a survival trait
fi
if [[ "${SURV_REL}" == unrelated || "${SURV_REL}" == auto ]]; then
    REL_DIR="${GWAS_RESULTS}/relatedness"                            # step 1a (slurm/submit_unrelated_set.sh)
    REL_DECISION="${REL_DIR}/unrelated.counts.tsv"                    # each analysis's set, share and primary model
    UNREL_KEEP="${REL_DIR}/unrelated.${STRATUM}.kept.txt"             # this analysis's unrelated set
    UNREL_KIN="${PCAIR_DIR}/cohort.pcrelate.kinship.rds"            # the kinship it was chosen on (scaleKin = 1)
    UNREL_THRESH="${SURVIVAL_KIN_THRESH:-$(rr_default SURVIVAL_KIN_THRESH)}"
fi
SPAGRM_PLINK=""
if [[ "${SURV_REL}" == spagrm ]]; then
    SPAGRM_PLINK="${GENO:-${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01}"   # the related pairs' pairwise IBD (GRAB::getPairwiseIBD)
fi
if [[ "${SURV_REL}" == unrelated ]]; then
    echo "Phenotype: ${PHENO}"
    echo "Relatives: ${REL_VAR}=unrelated: no GRM; $([[ "${MODEL}" == binary ]] && echo "logistic regression" || echo "Cox") on this analysis's unrelated set ${UNREL_KEEP} (kinship > ${UNREL_THRESH})"
else
    if [[ -z "${KINSHIP:-}" ]]; then
        KINSHIP="${PCAIR_DIR}/cohort.pcrelate.grm.rds"
        if [[ ! -e "${KINSHIP}" && "${DRY_RUN}" != 1 ]]; then
            echo "ERROR: no GRM at ${KINSHIP} (run step 0, slurm/submit_pcair.sh, first)" >&2
            exit 1
        fi
    elif [[ ! -f "${KINSHIP}" || ! -r "${KINSHIP}" ]]; then
        # A KINSHIP set explicitly that is missing or unreadable stops the task (30 Nov 2026): the
        # adapter used to fit the null without the GRM, filed only as INFO. A dry run says so and goes on.
        if [[ "${DRY_RUN}" == 1 ]]; then echo "WARNING: KINSHIP=${KINSHIP} is missing or unreadable (a task would stop)"
        else echo "ERROR: KINSHIP=${KINSHIP} is missing or unreadable (the GRM, e.g. ${PCAIR_DIR}/cohort.pcrelate.grm.rds)" >&2; exit 1; fi
    fi
    echo "Phenotype: ${PHENO}"; echo "GRM: ${KINSHIP}"
    if [[ "${SURV_REL}" == frailty ]]; then echo "Relatives: SURVIVAL_RELATEDNESS=frailty: coxme frailty on the GRM, every sample"; fi
    if [[ "${SURV_REL}" == spagrm ]]; then
        echo "Relatives: SURVIVAL_RELATEDNESS=spagrm: Cox on every sample, no frailty; P_TOTAL by SPAGRM on the GRM's related pairs, their pairwise IBD from ${SPAGRM_PLINK}.bed; the Tractor terms not tested"
        if [[ ! -s "${SPAGRM_PLINK}.bed" && "${DRY_RUN}" != 1 ]]; then
            echo "ERROR: SURVIVAL_RELATEDNESS=spagrm reads the PLINK hard calls ${SPAGRM_PLINK}.bed/.bim/.fam (the relatives' pairwise IBD), which do not exist (GENO overrides the path)" >&2
            exit 1
        fi
    fi
    if [[ "${BIN_REL}" == grm ]]; then echo "Relatives: BINARY_RELATEDNESS=grm: the GENESIS logistic mixed model with the GRM, every sample (P_JOINT the uncorrected score test)"; fi
    if [[ "${SURV_REL}" == auto ]]; then
        if [[ "${MODEL}" == binary ]]; then
            echo "Relatives: BINARY_RELATEDNESS=auto: decided when the adapter runs, from step 1a's ${REL_DECISION} (analysis ${STRATUM}):" \
                 "logistic regression on ${UNREL_KEEP} when at most SURVIVAL_REMOVED_WARN_SHARE=${SURVIVAL_REMOVED_WARN_SHARE:-$(rr_default SURVIVAL_REMOVED_WARN_SHARE)} of its candidates left it, else the GENESIS logistic mixed model with the GRM above, everyone"
        else
            echo "Relatives: SURVIVAL_RELATEDNESS=auto: decided when the adapter runs, from step 1a's ${REL_DECISION} (analysis ${STRATUM}):" \
                 "Cox on ${UNREL_KEEP} when at most SURVIVAL_REMOVED_WARN_SHARE=${SURVIVAL_REMOVED_WARN_SHARE:-$(rr_default SURVIVAL_REMOVED_WARN_SHARE)} of its candidates left it, else coxme on the GRM above, everyone"
        fi
        if [[ "${DRY_RUN}" != 1 && -s "${REL_DECISION}" ]]; then
            awk -F'\t' -v a="${STRATUM}" -v b="$([[ "${MODEL}" == binary ]] && echo 1 || echo 0)" '/^##/ {next} !h {h = 1; for (i = 1; i <= NF; i++) c[$i] = i; next}
                $c["analysis"] == a {print "Relatives: step 1a decided for " a ": " (b ? $c["binary_primary"] " (" $c["binary_reason"] ")" : $c["primary"] " (" $c["reason"] ")")}' "${REL_DECISION}"
        fi
    fi
fi
TRACTOR_PREFIX="${DATA_DIR}/tractor/${STRATUM}/chr${CHR}"
ANC_FILE="${DATA_DIR}/tractor/${STRATUM}/ancestries.txt"
if [[ "${STRATUM}" == POOLED ]]; then     # the whole cohort: step 0b's files and the cohort's list
    TRACTOR_PREFIX="${DATA_DIR}/tractor/cohort/chr${CHR}"
    ANC_FILE="${DATA_DIR}/tractor/ancestries.txt"
fi

# Ancestral populations for the Tractor decomposition: this stratum's own list, written next to
# its Tractor files by the extraction step (docs/HANDOFF_CONTRACT.md). No default: a stratum
# without the file stops here, naming the path.
STRATUM_ANCESTRIES="$(read_stratum_ancestries "${ANC_FILE}")" || exit 1
REF_ANCESTRY="${REF_ANCESTRY:-$(rr_default REF_ANCESTRY)}"      # the adapter's reference for the LA terms
if [[ ",${STRATUM_ANCESTRIES}," != *",${REF_ANCESTRY},"* ]]; then
    if [[ "${STRATUM_ANCESTRIES}" != *,* ]]; then
        # One ancestry (k = 1): no local-ancestry term, so the reference is moot; the stratum's own
        # label is used instead of refusing the trait (30 Nov 2026)
        echo "Reference ancestry: ${STRATUM_ANCESTRIES} (the stratum's one ancestry; REF_ANCESTRY=${REF_ANCESTRY} is not in ${ANC_FILE})"
        REF_ANCESTRY="${STRATUM_ANCESTRIES}"
    else
        echo "ERROR: ${ANC_FILE} lists ${STRATUM_ANCESTRIES}, without the reference ancestry ${REF_ANCESTRY}: the reference" \
             "ancestry for strata without ${REF_ANCESTRY} is not decided (set REF_ANCESTRY for this stratum's launch)" >&2
        exit 1
    fi
fi

# Covariates: COVARIATES, else the study's list (HANDOFF_DIR/phenotypes/covariates.txt) + PC1..PC<N_PCS_MODEL>
COVARIATES="${COVARIATES:-$(HANDOFF_DIR="${HANDOFF_DIR}" default_covariates)}" || exit 1
FACTOR_COVARIATES="${FACTOR_COVARIATES-$(rr_default FACTOR_COVARIATES)}"
VARIANT_INCLUDE="${VARIANT_INCLUDE-$(rr_default VARIANT_INCLUDE)}"
[[ -z "${VARIANT_INCLUDE}" || "${VARIANT_INCLUDE}" == /* ]] || VARIANT_INCLUDE="${SCRIPT_DIR}/${VARIANT_INCLUDE}"   # relative: from the repo root

# The command as an array: one element per argument, so nothing is split or globbed by accident
CMD=(Rscript "${SCRIPT_DIR}/bin/tractor_genesis_adapter.R"
    --tractor_prefix "${TRACTOR_PREFIX}"
    --phenotype "${PHENO}"
    --trait "${TRAIT}"
    --model "${MODEL}")
STUDY_PERIODS_IN=""        # the study term's enrolment periods, when this task passes them (an input of its run-record row)
if [[ "${MODEL}" == "survival" ]]; then
    CMD+=(--time_col "$(trait_time_col "${TRAIT}")" --event_col "$(trait_event_col "${TRAIT}")")
    CMD+=(--time_origin "${TIME_ORIGIN:-$(rr_default TIME_ORIGIN)}" --eoi_col "${EOI_COL:-$(rr_default EOI_COL)}")
    # set-but-empty means none (e.g. COX_STRATA= for the MRD-adjusted arm), so '-', not ':-'
    COX_STRATA="${COX_STRATA-$(rr_default COX_STRATA)}"
    [[ -n "${COX_STRATA}" ]] && CMD+=(--cox_strata "${COX_STRATA}")
    COX_EXTRA_COVARIATES="${COX_EXTRA_COVARIATES-$(rr_default COX_EXTRA_COVARIATES)}"
    [[ -n "${COX_EXTRA_COVARIATES}" ]] && COVARIATES="${COVARIATES},${COX_EXTRA_COVARIATES}"
    # The study term (decided 1 Dec 2026; COX_STUDY_TERM): strata = Cox stratified on the study group (the main
    # model), covariate = the study group as a factor covariate; the adapter fits the other form for the lead SNPs
    # (P below LEAD_SNP_P; with VARIANT_INCLUDE every listed variant) and merges a study group with fewer than
    # MIN_EVENTS_PER_STUDY events into a neighbouring study period (STUDY_PERIODS), on the samples it analyses.
    COX_STUDY_TERM="${COX_STUDY_TERM:-$(rr_default COX_STUDY_TERM)}"
    if [[ "${COX_STUDY_TERM}" != none ]]; then
        STUDY_COL="${STUDY_GROUP_COL:-$(rr_default STUDY_GROUP_COL)}"
        CMD+=(--study_term "${COX_STUDY_TERM}" --study_col "${STUDY_COL}" --min_events_per_study "${MIN_EVENTS_PER_STUDY:-$(rr_default MIN_EVENTS_PER_STUDY)}"
              --study_merge_overlap "${STUDY_MERGE_OVERLAP:-$(rr_default STUDY_MERGE_OVERLAP)}"
              --study_sensitivity_p "${LEAD_SNP_P:-$(rr_default LEAD_SNP_P)}")
        STUDY_PERIODS="${STUDY_PERIODS-$(rr_default STUDY_PERIODS)}"
        [[ -z "${STUDY_PERIODS}" || "${STUDY_PERIODS}" == /* ]] || STUDY_PERIODS="${SCRIPT_DIR}/${STUDY_PERIODS}"   # relative: from the repo root
        [[ -n "${STUDY_PERIODS}" ]] && { CMD+=(--study_periods "${STUDY_PERIODS}"); STUDY_PERIODS_IN="${STUDY_PERIODS}"; }
        # FACTOR_COVARIATES naming the study column as well (arm.study_cohort: study_group:@largest, for the binary
        # and quantitative traits): for a survival trait the study term already carries it, so it is left out of
        # this task's --factor_covariates, once, and said here (the adapter refuses the column twice)
        _fc_keep=""; _fc_out=""
        IFS=',' read -ra _fcs <<< "${FACTOR_COVARIATES}"
        for f in ${_fcs[@]+"${_fcs[@]}"}; do
            if [[ "${f%%:*}" == "${STUDY_COL}" ]]; then _fc_out="${f}"; else _fc_keep="${_fc_keep:+${_fc_keep},}${f}"; fi
        done
        if [[ -n "${_fc_out}" ]]; then
            echo "Study term: ${STUDY_COL} is this survival trait's study term (COX_STUDY_TERM=${COX_STUDY_TERM}), so FACTOR_COVARIATES' ${_fc_out} is left out of its --factor_covariates (the binary and quantitative traits keep it)"
            FACTOR_COVARIATES="${_fc_keep}"
        fi
    fi
fi
SAMPLE_SUBSET="${SAMPLE_SUBSET-$(rr_default SAMPLE_SUBSET)}"
[[ -n "${SAMPLE_SUBSET}" ]] && CMD+=(--sample_subset "${SAMPLE_SUBSET}")
[[ -n "${FACTOR_COVARIATES}" ]] && CMD+=(--factor_covariates "${FACTOR_COVARIATES}")
[[ -n "${VARIANT_INCLUDE}" ]] && CMD+=(--variant_include "${VARIANT_INCLUDE}")
# The stratum's members (step 0 writes them from strata.tsv): the adapter analyses only these (CP-17)
SAMPLE_INCLUDE=""
if [[ "${STRATUM}" != POOLED && -s "${SCRIPT_DIR}/results/strata/${STRATUM}.samples.txt" ]]; then
    SAMPLE_INCLUDE="${SCRIPT_DIR}/results/strata/${STRATUM}.samples.txt"
    CMD+=(--sample_include "${SAMPLE_INCLUDE}")
fi
STRATA_FILE="${STRATA_FILE:-${HANDOFF_DIR}/ancestry/strata.tsv}"
if [[ -f "${STRATA_FILE}" ]]; then
    CMD+=(--strata_file "${STRATA_FILE}")
else
    echo "Stratum membership: ${STRATA_FILE} not found; the adapter checks a 'stratum' phenotype column if there is one, else records the check as not run"
fi
ANC_INDEX_MAP="${ANC_INDEX_MAP:-${HANDOFF_DIR}/local_ancestry/flare_index_map.tsv}"
[[ -f "${ANC_INDEX_MAP}" ]] && CMD+=(--ancestry_index_map "${ANC_INDEX_MAP}")
CMD+=(--ancestries "${STRATUM_ANCESTRIES}"
    --ref_ancestry "${REF_ANCESTRY}")
if [[ "${SURV_REL}" == unrelated || "${SURV_REL}" == auto ]]; then
    CMD+=("${REL_OPT}" "${SURV_REL}" --relatedness_decision "${REL_DECISION}" --unrelated_keep "${UNREL_KEEP}"
          --unrelated_kinship "${UNREL_KIN}" --unrelated_kin_thresh "${UNREL_THRESH}")
    [[ "${SURV_REL}" == auto ]] && CMD+=(--kinship "${KINSHIP}")      # both inputs: the decision is read when the task runs
else
    CMD+=(--kinship "${KINSHIP}")
    if [[ "${SURV_REL}" == frailty ]]; then CMD+=(--survival_relatedness frailty); fi
    if [[ "${SURV_REL}" == spagrm ]]; then CMD+=(--survival_relatedness spagrm --spagrm_plink "${SPAGRM_PLINK}"); fi
    if [[ "${BIN_REL}" == grm ]]; then CMD+=(--binary_relatedness grm); fi
fi
# Heterozygosity outliers (QC-3): every trait. exclude: the bundle's |z| > 4 outliers leave the analysis; keep: they
# stay, and the tables count them
HET_OUTLIERS="${HET_OUTLIERS:-$(rr_default HET_OUTLIERS)}"
HET_FLAGS="${HANDOFF_DIR}/qc/heterozygosity_flags.tsv"
HET_IN=""
if [[ "${HET_OUTLIERS}" == exclude ]]; then
    CMD+=(--het_flags "${HET_FLAGS}" --het_exclude outliers); HET_IN="${HET_FLAGS}"
elif [[ -s "${HET_FLAGS}" ]]; then
    CMD+=(--het_flags "${HET_FLAGS}" --het_exclude none); HET_IN="${HET_FLAGS}"
else
    CMD+=(--het_exclude none)
fi
# The owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026): every listed sample leaves every trait (the launch's copy
# of the list, in its run record)
EXCL_FILE="$(exclusion_file)"
[[ -n "${EXCL_FILE}" ]] && CMD+=(--sample_exclusions "${EXCL_FILE}")
CMD+=(--covariates "${COVARIATES}"
    --stratum "${STRATUM}"
    --min_stratum_n "${MIN_STRATUM_N:-$(rr_default MIN_STRATUM_N)}"
    --ancestry_config "${SCRIPT_DIR}/bin/ancestry_config.R"
    --mac_min "${MAC_MIN:-$(rr_default MAC_MIN)}"
    --assoc_model "${ASSOC_MODEL:-$(rr_default ASSOC_MODEL)}"
    --spa_method "${SPA_METHOD:-$(rr_default SPA_METHOD)}"
    --spa_cutoff "${SPA_CUTOFF:-$(rr_default SPA_CUTOFF)}"
    --joint_refit_p "$([[ "${JOINT_REFIT:-$(rr_default JOINT_REFIT)}" == true ]] && echo "${JOINT_REFIT_P:-$(rr_default JOINT_REFIT_P)}" || echo 0)"
    --firth_events_min "${FIRTH_EVENTS_MIN:-$(rr_default FIRTH_EVENTS_MIN)}"
    --valid_mac_min "${VALID_MAC_MIN:-$(rr_default VALID_MAC_MIN)}"
    --valid_events_min "${VALID_EVENTS_MIN:-$(rr_default VALID_EVENTS_MIN)}"
    --refit_screen_p "${REFIT_SCREEN_P:-$(rr_default REFIT_SCREEN_P)}"
    --chromosome "${CHR}"
    --output_prefix "${RESULTS_DIR}/chr${CHR}"
    --null_model_rds "${RESULTS_DIR}/null_model.rds"
    --threads "${SLURM_CPUS_PER_TASK:-1}"
    --verbose)

# QC gate (CP-11): the structure step's verdicts must be there and must not have failed; a survival task with
# SURVIVAL_RELATEDNESS auto or unrelated, or a binary task with BINARY_RELATEDNESS auto or unrelated, also needs step
# 1a's (unrelated_set: its kept lists hold no related pair)
GATE="${QC_REQUIRE_STRUCTURE}"
if [[ "${SURV_REL}" == unrelated || "${SURV_REL}" == auto ]]; then GATE="${GATE},${QC_REQUIRE_UNRELATED}"; fi
if [[ "${DRY_RUN}" == 1 ]]; then
    echo "[DRY-RUN] QC gate: bin/qc_gate.sh --require ${GATE} --dir ${GWAS_QC_DIR}"
    echo "[DRY-RUN] $(print_cmd "${CMD[@]}")"
    exit 0
fi
qc_gate_or_exit "${GATE}" "GWAS ${TRAIT} / ${STRATUM} chr${CHR}"
# Run record: the command line and inputs (phenotype, GRM or the unrelated set and its kinship, ancestry
# list, strata, index map, this chromosome's Tractor files), and the adapter's counts file (read when the
# task ends)
case "${SURV_REL}" in
    unrelated) REL_INPUTS=("${REL_DECISION}" "${UNREL_KEEP}" "${UNREL_KIN}") ;;
    auto)      REL_INPUTS=("${REL_DECISION}" "${UNREL_KEEP}" "${UNREL_KIN}" "${KINSHIP}") ;;
    spagrm)    REL_INPUTS=("${KINSHIP}" "${SPAGRM_PLINK}.bim" "${SPAGRM_PLINK}.fam") ;;
    *)         REL_INPUTS=("${KINSHIP}") ;;
esac
INPUTS=("${PHENO}" "${REL_INPUTS[@]}" "${ANC_FILE}" "${STRATA_FILE}" "${TRACTOR_PREFIX}".*)
[[ -n "${SAMPLE_INCLUDE}" ]] && INPUTS+=("${SAMPLE_INCLUDE}")
[[ -n "${VARIANT_INCLUDE}" ]] && INPUTS+=("${VARIANT_INCLUDE}")
[[ -n "${STUDY_PERIODS_IN}" ]] && INPUTS+=("${STUDY_PERIODS_IN}")
[[ -n "${HET_IN}" ]] && INPUTS+=("${HET_IN}")
[[ -n "${EXCL_FILE}" ]] && INPUTS+=("${EXCL_FILE}")
[[ -f "${ANC_INDEX_MAP}" ]] && INPUTS+=("${ANC_INDEX_MAP}")
rr_args "$(print_cmd "${CMD[@]}")" "${INPUTS[@]}"
rr_sidecar "${RESULTS_DIR}/chr${CHR}.run_counts.tsv"
"${CMD[@]}"

echo "Completed chr${CHR} | ${TRAIT} (${MODEL}) | ${STRATUM}"
