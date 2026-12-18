#!/bin/bash
# ============================================================================
# Master SLURM Submission Script
# ============================================================================
# Submits complete multi-ancestry GWAS pipeline with proper dependencies
#
# Workflow:
#   0. Structure: ingest the bundle's PCs and GRM (STRUCTURE_SOURCE=bundle, default), or
#      compute them with PC-AiR / PC-Relate (=compute); skip with SKIP_PCAIR=true
#   1a. Unrelated sets: the survival and binary traits' unrelated set of each analysis (each stratum, and POOLED)
#      from step 0's PC-Relate kinship, and the primary models it implies (SURVIVAL_RELATEDNESS=auto | unrelated;
#      decisions GW-11, RL-1 and the auto switch; BINARY_RELATEDNESS=auto | unrelated, 2 Dec 2026); every survival /
#      binary GWAS waits on it (none with frailty or spagrm / grm)
#   1. GWAS: Run Tractor-GENESIS for each ancestry stratum (22 chr × 5 strata)
#   2. Combine: Merge chromosomes, run meta-analysis for OTHER; with LEAD_SNP_PRIMARY (the
#      study-cohort arm) also the lead-SNP comparison table (bin/lead_snp_comparison.sh)
#   2b. MR-MEGA across strata per trait                       only with RUN_MRMEGA=true
#   2c. MultiSuSiE fine-mapping across strata per survival / quantitative trait (its windows and merge
#       submitted by its plan job)                             only with RUN_MULTISUSIE=true
#   3. PRS: Run 6 methods × each trait                       only with RUN_PRS=true
#   4. Colocalization per trait, all QTL types                 only with RUN_COLOC=true
#   5. Validation: Compare methods overall and by ancestry    only with RUN_VALIDATION=true (needs RUN_PRS)
#   6. GxG interaction on the GWAS hits                       only with RUN_GXG=true
# Steps 3-6 are off by default; every launch prints which were deferred.
#
# Usage (from any directory):
#   export SLURM_PARTITION=<partition> SLURM_ACCOUNT=<account>   # required, docs/HPC_SITE.md
#   slurm/submit_full_pipeline.sh [--dry-run]
#
# Partition and account are put on every sbatch command line by submit() below (an #SBATCH
# line cannot read a variable), and every job log is an absolute path under LOG_DIR
# (default <repo>/logs). To submit one child script by hand, see docs/HPC_SITE.md.
#
# Run record (bin/run_record.sh): every launch gets results/run_record/<run_id>/ with
# params.tsv (every number-changing switch) written now, one trace row per task written by
# the task, and trace.tsv + summary.md written by a finalise job that waits on everything.
# ============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# The settings file (config/gwas_settings.txt unless SETTINGS_FILE names another; bin/gwas_settings.sh):
# a relative SETTINGS_FILE is read from the directory you launch from, so it is made absolute here,
# before the cd below, and exported so every job reads the same file
if [[ -n "${SETTINGS_FILE:-}" && "${SETTINGS_FILE}" != none && "${SETTINGS_FILE}" != /* ]]; then SETTINGS_FILE="${PWD}/${SETTINGS_FILE}"; fi
[[ -z "${SETTINGS_FILE+x}" ]] || export SETTINGS_FILE
# Work from the repo root whatever directory this was launched from. sbatch records the
# directory it was called from as each job's SLURM_SUBMIT_DIR and starting directory.
cd "${SCRIPT_DIR}/.."
REPO="$PWD"
export GWAS_REPO="$REPO"     # how every job finds the repo (Slurm runs a job script from a spool copy)

case "${1:-}" in
    "")        DRY_RUN=0 ;;
    --dry-run) DRY_RUN=1 ;;
    *)         echo "usage: $0 [--dry-run]" >&2; exit 2 ;;
esac

# Site settings come from the environment, never from this file (docs/HPC_SITE.md)
for v in SLURM_PARTITION SLURM_ACCOUNT; do
    if [[ -z "${!v:-}" ]]; then
        echo "REFUSED: ${v} is not set. Export SLURM_PARTITION and SLURM_ACCOUNT before launching (docs/HPC_SITE.md)." >&2
        exit 2
    fi
done
LOG_DIR="${LOG_DIR:-${REPO}/logs}"
[[ "$LOG_DIR" == /* ]] || LOG_DIR="${REPO}/${LOG_DIR}"     # a relative LOG_DIR is taken from the repo root
export LOG_DIR
[[ $DRY_RUN == 1 ]] || mkdir -p "${LOG_DIR}"

# ---------------------------------------------------------------------------
# Settings: config/gwas_settings.txt (or SETTINGS_FILE), one 'name = value' per line, this study's
# values; an environment variable of the same name beats it, and the built-in defaults of
# RR_SWITCHES (bin/run_record.sh) fill in what neither sets. rr_resolve_switches resolves and
# exports every switch, so every job sees the value that params.tsv records (with where it came
# from: default / settings / arm:<label> / environment). Nothing study-specific is built in.
# Customisable via the settings file or environment variables:
#   ARM=mrd_pos                             one arm.<label> of the settings file (e.g. the MRD-positive
#                                           EFS/OS GWAS); RUN_LABEL defaults to the label; ARM=all
#                                           runs the whole cohort, then every arm, one launch each
#   STRATA_LIST="EUR,AFR"                   strata analysed; default: every stratum in the bundle's
#                                           ancestry/strata.tsv (strata are assigned upstream)
#   TRAITS_LIST="efs,os"                    traits run (default: every trait.<name> of the settings file)
#   SURVIVAL_TRAITS / QUANTITATIVE_TRAITS   the models (default: the trait.<name> lines); a survival
#                                           trait reads <trait>_time and <trait>_event (TIME_COL_<trait> /
#                                           EVENT_COL_<trait> override one trait); the rest are binary
#   TIME_ORIGIN=eoi|diagnosis               survival clock: eoi = from the landmark in EOI_COL,
#                                           <trait>_time - EOI_COL, leaving out (and counting) a sample
#                                           whose event or censoring is at or before it
#   COX_STRATA=<column>                     survival only: each level gets its own baseline hazard
#   COX_EXTRA_COVARIATES=mrd_level          survival only: covariates added to COVARIATES
#   COX_STUDY_TERM=strata|covariate|none    survival only (decided 1 Dec 2026): the study group (STUDY_GROUP_COL) as Cox
#                                           strata (the main model) or as a factor covariate; the other form for the lead
#                                           SNPs; a study group with < MIN_EVENTS_PER_STUDY events merged with a neighbouring
#                                           study period (STUDY_PERIODS, a table of enrolment periods)
#   SURVIVAL_RELATEDNESS=auto|unrelated|frailty|spagrm  survival only (decisions GW-11, RL-1, auto: 1 Dec 2026): step 1a
#                                           chooses an unrelated set within each analysis (SURVIVAL_KIN_THRESH 0.0884;
#                                           ties: call rate, then SURVIVAL_TIE_SEED); auto (this study) = per analysis
#                                           Cox on that set when at most SURVIVAL_REMOVED_WARN_SHARE leaves it, else
#                                           coxme on the GRM, everyone; unrelated / frailty = one model everywhere
#                                           (ARM=survival_unrelated, ARM=survival_frailty: the sensitivity analyses);
#                                           spagrm (2 Dec 2026) = Cox on everyone, P_TOTAL by SPAGRM (GRAB), the
#                                           Tractor terms NA, no step 1a (ARM=survival_spagrm)
#   BINARY_RELATEDNESS=auto|unrelated|grm   binary only (2 Dec 2026, the survival rule): auto (this study's setting) = per
#                                           analysis logistic regression on step 1a's set when at most
#                                           SURVIVAL_REMOVED_WARN_SHARE leaves it, else the GENESIS logistic mixed
#                                           model with the GRM, everyone; unrelated / grm = one model everywhere
#                                           (an arm such as arm.binary_grm = BINARY_RELATEDNESS=grm TRAITS_LIST=<trait>);
#                                           quantitative traits keep the GRM. This study declares no binary trait since
#                                           11 Dec 2026 (owner decision D1), so its two binary arms are commented out
#   HET_OUTLIERS=exclude|keep               the bundle's heterozygosity outliers (|z| > 4) leave every analysis
#                                           (exclude, QC-3), or stay (keep: ARM=het_keep_all)
#   FACTOR_COVARIATES=cyto_risk:favorable   categorical covariates, column:reference level (or column:@largest)
#   SAMPLE_SUBSET=study_group=REDIAL        restrict the GWAS, PRS validation and GxG to the rows whose
#                                           column has one of the values; needs a RUN_LABEL
#   COVARIATES="sex,age_at_diagnosis,PC1"  phenotype columns, used by GWAS and GxG; default: the
#                                           bundle's phenotypes/covariates.txt, then PC1..PC<N_PCS_MODEL>
#   GXG_CUSTOM_VARIANTS=/path/list.txt      optional GRCh38 variant list for GxG
#   GXG_USE_DEFAULT_LOCI=true|false         include the default known-leukemia-loci table
#   LOG_DIR=/abs/path                       where every job log goes (default <repo>/logs)
#   RUN_PRS / RUN_COLOC / RUN_VALIDATION / RUN_GXG = true|false   steps 3-6 (default false)
#   MIN_STRATUM_N=50                        smallest stratum analysed (decided 10 Nov 2026)
#   MAC_MIN=10                              minor allele count per ancestry term; open question: the
#                                           handoff contract says 20, the code default is still 10
# ---------------------------------------------------------------------------
source "${REPO}/bin/slurm_utils.sh"    # helpers, and bin/run_record.sh (the switch table, rr_*)
gs_load || exit 2                      # the settings file: every line checked, refusals name the line
# ARM=all: the whole cohort, then the arms ARM_ALL names (default: every arm.<label> of the settings
# file, in file order), one launch (and one run record, under results/<label>/) each. Every one is
# dry-run first, so a refusal in the last stops the launch before the first is queued.
_arm_req="${GS_VALUE[ARM]:-}"; [[ -z "${ARM+x}" ]] || _arm_req="${ARM}"      # the environment beats the settings file
if [[ "${_arm_req}" == all ]]; then
    [[ -z "${RUN_LABEL:-}" ]] || { echo "REFUSED: ARM=all gives each arm its label as RUN_LABEL; unset RUN_LABEL" >&2; exit 2; }
    [[ ${#GS_ARMS[@]} -gt 0 ]] || { echo "REFUSED: ARM=all, but ${GS_FILE:-no settings file is read, so there} is no arm.<label> line" >&2; exit 2; }
    _all="${GS_VALUE[ARM_ALL]:-}"; [[ -z "${ARM_ALL+x}" ]] || _all="${ARM_ALL}"
    [[ -n "${_all}" ]] || _all="$(IFS=,; echo "${GS_ARMS[*]}")"
    IFS=',' read -ra _arms <<< "${_all}"
    for a in "${_arms[@]}"; do
        [[ -n "${GS_ARM[$a]+x}" ]] || { echo "REFUSED: ARM_ALL names ${a}, which no arm.${a} line of ${GS_FILE} defines (arms: ${GS_ARMS[*]})" >&2; exit 2; }
    done
    if [[ $DRY_RUN == 0 ]]; then
        for a in "" "${_arms[@]}"; do
            ARM="$a" "${SCRIPT_DIR}/submit_full_pipeline.sh" --dry-run > /dev/null 2> "${LOG_DIR}/.arm_check.$$" \
                || { echo "REFUSED: ARM=all: the ${a:-whole-cohort} launch would be refused; nothing was queued:" >&2; cat "${LOG_DIR}/.arm_check.$$" >&2; rm -f "${LOG_DIR}/.arm_check.$$"; exit 2; }
        done
        rm -f "${LOG_DIR}/.arm_check.$$"
    fi
    for a in "" "${_arms[@]}"; do
        echo "=== ARM=${a:-(none): the whole cohort} ==="
        ARM="$a" "${SCRIPT_DIR}/submit_full_pipeline.sh" "$@" || exit $?
    done
    exit 0
fi
rr_refuse_unknown_switches || exit 2
rr_resolve_switches || exit 2
# Every switch inside its domain (B-05; RR_SWITCHES in bin/run_record.sh), before anything else
rr_check_domains || exit 2
# An arm's results go under results/<label>/ unless RUN_LABEL says otherwise
if [[ -n "${ARM}" && -z "${RUN_LABEL+x}" ]]; then RUN_LABEL="${ARM}"; fi
# RUN_LABEL (B-05): a labelled run (a sensitivity arm) writes its results under results/<RUN_LABEL>/
if [[ -n "${RUN_LABEL:-}" ]]; then
    [[ "${RUN_LABEL}" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || { echo "REFUSED: RUN_LABEL=${RUN_LABEL}; use letters, digits, _ . - (one folder name)" >&2; exit 2; }
    case "${RUN_LABEL}" in
        gwas|prs|coloc|gxg|pcair|strata|run_record|qc|mrmega|relatedness)
            echo "REFUSED: RUN_LABEL=${RUN_LABEL} is the name of a results folder; choose another" >&2; exit 2 ;;
    esac
fi
export GWAS_RESULTS="${REPO}/results${RUN_LABEL:+/${RUN_LABEL}}"
export HANDOFF_DIR="${HANDOFF_DIR:-${REPO}/data/handoff}"   # the handoff bundle (docs/HPC_SITE.md)

# Strata (CP-22): assigned upstream, listed in the bundle's ancestry/strata.tsv. STRATA_LIST unset
# means all of them (set_by bundle); a stratum strata.tsv does not have is refused.
STRATA_TSV="${HANDOFF_DIR}/ancestry/strata.tsv"
[[ -s "${STRATA_TSV}" ]] || { echo "REFUSED: ${STRATA_TSV} is missing or empty (the strata come from the handoff bundle)" >&2; exit 2; }
BUNDLE_STRATA="$(bundle_strata)"
if [[ "${RR_SET_BY[STRATA_LIST]}" == job ]]; then
    # MIX_RETAIN=false leaves the bundle's MIX stratum out (B-05)
    STRATA_LIST="$(tr ',' '\n' <<< "${BUNDLE_STRATA}" | { if [[ "${MIX_RETAIN}" == false ]]; then grep -vx MIX; else cat; fi; } | paste -sd, -)"
    export STRATA_LIST; RR_SET_BY[STRATA_LIST]=bundle
fi
rr_check_domains STRATA_LIST || exit 2
IFS=',' read -ra STRATA <<< "${STRATA_LIST}"
# POOLED: the whole cohort in one fit (cohort PCs, data/tractor/cohort/ Tractor files); alone, since a
# stratum inside it would be counted twice when the strata are pooled
if [[ ",${STRATA_LIST}," == *,POOLED,* && "${STRATA_LIST}" != POOLED ]]; then
    echo "REFUSED: STRATA_LIST=${STRATA_LIST}: POOLED is the whole cohort; list it alone (STRATA_LIST=POOLED)" >&2; exit 2
fi
for stratum in "${STRATA[@]}"; do
    [[ ",${BUNDLE_STRATA}," == *",${stratum},"* || "${stratum}" == POOLED ]] \
        || { echo "REFUSED: stratum ${stratum} (STRATA_LIST) is not in ${STRATA_TSV} (it has: ${BUNDLE_STRATA}; or POOLED, the whole cohort)" >&2; exit 2; }
    [[ "${MIX_RETAIN}" == false && "${stratum}" == MIX ]] \
        && { echo "REFUSED: STRATA_LIST names MIX, but MIX_RETAIN=false" >&2; exit 2; }
done
IFS=',' read -ra TRAITS <<< "${TRAITS_LIST}"
[[ ${#TRAITS[@]} -gt 0 ]] \
    || { echo "REFUSED: no traits: declare them with trait.<name> lines in the settings file (${GS_FILE:-none is read; SETTINGS_FILE}), or set TRAITS_LIST" >&2; exit 2; }
# A trait is one model: survival, quantitative, or (neither list) binary; with trait.<name> lines in
# the settings file, every trait run must be declared there
for trait in "${TRAITS[@]}"; do
    if [[ ${#GS_TRAITS[@]} -gt 0 && " ${GS_TRAITS[*]} " != *" ${trait} "* ]]; then
        echo "REFUSED: trait ${trait} (TRAITS_LIST) is not declared in ${GS_FILE} (add trait.${trait} = binary | quantitative | survival)" >&2; exit 2
    fi
    if trait_is_survival "$trait" && trait_is_quantitative "$trait"; then
        echo "REFUSED: trait ${trait} is in both SURVIVAL_TRAITS and QUANTITATIVE_TRAITS" >&2; exit 2
    fi
done
# Relatives in the survival traits (decisions GW-11, 30 Nov 2026; RL-1 and auto, 1 Dec 2026): SURVIVAL_RELATEDNESS=auto
# (this study) or unrelated runs step 1a, an unrelated set within each analysis, and fits the survival traits on it
# without the GRM (auto: where at most SURVIVAL_REMOVED_WARN_SHARE leaves it; else coxme on the GRM, everyone);
# frailty fits coxme on the GRM, every sample, in every analysis; spagrm (2 Dec 2026) fits Cox on every sample and takes
# P_TOTAL from SPAGRM (GRAB), the Tractor terms not tested. A launch whose value is not the settings file's
# (the study's primary analysis) writes a sensitivity analysis, so it needs its own RUN_LABEL (ARM=survival_frailty
# and ARM=survival_unrelated give one), or it would overwrite the primary results.
SURV_TRAITS_RUN=(); BIN_TRAITS_RUN=()
for trait in "${TRAITS[@]}"; do
    if trait_is_survival "$trait"; then SURV_TRAITS_RUN+=("$trait"); elif ! trait_is_quantitative "$trait"; then BIN_TRAITS_RUN+=("$trait"); fi
done
# The binary traits (BINARY_RELATEDNESS, decided 2 Dec 2026: the survival rule): another value than the settings file's
# is a sensitivity analysis, so it needs a RUN_LABEL as well (an arm such as arm.binary_grm gives one; this study's two
# binary arms are commented out since 11 Dec 2026, owner decision D1, as it declares no binary trait)
if [[ ${#BIN_TRAITS_RUN[@]} -gt 0 && -z "${RUN_LABEL:-}" ]]; then
    _bin_primary="$(gs_value BINARY_RELATEDNESS || (unset ARM; rr_default BINARY_RELATEDNESS))"
    [[ "${BINARY_RELATEDNESS}" == "${_bin_primary}" ]] \
        || { echo "REFUSED: BINARY_RELATEDNESS=${BINARY_RELATEDNESS}, but this study's primary analysis is ${_bin_primary} (${GS_FILE:-the built-in default}): run it as an arm (ARM=binary_grm writes results/binary_grm/) or with a RUN_LABEL, so the primary results are not overwritten" >&2; exit 2; }
fi
# Step 1a's two decisions (the modes passed to slurm/submit_unrelated_set.sh): a trait type's mode when it runs in this
# launch and its rule reads the unrelated sets (auto or unrelated), else none
UNREL_SURV_MODE=none; UNREL_BIN_MODE=none
[[ ${#SURV_TRAITS_RUN[@]} -gt 0 && ( "${SURVIVAL_RELATEDNESS}" == auto || "${SURVIVAL_RELATEDNESS}" == unrelated ) ]] && UNREL_SURV_MODE="${SURVIVAL_RELATEDNESS}"
[[ ${#BIN_TRAITS_RUN[@]} -gt 0 && ( "${BINARY_RELATEDNESS}" == auto || "${BINARY_RELATEDNESS}" == unrelated ) ]] && UNREL_BIN_MODE="${BINARY_RELATEDNESS}"
if [[ ${#SURV_TRAITS_RUN[@]} -gt 0 && -z "${RUN_LABEL:-}" ]]; then
    _rel_primary="$(gs_value SURVIVAL_RELATEDNESS || (unset ARM; rr_default SURVIVAL_RELATEDNESS))"
    [[ "${SURVIVAL_RELATEDNESS}" == "${_rel_primary}" ]] \
        || { echo "REFUSED: SURVIVAL_RELATEDNESS=${SURVIVAL_RELATEDNESS}, but this study's primary analysis is ${_rel_primary} (${GS_FILE:-the built-in default}): run it as an arm (ARM=survival_frailty writes results/survival_frailty/) or with a RUN_LABEL, so the primary results are not overwritten" >&2; exit 2; }
    # The study term (decided 1 Dec 2026): another COX_STUDY_TERM than the settings file's is another main survival
    # model, so it needs a RUN_LABEL too (arm.pooled_unadjusted sets COX_STUDY_TERM=none and has one)
    _st_primary="$(gs_value COX_STUDY_TERM || (unset ARM; rr_default COX_STUDY_TERM))"
    [[ "${COX_STUDY_TERM}" == "${_st_primary}" ]] \
        || { echo "REFUSED: COX_STUDY_TERM=${COX_STUDY_TERM}, but this study's main survival model has the study term ${_st_primary} (${GS_FILE:-the built-in default}): run it with a RUN_LABEL, so the primary results are not overwritten (the other form is fitted for the lead SNPs in every launch anyway: gwas/<trait>/study_term_sensitivity.tsv)" >&2; exit 2; }
fi
# HET_OUTLIERS (QC-3, decided 1 Dec 2026): keeping the bundle's heterozygosity outliers, when the settings file leaves
# them out, is the sensitivity arm (ARM=het_keep_all): without a RUN_LABEL it would overwrite the primary results
if [[ -z "${RUN_LABEL:-}" ]]; then
    _het_primary="$(gs_value HET_OUTLIERS || (unset ARM; rr_default HET_OUTLIERS))"
    [[ "${HET_OUTLIERS}" == "${_het_primary}" ]] \
        || { echo "REFUSED: HET_OUTLIERS=${HET_OUTLIERS}, but this study's primary analysis is HET_OUTLIERS=${_het_primary} (${GS_FILE:-the built-in default}): run it as an arm (ARM=het_keep_all writes results/het_keep_all/) or with a RUN_LABEL, so the primary results are not overwritten" >&2; exit 2; }
    # EXCLUDE_SAMPLES (2 Dec 2026), the same way: another sample exclusion list than the settings file's is another
    # sample set, so a RUN_LABEL (or an arm); the primary analysis's list goes in the settings file
    _abs() { [[ -z "$1" || "$1" == /* ]] && printf '%s' "$1" || printf '%s/%s' "${REPO}" "$1"; }
    _ex_primary="$(gs_value EXCLUDE_SAMPLES || (unset ARM; rr_default EXCLUDE_SAMPLES))"
    _ex_here="${EXCLUDE_SAMPLES}"; [[ -n "${_ex_here}" ]] || _ex_here="(empty)"
    [[ "$(_abs "${EXCLUDE_SAMPLES}")" == "$(_abs "${_ex_primary}")" ]] \
        || { echo "REFUSED: EXCLUDE_SAMPLES=${_ex_here}, but this study's primary analysis has EXCLUDE_SAMPLES=${_ex_primary:-(empty: nobody)} (${GS_FILE:-the built-in default}): put the list in the settings file to make it the primary analysis, or launch with a RUN_LABEL, so the primary results are not overwritten" >&2; exit 2; }
fi
# SAMPLE_SUBSET (decided 17 Nov 2026): a sub-cohort analysis (e.g. study_group=REDIAL, or an MRD arm)
# must not overwrite the full-cohort results, so it needs its own RUN_LABEL (an ARM gives its label).
# The GWAS, PRS validation and GxG all apply it. A column that says what the subset selects on (the
# subset column, SUBSET_LINKED_COLUMNS) cannot be a trait inside it: checked here; nor a covariate:
# checked once COVARIATES is resolved, below.
SUBSET_LINKED=""
if [[ -n "${SAMPLE_SUBSET}" ]]; then
    [[ "${SAMPLE_SUBSET}" =~ ^[A-Za-z][A-Za-z0-9_.]*=[^=]+$ ]] \
        || { echo "REFUSED: SAMPLE_SUBSET=${SAMPLE_SUBSET}; expected column=value[,value...] (e.g. study_group=REDIAL)" >&2; exit 2; }
    [[ -n "${RUN_LABEL:-}" ]] \
        || { echo "REFUSED: SAMPLE_SUBSET=${SAMPLE_SUBSET} needs a RUN_LABEL (e.g. RUN_LABEL=redial_only), so the full-cohort results are not overwritten" >&2; exit 2; }
    # the subset column, and with it every SUBSET_LINKED_COLUMNS column when it is one of them
    SUBSET_LINKED=",${SAMPLE_SUBSET%%=*},"; _linked_desc="${SUBSET_LINKED_COLUMNS}"; [[ -n "${_linked_desc}" ]] || _linked_desc=none
    [[ ",${SUBSET_LINKED_COLUMNS}," == *"${SUBSET_LINKED}"* ]] && SUBSET_LINKED=",${SUBSET_LINKED_COLUMNS},"
    _bad=(); _keep=()
    for t in "${TRAITS[@]}"; do if [[ "${SUBSET_LINKED}" == *",${t},"* ]]; then _bad+=("$t"); else _keep+=("$t"); fi; done
    [[ ${#_bad[@]} -eq 0 ]] || { echo "REFUSED: SAMPLE_SUBSET=${SAMPLE_SUBSET} selects on ${SAMPLE_SUBSET%%=*} (linked columns: ${_linked_desc}), so ${_bad[*]} cannot be a trait inside it (set TRAITS_LIST=$(IFS=,; echo "${_keep[*]:-}"))" >&2; exit 2; }
fi
# COX_EXTRA_COVARIATES must not repeat the stratifying column (or, below, a covariate in COVARIATES)
if [[ -n "${COX_EXTRA_COVARIATES}" ]]; then
    IFS=',' read -ra _cx <<< "${COX_EXTRA_COVARIATES}"
    for c in "${_cx[@]}"; do
        [[ "$c" == "${COX_STRATA}" ]] && { echo "REFUSED: ${c} is both COX_STRATA and in COX_EXTRA_COVARIATES (stratify on it or adjust for it, not both)" >&2; exit 2; }
    done
fi
# The study term's column (STUDY_GROUP_COL) is in the survival model once, as the study term (COX_STUDY_TERM): not also
# COX_STRATA or COX_EXTRA_COVARIATES (here) or COVARIATES (once resolved, below). FACTOR_COVARIATES may name it for the
# binary and quantitative traits (arm.study_cohort): a survival task leaves it out, saying so (slurm/submit_gwas_array.sh).
STUDY_TERM_ON=0
[[ ${#SURV_TRAITS_RUN[@]} -gt 0 && "${COX_STUDY_TERM}" != none ]] && STUDY_TERM_ON=1
if [[ ${STUDY_TERM_ON} == 1 ]]; then
    [[ "${COX_STRATA}" != "${STUDY_GROUP_COL}" ]] \
        || { echo "REFUSED: COX_STRATA=${COX_STRATA} is the study column, which COX_STUDY_TERM=${COX_STUDY_TERM} already puts in the survival model (set COX_STRATA=, or COX_STUDY_TERM=none)" >&2; exit 2; }
    [[ ",${COX_EXTRA_COVARIATES}," != *",${STUDY_GROUP_COL},"* ]] \
        || { echo "REFUSED: COX_EXTRA_COVARIATES names ${STUDY_GROUP_COL}, the study column, which COX_STUDY_TERM=${COX_STUDY_TERM} already puts in the survival model (leave it out, or set COX_STUDY_TERM=none)" >&2; exit 2; }
fi

# Steps 2b and 3-6 run only when asked for (their RUN_* are true / false: rr_check_domains above)
if [[ "${RUN_VALIDATION}" == true && "${RUN_PRS}" != true ]]; then
    echo "REFUSED: RUN_VALIDATION=true needs RUN_PRS=true (validation summarises the PRS jobs of this launch)" >&2
    exit 2
fi
# Each stratum's Tractor ancestry list (CP-28) must exist before its 22-task arrays are queued:
# submit_gwas_array.sh reads it in every task and refuses without it. A dry run lists what is
# missing; a launch refuses.
MISSING_ANC=()
if [[ "${RUN_TRACTOR_PREP}" == true ]]; then
    # steps 0b-0d write each stratum's Tractor files and (when absent) its ancestries.txt; they
    # need the bundle's local ancestry for every chromosome, from the caller its manifest names
    # ('# lai_method': rfmix2, the default since 9 Dec 2026, or flare; absent = flare)
    LAI_METHOD=""
    if [[ ! -s "${HANDOFF_DIR}/manifest.tsv" ]]; then
        MISSING_ANC+=("${HANDOFF_DIR}/manifest.tsv (its '# lai_method' says which local-ancestry files the bundle carries)")
    else
        LAI_METHOD="$(bundle_lai_method)" || exit 2
        echo "Local ancestry for Tractor: lai_method ${LAI_METHOD} (${HANDOFF_DIR}/manifest.tsv)"
    fi
    if [[ "${LAI_METHOD}" == rfmix2 ]]; then
        for n in $(seq 1 22); do
            for f in "${HANDOFF_DIR}/local_ancestry/rfmix2/chr${n}.msp.tsv" "${HANDOFF_DIR}/genotypes/chr${n}.phased.dose.vcf.gz"; do
                [[ -s "$f" ]] || MISSING_ANC+=("$f")
            done
        done
        [[ -s "${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01.bim" ]] || MISSING_ANC+=("${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01.bim")
    elif [[ "${LAI_METHOD}" == flare ]]; then
        for n in $(seq 1 22); do
            [[ -s "${HANDOFF_DIR}/local_ancestry/flare/chr${n}.anc.vcf.gz" ]] || MISSING_ANC+=("${HANDOFF_DIR}/local_ancestry/flare/chr${n}.anc.vcf.gz")
        done
        [[ -s "${HANDOFF_DIR}/local_ancestry/flare_index_map.tsv" ]] || MISSING_ANC+=("${HANDOFF_DIR}/local_ancestry/flare_index_map.tsv")
    fi
    # ... and Tractor's extraction script for that method in the lai env (placed by hand: docs/HPC_SITE.md), which
    # step 0b's 22 tasks run; without this check they all fail at run time and the steps after them are cancelled
    if [[ -n "${LAI_METHOD}" ]]; then
        LAI_X=extract_tracts.py; [[ "${LAI_METHOD}" == flare ]] && LAI_X=extract_tracts_flare.py
        LAI_PREFIX="$(awk -F'\t' 'NR > 1 && $1 == "lai" {print $2; exit}' "${REPO}/envs.tsv")"
        if [[ "${LAI_PREFIX}" == *'${GWAS_ENVS_DIR}'* && -z "${GWAS_ENVS_DIR:-}" ]]; then
            MISSING_ANC+=("Tractor's ${LAI_X} in the lai env: GWAS_ENVS_DIR is not set, so the lai env (${LAI_PREFIX}) cannot be found (docs/HPC_SITE.md)")
        else
            LAI_PREFIX="${LAI_PREFIX//'${GWAS_ENVS_DIR}'/${GWAS_ENVS_DIR%/}}"
            [[ -f "${LAI_PREFIX}/bin/${LAI_X}" ]] \
                || MISSING_ANC+=("${LAI_PREFIX}/bin/${LAI_X} (Tractor's extraction script for lai_method ${LAI_METHOD}: copy scripts/${LAI_X} from Tractor commit 2860728 there, as docs/HPC_SITE.md says)")
        fi
    fi
else
    for stratum in "${STRATA[@]}"; do
        anc_f="${REPO}/data/tractor/${stratum}/ancestries.txt"
        [[ "${stratum}" == POOLED ]] && anc_f="${REPO}/data/tractor/ancestries.txt"   # the cohort's list
        [[ -s "${anc_f}" ]] || MISSING_ANC+=("${anc_f}")
    done
fi
# PRS, and GxG's pooled task when there are Tractor files, read the cohort-wide list instead
if [[ "${RUN_PRS}" == true || ( "${RUN_GXG}" == true && -d "${REPO}/data/tractor" ) ]]; then
    [[ -s "${REPO}/data/tractor/ancestries.txt" ]] || MISSING_ANC+=("${REPO}/data/tractor/ancestries.txt")
fi
if [[ ${#MISSING_ANC[@]} -gt 0 ]]; then
    if [[ $DRY_RUN == 1 ]]; then
        printf 'WARNING: missing %s (a launch would refuse)\n' "${MISSING_ANC[@]}"
    else
        printf 'REFUSED: missing %s (one per stratum; docs/HANDOFF_CONTRACT.md)\n' "${MISSING_ANC[@]}" >&2
        exit 2
    fi
fi
# GxG (step 6) reads the bundle's PLINK set, HANDOFF_DIR/genotypes/cohort.hardcall.maf01 (30 Nov 2026): it
# must be there before the GxG arrays are queued. A dry run warns; a launch refuses.
if [[ "${RUN_GXG}" == true ]]; then
    MISSING_GENO=()
    for ext in bed bim fam; do
        [[ -s "${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01.${ext}" ]] || MISSING_GENO+=("${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01.${ext}")
    done
    if [[ ${#MISSING_GENO[@]} -gt 0 ]]; then
        if [[ $DRY_RUN == 1 ]]; then printf 'WARNING: missing %s (RUN_GXG=true; a launch would refuse)\n' "${MISSING_GENO[@]}"
        else printf 'REFUSED: missing %s (RUN_GXG=true: GxG reads these genotypes)\n' "${MISSING_GENO[@]}" >&2; exit 2; fi
    fi
fi

# Every trait's columns must be in the phenotype file: a binary or quantitative trait its own
# column, a survival trait <trait>_time and <trait>_event (or its TIME_COL_<trait> /
# EVENT_COL_<trait>), plus eoi_day under TIME_ORIGIN=eoi, the COX_STRATA column and any
# COX_EXTRA_COVARIATES; SAMPLE_SUBSET's column, with at least one row matching. Checked here,
# before anything is queued. A dry run warns; a launch refuses.
PHENO_SOURCE="${PHENO_IN:-${HANDOFF_DIR}/phenotypes/phenotypes.tsv}"
PHENO_HEADER=""
[[ -s "${PHENO_SOURCE}" ]] && PHENO_HEADER="$(head -1 "${PHENO_SOURCE}" | tr '\t' '\n')"
SURV_COLS=()
PHENO_PROBLEMS=()
for trait in "${TRAITS[@]}"; do
    [[ "$trait" =~ ^[A-Za-z][A-Za-z0-9_]*$ ]] || { echo "REFUSED: trait name '${trait}' (letters, digits and _ only)" >&2; exit 2; }
    if trait_is_survival "$trait"; then
        need=("$(trait_time_col "$trait")" "$(trait_event_col "$trait")")
        SURV_COLS+=("${trait}:${need[0]}/${need[1]}")
        [[ "${TIME_ORIGIN}" == eoi ]] && need+=("${EOI_COL}")
        [[ -n "${COX_STRATA}" ]] && need+=("${COX_STRATA}")
        [[ -n "${COX_EXTRA_COVARIATES}" ]] && { IFS=',' read -ra _cx <<< "${COX_EXTRA_COVARIATES}"; need+=("${_cx[@]}"); }
        [[ "${COX_STUDY_TERM}" != none ]] && need+=("${STUDY_GROUP_COL}")      # the study term's column (1 Dec 2026)
    else
        need=("$trait")
    fi
    if [[ -s "${PHENO_SOURCE}" ]]; then
        for c in "${need[@]}"; do
            grep -qxF -- "$c" <<< "${PHENO_HEADER}" || PHENO_PROBLEMS+=("${trait}: column ${c} is not in ${PHENO_SOURCE}")
        done
    fi
done
[[ -s "${PHENO_SOURCE}" ]] || PHENO_PROBLEMS+=("phenotype file ${PHENO_SOURCE} is missing or empty")
# VARIANT_INCLUDE (relative: from the repo root) must list something before 22 x strata tasks read it
if [[ -n "${VARIANT_INCLUDE}" ]]; then
    VI="${VARIANT_INCLUDE}"; [[ "$VI" == /* ]] || VI="${REPO}/${VI}"
    [[ -n "$(grep -v '^#' "$VI" 2>/dev/null | tr -d '[:space:]')" ]] \
        || PHENO_PROBLEMS+=("VARIANT_INCLUDE=${VARIANT_INCLUDE}: ${VI} is missing or lists no variant (bin/mrmega_lead_snps.sh writes it)")
fi
# STUDY_PERIODS (relative: from the repo root), when the study term may read it: checked now, so a table that cannot
# be read stops the launch, not each analysis that needs a merge (the adapter checks it again, bin/study_term.R).
# The first problem is named: the header (study_group, enrol_start, enrol_end), a blank or repeated study group, a
# value that is not a year / year-month / ISO date, a period ending before it starts, no row at all. A study group of
# the phenotype file without a row is a WARNING only: it stops an analysis only if that one needs a merge.
STUDY_PERIODS_NOTE=""
if [[ ${STUDY_TERM_ON} == 1 && -n "${STUDY_PERIODS}" ]]; then
    SP="${STUDY_PERIODS}"; [[ "$SP" == /* ]] || SP="${REPO}/${SP}"
    if [[ ! -s "$SP" ]]; then
        PHENO_PROBLEMS+=("STUDY_PERIODS=${STUDY_PERIODS}: ${SP} is missing or empty (start from config/study_periods.template.tsv)")
    else
        sp_problem="$(awk -F'\t' '
            function trim(x) { gsub(/^[ \t\r]+|[ \t\r]+$/, "", x); return x }
            function day(v, end,   m, d) {      # YYYYMMDD of the first (end: the last) day, or -1
                if (v ~ /^[0-9][0-9][0-9][0-9]$/) return v * 10000 + (end ? 1231 : 101)
                if (v ~ /^[0-9][0-9][0-9][0-9]-[0-9][0-9]$/) { m = substr(v, 6, 2) + 0; if (m < 1 || m > 12) return -1; return substr(v, 1, 4) * 10000 + m * 100 + (end ? 31 : 1) }
                if (v ~ /^[0-9][0-9][0-9][0-9]-[0-9][0-9]-[0-9][0-9]$/) { m = substr(v, 6, 2) + 0; d = substr(v, 9, 2) + 0
                    if (m < 1 || m > 12 || d < 1 || d > 31) return -1; return substr(v, 1, 4) * 10000 + m * 100 + d }
                return -1 }
            /^[ \t]*#/ || /^[ \t\r]*$/ { next }
            !h { h = 1; for (i = 1; i <= NF; i++) col[trim($i)] = i
                 if (!("study_group" in col) || !("enrol_start" in col) || !("enrol_end" in col)) { print "line " NR ": the header needs the tab-separated columns study_group, enrol_start, enrol_end"; bad = 1; exit }
                 next }
            { g = trim($(col["study_group"])); s = trim($(col["enrol_start"])); e = trim($(col["enrol_end"])); n++
              if (g == "") { print "line " NR ": no study_group"; bad = 1; exit }
              if (g in seen) { print "line " NR ": " g " is listed twice (also line " seen[g] ")"; bad = 1; exit }
              seen[g] = NR
              if (day(s, 0) < 0 || day(e, 1) < 0) { print "line " NR ": " g ": enrol_start \"" s "\" / enrol_end \"" e "\": use a year (2004), a year and month (2004-06) or an ISO date (2004-06-30)"; bad = 1; exit }
              if (day(e, 1) < day(s, 0)) { print "line " NR ": " g " ends (" e ") before it starts (" s ")"; bad = 1; exit } }
            END { if (bad) exit; if (!h) print "no header line (study_group, enrol_start, enrol_end)"
                  else if (!n) print "it lists no study group (a header only: copy config/study_periods.template.tsv and fill it in)" }' "$SP")"
        if [[ -n "${sp_problem}" ]]; then
            PHENO_PROBLEMS+=("STUDY_PERIODS=${STUDY_PERIODS}: ${SP} ${sp_problem}")
        elif [[ -s "${PHENO_SOURCE}" ]]; then
            sp_groups="$(awk -F'\t' '/^[ \t]*#/ || /^[ \t\r]*$/ {next} !h {h = 1; for (i = 1; i <= NF; i++) if ($i == "study_group") c = i; next} {print $c}' "$SP")"
            ph_groups="$(awk -F'\t' -v col="${STUDY_GROUP_COL}" 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == col) c = i; next} c && $c != "" && $c != "NA" {print $c}' "${PHENO_SOURCE}" | sort -u)"
            for g in ${ph_groups}; do
                grep -qxF -- "$g" <<< "${sp_groups}" \
                    || STUDY_PERIODS_NOTE+="WARNING: STUDY_PERIODS=${STUDY_PERIODS} has no row for the study group ${g} (in ${PHENO_SOURCE}): an analysis with ${g} that needs a merge stops, naming it"$'\n'
            done
        fi
    fi
fi
# LEAD_SNP_PRIMARY (the study-cohort sensitivity, arm.study_cohort): STEP 2 sets each lead SNP of that
# run's whole-cohort fit beside this run's (bin/lead_snp_comparison.sh). Both are whole-cohort fits, so
# this launch is STRATA_LIST=POOLED, and the primary run must have finished: its POOLED tables are read
# by this launch's combine jobs.
if [[ -n "${LEAD_SNP_PRIMARY}" ]]; then
    [[ "${LEAD_SNP_PRIMARY}" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] \
        || { echo "REFUSED: LEAD_SNP_PRIMARY=${LEAD_SNP_PRIMARY}; the RUN_LABEL of the primary run (letters, digits, _ . -, one folder name)" >&2; exit 2; }
    [[ "${LEAD_SNP_PRIMARY}" != "${RUN_LABEL:-}" ]] \
        || { echo "REFUSED: LEAD_SNP_PRIMARY=${LEAD_SNP_PRIMARY} is this launch's own RUN_LABEL; name the run the lead SNPs come from" >&2; exit 2; }
    [[ "${STRATA_LIST}" == POOLED ]] \
        || { echo "REFUSED: LEAD_SNP_PRIMARY=${LEAD_SNP_PRIMARY} compares whole-cohort fits; set STRATA_LIST=POOLED (it is ${STRATA_LIST})" >&2; exit 2; }
    _primary_launch="RUN_LABEL=${LEAD_SNP_PRIMARY}"; [[ -z "${GS_ARM[${LEAD_SNP_PRIMARY}]+x}" ]] || _primary_launch="ARM=${LEAD_SNP_PRIMARY}"
    for trait in "${TRAITS[@]}"; do
        f="${REPO}/results/${LEAD_SNP_PRIMARY}/gwas/${trait}/POOLED.sumstats.gz"
        [[ -s "$f" ]] || PHENO_PROBLEMS+=("LEAD_SNP_PRIMARY=${LEAD_SNP_PRIMARY}: ${f} is missing (launch ${_primary_launch} first and let its combine jobs finish)")
    done
fi
if [[ -n "${SAMPLE_SUBSET}" && -s "${PHENO_SOURCE}" ]]; then
    SUBSET_COL="${SAMPLE_SUBSET%%=*}"
    if grep -qxF -- "${SUBSET_COL}" <<< "${PHENO_HEADER}"; then
        SUBSET_N="$(awk -F'\t' -v col="${SUBSET_COL}" -v vals="${SAMPLE_SUBSET#*=}" '
            NR == 1 { for (i = 1; i <= NF; i++) if ($i == col) c = i; n = split(vals, v, ","); for (j = 1; j <= n; j++) { gsub(/^ +| +$/, "", v[j]); want[v[j]] = 1 }; next }
            ($c in want) { k++ } END { print k + 0 }' "${PHENO_SOURCE}")"
        [[ "${SUBSET_N}" -gt 0 ]] || PHENO_PROBLEMS+=("SAMPLE_SUBSET=${SAMPLE_SUBSET}: no row of ${PHENO_SOURCE} has ${SUBSET_COL} = ${SAMPLE_SUBSET#*=}")
    else
        PHENO_PROBLEMS+=("SAMPLE_SUBSET=${SAMPLE_SUBSET}: column ${SUBSET_COL} is not in ${PHENO_SOURCE}")
    fi
fi
if [[ ${#PHENO_PROBLEMS[@]} -gt 0 ]]; then
    if [[ $DRY_RUN == 1 ]]; then
        printf 'WARNING: %s (a launch would refuse)\n' "${PHENO_PROBLEMS[@]}"
    else
        printf 'REFUSED: %s\n' "${PHENO_PROBLEMS[@]}" >&2
        exit 2
    fi
fi
# Step 1a reads step 0's kinship (results/pcair/cohort.pcrelate.kinship.rds): with SKIP_PCAIR=true it must be
# there already, and with SURVIVAL_RELATEDNESS=auto the GRM too (an analysis whose share is above the warn share
# fits the frailty model on it); a dry run warns, a launch refuses
if [[ ( "${UNREL_SURV_MODE}" != none || "${UNREL_BIN_MODE}" != none ) && "${SKIP_PCAIR}" == true ]]; then
    _s1a=("${REPO}/results/pcair/cohort.pcrelate.kinship.rds" "${REPO}/results/pcair/cohort.removed_duplicates.tsv")
    [[ "${UNREL_SURV_MODE}" == auto || "${UNREL_BIN_MODE}" == auto ]] && _s1a+=("${KINSHIP:-${REPO}/results/pcair/cohort.pcrelate.grm.rds}")
    for f in "${_s1a[@]}"; do
        if [[ ! -e "$f" ]]; then
            if [[ $DRY_RUN == 1 ]]; then echo "WARNING: missing ${f} (SKIP_PCAIR=true: step 1a, the unrelated set, reads it; a launch would refuse)"
            else echo "REFUSED: missing ${f} (SKIP_PCAIR=true: step 1a, the unrelated set of the survival traits, reads it; run step 0 first)" >&2; exit 2; fi
        fi
    done
fi
# SURVIVAL_RELATEDNESS=spagrm (2 Dec 2026): every survival GWAS task reads the bundle's PLINK hard calls (GENO, default
# genotypes/cohort.hardcall.maf01) for the related pairs' pairwise IBD probabilities; they must be there (a dry run
# warns, a launch refuses), as the GRM (step 0 links it; with SKIP_PCAIR=true it must be there already)
if [[ ${#SURV_TRAITS_RUN[@]} -gt 0 && "${SURVIVAL_RELATEDNESS}" == spagrm ]]; then
    _sg=("${GENO:-${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01}".{bed,bim,fam})
    [[ "${SKIP_PCAIR}" == true ]] && _sg+=("${KINSHIP:-${REPO}/results/pcair/cohort.pcrelate.grm.rds}")
    for f in "${_sg[@]}"; do
        if [[ ! -s "$f" ]]; then
            if [[ $DRY_RUN == 1 ]]; then echo "WARNING: missing ${f} (SURVIVAL_RELATEDNESS=spagrm reads it in every survival GWAS task; a launch would refuse)"
            else echo "REFUSED: missing ${f} (SURVIVAL_RELATEDNESS=spagrm reads it in every survival GWAS task: SPAGRM's GRM and the relatives' pairwise IBD)" >&2; exit 2; fi
        fi
    done
fi
# Step 0 ingests the bundle's structure (CP-07) unless STRUCTURE_SOURCE=compute: its files must be there
if [[ "${STRUCTURE_SOURCE}" == bundle && "${SKIP_PCAIR}" != true ]]; then
    MISSING_STRUCT=()
    for f in genotypes/cohort.hardcall.maf01.fam ancestry/strata.tsv structure/cohort.pcair.pcs.tsv \
             structure/cohort.pcrelate.grm.rds structure/cohort.pcrelate.kinship.rds; do
        [[ -s "${HANDOFF_DIR}/${f}" ]] || MISSING_STRUCT+=("${HANDOFF_DIR}/${f}")
    done
    if [[ ${#MISSING_STRUCT[@]} -gt 0 ]]; then
        if [[ $DRY_RUN == 1 ]]; then printf 'WARNING: missing %s (a launch would refuse)\n' "${MISSING_STRUCT[@]}"
        else printf 'REFUSED: missing %s (STRUCTURE_SOURCE=bundle reads the shipped structure; it never recomputes it)\n' "${MISSING_STRUCT[@]}" >&2; exit 2; fi
    fi
fi
# HET_OUTLIERS=exclude (QC-3) reads the bundle's qc/heterozygosity_flags.tsv in every GWAS task, step 1a, GxG and PRS
# validation: it must be there (the bundle checker does not require it; a dry run warns, a launch refuses). Its
# counts go into params.tsv (HET_FLAGS, derived) and the launch log.
HET_FLAGS_FILE="${HANDOFF_DIR}/qc/heterozygosity_flags.tsv"
HET_FLAGS_DESC=""
if [[ -s "${HET_FLAGS_FILE}" ]]; then
    HET_FLAGS_DESC="$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "flag") c = i; next} c {n[$c]++; t++}
        END {printf "%d samples flagged in %s: %d outlier_high_F, %d outlier_low_F (robust |z| > 4), %d review (3 < |z| <= 4), %d none", t, FILENAME, n["outlier_high_F"], n["outlier_low_F"], n["review"], n["none"]}' "${HET_FLAGS_FILE}")"
fi
if [[ "${HET_OUTLIERS}" == exclude && -z "${HET_FLAGS_DESC}" ]]; then
    if [[ $DRY_RUN == 1 ]]; then echo "WARNING: missing ${HET_FLAGS_FILE} (HET_OUTLIERS=exclude reads it; a launch would refuse)"
    else echo "REFUSED: missing ${HET_FLAGS_FILE}: HET_OUTLIERS=exclude (QC-3) leaves the bundle's heterozygosity outliers out of every analysis and reads them there; set HET_OUTLIERS=keep with a RUN_LABEL to run with everyone" >&2; exit 2; fi
fi
# ---------------------------------------------------------------------------
# Step 0's bundle intake (2 Dec 2026; docs/WORKFLOW.md section 10, "Step 0: the sex review, the QC flags and the
# exclusion list"), read here at launch so the counts are in this log and in params.tsv (QC_FLAGS, SEX_REVIEW,
# EXCLUDED_SAMPLES). Nothing here removes anyone: the owner reviews results/qc/sex_review.tsv and chooses, with
# EXCLUDE_SAMPLES (bin/make_exclusion_list.sh writes the list).
# ---------------------------------------------------------------------------
# 1. What the harmonization run flagged (qc/flags_samples.tsv, qc/flags_variants.tsv; a bundle made before 1 Dec 2026 has
#    neither): counts per check and action. A flagged (kept) sample or variant stays in this run unless HET_OUTLIERS
#    (heterozygosity, from qc/heterozygosity_flags.tsv, above) or EXCLUDE_SAMPLES leaves it out.
flag_counts() {   # FILE: "<n> flagged and kept (<check> <n>, ...), <n> removed upstream (<check> <n>, ...)"
    awk -F'\t' 'NR == 1 {next}
        { a = ($6 == "remove") ? "r" : "f"; if (!((a, $2) in n)) order[a, ++m[a]] = $2; n[a, $2]++; t[a]++ }
        END { for (j = 1; j <= 2; j++) { a = (j == 1) ? "f" : "r"; s = ""
                  for (i = 1; i <= m[a]; i++) s = s (i > 1 ? ", " : "") order[a, i] " " n[a, order[a, i]]
                  printf "%s%d %s%s", (j > 1 ? ", " : ""), t[a] + 0, (a == "f" ? "flagged and kept" : "removed upstream"), (s == "" ? "" : " (" s ")") } }' "$1"
}
if [[ -s "${HANDOFF_DIR}/qc/flags_samples.tsv" && -s "${HANDOFF_DIR}/qc/flags_variants.tsv" ]]; then
    QC_FLAGS_DESC="samples $(flag_counts "${HANDOFF_DIR}/qc/flags_samples.tsv"); variants $(flag_counts "${HANDOFF_DIR}/qc/flags_variants.tsv") (the bundle's qc/flags_samples.tsv and qc/flags_variants.tsv; what is flagged stays in this run unless HET_OUTLIERS or EXCLUDE_SAMPLES leaves it out)"
else
    QC_FLAGS_DESC="none in the bundle (no qc/flags_samples.tsv and qc/flags_variants.tsv: a bundle made before 1 Dec 2026)"
fi
# 2. The sex review: the harmonization sex check (qc/sex_check.tsv, one row per sample: the genotype sex from the chip's
#    chromosome X against the reported sex) against the phenotype file's sex (SEX_COL, coded per SEX_CODES). Listed in
#    results/qc/sex_review.tsv (shared by every RUN_LABEL, as step 0's outputs are; a copy in the run record): every
#    sample the harmonization check flagged (PROBLEM), and every sample whose genotype sex (male, female or ambiguous)
#    is not the phenotype file's; not compared: TOO_FEW_X_SNPS (no genotype sex) and an unknown phenotype sex. A value
#    of SEX_COL that SEX_CODES does not name is a problem (the dry run warns, a launch refuses): a review on the wrong
#    coding would list the wrong people.
SEX_CHECK_FILE="${HANDOFF_DIR}/qc/sex_check.tsv"; SEX_REVIEW="${REPO}/results/qc/sex_review.tsv"
SEX_PROBLEMS=(); SEX_WARN=""; SEX_REVIEW_ROWS=""; declare -A SX=([nrow]=0)
SEX_REVIEW_HDR=$'sample_id\tplatform\tgenotype_sex\tphenotype_sex\treported_sex\treported_sex_source\tF\tx_snps\ty_calls\tsex_check_status\tflagged_by\treason'
_sx_summary="$(awk -F'\t' 'NR > 1 && $3 == "sex_check" {print $6; exit}' "${HANDOFF_DIR}/qc/qc_summary.tsv" 2>/dev/null || true)"
if [[ -s "${SEX_CHECK_FILE}" ]]; then
    _sx_codes="$(tr ',' '\n' <<< "${SEX_CODES}" | awk -F: '{ k[$1]++; n = split($2, v, "/")
            for (i = 1; i <= n; i++) { if ((v[i] in seen) && p == "") p = "the value " v[i] " is given twice"; seen[v[i]] = 1 }
            if ($1 != "male" && $1 != "female" && $1 != "unknown" && p == "") p = $1 " is not male, female or unknown" }
        END { if (p == "" && (!k["male"] || !k["female"])) p = "it must name the codes of male and female"; if (p != "") print p }')"
    [[ -z "${_sx_codes}" ]] || SEX_PROBLEMS+=("SEX_CODES=${SEX_CODES}: ${_sx_codes} (use male:<value>,female:<value>[,unknown:<value>])")
    _sx_pheno="${PHENO_SOURCE}"; [[ -s "${_sx_pheno}" ]] || _sx_pheno=/dev/null
    # R lines: the review's rows; C lines: key, value (the counts)
    _sx_out="$(awk -v codes="${SEX_CODES}" -v col="${SEX_COL}" '
        BEGIN { FS = OFS = "\t"; n = split(codes, parts, ",")
                for (i = 1; i <= n; i++) { k = parts[i]; sub(/:.*/, "", k); v = parts[i]; sub(/^[^:]*:/, "", v)
                    m = split(v, vs, "/"); for (j = 1; j <= m; j++) code[vs[j]] = k }
                src["reported_sex_file"] = "from the reported-sex file"; src["fam"] = "from the input .fam"; src["none"] = "no source" }
        FILENAME == ARGV[1] && FNR == 1 { for (i = 1; i <= NF; i++) { if ($i == "sample_id") ic = i; if ($i == "IID") iic = i; if ($i == col) sc = i }
                                          if (!ic) ic = iic; next }
        FILENAME == ARGV[1] { if (!ic || !sc) next; v = $sc; gsub(/^[ \t]+|[ \t\r]+$/, "", v)
                              if (v == "" || v == "NA") s = "unknown"; else if (v in code) s = code[v]
                              else { s = "unknown"; nbad++; if (badv == "") { badv = v; badid = $ic } }
                              psex[$ic] = s; pval[$ic] = (v == "" ? "empty" : v); next }
        FNR == 1 { next }
        { id = $1; st = $9; gs = $5; ntot++; cnt[st]++
          ps = !sc ? "unknown" : ((id in psex) ? psex[id] : "not in the phenotype file"); if (sc && !(id in psex)) nmiss++
          called = (gs == "male" || gs == "female" || gs == "ambiguous"); known = (ps == "male" || ps == "female")
          prob = (st == "PROBLEM"); dis = called && known && gs != ps
          if (called && known) { ncmp++; if (gs == ps) nagree++ } else if (called) nunk++
          if (dis) { ndis++; if (gs == "ambiguous") namb++ }
          if (!prob && !dis) next
          g = (gs == "ambiguous") ? "the genotypes do not clearly say male or female (chromosome X F " $6 ", ambiguous)" : "the genotypes say " gs " (chromosome X F " $6 ")"
          p = "the phenotype file says " ps " (" col " = " pval[id] ")"
          if (prob && dis) { fb = "both"; nboth++; r = "flagged by the harmonization sex check: " g ", but the reported sex is " $3 " (" src[$4] "); " p ", which the genotypes do not say either" }
          else if (prob) { fb = "sex_check"; r = "flagged by the harmonization sex check: " g ", but the reported sex is " $3 " (" src[$4] "); " \
                           (known ? p ", as the genotypes do" : "the phenotype file has no sex for it (" (!sc ? "no column " col : ((id in psex) ? col " = " pval[id] : "not in the phenotype file")) ")") }
          else { fb = "phenotype"; r = g ", but " p "; the harmonization sex check did not flag it (" st (st == "OK" ? ": the reported sex is " $3 ", " src[$4] : ": no reported sex upstream") ")" }
          nrow++; print "R", id, $2, gs, ps, $3, $4, $6, $7, $8, st, fb, r }
        END { print "C", "nrow", nrow + 0; print "C", "problem", cnt["PROBLEM"] + 0; print "C", "disagree", ndis + 0; print "C", "ambiguous", namb + 0
              print "C", "both", nboth + 0; print "C", "ok", cnt["OK"] + 0; print "C", "no_reported", cnt["NO_REPORTED_SEX"] + 0
              print "C", "too_few", cnt["TOO_FEW_X_SNPS"] + 0; print "C", "total", ntot + 0; print "C", "compared", ncmp + 0; print "C", "agree", nagree + 0
              print "C", "unknown", nunk + 0; print "C", "not_in_pheno", nmiss + 0; print "C", "nbad", nbad + 0; print "C", "badv", badv; print "C", "badid", badid
              print "C", "has_col", (sc ? 1 : 0) }' "${_sx_pheno}" "${SEX_CHECK_FILE}")"
    while IFS=$'\t' read -r _t _k _v; do [[ "${_t}" == C ]] && SX[${_k}]="${_v}"; done <<< "${_sx_out}"
    SEX_REVIEW_ROWS="$(awk '/^R\t/ {print substr($0, 3)}' <<< "${_sx_out}")"
    if [[ "${SX[has_col]}" != 1 ]]; then
        SEX_WARN="the phenotype file ${PHENO_SOURCE} has no column ${SEX_COL} (SEX_COL): the sex review lists the harmonization check's PROBLEM samples only, compared with no phenotype sex"
    elif [[ "${SX[nbad]}" -gt 0 ]]; then
        SEX_PROBLEMS+=("SEX_COL=${SEX_COL}: ${SX[nbad]} value(s) of ${PHENO_SOURCE} are not coded by SEX_CODES=${SEX_CODES}, e.g. '${SX[badv]}' (sample ${SX[badid]}): set SEX_CODES to the phenotype file's coding (male:<value>,female:<value>[,unknown:<value>]; NA or empty is unknown), or the sex review compares the wrong sexes")
    elif [[ "${SX[compared]}" -ge 4 && $(( 2 * (SX[disagree] - SX[ambiguous]) )) -gt "${SX[compared]}" ]]; then
        SEX_WARN="the genotype sex disagrees with ${SEX_COL} for $(( SX[disagree] - SX[ambiguous] )) of the ${SX[compared]} samples compared: is SEX_CODES=${SEX_CODES} the phenotype file's coding the right way round?"
    fi
    SEX_REVIEW_DESC="${SX[nrow]} sample(s) to review in results/qc/sex_review.tsv: ${SX[problem]} flagged by the harmonization sex check (PROBLEM), ${SX[disagree]} whose genotype sex is not the phenotype file's ${SEX_COL} (${SX[ambiguous]} of them ambiguous), ${SX[both]} both; qc/sex_check.tsv: ${SX[total]} samples, OK ${SX[ok]}, PROBLEM ${SX[problem]}, NO_REPORTED_SEX ${SX[no_reported]}, TOO_FEW_X_SNPS ${SX[too_few]} (no genotype sex: not compared); ${SEX_COL} compared for ${SX[compared]} (${SX[agree]} agree), unknown for ${SX[unknown]}; nobody is removed (EXCLUDE_SAMPLES, bin/make_exclusion_list.sh)"
elif [[ "${_sx_summary}" == flag ]]; then
    SEX_PROBLEMS+=("${HANDOFF_DIR}/qc/qc_summary.tsv says the sex check ran (sex_check flag), but ${SEX_CHECK_FILE} is missing (bin/check_handoff_bundle.sh refuses this bundle)")
    SEX_REVIEW_DESC="missing: qc/qc_summary.tsv says the sex check ran, but there is no qc/sex_check.tsv"
elif [[ "${_sx_summary}" == off ]]; then
    SEX_REVIEW_DESC="not checked: the harmonization run did not check sex (qc/qc_summary.tsv: sex_check off, check_sex = false); nothing to review"
else
    SEX_REVIEW_DESC="no qc/sex_check.tsv in the bundle (a bundle made before 1 Dec 2026): nothing to review"
fi
# 3. The owner's sample exclusions (EXCLUDE_SAMPLES; bin/make_exclusion_list.sh writes the list from the sex review):
#    read as every job reads it (exclusion_rows, bin/slurm_utils.sh), every ID checked against the cohort (the bundle's
#    .fam, else the phenotype file); an unreadable list, an ID twice, an empty list or an ID not in the cohort is a
#    problem (the dry run warns, a launch refuses). The launch keeps a copy, each ID with its reason, in its run record
#    (excluded_samples.tsv), and every job reads that copy (GWAS_EXCLUDE_FILE), so the list cannot change under a run.
unset GWAS_EXCLUDE_FILE
EXCL_PROBLEMS=(); EXCL_ROWS=""; EXCL_PATH=""; EXCL_MD5=""; EXCL_COHORT=""
EXCL_DESC="none (EXCLUDE_SAMPLES not set)"
if [[ -n "${EXCLUDE_SAMPLES}" ]]; then
    EXCL_PATH="${EXCLUDE_SAMPLES}"; [[ "${EXCL_PATH}" == /* ]] || EXCL_PATH="${REPO}/${EXCL_PATH}"
    if ! _ex_out="$(exclusion_rows "${EXCL_PATH}" 2>&1)"; then
        EXCL_PROBLEMS+=("EXCLUDE_SAMPLES=${EXCLUDE_SAMPLES}: ${EXCL_PATH} $(tail -1 <<< "${_ex_out}")")
    elif [[ -z "${_ex_out}" ]]; then
        EXCL_PROBLEMS+=("EXCLUDE_SAMPLES=${EXCLUDE_SAMPLES}: ${EXCL_PATH} lists no sample (unset EXCLUDE_SAMPLES to leave nobody out)")
    else
        EXCL_ROWS="${_ex_out}"
        if [[ -s "${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01.fam" ]]; then
            EXCL_COHORT="${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01.fam"; _ex_ids="$(awk '{print $2}' "${EXCL_COHORT}")"
        elif [[ -s "${PHENO_SOURCE}" ]]; then
            EXCL_COHORT="${PHENO_SOURCE}"
            _ex_ids="$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) {if ($i == "sample_id") c = i; if ($i == "IID" && !d) d = i}; if (!c) c = d; next} c {print $c}' "${PHENO_SOURCE}")"
        fi
        if [[ -z "${EXCL_COHORT}" ]]; then
            EXCL_PROBLEMS+=("EXCLUDE_SAMPLES=${EXCLUDE_SAMPLES}: no cohort to check the IDs against (neither ${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01.fam nor ${PHENO_SOURCE})")
        else
            _ex_unknown="$(awk -F'\t' 'NR == FNR {c[$1] = 1; next} !($1 in c) {print $1 " (line " $3 ")"}' <(printf '%s\n' "${_ex_ids}") <(printf '%s\n' "${EXCL_ROWS}"))"
            if [[ -n "${_ex_unknown}" ]]; then
                _ex_nu="$(wc -l <<< "${_ex_unknown}")"; _ex_more=""; [[ "${_ex_nu}" -le 5 ]] || _ex_more=", ..."
                EXCL_PROBLEMS+=("EXCLUDE_SAMPLES=${EXCLUDE_SAMPLES}: ${_ex_nu} ID(s) are not samples of the cohort (${EXCL_COHORT}): $(head -5 <<< "${_ex_unknown}" | paste -sd, - | sed 's/,/, /g')${_ex_more} (a typo, or a list made for another bundle?)")
            fi
        fi
        EXCL_MD5="$(cut -f1 <<< "${EXCL_ROWS}" | LC_ALL=C sort -u | md5sum | cut -d' ' -f1)"
        _ex_n="$(wc -l <<< "${EXCL_ROWS}")"
        _ex_rev="$(awk -F'\t' 'NR == FNR {if ($1 != "") r[$1] = 1; next} ($1 in r) {k++} END {print k + 0}' <(printf '%s\n' "${SEX_REVIEW_ROWS}") <(printf '%s\n' "${EXCL_ROWS}"))"
        EXCL_DESC="${_ex_n} sample(s) of ${EXCL_PATH} (ids md5 ${EXCL_MD5}; ${_ex_rev} of them in this launch's sex review) leave the GWAS, the unrelated sets, GxG and PRS validation (the MR-MEGA inputs are checked against it), each with its reason in the run record's excluded_samples.tsv"
    fi
fi
for _p in ${SEX_PROBLEMS[@]+"${SEX_PROBLEMS[@]}"} ${EXCL_PROBLEMS[@]+"${EXCL_PROBLEMS[@]}"}; do
    if [[ $DRY_RUN == 1 ]]; then echo "WARNING: ${_p} (a launch would refuse)"; else echo "REFUSED: ${_p}" >&2; _refuse=1; fi
done
[[ -z "${_refuse:-}" ]] || exit 2
# Covariates (CP-08): unset means the study's list plus PC1..PC5, resolved once here so every job
# uses the same list and params.tsv records it (set_by bundle). Every name must be a column the
# models will see: a PC in the PC files step 0 lays out (or one of the N_PCS PCs it computes),
# anything else in the phenotype file. Whether the values are numeric is checked in each task.
if [[ "${RR_SET_BY[COVARIATES]}" == job ]]; then
    if COVARIATES="$(default_covariates)"; then RR_SET_BY[COVARIATES]=bundle; else COVARIATES=""; fi
    export COVARIATES
fi
[[ -z "${COVARIATES}" ]] || rr_check_domains COVARIATES || exit 2
# once COVARIATES is resolved (the bundle's list when unset): COX_EXTRA_COVARIATES must add, not repeat
if [[ -n "${COX_EXTRA_COVARIATES}" ]]; then
    IFS=',' read -ra _cx <<< "${COX_EXTRA_COVARIATES}"
    for c in "${_cx[@]}"; do
        [[ ",${COVARIATES}," == *",${c},"* ]] && { echo "REFUSED: ${c} is in both COVARIATES and COX_EXTRA_COVARIATES" >&2; exit 2; }
    done
fi
if [[ ${STUDY_TERM_ON} == 1 && ",${COVARIATES}," == *",${STUDY_GROUP_COL},"* ]]; then
    echo "REFUSED: COVARIATES names ${STUDY_GROUP_COL}, the study column, which COX_STUDY_TERM=${COX_STUDY_TERM} puts in the survival model as the study term (leave it out of COVARIATES; FACTOR_COVARIATES=${STUDY_GROUP_COL}:@largest adjusts the binary and quantitative traits for it)" >&2
    exit 2
fi
# FACTOR_COVARIATES' columns are in the model too (the adapter adds the ones COVARIATES does not name)
FACTOR_COLS=""
if [[ -n "${FACTOR_COVARIATES}" ]]; then FACTOR_COLS="$(tr ',' '\n' <<< "${FACTOR_COVARIATES}" | cut -d: -f1 | paste -sd, -)"; fi
# Inside a subset no covariate may be a column the subset selects on (e.g. no MRD covariate inside an
# MRD arm); the refusal says what to set instead
if [[ -n "${SUBSET_LINKED}" ]]; then
    for sw in COVARIATES COX_EXTRA_COVARIATES COX_STRATA FACTOR_COVARIATES; do
        IFS=',' read -ra _v <<< "${!sw}"; _bad=(); _keep=()
        for c in ${_v[@]+"${_v[@]}"}; do if [[ "${SUBSET_LINKED}" == *",${c%%:*},"* ]]; then _bad+=("${c%%:*}"); else _keep+=("$c"); fi; done
        [[ ${#_bad[@]} -eq 0 ]] || { echo "REFUSED: SAMPLE_SUBSET=${SAMPLE_SUBSET} selects on ${SAMPLE_SUBSET%%=*} (linked columns: ${_linked_desc}), so ${_bad[*]} cannot be a covariate inside it (set ${sw}=$(IFS=,; echo "${_keep[*]:-}"))" >&2; exit 2; }
    done
fi
COV_PROBLEMS=()
[[ -n "${COVARIATES}" ]] || COV_PROBLEMS+=("no covariates: COVARIATES is not set and ${HANDOFF_DIR}/phenotypes/covariates.txt is missing")
PC_FILES=()        # the files whose PC columns the tasks will use, where they exist already
PC_SETS=(cohort); [[ "${PC_SCALE}" == stratum ]] && PC_SETS+=("${STRATA[@]}")   # PC_SCALE=cohort: cohort PCs only
for S in "${PC_SETS[@]}"; do
    if [[ "${SKIP_PCAIR}" == true ]]; then f="${REPO}/results/pcair/${S}.phenotypes.with_pcs.tsv"
    elif [[ "${STRUCTURE_SOURCE}" == bundle && "$S" == cohort ]]; then f="${HANDOFF_DIR}/structure/cohort.pcair.pcs.tsv"
    elif [[ "${STRUCTURE_SOURCE}" == bundle ]]; then f="${HANDOFF_DIR}/structure/strata/${S}.pcair.pcs.tsv"
    else continue; fi
    [[ -s "$f" ]] && PC_FILES+=("$f")
done
IFS=',' read -ra COV_NAMES <<< "${COVARIATES}${FACTOR_COLS:+,${FACTOR_COLS}}"
for c in "${COV_NAMES[@]}"; do
    if [[ "$c" =~ ^PC([0-9]+)$ ]]; then
        if [[ "${STRUCTURE_SOURCE}" == compute && "${SKIP_PCAIR}" != true ]]; then
            (( BASH_REMATCH[1] <= N_PCS )) || COV_PROBLEMS+=("covariate ${c}: STRUCTURE_SOURCE=compute writes N_PCS=${N_PCS} PCs")
        fi
        for f in ${PC_FILES[@]+"${PC_FILES[@]}"}; do
            grep -qxF -- "$c" <<< "$(head -1 "$f" | tr '\t' '\n')" || COV_PROBLEMS+=("covariate ${c} is not a column of ${f}")
        done
    elif [[ -s "${PHENO_SOURCE}" ]]; then
        grep -qxF -- "$c" <<< "${PHENO_HEADER}" || COV_PROBLEMS+=("covariate ${c} is not a column of ${PHENO_SOURCE}")
    fi
done
if [[ ${#COV_PROBLEMS[@]} -gt 0 ]]; then
    if [[ $DRY_RUN == 1 ]]; then printf 'WARNING: %s (a launch would refuse)\n' "${COV_PROBLEMS[@]}"
    else printf 'REFUSED: %s\n' "${COV_PROBLEMS[@]}" >&2; exit 2; fi
fi
RR_EXTRA_PARAMS="$(printf 'SURVIVAL_COLUMNS\t%s\tderived\nHANDOFF_DIR\t%s\tderived\nSETTINGS_FILE\t%s\tderived' \
    "$(IFS=,; echo "${SURV_COLS[*]:-none}")" "${HANDOFF_DIR}" "${GS_FILE:-none}")"
# The heterozygosity flags (QC-3): what the bundle flags, and what this launch does with it
RR_EXTRA_PARAMS+="$(printf '\nHET_FLAGS\t%s\tderived' "$([[ "${HET_OUTLIERS}" == exclude ]] && echo "outliers excluded" || echo "everyone kept (HET_OUTLIERS=keep)"): ${HET_FLAGS_DESC:-no ${HET_FLAGS_FILE}}")"
# Step 0's bundle intake (2 Dec 2026): what the harmonization run flagged, the sex review, the sample exclusions
RR_EXTRA_PARAMS+="$(printf '\nQC_FLAGS\t%s\tderived\nSEX_REVIEW\t%s\tderived\nEXCLUDED_SAMPLES\t%s\tderived' "${QC_FLAGS_DESC}" "${SEX_REVIEW_DESC}" "${EXCL_DESC}")"
# The landmark's column (TIME_ORIGIN=eoi): the GWAS, PRS validation and GxG all count from it
if [[ ${#SURV_COLS[@]} -gt 0 && "${TIME_ORIGIN}" == eoi ]]; then
    RR_EXTRA_PARAMS+="$(printf '\nEOI_COLUMN\t%s\tderived' "${EOI_COL}")"
fi
# What the survival traits fit, in words (decision GW-11), for the run record and the launch log
SURVIVAL_ANALYSIS=""
if [[ ${#SURV_TRAITS_RUN[@]} -gt 0 ]]; then
    _spa="1-df tests: $([[ "${SPA_METHOD}" == none ]] && echo "normal approximation" || echo "${SPA_METHOD} saddlepoint")"
    _joint="$([[ "${ASSOC_MODEL}" == standard ]] && echo "no joint test (ASSOC_MODEL=standard)" || { [[ "${JOINT_REFIT}" == true ]] && echo "joint test refitted below ${JOINT_REFIT_P}" || echo "joint test: score (JOINT_REFIT=false)"; })"
    # the exact refit of the screened variants (REFIT_SCREEN_P, the layered rule of 10 Dec 2026), in words, so the launch log
    # and params.tsv say whether it runs and from which p (11 Dec 2026: it was the one correction setting not echoed)
    if awk -v v="${REFIT_SCREEN_P}" 'BEGIN {exit !(v + 0 > 0)}'; then
        _exact="exact refit (coxph; Firth below FIRTH_EVENTS_MIN=${FIRTH_EVENTS_MIN} carrier events) of each variant whose smallest calibrated p is below REFIT_SCREEN_P=${REFIT_SCREEN_P}: effect sizes in the *_EXACT columns"
        _exact_me="exact refit with coxme on the GRM below REFIT_SCREEN_P=${REFIT_SCREEN_P}"
    else
        _exact="no exact refit (REFIT_SCREEN_P=0)"; _exact_me="${_exact}"
    fi
    _set="step 1a chooses an unrelated set within each analysis (each stratum, and POOLED): of each pair with kinship > ${SURVIVAL_KIN_THRESH} one sample removed before any fit (ties: the lower call rate, then the seeded random pick, SURVIVAL_TIE_SEED=${SURVIVAL_TIE_SEED})"
    _frailty="the Cox frailty model (coxme) on the GRM, everyone (relatives kept; needs coxme; ${_spa}, its CGF ignoring the relatedness: SPAGRM, PMID 39915470, is the published route if many relatives must stay; no joint-test refit; ${_exact_me})"
    case "${SURVIVAL_RELATEDNESS}" in
        auto)      SURVIVAL_ANALYSIS="${_set}; per analysis the primary model is Cox (coxph) on that set, no GRM (${_spa}; ${_joint}; ${_exact}), when at most SURVIVAL_REMOVED_WARN_SHARE=${SURVIVAL_REMOVED_WARN_SHARE} of its candidates leave it, else ${_frailty}; each analysis's decision and share in relatedness.tsv" ;;
        unrelated) SURVIVAL_ANALYSIS="${_set}; Cox (coxph) on that set in every analysis, no GRM; ${_spa}; ${_joint}; ${_exact}; a warning where more than ${SURVIVAL_REMOVED_WARN_SHARE} of an analysis's candidates go" ;;
        spagrm)    SURVIVAL_ANALYSIS="Cox (coxph) on everyone, relatives kept, no frailty, in every analysis; P_TOTAL by SPAGRM (PMID 39915470, R package GRAB; SPA_CUTOFF=${SPA_CUTOFF}): the relatives' genotypes dependent through the GRM's pairs above 0.05 and their pairwise IBD probabilities (GRAB::getPairwiseIBD on ${GENO:-${HANDOFF_DIR}/genotypes/cohort.hardcall.maf01}); the Tractor terms (P_<anc>, P_JOINT, P_HET) not tested (NA: SPAGRM tests one genotype per variant); no exact refit (the relatives are kept without a frailty); no unrelated set" ;;
        *)         SURVIVAL_ANALYSIS="${_frailty}, in every analysis; no unrelated set" ;;
    esac
    RR_EXTRA_PARAMS+="$(printf '\nSURVIVAL_ANALYSIS\t%s\tderived' "${SURVIVAL_ANALYSIS}")"
    # The study term (decided 1 Dec 2026), in words: what the main model and the sensitivity form fit
    _st_lead="the lead SNPs (P_TOTAL or P_JOINT < ${LEAD_SNP_P}${VARIANT_INCLUDE:+; with VARIANT_INCLUDE every listed variant})"
    case "${COX_STUDY_TERM}" in
        strata)    SURVIVAL_STUDY_TERM="strata: the main model is Cox stratified on ${STUDY_GROUP_COL} (a baseline hazard per study group, one SNP effect); ${STUDY_GROUP_COL} as a factor covariate for ${_st_lead}, the sensitivity analysis" ;;
        covariate) SURVIVAL_STUDY_TERM="covariate: the main model has ${STUDY_GROUP_COL} as a factor covariate (reference the largest group); Cox stratified on ${STUDY_GROUP_COL} for ${_st_lead}, the sensitivity analysis" ;;
        *)         SURVIVAL_STUDY_TERM="none: no study term" ;;
    esac
    _sp_desc="${STUDY_PERIODS}"; [[ -n "${_sp_desc}" ]] || _sp_desc="not set: an analysis that needs a merge stops, naming what is missing"
    [[ "${COX_STUDY_TERM}" == none ]] || SURVIVAL_STUDY_TERM+="; in each analysis a study group with fewer than ${MIN_EVENTS_PER_STUDY} events is merged with the study period closest to its own (STUDY_MERGE_OVERLAP=${STUDY_MERGE_OVERLAP:-$(rr_default STUDY_MERGE_OVERLAP)}; STUDY_PERIODS=${_sp_desc})"
    RR_EXTRA_PARAMS+="$(printf '\nSURVIVAL_STUDY_TERM\t%s\tderived' "${SURVIVAL_STUDY_TERM}")"
fi
# What the binary traits fit, in words (BINARY_RELATEDNESS, decided 2 Dec 2026: the survival rule), for the run record
# and the launch log
BINARY_ANALYSIS=""
if [[ ${#BIN_TRAITS_RUN[@]} -gt 0 ]]; then
    _bspa="1-df tests: $([[ "${SPA_METHOD}" == none ]] && echo "normal approximation" || echo "fastSPA saddlepoint")"
    _bjoint="$([[ "${ASSOC_MODEL}" == standard ]] && echo "no joint test (ASSOC_MODEL=standard)" || { [[ "${JOINT_REFIT}" == true ]] && echo "joint test refitted below ${JOINT_REFIT_P} (glm, or Firth)" || echo "joint test: score (JOINT_REFIT=false)"; })"
    if awk -v v="${REFIT_SCREEN_P}" 'BEGIN {exit !(v + 0 > 0)}'; then
        _bexact="exact refit (glm; Firth below FIRTH_EVENTS_MIN=${FIRTH_EVENTS_MIN} carrier cases) of each variant whose smallest calibrated p is below REFIT_SCREEN_P=${REFIT_SCREEN_P}"
    else
        _bexact="no exact refit (REFIT_SCREEN_P=0)"
    fi
    _bset="step 1a's unrelated set of each analysis (each stratum, and POOLED; the survival traits' rule: kinship > ${SURVIVAL_KIN_THRESH}, ties: the lower call rate, then the seeded random pick, SURVIVAL_TIE_SEED=${SURVIVAL_TIE_SEED})"
    _bgrm="the GENESIS logistic mixed model with the GRM, everyone (relatives kept; ${_bspa} with the GRM's variance; P_JOINT the score test, uncorrected: no likelihood-ratio refit with a GRM; no exact refit with a GRM either: no per-variant logistic mixed model)"
    case "${BINARY_RELATEDNESS}" in
        auto)      BINARY_ANALYSIS="${_bset}; per analysis the primary model is logistic regression (the GENESIS null without the GRM) on that set (${_bspa}; ${_bjoint}; ${_bexact}), when at most SURVIVAL_REMOVED_WARN_SHARE=${SURVIVAL_REMOVED_WARN_SHARE} of its candidates leave it, else ${_bgrm}; each analysis's decision and share in relatedness.tsv (binary_primary)" ;;
        unrelated) BINARY_ANALYSIS="${_bset}; logistic regression on that set in every analysis, no GRM; ${_bspa}; ${_bjoint}; ${_bexact}; a warning where more than ${SURVIVAL_REMOVED_WARN_SHARE} of an analysis's candidates go" ;;
        *)         BINARY_ANALYSIS="${_bgrm}, in every analysis; no unrelated set" ;;
    esac
    RR_EXTRA_PARAMS+="$(printf '\nBINARY_ANALYSIS\t%s\tderived' "${BINARY_ANALYSIS}")"
fi

DEFERRED=()
for step in PRS COLOC VALIDATION GXG MRMEGA MULTISUSIE; do
    v="RUN_${step}"
    [[ "${!v}" == true ]] || DEFERRED+=("${step}")
done
RR_DEFERRED="${DEFERRED[*]:-none}"

# Run record: the run_id is computed once, here, and exported with the directory, so every job
# of this launch writes into the same results/run_record/<run_id>/.
RR_ROOT="${GWAS_RESULTS}/run_record"
if [[ $DRY_RUN == 1 ]]; then
    GWAS_RUN_ID="$(rr_preview_run_id "${RR_ROOT}")"
else
    GWAS_RUN_ID="$(rr_claim_run_dir "${RR_ROOT}")"
fi
GWAS_RUN_DIR="${RR_ROOT}/${GWAS_RUN_ID}"
export GWAS_RUN_ID GWAS_RUN_DIR
# Every job of this launch files its QC verdicts and sample counts here (CP-11; bin/qc_assert.R)
export GWAS_QC_DIR="${GWAS_RUN_DIR}/qc"
[[ $DRY_RUN == 1 ]] || rr_write_launch_record "${GWAS_RUN_DIR}" "$0" "$@"
# Step 0's bundle intake, written now that nothing refuses the launch any more: the sex review (always rewritten, so a
# review of another bundle is never left behind; header only without a sex check), a copy in the run record, and the
# sample exclusions this launch applies (excluded_samples.tsv, each ID with its reason), which every job reads
if [[ $DRY_RUN == 0 ]]; then
    mkdir -p "$(dirname "${SEX_REVIEW}")"
    { printf "## table=step 0's sex review (2 Dec 2026): the samples to look at before choosing exclusions; nobody is removed\n"
      printf "## rule=listed: every sample the harmonization sex check flagged (status PROBLEM: the genotype sex is not the reported sex, or is ambiguous), and every sample whose genotype sex (male, female or ambiguous) is not the phenotype file's sex; not compared: TOO_FEW_X_SNPS (no genotype sex) and an unknown phenotype sex\n"
      printf '## sex_check=%s\n' "$([[ -s "${SEX_CHECK_FILE}" ]] && echo "${SEX_CHECK_FILE}" || echo "none: ${SEX_REVIEW_DESC}")"
      printf '## phenotype=%s, column %s (SEX_COL), coded %s (SEX_CODES)\n' "${PHENO_SOURCE}" "${SEX_COL}" "${SEX_CODES}"
      printf '## counts=%s\n## run=%s\n' "${SEX_REVIEW_DESC}" "${GWAS_RUN_ID}"
      printf '## next=to leave samples out of every analysis: bin/make_exclusion_list.sh --review results/qc/sex_review.tsv --all (or --ids ID,...) --out <list>, then EXCLUDE_SAMPLES=<list> in the settings file (or with a RUN_LABEL)\n'
      printf '%s\n' "${SEX_REVIEW_HDR}"
      [[ -z "${SEX_REVIEW_ROWS}" ]] || printf '%s\n' "${SEX_REVIEW_ROWS}"; } > "${SEX_REVIEW}.tmp.$$" && mv -f "${SEX_REVIEW}.tmp.$$" "${SEX_REVIEW}"
    cp "${SEX_REVIEW}" "${GWAS_RUN_DIR}/sex_review.tsv"
    if [[ -n "${EXCL_ROWS}" ]]; then
        export GWAS_EXCLUDE_FILE="${GWAS_RUN_DIR}/excluded_samples.tsv"
        { printf "## table=the samples this launch leaves out of every analysis (EXCLUDE_SAMPLES, 2 Dec 2026), each with its reason; every job reads this copy\n"
          printf '## source=%s (EXCLUDE_SAMPLES, set by %s)\n## n=%s\n## ids_md5=%s\n## cohort=every ID is a sample of %s\n' \
              "${EXCL_PATH}" "${RR_SET_BY[EXCLUDE_SAMPLES]}" "$(wc -l <<< "${EXCL_ROWS}")" "${EXCL_MD5}" "${EXCL_COHORT}"
          printf 'sample_id\treason\n'
          awk -F'\t' -v OFS='\t' '{print $1, ($2 == "" ? "(no reason given)" : $2)}' <<< "${EXCL_ROWS}"; } > "${GWAS_EXCLUDE_FILE}"
    fi
fi

trait_model() {
    if trait_is_survival "$1"; then echo survival
    elif trait_is_quantitative "$1"; then echo quantitative
    else echo binary; fi
}

# QTL types for colocalization
QTL_TYPES=("eqtl" "sqtl" "pqtl" "mqtl" "caqtl" "hqtl")

echo "=============================================="
echo "Multi-Ancestry GWAS Pipeline Submission"
echo "=============================================="
echo "Strata:    ${STRATA[*]}"
echo "Traits:    ${TRAITS[*]}"
echo "Partition: ${SLURM_PARTITION}"
echo "Account:   ${SLURM_ACCOUNT}"
echo "Logs:      ${LOG_DIR}"
echo "Results:   ${GWAS_RESULTS}${RUN_LABEL:+ (RUN_LABEL=${RUN_LABEL})}"
echo "Settings:  ${GS_FILE:-none (built-in defaults; SETTINGS_FILE)}${ARM:+ (ARM=${ARM})}"
echo "Het. QC:   HET_OUTLIERS=${HET_OUTLIERS}: $([[ "${HET_OUTLIERS}" == exclude ]] && echo "the outliers leave every analysis, the review group stays" || echo "everyone kept (the sensitivity arm)"); ${HET_FLAGS_DESC:-no ${HET_FLAGS_FILE}}"
echo "QC flags:  ${QC_FLAGS_DESC}"
echo "Sex check: ${SEX_REVIEW_DESC}"
[[ -z "${SEX_WARN}" ]] || echo "WARNING: ${SEX_WARN}"
echo "Excluded:  EXCLUDE_SAMPLES: ${EXCL_DESC}"
[[ -z "${BINARY_ANALYSIS}" ]] || echo "Binary:    BINARY_RELATEDNESS=${BINARY_RELATEDNESS}: ${BINARY_ANALYSIS}"
[[ -z "${SURVIVAL_ANALYSIS}" ]] || echo "Survival:  SURVIVAL_RELATEDNESS=${SURVIVAL_RELATEDNESS}: ${SURVIVAL_ANALYSIS}"
[[ -z "${SURVIVAL_ANALYSIS}" ]] || echo "Study term: COX_STUDY_TERM=${COX_STUDY_TERM}: ${SURVIVAL_STUDY_TERM}"
if [[ ${STUDY_TERM_ON} == 1 && "${SAMPLE_SUBSET%%=*}" == "${STUDY_GROUP_COL}" && "${SAMPLE_SUBSET#*=}" != *,* ]]; then
    echo "Study term: SAMPLE_SUBSET=${SAMPLE_SUBSET} keeps one study group, so the study term is a no-op in every analysis (each task's log and tables say so; nothing fails)"
fi
[[ -z "${STUDY_PERIODS_NOTE}" ]] || printf '%s' "${STUDY_PERIODS_NOTE}"
if [[ $DRY_RUN == 1 ]]; then
    echo "Record:    ${GWAS_RUN_DIR} (dry run: not created)"
    # what params.tsv would hold, so two dry runs can be compared row by row
    echo "params.tsv (dry run: not written):"
    rr_params_tsv | sed 's/^/  /'
    echo "end of params.tsv"
else
    echo "Record:    ${GWAS_RUN_DIR}"
fi
echo "Switches you set: $(awk -F'\t' 'NR > 1 && $3 == "environment" {printf "%s%s=%s", sep, $1, $2; sep = " "} END {if (!sep) printf "none"}' <(rr_params_tsv))"
echo "=============================================="
# Printed on every launch, so the log shows these steps were left out on purpose
if [[ ${#DEFERRED[@]} -gt 0 ]]; then
    echo "deferred: ${DEFERRED[*]} (RUN_*=false)"
else
    echo "deferred: none"
fi

# ---------------------------------------------------------------------------
# submit LABEL SBATCH_ARGS... : every sbatch goes through here, so the site arguments are
# added in one place. Sets JOB to the new job id (a placeholder "dryN" under --dry-run, so the
# printed commands still show which job waits for which).
#   --export=ALL               the job sees this launcher's environment (GWAS_REPO, LOG_DIR, switches)
#   --kill-on-invalid-dep=yes  a job whose afterok dependency failed is cancelled, not left pending forever
# A heredoc written after a submit call is the job script: sbatch reads its script from
# standard input when no script file is named.
# ---------------------------------------------------------------------------
SBATCH_SITE=(--parsable --export=ALL --partition="${SLURM_PARTITION}" --account="${SLURM_ACCOUNT}"
             --kill-on-invalid-dep=yes)
JOB=""
DRY_N=0
ALL_JOBS=()          # every job id, for the finalise job's afterany dependency
submit() {
    local label="$1"; shift
    if [[ $DRY_RUN == 1 ]]; then
        DRY_N=$((DRY_N + 1)); JOB="dry${DRY_N}"
        printf '  [DRY-RUN] %s: sbatch' "$label"; printf ' %q' "${SBATCH_SITE[@]}" "$@"; printf '\n'
    else
        JOB=$(sbatch "${SBATCH_SITE[@]}" "$@")
        JOB="${JOB%%;*}"                       # --parsable prints "jobid" or "jobid;cluster"
        echo "  ${label}: job ${JOB}"
        [[ "${NOTE_JOB:-1}" == 0 ]] || rr_note_job "${GWAS_RUN_DIR}" "${label}" "${JOB}"
    fi
    ALL_JOBS+=("${JOB}")
}

# ============================================================================
# STEP 0: GENESIS PC-AiR + PC-Relate (ancestry PCs + GRM for EVERY model)
# ============================================================================
echo ""
echo "STEP 0: the bundle's sample QC (read at launch; nobody is removed by it)"
echo "  Sex review: ${SEX_REVIEW} ($([[ $DRY_RUN == 1 ]] && echo "dry run: not written" || echo "written; a copy in the run record")): ${SX[nrow]} sample(s) to review"
if [[ -n "${EXCL_ROWS}" ]]; then
    echo "  Sample exclusions: $(wc -l <<< "${EXCL_ROWS}") sample(s) of ${EXCL_PATH} leave every analysis; $([[ $DRY_RUN == 1 ]] && echo "the run record's excluded_samples.tsv (dry run: not written)" || echo "every job reads ${GWAS_EXCLUDE_FILE}")"
fi
echo "STEP 0: Submitting structure (${STRUCTURE_SOURCE}: $([[ ${STRUCTURE_SOURCE} == bundle ]] && echo "ingest from ${HANDOFF_DIR}" || echo "PC-AiR / PC-Relate"))..."
DEPEND_PCAIR=""
if [[ "${SKIP_PCAIR}" != "true" ]]; then
    submit "structure (${STRUCTURE_SOURCE})" \
        --output="${LOG_DIR}/pcair_%j.out" --error="${LOG_DIR}/pcair_%j.err" \
        "${SCRIPT_DIR}/submit_pcair.sh"
    DEPEND_PCAIR="--dependency=afterok:${JOB}"
else
    echo "  Skipped (SKIP_PCAIR=true): reusing the structure already in results/pcair"
    # Carry that structure run's QC verdicts into this run, marked as carried, so the GWAS gate
    # sees them. Without them the gate stops on "missing assertion": nothing checked this structure.
    STRUCT_QC="${REPO}/results/pcair/qc_assertions.tsv"
    if [[ ! -f "${STRUCT_QC}" ]]; then
        echo "  WARNING: ${STRUCT_QC} not found; the GWAS jobs' QC gate will stop on a missing ${QC_REQUIRE_STRUCTURE}"
    elif [[ $DRY_RUN == 1 ]]; then
        echo "  [DRY-RUN] would carry $(( $(wc -l < "${STRUCT_QC}") - 1 )) QC verdict(s) from ${STRUCT_QC}"
    else
        mkdir -p "${GWAS_QC_DIR}/assertions.d"
        awk -F'\t' -v OFS='\t' -v src="${STRUCT_QC}" 'NR > 1 { $4 = $4 " [carried from " src ", SKIP_PCAIR=true]"; print }' \
            "${STRUCT_QC}" > "${GWAS_QC_DIR}/assertions.d/structure.carried.tsv"
        echo "  QC verdicts carried from ${STRUCT_QC}"
    fi
fi

# ============================================================================
# STEPS 0b-0d: the Tractor files (CP-16)                                 RUN_TRACTOR_PREP
# ============================================================================
# 0b: local ancestry (RFMix v2 or FLARE, as the bundle's manifest says) -> the cohort's Tractor files, 22 tasks in the lai env; 0c: each stratum's ancestries
# (after 0b and step 0, which writes results/strata); 0d: each stratum x chromosome's files. The
# GWAS waits on 0d as well as on step 0. Off: data/tractor/<S>/ is prepared beforehand.
DEPEND_GWAS_IN="${DEPEND_PCAIR}"
if [[ "${RUN_TRACTOR_PREP}" == true ]]; then
    echo ""
    echo "STEPS 0b-0d: Submitting the Tractor extraction and the per-stratum layout..."
    submit "Tractor extraction (local ancestry -> Tractor), 22 chromosomes" \
        --output="${LOG_DIR}/la_extract_%A_%a.out" --error="${LOG_DIR}/la_extract_%A_%a.err" \
        "${SCRIPT_DIR}/submit_la_extract.sh"
    J_EXTRACT="$JOB"
    J_STRUCT="${DEPEND_PCAIR#--dependency=afterok:}"
    submit "Tractor layout: each stratum's ancestries" --dependency=afterok:"${J_EXTRACT}${J_STRUCT:+:${J_STRUCT}}" \
        --output="${LOG_DIR}/la_ancestries_%j.out" --error="${LOG_DIR}/la_ancestries_%j.err" \
        "${SCRIPT_DIR}/submit_tractor_layout.sh" ancestries
    submit "Tractor layout: ${#STRATA[@]} strata x 22 chromosomes" --dependency=afterok:"${JOB}" --array="0-$(( 22 * ${#STRATA[@]} - 1 ))" \
        --output="${LOG_DIR}/la_layout_%A_%a.out" --error="${LOG_DIR}/la_layout_%A_%a.err" \
        "${SCRIPT_DIR}/submit_tractor_layout.sh" split
    DEPEND_GWAS_IN="--dependency=afterok:${JOB}${J_STRUCT:+:${J_STRUCT}}"
fi

# ============================================================================
# STEP 1a: the unrelated set of each analysis, survival and binary traits   SURVIVAL_RELATEDNESS / BINARY_RELATEDNESS=auto | unrelated
# ============================================================================
# Decisions GW-11 (30 Nov 2026), RL-1 and the auto switch (1 Dec 2026). Once per launch, after step 0 and before
# any survival fit, slurm/submit_unrelated_set.sh (bin/unrelated_set.R) chooses an unrelated set within each
# analysis (each stratum of STRATA_LIST, and POOLED; within SAMPLE_SUBSET, without the heterozygosity outliers
# HET_OUTLIERS leaves out): of each pair whose PC-Relate kinship is above SURVIVAL_KIN_THRESH one goes (ties: the
# lower call rate, then the seeded random pick), no outcome read; and, per analysis, the primary model (auto:
# Cox on the set when at most SURVIVAL_REMOVED_WARN_SHARE leaves it, else coxme on the GRM, everyone). Every
# survival GWAS array waits on it and reads its analysis's decision when it runs. Quantitative traits do not wait
# (they keep the GRM). With SURVIVAL_RELATEDNESS=frailty or spagrm there is no set for the survival traits. The binary
# traits (BINARY_RELATEDNESS=auto | unrelated, decided 2 Dec 2026) read the same sets and their own decision column;
# with grm they keep everyone and do not wait. The two modes passed say which decisions the table carries.
J_UNREL=""
if [[ "${UNREL_SURV_MODE}" != none || "${UNREL_BIN_MODE}" != none ]]; then
    echo ""
    _for=""; [[ "${UNREL_SURV_MODE}" != none ]] && _for="the survival traits (SURVIVAL_RELATEDNESS=${SURVIVAL_RELATEDNESS})"
    [[ "${UNREL_BIN_MODE}" != none ]] && _for="${_for:+${_for} and }the binary traits (BINARY_RELATEDNESS=${BINARY_RELATEDNESS})"
    echo "STEP 1a: Submitting the unrelated set of each analysis for ${_for}, kinship > ${SURVIVAL_KIN_THRESH}, seed ${SURVIVAL_TIE_SEED}..."
    submit "unrelated sets (survival / binary traits)" ${DEPEND_PCAIR:+"$DEPEND_PCAIR"} \
        --output="${LOG_DIR}/unrelated_set_%j.out" --error="${LOG_DIR}/unrelated_set_%j.err" \
        "${SCRIPT_DIR}/submit_unrelated_set.sh" "${UNREL_SURV_MODE}" "${UNREL_BIN_MODE}"
    J_UNREL="$JOB"
fi
_no1a="STEP 1a: no unrelated set"; [[ -n "${J_UNREL}" ]] && _no1a="STEP 1a: the survival traits read no unrelated set"
if [[ "${UNREL_SURV_MODE}" != none ]]; then
    :
elif [[ ${#SURV_TRAITS_RUN[@]} -gt 0 && "${SURVIVAL_RELATEDNESS}" == spagrm ]]; then
    echo ""
    echo "${_no1a} (SURVIVAL_RELATEDNESS=spagrm: the survival traits keep every sample, Cox without a frailty, P_TOTAL by SPAGRM)"
elif [[ ${#SURV_TRAITS_RUN[@]} -gt 0 ]]; then
    echo ""
    echo "${_no1a} (SURVIVAL_RELATEDNESS=frailty: the survival traits keep every sample, coxme on the GRM)"
fi
if [[ ${#BIN_TRAITS_RUN[@]} -gt 0 && "${UNREL_BIN_MODE}" == none ]]; then
    echo "STEP 1a: the binary traits read no unrelated set (BINARY_RELATEDNESS=grm: every sample, the GENESIS logistic mixed model with the GRM)"
fi

# ============================================================================
# STEP 1: Tractor-GENESIS GWAS for every trait x stratum (array over chromosomes)
# ============================================================================
# ALL traits use the same adapter so they are comparable. This study (config/gwas_settings.txt):
#   mrd_level -> quantitative (linear null, the four MRD levels as
#   a trend), efs/os -> survival (per analysis, step 1a's decision: Cox on its unrelated set, no GRM,
#   or coxme on the PC-Relate GRM, everyone; from the end of induction under TIME_ORIGIN=eoi, the study
#   term per COX_STUDY_TERM)
echo ""
echo "STEP 1: Submitting Tractor-GENESIS GWAS jobs..."
declare -A GWAS_JOBS

for trait in "${TRAITS[@]}"; do
    model=$(trait_model "$trait")
    dep="${DEPEND_GWAS_IN}"       # a survival / binary trait whose rule reads step 1a's sets also waits on it
    if [[ -n "${J_UNREL}" && ( ( "${model}" == survival && "${UNREL_SURV_MODE}" != none ) || ( "${model}" == binary && "${UNREL_BIN_MODE}" != none ) ) ]]; then
        if [[ -n "${dep}" ]]; then dep="${dep}:${J_UNREL}"; else dep="--dependency=afterok:${J_UNREL}"; fi
    fi
    for stratum in "${STRATA[@]}"; do
        submit "GWAS ${trait} (${model}) / ${stratum}, 22 chromosomes" ${dep:+"$dep"} \
            --output="${LOG_DIR}/gwas_${trait}_${stratum}_%A_%a.out" \
            --error="${LOG_DIR}/gwas_${trait}_${stratum}_%A_%a.err" \
            "${SCRIPT_DIR}/submit_gwas_array.sh" "${stratum}" "${trait}" "${model}"
        GWAS_JOBS["${trait}.${stratum}"]="$JOB"
    done
done

# ============================================================================
# STEP 2: per trait: strata disjoint and complete, chromosomes combined, strata pooled -> POOLED
# ============================================================================
echo ""
echo "STEP 2: Submitting combine + meta-analysis jobs (one per trait)..."

declare -A COMBINE_JOBS

for trait in "${TRAITS[@]}"; do
    dep=""
    for stratum in "${STRATA[@]}"; do
        j="${GWAS_JOBS["${trait}.${stratum}"]:-}"
        [[ -n "$j" ]] && dep="${dep}:${j}"
    done
    DEPEND_GWAS=""; [[ -n "$dep" ]] && DEPEND_GWAS="--dependency=afterok${dep}"

    # Quoted heredoc (<<'EOF'): the body below reaches sbatch exactly as written, nothing in it
    # is expanded here. Launch-time values reach the job through its environment instead
    # (sbatch --export=ALL): GWAS_REPO, STRATA_LIST, HANDOFF_DIR, and GWAS_TRAIT set on the submit line.
    GWAS_TRAIT="$trait" submit "combine + meta-analysis ${trait}" ${DEPEND_GWAS:+"$DEPEND_GWAS"} \
        --job-name="combine_${trait}" --time=4:00:00 --mem=32G --cpus-per-task=8 \
        --output="${LOG_DIR}/combine_${trait}_%j.out" <<'EOF'
#!/bin/bash
# Check the strata, combine chromosomes per stratum, pool the strata -> POOLED.ivw_descriptive
set -eu    # no pipefail: 'zcat | awk {exit}' below stops zcat early (SIGPIPE) by design
SCRIPT_DIR="${GWAS_REPO}"
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
rr_begin combine "${GWAS_TRAIT} ${STRATA_LIST}"
# QC gate (CP-11): every GWAS task's join checks must be there and must not have failed
qc_gate_or_exit "${QC_REQUIRE_GWAS}" "combine ${GWAS_TRAIT}"
source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r
GWAS_DIR="${GWAS_RESULTS}/gwas/${GWAS_TRAIT}"
STRATA_TSV="${HANDOFF_DIR}/ancestry/strata.tsv"
IFS=',' read -ra STRATA <<< "${STRATA_LIST}"
join() { local IFS=,; echo "$*"; }          # join a b c -> a,b,c

# 1. The strata are disjoint (CP-22): no sample in two results/strata/<S>.samples.txt (step 0
#    writes each stratum's members from the bundle's strata.tsv). awk names the first shared sample.
SAMPLE_FILES=()
for stratum in "${STRATA[@]}"; do
    [[ "${stratum}" == POOLED ]] && continue      # STRATA_LIST=POOLED: the whole cohort, nothing to be disjoint from
    f="${SCRIPT_DIR}/results/strata/${stratum}.samples.txt"
    [[ -s "$f" ]] || { echo "ERROR: ${f} is missing (step 0 writes each stratum's members from ${STRATA_TSV})" >&2; exit 1; }
    SAMPLE_FILES+=("$f")
done
[[ ${#SAMPLE_FILES[@]} -gt 0 ]] && overlap="$(awk 'FNR == 1 {s = FILENAME; sub(/.*\//, "", s); sub(/\.samples\.txt$/, "", s)}
               ($1 in seen) && seen[$1] != s {n++; if (!ex) ex = seen[$1] " and " s " share " $1; next}
               {seen[$1] = s}
               END {if (n) print n " sample(s); e.g. " ex}' "${SAMPLE_FILES[@]}")"
[[ -z "${overlap:-}" ]] || { echo "ERROR: strata not disjoint: ${overlap} (results/strata/<S>.samples.txt)" >&2; exit 1; }
if [[ ${#SAMPLE_FILES[@]} -gt 0 ]]; then echo "Strata disjoint: $(join "${STRATA[@]}") ($(cat "${SAMPLE_FILES[@]}" | wc -l) samples)"
else echo "Stratum POOLED: the whole cohort"; fi

# 2. Each stratum has all 22 chromosomes' results, or was skipped below MIN_STRATUM_N on every
#    chromosome (each task's chr<N>.run_counts.tsv says which). Anything else stops the job,
#    naming the stratum: a missing stratum is never pooled around in silence.
ANALYSED=(); SKIPPED=(); PROBLEMS=()
for stratum in "${STRATA[@]}"; do
    d="${GWAS_DIR}/${stratum}"; n_ok=0; n_skip=0; missing=()
    for c in $(seq 1 22); do
        st="$(awk -F'\t' '$1 == "status" {print $2}' "${d}/chr${c}.run_counts.tsv" 2>/dev/null || true)"
        case "$st" in
            skipped_below_min_stratum_n) n_skip=$((n_skip + 1)) ;;
            ok) if [[ -s "${d}/chr${c}.tractor_genesis.genomic_order.tsv.gz" ]]; then n_ok=$((n_ok + 1)); else missing+=("chr${c}"); fi ;;
            *)  missing+=("chr${c}") ;;
        esac
    done
    if [[ $n_skip -eq 22 ]]; then
        SKIPPED+=("$stratum"); echo "Stratum ${stratum}: skipped on every chromosome (below MIN_STRATUM_N); not pooled"
    elif [[ ${#missing[@]} -gt 0 ]]; then
        PROBLEMS+=("stratum ${stratum}: no results for ${#missing[@]} chromosome(s): ${missing[*]}")
    elif [[ $n_skip -gt 0 ]]; then
        PROBLEMS+=("stratum ${stratum}: skipped below MIN_STRATUM_N on ${n_skip} chromosome(s) but analysed on ${n_ok}")
    else
        ANALYSED+=("$stratum")
    fi
done
if [[ ${#PROBLEMS[@]} -gt 0 ]]; then printf 'ERROR: %s\n' "${PROBLEMS[@]}" >&2; exit 1; fi

# 3. Concatenate chromosomes per analysed stratum (genomic order files -> one sumstats per
#    stratum). A file may start with "## key=value" lines (e.g. "## covariates=..."): they are kept
#    once, and every chromosome must carry the same ones. awk prints the leading "##" lines (meta)
#    or, after them, the column header (hdr) or the data rows (rows).
meta() { zcat "$1" | awk '/^##/ {print; next} {exit}'; }
hdr()  { zcat "$1" | awk '!/^##/ {print; exit}'; }
rows() { zcat "$1" | awk '/^##/ && !h {next} h {print} {h = 1}'; }
for stratum in ${ANALYSED[@]+"${ANALYSED[@]}"}; do
    # chromosomes in genomic order, 1..22 (a chr* glob sorts as text: chr1, chr10, chr11, ..., chr2)
    files=(); for c in $(seq 1 22); do files+=("${GWAS_DIR}/${stratum}/chr${c}.tractor_genesis.genomic_order.tsv.gz"); done
    echo "Combining ${GWAS_TRAIT} / ${stratum}..."
    m0="$(meta "${files[0]}")"
    for f in "${files[@]}"; do
        [[ "$(meta "$f")" == "$m0" ]] || { echo "ERROR: $f has other '##' lines than ${files[0]}:" >&2; meta "$f" >&2; exit 1; }
    done
    { [[ -z "$m0" ]] || printf '%s\n' "$m0"; hdr "${files[0]}"; for f in "${files[@]}"; do rows "$f"; done; } |
        gzip > "${GWAS_DIR}/${stratum}.sumstats.gz"
done

# 3b. QQ plot and genomic-control lambda of each analysed stratum's genome-wide table (30 Nov 2026; on
#     this path they existed only as Nextflow modules): P_JOINT (Tractor's joint test) and P_TOTAL (the
#     total-dose test), plots under qq/, every lambda in lambda_gc.tsv here and in the run record
#     (lambda_gc.d/<trait>.tsv; the finalise job merges them into lambda_gc.tsv and summary.md). The PC
#     count (N_PCS_MODEL) is chosen from these (docs/WORKFLOW.md). A failed plot stops the job.
QQ_DIR="${GWAS_DIR}/qq"; LAMBDA_TSV="${GWAS_DIR}/lambda_gc.tsv"
mkdir -p "${QQ_DIR}"
printf 'trait\tstratum\tp_col\tlambda_gc\tn_p\tplot\n' > "${LAMBDA_TSV}"
for stratum in ${ANALYSED[@]+"${ANALYSED[@]}"}; do
    SS="${GWAS_DIR}/${stratum}.sumstats.gz"; cols="$(hdr "${SS}" | tr '\t' '\n')"
    for pc in P_JOINT P_TOTAL; do
        if ! grep -qxF "${pc}" <<< "${cols}"; then
            echo "QQ ${GWAS_TRAIT} / ${stratum}: no ${pc} column in ${SS} (a table from before CP-19): not plotted"; continue
        fi
        # SURVIVAL_RELATEDNESS=spagrm (2 Dec 2026): the table's '## P_JOINT=not tested' line, its Tractor terms NA
        if [[ "${pc}" == P_JOINT ]] && grep -q '^## *P_JOINT=not tested' <<< "$(meta "${SS}")"; then
            echo "QQ ${GWAS_TRAIT} / ${stratum}: P_JOINT was not tested (SURVIVAL_RELATEDNESS=spagrm: the Tractor terms are NA): not plotted"; continue
        fi
        pre="${QQ_DIR}/${stratum}.${pc}"
        Rscript "${SCRIPT_DIR}/bin/create_qq_plot.R" --sumstats "${SS}" --p-col "${pc}" --output-prefix "${pre}" --title "${GWAS_TRAIT} / ${stratum}"
        [[ -s "${pre}.lambda.tsv" ]] || { echo "ERROR: bin/create_qq_plot.R wrote no ${pre}.lambda.tsv" >&2; exit 1; }
        awk -F'\t' -v OFS='\t' -v t="${GWAS_TRAIT}" -v s="${stratum}" -v p="${pre}.qq.png" 'NR == 2 {print t, s, $1, $2, $3, p}' "${pre}.lambda.tsv" >> "${LAMBDA_TSV}"
    done
done
echo "Lambda GC (${LAMBDA_TSV}):"; column -t -s $'\t' "${LAMBDA_TSV}" 2>/dev/null || cat "${LAMBDA_TSV}"
if [[ -n "${GWAS_RUN_DIR:-}" ]]; then
    mkdir -p "${GWAS_RUN_DIR}/lambda_gc.d"; tail -n +2 "${LAMBDA_TSV}" > "${GWAS_RUN_DIR}/lambda_gc.d/${GWAS_TRAIT}.tsv"
fi

# 3c. The study term of a survival trait (COX_STUDY_TERM, decided 1 Dec 2026), one table each for the trait, every
#     analysed stratum in it: study_groups.tsv (each study group, its events, the group it is in), study_merges.tsv
#     (every merge: the stratum, the study merged, into which, the overlap or gap in years, the events before and
#     after) and study_term_sensitivity.tsv (the lead SNPs under both forms of the term, side by side). The adapter
#     writes the first two on every chromosome, the same (the '## study_groups=' check in 3 above confirms it), so
#     chr1's are taken; the third from every chromosome. A trait without a study term has none of them.
rm -f "${GWAS_DIR}/study_groups.tsv" "${GWAS_DIR}/study_merges.tsv" "${GWAS_DIR}/study_term_sensitivity.tsv"
SG_FILES=(); SM_FILES=(); SS_FILES=(); SS_STRATA=()
for stratum in ${ANALYSED[@]+"${ANALYSED[@]}"}; do
    if [[ -s "${GWAS_DIR}/${stratum}/chr1.study_groups.tsv" ]]; then
        SG_FILES+=("${GWAS_DIR}/${stratum}/chr1.study_groups.tsv"); SM_FILES+=("${GWAS_DIR}/${stratum}/chr1.study_merges.tsv")
    fi
    n_ss=0
    for c in $(seq 1 22); do
        if [[ -s "${GWAS_DIR}/${stratum}/chr${c}.study_term_sensitivity.tsv" ]]; then SS_FILES+=("${GWAS_DIR}/${stratum}/chr${c}.study_term_sensitivity.tsv"); n_ss=$((n_ss + 1)); fi
    done
    if [[ $n_ss -gt 0 ]]; then SS_STRATA+=("$stratum"); fi
done
if [[ ${#SG_FILES[@]} -gt 0 ]]; then
    awk 'FNR == 1 && NR != 1 {next} {print}' "${SG_FILES[@]}" > "${GWAS_DIR}/study_groups.tsv"
    awk 'FNR == 1 && NR != 1 {next} {print}' "${SM_FILES[@]}" > "${GWAS_DIR}/study_merges.tsv"
    echo "Study term (COX_STUDY_TERM=${COX_STUDY_TERM:-$(rr_default COX_STUDY_TERM)}): $(( $(wc -l < "${GWAS_DIR}/study_merges.tsv") - 1 )) merge(s) in ${#SG_FILES[@]} stratum(s): ${GWAS_DIR}/study_merges.tsv; the groups: ${GWAS_DIR}/study_groups.tsv"
fi
if [[ ${#SS_FILES[@]} -gt 0 ]]; then
    { printf '## table=the lead SNPs under both forms of the study term (COX_STUDY_TERM=%s: the main model first), side by side, every analysed stratum\n' "${COX_STUDY_TERM:-$(rr_default COX_STUDY_TERM)}"
      printf '## trait=%s\n## strata=%s\n' "${GWAS_TRAIT}" "$(join "${SS_STRATA[@]}")"
      awk '/^## (selection|columns)=/' "${SS_FILES[0]}"
      printf '## per_stratum=each stratum'"'"'s models, study groups, n and events: the ## lines of <stratum>/chr<N>.study_term_sensitivity.tsv; the groups also in study_groups.tsv\n'
      awk '/^##/ {next} !seen[FILENAME]++ {if (!h++) print; next} {print}' "${SS_FILES[@]}"; } > "${GWAS_DIR}/study_term_sensitivity.tsv"
    echo "Study term sensitivity: $(grep -vc '^##' "${GWAS_DIR}/study_term_sensitivity.tsv" | awk '{print $1 - 1}') lead SNP(s) under both forms: ${GWAS_DIR}/study_term_sensitivity.tsv"
fi

# 4. Pool the analysed strata (the same ancestry background across strata). Descriptive: an IVW
#    fixed-effect summary with Q / I2 (decided 30 Nov 2026; random-effects REML took ~80 h
#    genome-wide in a 4 h job), named so (POOLED.ivw_descriptive), with the
#    strata pooled, the strata skipped and the backgrounds in its "##" lines.
POOLED_OUT="${GWAS_DIR}/POOLED.ivw_descriptive.sumstats.gz"
if [[ ${#ANALYSED[@]} -lt 2 ]]; then
    echo "POOLED not written: ${#ANALYSED[@]} stratum(s) analysed ($(join ${ANALYSED[@]+"${ANALYSED[@]}"})); pooling needs two"
    rm -f "${POOLED_OUT}"
else
    echo "Pooling ${GWAS_TRAIT} across $(join "${ANALYSED[@]}")..."
    Rscript "${SCRIPT_DIR}/bin/meta_analyze_strata.R" \
        --input_dir "${GWAS_DIR}" \
        --strata "$(join "${ANALYSED[@]}")" \
        --strata_skipped "$(join ${SKIPPED[@]+"${SKIPPED[@]}"})" \
        --method fixed \
        --output "${POOLED_OUT}" \
        --threads 8
fi

# 4b. The lead SNPs and the validity floor (decision SP-3, 1 Dec 2026): per analysed stratum and the pooled file, the
#     variants with P_TOTAL (P_JOINT: a stratum's joint test) below LEAD_SNP_P, how many only through an untestable test
#     (TESTABLE_TOTAL / TESTABLE_JOINT 0), left out of every lead-SNP list of a survival or binary trait, and how many
#     stay; lead_snps_floor.tsv here, lead_snps.d/<trait>.tsv in the run record (summary.md)
LEAD_P="${LEAD_SNP_P:-$(rr_default LEAD_SNP_P)}"
FLOOR_TSV="${GWAS_DIR}/lead_snps_floor.tsv"
printf 'trait\tstratum\tmodel\tp_col\tthreshold\tn_below\tn_untestable\tn_listed\n' > "${FLOOR_TSV}"
floor_rows() {   # FILE STRATUM P_COLUMNS
    zcat "$1" | awk -F'\t' -v OFS='\t' -v t="${GWAS_TRAIT}" -v s="$2" -v p="${LEAD_P}" -v pcs="$3" '
        BEGIN { npc = split(pcs, P, ",") }
        /^## model=/ && !h { model = substr($0, 10); next }
        /^##/ && !h { next }
        !h { h = 1; for (i = 1; i <= NF; i++) c[$i] = i; next }
        { for (k = 1; k <= npc; k++) { pc = P[k]; fc = "TESTABLE_" substr(pc, 3); if (!(pc in c)) continue
              v = $c[pc]; if (v == "NA" || v == "" || !(v + 0 < p + 0)) continue
              nb[pc]++; if ((fc in c) && $c[fc] == "0") nu[pc]++ } }
        END { fl = (model == "survival" || model == "binary")
              for (k = 1; k <= npc; k++) { pc = P[k]; if (!(pc in c)) continue
                  print t, s, (model == "" ? "unknown" : model), pc, p, nb[pc] + 0, (fl ? nu[pc] + 0 : "NA"), nb[pc] - (fl ? nu[pc] : 0) } }'
}
for stratum in ${ANALYSED[@]+"${ANALYSED[@]}"}; do floor_rows "${GWAS_DIR}/${stratum}.sumstats.gz" "${stratum}" P_TOTAL,P_JOINT >> "${FLOOR_TSV}"; done
[[ -s "${POOLED_OUT}" ]] && floor_rows "${POOLED_OUT}" POOLED.ivw_descriptive P_TOTAL >> "${FLOOR_TSV}"    # its P_JOINT is Fisher's: no test
echo "Lead SNPs and the validity floor (P < ${LEAD_P}; ${FLOOR_TSV}):"; column -t -s $'\t' "${FLOOR_TSV}" 2>/dev/null || cat "${FLOOR_TSV}"
if [[ -n "${GWAS_RUN_DIR:-}" ]]; then
    mkdir -p "${GWAS_RUN_DIR}/lead_snps.d"; tail -n +2 "${FLOOR_TSV}" > "${GWAS_RUN_DIR}/lead_snps.d/${GWAS_TRAIT}.tsv"
fi

# 5. LEAD_SNP_PRIMARY (the study-cohort sensitivity; a STRATA_LIST=POOLED launch): every variant of the
#    primary run's whole-cohort fit, i.e. every MR-MEGA lead it was given (--all; decided 30 Nov 2026),
#    beside this run's estimate; it holds when the direction is the same and P_TOTAL < 0.05 here. A lead
#    SNP missing here, or untested in either fit, is named and never holds.
if [[ -n "${LEAD_SNP_PRIMARY:-}" ]]; then
    PRIMARY_SS="${SCRIPT_DIR}/results/${LEAD_SNP_PRIMARY}/gwas/${GWAS_TRAIT}/POOLED.sumstats.gz"
    rr_args "${GWAS_TRAIT} ${STRATA_LIST} lead_snp_primary=${LEAD_SNP_PRIMARY}" "${PRIMARY_SS}"
    "${SCRIPT_DIR}/bin/lead_snp_comparison.sh" --primary "${PRIMARY_SS}" --all \
        --comparison "${GWAS_DIR}/POOLED.sumstats.gz" --output "${GWAS_DIR}/lead_snp_comparison.tsv"
fi
EOF
    COMBINE_JOBS[$trait]="$JOB"
done

# ============================================================================
# STEP 2b: MR-MEGA across strata, per trait (after its combine job)    RUN_MRMEGA
# ============================================================================
# slurm/submit_mrmega.sh counts K, the strata with sumstats, and uses min(K-2, MRMEGA_PCS) axes; K=2
# is a fixed-effect meta-analysis (and says so), K<2 excludes the trait (CP-20).
echo ""
if [[ "${RUN_MRMEGA}" == true ]]; then
    echo "STEP 2b: Submitting MR-MEGA jobs (one per trait; K and pc_axes decided in the job)..."
    for trait in "${TRAITS[@]}"; do
        submit "MR-MEGA ${trait}" ${COMBINE_JOBS[$trait]:+--dependency=afterok:"${COMBINE_JOBS[$trait]}"} \
            --output="${LOG_DIR}/mrmega_${trait}_%j.out" --error="${LOG_DIR}/mrmega_${trait}_%j.err" \
            "${SCRIPT_DIR}/submit_mrmega.sh" "${trait}"
    done
else
    echo "STEP 2b: MR-MEGA deferred (RUN_MRMEGA=false)"
fi

# ============================================================================
# STEP 2c: MultiSuSiE fine-mapping across strata, per trait (after its combine job)    RUN_MULTISUSIE
# ============================================================================
# slurm/submit_multisusie.sh plans the trait's windows (the hits of its strata and its pooled meta-analysis), then
# submits one task per window and the merge itself (docs/methods/MULTISUSIE.md). Survival and quantitative traits only:
# a binary trait is not fine-mapped with MultiSuSiE here (the paper's liability-scale conditions are not checked).
echo ""
if [[ "${RUN_MULTISUSIE}" == true ]]; then
    echo "STEP 2c: Submitting MultiSuSiE plan jobs (one per survival / quantitative trait; windows and merge submitted by each)..."
    for trait in "${TRAITS[@]}"; do
        if ! trait_is_survival "${trait}" && ! trait_is_quantitative "${trait}"; then
            echo "  MultiSuSiE ${trait}: not run (binary trait)"
            continue
        fi
        submit "MultiSuSiE ${trait}" ${COMBINE_JOBS[$trait]:+--dependency=afterok:"${COMBINE_JOBS[$trait]}"} \
            --output="${LOG_DIR}/multisusie_${trait}_%j.out" --error="${LOG_DIR}/multisusie_${trait}_%j.err" \
            "${SCRIPT_DIR}/submit_multisusie.sh" "${trait}"
    done
else
    echo "STEP 2c: MultiSuSiE deferred (RUN_MULTISUSIE=false)"
fi

# Single dependency handle for downstream steps (all traits combined). Steps 3, 4 and 6 all
# wait on the combine jobs, so this is set here, outside every RUN_* gate.
COMBINE_JOB=""
for trait in "${TRAITS[@]}"; do
    [[ -n "${COMBINE_JOBS[$trait]:-}" ]] && COMBINE_JOB="${COMBINE_JOB:+${COMBINE_JOB}:}${COMBINE_JOBS[$trait]}"
done
DEPEND_COMBINE=""
[[ -n "${COMBINE_JOB}" ]] && DEPEND_COMBINE="--dependency=afterok:${COMBINE_JOB}"

# ============================================================================
# STEP 3: PRS for each trait (depends on GWAS combine)                RUN_PRS
# ============================================================================
echo ""
declare -A PRS_JOBS
if [[ "${RUN_PRS}" == true ]]; then
echo "STEP 3: Submitting PRS jobs..."

for trait in "${TRAITS[@]}"; do
    submit "PRS ${trait} (6 methods)" ${DEPEND_COMBINE:+"$DEPEND_COMBINE"} \
        --output="${LOG_DIR}/prs_${trait}_%A_%a.out" --error="${LOG_DIR}/prs_${trait}_%A_%a.err" \
        "${SCRIPT_DIR}/submit_prs_array.sh" "${trait}"
    PRS_JOBS[$trait]="$JOB"
done
else
    echo "STEP 3: PRS deferred (RUN_PRS=false)"
fi

# ============================================================================
# STEP 4: Colocalization (parallel with PRS)                          RUN_COLOC
# ============================================================================
echo ""
if [[ "${RUN_COLOC}" == true ]]; then
echo "STEP 4: Submitting colocalization jobs (one 6-task array per trait)..."

# Per trait: each array colocalizes that trait's POOLED meta-analysis (written by its combine job,
# results/gwas/<trait>/POOLED.ivw_descriptive.sumstats.gz) and waits on that combine job only. Quoted heredoc, as
# in step 2; GWAS_TRAIT is set on the submit line.
for trait in "${TRAITS[@]}"; do
GWAS_TRAIT="$trait" submit "colocalization ${trait} (6 QTL types)" \
    ${COMBINE_JOBS[$trait]:+--dependency=afterok:"${COMBINE_JOBS[$trait]}"} \
    --job-name="coloc_${trait}" --array=1-6 --time=24:00:00 --mem=64G --cpus-per-task=16 \
    --output="${LOG_DIR}/coloc_${trait}_%A_%a.out" <<'EOF'
#!/bin/bash
set -euo pipefail
SCRIPT_DIR="${GWAS_REPO}"
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
rr_begin coloc
source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r

# run_colocalization.R quietly skips a method whose R package is missing; refuse instead.
# coloc and susieR come with envs/gwas-r.yml; hyprcoloc is installed by hand (command there).
if ! Rscript "${SCRIPT_DIR}/bin/check_r_libs.R" coloc susieR hyprcoloc; then
    echo "REFUSED: colocalization needs the R packages coloc, susieR and hyprcoloc in the gwas-r env;" \
         "the MISSING line above names what is absent. coloc and susieR come with envs/gwas-r.yml;" \
         "hyprcoloc is installed by hand with the command in envs/gwas-r.yml." >&2
    exit 3
fi

# Map array ID to QTL type
QTL_TYPES=("eqtl" "sqtl" "pqtl" "mqtl" "caqtl" "hqtl")
QTL_TYPE="${QTL_TYPES[$((SLURM_ARRAY_TASK_ID - 1))]}"
GWAS_FILE="${GWAS_RESULTS}/gwas/${GWAS_TRAIT}/POOLED.ivw_descriptive.sumstats.gz"
OUT_DIR="${GWAS_RESULTS}/coloc/${GWAS_TRAIT}"
mkdir -p "${OUT_DIR}"
rr_args "${GWAS_TRAIT} ${QTL_TYPE}" "${GWAS_FILE}"

echo "Running colocalization for ${GWAS_TRAIT} / ${QTL_TYPE}..."

# This task's QTL type only: run_colocalization.R honours --qtl_types since 30 Nov 2026 (before, every
# task tested all six). coloc.susie runs on it; HyPrColoc compares two or more QTL types and needs
# --tier2_threshold, which is not decided, so it does not run here and the log says so; SMR (single SNP,
# no HEIDI; it was called "OPERA" here before 18 Dec 2026) runs on this one type. The OPERA program is not
# run in this step: the GWAS is the POOLED (multi-ancestry) one, and OPERA needs an LD reference of the
# GWAS's own ancestry (--methods opera with --geno; docs/methods/OPERA_QTL.md). Whether STEP 4 should be one
# all-type run per trait instead (as the Nextflow COLOC_RUN is) is an open design question.
Rscript "${SCRIPT_DIR}/bin/run_colocalization.R" \
    --gwas "${GWAS_FILE}" \
    --qtl_dir "${SCRIPT_DIR}/data/qtl" \
    --qtl_types "${QTL_TYPE}" \
    --methods coloc_susie,hyprcoloc,smr \
    --output_prefix "${OUT_DIR}/${QTL_TYPE}" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --verbose
EOF
done
else
    echo "STEP 4: colocalization deferred (RUN_COLOC=false)"
fi

# ============================================================================
# STEP 5: Validation and comparison (depends on PRS)                  RUN_VALIDATION
# ============================================================================
echo ""
if [[ "${RUN_VALIDATION}" == true ]]; then
echo "STEP 5: Submitting validation job..."

# Build PRS dependency
PRS_DEP=""
for trait in "${TRAITS[@]}"; do
    if [[ -n "${PRS_JOBS[$trait]:-}" ]]; then
        PRS_DEP="${PRS_DEP}:${PRS_JOBS[$trait]}"
    fi
done

if [[ -n "$PRS_DEP" ]]; then
    DEPEND_VAL="--dependency=afterok${PRS_DEP}"
else
    DEPEND_VAL=""
fi

# Quoted heredoc, as in step 2; the traits come from TRAITS_LIST in the job's environment.
submit "PRS validation" ${DEPEND_VAL:+"$DEPEND_VAL"} \
    --job-name=validation --time=4:00:00 --mem=32G --cpus-per-task=8 \
    --output="${LOG_DIR}/validation_%j.out" <<'EOF'
#!/bin/bash
set -eu
SCRIPT_DIR="${GWAS_REPO}"
source "${SCRIPT_DIR}/bin/slurm_utils.sh"
rr_begin validation "${TRAITS_LIST}"
source "${SCRIPT_DIR}/bin/activate_env.sh" gwas-r

echo "Comparing PRS methods across strata..."

# Combine all validation results: one header, then every method's rows. A trait with no table, or an
# empty one, stops the job naming it (30 Nov 2026: an unmatched glob reached cat as a literal and,
# without pipefail, the job still exited 0 with an empty combined file)
IFS=',' read -ra TRAITS <<< "${TRAITS_LIST}"
shopt -s nullglob
for trait in "${TRAITS[@]}"; do
    VAL=("${GWAS_RESULTS}/prs/${trait}"/*.validation.tsv)
    [[ ${#VAL[@]} -gt 0 ]] || { echo "ERROR: no ${GWAS_RESULTS}/prs/${trait}/*.validation.tsv (the PRS jobs write them)" >&2; exit 1; }
    for f in "${VAL[@]}"; do [[ -s "$f" ]] || { echo "ERROR: ${f} is empty" >&2; exit 1; }; done
    OUT="${GWAS_RESULTS}/prs/${trait}_all_validation.tsv"
    awk 'FNR == 1 && NR != 1 {next} {print}' "${VAL[@]}" > "${OUT}"
    echo "PRS validation ${trait}: ${#VAL[@]} table(s) -> ${OUT} ($(( $(wc -l < "${OUT}") - 1 )) rows)"
done
shopt -u nullglob

# The summary report across methods and strata is not implemented: nothing more is written here
echo "NOTE: the PRS summary report is not implemented: no report is written; the combined tables are" \
     "${GWAS_RESULTS}/prs/<trait>_all_validation.tsv"
EOF
else
    echo "STEP 5: validation deferred (RUN_VALIDATION=false)"
fi

# ============================================================================
# STEP 6: GxG interaction tests on GWAS hits (END OF PIPELINE)
# ============================================================================
# Needs only the combined GWAS sumstats (not PRS/coloc), so it runs in
# parallel with steps 3-5. One array task per stratum, per trait.    RUN_GXG
echo ""
declare -A GXG_JOBS
if [[ "${RUN_GXG}" == true ]]; then
echo "STEP 6: Submitting GxG interaction jobs..."

for trait in "${TRAITS[@]}"; do
    model=$(trait_model "$trait")
    # one task per stratum plus POOLED (task 0): --array on the command line overrides the script's
    submit "GxG ${trait} (${model}; POOLED + ${#STRATA[@]} strata)" ${DEPEND_COMBINE:+"$DEPEND_COMBINE"} \
        --array="0-${#STRATA[@]}" --output="${LOG_DIR}/gxg_${trait}_%A_%a.out" --error="${LOG_DIR}/gxg_${trait}_%A_%a.err" \
        "${SCRIPT_DIR}/submit_gxg_array.sh" "${trait}" "${model}"
    GXG_JOBS[$trait]="$JOB"
done
else
    echo "STEP 6: GxG deferred (RUN_GXG=false)"
fi

# ============================================================================
# Run record finalise: once every job above has ended, however it ended (afterany), pull
# State, MaxRSS and Elapsed from sacct into trace.tsv and write summary.md
# ============================================================================
echo ""
echo "Submitting the run record finalise job..."
DEPEND_ALL="$(IFS=:; echo "${ALL_JOBS[*]}")"
# NOTE_JOB=0: the finalise job is not one of the jobs it reports on, so it stays out of jobs.tsv
NOTE_JOB=0 submit "run record finalise" ${DEPEND_ALL:+--dependency=afterany:"${DEPEND_ALL}"} \
    --output="${LOG_DIR}/run_record_finalize_%j.out" \
    "${REPO}/bin/run_record_finalize.sh" "${GWAS_RUN_DIR}"
[[ $DRY_RUN == 1 ]] || printf 'finalise_job\t%s\n' "${JOB}" >> "${GWAS_RUN_DIR}/run_info.tsv"

# ============================================================================
# Summary
# ============================================================================
echo ""
echo "=============================================="
echo "Pipeline Submitted"
echo "=============================================="
echo "GWAS jobs: ${#TRAITS[@]} traits × ${#STRATA[@]} strata × 22 chromosomes"
if [[ -n "${J_UNREL}" ]]; then echo "Unrelated sets (survival traits): 1 job, before the ${#SURV_TRAITS_RUN[@]} survival trait(s)"; fi
[[ "${RUN_PRS}" == true ]]   && echo "PRS jobs: ${#TRAITS[@]} traits × 6 methods"
[[ "${RUN_COLOC}" == true ]] && echo "Colocalization: ${#TRAITS[@]} traits × ${#QTL_TYPES[@]} QTL types × 3 methods"
[[ "${RUN_GXG}" == true ]]   && echo "GxG interaction: ${#TRAITS[@]} traits × (POOLED + ${#STRATA[@]} strata) (+ ancestry heterogeneity)"
[[ "${RUN_MULTISUSIE}" == true ]] && echo "MultiSuSiE: one plan job per survival / quantitative trait (+ its window array and merge, submitted by it)"
if [[ ${#DEFERRED[@]} -gt 0 ]]; then echo "deferred: ${DEFERRED[*]} (RUN_*=false)"; fi
echo "Logs: ${LOG_DIR}"
echo "Run record: ${GWAS_RUN_DIR} (trace.tsv and summary.md once the finalise job has run)"
echo ""
echo "Monitor with: squeue -u \$USER"
echo "Cancel all: scancel -u \$USER"
echo "=============================================="
