#!/usr/bin/env Rscript

# ============================================================================
# TractorGENESIS: Local Ancestry-Aware Mixed Model Association Testing
# ============================================================================
# Production-ready adapter integrating Tractor's local ancestry decomposition
# with GENESIS mixed model framework.
#
# SUPPORTS:
#   - 2-way admixture (e.g., AAC: AFR-EUR)
#   - 3-way admixture (e.g., Latino: EUR-AFR-AMR)
#   - N-way admixture (any number of ancestral populations)
#   - Any ancestry backgrounds (user-specified)
#
# STATISTICAL MODEL (Atkinson et al., 2021):
#   For k ancestral populations:
#   g(E[Y]) = b0 + sum_{j=1}^{k-1} b_LA_j * LA_j
#                + sum_{j=1}^{k} b_dose_j * Dose_j + covariates
#
#   Where:
#     LA_j    = Local ancestry count for ancestry j (0, 1, or 2 haplotypes)
#     Dose_j  = Allele dosage on ancestry j haplotypes (0 to LA_j)
#
# OUTPUT INTERPRETATION:
#   - P_JOINT: Tests if SNP has ANY effect (across all ancestries)
#   - BETA_{anc}: Effect size of allele on {anc} ancestry background
#   - P_{anc}: P-value for ancestry-specific effect
#   - P_HET: Tests if effects DIFFER across ancestries (heterogeneity)
#   - I2: Heterogeneity measure (0-100%, higher = more different)
#
# INPUTS:
#   From Tractor ExtractTracts:
#     - {prefix}.hapcount.{anc}.txt.gz: Haplotype counts per ancestry
#     - {prefix}.dosage.{anc}.txt.gz: Ancestry-deconvoluted allele dosages
#   (--msp / --gds, RFMix input, is not implemented: the run stops if it is given)
#
# ============================================================================

suppressPackageStartupMessages({
    library(survival)
    library(data.table)
    library(optparse)
    library(Matrix)
})
# GENESIS (fitNullModel, with GWASTools' ScanAnnotationDataFrame) is loaded below only for the
# binary / quantitative null model; the survival path needs survival (+ coxme with a GRM).

# ============================================================================
# Command-line Arguments
# ============================================================================
option_list <- list(
    # Input files
    make_option(c("--tractor_prefix"), type = "character", default = NULL,
                help = "Prefix for Tractor output files (expects .hapcount.{anc}.txt.gz and .dosage.{anc}.txt.gz)"),
    make_option(c("--msp"), type = "character", default = NULL,
                help = "RFMix MSP file (alternative to Tractor files)"),
    make_option(c("--gds"), type = "character", default = NULL,
                help = "GDS file with genotypes (required with --msp)"),
    make_option(c("-p", "--phenotype"), type = "character", default = NULL,
                help = "Phenotype file (TSV with header, must include sample_id column)"),
    make_option(c("-k", "--kinship"), type = "character", default = NULL,
                help = "Kinship matrix (RDS file, for relatedness adjustment)"),

    # Trait specification
    make_option(c("-t", "--trait"), type = "character", default = NULL,
                help = "Trait column name in phenotype file"),
    make_option(c("-m", "--model"), type = "character", default = "binary",
                help = "Model type: 'binary', 'quantitative', 'survival' [default: binary]"),
    make_option(c("--time_col"), type = "character", default = "time",
                help = "Time column for survival analysis [default: time]"),
    make_option(c("--event_col"), type = "character", default = "event",
                help = "Event column for survival (1=event, 0=censored) [default: event]"),
    make_option(c("--time_origin"), type = "character", default = "diagnosis",
                help = paste("Survival time origin. diagnosis: the times as given. eoi: the end of induction (a landmark):",
                             "time - --eoi_col, and a child whose event or censoring is at or before that day, or who has",
                             "no value for it, is left out and counted (bin/landmark.R) [default: diagnosis]")),
    make_option(c("--eoi_col"), type = "character", default = "eoi_day",
                help = "Column with each child's end-of-induction day, in the time column's unit, from diagnosis [default: eoi_day]"),
    make_option(c("--cox_strata"), type = "character", default = NULL,
                help = paste("Survival only: a phenotype column whose levels each get their own Cox baseline hazard",
                             "(e.g. mrd_level); one genotype effect across levels. Missing values are dropped as for a covariate")),

    # The survival traits' study term (decided 1 Dec 2026; COX_STUDY_TERM on the SLURM path; bin/study_term.R).
    # Not the ancestry strata (--stratum): it works inside this one analysis.
    make_option(c("--study_term"), type = "character", default = "none",
                help = paste("Survival only. strata: the main model, Cox stratified on the study group (--study_col): one SNP effect,",
                             "each study group its own baseline hazard; covariate: the study group as a factor covariate (reference the",
                             "largest group), which assumes the hazard ratio between two studies is the same at every follow-up time; the",
                             "form not chosen is fitted for the lead SNPs as the sensitivity analysis (<output_prefix>.study_term_sensitivity.tsv);",
                             "none: no study term. One study group among the analysed samples: a no-op, said so [default: none]")),
    make_option(c("--study_col"), type = "character", default = "study_group",
                help = "With --study_term: the phenotype column naming each sample's study group (STUDY_GROUP_COL) [default: study_group]"),
    make_option(c("--min_events_per_study"), type = "integer", default = 10,
                help = paste("With --study_term: a study group with fewer events among the analysed samples is merged with a neighbouring",
                             "study period (--study_periods), repeatedly, before any fit (MIN_EVENTS_PER_STUDY) [default: 10]")),
    make_option(c("--study_merge_overlap"), type = "character", default = "share",
                help = paste("With --study_term: which study period a small study group is merged into: share = the one whose",
                             "enrolment period overlaps its own the most as a share of the two periods' combined span (the closest era);",
                             "years = the most years of overlap (a long-running cohort then takes every small study); no overlap: the",
                             "nearest in time, either way (STUDY_MERGE_OVERLAP) [default: share]")),
    make_option(c("--study_periods"), type = "character", default = NULL,
                help = paste("With --study_term: the enrolment periods, a tab-separated table study_group / enrol_start / enrol_end (years",
                             "or ISO dates; STUDY_PERIODS), read only when a merge is needed; a merge without it, or without a row for a",
                             "study group, stops the task, naming what is missing")),
    make_option(c("--study_sensitivity_p"), type = "double", default = 5e-8,
                help = paste("With --study_term: the lead SNPs refitted with the other form of the study term: P_TOTAL (or P_JOINT) below",
                             "this in the main model (LEAD_SNP_P); with --variant_include, every listed variant [default: 5e-8]")),

    # Ancestry specification (FLEXIBLE - any populations)
    make_option(c("-a", "--ancestries"), type = "character", default = NULL,
                help = "Comma-separated ancestral populations in order matching Tractor/RFMix coding (e.g., 'EUR,AFR' or 'EUR,AFR,AMR')"),
    make_option(c("--ref_ancestry"), type = "character", default = NULL,
                help = "Reference ancestry for LA terms (excluded to avoid collinearity). Default: first ancestry"),

    # Covariates
    make_option(c("-c", "--covariates"), type = "character", default = NULL,
                help = "Comma-separated covariate column names; each must be a numeric phenotype column, or declared with --factor_covariates (checked before anything is read or fitted). The list used is written as '## covariates=' above every results table"),
    make_option(c("--factor_covariates"), type = "character", default = NULL,
                help = paste("column:reference[,column:reference...]: categorical covariates (e.g. cyto_risk:favorable; column:@largest = the level with the most analysed samples).",
                             "Each is in the model (added to --covariates when not named there) as one 0/1 indicator per",
                             "level other than the reference, among the analysed samples; the expansion is written as",
                             "'## factor_covariates=' above every results table and recorded, with the count per level, as the",
                             "sample-accounting step factor_covariates")),
    make_option(c("--global_ancestry_prefix"), type = "character", default = NULL,
                help = "Prefix for global ancestry columns (e.g., 'prop_' expects prop_EUR, prop_AFR, etc.)"),

    # Output
    make_option(c("-o", "--output_prefix"), type = "character", default = "tractor_genesis",
                help = "Output file prefix [default: tractor_genesis]"),

    # Variant filters
    make_option(c("--mac_min"), type = "integer", default = 10,
                help = paste("Minimum MINOR allele count: a variant is tested only if its stratum-wide minor allele count",
                             "(min(ALT, 2n - ALT)) reaches it, and an ancestry's dose term only if that background's does",
                             "(min(ALT_a, haplotypes_a - ALT_a)) [default: 10]")),

    # Association model and the small-sample corrections (30 Nov 2026; docs/methods/SPA_CORRECTION.md)
    make_option(c("--assoc_model"), type = "character", default = "tractor",
                help = paste("tractor: local-ancestry terms + one dose per ancestry (P_JOINT, P_<anc>, P_HET) and the total-dose test;",
                             "standard: the total dose + covariates only, no local-ancestry term (the ancestry-stratified GWAS:",
                             "BETA_TOTAL, SE_TOTAL, P_TOTAL). Any trait type [default: tractor]")),
    make_option(c("--spa_method"), type = "character", default = "retrospective",
                help = paste("Saddlepoint correction of the 1-df tests (P_TOTAL, P_<anc>) of a SURVIVAL trait: retrospective",
                             "(SPAmix-local: genotypes Binomial given local ancestry, residuals fixed), empirical (SPACox:",
                             "residuals i.i.d. from their empirical distribution), none. A binary trait uses fastSPA",
                             "(Bernoulli) unless none; a quantitative trait none [default: retrospective]")),
    make_option(c("--spa_cutoff"), type = "double", default = 2,
                help = "|z| from which the saddlepoint replaces the normal approximation [default: 2, as SPACox / SPAmix]"),
    make_option(c("--joint_refit_p"), type = "double", default = 1e-4,
                help = paste("P_JOINT (two or more dose terms) below which the score test is replaced by a likelihood-ratio refit",
                             "(coxph / glm, or Firth); 0 = no refit [default: 1e-4]")),
    make_option(c("--refit_screen_p"), type = "double", default = 1e-4,
                help = paste("The layered rule (10 Dec 2026): a variant whose smallest calibrated p (P_TOTAL, P_<anc>, P_JOINT_ACAT)",
                             "is below this is refitted exactly (coxph, coxme on the frailty route, glm or lm; Firth as --firth_events_min)",
                             "and its exact estimates written in BETA_<anc>_EXACT, SE_<anc>_EXACT, P_<anc>_EXACT, BETA_TOTAL_EXACT, ...,",
                             "P_JOINT_LRT_EXACT, P_HET_EXACT, P_PH_* (survival), REFIT_METHOD; 0 = off [default: 1e-4]")),
    make_option(c("--firth_events_min"), type = "integer", default = 10,
                help = paste("The refit is Firth-penalized when a tested background has fewer events (survival) or cases",
                             "(binary) than this among its minor-allele carriers, or the ML fit fails [default: 10]")),
    make_option(c("--valid_mac_min"), type = "integer", default = 20,
                help = paste("Validity floor: TESTABLE_<test> = 1 only with a minor allele count of at least this (null simulations,",
                             "tests/sim/: the survival saddlepoint holds to P 1e-5 from MAC 20, the binary one from MAC 10) [default: 20]")),
    make_option(c("--valid_events_min"), type = "integer", default = 1,
                help = paste("Validity floor (survival / binary): and at least this many EXPECTED events / cases among the",
                             "minor-allele carriers (carriers x events / N; below about 0.5 both saddlepoints are anti-conservative). The flags",
                             "never change a p-value [default: 1]")),

    # Runtime
    make_option(c("--read_mode"), type = "character", default = "stream",
                help = paste("stream: read the Tractor files --chunk_size variants at a time, in lockstep (memory",
                             "~ chunk x samples); full: read them whole first (the comparator) [default: stream]")),
    make_option(c("--chunk_size"), type = "integer", default = 1000,
                help = "Variants per chunk; the chunks are tested in parallel [default: 1000]"),
    make_option(c("--threads"), type = "integer", default = 1,
                help = "Chunks tested at once (forked workers; SLURM_CPUS_PER_TASK when set) [default: 1]"),
    make_option(c("--null_model_rds"), type = "character", default = NULL,
                help = paste("Null-model cache shared by a stratum x trait's chromosome tasks: loaded when it was fitted",
                             "on the same samples, outcome, covariates and GRM ('null loaded'), else fitted and saved there")),
    make_option(c("--allow_unrelated_cox"), action = "store_true", default = FALSE,
                help = "With --kinship but no coxme installed, fit the Cox null without the GRM instead of stopping (not with --survival_relatedness)"),

    # Relatives in a survival trait (decision GW-11, 30 Nov 2026; RL-1 and auto, 1 Dec 2026; SURVIVAL_RELATEDNESS on the SLURM path)
    make_option(c("--survival_relatedness"), type = "character", default = NULL,
                help = paste("Survival only. unrelated: a Cox model (coxph) on the samples of --unrelated_keep (this analysis's",
                             "unrelated set, chosen before any fit without the phenotypes: bin/unrelated_set.R), no GRM (--kinship",
                             "refused), so the saddlepoint and the joint-test refit apply; frailty: a Cox mixed model (coxme) with a",
                             "frailty on the --kinship GRM, every sample; auto: the one --relatedness_decision names for this analysis",
                             "(step 1a: unrelated when at most SURVIVAL_REMOVED_WARN_SHARE of its candidates left the set, else frailty),",
                             "so it needs --unrelated_kinship and --kinship (the GRM) both. coxme routes stop if coxme is not installed",
                             "(no fallback); spagrm (2 Dec 2026): Cox (coxph) on every sample, relatives kept, no frailty, and P_TOTAL",
                             "by SPAGRM (R package GRAB; it stops if GRAB is not installed): the genotypes of relatives treated as",
                             "dependent through the sparse GRM of --kinship and the pairwise IBD probabilities (--spagrm_plink or",
                             "--spagrm_ibd); the Tractor terms (P_<anc>, P_JOINT, P_HET) are not tested (NA: SPAGRM tests one",
                             "genotype per variant). Not given: as before (the GRM, coxme, when --kinship is given). Written as '## relatedness='")),
    # Relatives in a binary trait (decided 2 Dec 2026 by the owner, parallel to the survival rule; BINARY_RELATEDNESS)
    make_option(c("--binary_relatedness"), type = "character", default = NULL,
                help = paste("Binary only. unrelated: logistic regression (the GENESIS null without the GRM) on the samples of",
                             "--unrelated_keep (step 1a's unrelated set of this analysis; --kinship refused), so the fastSPA",
                             "saddlepoint and the joint-test refit apply; grm: the GENESIS logistic mixed model with the --kinship",
                             "GRM, every sample (P_JOINT the score test, uncorrected: no refit with a GRM, said in every table);",
                             "auto: the one --relatedness_decision's binary_primary names for this analysis (unrelated when at most",
                             "SURVIVAL_REMOVED_WARN_SHARE of its candidates left the set, else grm), so it needs --unrelated_kinship",
                             "and --kinship both. Not given: as before (the GRM when --kinship is given). Written as '## relatedness='")),
    make_option(c("--relatedness_decision"), type = "character", default = NULL,
                help = paste("Step 1a's decision table (<results>/relatedness/unrelated.counts.tsv): each analysis's candidates, share",
                             "removed, primary model and why; required by --survival_relatedness auto, read by unrelated for the share")),
    make_option(c("--relatedness_analysis"), type = "character", default = NULL,
                help = "The analysis's row in --relatedness_decision [default: --stratum]"),
    make_option(c("--unrelated_keep"), type = "character", default = NULL,
                help = paste("With --survival_relatedness unrelated / auto: this analysis's unrelated set, one sample ID per line",
                             "(<results>/relatedness/unrelated.<analysis>.kept.txt; default with --relatedness_decision: the table's",
                             "kept_file); missing or empty: adapter_relatedness FAIL, stop")),
    make_option(c("--unrelated_kinship"), type = "character", default = NULL,
                help = paste("With --survival_relatedness unrelated: the kinship matrix (scaleKin = 1; results/pcair/cohort.pcrelate.kinship.rds)",
                             "the analysed samples are re-checked against: a pair above --unrelated_kin_thresh is a FAIL and stops the task")),
    make_option(c("--unrelated_kin_thresh"), type = "double", default = 0.0884,
                help = "With --survival_relatedness unrelated / auto: a pair above this kinship is related [default: 0.0884, 2nd degree or closer]"),
    # SPAGRM (SURVIVAL_RELATEDNESS=spagrm, 2 Dec 2026; bin/spagrm.R, docs/methods/SPA_CORRECTION.md section 10)
    make_option(c("--spagrm_plink"), type = "character", default = NULL,
                help = paste("With --survival_relatedness spagrm: PLINK hard calls (prefix of .bed/.bim/.fam; the bundle's",
                             "genotypes/cohort.hardcall.maf01) from which GRAB::getPairwiseIBD estimates the pairwise IBD",
                             "probabilities of the related pairs (at most 50,000 autosomal markers, MAF > 0.01); read only when",
                             "the analysed samples include a pair above --spagrm_grm_cutoff")),
    make_option(c("--spagrm_ibd"), type = "character", default = NULL,
                help = "With --survival_relatedness spagrm: a pairwise IBD table (ID1 ID2 pa pb pc, GRAB::getPairwiseIBD's layout) instead of --spagrm_plink"),
    make_option(c("--spagrm_grm_cutoff"), type = "double", default = 0.05,
                help = paste("With --survival_relatedness spagrm: a pair whose GRM value (2 x kinship) is above this is related in",
                             "SPAGRM's sparse GRM (the rest are treated as unrelated) [default: 0.05, GRAB's getSparseGRM default:",
                             "kinship 0.025, about 4th degree]")),

    # Heterozygosity outliers (QC-3, decided 1 Dec 2026; HET_OUTLIERS on the SLURM path)
    make_option(c("--het_flags"), type = "character", default = NULL,
                help = "The bundle's qc/heterozygosity_flags.tsv (IID ... flag: outlier_high_F, outlier_low_F, review, none)"),
    make_option(c("--het_exclude"), type = "character", default = "none",
                help = paste("outliers: the outlier_high_F / outlier_low_F samples (robust |z| > 4) are left out and counted, the review",
                             "group (3 < |z| <= 4) stays (HET_OUTLIERS=exclude); none: everyone (HET_OUTLIERS=keep; with --het_flags the",
                             "outliers kept are counted). Written as '## heterozygosity=' [default: none]")),
    # The owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026; bin/qc_assert.R, read_sample_exclusions)
    make_option(c("--sample_exclusions"), type = "character", default = NULL,
                help = paste("A list of samples to leave out, one ID per line, a reason after it (EXCLUDE_SAMPLES; on the SLURM path the",
                             "launch's copy in the run record): every listed sample among the joined ones leaves every trait, counted.",
                             "Written as '## sample_exclusion=' [default: none]")),
    make_option(c("-v", "--verbose"), action = "store_true", default = FALSE,
                help = "Verbose output"),

    # SLURM array job support
    make_option(c("--slurm_array_task_id"), type = "integer", default = NULL,
                help = "SLURM_ARRAY_TASK_ID (auto-detected if not set)"),
    make_option(c("--slurm_array_task_count"), type = "integer", default = NULL,
                help = "Total array tasks (for chunking)"),
    make_option(c("--chromosome"), type = "character", default = NULL,
                help = "Chromosome to analyze (for array parallelization)"),

    # Ancestry stratification
    make_option(c("--stratum"), type = "character", default = NULL,
                help = paste("Stratum these Tractor files belong to (EUR, AAC, LAT1, LAT2, OTHER, POOLED, ...).",
                             "Every sample in them must be in this stratum per --strata_file (or a 'stratum'",
                             "column of the phenotype file); the outputs carry it in a STRATUM column")),
    make_option(c("--strata_file"), type = "character", default = NULL,
                help = "sample_id<TAB>stratum table to check --stratum against (the handoff's ancestry/strata.tsv)"),
    make_option(c("--sample_include"), type = "character", default = NULL,
                help = paste("File of sample IDs (one per line; results/strata/<S>.samples.txt) the analysis is",
                             "restricted to, intersected with the phenotype and Tractor samples")),
    make_option(c("--sample_subset"), type = "character", default = NULL,
                help = paste("column=value[,value...]: analyse only the samples whose phenotype column has one of",
                             "these values (e.g. study_group=REDIAL for a REDIAL-only GWAS); counted in sample accounting")),
    make_option(c("--variant_include"), type = "character", default = NULL,
                help = paste("File of variant IDs, one per line (the Tractor ID chr:pos:ref:alt; e.g. the MR-MEGA lead",
                             "SNPs bin/mrmega_lead_snps.sh writes): only these are tested. A chromosome with none of them",
                             "writes header-only tables. Written as '## variant_include=' above every results table")),
    make_option(c("--min_stratum_n"), type = "integer", default = 50,
                help = paste("Fewer analysable samples than this: the stratum is skipped (exit 0, no results,",
                             "status skipped_below_min_stratum_n in <output_prefix>.run_counts.tsv) [default: 50]")),
    make_option(c("--ancestry_index_map"), type = "character", default = NULL,
                help = paste("anc_index<TAB>label table (the handoff's local_ancestry/flare_index_map.tsv), needed only",
                             "when the Tractor files are numbered (anc0, 0, ...) instead of named by ancestry")),
    make_option(c("--ancestry_config"), type = "character", default = NULL,
                help = "Path to ancestry_config.R for cohort-specific settings")
)

opt <- parse_args(OptionParser(
    option_list = option_list,
    prog = "tractor_genesis_adapter.R",
    description = "TractorGENESIS: Local ancestry-aware mixed model GWAS"
))

# ============================================================================
# Validation
# ============================================================================
if (is.null(opt$phenotype) || is.null(opt$trait) || is.null(opt$ancestries)) {
    stop("Required: --phenotype, --trait, --ancestries")
}

if (is.null(opt$tractor_prefix) && is.null(opt$msp)) {
    stop("Required: --tractor_prefix OR (--msp and --gds)")
}

if (!opt$read_mode %in% c("stream", "full")) stop("--read_mode must be stream or full")
if (!opt$model %in% c("binary", "quantitative", "survival")) stop("--model must be binary, quantitative or survival (got '", opt$model, "')")
if (!opt$time_origin %in% c("diagnosis", "eoi")) stop("--time_origin must be diagnosis or eoi (got '", opt$time_origin, "')")
if (!is.null(opt$cox_strata) && opt$model != "survival") stop("--cox_strata applies to --model survival only")
# The study term (decided 1 Dec 2026): survival traits only; binary and quantitative traits are unchanged
if (!opt$study_term %in% c("none", "strata", "covariate")) stop("--study_term must be strata, covariate or none (got '", opt$study_term, "')")
if (opt$study_term != "none" && opt$model != "survival") stop("--study_term applies to --model survival only (binary and quantitative traits have no study term)")
if (is.na(opt$min_events_per_study) || opt$min_events_per_study < 1) stop("--min_events_per_study must be a whole number >= 1")
if (!opt$study_merge_overlap %in% c("share", "years")) stop("--study_merge_overlap must be share or years (got '", opt$study_merge_overlap, "')")
if (!is.finite(opt$study_sensitivity_p) || opt$study_sensitivity_p <= 0 || opt$study_sensitivity_p > 1) stop("--study_sensitivity_p must be in (0, 1]")
if (opt$study_term != "none" && identical(opt$cox_strata, opt$study_col))
    stop("--cox_strata ", opt$cox_strata, " is the study column: --study_term ", opt$study_term, " already puts the study group in the model; drop --cox_strata (COX_STRATA)")
if (!opt$assoc_model %in% c("tractor", "standard")) stop("--assoc_model must be tractor or standard (got '", opt$assoc_model, "')")
if (!opt$spa_method %in% c("retrospective", "empirical", "none")) stop("--spa_method must be retrospective, empirical or none (got '", opt$spa_method, "')")
if (!is.finite(opt$spa_cutoff) || opt$spa_cutoff < 0) stop("--spa_cutoff must be a number >= 0")
if (!is.finite(opt$joint_refit_p) || opt$joint_refit_p < 0 || opt$joint_refit_p > 1) stop("--joint_refit_p must be in [0, 1]")
if (!is.finite(opt$refit_screen_p) || opt$refit_screen_p < 0 || opt$refit_screen_p > 1) stop("--refit_screen_p must be in [0, 1] (REFIT_SCREEN_P; 0 = off)")
for (o in c("firth_events_min", "valid_mac_min", "valid_events_min")) if (is.na(opt[[o]]) || opt[[o]] < 0) stop("--", o, " must be a whole number >= 0")
if (!is.null(opt$msp) || !is.null(opt$gds)) {
    stop("--msp / --gds (RFMix input) is not implemented: pass the Tractor files with --tractor_prefix")
}
# Relatives in a survival trait (decision GW-11): unrelated = a Cox model on the unrelated set, no GRM;
# frailty = coxme on the GRM, every sample; auto = the one step 1a decided for this analysis (resolved below, once
# the shared helpers are loaded). Each refuses what would blur which one ran.
if (!opt$het_exclude %in% c("outliers", "none")) stop("--het_exclude must be outliers or none (got '", opt$het_exclude, "')")
if (opt$het_exclude == "outliers" && is.null(opt$het_flags)) stop("--het_exclude outliers needs --het_flags (the bundle's qc/heterozygosity_flags.tsv)")
# as given (auto is resolved to unrelated or frailty / grm below); %||% is defined further down (base R has it from 4.4 only)
relatedness_given <- if (!is.null(opt$survival_relatedness)) opt$survival_relatedness else opt$binary_relatedness
if (!is.null(opt$survival_relatedness)) {
    if (!opt$survival_relatedness %in% c("unrelated", "frailty", "auto", "spagrm")) stop("--survival_relatedness must be auto, unrelated, frailty or spagrm (got '", opt$survival_relatedness, "')")
    if (opt$model != "survival") stop("--survival_relatedness applies to --model survival only (binary and quantitative traits keep the GRM in the GENESIS null)")
    if (isTRUE(opt$allow_unrelated_cox)) stop("--allow_unrelated_cox with --survival_relatedness: unrelated fits no GRM anyway, and frailty never falls back to a Cox model without it (spagrm fits none in the null: SPAGRM takes the relatedness)")
    if (opt$survival_relatedness == "auto") {
        if (is.null(opt$relatedness_decision)) stop("--survival_relatedness auto needs --relatedness_decision (step 1a's unrelated.counts.tsv: the model of each analysis)")
        if (is.null(opt$unrelated_kinship)) stop("--survival_relatedness auto needs --unrelated_kinship (to re-check the unrelated set, should step 1a have chosen it)")
        if (is.null(opt$kinship)) stop("--survival_relatedness auto needs --kinship, the GRM (should step 1a have chosen the frailty model): the task gets both inputs")
        if (!is.finite(opt$unrelated_kin_thresh) || opt$unrelated_kin_thresh <= 0) stop("--unrelated_kin_thresh must be a number > 0")
    } else if (opt$survival_relatedness == "unrelated") {
        if (!is.null(opt$kinship)) stop("--survival_relatedness unrelated fits no GRM: drop --kinship (the frailty sensitivity analysis is --survival_relatedness frailty)")
        if ((is.null(opt$unrelated_keep) && is.null(opt$relatedness_decision)) || is.null(opt$unrelated_kinship))
            stop("--survival_relatedness unrelated needs --unrelated_keep (the unrelated set; or --relatedness_decision naming it) and --unrelated_kinship (to re-check it)")
        if (!is.finite(opt$unrelated_kin_thresh) || opt$unrelated_kin_thresh <= 0) stop("--unrelated_kin_thresh must be a number > 0")
    } else if (opt$survival_relatedness == "spagrm") {
        # SPAGRM (2 Dec 2026): everyone, no unrelated set and no step 1a; the GRM gives its sparse GRM, the pairwise IBD
        # comes from the PLINK hard calls (or a table)
        if (is.null(opt$kinship)) stop("--survival_relatedness spagrm needs --kinship (the GRM: SPAGRM's sparse GRM is taken from it)")
        if (!is.null(opt$unrelated_keep) || !is.null(opt$unrelated_kinship) || !is.null(opt$relatedness_decision))
            stop("--survival_relatedness spagrm is fitted on every sample, without step 1a: drop --unrelated_keep / --unrelated_kinship / --relatedness_decision")
        if (is.null(opt$spagrm_plink) && is.null(opt$spagrm_ibd))
            stop("--survival_relatedness spagrm needs --spagrm_plink (PLINK hard calls, e.g. the bundle's genotypes/cohort.hardcall.maf01: the pairwise IBD probabilities of the relatives) or --spagrm_ibd (a table of them)")
        if (!is.finite(opt$spagrm_grm_cutoff) || opt$spagrm_grm_cutoff <= 0 || opt$spagrm_grm_cutoff >= 1) stop("--spagrm_grm_cutoff must be in (0, 1)")
    } else {
        if (is.null(opt$kinship)) stop("--survival_relatedness frailty needs --kinship (the GRM the frailty is on)")
        if (!is.null(opt$unrelated_keep)) stop("--survival_relatedness frailty is fitted on every sample: drop --unrelated_keep")
    }
} else if (is.null(opt$binary_relatedness) && (!is.null(opt$unrelated_keep) || !is.null(opt$unrelated_kinship) || !is.null(opt$relatedness_decision))) {
    stop("--unrelated_keep / --unrelated_kinship / --relatedness_decision need --survival_relatedness or --binary_relatedness auto or unrelated")
}
if (!identical(opt$survival_relatedness, "spagrm") && (!is.null(opt$spagrm_plink) || !is.null(opt$spagrm_ibd)))
    stop("--spagrm_plink / --spagrm_ibd need --survival_relatedness spagrm")
# Relatives in a binary trait (2 Dec 2026, the owner: as the survival rule): unrelated = logistic regression on the
# analysis's unrelated set (no GRM); grm = the GENESIS logistic mixed model with the GRM, everyone; auto = step 1a's
# decision for this analysis (its binary_primary). Each refuses what would blur which one ran.
if (!is.null(opt$binary_relatedness)) {
    if (!opt$binary_relatedness %in% c("auto", "unrelated", "grm")) stop("--binary_relatedness must be auto, unrelated or grm (got '", opt$binary_relatedness, "')")
    if (opt$model != "binary") stop("--binary_relatedness applies to --model binary only (survival traits: --survival_relatedness; quantitative traits keep the GRM in the GENESIS linear null)")
    if (isTRUE(opt$allow_unrelated_cox)) stop("--allow_unrelated_cox is for a Cox null: not with --binary_relatedness")
    if (opt$binary_relatedness == "auto") {
        if (is.null(opt$relatedness_decision)) stop("--binary_relatedness auto needs --relatedness_decision (step 1a's unrelated.counts.tsv: the model of each analysis)")
        if (is.null(opt$unrelated_kinship)) stop("--binary_relatedness auto needs --unrelated_kinship (to re-check the unrelated set, should step 1a have chosen it)")
        if (is.null(opt$kinship)) stop("--binary_relatedness auto needs --kinship, the GRM (should step 1a have chosen the GRM mixed model): the task gets both inputs")
        if (!is.finite(opt$unrelated_kin_thresh) || opt$unrelated_kin_thresh <= 0) stop("--unrelated_kin_thresh must be a number > 0")
    } else if (opt$binary_relatedness == "unrelated") {
        if (!is.null(opt$kinship)) stop("--binary_relatedness unrelated fits no GRM: drop --kinship (the GRM mixed model is --binary_relatedness grm)")
        if ((is.null(opt$unrelated_keep) && is.null(opt$relatedness_decision)) || is.null(opt$unrelated_kinship))
            stop("--binary_relatedness unrelated needs --unrelated_keep (the unrelated set; or --relatedness_decision naming it) and --unrelated_kinship (to re-check it)")
        if (!is.finite(opt$unrelated_kin_thresh) || opt$unrelated_kin_thresh <= 0) stop("--unrelated_kin_thresh must be a number > 0")
    } else {
        if (is.null(opt$kinship)) stop("--binary_relatedness grm needs --kinship (the GRM of the mixed model)")
        if (!is.null(opt$unrelated_keep) || !is.null(opt$relatedness_decision)) stop("--binary_relatedness grm is fitted on every sample: drop --unrelated_keep / --relatedness_decision")
    }
}
if (opt$model != "survival") suppressPackageStartupMessages({ library(GENESIS); library(GWASTools) })

# ============================================================================
# SLURM Array Job Detection
# ============================================================================
slurm_task_id <- opt$slurm_array_task_id
if (is.null(slurm_task_id)) {
    slurm_task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", ""))
    if (is.na(slurm_task_id)) slurm_task_id <- NULL
}

if (!is.null(slurm_task_id)) {
    cat("Running as SLURM array task:", slurm_task_id, "\n")

    # If chromosome specified via array, use task ID
    if (is.null(opt$chromosome) && slurm_task_id >= 1 && slurm_task_id <= 22) {
        opt$chromosome <- as.character(slurm_task_id)
        cat("  Chromosome (from array):", opt$chromosome, "\n")
    }
}

# Set thread count from SLURM if available
slurm_cpus <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", ""))
if (!is.na(slurm_cpus) && slurm_cpus > 0) {
    opt$threads <- slurm_cpus
    cat("Using SLURM CPUs:", opt$threads, "\n")
}

# Load ancestry config if provided
if (!is.null(opt$ancestry_config) && file.exists(opt$ancestry_config)) {
    source(opt$ancestry_config)
    cat("Loaded ancestry config from:", opt$ancestry_config, "\n")
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Shared helpers (file resolution, stratum check, N gate, counts sidecar), next to this script
.adapter_dir <- local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
    if (length(f) > 0) dirname(normalizePath(f[1])) else "."
})
source(file.path(.adapter_dir, "tractor_io.R"))
source(file.path(.adapter_dir, "qc_assert.R"))    # qc_assert / qc_account (CP-11), check_covariates (CP-08)
source(file.path(.adapter_dir, "sumstats_io.R"))
source(file.path(.adapter_dir, "tractor_model.R")) # the score test (genesis_ops, cox_ops, test_variant_tractor)
source(file.path(.adapter_dir, "landmark.R"))      # landmark_eoi (--time_origin eoi), parse_sample_subset
source(file.path(.adapter_dir, "unrelated_set.R")) # read_kept, check_unrelated (--survival_relatedness / --binary_relatedness unrelated)
source(file.path(.adapter_dir, "study_term.R"))    # the study term: merge rule, design, tables (--study_term)
source(file.path(.adapter_dir, "spagrm.R"))        # SPAGRM through GRAB (--survival_relatedness spagrm)
dir.create(dirname(opt$output_prefix), recursive = TRUE, showWarnings = FALSE)  # fwrite_sumstats: "## covariates=" above every table (CP-08)
# Step 1a's decision for this analysis (--relatedness_decision): with --survival_relatedness auto it names the model
# (unrelated: Cox on the analysis's unrelated set; frailty: coxme on the GRM, everyone), and why (the share of its
# candidates the unrelated set would remove); with unrelated it gives the share and the kept list. A binary trait
# (--binary_relatedness, 2 Dec 2026) reads the same row's binary decision (binary_primary: unrelated, or grm: the
# GENESIS logistic mixed model with the GRM, everyone). Read before anything else: a missing table, a missing row, or
# a table chosen for another subset or heterozygosity rule than this task's is a FAIL (adapter_relatedness), and the
# task stops.
rel_decision <- NULL
rel_where <- sprintf("%s / %s / chr%s", opt$trait, opt$stratum %||% "unnamed", opt$chromosome %||% "all")
rel_is_binary <- opt$model == "binary" && !is.null(opt$binary_relatedness)
rel_var <- if (rel_is_binary) "BINARY_RELATEDNESS" else "SURVIVAL_RELATEDNESS"
if (!is.null(opt$relatedness_decision)) {
    rel_analysis <- opt$relatedness_analysis %||% opt$stratum
    fail_dec <- function(msg) {
        qc_assert("adapter_relatedness", FALSE, message = paste0(rel_where, ": ", opt$model, ", ", relatedness_given, ": ", msg))
        stop(msg, call. = FALSE)
    }
    if (is.null(rel_analysis)) fail_dec("--relatedness_decision needs --relatedness_analysis or --stratum (the analysis's row)")
    rel_decision <- tryCatch(read_relatedness_decision(opt$relatedness_decision, rel_analysis), error = function(e) fail_dec(conditionMessage(e)))
    mism <- decision_matches(rel_decision, opt$sample_subset, opt$het_exclude, opt$unrelated_kin_thresh)
    if (!is.null(mism)) fail_dec(paste0(basename(opt$relatedness_decision), " was chosen for another analysis than this task's (", mism,
                                        "): rerun step 1a with this launch's settings"))
    # this trait type's decision: the survival one (primary, reason) or the binary one (binary_primary, binary_reason)
    dec_primary <- if (rel_is_binary) rel_decision$binary_primary else rel_decision$primary
    dec_reason  <- if (rel_is_binary) rel_decision$binary_reason else rel_decision$reason
    if (is.na(dec_primary) || dec_primary == "none")
        fail_dec(paste0(basename(opt$relatedness_decision), " carries no ", if (rel_is_binary) "binary" else "survival", " decision for ", rel_analysis,
                        " (step 1a ran with ", rel_var, " not auto or unrelated): rerun step 1a with this launch's settings"))
    other <- if (rel_is_binary) "grm" else "frailty"
    if (identical(relatedness_given, "unrelated") && identical(dec_primary, other))
        fail_dec(paste0(basename(opt$relatedness_decision), " says ", rel_var, "=auto chose the ", if (rel_is_binary) "GRM mixed" else "frailty", " model for ", rel_analysis,
                        ", but this task was given --", tolower(rel_var), " unrelated: the table is from another launch"))
    rel_decision$primary <- dec_primary; rel_decision$reason <- dec_reason
    if (is.null(opt$unrelated_keep)) opt$unrelated_keep <- rel_decision$kept_file
    if (identical(relatedness_given, "auto")) {
        if (rel_is_binary) opt$binary_relatedness <- dec_primary else opt$survival_relatedness <- dec_primary
        if (dec_primary == "unrelated") opt$kinship <- NULL else opt$unrelated_keep <- NULL
    }
    cat("Relatives (", basename(opt$relatedness_decision), ", analysis ", rel_analysis, "): --", tolower(rel_var), " ", relatedness_given,
        if (identical(relatedness_given, "auto")) paste0(" -> ", dec_primary) else "", ": ", dec_reason, "\n", sep = "")
}
# The coxme routes (frailty, explicit or chosen by auto) need coxme: checked before anything is read, and filed, so a
# missing package stops the task here, named, instead of any fit without the GRM (decision GW-11: no fallback)
if (identical(opt$survival_relatedness, "frailty") && !requireNamespace("coxme", quietly = TRUE)) {
    msg <- paste0(if (identical(relatedness_given, "auto")) paste0("SURVIVAL_RELATEDNESS=auto chose the Cox frailty model on the GRM, everyone, for this analysis (",
                                                                   rel_decision$reason, "); it") else
                  "--survival_relatedness frailty (SURVIVAL_RELATEDNESS=frailty: a Cox frailty model on the GRM, every sample)",
                  " needs the R package coxme, which is not installed in this env: install it (envs/gwas-r.yml lists r-coxme), or",
                  if (identical(relatedness_given, "auto")) " decide otherwise (SURVIVAL_RELATEDNESS=unrelated with a RUN_LABEL fits Cox on the unrelated set, which does not need it)"
                  else " fit Cox on the unrelated set (SURVIVAL_RELATEDNESS=unrelated or auto), which does not need it",
                  ". Nothing is fitted without the GRM instead")
    qc_assert("adapter_relatedness", FALSE, message = paste0(rel_where, ": ", msg))
    stop(msg, call. = FALSE)
}
# SPAGRM (--survival_relatedness spagrm, 2 Dec 2026) needs the R package GRAB: checked before anything is read, and filed,
# as coxme above: no fallback to a test that ignores the relatives
if (identical(opt$survival_relatedness, "spagrm") && !spagrm_available()) {
    msg <- paste0("--survival_relatedness spagrm (SURVIVAL_RELATEDNESS=spagrm: Cox on every sample, P_TOTAL by SPAGRM) needs the R package GRAB, ",
                  "which is not installed in this env: install it (envs/gwas-r.yml lists r-grab), or choose another SURVIVAL_RELATEDNESS. ",
                  "Nothing is tested without it instead")
    qc_assert("adapter_relatedness", FALSE, message = paste0(rel_where, ": ", msg))
    stop(msg, call. = FALSE)
}

# Parse ancestries
ancestries <- strsplit(opt$ancestries, ",")[[1]]
n_anc <- length(ancestries)
ref_anc <- if (!is.null(opt$ref_ancestry)) opt$ref_ancestry else ancestries[1]

if (!ref_anc %in% ancestries) {
    if (n_anc == 1) {
        # One ancestry (k = 1): there is no local-ancestry term, so there is nothing to be the reference
        # for; the stratum's one label is used instead of refusing the trait (30 Nov 2026)
        cat("Note: --ref_ancestry ", ref_anc, " is not this stratum's ancestry; with one ancestry (", ancestries,
            ") there is no local-ancestry term, so ", ancestries, " is the reference\n", sep = "")
        ref_anc <- ancestries[1]
    } else {
        # k > 1 without it: which ancestry is the reference then is the owner's decision, not made here
        stop("Reference ancestry '", ref_anc, "' is not in --ancestries (", opt$ancestries, "): the reference ancestry for strata ",
             "without ", ref_anc, " is not decided; pass --ref_ancestry (REF_ANCESTRY) naming one of ", opt$ancestries)
    }
}

# Non-reference ancestries (for LA terms)
non_ref_anc <- setdiff(ancestries, ref_anc)

cat("\n")
cat("╔══════════════════════════════════════════════════════════════════╗\n")
cat("║           TractorGENESIS: Local Ancestry-Aware GWAS             ║\n")
cat("╠══════════════════════════════════════════════════════════════════╣\n")
cat("║ Model:", sprintf("%-58s", paste0(n_anc, "-way admixture (", paste(ancestries, collapse = "-"), ")")), "║\n")
cat("║ Trait:", sprintf("%-58s", opt$trait), "║\n")
cat("║ Type: ", sprintf("%-58s", opt$model), "║\n")
cat("║ Reference ancestry:", sprintf("%-45s", ref_anc), "║\n")
cat("╚══════════════════════════════════════════════════════════════════╝\n\n")

# ============================================================================
# Statistical Model Display
# ============================================================================
cat("STATISTICAL MODEL:\n")
cat("  g(E[Y]) = β₀")

# Display with numbered coefficients to clarify these are SEPARATE terms
coef_num <- 1
for (anc in non_ref_anc) {
    cat(" + β", coef_num, "·LA_", anc, sep = "")
    coef_num <- coef_num + 1
}
for (anc in ancestries) {
    cat(" + β", coef_num, "·Dose_", anc, sep = "")
    coef_num <- coef_num + 1
}
cat(" + covariates\n\n")

# Show coefficient mapping
cat("COEFFICIENT MAPPING:\n")
coef_num <- 1
for (anc in non_ref_anc) {
    cat("  β", coef_num, " = effect of having ", anc, " ancestry at this locus (LA term)\n", sep = "")
    coef_num <- coef_num + 1
}
for (anc in ancestries) {
    cat("  β", coef_num, " = effect of allele WHEN carried on ", anc, " haplotype (Dose term)\n", sep = "")
    coef_num <- coef_num + 1
}
cat("\n")

cat("NOTE: Each β is an INDEPENDENT coefficient (not interaction terms).\n")
cat("      LA terms: k-1 coefficients (", paste(non_ref_anc, collapse = ", "), " vs ", ref_anc, " reference)\n", sep = "")
cat("      Dose terms: k coefficients (all ancestries)\n\n")

# ============================================================================
# Load Phenotype Data
# ============================================================================
cat("Loading phenotype data...\n")
pheno <- fread(opt$phenotype)

# Ensure sample_id column exists
if (!"sample_id" %in% names(pheno)) {
    # Try common alternatives
    id_cols <- c("IID", "SampleID", "sample", "ID")
    found <- intersect(id_cols, names(pheno))
    if (length(found) > 0) {
        setnames(pheno, found[1], "sample_id")
        cat("  Using '", found[1], "' as sample_id\n", sep = "")
    } else {
        stop("No sample_id column found. Expected: sample_id, IID, SampleID, sample, or ID")
    }
}

n_samples <- nrow(pheno)
cat("  Loaded", n_samples, "samples\n")

# Every covariate must be a numeric column of the phenotype file (CP-08): checked here, before
# anything else is read or fitted, so a misspelt or text column stops the task with its name
# instead of failing inside a model (or, as before, being coerced to NA without a word)
covariates_requested <- if (!is.null(opt$covariates)) trimws(strsplit(opt$covariates, ",")[[1]]) else character()
# Categorical covariates (--factor_covariates column:reference): in the model whether or not
# --covariates names them; expanded to 0/1 indicators once the analysed samples are known (below)
factor_spec <- parse_factor_covariates(opt$factor_covariates)
covariates_requested <- union(covariates_requested, names(factor_spec))
# The study term's column (--study_term strata | covariate): in the phenotype file, and in the model once, as the
# study term, never also as a covariate (slurm/submit_gwas_array.sh leaves it out of a survival task's
# --factor_covariates). Its values are labels: a blank one is missing (an incomplete case), never a study group.
study_active <- opt$model == "survival" && opt$study_term != "none"
if (study_active) {
    if (!opt$study_col %in% names(pheno)) stop("--study_col ", opt$study_col, " (STUDY_GROUP_COL, the study term's column) is not a column of ", opt$phenotype)
    if (opt$study_col %in% covariates_requested)
        stop("--study_col ", opt$study_col, " is also a covariate (--covariates / --factor_covariates): with --study_term ", opt$study_term,
             " it enters the model once, as the study term; drop it from the covariates")
    set(pheno, j = opt$study_col, value = trimws(as.character(pheno[[opt$study_col]])))
    set(pheno, i = which(!nzchar(pheno[[opt$study_col]])), j = opt$study_col, value = NA_character_)
}
check_covariates(pheno, covariates_requested, opt$phenotype, factors = names(factor_spec))
for (cv in names(factor_spec)) {     # a blank category is missing (dropped as an incomplete case), never a level
    if (is.character(pheno[[cv]])) set(pheno, i = which(!nzchar(trimws(pheno[[cv]]))), j = cv, value = NA_character_)
}
# Variants to test (--variant_include): the others are read and passed over, never tested
variant_keep <- NULL
if (!is.null(opt$variant_include)) {
    if (!file.exists(opt$variant_include)) stop("--variant_include: ", opt$variant_include, " does not exist")
    variant_keep <- unique(trimws(readLines(opt$variant_include, warn = FALSE)))
    variant_keep <- variant_keep[nzchar(variant_keep) & !startsWith(variant_keep, "#")]
    if (length(variant_keep) == 0) stop("--variant_include: ", opt$variant_include, " lists no variant")
    cat("  Variant include:", length(variant_keep), "variant ID(s) listed in", opt$variant_include, "\n")
}

# Trait info
if (opt$model == "binary") {
    n_cases <- sum(pheno[[opt$trait]] == 1, na.rm = TRUE)
    n_controls <- sum(pheno[[opt$trait]] == 0, na.rm = TRUE)
    cat("  Cases:", n_cases, "| Controls:", n_controls, "\n")
} else if (opt$model == "survival") {
    n_events <- sum(pheno[[opt$event_col]] == 1, na.rm = TRUE)
    cat("  Events:", n_events, "| Censored:", n_samples - n_events, "\n")
} else {
    cat("  Mean:", round(mean(pheno[[opt$trait]], na.rm = TRUE), 3),
        "| SD:", round(sd(pheno[[opt$trait]], na.rm = TRUE), 3), "\n")
}

# ============================================================================
# Load Kinship Matrix
# ============================================================================
kinship <- NULL
if (!is.null(opt$kinship)) {
    # A --kinship that is missing or unreadable stops the run (30 Nov 2026). It used to be passed over
    # without a word and the null fitted with no GRM, filed only as INFO "no --kinship".
    if (!file.exists(opt$kinship)) stop("--kinship ", opt$kinship, " does not exist (the GRM; KINSHIP in slurm/submit_gwas_array.sh)")
    if (file.access(opt$kinship, 4) != 0) stop("--kinship ", opt$kinship, " is not readable")
    cat("\nLoading kinship matrix...\n")
    kinship <- tryCatch(readRDS(opt$kinship), error = function(e) stop("--kinship ", opt$kinship, " is not an .rds file: ", conditionMessage(e), call. = FALSE))
    if (!is.matrix(kinship) && !inherits(kinship, "Matrix")) stop("--kinship ", opt$kinship, " holds a ", class(kinship)[1], ", not a matrix")
    cat("  Dimensions:", nrow(kinship), "x", ncol(kinship), "| median diagonal:", signif(stats::median(diag(kinship)), 3),
        "(the GRM, 2 x kinship, has ~1)\n")
}

# ============================================================================
# Parse Tractor Input Files
# ============================================================================
cat("\nLoading Tractor data...\n")

# Which file holds which ancestry: named by label, or numbered and mapped through
# --ancestry_index_map; never by position in --ancestries (bin/tractor_io.R)
index_map <- if (!is.null(opt$ancestry_index_map)) read_index_map(opt$ancestry_index_map) else NULL
# One ancestry (k = 1, B-01): there is no local ancestry to model, so no hapcount file is read;
# every sample carries two haplotypes of that ancestry, and the dose file is the hard-call dosage
# (docs/SUMSTATS_SCHEMA.md). The test then reduces to the standard 1-df score test (P_JOINT = P_<anc>),
# with the GRM in the null as for every stratum. A one-ancestry layout has no hapcount file; when one
# is there all the same (30 Nov 2026), it is read, and must be 2 for every sample (check_hapcounts
# below): one label taken from a multi-ancestry layout would otherwise be tested as if it were all of it.
single_ancestry <- n_anc == 1
tractor_files <- lapply(setNames(ancestries, ancestries), function(a) list(
    hapcount = if (single_ancestry) tryCatch(resolve_tractor_file(opt$tractor_prefix, a, "hapcount", index_map), error = function(e) NULL)
               else resolve_tractor_file(opt$tractor_prefix, a, "hapcount", index_map),
    dosage   = resolve_tractor_file(opt$tractor_prefix, a, "dosage", index_map)
))
hapcount_by_construction <- single_ancestry && is.null(tractor_files[[1]]$hapcount)
for (a in ancestries) {
    cat("  ", a, ": ", if (hapcount_by_construction) "(one ancestry: hapcount 2 for every sample)" else
            paste0(basename(tractor_files[[a]]$hapcount$path), if (single_ancestry) " (one ancestry: read to check it is 2 for every sample)" else ""),
        ", ", basename(tractor_files[[a]]$dosage$path), " (", tractor_files[[a]]$dosage$how, ")\n", sep = "")
}

# --stratum and --min_stratum_n, from the file headers, before the matrices are read.
# Every join below writes one sample_accounting row and the checks file verdicts (CP-11); the
# combine step's gate requires adapter_stratum_check, adapter_sample_join, adapter_grm_cover and
# adapter_model_n from every task, so a skipped or failed join cannot pass unseen.
tractor_ids <- tractor_sample_ids(tractor_files[[1]]$dosage$path)
qc_where <- sprintf("%s / %s / chr%s", opt$trait, opt$stratum %||% "unnamed", opt$chromosome %||% "all")
acct <- function(step, n_in, n_out, reason) {
    qc_account(step, n_in, n_out, reason, stratum = opt$stratum %||% NA, trait = opt$trait, chromosome = opt$chromosome %||% NA)
}
acct("phenotype_input", nrow(pheno), nrow(pheno), paste("rows in", basename(opt$phenotype)))
stratum_check <- tryCatch(check_stratum_membership(opt$stratum, tractor_ids, opt$strata_file, pheno), error = function(e) {
    qc_assert("adapter_stratum_check", FALSE, n = length(tractor_ids), message = paste(qc_where, conditionMessage(e)))
    stop(e)
})
qc_assert("adapter_stratum_check", verdict = if (stratum_check$status == "passed") "PASS" else "INFO", n = length(tractor_ids),
          message = paste0(qc_where, ": ", stratum_check$status, " (", stratum_check$source, ")"))
acct("stratum", length(tractor_ids), length(tractor_ids), paste("Tractor samples; stratum check", stratum_check$status))
cat("  Stratum check:", stratum_check$status, "(", stratum_check$source, ")\n")
joined <- intersect(pheno$sample_id, tractor_ids)
acct("tractor_join", nrow(pheno), length(joined),
     sprintf("phenotype rows also in the Tractor files (%d Tractor samples have no phenotype row)", sum(!tractor_ids %in% pheno$sample_id)))
qc_assert("adapter_sample_join", length(joined) > 0, n = length(joined),
          message = sprintf("%s: %d of %d phenotype rows and %d Tractor samples joined", qc_where, length(joined), nrow(pheno), length(tractor_ids)))
if (!is.null(opt$sample_include)) {
    if (!file.exists(opt$sample_include)) stop("--sample_include ", opt$sample_include, " does not exist")
    keep_ids <- unique(trimws(readLines(opt$sample_include)))
    n_j <- length(joined)
    joined <- intersect(joined, keep_ids)
    acct("sample_include", n_j, length(joined), paste("joined samples listed in", basename(opt$sample_include)))
}
if (!is.null(opt$sample_subset)) {
    # a sub-cohort of the same chassis (e.g. study_group=REDIAL): the stratum's samples whose
    # phenotype column has one of the values; everyone else is left out here and counted
    ss <- parse_sample_subset(opt$sample_subset)
    if (!ss$column %in% names(pheno)) stop("--sample_subset: column '", ss$column, "' is not in ", opt$phenotype)
    in_subset <- pheno$sample_id[!is.na(pheno[[ss$column]]) & as.character(pheno[[ss$column]]) %in% ss$values]
    n_j <- length(joined)
    joined <- intersect(joined, in_subset)
    acct("sample_subset", n_j, length(joined), paste0("joined samples with ", ss$column, " in {", paste(ss$values, collapse = ","), "}"))
    cat("  Sample subset ", opt$sample_subset, ": ", n_j, " -> ", length(joined), " joined samples\n", sep = "")
}
# The owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026; bin/qc_assert.R, sample_exclusion): every listed sample
# leaves every trait here, counted (accounting step sample_exclusion; '## sample_exclusion=' above every table, only when
# a list is given, as sample_subset); before the unrelated set, which step 1a chose without them as well
excl_header <- NULL; excl_n <- 0L
if (!is.null(opt$sample_exclusions)) {
    sx <- tryCatch(sample_exclusion(joined, read_sample_exclusions(opt$sample_exclusions), opt$sample_exclusions),
                   error = function(e) stop("sample exclusions: ", conditionMessage(e), call. = FALSE))
    n_j <- length(joined)
    joined <- setdiff(joined, sx$drop); excl_n <- sx$n_here; excl_header <- c(sample_exclusion = sx$note)
    acct("sample_exclusion", n_j, length(joined), sx$note)
    cat("  Sample exclusions: ", sx$note, "\n", sep = "")
}
# Heterozygosity outliers (QC-3, decided 1 Dec 2026; bin/qc_assert.R, het_exclusion): with --het_exclude outliers the
# bundle's outlier_high_F / outlier_low_F samples (robust |z| > 4) leave every trait here, counted (accounting step
# het_outliers); the review group stays. With none they stay, and --het_flags lets the tables count them. Before the
# unrelated set, which step 1a chose without them, so they never cost a relative a place.
het_header <- NULL; het_n_excluded <- 0L
if (!is.null(opt$het_flags)) {
    hx <- tryCatch(het_exclusion(joined, read_het_flags(opt$het_flags), opt$het_exclude, opt$het_flags),
                   error = function(e) stop("heterozygosity flags: ", conditionMessage(e), call. = FALSE))
    n_j <- length(joined)
    joined <- setdiff(joined, hx$drop); het_n_excluded <- length(hx$drop)
    acct("het_outliers", n_j, length(joined), hx$note)
    cat("  Heterozygosity (", basename(opt$het_flags), "): ", hx$note, "\n", sep = "")
    het_header <- c(heterozygosity = hx$note)
} else {
    het_header <- c(heterozygosity = "not applied: no --het_flags (HET_OUTLIERS=keep, or a run by hand)")
}
# Relatives (decision GW-11, 30 Nov 2026; RL-1 and auto, 1 Dec 2026). A survival trait with --survival_relatedness
# unrelated (given, or chosen by auto) keeps the joined samples of its analysis's unrelated set only (step 1a chose
# it among this analysis's candidates, on the kinship alone, before any fit) and re-checks them against the kinship:
# adapter_relatedness FAILs, and the task stops, when the set is missing or empty, or a pair of the samples kept
# here is above the threshold. Every other task files INFO, saying what it does with relatives. The combine step's
# gate requires the verdict (QC_REQUIRE_GWAS). A binary trait with --binary_relatedness (2 Dec 2026) the same:
# unrelated = logistic regression on the set; grm = the GENESIS logistic mixed model with the GRM, everyone.
relatedness_mode <- if (opt$model == "survival") opt$survival_relatedness %||% "as_given" else if (rel_is_binary) opt$binary_relatedness else "grm"
# what the binary GRM route lacks, said in its table, the verdict and the log (the owner, 2 Dec 2026: "its uncorrected
# joint test stated in the output", as the survival frailty route states its weaker correction)
grm_lacks <- paste("P_JOINT is the score test, uncorrected: there is no likelihood-ratio refit with a GRM (the k-df score test ran 4-27x",
                   "the nominal rate at 1e-4 in the null simulations, docs/methods/SPA_CORRECTION.md 7.6); the 1-df tests keep fastSPA",
                   "with the GRM's variance (SAIGE's rescaling)")
n_relatives_left_out <- NA_integer_
rel_why <- if (!is.null(rel_decision)) rel_decision$reason else NULL
if (relatedness_mode == "unrelated") {
    fail_rel <- function(msg) {
        qc_assert("adapter_relatedness", FALSE, n = length(joined), message = paste0(qc_where, ": ", opt$model, ", unrelated set: ", msg))
        stop(msg, call. = FALSE)
    }
    keep_u <- tryCatch(read_kept(opt$unrelated_keep, allow_empty = isTRUE(rel_decision$n_candidates == 0)), error = function(e)
        fail_rel(paste0(conditionMessage(e), " (step 1a, slurm/submit_unrelated_set.sh, writes it before any survival or binary fit)")))
    n_j <- length(joined)
    joined <- intersect(joined, keep_u)
    n_relatives_left_out <- n_j - length(joined)
    acct("unrelated_set", n_j, length(joined),
         sprintf("joined samples in this analysis's unrelated set %s (of each pair with kinship > %s one sample was removed, before any fit)",
                 basename(opt$unrelated_keep), format(opt$unrelated_kin_thresh)))
    if (!file.exists(opt$unrelated_kinship)) fail_rel(paste("--unrelated_kinship", opt$unrelated_kinship, "does not exist (step 0 links the PC-Relate kinship there)"))
    kin_u <- tryCatch(as_kinship(readRDS(opt$unrelated_kinship), basename(opt$unrelated_kinship)), error = function(e) fail_rel(conditionMessage(e)))
    chk_u <- check_unrelated(kin_u, joined, opt$unrelated_kin_thresh)
    rm(kin_u)
    if (!chk_u$ok) fail_rel(sprintf("%s, against %s: %s", basename(opt$unrelated_keep), basename(opt$unrelated_kinship), chk_u$message))
    qc_assert("adapter_relatedness", TRUE, n = length(joined),
              message = sprintf("%s: %s, unrelated set %s (kinship > %s, %s): %d of %d joined samples left out as relatives; %s in %s; no GRM in the null%s",
                                qc_where, opt$model, basename(opt$unrelated_keep), format(opt$unrelated_kin_thresh), kin_degree_label(opt$unrelated_kin_thresh),
                                n_relatives_left_out, n_j, chk_u$message, basename(opt$unrelated_kinship), if (is.null(rel_why)) "" else paste0("; ", rel_why)))
    cat("  Unrelated set ", basename(opt$unrelated_keep), " (kinship > ", format(opt$unrelated_kin_thresh), "): ", n_j, " -> ", length(joined),
        " joined samples (", n_relatives_left_out, " left out as relatives); no pair above the threshold among them\n", sep = "")
} else if (relatedness_mode == "spagrm") {
    # SPAGRM (2 Dec 2026): every sample, relatives kept; the verdict is filed once the analysed samples' sparse GRM and
    # pairwise IBD are built (after the null model), PASS, or FAIL when they cannot be
    cat("  Relatives: SURVIVAL_RELATEDNESS=spagrm: every sample, relatives kept; Cox (coxph) without a frailty, P_TOTAL by SPAGRM (GRAB ",
        spagrm_version(), ") on the sparse GRM of ", basename(opt$kinship), " (pairs above ", format(opt$spagrm_grm_cutoff),
        ") and the pairwise IBD of ", if (!is.null(opt$spagrm_ibd)) basename(opt$spagrm_ibd) else paste0(basename(opt$spagrm_plink), " (GRAB::getPairwiseIBD)"),
        "; the Tractor terms are not tested\n", sep = "")
} else {
    qc_assert("adapter_relatedness", verdict = "INFO", n = length(joined), message = paste0(qc_where, ": ", switch(relatedness_mode,
        grm = if (rel_is_binary) paste0("binary, grm: the GENESIS logistic mixed model with the GRM, every sample, relatives kept (",
                                        if (is.null(rel_why)) "BINARY_RELATEDNESS=grm" else rel_why, "); ", grm_lacks)
              else paste0(opt$model, " trait: ", if (is.null(kinship)) "no --kinship: every sample, no GRM" else "the GRM in the GENESIS null, every sample"),
        frailty = paste0("survival, frailty: coxme frailty on the GRM, every sample, relatives kept; no joint-test refit, the saddlepoint's CGF ignores the relatedness",
                         if (is.null(rel_why)) " (SURVIVAL_RELATEDNESS=frailty)" else paste0(" (", rel_why, ")")),
        as_given = paste0("survival, --survival_relatedness not given: ", if (!is.null(kinship)) "the GRM (coxme frailty, or --allow_unrelated_cox), every sample" else
                          "no GRM and no unrelated set: every sample as given"))))
    # The frailty route, said plainly in the log: what it lacks next to Cox on the unrelated set
    if (relatedness_mode == "frailty")
        cat("  NOTE (relatives): the Cox frailty model on the GRM, everyone", if (is.null(rel_why)) "" else paste0(" (", rel_why, ")"),
            ". It has no joint-test refit (P_JOINT stays the score test), and its saddlepoint's CGF ignores the relatedness",
            " (it enters through the null only); SPAGRM (PMID 39915470) is the published saddlepoint for related samples, if many",
            " relatives must stay in the primary analysis (SURVIVAL_RELATEDNESS=spagrm, ARM=survival_spagrm)\n", sep = "")
    # The binary GRM route (2 Dec 2026), the same way
    if (relatedness_mode == "grm" && rel_is_binary)
        cat("  NOTE (relatives): the GENESIS logistic mixed model with the GRM, everyone", if (is.null(rel_why)) " (BINARY_RELATEDNESS=grm)" else paste0(" (", rel_why, ")"),
            ". ", grm_lacks, "\n", sep = "")
}
if (!is.null(kinship)) {
    # The GRM is keyed by the .fam IID (docs/HANDOFF_CONTRACT.md rule 1): a joined sample missing
    # from it is a broken input, not something to drop quietly.
    off_grm <- setdiff(joined, rownames(kinship))
    acct("grm_intersection", length(joined), length(joined) - length(off_grm), paste("joined samples in", basename(opt$kinship)))
    qc_assert("adapter_grm_cover", length(off_grm) == 0, n = length(joined),
              message = if (length(off_grm) == 0) paste0(qc_where, ": every joined sample is in the GRM") else
                  sprintf("%s: %d joined samples are not in %s, e.g. %s", qc_where, length(off_grm), basename(opt$kinship),
                          paste(head(off_grm, 3), collapse = ", ")))
    if (length(off_grm) > 0) stop("sample ", off_grm[1], " missing from GRM ", opt$kinship, " (", length(off_grm),
                                  " joined sample(s) are not in it: ", paste(head(off_grm, 5), collapse = ", "), ")")
} else {
    qc_assert("adapter_grm_cover", verdict = "INFO", n = length(joined), message = paste0(qc_where, if (relatedness_mode == "unrelated")
        paste0(": no GRM by design (--", tolower(rel_var), " unrelated: relatives left out instead, adapter_relatedness)") else ": no --kinship; fitted without relatedness"))
}
# Survival time from the end of induction (--time_origin eoi, decided 17 Nov 2026; bin/landmark.R):
# a child whose event or censoring is at or before its end-of-induction day, or who has none, is
# left out of this trait here and counted; the others get time - eoi_day
landmark_note <- NULL
if (opt$model == "survival" && opt$time_origin == "eoi") {
    if (!opt$eoi_col %in% names(pheno)) stop("--time_origin eoi: column '", opt$eoi_col, "' is not in ", opt$phenotype,
                                             " (the end-of-induction day, docs/HANDOFF_CONTRACT.md)")
    lm <- landmark_eoi(pheno[[opt$time_col]], pheno[[opt$event_col]], pheno[[opt$eoi_col]])
    in_j <- pheno$sample_id %in% joined
    n_before <- sum(lm$excluded & in_j & !is.na(pheno[[opt$eoi_col]]))
    n_no_eoi <- sum(lm$excluded & in_j & is.na(pheno[[opt$eoi_col]]))
    n_j <- length(joined)
    joined <- setdiff(joined, pheno$sample_id[lm$excluded])
    pheno[[opt$time_col]] <- lm$time
    landmark_note <- sprintf("%d with %s at or before %s, %d without %s", n_before, opt$time_col, opt$eoi_col, n_no_eoi, opt$eoi_col)
    acct("landmark_eoi", n_j, length(joined), paste0("time origin = end of induction (", opt$time_col, " - ", opt$eoi_col, "); left out: ", landmark_note))
    cat("  Time origin: end of induction (", opt$time_col, " - ", opt$eoi_col, "); left out ", landmark_note, "\n", sep = "")
}
# Covariates: the ones asked for, plus the global-ancestry columns when --global_ancestry_prefix
covariates <- if (length(covariates_requested) > 0) covariates_requested else NULL
if (!is.null(opt$global_ancestry_prefix)) {
    ga_cols <- intersect(paste0(opt$global_ancestry_prefix, non_ref_anc), names(pheno))
    if (length(ga_cols) > 0) {
        covariates <- c(covariates, ga_cols)
        cat("  Added global ancestry covariates:", paste(ga_cols, collapse = ", "), "\n")
    }
}
# Complete cases (CP-17): the null model and the score test use only the joined samples with the
# outcome and every covariate; the others are dropped here and counted, never left for a model
# function to drop on its own (which misaligned residuals and genotypes before).
outcome_cols <- if (opt$model == "survival") c(opt$time_col, opt$event_col) else opt$trait
missing_cols <- setdiff(c(outcome_cols, opt$cox_strata), names(pheno))
if (length(missing_cols) > 0) stop("outcome column(s) not in ", opt$phenotype, ": ", paste(missing_cols, collapse = ", "))
cc_cols <- c(outcome_cols, opt$cox_strata, if (study_active) opt$study_col, covariates)
in_joined <- pheno$sample_id %in% joined
analysable <- pheno$sample_id[in_joined & complete.cases(pheno[, cc_cols, with = FALSE])]
n_null <- length(analysable)
acct("complete_cases", length(joined), n_null, paste("joined samples with", paste(cc_cols, collapse = ", ")))
if (n_null < length(joined)) cat("  Complete cases:", n_null, "of", length(joined), "joined samples;", length(joined) - n_null,
                                 "dropped for a missing", paste(cc_cols, collapse = " / "), "value\n")
acct("min_stratum_n", n_null, if (n_null < opt$min_stratum_n) 0 else n_null, paste("--min_stratum_n", opt$min_stratum_n))
run_counts <- list(status = "ok", stratum = opt$stratum %||% NA, stratum_check = stratum_check$status,
                   min_stratum_n = opt$min_stratum_n, n_null = n_null, n_variants = NA,
                   n_pass_mac = NA, n_tested = NA, n_failed = NA,
                   relatedness = relatedness_mode, n_relatives_left_out = n_relatives_left_out,
                   relatedness_given = relatedness_given %||% NA_character_,
                   relatedness_share = if (!is.null(rel_decision)) rel_decision$share else NA_real_,
                   het_exclude = opt$het_exclude, n_het_outliers_excluded = het_n_excluded)
run_counts$n_excluded_samples <- excl_n       # the owner's sample exclusions left out here (EXCLUDE_SAMPLES, 2 Dec 2026)
if (n_null < opt$min_stratum_n) {
    run_counts$status <- "skipped_below_min_stratum_n"
    write_run_counts(opt$output_prefix, run_counts)
    qc_assert("adapter_model_n", verdict = "INFO", n = n_null,
              message = sprintf("%s: skipped, %d analysable samples < --min_stratum_n %d", qc_where, n_null, opt$min_stratum_n))
    # filed as "did not run", so a gate never reads a skipped stratum as a missing check (30 Nov 2026); spagrm files its
    # relatedness verdict after the null, which a skipped stratum never fits
    for (id in c("adapter_null_converged", "adapter_hapcount_sum", "adapter_study_term", if (relatedness_mode == "spagrm") "adapter_relatedness"))
        qc_assert(id, verdict = "INFO", n = n_null, message = sprintf("%s: skipped below --min_stratum_n: no null fitted, no Tractor file read", qc_where))
    cat("\nSKIPPED: stratum ", opt$stratum %||% "(unnamed)", " has ", n_null,
        " analysable samples, fewer than --min_stratum_n ", opt$min_stratum_n,
        ". No association results are written; see ", opt$output_prefix, ".run_counts.tsv\n", sep = "")
    quit(save = "no", status = 0)
}

# The analysed samples: complete cases (above) that are in the Tractor files, in phenotype order
common_samples <- intersect(analysable, tractor_ids)
cat("  Samples analysed (complete cases with phenotype and Tractor data):", length(common_samples), "\n")
if (length(common_samples) == 0) stop("No overlapping samples between phenotype and Tractor data!")

# Subset and align the phenotype to them
pheno <- pheno[sample_id %in% common_samples]
pheno <- pheno[match(common_samples, sample_id)]
n_samples <- length(common_samples)

# Events among the analysed samples (30 Nov 2026): written above every results table and into the
# run counts, so a stratum's GWAS on a handful of events is visible where its results are read. No
# minimum beyond 0 is applied here (that threshold is the owner's decision); a survival null with
# no event at all cannot be fitted, and is refused, named, rather than left to fail inside coxph.
event_key <- unname(c(survival = "n_events", binary = "n_cases")[opt$model])
n_events_model <- if (opt$model == "survival") sum(as.integer(pheno[[opt$event_col]]) == 1L) else
    if (opt$model == "binary") sum(pheno[[opt$trait]] == 1) else NA_integer_
if (!is.na(event_key)) {
    run_counts[[event_key]] <- n_events_model
    cat("  ", if (opt$model == "survival") paste0("Events (", opt$event_col, " == 1)") else paste0("Cases (", opt$trait, " == 1)"),
        " among the analysed samples: ", n_events_model, " of ", n_samples, "\n", sep = "")
}
if (opt$model == "survival" && n_events_model == 0) {
    run_counts$status <- "refused_zero_events"
    write_run_counts(opt$output_prefix, run_counts)
    msg <- sprintf("%s: 0 events (%s == 1) among the %d analysed samples: a Cox null cannot be fitted", qc_where, opt$event_col, n_samples)
    qc_assert("adapter_null_converged", FALSE, n = n_samples, message = msg)
    stop(msg, call. = FALSE)
}

# The study term (decided 1 Dec 2026; bin/study_term.R). On the samples this analysis fits (after the unrelated set,
# the subsets, the landmark and the complete cases): the events per study group; a group with fewer than
# --min_events_per_study is merged with a neighbouring study period (--study_periods), repeatedly. A merge the rule
# cannot make (no periods table, a study group without a row) stops the task, adapter_study_term FAIL filed, naming
# what is missing: the groups are never merged by another rule. The same groups serve the main form
# (--study_term) and the sensitivity form (the other one, for the lead SNPs). One group left: the term is a no-op.
study <- NULL; study_main <- NULL; study_sens <- NULL; study_k <- 0L
study_form <- opt$study_term
study_sens_form <- if (study_active) setdiff(STUDY_TERM_FORMS, study_form) else NA_character_
if (study_active) {
    fail_study <- function(msg) {
        rc <- run_counts; rc$status <- "refused_study_merge"; write_run_counts(opt$output_prefix, rc)
        qc_assert("adapter_study_term", FALSE, n = n_samples, message = paste0(qc_where, ": ", msg))
        stop(msg, call. = FALSE)
    }
    study <- tryCatch(study_groups_for(pheno[[opt$study_col]], as.integer(pheno[[opt$event_col]]), opt$min_events_per_study, opt$study_periods,
                                       opt$study_merge_overlap),
                      error = function(e) fail_study(paste0("study term (--study_term ", study_form, ", ", opt$study_col, "): ", conditionMessage(e))))
    study_k <- nrow(study$groups)
    cat("  Study term (--study_term ", study_form, " on ", opt$study_col, "): ", length(study$study_events), " study group(s) among the ",
        n_samples, " analysed samples: ", paste0(names(study$study_events), " n=", study$study_n, " events=", study$study_events, collapse = ", "), "\n", sep = "")
    for (r in seq_len(nrow(study$log))) {
        x <- study$log[r, ]
        cat(sprintf("  Study merge %d (%s / %s): %s (%d events, %s) into %s (%d events, %s): %s -> %s, %d events, %s [%s]\n",
                    x$step, opt$stratum %||% "unnamed", opt$trait, x$merged, x$merged_events, x$merged_period, x$into, x$into_events, x$into_period,
                    if (is.na(x$overlap_years)) paste("no overlap, gap", x$gap_years, "years")
                    else paste0("overlap ", x$overlap_years, " years, ", x$overlap_share, " of the combined span"),
                    x$new_group, x$new_events, x$new_period, x$rule))
    }
    study_main <- study_term_design(study$level, study_form, opt$study_col,
                                    if (!is.null(opt$cox_strata)) as.character(pheno[[opt$cox_strata]]) else NULL)
    if (study_k > 1) {
        study_sens <- study_term_design(study$level, study_sens_form, opt$study_col,
                                        if (!is.null(opt$cox_strata)) as.character(pheno[[opt$cox_strata]]) else NULL)
        cat("  Study term: ", study_k, " group(s) in the model: ", paste0(study$groups$group, " (events ", study$groups$events, ")", collapse = ", "),
            "; main form ", study_form, ", the ", study_sens_form, " form for the lead SNPs (sensitivity)\n", sep = "")
    } else {
        cat("  Study term: one study group among the analysed samples (", study$groups$group, if (nrow(study$log)) ", after merging" else "",
            "): the study term is a no-op here (nothing to stratify on or adjust for), and there is no sensitivity fit\n", sep = "")
    }
    acct("study_groups", n_samples, n_samples, paste0(opt$study_col, " (--study_term ", study_form, "): ", study_groups_line(study)))
    write_study_tables(opt$output_prefix, study, opt$stratum %||% NA_character_, opt$trait, study_form)
}

# Categorical covariates: one 0/1 indicator per level other than the reference, among the analysed
# samples (bin/qc_assert.R, expand_factor_covariates). The expansion goes above every results table
# ('## factor_covariates=') and into the run record's sample accounting (step factor_covariates, with
# the count per level; an accounting row, not a verdict: no gate requires it, as it exists only when asked for).
factor_header <- NULL
if (length(factor_spec) > 0) {
    fx <- expand_factor_covariates(pheno, factor_spec, opt$phenotype)
    pheno <- fx$data
    covariates <- unlist(lapply(covariates, function(cv) if (cv %in% names(factor_spec)) fx$indicators[[cv]] else cv), use.names = FALSE)
    if (length(covariates) == 0) covariates <- NULL
    factor_header <- fx$header
    acct("factor_covariates", n_samples, n_samples, paste("0/1 indicators:", fx$note))
    cat("  Factor covariates:", fx$note, "\n")
}
# --study_term covariate (the main form): the study groups' 0/1 indicators are covariates of the null model, so
# '## covariates=' lists them (the reference group, the largest, is named in '## study_groups=')
if (!is.null(study_main) && !is.null(study_main$X)) {
    clash <- intersect(study_main$names, names(pheno))
    if (length(clash)) stop("--study_term covariate: indicator name ", clash[1], " is already a column of ", opt$phenotype)
    for (nm in study_main$names) set(pheno, j = nm, value = study_main$X[, nm])
    covariates <- c(covariates, study_main$names)
}

# The Tractor matrices (M-02, bin/tractor_io.R): streamed chunk by chunk during the tests (default),
# or read whole here with --read_mode full. Either way the sample columns are common_samples, in order.
# Every chunk read is checked: each sample's hapcounts over the modelled ancestries sum to 2
# (30 Nov 2026; bin/tractor_model.R, hapcount_sum_problem). A chunk that does not stops the task,
# naming the variants, filed as adapter_hapcount_sum FAIL; the combine step's gate requires the verdict.
n_hap_checked <- 0L
check_hapcounts <- function(ch) {
    pr <- hapcount_sum_problem(ch, ancestries)
    if (!is.null(pr)) {
        qc_assert("adapter_hapcount_sum", FALSE, n = nrow(ch$variant_info), message = paste0(qc_where, ": ", pr))
        stop(pr, call. = FALSE)
    }
    n_hap_checked <<- n_hap_checked + nrow(ch$variant_info)
    invisible(TRUE)
}
tractor_data <- NULL
if (opt$read_mode == "full") {
    cat("  Reading the Tractor files whole (--read_mode full)...\n")
    tractor_data <- tractor_read_full(tractor_files, ancestries, common_samples)
    cat("  Variants:", nrow(tractor_data$variant_info), "\n")
    check_hapcounts(tractor_data)
}

# ============================================================================
# Fit Null Model (no genetic terms)
# ============================================================================
cat("\nFitting null model...\n")


if (!is.null(covariates)) {
    cat("  Covariates:", paste(covariates, collapse = ", "), "\n")
}

# Subset kinship to common samples (every one of them is in it: adapter_grm_cover above)
if (!is.null(kinship)) {
    kinship <- kinship[common_samples, common_samples]
}

# ----------------------------------------------------------------------------
# ONE score-test engine for all trait types, so MRD (binary), relapse and OS
# (time-to-event) are directly comparable:
#     U = D' P y        V = D' P D        D = [LA terms | Dose terms]
#
#   binary / quantitative : P and Py from the GENESIS mixed-model null
#                           (kinship enters through Sigma)
#   survival              : y -> martingale residuals from a Cox null:
#                           coxph on the unrelated set, no GRM (--survival_relatedness
#                           unrelated, the primary analysis), or coxme frailty on the
#                           --kinship GRM, as given (frailty, the sensitivity analysis;
#                           or a GRM without --survival_relatedness, when coxme is there);
#                           P from the Breslow risk-set information,
#                           projected on the null covariates.
#                           This is the Cox score test used by SPACox/GATE.
#                           The study term (--study_term, 1 Dec 2026) is in this null:
#                           strata = one baseline per (merged) study group, so the
#                           residuals and the risk sets are within each group;
#                           covariate = the groups' 0/1 indicators among the null
#                           covariates. Every SNP is tested against that null; the
#                           joint-test refit (coxph / Firth) carries the same strata
#                           or indicators; the other form's null tests the lead SNPs.
# ----------------------------------------------------------------------------
`%||%` <- function(a, b) if (is.null(a)) b else a

# Checked again with the global-ancestry columns added (CP-08); the realised list is written as
# "## covariates=" above every results table
if (length(covariates) > 0) check_covariates(pheno, covariates, opt$phenotype)
sumstats_header <- c(covariates = if (length(covariates) > 0) paste(covariates, collapse = ",") else "none")
cov_mat <- if (length(covariates) > 0) {
    m <- as.matrix(pheno[, covariates, with = FALSE]); storage.mode(m) <- "double"; m
} else NULL

# The study term in each form's null (decided 1 Dec 2026): strata = the study groups as Cox strata (crossed with
# --cox_strata when given), covariate = their 0/1 indicators in the covariate matrix. The main form is --study_term;
# with two or more groups the other form is fitted too, for the lead SNPs (the sensitivity analysis). Both on the
# same samples and the same merged groups.
cox_strata_base <- if (opt$model == "survival" && !is.null(opt$cox_strata)) as.character(pheno[[opt$cox_strata]]) else NULL
strata_main <- cox_strata_base; strata_label_main <- opt$cox_strata
study_has_sens <- study_active && study_k > 1
cov_mat_sens <- NULL; strata_sens <- NULL; strata_label_sens <- NULL; sens_fit <- NULL
if (study_has_sens) {
    study_strata_label <- sprintf("%sthe study group (%s, %d groups)", if (!is.null(opt$cox_strata)) paste0(opt$cox_strata, " x ") else "", opt$study_col, study_k)
    if (study_form == "strata") {
        strata_main <- study_main$strata; strata_label_main <- study_strata_label
        cov_mat_sens <- cbind(cov_mat, study_sens$X); strata_sens <- cox_strata_base; strata_label_sens <- opt$cox_strata
    } else {
        keep <- setdiff(colnames(cov_mat), study_main$names)
        cov_mat_sens <- if (length(keep)) cov_mat[, keep, drop = FALSE] else NULL
        strata_sens <- study_sens$strata; strata_label_sens <- study_strata_label
    }
}

# --- the null model: from the cache (--null_model_rds) when it matches, else fitted -------------
# The key names everything the null depends on: the samples (in order), the outcome, the model,
# the covariates, the GRM file's contents, and (30 Nov 2026) the values the null is fitted on: an
# md5 of the outcome, Cox strata and covariate columns of the analysed samples, after the landmark
# and the subsets, so changed event times or covariate values refit instead of reusing a stale null.
# cache_format names the layout of the cached object; a cache written by an older adapter (format 1:
# no values, no fit record) is refitted. 22 chromosome tasks share one cache per stratum x trait; a
# task that finds none (or a stale one) fits and writes it (a temporary file renamed into place, so
# a reader never sees half a file). Format 3 (1 Dec 2026): the key names the study term and the merged study
# groups, and the cache also holds the sensitivity form's null. Format 4 (2 Dec 2026): the key names SPAGRM's inputs
# (--survival_relatedness spagrm), and the cache also holds its sparse GRM, pairwise IBD and null objects.
NULL_CACHE_FORMAT <- 4L
# SPAGRM's inputs, as the key names them: the sparse GRM's cutoff (the GRM itself is the key's kinship md5), and the
# pairwise IBD's source: a table's md5, or the PLINK fileset's paths, sizes and modification times (its .bed can be
# gigabytes: no md5), and the GRAB version
spagrm_key <- if (!identical(opt$survival_relatedness, "spagrm")) NA_character_ else c(
    cutoff = format(opt$spagrm_grm_cutoff), grab = spagrm_version(),
    ibd = if (!is.null(opt$spagrm_ibd)) paste0("table ", unname(tools::md5sum(opt$spagrm_ibd))) else
        paste(vapply(c(".bed", ".bim", ".fam"), function(e) { f <- paste0(opt$spagrm_plink, e); i <- file.info(f)
            paste0(normalizePath(f, mustWork = FALSE), ":", i$size, ":", as.numeric(i$mtime)) }, ""), collapse = ";"))
null_value_cols <- unique(intersect(c(cc_cols, covariates), names(pheno)))
null_values_md5 <- local({
    f <- tempfile(); on.exit(unlink(f))
    con <- file(f, "wb"); serialize(lapply(as.list(pheno[, null_value_cols, with = FALSE]), function(x) x), con); close(con)
    unname(tools::md5sum(f))
})
null_key <- list(cache_format = NULL_CACHE_FORMAT, values_md5 = null_values_md5, value_columns = null_value_cols,
                 samples = common_samples, trait = opt$trait, model = opt$model,
                 outcome = outcome_cols, covariates = covariates %||% character(),
                 kinship = if (!is.null(opt$kinship)) unname(tools::md5sum(opt$kinship)) else NA_character_,
                 allow_unrelated_cox = isTRUE(opt$allow_unrelated_cox),
                 survival_relatedness = opt$survival_relatedness %||% NA_character_,
                 binary_relatedness = opt$binary_relatedness %||% NA_character_,
                 time_origin = if (opt$model == "survival") c(opt$time_origin, if (opt$time_origin == "eoi") opt$eoi_col) else NA_character_,
                 cox_strata = opt$cox_strata %||% NA_character_,
                 factor_covariates = if (length(factor_spec)) paste(names(factor_spec), factor_spec, sep = ":") else character(),
                 study_term = if (study_active) c(study_form, opt$study_col) else "none",
                 study_groups = if (!is.null(study)) paste(names(study$map), study$map, sep = ">", collapse = ";") else NA_character_,
                 spagrm = spagrm_key)
null_ops <- NULL; nullmod <- NULL; null_source <- "fitted"; fit_info <- NULL; spg <- NULL
if (!is.null(opt$null_model_rds) && file.exists(opt$null_model_rds)) {
    cached <- tryCatch(readRDS(opt$null_model_rds), error = function(e) NULL)
    if (!is.null(cached) && identical(cached$key, null_key)) {
        null_ops <- cached$null_ops; nullmod <- cached$nullmod; null_method <- cached$method; fit_info <- cached$fit_info
        sens_fit <- cached$sens
        spg <- cached$spagrm
        null_source <- "loaded"
        cat("  null loaded from", opt$null_model_rds, "\n")
    } else {
        differs <- if (is.null(cached) || !is.list(cached$key)) "unreadable" else
            names(null_key)[!vapply(names(null_key), function(k) identical(null_key[[k]], cached$key[[k]]), NA)]
        cat("  null cache", opt$null_model_rds, "was fitted on other samples or settings: refitting (differs in:",
            paste(differs, collapse = ", "), ")\n")
    }
}

# fit_recorded(expr): the fit's value and every warning it raised, kept instead of printed and lost
# (30 Nov 2026): the warnings go into the convergence verdict, the run counts and the '##' lines
fit_recorded <- function(expr) {
    w <- character()
    val <- withCallingHandlers(expr, warning = function(cond) {
        w <<- c(w, trimws(gsub("\\s+", " ", conditionMessage(cond)))); invokeRestart("muffleWarning") })
    list(value = val, warnings = unique(w))
}
# coxph's "Loglik converged before variable 2 ; coefficient may be infinite": the variable named
name_cox_variables <- function(msg, coef_names) {
    m <- regmatches(msg, regexec("variable\\s+([0-9][0-9 ,]*)", msg))[[1]]
    if (length(m) < 2) return(msg)
    idx <- suppressWarnings(as.integer(strsplit(trimws(m[2]), "[ ,]+")[[1]]))
    idx <- idx[!is.na(idx) & idx >= 1 & idx <= length(coef_names)]
    if (length(idx) == 0) return(msg)
    paste0(msg, " [variable ", paste(idx, collapse = ","), " = ", paste(coef_names[idx], collapse = ", "), "]")
}

if (!is.null(null_ops)) {
    # nothing to fit
} else if (opt$model == "survival") {
    if (!all(c(opt$time_col, opt$event_col) %in% names(pheno))) {
        stop("Survival columns not found: ", opt$time_col, ", ", opt$event_col)
    }
    surv_time  <- as.numeric(pheno[[opt$time_col]])
    surv_event <- as.integer(pheno[[opt$event_col]])
    if (anyNA(surv_time) || anyNA(surv_event)) stop("missing time / event values after the complete-case filter (a bug)")

    if (opt$time_origin == "eoi" && any(surv_time <= 0)) stop("a time <= 0 after the end-of-induction landmark (a bug: landmark_eoi leaves those out)")
    # --cox_strata: a separate baseline hazard per level (strata() in the null; cox_ops by level)
    if (!is.null(opt$cox_strata)) {
        cat("  Cox baseline stratified on", opt$cox_strata, ":", length(unique(cox_strata_base)), "levels (",
            paste(sprintf("%s n=%d", names(table(cox_strata_base)), as.integer(table(cox_strata_base))), collapse = ", "), ")\n")
    }
    has_coxme <- requireNamespace("coxme", quietly = TRUE)
    # With a GRM the Cox null is a frailty model (coxme). Without coxme, refuse rather than drop
    # the relatedness quietly, unless the caller says the samples may be treated as unrelated.
    # SPAGRM (2 Dec 2026) reads the GRM for its sparse GRM, not for the null: coxph on every sample, no frailty.
    frailty_null <- !is.null(kinship) && relatedness_mode != "spagrm"
    if (frailty_null && !has_coxme && !isTRUE(opt$allow_unrelated_cox)) {
        stop("coxme required for a Cox null with a GRM (--kinship): install coxme in the gwas-r env, ",
             "or pass --allow_unrelated_cox to fit the Cox null without the GRM")
    }
    # fit_cox_null(X, strata, strata_label, what): one Cox null on the analysed samples: covariates X (a matrix, or
    # NULL), a baseline hazard per level of strata (NULL: one), coxme with the GRM or coxph without it. The main form
    # of the study term and, for the lead SNPs, the other form (1 Dec 2026) both go through here.
    fit_cox_null <- function(X, strata, strata_label, what = "") {
        surv_df <- data.frame(time = surv_time, event = surv_event)
        if (!is.null(X)) surv_df <- cbind(surv_df, as.data.frame(X))
        cov_str <- if (!is.null(X) && ncol(X) > 0) paste("+", paste(colnames(X), collapse = " + ")) else ""
        if (!is.null(strata)) {
            surv_df$cox_strata_level <- strata
            cov_str <- paste(cov_str, "+ strata(cox_strata_level)")
        }
        if (frailty_null && has_coxme) {
            # The frailty covariance is the --kinship matrix as given (30 Nov 2026). KINSHIP is
            # cohort.pcrelate.grm.rds, already the GRM (2 x kinship, bin/genesis_pcair_pcrelate.R); it used
            # to be doubled again here, so the frailty variance printed was per 4 x kinship. The fit is the
            # same either way (only the variance's scale moves); the variance is now per unit of the GRM, as
            # in the GENESIS nulls. Ties: Breslow, passed explicitly (coxme's default is Efron), so the null
            # agrees with cox_ops' Breslow risk-set information and with the coxph null.
            K <- as.matrix(kinship)
            dimnames(K) <- list(common_samples, common_samples)
            surv_df$sample_id <- common_samples
            f_me <- as.formula(paste("Surv(time, event) ~ 1", cov_str, "+ (1 | sample_id)"))
            ff <- fit_recorded(coxme::coxme(f_me, data = surv_df, ties = "breslow",
                                            varlist = coxme::coxmeMlist(list(K), rescale = FALSE)))
            cox_null <- ff$value
            eta <- as.numeric(cox_null$linear.predictor)   # fixed effects + frailty
            tau <- as.numeric(coxme::VarCorr(cox_null)[[1]])[1]
            cat("  ", what, "Fitted Cox MIXED model (coxme; frailty on the GRM as given, Breslow ties)\n", sep = "")
            null_method <- "Cox mixed model (coxme, frailty on the GRM as given (2 x kinship), Breslow ties)"
            cat("    Frailty variance (per unit of the GRM):", signif(tau, 4), "\n")
            # coxme keeps no single convergence flag: judged by the warnings it raised
            conv <- !any(grepl("converge|iteration", ff$warnings, ignore.case = TRUE))
            fit_info <- list(converged = conv, how = "coxme: no convergence warning", warnings = ff$warnings, frailty_variance = tau)
            if (!conv) fit_info$how <- "coxme: a convergence warning"
        } else {
            if (frailty_null) {
                cat("  WARNING: --allow_unrelated_cox and no coxme: the Cox null is fitted WITHOUT the GRM\n")
            }
            f_null <- as.formula(paste("Surv(time, event) ~ 1", cov_str))
            ff <- fit_recorded(coxph(f_null, data = surv_df, ties = "breslow"))
            cox_null <- ff$value
            eta <- as.numeric(cox_null$linear.predictors)
            cat("  ", what, "Fitted Cox proportional hazards model (Breslow ties)\n", sep = "")
            null_method <- if (relatedness_mode == "spagrm") "Cox proportional hazards (Breslow ties), every sample, relatives kept, no frailty (the GRM enters SPAGRM's P_TOTAL, not the null)"
                else if (is.null(kinship)) "Cox proportional hazards (Breslow ties), no GRM" else
                "Cox proportional hazards (Breslow ties), GRM NOT used (--allow_unrelated_cox, no coxme)"
            # converged: coxph iterated fewer times than its maximum and did not say it ran out of iterations
            it_max <- coxph.control()$iter.max
            n_coef <- length(coef(cox_null))
            conv <- n_coef == 0 || ((cox_null$iter %||% 0) < it_max && !any(grepl("Ran out of iterations|did not converge", ff$warnings)))
            fit_info <- list(converged = conv, warnings = vapply(ff$warnings, name_cox_variables, "", coef_names = names(coef(cox_null)), USE.NAMES = FALSE),
                             how = if (n_coef == 0) "coxph: no coefficient to iterate" else sprintf("coxph: %d iteration(s) of at most %d", cox_null$iter %||% 0L, it_max),
                             frailty_variance = NA_real_)
        }
        if (!is.null(strata_label)) null_method <- paste0(null_method, ", baseline stratified on ", strata_label)
        ops <- cox_ops(surv_time, surv_event, eta, X, strata = strata)
        list(null_ops = ops, method = null_method, fit_info = fit_info,
             nullmod = list(type = "cox", model = cox_null, martingale = ops$PY, n_events = sum(surv_event == 1)))
    }
    main_fit <- fit_cox_null(cov_mat, strata_main, strata_label_main)
    null_ops <- main_fit$null_ops; nullmod <- main_fit$nullmod; null_method <- main_fit$method; fit_info <- main_fit$fit_info
    cat("  Events:", nullmod$n_events, "| Martingale residual range:",
        paste(signif(range(null_ops$PY), 3), collapse = " to "), "\n")
    if (study_has_sens) sens_fit <- fit_cox_null(cov_mat_sens, strata_sens, strata_label_sens,
                                                 what = sprintf("sensitivity form of the study term (%s), for the lead SNPs: ", study_sens_form))

} else {
    # GWASTools reserves an annotation column named "sex" for the values M / F (ScanAnnotationDataFrame's validity check),
    # so the study's numeric sex covariate (0 / 1, CP-08) stopped every binary and quantitative null (found 2 Dec 2026): in
    # GENESIS's annotation only, that column is named sex_covariate; the model is the same
    ann_cols <- c(opt$trait, covariates)
    ann_names <- ifelse(ann_cols == "sex", "sex_covariate", ann_cols)
    if (anyDuplicated(ann_names)) stop("covariate names clash once 'sex' is renamed sex_covariate for GENESIS: ", paste(ann_cols, collapse = ", "))
    ann <- as.data.frame(pheno[, ann_cols, with = FALSE]); names(ann) <- ann_names
    scanAnnot <- ScanAnnotationDataFrame(data.frame(scanID = common_samples, ann, check.names = FALSE))
    fam <- if (opt$model == "binary") binomial(link = "logit") else gaussian()
    ff <- fit_recorded(fitNullModel(
        scanAnnot,
        outcome = ann_names[1],
        covars = if (length(covariates)) ann_names[-1] else NULL,
        cov.mat = kinship,
        family = fam,
        verbose = opt$verbose
    ))
    nullmod <- ff$value
    # GENESIS reports its own convergence (fitNullModel's 'converged'); absent, it is not judged here
    conv <- if (is.null(nullmod$converged)) NA else isTRUE(nullmod$converged)
    fit_info <- list(converged = conv, warnings = ff$warnings, frailty_variance = NA_real_,
                     how = if (is.na(conv)) "GENESIS: no 'converged' in the null model" else paste0("GENESIS: converged = ", conv))
    null_method <- sprintf("GENESIS %s mixed model%s", if (opt$model == "binary") "logistic" else "linear",
                           if (is.null(kinship)) ", no GRM" else " with the GRM")
    cat("  Fitted", if (opt$model == "binary") "logistic" else "linear",
        "mixed model (GENESIS", if (is.null(kinship)) "- no kinship)" else "with kinship)", "\n")
    null_ops <- genesis_ops(nullmod, n_samples)
}
# --- the 1-df corrections, the joint refit and the validity floor (30 Nov 2026) --------------------
# Built from the null (fitted or loaded) and the analysed samples' data; nothing here is cached.
# docs/methods/SPA_CORRECTION.md: each reported p comes from exactly one method.
outcome_events <- if (opt$model == "survival") as.integer(pheno[[opt$event_col]]) else
    if (opt$model == "binary") as.integer(pheno[[opt$trait]]) else NULL
has_grm <- !is.null(kinship) && relatedness_mode != "spagrm" && !(opt$model == "survival" && !requireNamespace("coxme", quietly = TRUE))
spagrm_on <- relatedness_mode == "spagrm"
# SPAGRM (--survival_relatedness spagrm, 2 Dec 2026; bin/spagrm.R): the analysed samples' sparse GRM (pairs of --kinship
# above --spagrm_grm_cutoff), the pairwise IBD probabilities of its related pairs (GRAB::getPairwiseIBD on --spagrm_plink,
# or --spagrm_ibd), and GRAB's null objects from the Cox residuals (the main form's null and, with a study-term
# sensitivity, the other form's); built when the null is fitted, kept in the null cache with it. Anything missing (a
# related pair without IBD, a related sample not in the PLINK fileset) is adapter_relatedness FAIL, and the task stops.
if (spagrm_on) {
    fail_spg <- function(msg) {
        qc_assert("adapter_relatedness", FALSE, n = n_samples, message = paste0(qc_where, ": survival, spagrm: ", msg))
        stop(msg, call. = FALSE)
    }
    if (is.null(spg)) {
        t_spg <- Sys.time()
        sg <- tryCatch(spagrm_sparse_grm(kinship, common_samples, opt$spagrm_grm_cutoff), error = function(e) fail_spg(conditionMessage(e)))
        fams <- spagrm_families(sg)
        ibd <- if (fams$n_pairs == 0) data.table(ID1 = character(), ID2 = character(), pa = numeric(), pb = numeric(), pc = numeric())
               else if (!is.null(opt$spagrm_ibd)) tryCatch(read_spagrm_ibd(opt$spagrm_ibd), error = function(e) fail_spg(conditionMessage(e)))
               else tryCatch(spagrm_ibd_from_plink(opt$spagrm_plink, sg, common_samples), error = function(e) fail_spg(paste("pairwise IBD:", conditionMessage(e))))
        miss <- spagrm_pairs_missing(sg, ibd)
        if (length(miss)) fail_spg(sprintf("%d of the %d related pair(s) (GRM > %s) have no pairwise IBD row in %s, e.g. %s", length(miss), fams$n_pairs,
                                           format(opt$spagrm_grm_cutoff), basename(opt$spagrm_ibd %||% opt$spagrm_plink), miss[1]))
        ibd_src <- if (fams$n_pairs == 0) "none needed (no related pair)" else if (!is.null(opt$spagrm_ibd)) paste("the table", basename(opt$spagrm_ibd)) else
            sprintf("GRAB::getPairwiseIBD on %s (%d autosomal markers, MAF > 0.01 among the analysed samples)", basename(opt$spagrm_plink), attr(ibd, "markers"))
        nulls <- tryCatch(list(main = spagrm_null(null_ops$PY, common_samples, sg, ibd),
                               sens = if (!is.null(sens_fit)) spagrm_null(sens_fit$null_ops$PY, common_samples, sg, ibd)),
                          error = function(e) fail_spg(paste("GRAB::SPAGRM.NullModel:", conditionMessage(e))))
        spg <- list(sg = sg, ibd = ibd, fam = fams, main = nulls$main, sens = nulls$sens, ibd_source = ibd_src,
                    ibd_warnings = attr(ibd, "warnings") %||% character(), grab = spagrm_version())
        cat(sprintf("  SPAGRM inputs (%.1f s): %s; pairwise IBD: %s\n", as.numeric(difftime(Sys.time(), t_spg, units = "secs")),
                    spagrm_family_line(fams), ibd_src))
        for (w in spg$ibd_warnings) cat("  NOTE (GRAB::getPairwiseIBD):", w, "\n")
    }
    spagrm_cutoff <- if (opt$spa_method == "none") Inf else opt$spa_cutoff
    qc_assert("adapter_relatedness", TRUE, n = n_samples,
              message = sprintf("%s: survival, spagrm: Cox (coxph) on every sample (%d), relatives kept, no frailty; P_TOTAL by SPAGRM (GRAB %s): sparse GRM of %s above %s: %s; pairwise IBD: %s; the Tractor terms not tested",
                                qc_where, n_samples, spg$grab, basename(opt$kinship), format(opt$spagrm_grm_cutoff), spagrm_family_line(spg$fam), spg$ibd_source))
}
spa_method <- if (opt$model == "survival") opt$spa_method else if (opt$model == "binary" && opt$spa_method != "none") "bernoulli" else "none"
# build_assoc_opts(ops, X, strata): one null's saddlepoint and refit settings. X and strata are that null's: the
# Cox strata (the study groups under --study_term strata) enter the empirical saddlepoint (one residual CGF per
# stratum, stratum indicators in the projection) and the refit (strata() in coxph / Firth); the study indicators
# (--study_term covariate) enter through X. The retrospective saddlepoint takes the residuals as they are.
# exact_spec_for(X, strata): the exact refit of the screened variants (the layered rule, 10 Dec 2026; bin/tractor_model.R
# exact_result), with this null's covariates X and Cox strata, on the same samples, outcome and time origin as the null:
#   survival, no GRM in the null        coxph (Breslow ties); Firth below --firth_events_min carrier events or when ML fails
#   survival, frailty on the GRM        coxme with the same frailty on the same GRM (re-estimated with the variant's terms)
#   survival, SPAGRM                    off: the relatives are kept without a frailty, so a coxph refit would treat them as
#                                       independent (SPAGRM's P_TOTAL is the test of record there)
#   binary, no GRM                      glm (Firth as for survival, counting cases)
#   binary, the GRM (logistic mixed)    screened but not refitted: no per-variant logistic mixed-model refit is available here
#   quantitative, no GRM / the GRM      lm / the one-step estimate itself (for a linear model it IS the GLS estimate)
# With REFIT_SCREEN_P = 0 nothing is refitted, so no specification (and no dense copy of the GRM) is built. The frailty
# route's dense GRM is built once (exact_grm()) and shared by the main null's and the sensitivity null's specification:
# R copies a matrix only when one of its holders changes it, and neither does (11 Dec 2026: before, two n x n copies).
# The 'why' texts end up in REFIT_METHOD: no quote marks in them (read.table takes an apostrophe for a quote).
exact_K <- NULL
exact_grm <- function() {
    if (is.null(exact_K)) {
        K <- as.matrix(kinship); dimnames(K) <- list(common_samples, common_samples)      # the null's frailty covariance, as given
        exact_K <<- K
    }
    exact_K
}
exact_spec_for <- function(X, strata) {
    if (opt$refit_screen_p <= 0) return(list(type = "off", why = "REFIT_SCREEN_P = 0"))
    if (spagrm_on) return(list(type = "off", why = paste("SURVIVAL_RELATEDNESS=spagrm: relatives are kept without a frailty, so a coxph refit",
                                                          "would treat them as independent; P_TOTAL from SPAGRM is the test of this table")))
    if (opt$model == "survival") {
        base <- list(time = as.numeric(pheno[[opt$time_col]]), event = outcome_events, strata = strata, X = X)
        if (!has_grm) return(c(list(type = "cox"), base))
        return(c(list(type = "coxme", K = exact_grm(), ids = common_samples), base))
    }
    if (opt$model == "binary") {
        if (has_grm) return(list(type = "none", why = paste("the null is the GENESIS logistic mixed model with the GRM: there is no per-variant",
                                                             "logistic mixed-model refit here, so BETA_<anc> stays the one-step screen estimate")))
        return(list(type = "binary", y = outcome_events, X = X))
    }
    if (!is.null(kinship)) return(list(type = "gls"))
    list(type = "gaussian", y = as.numeric(pheno[[opt$trait]]), X = X)
}
build_assoc_opts <- function(ops, X, strata) {
    spa <- NULL
    if (spa_method != "none" && !spagrm_on) {
        mu_null <- NULL
        if (spa_method == "bernoulli") {
            # The Bernoulli probabilities of the null (2 Dec 2026, checked against GENESIS 2.40.0): a logistic regression's
            # fit$fitted.values are the probabilities, but a logistic MIXED model's (with the GRM) are X beta on the logit
            # scale, and its fit$linear.predictor is X beta + the random effects: mu = expit(linear predictor), the fitted
            # probabilities given the random effects, as SAIGE's mu. Before, the logit-scale values were taken for
            # probabilities and the GRM route stopped (NaN) or erred.
            lp_null <- nullmod$fit$linear.predictor
            mu_null <- if (!is.null(lp_null)) stats::plogis(as.numeric(lp_null)) else as.numeric(nullmod$fit$fitted.values %||% nullmod$fitted.values %||% numeric(0))
            if (length(mu_null) != n_samples) stop("binary SPA: the GENESIS null model has no fitted values for the ", n_samples,
                                                   " samples (fit$fitted.values); rerun with --spa_method none, or update GENESIS")
            if (anyNA(mu_null) || any(mu_null <= 0 | mu_null >= 1))
                stop("binary SPA: the GENESIS null model's fitted values are not probabilities (", paste(signif(range(mu_null), 3), collapse = " to "),
                     "): rerun with --spa_method none, or check the GENESIS version")
        }
        spa <- spa_prepare(spa_method, resid = ops$PY, X = X, strata = strata, mu = mu_null, cutoff = opt$spa_cutoff)
    }
    # The joint refit needs the null without a GRM (coxph / glm): with a GRM (coxme, or GENESIS with --kinship) there
    # is none, and P_JOINT stays the score test (P_JOINT_METHOD says so)
    refit <- NULL
    if (opt$joint_refit_p > 0 && opt$assoc_model == "tractor" && !has_grm && !spagrm_on && opt$model %in% c("survival", "binary")) {
        refit <- if (opt$model == "survival") list(type = "cox", time = as.numeric(pheno[[opt$time_col]]), event = outcome_events,
                                                   strata = strata, X = X)
                 else list(type = "binary", y = outcome_events, X = X)
    }
    exact <- exact_spec_for(X, strata)
    list(spa = spa, refit = refit, exact = exact,
         opts = test_opts(spa = spa, refit = refit, refit_p = opt$joint_refit_p, firth_events = opt$firth_events_min,
                          events = outcome_events, floor_mac = opt$valid_mac_min, floor_events = opt$valid_events_min,
                          assoc_model = opt$assoc_model, total_only = spagrm_on,
                          exact = exact, exact_p = opt$refit_screen_p, exact_ph = opt$model == "survival"))
}
ao_main <- build_assoc_opts(null_ops, cov_mat, strata_main)
spa_obj <- ao_main$spa; refit_data <- ao_main$refit; assoc_opts <- ao_main$opts; exact_main <- ao_main$exact
assoc_opts_sens <- if (study_has_sens) build_assoc_opts(sens_fit$null_ops, cov_mat_sens, strata_sens)$opts else NULL
spa_note <- switch(spa_method,
    retrospective = "retrospective SPA (SPAmix-local: residuals fixed, each background's dose Binomial(hapcount, background ALT frequency), given each background's allele count: double saddlepoint)",
    empirical = "empirical SPA (SPACox: residuals i.i.d. from their empirical distribution per Cox stratum, genotype projected on the covariates)",
    bernoulli = "fastSPA (Bernoulli null fitted probabilities, genotype projected on the covariates; z from the model variance)",
    none = "none: normal approximation")
# SPAGRM (--survival_relatedness spagrm, 2 Dec 2026): P_TOTAL is SPAGRM's (GRAB), whatever SPA_METHOD says (none: its normal
# approximation throughout); the Tractor terms are not tested, said in '## tractor_terms=' and in the machine-readable
# '## P_JOINT=not tested ...' line, from which a reader that picks a P column takes P_TOTAL (bin/sumstats_io.R)
spagrm_note <- if (spagrm_on) sprintf(paste(
    "SPAGRM (Xu et al. 2025, PMID 39915470; R package GRAB %s) for P_TOTAL: the Cox model's martingale residuals fixed, each variant's",
    "total dose random, the genotypes of relatives dependent (the sparse GRM of %s above %s, the pairwise IBD probabilities; a",
    "family of three or more through its Chow-Liu tree), its saddlepoint for |z| >= %s, its normal approximation below%s;",
    "P_TOTAL_NORMAL = the normal p of BETA_TOTAL / SE_TOTAL from the Cox information, which treats the relatives as independent",
    "(diagnostic only); SPA_METHOD=%s does not apply"), spg$grab, basename(opt$kinship), format(opt$spagrm_grm_cutoff), format(opt$spa_cutoff),
    if (opt$spa_method == "none") " (SPA_METHOD=none: the normal approximation throughout)" else "", opt$spa_method) else NULL
correction_header <- c(
    assoc_model = if (opt$assoc_model == "standard") "standard (total dose + covariates; no local-ancestry term)" else
        "tractor (local-ancestry terms + one dose per ancestry; and the total-dose test)",
    spa = if (spagrm_on) spagrm_note else if (spa_method == "none") spa_note else sprintf("%s for |z| >= %s, its normal approximation below; P_*_NORMAL = the model-based normal p (diagnostic only)%s",
                                                          spa_note, format(opt$spa_cutoff), if (has_grm) "; the CGF ignores the GRM (relatedness enters only through the null)" else ""),
    if (opt$assoc_model == "tractor" && spagrm_on) c(
        p_joint = "not tested (SURVIVAL_RELATEDNESS=spagrm: SPAGRM tests one genotype per variant; ## tractor_terms=)",
        tractor_terms = paste("NA under SURVIVAL_RELATEDNESS=spagrm: SPAGRM (PMID 39915470) tests one genotype per variant, here the total dose",
                              "(P_TOTAL); the Tractor terms (BETA / SE / Z / P_<anc> and their _NORMAL, SE_P_, EV_CARRIER_ and TESTABLE_ columns,",
                              "P_JOINT, P_HET, I2) have no published SPAGRM form, so they are not tested rather than tested with a correction",
                              "that treats relatives as independent; MAC_<anc> and EAF_<anc> are descriptive and kept"),
        P_JOINT = "not tested (SURVIVAL_RELATEDNESS=spagrm: the Tractor terms are NA, ## tractor_terms=); P_TOTAL is this table's test")
    else if (opt$assoc_model == "tractor") c(p_joint = if (!is.null(refit_data))
        sprintf("score test; below %s (two or more dose terms) replaced by the likelihood-ratio refit (%s; Firth when a tested background has < %d %s among minor-allele carriers or the ML fit fails); one dose term: its 1-df p; P_JOINT_ACAT = Cauchy combination of the P_<anc>, a cross-check only",
                format(opt$joint_refit_p), if (opt$model == "survival") "coxph" else "glm", opt$firth_events_min, if (opt$model == "survival") "events" else "cases")
        else sprintf("score test (no likelihood-ratio refit: %s); one dose term: its 1-df p; P_JOINT_ACAT = Cauchy combination of the P_<anc>, a cross-check only",
                     if (opt$joint_refit_p == 0) "--joint_refit_p 0" else if (has_grm) "the null has a GRM" else "quantitative trait")),
    validity_floor = sprintf("TESTABLE_* = 1 when MAC >= %d%s; flags only, no p-value is changed", opt$valid_mac_min,
                             if (!is.null(outcome_events)) sprintf(" and >= %d expected %s among the minor-allele carriers (carriers x %s / N; the observed count is EV_CARRIER_*)",
                                                                    opt$valid_events_min, if (opt$model == "survival") "events" else "cases",
                                                                    if (opt$model == "survival") "events" else "cases") else ""))
cat("  Association model:", correction_header[["assoc_model"]], "\n  1-df tests:", correction_header[["spa"]], "\n")
if (opt$assoc_model == "tractor") cat("  Joint test:", correction_header[["p_joint"]], "\n")
# '## exact_refit=': the layered rule in words (10 Dec 2026): what screens, from which p a variant is refitted, with which fit
exact_fit_words <- switch(exact_main$type,
    cox = sprintf("coxph with the null's covariates, Cox strata and time origin, Breslow ties (Firth-penalized when a tested background has < %d events among its minor-allele carriers, or the ML fit fails or diverges; on a Firth fit each P_<anc>_EXACT / P_TOTAL_EXACT is the penalized likelihood-ratio test of that dose); P_PH_* from survival::cox.zph", opt$firth_events_min),
    coxme = "coxme with the null's frailty on the GRM (re-estimated with the variant's terms), covariates, Cox strata and time origin, Breslow ties; no Firth exists for coxme; a fit that warns is kept, the warning in REFIT_METHOD (n_exact_warned); P_PH_* NA (cox.zph is not defined for a coxme fit)",
    binary = sprintf("glm (logistic) with the null's covariates (Firth-penalized when a tested background has < %d cases among its minor-allele carriers, or the ML fit fails or diverges; on a Firth fit each P_<anc>_EXACT / P_TOTAL_EXACT is the penalized likelihood-ratio test of that dose)", opt$firth_events_min),
    gaussian = "lm with the null's covariates (for a linear model the one-step estimate already equals least squares; P_JOINT_LRT_EXACT is the F test)",
    gls = "none needed: with the linear mixed model of the GRM the one-step estimate IS the GLS estimate given the variance components of the null, so it is copied",
    none = paste("none:", exact_main$why), off = paste("none:", exact_main$why))
exact_note <- if (opt$refit_screen_p <= 0) "off (REFIT_SCREEN_P=0): the *_EXACT, P_PH_* and REFIT_* columns are NA, REFIT_METHOD says off" else
    sprintf(paste("layered: every variant is screened with its calibrated p-values (%s); one whose smallest is",
                  "below %s is refitted exactly: %s. The exact estimates are in %s; NA otherwise, REFIT_METHOD says why.",
                  "95%% CI = BETA_EXACT +/- 1.96 SE_EXACT (Wald; at the penalized estimate on a Firth row).",
                  "The one-step BETA_<anc> / BETA_TOTAL and every p-value of the screen are unchanged"),
            if (opt$assoc_model == "standard") "P_TOTAL" else "P_TOTAL, P_<anc>, P_JOINT_ACAT, and P_JOINT when it is the likelihood-ratio refit",
            format(opt$refit_screen_p), exact_fit_words,
            if (opt$assoc_model == "standard") paste0("BETA_/SE_/P_TOTAL_EXACT (the total dose; Wald, or penalized LR on a Firth fit)", if (opt$model == "survival") ", P_PH_TOTAL (cox.zph)" else "")
            else paste0("BETA_/SE_/P_<anc>_EXACT (Wald, or penalized LR on a Firth fit), BETA_/SE_/P_TOTAL_EXACT (the total dose, no local-ancestry term), P_JOINT_LRT_EXACT",
                        " (likelihood ratio, dose terms given local ancestry), P_HET_EXACT (Wald Q of the exact betas with their covariance, k-1 df)",
                        if (opt$model == "survival") ", P_PH_<anc> / P_PH_TOTAL / P_PH_GLOBAL (cox.zph)" else ""))
cat("  Exact refit:", exact_note, "\n")

if (null_source == "fitted" && !is.null(opt$null_model_rds)) {
    tmp <- paste0(opt$null_model_rds, ".tmp.", Sys.getpid())
    dir.create(dirname(opt$null_model_rds), recursive = TRUE, showWarnings = FALSE)
    saveRDS(list(key = null_key, null_ops = null_ops, nullmod = nullmod, method = null_method, fit_info = fit_info, sens = sens_fit, spagrm = spg), tmp)
    file.rename(tmp, opt$null_model_rds)
    cat("  null saved to", opt$null_model_rds, "\n")
}

# The null fit's convergence and warnings (30 Nov 2026), fitted here or loaded with the cache: filed
# as the verdict adapter_null_converged (the combine step's gate requires it: a FAIL stops the
# pooling until QC_GATE_OVERRIDE=adapter_null_converged), printed, and kept in the run counts and
# the '##' lines, instead of the warnings being printed once and lost
null_warnings <- fit_info$warnings %||% character()
for (w in null_warnings) cat("  WARNING (null fit):", w, "\n")
qc_assert("adapter_null_converged", verdict = if (is.na(fit_info$converged)) "INFO" else if (fit_info$converged) "PASS" else "FAIL",
          n = length(null_ops$PY),
          message = sprintf("%s: %s; %s (%s); %s", qc_where, null_method, if (isTRUE(fit_info$converged)) "converged" else if (is.na(fit_info$converged)) "convergence not reported" else "NOT converged",
                            fit_info$how, if (length(null_warnings)) paste("warnings:", paste(null_warnings, collapse = " | ")) else "no warnings"))
run_counts$null_converged   <- fit_info$converged
run_counts$null_warnings    <- if (length(null_warnings)) paste(null_warnings, collapse = " | ") else "none"
run_counts$frailty_variance <- fit_info$frailty_variance %||% NA_real_

# The study term (decided 1 Dec 2026), in words: '## study_term=' (the main form, and the sensitivity form fitted for
# the lead SNPs) and '## study_groups=' (the groups the model used, with their samples and events, and the merges)
# above every survival table, the same on every chromosome (the same samples); the verdict adapter_study_term (the
# combine step's gate requires it: INFO for a binary or quantitative trait, without a study term, or when it is a
# no-op; PASS with the groups; FAIL, filed above, when a merge could not be made); the run counts.
sens_warnings <- sens_fit$fit_info$warnings %||% character()
for (w in sens_warnings) cat("  WARNING (sensitivity null fit, the ", study_sens_form, " form): ", w, "\n", sep = "")
study_header <- NULL
if (opt$model == "survival") {
    study_header <- if (!study_active) c(study_term = "none: no study term (--study_term none: COX_STUDY_TERM=none, or not given)",
                                         study_groups = "not used (no study term)")
    else c(study_term = if (study_k <= 1)
               sprintf("%s on %s: a no-op here, one study group among the analysed samples (%s%s): nothing to stratify on or adjust for, no sensitivity fit",
                       study_form, opt$study_col, study$groups$group, if (nrow(study$log)) ", after merging" else "")
           else if (study_form == "strata")
               sprintf(paste("strata (the main model, decided 1 Dec 2026): Cox stratified on %s, a baseline hazard per study group and one SNP effect",
                             "from all of them; sensitivity, for the lead SNPs (study_term_sensitivity.tsv): %s as a factor covariate (reference: the",
                             "largest group)"), opt$study_col, opt$study_col)
           else sprintf(paste("covariate (the main model): %s as a factor covariate (reference: the largest group, named in ## study_groups=; its",
                              "0/1 indicators in ## covariates=), which assumes the hazard ratio between two study groups is the same at every",
                              "follow-up time; sensitivity, for the lead SNPs (study_term_sensitivity.tsv): Cox stratified on %s, a baseline hazard",
                              "per study group"), opt$study_col, opt$study_col),
           study_groups = study_groups_line(study, if (study_form == "covariate" && study_k > 1) study_main$ref))
}
qc_assert("adapter_study_term", verdict = if (study_active && study_k > 1) "PASS" else "INFO", n = n_samples,
          message = paste0(qc_where, ": ", if (opt$model != "survival") paste(opt$model, "trait: no study term (survival traits only)")
                           else if (!study_active) "survival, no study term (--study_term none)"
                           else paste0("--study_term ", study_form, " on ", opt$study_col, if (study_k <= 1) " (a no-op: one study group)" else "", ": ",
                                       study_groups_line(study), if (study_has_sens) paste0("; sensitivity (", study_sens_form, ") null ",
                                       if (isTRUE(sens_fit$fit_info$converged)) "converged" else "NOT converged",
                                       if (length(sens_warnings)) paste0(", warnings: ", paste(sens_warnings, collapse = " | ")) else "") else "")))
run_counts$study_term     <- if (!study_active) "none" else if (study_k <= 1) paste0(study_form, "_noop") else study_form
run_counts$n_study_groups <- if (study_active) study_k else NA_integer_
run_counts$n_study_merges <- if (study_active) nrow(study$log) else NA_integer_

# How a survival table handled relatives (decisions GW-11, RL-1, auto), which model and why: '## relatedness='. The
# share is the analysis's (step 1a's decision table), the same on every chromosome of a stratum; the pooled file keeps
# one line per stratum when they differ. The frailty route says what it lacks (no refit; the CGF ignores relatedness).
frailty_lacks <- "no joint-test refit, and the saddlepoint's CGF ignores the relatedness (SPAGRM, PMID 39915470, is the published route if many relatives must stay: SURVIVAL_RELATEDNESS=spagrm)"
rel_seed <- if (!is.null(rel_decision)) rel_decision$meta[["seed"]] %||% NA_character_ else NA_character_
rel_why_short <- if (is.null(rel_why)) NULL else sub(": the primary model is .*$", "", rel_why)      # the share; the model follows
relatedness_header <- if (opt$model == "survival") c(relatedness = switch(relatedness_mode,
    unrelated = sprintf(paste("unrelated (%s): Cox (coxph) on this analysis's unrelated set %s: of each pair with kinship > %s (%s) one sample was",
                              "removed before any fit, among this analysis's candidates, without the phenotypes%s; no GRM in the null"),
                        if (is.null(rel_why_short)) "SURVIVAL_RELATEDNESS=unrelated" else rel_why_short,
                        basename(opt$unrelated_keep), format(opt$unrelated_kin_thresh), kin_degree_label(opt$unrelated_kin_thresh),
                        if (is.na(rel_seed)) "" else paste0(" (ties: the lower call rate, then the seeded random pick, seed ", rel_seed, ")")),
    frailty = sprintf("frailty (%s): Cox mixed model (coxme) with a frailty on the GRM, every sample, relatives kept; %s",
                      if (is.null(rel_why_short)) "SURVIVAL_RELATEDNESS=frailty" else rel_why_short, frailty_lacks),
    spagrm = sprintf(paste("spagrm (SURVIVAL_RELATEDNESS=spagrm): Cox (coxph) on every sample, relatives kept, no frailty; P_TOTAL by SPAGRM",
                           "(GRAB %s) on the sparse GRM of %s above %s (%s) and the pairwise IBD probabilities (%s); no joint-test refit,",
                           "the Tractor terms not tested (## tractor_terms=)"),
                     spg$grab, basename(opt$kinship), format(opt$spagrm_grm_cutoff), spagrm_family_line(spg$fam), spg$ibd_source),
    as_given = if (has_grm) "frailty on the GRM (coxme), every sample, relatives kept (--survival_relatedness not given)"
               else if (!is.null(kinship)) "none: every sample, relatives kept, Cox WITHOUT the GRM (--allow_unrelated_cox, coxme not installed; --survival_relatedness not given)"
               else "none: every sample as given, no GRM and no unrelated set (--survival_relatedness not given)"))
# A binary table with --binary_relatedness (2 Dec 2026): the same line, the model's word first (unrelated, grm)
if (rel_is_binary) relatedness_header <- c(relatedness = switch(relatedness_mode,
    unrelated = sprintf(paste("unrelated (%s): logistic regression (the GENESIS null without the GRM) on this analysis's unrelated set %s: of each pair",
                              "with kinship > %s (%s) one sample was removed before any fit, among this analysis's candidates, without the phenotypes%s;",
                              "no GRM in the null, so the fastSPA saddlepoint and the joint-test refit apply"),
                        if (is.null(rel_why_short)) "BINARY_RELATEDNESS=unrelated" else rel_why_short,
                        basename(opt$unrelated_keep), format(opt$unrelated_kin_thresh), kin_degree_label(opt$unrelated_kin_thresh),
                        if (is.na(rel_seed)) "" else paste0(" (ties: the lower call rate, then the seeded random pick, seed ", rel_seed, ")")),
    grm = sprintf("grm (%s): the GENESIS logistic mixed model with the GRM, every sample, relatives kept; %s",
                  if (is.null(rel_why_short)) "BINARY_RELATEDNESS=grm" else rel_why_short, grm_lacks)))
# "## key=value" lines above every results table (CP-19, docs/SUMSTATS_SCHEMA.md): the same on every
# chromosome of a stratum x trait, so the combine step keeps them once
sumstats_header <- c(stratum = opt$stratum %||% "none", trait = opt$trait, model = opt$model, n = n_samples,
                     if (!is.na(event_key)) setNames(as.character(n_events_model), event_key),
                     method = if (spagrm_on) paste0("total-dose 1-df test by SPAGRM, relatives kept ", if (opt$assoc_model == "tractor") "(the Tractor terms not tested: ## tractor_terms=)" else "(standard model)",
                                                    "; null: ", null_method)
                              else if (opt$assoc_model == "standard") paste("standard GWAS: total-dose 1-df score test, no local-ancestry term; null:", null_method)
                              else paste("Tractor-GENESIS conditional score test (dose terms given local ancestry)",
                                         "+ total-dose 1-df score test; null:", null_method),
                     if (opt$model == "survival") c(time_origin = if (opt$time_origin == "eoi")
                         paste0("end_of_induction (", opt$time_col, " - ", opt$eoi_col, "; left out: ", landmark_note, ")") else "diagnosis"),
                     if (length(null_warnings)) c(null_warnings = paste(null_warnings, collapse = " | ")),
                     if (!is.null(opt$sample_subset)) c(sample_subset = opt$sample_subset),
                     excl_header,           # every table, with a list (2 Dec 2026): the owner's sample exclusions (EXCLUDE_SAMPLES)
                     het_header,            # every table (QC-3, 1 Dec 2026): the heterozygosity outliers left out, or kept
                     if (!is.null(variant_keep)) c(variant_include = paste0(basename(opt$variant_include), " (", length(variant_keep), " listed)")),
                     sumstats_header,
                     if (!is.null(factor_header)) c(factor_covariates = factor_header),
                     correction_header,     # last, so the lines above keep their places (30 Nov 2026)
                     relatedness_header,    # survival tables only (1 Dec 2026), after them
                     study_header,          # survival tables only (the study term, 1 Dec 2026)
                     c(exact_refit = exact_note))   # the layered rule (10 Dec 2026), last, so every line above keeps its place

# Samples the null model was fitted on: must be the complete cases counted above, or the score
# test would pair residuals with the wrong genotype rows
model_n <- length(null_ops$PY)
acct("model_n", n_samples, model_n, paste(opt$model, "null model"))
qc_assert("adapter_model_n", model_n == n_null, n = model_n,
          message = sprintf("%s: null model on %d samples; %d complete cases", qc_where, model_n, n_null))

# Save null model (per task; with --null_model_rds the shared cache holds it instead)
if (is.null(opt$null_model_rds)) saveRDS(nullmod, paste0(opt$output_prefix, ".null_model.rds"))

# ============================================================================
# Run Association Tests
# ============================================================================
cat("\nRunning association tests...\n")
cat("  Chunk size:", opt$chunk_size, "| read mode:", opt$read_mode, "\n")

# Chunks of --chunk_size variants, tested in parallel by forked workers (--threads); each worker
# returns its rows and per-variant status, bound in chunk order, so the result does not depend on
# the number of threads (tests/test_chassis.sh compares --threads 1 and 4).
start_time <- Sys.time()
par_apply <- function(x, f) {
    r <- if (opt$threads > 1 && length(x) > 1 && .Platform$OS.type == "unix") {
        parallel::mclapply(x, f, mc.cores = opt$threads, mc.preschedule = FALSE)
    } else lapply(x, f)
    bad <- vapply(r, function(y) inherits(y, "try-error") || is.null(y), NA)
    if (any(bad)) stop("a worker failed on a chunk: ", as.character(r[[which(bad)[1]]]))
    r
}
chunk_ids <- function(vi) if (!is.null(vi$ID)) as.character(vi$ID) else paste0(vi$CHR, ":", vi$POS)
run_chunk <- function(ch) {
    if (!is.null(variant_keep)) {     # --variant_include: test only the listed variants of this chunk
        keep <- which(chunk_ids(ch$variant_info) %in% variant_keep)
        if (length(keep) == 0) return(list(dt = data.table(), status = character(), ids = character(), counts = CHUNK_COUNTS0))
        ch <- slice_chunk(ch, keep)
    }
    r <- test_chunk(ch, null_ops, ancestries, ref_anc, opt$mac_min, opt$stratum, assoc_opts)
    r$ids <- chunk_ids(ch$variant_info)
    # SPAGRM (--survival_relatedness spagrm): P_TOTAL from GRAB for every variant whose total-dose test ran; a variant it
    # gives no p (below its smallest MAF) is a failed test (status error, counted as spagrm_na)
    if (spagrm_on && nrow(r$dt) > 0) {
        sa <- spagrm_apply(r$dt, ch, ancestries, spg$main, common_samples, spagrm_cutoff)
        r$dt <- sa$dt; r$status[sa$na] <- "error"
        r$counts[["spa"]] <- sa$n_spa; r$counts[["spagrm_na"]] <- length(sa$na)
    }
    # The study term's sensitivity form (1 Dec 2026): this chunk's lead SNPs (P_TOTAL or P_JOINT below
    # --study_sensitivity_p in the main model; with --variant_include, every listed variant) tested again with the
    # other form's null, the same way, and set side by side (bin/study_term.R, study_side_by_side)
    if (study_has_sens && nrow(r$dt) > 0) {
        # a lead SNP counts only through a testable test (SP-3, 1 Dec 2026): P_TOTAL below the threshold with
        # TESTABLE_TOTAL = 1, or P_JOINT below it with TESTABLE_JOINT = 1; the others are counted, not refitted
        lead_by <- function(pc, fc) !is.na(r$dt[[pc]]) & r$dt[[pc]] < opt$study_sensitivity_p
        tst <- function(fc) !is.na(r$dt[[fc]]) & r$dt[[fc]] == 1L
        tractor_m <- opt$assoc_model == "tractor"
        below <- lead_by("P_TOTAL") | (if (tractor_m) lead_by("P_JOINT") else FALSE)
        lead_ok <- (lead_by("P_TOTAL") & tst("TESTABLE_TOTAL")) | (if (tractor_m) lead_by("P_JOINT") & tst("TESTABLE_JOINT") else FALSE)
        r$n_lead_untestable <- if (is.null(variant_keep)) sum(below & !lead_ok) else 0L
        sel <- if (!is.null(variant_keep)) seq_len(nrow(r$dt)) else which(lead_ok)
        if (length(sel)) {
            ch_s <- slice_chunk(ch, sel)
            rs <- test_chunk(ch_s, sens_fit$null_ops, ancestries, ref_anc, opt$mac_min, opt$stratum, assoc_opts_sens)
            if (spagrm_on) rs$dt <- spagrm_apply(rs$dt, ch_s, ancestries, spg$sens, common_samples, spagrm_cutoff)$dt   # the other form's SPAGRM null
            r$sens <- study_side_by_side(r$dt[sel], rs$dt, study_form, opt$assoc_model)
        }
    }
    r
}
first_variant <- NULL      # with --variant_include: one variant, for the column layout of a header-only table
if (opt$read_mode == "full") {
    n_v <- nrow(tractor_data$variant_info)
    if (n_v > 0) first_variant <- slice_chunk(tractor_data, 1L)
    chunks <- split(seq_len(n_v), ceiling(seq_len(n_v) / opt$chunk_size))
    cat("  Chunks:", length(chunks), "| threads:", opt$threads, "\n")
    out <- par_apply(chunks, function(idx) run_chunk(slice_chunk(tractor_data, idx)))
} else {
    # read --threads chunks, test them in parallel, keep their rows, read the next ones
    streams <- tractor_stream_open(tractor_files, ancestries, common_samples)
    out <- list(); n_chunks <- 0L
    repeat {
        batch <- list()
        for (b in seq_len(max(1L, opt$threads))) {
            ch <- tractor_stream_next(streams, opt$chunk_size)
            if (is.null(ch)) break
            check_hapcounts(ch)
            if (is.null(first_variant) && nrow(ch$variant_info) > 0) first_variant <- slice_chunk(ch, 1L)
            batch[[length(batch) + 1]] <- ch
        }
        if (length(batch) == 0) break
        out <- c(out, par_apply(batch, run_chunk))
        n_chunks <- n_chunks + length(batch)
        rm(batch)
    }
    tractor_stream_close(streams)
    cat("  Chunks:", n_chunks, "| threads:", opt$threads, "\n")
}
qc_assert("adapter_hapcount_sum", verdict = if (hapcount_by_construction) "INFO" else "PASS", n = n_hap_checked,
          message = if (hapcount_by_construction) sprintf("%s: one ancestry (%s), one-ancestry layout: every sample's hapcount is 2 by construction, nothing to check", qc_where, ancestries)
                    else sprintf("%s: every sample's hapcounts over %s sum to 2 at all %d variants read", qc_where, paste(ancestries, collapse = ","), n_hap_checked))
results <- rbindlist(lapply(out, `[[`, "dt"))       # STRATUM (with --stratum) is the first column (result_row)
st <- unlist(lapply(out, `[[`, "status"), use.names = FALSE)
if (!is.null(variant_keep)) {
    n_found <- length(unique(unlist(lapply(out, `[[`, "ids"), use.names = FALSE)))
    run_counts$variant_include_listed <- length(variant_keep)     # in <output_prefix>.run_counts.tsv
    run_counts$variant_include_found  <- n_found
    cat(sprintf("  Variant include: %d of the %d listed variant(s) are on this chromosome\n", n_found, length(variant_keep)))
    # none here: header-only tables, with the columns a tested variant would have
    if (nrow(results) == 0 && !is.null(first_variant))
        results <- test_chunk(first_variant, null_ops, ancestries, ref_anc, opt$mac_min, opt$stratum, assoc_opts)$dt[0]
}
n_status <- c(ok = sum(st == "ok"), mac = sum(st == "mac"), error = sum(st == "error"))
corr_counts <- Reduce(`+`, lapply(out, `[[`, "counts"), CHUNK_COUNTS0)
cat(sprintf("  1-df tests with the saddlepoint: %d (%d fell back to the normal approximation); joint refits: %d (%d Firth)\n",
            corr_counts[["spa"]], corr_counts[["spa_failed"]], corr_counts[["refit"]], corr_counts[["firth"]]))
cat(sprintf("  Exact refits of screened variants (REFIT_SCREEN_P %s): %d (%d with a failed fit: NA, REFIT_METHOD says why; %d kept with a warning, said in REFIT_METHOD)\n",
            format(opt$refit_screen_p), corr_counts[["exact"]], corr_counts[["exact_failed"]], corr_counts[["exact_warned"]]))
if (spagrm_on) cat(sprintf("  SPAGRM: P_TOTAL of %d variant(s) from its saddlepoint (|z| >= %s), the rest from its normal approximation; %d variant(s) without a SPAGRM p (minor allele frequency below %s)\n",
                           corr_counts[["spa"]], format(spagrm_cutoff), corr_counts[["spagrm_na"]], format(SPAGRM_MIN_MAF)))
n_variants <- length(st)
cat(sprintf("  Tested %d variants in %.1f s (%d ok, %d below the MAC gate, %d failed)\n", n_variants,
            as.numeric(difftime(Sys.time(), start_time, units = "secs")), n_status[["ok"]], n_status[["mac"]], n_status[["error"]]))

# ============================================================================
# Write Results
# ============================================================================
cat("\nWriting results...\n")

# Sort results for different output files
# 1. Genomic order (for LD, fine-mapping, visualization)
# 2. P-value order (for quick interpretation)


results_genomic <- copy(results)
results_genomic[, CHR_NUM := as.integer(gsub("chr|X|Y|M", "", CHR, ignore.case = TRUE))]
results_genomic[is.na(CHR_NUM), CHR_NUM := 99]  # Handle X, Y, MT
setorder(results_genomic, CHR_NUM, POS)
results_genomic[, CHR_NUM := NULL]

results_pval <- copy(results)
# the column the tables are sorted and filtered on; P_TOTAL under SURVIVAL_RELATEDNESS=spagrm (the Tractor terms are not tested)
p_main <- if (opt$assoc_model == "standard" || spagrm_on) "P_TOTAL" else "P_JOINT"
setorderv(results_pval, p_main, na.last = TRUE)

# Main results file (SORTED BY P_JOINT - most significant first)
out_file <- paste0(opt$output_prefix, ".tractor_genesis.tsv.gz")
fwrite_sumstats(results_pval, out_file, sumstats_header)
cat("  Main results (sorted by ", p_main, "): ", out_file, "\n", sep = "")

# Genomic order file (for downstream analysis)
genomic_file <- paste0(opt$output_prefix, ".tractor_genesis.genomic_order.tsv.gz")
fwrite_sumstats(results_genomic, genomic_file, sumstats_header)

# The study term's sensitivity analysis (decided 1 Dec 2026): this chromosome's lead SNPs under both forms, side by
# side, <output_prefix>.study_term_sensitivity.tsv (header only when none); STEP 2 gathers them per trait
if (study_has_sens && ncol(results) > 0) {
    sens_rows <- rbindlist(lapply(out, `[[`, "sens"), fill = TRUE)
    if (nrow(sens_rows) == 0) sens_rows <- study_side_by_side(results[0], results[0], study_form, opt$assoc_model)
    setorderv(sens_rows, paste0("P_TOTAL", STUDY_FORM_SUFFIX[[study_form]]), na.last = TRUE)
    sens_file <- paste0(opt$output_prefix, ".study_term_sensitivity.tsv")
    write_study_sensitivity(sens_file, sens_rows, c(
        table = "the lead SNPs under both forms of the study term (decided 1 Dec 2026), side by side",
        stratum = opt$stratum %||% "none", trait = opt$trait, n = n_samples, n_events = n_events_model,
        main_model = study_header[["study_term"]],
        sensitivity_model = if (study_sens_form == "covariate") sprintf("%s as a factor covariate (%s)", opt$study_col, study_sens$header) else
            sprintf("Cox stratified on %s, a baseline hazard per study group", opt$study_col),
        selection = if (!is.null(variant_keep)) sprintf("every variant of --variant_include %s, whatever its P", basename(opt$variant_include)) else
            sprintf("%s < %s in the main model (LEAD_SNP_P), through a testable test (TESTABLE_TOTAL / TESTABLE_JOINT = 1; SP-3, 1 Dec 2026)",
                    if (opt$assoc_model == "tractor") "P_TOTAL or P_JOINT" else "P_TOTAL", format(opt$study_sensitivity_p)),
        n_excluded_untestable = sum(vapply(out, function(o) o$n_lead_untestable %||% 0L, 0L)),
        study_groups = study_groups_line(study),
        covariates = sumstats_header[["covariates"]],
        covariates_sensitivity = if (length(colnames(cov_mat_sens))) paste(colnames(cov_mat_sens), collapse = ",") else "none",
        method_sensitivity = sens_fit$method,
        if (length(sens_warnings)) c(sensitivity_null_warnings = paste(sens_warnings, collapse = " | ")),
        columns = paste0("BETA_TOTAL / SE_TOTAL / P_TOTAL, the total-dose 1-df test (BETA: log hazard ratio per ALT allele, one-step score estimate; ",
                         "P: as in the results tables, ## spa=)", if (opt$assoc_model == "tractor") ", and P_JOINT, the joint test," else "",
                         " under each form: suffix _STUDY_STRATA (Cox stratified on the study group) or _STUDY_COVARIATE (the study group as a ",
                         "factor covariate), the main model's first; SAME_DIRECTION: BETA_TOTAL of the same sign in both (neither 0); ",
                         "TESTABLE_TOTAL: the validity flag (the same in both)")))
    run_counts$n_study_sensitivity <- nrow(sens_rows)
    cat("  Study term sensitivity (the ", study_sens_form, " form): ", nrow(sens_rows), " lead SNP(s) of this chromosome refitted: ", sens_file, "\n", sep = "")
}
cat("  Genomic order (for LD/fine-mapping):", genomic_file, "\n")

# Top hits file (top 1000 by P_JOINT; P_TOTAL with --assoc_model standard)
n_top <- min(1000, nrow(results_pval))
top_file <- paste0(opt$output_prefix, ".tractor_genesis.top_hits.tsv")
fwrite_sumstats(results_pval[seq_len(n_top)], top_file, sumstats_header)
cat("  Top", n_top, "hits:", top_file, "\n")

# The validity floor in the lists (decision SP-3, 1 Dec 2026): variants are tested from MAC_MIN, but a survival or binary
# variant enters a list of hits only through a test whose TESTABLE flag is 1 (P_TOTAL: TESTABLE_TOTAL, P_<anc>:
# TESTABLE_<anc>, P_JOINT: TESTABLE_JOINT); how many were left out is said in each list's '##' lines, the log and the
# run counts. Quantitative traits keep the normal approximation and are not filtered. top_hits.tsv stays the top 1000
# by P, with the flags.
floor_applies <- opt$model %in% c("survival", "binary")
flag_of <- function(pc) sub("^P_", "TESTABLE_", pc)
hit_by <- function(dt, pc, thr) { x <- dt[[pc]]; !is.na(x) & x < thr }
hit_ok <- function(dt, pc, thr) hit_by(dt, pc, thr) & (!floor_applies | (!is.na(dt[[flag_of(pc)]]) & dt[[flag_of(pc)]] == 1L))
floor_line <- function(n_out, what) c(validity_floor_filter = if (floor_applies)
    sprintf("%s trait: a variant is listed only through a test whose TESTABLE flag is 1 (P_TOTAL: TESTABLE_TOTAL, P_<anc>: TESTABLE_<anc>, P_JOINT: TESTABLE_JOINT); %d %s left out as untestable",
            opt$model, n_out, what) else sprintf("%s trait: not applied (the validity floor concerns the saddlepoint of survival and binary traits)", opt$model))
n_floor_out <- c(significant = 0L, heterogeneous = 0L, ancestry_specific = 0L)

# Significant hits (P_JOINT < 1e-5 OR any P_{anc} < 1e-5) - sorted by P_JOINT
tractor_tested <- opt$assoc_model == "tractor" && !spagrm_on        # the Tractor terms were tested (not under spagrm)
sig_cols <- if (!tractor_tested) "P_TOTAL" else c("P_JOINT", paste0("P_", ancestries))
is_sig_any <- Reduce(`|`, lapply(sig_cols, function(pc) hit_by(results_pval, pc, 1e-5)), rep(FALSE, nrow(results_pval)))
is_sig <- Reduce(`|`, lapply(sig_cols, function(pc) hit_ok(results_pval, pc, 1e-5)), rep(FALSE, nrow(results_pval)))
n_floor_out[["significant"]] <- sum(is_sig_any & !is_sig)
if (floor_applies && n_floor_out[["significant"]] > 0)
    cat("  Validity floor: ", n_floor_out[["significant"]], " variant(s) with P < 1e-5 only through an untestable test left out of the significant list\n", sep = "")
if (sum(is_sig) > 0) {
    sig_results <- results_pval[is_sig]
    setorderv(sig_results, p_main, na.last = TRUE)
    sig_file <- paste0(opt$output_prefix, ".tractor_genesis.significant.tsv")
    fwrite_sumstats(sig_results, sig_file, c(sumstats_header, floor_line(n_floor_out[["significant"]], "variant(s) with P < 1e-5")))
    cat("  Significant hits (P < 1e-5, sorted):", sig_file, "(", sum(is_sig), "variants)\n")
}

# Heterogeneous effects (P_HET < 0.05 AND P_JOINT < 1e-5, the joint test testable) - sorted by P_HET
is_het_any <- if (!tractor_tested) rep(FALSE, nrow(results_pval)) else !is.na(results_pval$P_HET) & results_pval$P_HET < 0.05 & hit_by(results_pval, "P_JOINT", 1e-5)
is_het <- if (!tractor_tested) is_het_any else is_het_any & hit_ok(results_pval, "P_JOINT", 1e-5)
n_floor_out[["heterogeneous"]] <- sum(is_het_any & !is_het)
if (sum(is_het) > 0) {
    het_results <- results_pval[is_het]
    setorder(het_results, P_HET, na.last = TRUE)
    het_file <- paste0(opt$output_prefix, ".tractor_genesis.heterogeneous.tsv")
    fwrite_sumstats(het_results, het_file, c(sumstats_header, floor_line(n_floor_out[["heterogeneous"]], "heterogeneous variant(s)")))
    cat("  Heterogeneous effects (sorted by P_HET):", het_file, "(", sum(is_het), "variants)\n")
}

# Ancestry-divergent effects (significant in one ancestry but not others)
cat("\n  Checking for ancestry-divergent effects...\n")
for (anc in if (!tractor_tested) character() else ancestries) {
    p_col <- paste0("P_", anc)
    other_p_cols <- paste0("P_", setdiff(ancestries, anc))

    # Significant in this ancestry (P < 5e-8, its test testable) but not others (P > 0.05)
    n_floor_out[["ancestry_specific"]] <- n_floor_out[["ancestry_specific"]] + sum(hit_by(results_pval, p_col, 5e-8) & !hit_ok(results_pval, p_col, 5e-8))
    is_anc_specific <- hit_ok(results_pval, p_col, 5e-8)
    for (other_col in other_p_cols) {
        is_anc_specific <- is_anc_specific & (results_pval[[other_col]] > 0.05 | is.na(results_pval[[other_col]]))
    }
    is_anc_specific[is.na(is_anc_specific)] <- FALSE

    if (sum(is_anc_specific) > 0) {
        anc_results <- results_pval[is_anc_specific]
        setorder(anc_results, get(p_col), na.last = TRUE)
        anc_file <- paste0(opt$output_prefix, ".tractor_genesis.", anc, "_specific.tsv")
        fwrite_sumstats(anc_results, anc_file, c(sumstats_header, floor_line(sum(hit_by(results_pval, p_col, 5e-8) & !hit_ok(results_pval, p_col, 5e-8)), paste0(anc, "-significant variant(s)"))))
        cat("    ", anc, "-specific effects:", sum(is_anc_specific), "variants →", anc_file, "\n")
    }
}

# ============================================================================
# Summary Statistics
# ============================================================================
cat("\n")
cat("╔══════════════════════════════════════════════════════════════════╗\n")
cat("║                          RESULTS SUMMARY                         ║\n")
cat("╠══════════════════════════════════════════════════════════════════╣\n")
cat(sprintf("║ Variants tested: %-47d ║\n", nrow(results)))
cat(sprintf("║ Samples analyzed: %-46d ║\n", n_samples))
cat("║                                                                  ║\n")

# Joint test summary
n_joint_sig <- sum(results[[p_main]] < 5e-8, na.rm = TRUE)
n_joint_sug <- sum(results[[p_main]] < 1e-5, na.rm = TRUE)
cat(sprintf("║ %-64s ║\n", if (spagrm_on) "Total-dose test (SPAGRM):" else if (p_main == "P_TOTAL") "Total-dose test (standard model):" else "Joint test (any ancestry effect):"))
cat(sprintf("║   Genome-wide significant (P < 5e-8): %-26d ║\n", n_joint_sig))
cat(sprintf("║   Suggestive (P < 1e-5): %-40d ║\n", n_joint_sug))
cat("║                                                                  ║\n")

# Per-ancestry summary
cat("║ Ancestry-specific effects (P < 5e-8):                           ║\n")
for (anc in if (!tractor_tested) character() else ancestries) {
    p_col <- paste0("P_", anc)
    n_sig <- sum(results[[p_col]] < 5e-8, na.rm = TRUE)
    cat(sprintf("║   %-5s: %-55d ║\n", anc, n_sig))
}
cat("║                                                                  ║\n")

# Heterogeneity summary
n_het <- if (!tractor_tested) 0L else sum(results$P_HET < 0.05 & results$P_JOINT < 1e-5, na.rm = TRUE)
cat(sprintf("║ Heterogeneous effects (P_HET < 0.05, P_JOINT < 1e-5): %-10d ║\n", n_het))

cat("╚══════════════════════════════════════════════════════════════════╝\n")

# ============================================================================
# Output Interpretation Guide
# ============================================================================
cat("\n")
cat("OUTPUT COLUMN INTERPRETATION:\n")
cat("─────────────────────────────────────────────────────────────────────\n")
cat("  P_JOINT      : Does this SNP have ANY effect? (", n_anc, "-df test)\n", sep = "")
cat("                 Significant = SNP affects trait through at least one ancestry\n")
cat("\n")
for (anc in ancestries) {
    cat("  BETA_", anc, sprintf("%*s", 6 - nchar(anc), ""), ": Effect size when allele is on ", anc, " haplotype\n", sep = "")
    cat("  P_", anc, sprintf("%*s", 9 - nchar(anc), ""), ": Is there an effect on ", anc, " background specifically?\n", sep = "")
}
cat("\n")
cat("  P_HET        : Do effects DIFFER across ancestries?\n")
cat("                 Significant = Effect size varies by ancestral background\n")
cat("  I2           : Heterogeneity magnitude (0-100%)\n")
cat("                 >50% = substantial heterogeneity, >75% = considerable\n")
cat("\n")
cat("  BETA_<anc>, BETA_TOTAL : one-step screen estimates (too large for a Cox / logistic hit)\n")
cat("  *_EXACT      : the exact refit of a screened variant (P below ", format(opt$refit_screen_p), "): the effect sizes to report;\n", sep = "")
cat("                 95% CI = BETA_EXACT +/- 1.96 SE_EXACT (Wald); on a Firth row P_*_EXACT is the penalized\n")
cat("                 likelihood-ratio p and the CI is Wald at the penalized estimate; REFIT_METHOD says how, or why not\n")
if (opt$model == "survival") cat("  P_PH_*       : proportional-hazards check of that fit (cox.zph); small = the hazard ratio changes over time\n")
cat("─────────────────────────────────────────────────────────────────────\n")

# Counts for the run record (bin/run_record.sh reads <output_prefix>.run_counts.tsv)
run_counts$n_variants <- n_variants
run_counts$n_pass_mac <- n_status[["ok"]] + n_status[["error"]]
run_counts$n_tested   <- sum(!is.na(results[[p_main]]))
run_counts$assoc_model <- opt$assoc_model
run_counts$spa_method  <- spa_method
run_counts$n_spa       <- corr_counts[["spa"]]           # 1-df tests whose p came from the saddlepoint
run_counts$n_spa_failed <- corr_counts[["spa_failed"]]   # ... that fell back to the normal approximation
run_counts$n_joint_refit <- corr_counts[["refit"]]       # P_JOINT from the likelihood-ratio refit (of which Firth:)
run_counts$n_joint_firth <- corr_counts[["firth"]]
run_counts$refit_screen_p <- opt$refit_screen_p           # the layered rule (10 Dec 2026): variants refitted exactly, and failed fits
run_counts$n_exact_refit <- corr_counts[["exact"]]
run_counts$n_exact_failed <- corr_counts[["exact_failed"]]
run_counts$n_exact_warned <- corr_counts[["exact_warned"]]  # kept although a fit warned (e.g. coxme's frailty variance): REFIT_METHOD says which
if (spagrm_on) {     # SURVIVAL_RELATEDNESS=spagrm (2 Dec 2026): the relatives SPAGRM modelled, and the variants it gave no p
    run_counts$spagrm_pairs    <- spg$fam$n_pairs
    run_counts$spagrm_families <- spg$fam$n_families
    run_counts$spagrm_grab     <- spg$grab
    run_counts$n_spagrm_na     <- corr_counts[["spagrm_na"]]
}
run_counts$n_testable_total <- sum(results$TESTABLE_TOTAL == 1, na.rm = TRUE)
run_counts$n_significant_untestable <- n_floor_out[["significant"]]           # SP-3: left out of the significant list
run_counts$n_se_p_model <- sum(!is.na(results$SE_P_TOTAL) & results$SE_P_TOTAL == results$SE_TOTAL &
                               !is.na(results$P_TOTAL) & (results$P_TOTAL >= 1 | results$P_TOTAL <= 0 | results$BETA_TOTAL == 0))   # SP-4: no p-consistent SE
run_counts$n_failed   <- n_status[["error"]]
cat("  Counts:", write_run_counts(opt$output_prefix, run_counts), "\n")

peak <- tryCatch(grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE), error = function(e) character())
if (length(peak)) cat("  Peak memory of this process:", trimws(sub("^VmHWM:", "", peak)), "\n")
cat("\nDone!\n")
