# shellcheck shell=bash
# ============================================================================
# run_record.sh: what ran, where, in which env, on which inputs, and how it ended (B-03)
# ============================================================================
# Sourced, never run: by bin/slurm_utils.sh, so every job has it, and by the launcher.
#
# One directory per launch, results/run_record/<run_id>/:
#   params.tsv    every number-changing switch: value, and whether you set it or it is the default
#   run_info.tsv  run id, git commit and whether the tree had uncommitted changes, launch time,
#                 host, partition, account, deferred steps
#   jobs.tsv      every job the launcher submitted (label, job id)
#   trace.d/      one file per task, written only by that task (see "Why no locking" below)
#   trace.tsv     every task's row, plus State, MaxRSS and Elapsed from sacct, and the task's
#                 own status (e.g. skipped_below_min_stratum_n)                (finalise)
#   summary.md    tasks per step, failures, deferred steps                       (finalise)
#   relatedness.tsv  the survival traits' unrelated set of each analysis: candidates, removed, kept, share, the
#                 primary model it implies and why (step 1a, bin/unrelated_set.R)
#   lead_snps.tsv the variants below LEAD_SNP_P per trait and stratum, and how many only through an
#                 untestable test (the validity floor; STEP 2, merged by finalise)
#   sex_review.tsv, excluded_samples.tsv  step 0's sex review as this launch wrote it, and the sample exclusions
#                 (EXCLUDE_SAMPLES) it applies, each ID with its reason; every job reads that copy (the launcher)
#
# run_id is <yyyymmdd-HHMM>_<git commit, 7 characters>_<n>. The launcher computes it once and
# exports GWAS_RUN_ID and GWAS_RUN_DIR; jobs inherit both (sbatch --export=ALL), so every job of
# one launch writes into the same directory. <n> keeps two launches in the same minute on the same
# commit apart: the directory is claimed with `mkdir`, which fails if the directory already exists,
# so a second launch gets the next n and never writes into the first one's directory.
#
# Why no locking: concurrent array tasks never append to a shared file. Each task writes its own
# trace.d/<step>.<slurm id>.tsv (to a temporary name, then `mv`, which replaces the file in one
# step), and finalise concatenates them. `flock` would also work, but on Lustre/GPFS/NFS it depends
# on mount options; one file per task needs nothing from the filesystem.
#
# In a job, first thing after sourcing slurm_utils.sh, before activating the env, so that a task
# that fails while activating still leaves a row:
#   rr_begin STEP ["ARGS" [INPUT_FILE...]]
#   rr_args "ARGS" [INPUT_FILE...]          later, once the command line and inputs are known
#   rr_sidecar FILE                         the counts file the program writes (the adapter's
#                                           <output_prefix>.run_counts.tsv), read when the task ends
# rr_begin writes the task's row with an empty end time and exit status, then sets an EXIT trap
# (a command bash runs when the script ends, however it ends) that rewrites the row with the end
# time, the exit status and the env that was active. A job killed by Slurm (time limit, scancel) gets SIGTERM first; the TERM trap turns
# that into exit status 143 so the row says so. A job killed outright (SIGKILL, e.g. out of memory)
# keeps the empty exit status, and finalise fills it in from sacct.
# ============================================================================

# Sourced once per shell: a second source (slurm_utils.sh sources this file too) would reset
# RR_SET_BY, the record of which switches you set.
if [[ -n "${_RR_LOADED:-}" ]]; then return 0; fi
_RR_LOADED=1
_RR_BIN="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"     # this file's directory (bin/)

_RR_REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# Number-changing switches, with the built-in defaults the scripts use. One line each:
#   NAME|DEFAULT|what it changes|DOMAIN
# DEFAULT is the only copy of the built-in default: the scripts read the value with $(rr_default NAME)
# (B-05), which returns the settings file's value when it sets one (bin/gwas_settings.sh;
# config/gwas_settings.txt). Nothing specific to one study is a built-in default: the trait list and
# models, the time origin, the MRD handling, the factor reference levels, the protocol days and the
# subset arms are this study's values in config/gwas_settings.txt (17 Nov 2026).
# DEFAULT "@job" means it is chosen at run time (e.g. PHENO is the structure step's output if that
# exists when the job starts) or derived by the launcher (STRATA_LIST, COVARIATES: set_by bundle).
# DOMAIN is what the launcher accepts (rr_check_domains, before anything is queued):
#   bool  true | false          int1  a whole number >= 1          num  a number > 0
#   p01   a number from 0 to 1 (a p-value threshold where 0 means off)
#   p01open  a number strictly between 0 and 1 (a probability or correlation that 0 and 1 would break)
#   maf   a number from 0 up to, not including, 0.5
#   slurm_mem   Slurm memory: a whole number, optionally K, M, G or T (e.g. 32G)
#   slurm_time  Slurm time: minutes, H:MM:SS, D-H, D-H:MM or D-H:MM:SS (e.g. 4:00:00, 1-00:00:00)
#   enum:a,b,...  one of these   names  comma-separated names (letters, digits, _ .; names0: may be empty)
#   props  LABEL:number,...      any  not checked here (a path, or checked where it is used)
#   factors  column:reference_level,...  (may be empty)
#   levels   column:value/value/...,...  (may be empty)
# tests/test_chassis.sh checks that no script carries a default of its own.
# Asked for in the plan but read by no script, so not listed: STRATUM_MIN_N (the scripts use
# MIN_STRATUM_N), BUNDLE_RULES (the bundling-rule table of the strata comparator, CP-04, which this
# repo does not have yet); rr_refuse_unknown_switches stops a launch that sets one of them,
# rather than let it be silently ignored.
RR_SWITCHES=(
    "STRATA_LIST|@job|strata analysed; default: every stratum in HANDOFF_DIR/ancestry/strata.tsv (set_by bundle), MIX left out with MIX_RETAIN=false|names"
    "TRAITS_LIST||traits analysed (phenotype columns); default: every trait.<name> line of the settings file, in file order|names0"
    "SURVIVAL_TRAITS||traits run as time-to-event, with columns <trait>_time and <trait>_event (or TIME_COL_<trait> / EVENT_COL_<trait>); the rest are binary or quantitative; default: the trait.<name> = survival lines|names0"
    "QUANTITATIVE_TRAITS||traits run as quantitative (GENESIS linear null); default: the trait.<name> = quantitative lines|names0"
    "TIME_ORIGIN|diagnosis|survival time origin: eoi = a landmark (<trait>_time - EOI_COL; a sample with an event or censoring at or before it, or without it, is left out of that trait, in the GWAS, PRS validation and GxG), diagnosis = the times as shipped|enum:eoi,diagnosis"
    "EOI_COL|eoi_day|the landmark column for TIME_ORIGIN=eoi: days from the time origin of the shipped times to the landmark (here the end of induction)|names"
    "COX_STRATA||phenotype column whose levels each get their own Cox baseline hazard (survival traits only); empty = no stratification|names0"
    "COX_EXTRA_COVARIATES||covariates added for the survival traits only (this study: mrd_level, one linear trend term, in the whole-cohort analysis)|names0"
    "COX_STUDY_TERM|none|the survival traits' study term (decided 1 Dec 2026; this study: strata): strata = Cox stratified on STUDY_GROUP_COL, a baseline hazard per study group and one SNP effect from all of them (the main model); covariate = the study group as a factor covariate (reference the largest group); the form not chosen is fitted for the lead SNPs as the sensitivity analysis (gwas/<trait>/study_term_sensitivity.tsv); none = no study term; binary and quantitative traits are unchanged|enum:strata,covariate,none"
    "MIN_EVENTS_PER_STUDY|10|with a study term: in each survival analysis (stratum x trait, on its analysed samples) a study group with fewer events than this is merged with a neighbouring study period (STUDY_PERIODS: the one its enrolment overlaps most, else the nearest in time), repeatedly; every merge in gwas/<trait>/study_merges.tsv|int1"
    "STUDY_MERGE_OVERLAP|share|with a study term: which study period a small study group (MIN_EVENTS_PER_STUDY) is merged into (decided 2 Dec 2026): share = the one whose enrolment period overlaps its own the most as a share of the two periods' combined span (the closest era); years = the most years of overlap (a long-running cohort such as REDIAL, 2000-2024, then takes every small trial, whatever its era); no overlap: the nearest in time, either way|enum:share,years"
    "STUDY_PERIODS||with a study term: each study group's enrolment period, a tab-separated table study_group, enrol_start, enrol_end (years or ISO dates; template config/study_periods.template.tsv; a path from the repo root), read when study groups must be merged; a merge without it, or without a row for a study group, stops that analysis, naming what is missing|any"
    "FACTOR_COVARIATES||categorical covariates, column:reference_level (e.g. cyto_risk:favorable), or column:@largest for the level with the most analysed samples; each is in the model (added when COVARIATES does not name it) as 0/1 indicators for the other levels|factors"
    "SAMPLE_SUBSET||restrict every GWAS, PRS validation and GxG to the samples whose phenotype column has one of these values, column=value[,value...] (e.g. study_group=REDIAL); needs a RUN_LABEL|any"
    "SUBSET_LINKED_COLUMNS||columns that describe what a subset selects on (this study: mrd,mrd_level); with SAMPLE_SUBSET set none of them, nor the subset column itself, may be a trait or a covariate|names0"
    "ARM||one subset arm, an arm.<label> line of the settings file: its switches beat the settings file and lose to the environment, RUN_LABEL defaults to the label; all = the whole cohort, then every arm, one launch each|any"
    "ARM_ALL||the arms ARM=all runs after the whole cohort, in this order; empty = every arm.<label> of the settings file|names0"
    "COVARIATES|@job|model covariates (GWAS, GxG), numeric phenotype columns or FACTOR_COVARIATES; default: the bundle's phenotypes/covariates.txt then PC1..PC<N_PCS_MODEL> (set_by bundle)|names"
    "N_PCS_MODEL|5|PCs in the default covariates (PC1..PC<N>); pick from the scree plot and the genomic-control lambda (docs/WORKFLOW.md)|int1"
    "REF_ANCESTRY|EUR|the reference ancestry of the Tractor local-ancestry terms; every stratum's ancestries.txt with two or more ancestries must list it (a one-ancestry stratum uses its own label)|names"
    "STUDY_GROUP_COL|study_group|phenotype column naming each sample's study (the MR-MEGA study; the key of EOI_PROTOCOL_DAY)|names"
    "EOI_PROTOCOL_DAY||group:day,... the landmark day every sample of a study group must have in EOI_COL (checked by bin/check_handoff_bundle.sh); groups not listed keep each sample's own day|props"
    "COLUMN_LEVELS||column:value/value/...,... the only values (besides NA) a phenotype column may hold (checked by bin/check_handoff_bundle.sh)|levels"
    "REQUIRED_COLUMNS||phenotype columns the bundle must carry besides the ones the traits, covariates and landmark need (never blank; NA allowed)|names0"
    "VARIANT_INCLUDE||file of variant IDs (chr:pos:ref:alt), one per line: the GWAS tests only these (the study-cohort sensitivity arm; bin/mrmega_lead_snps.sh writes one)|any"
    "LEAD_SNP_P|5e-8|MR-MEGA association P below which bin/mrmega_lead_snps.sh lists a variant; P_TOTAL below which bin/lead_snp_comparison.sh takes a lead SNP from the primary model|num"
    "LEAD_SNP_PRIMARY||RUN_LABEL of the run whose whole-cohort fit gives the lead SNPs (P_TOTAL < LEAD_SNP_P) that STEP 2 sets beside this run's estimates (bin/lead_snp_comparison.sh -> gwas/<trait>/lead_snp_comparison.tsv); STRATA_LIST=POOLED only; empty = no comparison|any"
    "MIN_STRATUM_N|50|smallest stratum analysed (--min_stratum_n); 50 decided by the user, 10 Nov 2026|int1"
    "MAC_MIN|10|minor allele count needed to test an ancestry's dose term (--mac_min); open: the contract says 20|int1"
    "ASSOC_MODEL|tractor|GWAS association model (--assoc_model): tractor = local-ancestry terms + one dose per ancestry (P_JOINT, P_<anc>, P_HET) and the total-dose test; standard = the total dose + covariates only, no local-ancestry term (BETA_TOTAL, SE_TOTAL, P_TOTAL)|enum:tractor,standard"
    "SPA_METHOD|retrospective|saddlepoint correction of the 1-df tests (P_TOTAL, P_<anc>) of the survival traits (--spa_method): retrospective (SPAmix-local), empirical (SPACox) or none; binary traits use fastSPA unless none; docs/methods/SPA_CORRECTION.md|enum:retrospective,empirical,none"
    "SPA_CUTOFF|2|abs(z) from which the saddlepoint replaces the normal approximation (--spa_cutoff)|num"
    "JOINT_REFIT|true|replace P_JOINT (two or more dose terms, no GRM in the null) by a likelihood-ratio refit (coxph / glm, or Firth) below JOINT_REFIT_P; false = the score test throughout|bool"
    "JOINT_REFIT_P|1e-4|score P_JOINT below which the joint test is refitted (--joint_refit_p)|num"
    "REFIT_SCREEN_P|1e-4|the layered rule (10 Dec 2026): a variant whose smallest calibrated p (P_TOTAL, P_<anc>, P_JOINT_ACAT, P_JOINT where it is the likelihood-ratio refit) is below this is refitted exactly (coxph / coxme / glm / lm, Firth per FIRTH_EVENTS_MIN) and its exact estimates written in the *_EXACT, P_PH_* and REFIT_* columns (--refit_screen_p); 0 = off|p01"
    "FIRTH_EVENTS_MIN|10|the refit is Firth-penalized when a tested background has fewer events / cases than this among its minor-allele carriers (--firth_events_min)|int1"
    "VALID_MAC_MIN|20|validity floor: TESTABLE_<test> = 1 only from this minor allele count (--valid_mac_min; tests/sim: survival calibrated to P 1e-5 from MAC 20, binary from 10); a flag, never a filter|int1"
    "VALID_EVENTS_MIN|1|validity floor (survival / binary): and from this many EXPECTED events / cases among the minor-allele carriers, carriers x events / N (--valid_events_min)|int1"
    "SURVIVAL_RELATEDNESS|unrelated|relatives in the survival traits (decision GW-11, 30 Nov 2026; auto 1 Dec 2026; this study: auto): step 1a chooses an unrelated set within each analysis (each stratum of the launch, and POOLED; one of each pair with kinship > SURVIVAL_KIN_THRESH removed before any fit); auto = per analysis, the primary model is Cox (coxph) on that set when at most SURVIVAL_REMOVED_WARN_SHARE of its candidates leave it, else the Cox frailty model (coxme) on everyone with the GRM; unrelated = Cox on the unrelated set in every analysis (no GRM: the retrospective SPA and the joint-test refit apply); frailty = coxme with a frailty on the GRM, everyone, no step 1a (needs coxme; ARM=survival_frailty); spagrm (2 Dec 2026) = Cox (coxph) on everyone, no frailty, P_TOTAL by SPAGRM (R package GRAB): the genotypes of relatives treated as dependent through the GRM's related pairs and their pairwise IBD probabilities (from the bundle's genotypes/cohort.hardcall.maf01), no step 1a; the Tractor terms (P_<anc>, P_JOINT, P_HET) are not tested under it (NA: SPAGRM tests one genotype per variant; ARM=survival_spagrm); binary traits follow the same rule (BINARY_RELATEDNESS, 2 Dec 2026), quantitative traits keep the GRM either way|enum:auto,unrelated,frailty,spagrm"
    "SURVIVAL_KIN_THRESH|0.0884|kinship (PC-Relate, scaleKin = 1) above which a pair is related for the unrelated survival (and binary, BINARY_RELATEDNESS) set: 0.0884 = 2nd degree or closer; 0.0442 would also remove 3rd-degree pairs (KIN_THRESH is another thing: the PC-AiR unrelated set of the comparator)|num"
    "SURVIVAL_REMOVED_WARN_SHARE|0.05|share of an analysis's candidates leaving its unrelated set (0.05 = 5 %) above which SURVIVAL_RELATEDNESS=auto fits the frailty model as primary there (at most it: Cox on the unrelated set), and BINARY_RELATEDNESS=auto the GENESIS logistic mixed model with the GRM (at most it: logistic regression on the set); with SURVIVAL_RELATEDNESS / BINARY_RELATEDNESS=unrelated, a WARNING in the log and the run record (the relatives are not few)|num"
    "BINARY_RELATEDNESS|auto|relatives in the binary traits (decided 2 Dec 2026, the owner: the survival rule, so the two analyses are parallel; this study: auto): auto = per analysis, logistic regression (the GENESIS null without the GRM) on step 1a's unrelated set of that analysis when at most SURVIVAL_REMOVED_WARN_SHARE of its candidates leave it (so the fastSPA saddlepoint and the joint-test refit apply), else the GENESIS logistic mixed model with the GRM on everyone, whose P_JOINT is the uncorrected score test (no refit with a GRM: said in every table); unrelated = logistic regression on the unrelated set in every analysis (ARM=binary_unrelated); grm = the GENESIS logistic mixed model with the GRM, everyone, the rule before 2 Dec 2026 (ARM=binary_grm); the sets are step 1a's, the survival traits' (SURVIVAL_KIN_THRESH, SURVIVAL_TIE_SEED); quantitative traits keep the GENESIS linear mixed model with the GRM, well calibrated|enum:auto,unrelated,grm"
    "SURVIVAL_TIE_SEED|20261201|seed of the random pick that breaks a tie left after the call rate when step 1a chooses an unrelated set (one uniform draw per sample; the lowest draw leaves the set; never the ID: decided 1 Dec 2026); recorded in the removed table and relatedness.tsv|int1"
    "HET_OUTLIERS|exclude|heterozygosity outliers of the bundle's qc/heterozygosity_flags.tsv (QC-3, decided 1 Dec 2026): exclude = the outlier_high_F / outlier_low_F samples (robust z beyond 4 either way) leave the GWAS, the unrelated sets, GxG and PRS validation, the review group (z between 3 and 4) stays; keep = everyone (the sensitivity arm, ARM=het_keep_all)|enum:exclude,keep"
    "MIX_RETAIN|true|analyse the bundle's MIX stratum (false: left out of the default STRATA_LIST, and refused in it)|bool"
    "PC_SCALE|stratum|PCs a stratum's GWAS adjusts for: its within-stratum PCs (stratum) or the cohort PCs (cohort); POOLED always uses the cohort PCs|enum:stratum,cohort"
    "RUN_PRS|false|step 3, PRS|bool"
    "RUN_COLOC|false|step 4, colocalization|bool"
    "RUN_VALIDATION|false|step 5, PRS validation|bool"
    "RUN_GXG|false|step 6, GxG|bool"
    "RUN_MRMEGA|false|step 2b, MR-MEGA across strata per trait (slurm/submit_mrmega.sh)|bool"
    "RUN_TRACTOR_PREP|false|steps 0b-0d: local ancestry (RFMix v2 or FLARE, as the bundle manifest's lai_method says) -> Tractor files (slurm/submit_la_extract.sh), each stratum's ancestries and files (slurm/submit_tractor_layout.sh) before the GWAS|bool"
    "LA_MIN_SHARE|0.01|share of a stratum's haplotypes an ancestry needs to be modelled in it (data/tractor/<S>/ancestries.txt, written when absent)|num"
    "MRMEGA_PCS|3|most MR-MEGA axes of genetic variation; each trait uses min(K-2, MRMEGA_PCS) for its K strata with sumstats|int1"
    "RUN_MULTISUSIE|false|step 2c, MultiSuSiE multi-ancestry fine-mapping of each survival and quantitative trait across the strata (slurm/submit_multisusie.sh, docs/methods/MULTISUSIE.md)|bool"
    "MSUS_HIT_P|5e-6|MultiSuSiE loci: a hit is P_TOTAL below this in a stratum (MAF > MSUS_MAF there) or in the pooled fixed-effect meta-analysis (MAF > MSUS_MAF in at least one stratum); the paper's 5e-6|p01open"
    "MSUS_MAF|0.01|MultiSuSiE: the MAF a hit needs, and a variant needs in at least one stratum to be fine-mapped|maf"
    "MSUS_WINDOW_MB|3|MultiSuSiE window length (Mb); windows start every MSUS_STEP_MB from coordinate 1|num"
    "MSUS_STEP_MB|1|MultiSuSiE window step (Mb): the central MSUS_STEP_MB of a window must hold a hit for it to be fine-mapped|num"
    "MSUS_EXCLUDE|chr6:27000000-34000000,chr8:7000000-13000000,chr11:45000000-58000000|MultiSuSiE: long-range-LD regions (GRCh38, chr:start-end,...; none = no exclusion) whose hits do not choose a window (Rossen et al. 2026); the chr6 region is the MHC/HLA, so HLA hits are NOT fine-mapped by default (counted, labelled MHC; docs/methods/MULTISUSIE.md section 6 gives the override)|any"
    "MSUS_L|10|MultiSuSiE: most causal effects per window (L)|int1"
    "MSUS_RHO|0.75|MultiSuSiE: prior correlation of a causal effect between every two strata (rho, strictly between 0 and 1)|p01open"
    "MSUS_MAC_MIN|20|MultiSuSiE: a variant is censored in a stratum where MAC_STRATUM is below this (and a survival stratum with fewer events is left out)|num"
    "MSUS_COVERAGE|0.95|MultiSuSiE credible-set coverage (strictly between 0 and 1)|p01open"
    "MSUS_PURITY_FLAG|0.5|MultiSuSiE: a credible set whose purity (min over pairs of the max over strata of abs(r)) is below this is flagged low, never dropped|p01"
    "MSUS_RESIDUAL_VARIANCE|auto|MultiSuSiE residual variance: auto = fixed at varY (1) for a survival trait (a Cox partial likelihood has no residual variance to estimate) and the package's own estimate for a quantitative trait; estimate = the package's estimate per stratum, refitted with it fixed at varY when that fit fails (said in the window's header); fixed = fixed at varY from the start (tests/multisusie/sim_cox.py compares them)|enum:auto,estimate,fixed"
    "MSUS_SURVIVAL_N|n|MultiSuSiE: the population size of a survival stratum: n = its N (the pipeline's Cox adaptation); events = its events (a comparison arm only: over-confident with few events and a strong signal, docs/methods/MULTISUSIE.md section 5)|enum:n,events"
    "MSUS_MAX_ITER|100|MultiSuSiE: most IBSS iterations; a window that has not converged is written, flagged, and fails the merge job's QC gate|int1"
    "MSUS_ARRAY_MAX|50|MultiSuSiE: most window tasks of one trait running at a time|int1"
    "MSUS_CPUS|2|MultiSuSiE: CPUs per window task|int1"
    "MSUS_MEM|32G|MultiSuSiE: memory per window task (a 3 Mb window at imputed density holds ~15,000 variants: ~1 GB of LD per stratum; a window that needs more stops with its estimate, bin/run_multisusie.py)|slurm_mem"
    "MSUS_TIME|4:00:00|MultiSuSiE: time limit per window task|slurm_time"
    "COLOC_RT_METHOD|both|colocalisation of related traits on the same children (bin/run_colocalization.R --mode related_traits; docs/methods/RELATED_TRAITS_COLOC.md): hyprcoloc = HyPrColoc with complete sample overlap and the estimated trait correlation (one causal variant per trait), mvsusie = mvSuSiE joint fine-mapping (mvsusieR::mvsusie_rss, several causal variants), both = the two side by side|enum:hyprcoloc,mvsusie,both"
    "COLOC_RT_NULL_Z|2|related traits: the trait correlation is that of the z-scores of LD-pruned variants with abs(z) below this in every trait (mashr's estimate_null_correlation_simple rule)|num"
    "COLOC_RT_MIN_NULL|1000|related traits: fewest null variants the correlation may be estimated from; fewer stops the run|int1"
    "COLOC_RT_BETA_COL|BETA_TOTAL|related traits: the effect column of each trait's table (log hazard ratio for EFS/OS, linear-trend beta for MRD level)|names"
    "COLOC_RT_SE_COL|SE_P_TOTAL|related traits: the SE column; SE_P_TOTAL agrees with the saddlepoint-corrected p, so z = effect / SE carries that calibration|names"
    "COLOC_RT_COX_PRIOR|logit|related traits, HyPrColoc: a Cox trait is given the binary-outcome prior scale (logit, 0.2/SE) or the continuous one (identity, 0.15/SE)|enum:logit,identity"
    "COLOC_RT_LFSR|0.01|related traits, mvSuSiE: a credible set is called shared by a trait when its lfsr there is below this|p01open"
    "COLOC_RT_L|10|related traits, mvSuSiE: most causal effects per region (L)|int1"
    "COLOC_RT_COVERAGE|0.95|related traits, mvSuSiE: credible-set coverage|p01open"
    "COLOC_RT_PATTERNS|EFS_OS=EFS+OS|related traits, mvSuSiE: sharing patterns added to the canonical prior (singletons and all-shared), NAME=T1+T2,...; none = only the canonical ones|any"
    "COLOC_RT_RLIB||related traits: an R library put first on .libPaths() before the engines load, holding susieR >= 0.15.54 and mvsusieR (bin/install_related_traits_pkgs.sh); the gwas-r env's susieR 0.14.2 serves coloc and cannot serve mvsusieR; empty = none|any"
    "STRUCTURE_SOURCE|bundle|step 0: ingest the bundle's PCs and GRM (bundle), or compute them (compute, the comparator)|enum:bundle,compute"
    "SKIP_PCAIR|false|skip step 0 and reuse the structure already in results/pcair|bool"
    "QC_GATE_OVERRIDE||assertion ids a QC gate lets through although failed or missing (bin/qc_gate.sh); each use is recorded in qc/qc_assertions.tsv|names0"
    "EXCLUDE_SAMPLES||the owner's sample exclusions (2 Dec 2026): a file of sample IDs, one per line, each with its reason after it (bin/make_exclusion_list.sh writes it from step 0's results/qc/sex_review.tsv; a relative path is from the repo root); every listed sample leaves the GWAS, step 1a's unrelated sets, GxG and PRS validation (the MR-MEGA inputs, made from the GWAS, check they were made with it), counted; the launch refuses an ID that is not in the cohort and keeps a copy with each reason in the run record (excluded_samples.tsv); a launch whose list is not the settings file's needs a RUN_LABEL; empty = nobody|any"
    "SEX_COL|sex|the phenotype column with each sample's sex, which step 0 compares with the bundle's genotype sex (qc/sex_check.tsv, the harmonization sex check) in results/qc/sex_review.tsv|names"
    "SEX_CODES|male:1,female:2|how SEX_COL codes sex: male:<value>,female:<value>[,unknown:<value>], several values as a/b; NA and empty are unknown; step 0 refuses a value the codes do not name (the default is PLINK's 1 = male, 2 = female, this study's coding, confirmed 4 Dec 2026)|levels"
    "N_PCS|10|PC-AiR PCs written by the comparator (STRUCTURE_SOURCE=compute)|int1"
    "N_PCS_PCRELATE|5|PCs used inside PC-Relate|int1"
    "KIN_THRESH|0.0442|kinship threshold for the PC-AiR unrelated set|num"
    "LD_R2|0.1|LD pruning r2 for PC-AiR / PC-Relate|num"
    "PCAIR_ITER|2|PC-AiR / PC-Relate iterations|int1"
    "GXG_P_THRESHOLD|1e-5|GWAS P below which a hit enters GxG|num"
    "GXG_MAX_HITS|200|cap on GxG hits|int1"
    "GXG_PRUNE_MODE|conditional|how LD-correlated GxG hits are selected|enum:conditional,variant,pair"
    "GXG_COND_P|1e-4|conditional P that keeps an LD-correlated GxG hit|num"
    "GXG_USE_DEFAULT_LOCI|true|include the known-leukemia-loci table in GxG|bool"
    "GXG_CUSTOM_VARIANTS||extra GRCh38 variant list for GxG|any"
    "ANCESTRY_COL|GRAF_ANC|phenotype column holding the ancestry label (GxG)|names"
    "PHENO|@job|phenotype file (default: the structure step's <stratum>.phenotypes.with_pcs.tsv)|any"
    "KINSHIP|@job|GRM (default: the structure step's cohort.pcrelate.grm.rds)|any"
    "HANDOFF_DIR|@job|the handoff bundle directory (default <repo>/data/handoff)|any"
    "GENO|@job|PLINK prefix for STRUCTURE_SOURCE=compute (default HANDOFF_DIR/genotypes/cohort.hardcall.maf01)|any"
    "PHENO_IN|@job|the phenotype file (default HANDOFF_DIR/phenotypes/phenotypes.tsv)|any"
    "KNOWN_LOCI|@job|known-loci table for GxG (default assets/known_leukemia_risk_loci.tsv)|any"
    "STRATA_FILE|@job|sample_id/stratum table the adapter checks --stratum against (default HANDOFF_DIR/ancestry/strata.tsv)|any"
    "ANC_INDEX_MAP|@job|anc_index/label map for numbered Tractor files (default HANDOFF_DIR/local_ancestry/flare_index_map.tsv)|any"
    "PRS_ANCESTRY_PROPS||global ancestry proportions weighting the combined PRS, LABEL:share,...; labels must match data/tractor/ancestries.txt|props"
    # The common-practice association engine (10 Dec 2026; slurm/submit_common_practice.sh, docs/COMMON_PRACTICE_2X2.md):
    # SAIGE (binary, quantitative) / SPACox (time-to-event) per GrafAnc stratum, then a fixed-effect IVW across strata
    "CP_GENO|@job|PLINK 1 hard calls the common-practice engine reads (default HANDOFF_DIR/genotypes/cohort.hardcall.maf01; the naive merge-first route's post-imputation set for the naive arm of the 2 x 2)|any"
    "CP_DOSAGE_VCF||common-practice engine: per-chromosome dosage VCF template with {chr} (FORMAT/DS) for the association tests; empty = the hard calls of CP_GENO|any"
    "CP_COVARIATES|sex,age_at_diagnosis|common-practice engine: covariates besides the within-stratum PCs (numeric phenotype columns)|names0"
    "CP_FACTOR_COVARIATES||common-practice engine: categorical covariates as 0/1 indicators against the reference level, column:reference_level or column:@largest (our FACTOR_COVARIATES syntax, e.g. cyto_risk:favorable); empty = none|factors"
    "CP_COX_STRATA||common-practice engine, time-to-event: column the SPACox null model is stratified on (as our COX_STUDY_TERM=strata on study_group); empty = none. SAIGE has no strata: give the column to CP_FACTOR_COVARIATES for binary / quantitative traits|names0"
    "CP_N_PCS|5|common-practice engine: PCs computed within each stratum (plink2 --pca on LD-pruned SNPs) and added to CP_COVARIATES|int1"
    "CP_MIN_MAC|20|common-practice engine: minor allele count from which SAIGE / SPACox test a variant (SAIGE's --minMAC)|int1"
    "CP_KING_CUTOFF|0.0884|common-practice engine, time-to-event: one of each pair above this KING kinship removed before SPACox (plink2 --king-cutoff; SPACox assumes unrelated people)|num"
    "CP_CHROMS|1-22|common-practice engine: chromosomes tested (numbers and ranges)|any"
    "CP_META_SE|model|common-practice meta-analysis across strata (bin/meta_analyze_strata.R --method fixed --se_source): model = each stratum weighted by its tool's SE (METAL's STDERR scheme, common practice); p = by the SE that agrees with its saddlepoint p (our engine's rule, SP-4)|enum:model,p"
)
declare -A RR_SET_BY=()
source "${_RR_BIN}/gwas_settings.sh"     # the settings file (gs_*): read by rr_default and rr_resolve_switches

# Refuse a launch that sets a switch name no script reads.
rr_refuse_unknown_switches() {
    local name
    for name in STRATUM_MIN_N BUNDLE_RULES TIME_COL EVENT_COL; do
        if [[ -n "${!name+x}" ]]; then
            if [[ "$name" == STRATUM_MIN_N ]]; then
                echo "REFUSED: STRATUM_MIN_N is set, but the scripts read MIN_STRATUM_N; set that instead" >&2
            elif [[ "$name" == TIME_COL || "$name" == EVENT_COL ]]; then
                echo "REFUSED: ${name} is set, but each survival trait has its own columns now: set ${name}_<trait> (e.g. ${name}_efs) instead" >&2
            else
                echo "REFUSED: ${name} is set, but no script reads it (it would be ignored); unset it" >&2
            fi
            return 1
        fi
    done
}

# rr_default NAME: the value a switch takes when the environment does not set it: the arm's (ARM),
# else the settings file's, else the built-in default from RR_SWITCHES (the only copy of it). Scripts
# use ${NAME:-$(rr_default NAME)} so a job submitted by hand gets the same value as a launch.
rr_default() {
    local entry name default
    if [[ -n "${ARM:-}" && "${ARM}" != all ]] && gs_arm_value "${ARM}" "$1"; then return 0; fi
    if gs_value "$1"; then return 0; fi
    for entry in "${RR_SWITCHES[@]}"; do
        IFS='|' read -r name default _ <<< "$entry"
        if [[ "$name" == "$1" ]]; then printf '%s' "$default"; return 0; fi
    done
    echo "rr_default: $1 is not in RR_SWITCHES (bin/run_record.sh)" >&2
    return 1
}

# rr_domain_problem NAME VALUE: prints why VALUE is outside NAME's domain, nothing if it is fine
rr_domain_problem() {
    local name="$1" value="$2" entry n domain="" x
    for entry in "${RR_SWITCHES[@]}"; do
        n="${entry%%|*}"; [[ "$n" == "$name" ]] && { domain="${entry##*|}"; break; }
    done
    local re_name='^[A-Za-z_][A-Za-z0-9_.]*$' re_num='^([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$'
    case "$domain" in
        bool) [[ "$value" == true || "$value" == false ]] || echo "use true or false" ;;
        int1) [[ "$value" =~ ^[1-9][0-9]*$ ]] || echo "use a whole number >= 1" ;;
        num)  { [[ "$value" =~ $re_num ]] && awk -v v="$value" 'BEGIN {exit !(v + 0 > 0)}'; } || echo "use a number > 0" ;;
        # p01: a p-value threshold that 0 switches off (REFIT_SCREEN_P has no separate on/off switch): 0 to 1, both ends
        # allowed; above 1 is refused here, before anything is queued, not in every array task (11 Dec 2026)
        p01)  { [[ "$value" =~ $re_num ]] && awk -v v="$value" 'BEGIN {exit !(v + 0 >= 0 && v + 0 <= 1)}'; } || echo "use a number from 0 to 1 (0 = off)" ;;
        p01open) { [[ "$value" =~ $re_num ]] && awk -v v="$value" 'BEGIN {exit !(v + 0 > 0 && v + 0 < 1)}'; } || echo "use a number strictly between 0 and 1" ;;
        maf)  { [[ "$value" =~ $re_num ]] && awk -v v="$value" 'BEGIN {exit !(v + 0 >= 0 && v + 0 < 0.5)}'; } || echo "use a number from 0 up to, not including, 0.5" ;;
        slurm_mem) [[ "$value" =~ ^[1-9][0-9]*[KMGT]?$ ]] || echo "use a whole number with K, M, G or T (e.g. 32G)" ;;
        slurm_time) [[ "$value" =~ ^([0-9]+-[0-9]{1,2}(:[0-9]{2}){0,2}|[0-9]+(:[0-9]{2}){0,2})$ ]] || echo "use minutes, H:MM:SS or D-H:MM:SS (e.g. 4:00:00)" ;;
        enum:*)
            x="${domain#enum:}"
            [[ ",${x}," == *",${value},"* ]] || { x="${x//,/, }"; echo "use ${x%, *} or ${x##*, }"; } ;;
        names|names0)
            if [[ -z "$value" ]]; then [[ "$domain" == names0 ]] || echo "use one or more comma-separated names"
            else
                local IFS=,; for x in $value; do
                    [[ "$x" =~ $re_name ]] || { echo "use comma-separated names (letters, digits, _ and .; '${x}' is not one)"; break; }
                done
            fi ;;
        props)
            local IFS=,; for x in $value; do
                [[ "$x" =~ ^[A-Za-z][A-Za-z0-9_]*:([0-9]+[.]?[0-9]*|[.][0-9]+)$ ]] || { echo "use LABEL:number,... ('${x}' is not one)"; break; }
            done ;;
        factors)
            local IFS=,; for x in $value; do
                [[ "$x" =~ ^[A-Za-z_][A-Za-z0-9_.]*:([A-Za-z0-9_.+-]+|@largest)$ ]] || { echo "use column:reference_level or column:@largest,... ('${x}' is not one)"; break; }
            done ;;
        levels)
            local IFS=,; for x in $value; do
                [[ "$x" =~ ^[A-Za-z_][A-Za-z0-9_.]*:[A-Za-z0-9_.+-]+(/[A-Za-z0-9_.+-]+)*$ ]] || { echo "use column:value/value/...,... ('${x}' is not one)"; break; }
            done ;;
        *) ;;
    esac
}

# rr_check_domains [NAME...]: refuse (return 1, one REFUSED line per problem) when a switch that
# is set lies outside its domain. Without names: every switch that has a value.
rr_check_domains() {
    local entry name problem bad=0 names=("$@")
    if [[ ${#names[@]} -eq 0 ]]; then for entry in "${RR_SWITCHES[@]}"; do names+=("${entry%%|*}"); done; fi
    for name in "${names[@]}"; do
        [[ -n "${!name+x}" ]] || continue
        problem="$(rr_domain_problem "$name" "${!name}")"
        [[ -z "$problem" ]] || { echo "REFUSED: ${name}=${!name}; ${problem}$([[ "${RR_SET_BY[$name]:-}" == settings ]] && gs_where "$name")" >&2; bad=1; }
    done
    return "$bad"
}

# Fill in every unset switch and export it, so every job of the launch sees the same value; remember
# where each value came from (RR_SET_BY): environment > arm:<label> (ARM) > settings (the settings
# file) > default (built-in) / job (chosen at run time). TIME_COL_<trait> / EVENT_COL_<trait> from the
# settings file are exported too. Call once, early, in the launcher; returns 1 (REFUSED on stderr)
# when the settings file or ARM is wrong.
rr_resolve_switches() {
    local entry name default arm="" key v
    gs_load || return 1
    if [[ -n "${ARM+x}" ]]; then arm="${ARM}"; else arm="${GS_VALUE[ARM]:-}"; fi
    if [[ -n "$arm" && "$arm" != all && -z "${GS_ARM[$arm]+x}" ]]; then
        echo "REFUSED: ARM=${arm}: no arm.${arm} line in ${GS_FILE:-the settings file (none is read: SETTINGS_FILE)}$([[ ${#GS_ARMS[@]} -gt 0 ]] && echo " (arms: ${GS_ARMS[*]})")" >&2
        return 1
    fi
    for entry in "${RR_SWITCHES[@]}"; do
        IFS='|' read -r name default _ <<< "$entry"
        if [[ -n "${!name+x}" ]]; then
            RR_SET_BY[$name]=environment
            export "${name}"
        elif [[ -n "$arm" && "$arm" != all ]] && v="$(gs_arm_value "$arm" "$name")"; then
            RR_SET_BY[$name]="arm:${arm}"
            export "${name}=${v}"
        elif [[ -n "${GS_LINE[$name]+x}" ]]; then
            RR_SET_BY[$name]=settings
            export "${name}=${GS_VALUE[$name]}"
        elif [[ "$default" == "@job" ]]; then
            RR_SET_BY[$name]=job
        else
            RR_SET_BY[$name]=default
            export "${name}=${default}"
        fi
    done
    for key in "${!GS_VALUE[@]}"; do      # one survival trait's columns, from the settings file
        [[ "$key" == TIME_COL_* || "$key" == EVENT_COL_* ]] || continue
        [[ -n "${!key+x}" ]] || export "${key}=${GS_VALUE[$key]}"
    done
}

# params.tsv to stdout: param, value, set_by (environment | default | job | bundle).
rr_params_tsv() {
    local entry name value
    printf 'param\tvalue\tset_by\n'
    for entry in "${RR_SWITCHES[@]}"; do
        IFS='|' read -r name _ <<< "$entry"
        value="${!name-}"
        printf '%s\t%s\t%s\n' "$name" "${value//[$'\t\n']/ }" "${RR_SET_BY[$name]:-unresolved}"
    done
    # Derived rows the launcher adds (e.g. each survival trait's columns): "name<TAB>value<TAB>set_by"
    if [[ -n "${RR_EXTRA_PARAMS:-}" ]]; then printf '%s\n' "${RR_EXTRA_PARAMS}"; fi
}

# git in the repo, as `cd && git` rather than `git -C`: after a conda activation the system git can be the one on PATH,
# and on mab it is older than 1.8.5 and has no -C, which made every record say "nogit" without a word (11 Dec 2026)
_rr_git()       { (cd "${_RR_REPO}" && git "$@"); }
_rr_git_sha()   { _rr_git rev-parse HEAD 2>/dev/null || echo nogit; }
_rr_git_short() { _rr_git rev-parse --short=7 HEAD 2>/dev/null || echo nogit; }

# rr_claim_run_dir ROOT [STAMP]: create ROOT/<run_id> and print the run_id. STAMP defaults to the
# current minute (yyyymmdd-HHMM).
rr_claim_run_dir() {
    local root="$1" stamp="${2:-$(date +%Y%m%d-%H%M)}" sha n
    sha="$(_rr_git_short)"
    mkdir -p "$root" || return 1
    for ((n = 1; n <= 999; n++)); do
        if mkdir "${root}/${stamp}_${sha}_${n}" 2>/dev/null; then
            echo "${stamp}_${sha}_${n}"
            return 0
        fi
    done
    echo "rr_claim_run_dir: no free run directory under ${root} for ${stamp}_${sha}" >&2
    return 1
}

# rr_preview_run_id ROOT: the run_id a launch now would get, without creating anything (dry run).
rr_preview_run_id() {
    local root="$1" stamp sha n
    stamp="$(date +%Y%m%d-%H%M)"
    sha="$(_rr_git_short)"
    for ((n = 1; n <= 999; n++)); do
        [[ -e "${root}/${stamp}_${sha}_${n}" ]] || { echo "${stamp}_${sha}_${n}"; return 0; }
    done
}

# rr_write_launch_record RUN_DIR LAUNCHER_COMMAND...: params.tsv, run_info.tsv, an empty jobs.tsv.
rr_write_launch_record() {
    local dir="$1"; shift
    local dirty=unknown
    if _rr_git rev-parse HEAD >/dev/null 2>&1; then
        if [[ -n "$(_rr_git status --porcelain --untracked-files=no 2>/dev/null)" ]]; then dirty=yes; else dirty=no; fi
    fi
    mkdir -p "${dir}/trace.d"
    rr_params_tsv > "${dir}/params.tsv"
    {
        printf 'key\tvalue\n'
        printf 'run_id\t%s\n' "$(basename "$dir")"
        printf 'git_commit\t%s\n' "$(_rr_git_sha HEAD)"
        printf 'uncommitted_changes\t%s\n' "$dirty"
        printf 'launched_at\t%s\n' "$(date -Is)"
        printf 'launch_host\t%s\n' "${HOSTNAME:-unknown}"
        printf 'launcher\t%s\n' "$*"
        printf 'partition\t%s\n' "${SLURM_PARTITION:-}"
        printf 'account\t%s\n' "${SLURM_ACCOUNT:-}"
        printf 'log_dir\t%s\n' "${LOG_DIR:-}"
        printf 'deferred\t%s\n' "${RR_DEFERRED:-}"
        printf 'run_label\t%s\n' "${RUN_LABEL:-}"
        printf 'results_dir\t%s\n' "${GWAS_RESULTS:-}"
    } > "${dir}/run_info.tsv"
    printf 'label\tjob_id\n' > "${dir}/jobs.tsv"
}

# rr_note_job RUN_DIR LABEL JOB_ID: one line of jobs.tsv per submitted job (launcher only).
rr_note_job() { printf '%s\t%s\n' "$2" "$3" >> "$1/jobs.tsv"; }

# ---------------------------------------------------------------------------
# In a job
# ---------------------------------------------------------------------------
RR_COLUMNS="step	slurm_id	job_id	array_job_id	array_task_id	host	env	yml_sha256	script_sha256	args	inputs_md5	start	end	exit_status	n_null	n_tested	n_pass_mac	n_failed"

# The program's counts file, set with rr_sidecar: bin/tractor_genesis_adapter.R writes
# <output_prefix>.run_counts.tsv (key<TAB>value; keys in bin/tractor_io.R, write_run_counts).
# Prints n_null, n_tested, n_pass_mac, n_failed and the task status, NA for anything absent.
rr_sidecar() { RR_SIDECAR="$1"; rm -f -- "$1"; }   # removed now, so a stale file from an earlier run is never read
_rr_sidecar_counts() {
    local f="${RR_SIDECAR:-}"
    if [[ -n "$f" && -s "$f" ]]; then
        awk -F'\t' '{v[$1] = $2} END {
            n = split("n_null n_tested n_pass_mac n_failed status", k, " ")
            for (i = 1; i <= n; i++) printf "%s%s", (i > 1 ? "\t" : ""), ((k[i] in v) && v[k[i]] != "" ? v[k[i]] : "NA") }' "$f"
    else
        printf 'NA\tNA\tNA\tNA\tNA'
    fi
}

_rr_clean() { local v="$1"; v="${v//[$'\t\n\r']/ }"; printf '%s' "${v:-NA}"; }

# inputs_md5: "path=md5;path=md5", paths relative to the repo when inside it.
_rr_md5_list() {
    local f out="" name m
    for f in "$@"; do
        [[ -n "$f" ]] || continue
        name="${f#"${_RR_REPO}"/}"
        if [[ -f "$f" ]]; then
            m="$(md5sum "$f" 2>/dev/null)" || m="unreadable"
            out+="${name}=${m%% *};"
        else
            out+="${name}=missing;"
        fi
    done
    printf '%s' "${out%;}"
}

_rr_write_row() {   # END EXIT_STATUS
    local tmp="${RR_PART}.tmp.$$"
    {
        printf '%s\t' "$(_rr_clean "$RR_STEP")" "$RR_SLURM_ID" "$(_rr_clean "${SLURM_JOB_ID:-}")" \
            "$(_rr_clean "${SLURM_ARRAY_JOB_ID:-}")" "$(_rr_clean "${SLURM_ARRAY_TASK_ID:-}")" \
            "$(_rr_clean "${HOSTNAME:-}")" "$(_rr_clean "${GWAS_ENV:-none}")" "$(_rr_clean "${GWAS_ENV_YML_SHA256:-}")" \
            "$RR_SCRIPT_SHA" "$(_rr_clean "$RR_ARGS")" "$(_rr_clean "$RR_INPUTS")" "$RR_START" "$1" "$2"
        _rr_sidecar_counts
        printf '\n'
    } > "$tmp" 2>/dev/null && mv -f "$tmp" "$RR_PART" 2>/dev/null
    return 0
}

_rr_on_exit() {
    local rc=$?
    _rr_write_row "$(date -Is)" "$rc"
}

# rr_begin STEP "ARGS" [INPUT_FILE...]
rr_begin() {
    RR_STEP="${1:?rr_begin: step name}"; RR_ARGS="${2:-}"
    shift
    if [[ $# -gt 0 ]]; then shift; fi
    local dir
    if [[ -n "${GWAS_RUN_DIR:-}" ]]; then
        dir="$GWAS_RUN_DIR"
    else
        # Submitted by hand, not by the launcher: one directory per Slurm job (all tasks of an array share it)
        GWAS_RUN_ID="direct_${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local$$}}"
        dir="${GWAS_RESULTS:-${_RR_REPO}/results}/run_record/${GWAS_RUN_ID}"
        export GWAS_RUN_ID GWAS_RUN_DIR="$dir"
    fi
    mkdir -p "${dir}/trace.d"
    if [[ -n "${SLURM_ARRAY_JOB_ID:-}" && -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
        RR_SLURM_ID="${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
    else
        RR_SLURM_ID="${SLURM_JOB_ID:-local$$}"
    fi
    RR_PART="${dir}/trace.d/${RR_STEP//[^A-Za-z0-9_.-]/_}.${RR_SLURM_ID}.tsv"
    RR_SCRIPT_SHA="$(sha256sum "$0" 2>/dev/null)" || RR_SCRIPT_SHA="NA"   # $0: the script this job runs
    RR_SCRIPT_SHA="${RR_SCRIPT_SHA%% *}"
    RR_INPUTS="$(_rr_md5_list "$@")"
    RR_START="$(date -Is)"
    _rr_write_row "" ""
    trap '_rr_on_exit' EXIT
    trap 'exit 143' TERM      # Slurm's time limit and scancel send SIGTERM first
    trap 'exit 130' INT
    trap 'exit 129' HUP
    echo "run record: ${RR_PART}"
}

# rr_args "ARGS" [INPUT_FILE...]: fill in the args and inputs_md5 columns once they are known.
rr_args() {
    RR_ARGS="${1:-}"
    if [[ $# -gt 0 ]]; then shift; fi
    RR_INPUTS="$(_rr_md5_list "$@")"
    _rr_write_row "" ""
}

# ---------------------------------------------------------------------------
# Finalise: trace.tsv and summary.md for one run directory (bin/run_record_finalize.sh)
# ---------------------------------------------------------------------------
# sacct output to TSV keyed on JobID: State, ExitCode, MaxRSS, Elapsed (one line per job or step).
_rr_sacct() {   # IDS(comma-separated) OUTFILE
    local ids="$1" out="$2" try
    : > "$out"
    [[ -n "$ids" ]] || return 0
    if ! command -v sacct >/dev/null 2>&1; then
        echo "rr_finalize: sacct is not on PATH; State, MaxRSS and Elapsed are NA" >&2
        return 0
    fi
    for ((try = 1; try <= ${RR_SACCT_TRIES:-3}; try++)); do
        sacct -j "$ids" --noheader --parsable2 --format=JobID,State,ExitCode,MaxRSS,Elapsed > "$out" 2>/dev/null || true
        # Accounting can lag a job's end by a few seconds: retry while a finished job has no MaxRSS yet
        if ! awk -F'|' '$1 ~ /\.batch$/ && $4 == "" {missing = 1} END {exit !missing}' "$out"; then break; fi
        sleep "${RR_SACCT_WAIT:-30}"
    done
}

rr_finalize() {
    local dir="$1" ids parts=()
    [[ -d "${dir}/trace.d" ]] || { echo "rr_finalize: ${dir} is not a run record directory" >&2; return 1; }
    shopt -s nullglob
    parts=("${dir}"/trace.d/*.tsv)
    shopt -u nullglob
    if [[ ${#parts[@]} -gt 0 ]]; then cat "${parts[@]}" > "${dir}/.rows.tsv"; else : > "${dir}/.rows.tsv"; fi

    # every Slurm id: the tasks that wrote a row, and every job the launcher submitted
    ids="$( { awk -F'\t' '$2 !~ /^local/ {print $2}' "${dir}/.rows.tsv"
              [[ -f "${dir}/jobs.tsv" ]] && awk -F'\t' 'NR > 1 && $2 != "" {print $2}' "${dir}/jobs.tsv"; } | sort -u | paste -sd, - )"
    _rr_sacct "$ids" "${dir}/.sacct.txt"

    # trace.tsv: each task row + State, MaxRSS, Elapsed from sacct; exit status from sacct when the
    # task never wrote one (killed outright); a row for each submitted job that never started a task.
    # sacct lines: <id>|State|ExitCode|MaxRSS|Elapsed for the job, then <id>.batch, <id>.extern, ...
    # The job line carries State, ExitCode and Elapsed; MaxRSS is on the .batch step line.
    local files=("${dir}/.sacct.txt" "${dir}/.rows.tsv")
    [[ -f "${dir}/jobs.tsv" ]] && files+=("${dir}/jobs.tsv")
    awk -F'\t' -v OFS='\t' -v header="${RR_COLUMNS}	state	max_rss	elapsed	exit_from	task_status" '
        FILENAME ~ /\.sacct\.txt$/ {
            split($0, f, "|"); id = f[1]; base = id; sub(/\..*$/, "", base)
            if (id == base)          { state[id] = f[2]; code[id] = f[3]; el[id] = f[5] }
            else if (id ~ /\.batch$/) { if (f[4] != "") rss[base] = f[4] }
            else if (f[4] != "" && !(base in other)) other[base] = f[4]
            next
        }
        FILENAME ~ /\.rows\.tsv$/ { row[++n] = $0; seen[$2] = 1; seen[$4] = 1; next }
        FILENAME ~ /jobs\.tsv$/ && FNR > 1 { label[$2] = $1; next }
        function norow(lbl, id, st, ex, from, elv) {     # a task or job with no row of its own
            print lbl, id, id, "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", ex, \
                  "NA", "NA", "NA", "NA", st, "NA", elv, from, "NA"
        }
        END {
            print header
            for (i = 1; i <= n; i++) {
                split(row[i], c, "\t"); id = c[2]; from = "trap"
                if (c[14] == "") {
                    from = "none"
                    if (id in code) { split(code[id], e, ":"); c[14] = (e[2] > 0) ? 128 + e[2] : e[1]; from = "sacct" }
                }
                line = c[1]; for (k = 2; k <= 18; k++) line = line OFS c[k]
                r = (id in rss) ? rss[id] : ((id in other) ? other[id] : "NA")
                print line, (id in state ? state[id] : "NA"), r, (id in el ? el[id] : "NA"), from, (c[19] == "" ? "NA" : c[19])
            }
            # Slurm knows of a task (or a whole job) that wrote no row: it never started (pending when
            # cancelled, e.g. after a failed dependency), or it died before rr_begin.
            for (k in state) {
                base = k; sub(/_.*$/, "", base)
                if (!(base in label) || (k in seen)) continue
                if (state[k] ~ /^(CANCELLED|PENDING)/) norow(label[base], k, state[k], "", "none", el[k])
                else { split(code[k], e, ":"); norow(label[base], k, state[k], (e[2] > 0) ? 128 + e[2] : e[1], "sacct", el[k]) }
                listed[base] = 1
            }
            for (j in label) if (!(j in seen) && !(j in listed)) norow(label[j], j, "NA", "", "none", "NA")
        }' "${files[@]}" > "${dir}/trace.tsv.tmp"
    mv -f "${dir}/trace.tsv.tmp" "${dir}/trace.tsv"
    rm -f "${dir}/.rows.tsv"
    # QC verdicts and sample accounting (CP-11): merge the per-row files into qc/qc_assertions.tsv
    # and qc/sample_accounting.tsv
    [[ -d "${dir}/qc" ]] && "${_RR_BIN}/qc_gate.sh" --collect --dir "${dir}/qc"
    # Genomic-control lambdas (30 Nov 2026): one file per combine job under lambda_gc.d/, merged here
    if [[ -d "${dir}/lambda_gc.d" ]]; then
        { printf 'trait\tstratum\tp_col\tlambda_gc\tn_p\tplot\n'; find "${dir}/lambda_gc.d" -name '*.tsv' -type f -exec cat {} + | sort; } > "${dir}/lambda_gc.tsv"
    fi
    # The lead SNPs and the validity floor (decision SP-3, 1 Dec 2026): one file per combine job under lead_snps.d/
    if [[ -d "${dir}/lead_snps.d" ]]; then
        { printf 'trait\tstratum\tmodel\tp_col\tthreshold\tn_below\tn_untestable\tn_listed\n'; find "${dir}/lead_snps.d" -name '*.tsv' -type f -exec cat {} + | sort; } > "${dir}/lead_snps.tsv"
    fi
    _rr_summary "$dir" > "${dir}/summary.md.tmp" && mv -f "${dir}/summary.md.tmp" "${dir}/summary.md"
    echo "rr_finalize: ${dir}/trace.tsv ($(( $(wc -l < "${dir}/trace.tsv") - 1 )) rows), ${dir}/summary.md"
}

_rr_info() { [[ -f "$1/run_info.tsv" ]] && awk -F'\t' -v k="$2" '$1 == k {print $2; exit}' "$1/run_info.tsv"; }

# summary.md's section on step 0's bundle intake (2 Dec 2026): the QC flags, the sex review and the sample exclusions,
# from params.tsv (QC_FLAGS, SEX_REVIEW, EXCLUDED_SAMPLES), excluded_samples.tsv (each ID with its reason) and the
# accounting rows of the steps that left them out
_rr_sample_qc() {
    local dir="$1" k v
    echo ""
    echo "## Step 0: the QC flags, the sex review and the sample exclusions"
    echo ""
    for k in QC_FLAGS SEX_REVIEW EXCLUDED_SAMPLES; do
        v=""; [[ -f "${dir}/params.tsv" ]] && v="$(awk -F'\t' -v k="$k" '$1 == k {print $2; exit}' "${dir}/params.tsv")"
        echo "- ${k}: ${v:-not recorded (no ${k} row in params.tsv)}."
    done
    if [[ -s "${dir}/excluded_samples.tsv" ]]; then
        echo ""
        echo "Left out of every analysis (EXCLUDE_SAMPLES; excluded_samples.tsv):"
        echo ""
        echo "| sample | reason |"; echo "|---|---|"
        awk -F'\t' '/^#/ {next} !h {h = 1; next} {gsub(/\|/, "/", $2); printf "| %s | %s |\n", $1, $2}' "${dir}/excluded_samples.tsv"
    fi
    if [[ -f "${dir}/qc/sample_accounting.tsv" ]] && awk -F'\t' 'NR > 1 && $1 ~ /sample_exclusion$/ {f = 1} END {exit !f}' "${dir}/qc/sample_accounting.tsv"; then
        echo ""
        echo "Per analysis, from qc/sample_accounting.tsv (one row per stratum and trait; every chromosome repeats it):"
        echo ""
        awk -F'\t' 'NR > 1 && $1 ~ /sample_exclusion$/ { k = $1 SUBSEP $2 SUBSEP $3; if (k in seen) next; seen[k] = 1
                         if (!h) { print "| step | stratum | trait | samples in | samples out | left out |"; print "|---|---|---|---|---|---|"; h = 1 }
                         printf "| %s | %s | %s | %s | %s | %s |\n", $1, $2, $3, $5, $6, $7 }' "${dir}/qc/sample_accounting.tsv"
    fi
}

_rr_summary() {
    local dir="$1"
    echo "# Run record $(basename "$dir")"
    echo ""
    echo "- launched: $(_rr_info "$dir" launched_at) on $(_rr_info "$dir" launch_host); git $(_rr_info "$dir" git_commit) (uncommitted changes: $(_rr_info "$dir" uncommitted_changes))"
    echo "- partition / account: $(_rr_info "$dir" partition) / $(_rr_info "$dir" account)"
    echo "- deferred: $(_rr_info "$dir" deferred)"
    echo "- finalised: $(date -Is)"
    if [[ -f "${dir}/params.tsv" ]]; then
        echo "- switches you set (every switch is in params.tsv): $(awk -F'\t' 'NR > 1 && $3 == "environment" {printf "%s%s=%s", sep, $1, $2; sep = ", "}' "${dir}/params.tsv")"
    fi
    # The unrelated-set step's warning (SURVIVAL_RELATEDNESS=unrelated, more than SURVIVAL_REMOVED_WARN_SHARE of an
    # analysis left out) and, with auto, the analyses whose primary survival model is the frailty model
    local rel_warn="" rel_frailty="" rel_bwarn="" rel_grm=""
    [[ -f "${dir}/relatedness.tsv" ]] && rel_warn="$(sed -n 's/^## warning=//p' "${dir}/relatedness.tsv" | head -1)"
    [[ -f "${dir}/relatedness.tsv" ]] && rel_frailty="$(sed -n 's/^## frailty_primary=//p' "${dir}/relatedness.tsv" | head -1)"
    [[ -f "${dir}/relatedness.tsv" ]] && rel_bwarn="$(sed -n 's/^## binary_warning=//p' "${dir}/relatedness.tsv" | head -1)"
    [[ -f "${dir}/relatedness.tsv" ]] && rel_grm="$(sed -n 's/^## grm_primary=//p' "${dir}/relatedness.tsv" | head -1)"
    [[ -z "$rel_warn" ]] || echo "- **WARNING (relatives in the survival analyses): ${rel_warn}.**"
    [[ -z "$rel_frailty" ]] || echo "- **The primary survival model is the frailty model in ${rel_frailty}.**"
    [[ -z "$rel_bwarn" ]] || echo "- **WARNING (relatives in the binary analyses): ${rel_bwarn}.**"
    [[ -z "$rel_grm" ]] || echo "- **The primary binary model is the GRM mixed model in ${rel_grm}.**"
    echo ""
    echo "## Tasks by step"
    echo ""
    echo "| step | tasks | exit 0 | non-zero | no exit status | skipped, stratum below MIN_STRATUM_N | largest MaxRSS | longest Elapsed |"
    echo "|---|---|---|---|---|---|---|---|"
    awk -F'\t' '
        function mib(x,   v, u) { if (x == "" || x == "NA") return -1; v = x + 0; u = substr(x, length(x))
            if (u == "K") return v / 1024; if (u == "M") return v; if (u == "G") return v * 1024; if (u == "T") return v * 1048576; return v / 1048576 }
        function secs(x,   d, p, n) { if (x == "" || x == "NA") return -1; d = 0
            if (x ~ /-/) { split(x, p, "-"); d = p[1]; x = p[2] }
            n = split(x, p, ":"); if (n == 3) return d * 86400 + p[1] * 3600 + p[2] * 60 + p[3]; if (n == 2) return d * 86400 + p[1] * 60 + p[2]; return x + 0 }
        NR == 1 { next }
        { s = $1; if (!(s in t)) order[++k] = s; t[s]++
          if ($14 == "") none[s]++; else if ($14 == 0) ok[s]++; else bad[s]++
          if ($23 == "skipped_below_min_stratum_n") skip[s]++
          r = mib($20);  if (r >= 0 && (!(s in maxr) || r > maxr[s])) { maxr[s] = r; maxrs[s] = $20 }
          e = secs($21); if (e >= 0 && (!(s in maxe) || e > maxe[s])) { maxe[s] = e; maxes[s] = $21 } }
        END { for (i = 1; i <= k; i++) { s = order[i]
            printf "| %s | %d | %d | %d | %d | %d | %s | %s |\n", s, t[s], ok[s], bad[s], none[s], skip[s], (s in maxrs ? maxrs[s] : "NA"), (s in maxes ? maxes[s] : "NA") } }' "${dir}/trace.tsv"
    echo ""
    echo "## Tasks that did not exit 0"
    echo ""
    awk -F'\t' 'NR > 1 && $14 != "0" { if (!h) { print "| step | slurm id | exit status | state | host |"; print "|---|---|---|---|---|"; h = 1 }
                printf "| %s | %s | %s | %s | %s |\n", $1, $2, ($14 == "" ? "none" : $14), $19, $6 }
                END { if (!h) print "None." }' "${dir}/trace.tsv"
    echo ""
    echo "## Adapter counts"
    echo ""
    echo "For gwas rows, n_null (samples in the null model), n_tested (variants with a joint P),"
    echo "n_pass_mac (variants where an ancestry passed the MAC gate), n_failed (tests that raised an"
    echo "error) and task_status come from the adapter's <output_prefix>.run_counts.tsv; NA elsewhere."
    awk -F'\t' 'NR > 1 && $1 == "gwas" { n++; if ($23 == "skipped_below_min_stratum_n") k++; if ($15 ~ /^[0-9]+$/) nn += $15; if ($16 ~ /^[0-9]+$/) nt += $16; if ($18 ~ /^[0-9]+$/) nf += $18 }
                 END { if (n) printf "\ngwas: %d tasks, %d skipped below MIN_STRATUM_N; %d variants tested, %d failed tests.\n", n, k, nt, nf }' "${dir}/trace.tsv"
    echo ""
    echo "## QC assertions"
    echo ""
    if [[ -f "${dir}/qc/qc_assertions.tsv" ]]; then
        echo "From qc/qc_assertions.tsv (one row per check per task; sample counts per join in qc/sample_accounting.tsv)."
        echo ""
        awk -F'\t' 'NR > 1 { if (!($1 in n)) order[++k] = $1; n[$1]++; v[$1, $2]++ }
            END { if (!k) { print "No assertion rows."; exit }
                  print "| assertion | rows | PASS | FAIL | INFO | OVERRIDE |"; print "|---|---|---|---|---|---|"
                  for (i = 1; i <= k; i++) { a = order[i]
                      printf "| %s | %d | %d | %d | %d | %d |\n", a, n[a], v[a, "PASS"], v[a, "FAIL"], v[a, "INFO"], v[a, "OVERRIDE"] } }' "${dir}/qc/qc_assertions.tsv"
        awk -F'\t' 'NR > 1 && ($2 == "FAIL" || $2 == "OVERRIDE") { if (!h) { print ""; print "Failed and overridden:"; print ""; h = 1 }
                    printf "- %s %s: %s\n", $2, $1, $4 }' "${dir}/qc/qc_assertions.tsv"
    else
        echo "No qc/ directory: no step filed a QC verdict in this run."
    fi
    echo ""
    echo "## Relatives in the survival and binary analyses"
    echo ""
    local rel_mode="" rel_desc="" bin_mode="" bin_desc=""
    if [[ -f "${dir}/params.tsv" ]]; then
        rel_mode="$(awk -F'\t' '$1 == "SURVIVAL_RELATEDNESS" {print $2; exit}' "${dir}/params.tsv")"
        rel_desc="$(awk -F'\t' '$1 == "SURVIVAL_ANALYSIS" {print $2; exit}' "${dir}/params.tsv")"
        bin_mode="$(awk -F'\t' '$1 == "BINARY_RELATEDNESS" {print $2; exit}' "${dir}/params.tsv")"
        bin_desc="$(awk -F'\t' '$1 == "BINARY_ANALYSIS" {print $2; exit}' "${dir}/params.tsv")"
    fi
    if [[ -n "$bin_desc" ]]; then echo "BINARY_RELATEDNESS=${bin_mode}: ${bin_desc}."; echo ""; fi
    if [[ -z "$rel_desc" && -z "$bin_desc" ]]; then
        echo "No survival or binary trait in this launch (no SURVIVAL_ANALYSIS or BINARY_ANALYSIS row in params.tsv)."
    else
        [[ -z "$rel_desc" ]] || echo "SURVIVAL_RELATEDNESS=${rel_mode}: ${rel_desc}."
        if [[ -s "${dir}/relatedness.tsv" ]]; then
            echo ""
            [[ -z "$rel_warn" ]] || { echo "**WARNING: ${rel_warn}.**"; echo ""; }
            [[ -z "$rel_frailty" ]] || { echo "**Frailty model primary: ${rel_frailty}.**"; echo ""; }
            [[ -z "$rel_bwarn" ]] || { echo "**WARNING (binary): ${rel_bwarn}.**"; echo ""; }
            [[ -z "$rel_grm" ]] || { echo "**GRM mixed model primary (binary): ${rel_grm}.**"; echo ""; }
            echo "The unrelated set of each analysis (step 1a; relatedness.tsv): kinship > $(sed -n 's/^## threshold=//p' "${dir}/relatedness.tsv" | head -1)" \
                 "($(sed -n 's/^## removes=//p' "${dir}/relatedness.tsv" | head -1)); ties: the lower call rate, then the seeded random pick" \
                 "(seed $(sed -n 's/^## seed=//p' "${dir}/relatedness.tsv" | head -1)); candidates: $(sed -n 's/^## candidates=//p' "${dir}/relatedness.tsv" | head -1);" \
                 "pairs among them by degree: $(sed -n 's/^## pairs_by_degree=//p' "${dir}/relatedness.tsv" | head -1); related pairs split across strata:" \
                 "$(sed -n 's/^## pairs_split_across_strata=//p' "${dir}/relatedness.tsv" | head -1); the samples left out, and why, in $(sed -n 's/^## removed=//p' "${dir}/relatedness.tsv" | head -1)."
            echo ""
            awk -F'\t' '/^##/ {next} !h {h = 1; for (i = 1; i <= NF; i++) c[$i] = i; b = ("binary_primary" in c)
                             print "| analysis | candidates | removed | kept | share removed | primary model (survival) | why |" (b ? " primary model (binary) | why |" : "")
                             print "|---|---|---|---|---|---|---|" (b ? "---|---|" : ""); next}
                        {printf "| %s | %s | %s | %s | %s | %s | %s |", $c["analysis"], $c["n_candidates"], $c["n_removed"], $c["n_kept"], $c["share_removed"], $c["primary"], $c["reason"]
                         if (b) printf " %s | %s |", $c["binary_primary"], $c["binary_reason"]; printf "\n"}' "${dir}/relatedness.tsv"
        elif [[ "$rel_mode" == unrelated || "$rel_mode" == auto || "$bin_mode" == unrelated || "$bin_mode" == auto ]]; then
            echo ""
            echo "No relatedness.tsv: the unrelated-set step (step 1a) did not finish; without its verdict unrelated_set no survival or binary GWAS task that reads the set passes its QC gate."
        fi
    fi
    echo ""
    echo "## Heterozygosity outliers (QC-3)"
    echo ""
    local het_mode="" het_desc=""
    if [[ -f "${dir}/params.tsv" ]]; then
        het_mode="$(awk -F'\t' '$1 == "HET_OUTLIERS" {print $2; exit}' "${dir}/params.tsv")"
        het_desc="$(awk -F'\t' '$1 == "HET_FLAGS" {print $2; exit}' "${dir}/params.tsv")"
    fi
    echo "HET_OUTLIERS=${het_mode:-not recorded}: ${het_desc:-no HET_FLAGS row in params.tsv}."
    if [[ -f "${dir}/qc/sample_accounting.tsv" ]] && awk -F'\t' 'NR > 1 && $1 ~ /het_outliers$/ {f = 1} END {exit !f}' "${dir}/qc/sample_accounting.tsv"; then
        echo ""
        echo "Left out (or, with keep, counted) per analysis, from qc/sample_accounting.tsv (one row per stratum and trait; every chromosome repeats it):"
        echo ""
        awk -F'\t' 'NR > 1 && $1 ~ /het_outliers$/ { k = $1 SUBSEP $2 SUBSEP $3; if (k in seen) next; seen[k] = 1
                         if (!h) { print "| step | stratum | trait | samples in | samples out | left out | how |"; print "|---|---|---|---|---|---|---|"; h = 1 }
                         printf "| %s | %s | %s | %s | %s | %s | %s |\n", $1, $2, $3, $5, $6, $7, $8 }' "${dir}/qc/sample_accounting.tsv"
    else
        echo ""
        echo "No heterozygosity rows in qc/sample_accounting.tsv (no GWAS, GxG or PRS-validation task filed one)."
    fi
    _rr_sample_qc "$dir"
    echo ""
    echo "## Lead SNPs and the validity floor (SP-3)"
    echo ""
    if [[ -s "${dir}/lead_snps.tsv" && "$(wc -l < "${dir}/lead_snps.tsv")" -gt 1 ]]; then
        echo "From lead_snps.tsv (STEP 2): variants are tested from MAC_MIN, but a survival or binary variant below LEAD_SNP_P"
        echo "counts as a lead SNP only through a testable test (TESTABLE_TOTAL / TESTABLE_JOINT 1; VALID_MAC_MIN, VALID_EVENTS_MIN);"
        echo "the untestable ones are left out of every lead-SNP list (the significant tables, GWAS_FILTER, the MR-MEGA lead list,"
        echo "the lead-SNP comparison). A quantitative trait is not filtered (NA)."
        echo ""
        awk -F'\t' 'NR == 1 { print "| trait | stratum | model | P column | below | left out as untestable | listed |"; print "|---|---|---|---|---|---|---|"; next }
                    { printf "| %s | %s | %s | %s < %s | %s | %s | %s |\n", $1, $2, $3, $4, $5, $6, $7, $8 }' "${dir}/lead_snps.tsv"
    else
        echo "No lead_snps.tsv: no combine job wrote the counts (STEP 2 did not run, or analysed no stratum)."
    fi
    echo ""
    echo "## Genomic inflation (lambda GC)"
    echo ""
    if [[ -s "${dir}/lambda_gc.tsv" && "$(wc -l < "${dir}/lambda_gc.tsv")" -gt 1 ]]; then
        echo "From lambda_gc.tsv (STEP 2, per trait and stratum; the QQ plots are next to each trait's results, under qq/)."
        echo ""
        awk -F'\t' 'NR == 1 { print "| trait | stratum | P column | lambda GC | P values |"; print "|---|---|---|---|---|"; next }
                    { printf "| %s | %s | %s | %s | %s |\n", $1, $2, $3, $4, $5 }' "${dir}/lambda_gc.tsv"
    else
        echo "No lambda: no combine job wrote one (STEP 2 did not run, or analysed no stratum)."
    fi
    echo ""
    echo "A job submitted later by a running job (the GxG heterogeneity job) is not waited for; run"
    echo "\`bin/run_record_finalize.sh ${dir}\` again once it has ended to add its row."
}
