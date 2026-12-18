# Ancestry-Aware GWAS Pipeline

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A523.04.0-23aa62.svg)](https://www.nextflow.io/)
[![License](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A comprehensive Nextflow pipeline for multi-ancestry genome-wide association studies (GWAS) with fine-mapping, meta-analysis, polygenic risk score calculation, and functional annotation. **Optimized for admixed populations** with Tractor, GENESIS, and SAIGE support.

## Overview

This pipeline addresses the critical need for ancestry-aware genetic analysis by:

1. **Ancestry-stratified GWAS**: Runs separate GWAS for each major ancestry group (EUR, AFR, EAS, SAS, AMR, MID, AAC, AHI, LAT1, LAT2, HET)
2. **Admixed-optimized analysis**: GENESIS, SAIGE, and **Tractor** for local ancestry-aware GWAS
3. **Multi-ancestry meta-analysis**: Uses MR-MEGA to model ancestry-correlated heterogeneity
4. **Within-ancestry fine-mapping**: PolyFun+SuSIE for annotation-prioritized fine-mapping
5. **Multi-ancestry fine-mapping**: MultiSuSiE for one trait at a time across the ancestry strata (each with its own estimates and in-sample LD; survival and quantitative traits), MG-FLASH-FM for related traits, SuSiE-ME as an option
6. **Ancestry-aware PRS**: Multiple methods including PRS-CSx, GAUDI, and local ancestry-informed approaches
7. **Heritability analysis**: Ancestry-specific h² and cross-ancestry genetic correlations (Nextflow: standard LDSC; cov-LDSC, S-LDXR and admix-kit r_admix through `bin/estimate_heritability.R` — status table in [docs/methods/HERITABILITY.md](docs/methods/HERITABILITY.md))
8. **Functional annotation**: MAGMA, FUMA, LAVA, FLAMES with cell-type specificity
9. **Diverse QTL colocalization**: Curated datasets beyond GTEx for blood/immune, mQTL, caQTL, and more
10. **Survival analysis**: SPA-Cox for time-to-event GWAS

## Key Features for Admixed Populations

### Tractor - Local Ancestry-Aware GWAS
Tractor decomposes genetic effects by ancestral origin in admixed individuals:
- **African American (AAC)**: 2-way admixture (EUR, AFR)
- **Latino (LAT1+LAT2 combined)**: 3-way admixture (EUR, AFR, NAT)
  - LAT1 = Mexican/Central American
  - LAT2 = Caribbean/South American
  - Combined for better statistical power

### GENESIS - Admixed Population GWAS
R/Bioconductor package optimized for:
- Complex population structure
- Related individuals (with kinship matrix)
- Heterogeneous ancestry

Relatives on the SLURM path (decided 30 Nov and 1 Dec 2026): binary and quantitative traits keep the GRM in the
GENESIS null. For the survival traits an unrelated set is chosen within each analysis (each ancestry stratum of a
launch, and POOLED; one of each pair above kinship 0.0884, 2nd degree or closer, removed before any fit, ties broken
by the call rate and then a seeded random pick), and per analysis the primary model is a standard Cox model on that
set when at most 5 % of its people leave it, because a Cox model assumes independent people and, with few relatives,
that costs little power and keeps the saddlepoint correction and the joint-test refit valid; above 5 % it is the Cox
frailty model on everyone (coxme, the GRM). The other model is the sensitivity analysis (`ARM=survival_frailty`,
`ARM=survival_unrelated`); SPAGRM, a saddlepoint test for related samples, keeps everyone (`SURVIVAL_RELATEDNESS=spagrm`,
`ARM=survival_spagrm`, 2 Dec 2026). The binary traits follow the same rule since 2 Dec 2026 (`BINARY_RELATEDNESS`:
logistic regression on the set, else the GENESIS logistic mixed model with the GRM; an arm such as
`arm.binary_grm = BINARY_RELATEDNESS=grm TRAITS_LIST=<trait>` runs the other model). This study declares no binary
trait since 11 Dec 2026 (owner decision D1), so its two binary arms are commented out in its settings file; the binary
model stays available for any `trait.<name> = binary`. The bundle's heterozygosity outliers (|z| > 4) are left out of every analysis
(`HET_OUTLIERS`; `ARM=het_keep_all` keeps them). See "Running on SLURM without Nextflow", step 3.

### SAIGE
Optimized for:
- Case-control imbalance
- Rare variants
- Large biobank data

## Pipeline Architecture

```
┌─────────────────┐
│   Input Data    │
│  (Genotypes +   │
│   Phenotypes)   │
└────────┬────────┘
         │
         ▼
┌─────────────────┐     ┌──────────────────────┐
│   QC + Ancestry │────▶│  Optional Ancestry   │
│    (GRAF-ANC)   │     │  Inference (or use   │
│                 │     │  pre-computed calls) │
└────────┬────────┘     └──────────────────────┘
         │
    ┌────┴────┬────────┬────────┬────────┬────────┬────────┬────────┐
    ▼         ▼        ▼        ▼        ▼        ▼        ▼        ▼
┌───────┐ ┌───────┐ ┌───────┐ ┌───────┐ ┌───────┐ ┌───────┐ ┌───────┐ ┌───────┐
│  EUR  │ │  AFR  │ │  EAS  │ │  SAS  │ │  AMR  │ │  MID  │ │  AAC  │ │ LATINO│
│ GWAS  │ │ GWAS  │ │ GWAS  │ │ GWAS  │ │ GWAS  │ │ GWAS  │ │Tractor│ │Tractor│
└───┬───┘ └───┬───┘ └───┬───┘ └───┬───┘ └───┬───┘ └───┬───┘ └───┬───┘ └───┬───┘
    │         │        │        │        │        │        │        │
    └────┬────┴────────┴────────┴────────┴────────┴────────┴────────┘
         │
         ▼
┌─────────────────┐
│   MR-MEGA       │
│  Meta-Analysis  │
└────────┬────────┘
         │
    ┌────┴─────────────┐
    ▼                  ▼
┌─────────────┐  ┌─────────────┐
│ Within-Anc  │  │ Multi-Anc   │
│ Fine-Map    │  │ Fine-Map    │
│ PolyFun+    │  │ MG-FLASH-FM │
│ SuSIE       │  │ MultiSuSiE  │
└──────┬──────┘  └──────┬──────┘
       │                │
       └────────┬───────┘
                ▼
┌───────────────────────────────────────────────────────────┐
│                    Downstream Analysis                     │
├─────────────┬─────────────┬──────────────┬────────────────┤
│     PRS     │ Heritability│ Colocalization│   Functional   │
│  PRS-CSx    │    LDSC     │ Diverse QTL  │     MAGMA      │
│  PRS-CS     │    GCTA     │   Datasets   │     FUMA       │
│   GAUDI     │  Cross-Anc  │              │     LAVA       │
│  LDpred2    │     rg      │              │    FLAMES      │
└─────────────┴─────────────┴──────────────┴────────────────┘
```

## Quick Start

```bash
# Basic run with REGENIE
nextflow run main.nf \
  --input samplesheet.csv \
  --phenotype_file phenotypes.txt \
  --phenotype_cols "trait1,trait2" \
  --outdir results \
  -profile docker

# With pre-computed ancestry calls (recommended)
nextflow run main.nf \
  --input samplesheet.csv \
  --phenotype_file phenotypes.txt \
  --phenotype_cols "WBC,Lymphocytes,Monocytes" \
  --covariate_cols "sex,age_at_diagnosis,wbc_dx_log10,PC1,PC2,PC3,PC4,PC5" \
  --run_ancestry_inference false \
  --ancestry_calls_file ancestry_calls.tsv \
  --gwas_tool genesis \
  --kinship_matrix grm.rds \
  --outdir results \
  -profile singularity

# For admixed populations with Tractor
nextflow run main.nf \
  --input samplesheet.csv \
  --phenotype_file phenotypes.txt \
  --phenotype_cols "trait1" \
  --run_tractor true \
  --local_ancestry_files local_ancestry.msp \
  --tractor_aac_pops "EUR,AFR" \
  --tractor_lat_pops "EUR,AFR,NAT" \
  --outdir results \
  -profile singularity

# For survival/time-to-event analysis
nextflow run main.nf \
  --input samplesheet.csv \
  --phenotype_file phenotypes.txt \
  --phenotype_cols "leukemia" \
  --survival_analysis true \
  --time_col "time_to_event" \
  --event_col "event_status" \
  --outdir results \
  -profile singularity
```

## Running on SLURM without Nextflow

The same `bin/` scripts also run as plain SLURM jobs from `slurm/`. The site settings to fill in
are in [docs/HPC_SITE.md](docs/HPC_SITE.md); the setup and check steps are in the combined runbook
(the harmonization repo's `genotyping_pipeline/benchmarking/SMOKE_RUNBOOK.md`, part "GWAS
pipeline"); the run record is described in [docs/WORKFLOW.md](docs/WORKFLOW.md), section 9. In short:

1. **Environments.** Build the four conda envs in `envs/` (`gwas-r`, `gwas-py`, `lai`, `mrmega`)
   into `$GWAS_ENVS_DIR`, run `bin/envs_tsv.sh` to record the sha256 of each yml in `envs.tsv`, and
   check them with `sbatch ... bin/check_envs.sh`. Every job starts with
   `source bin/activate_env.sh <env>`, which also puts `TMPDIR` on disk (`$SLURM_TMPDIR`, else
   `$GWAS_SCRATCH/tmp`), never on a tmpfs `/tmp`.
2. **Site settings.** `SLURM_PARTITION` and `SLURM_ACCOUNT` are required; the launcher refuses to
   start without them. No site path is written in any script.
   ```bash
   export SLURM_PARTITION=<partition> SLURM_ACCOUNT=<account> GWAS_ENVS_DIR=<dir> GWAS_SCRATCH=<dir>
   ```
3. **Launch**, from any directory; the dry run prints every sbatch line and submits nothing:
   ```bash
   slurm/submit_full_pipeline.sh --dry-run
   slurm/submit_full_pipeline.sh
   ```
   Step 0 ingests the population structure the handoff bundle ships (`HANDOFF_DIR`: cohort and
   within-stratum PCs, the GRM; `STRUCTURE_SOURCE=compute` recomputes it with PC-AiR / PC-Relate,
   as a comparator, only when asked). Step 0, the Tractor-GENESIS GWAS (traits × strata × 22
   chromosomes) and the combine + meta-analysis step always run. PRS, colocalization, PRS validation and GxG run only
   with `RUN_PRS=true`, `RUN_COLOC=true`, `RUN_VALIDATION=true` (needs `RUN_PRS`) and
   `RUN_GXG=true`; MR-MEGA (STEP 2b) only with `RUN_MRMEGA=true`, and MultiSuSiE fine-mapping of each survival and
   quantitative trait across the strata (STEP 2c, `MSUS_*` settings,
   [docs/methods/MULTISUSIE.md](docs/methods/MULTISUSIE.md)) only with `RUN_MULTISUSIE=true`. Every launch prints the
   ones it deferred, e.g. `deferred: PRS COLOC VALIDATION GXG MRMEGA MULTISUSIE (RUN_*=false)`.
   **What is analysed comes from the settings file**, `config/gwas_settings.txt` (this study's
   values; next section for another study). This study: `mrd_level`
   (quantitative, the four end-of-induction MRD levels as a linear trend), `efs` and `os`
   (time-to-event), each survival trait reading its own `<trait>_time` and `<trait>_event`; the
   launcher checks every column before queuing. Binary end-of-induction MRD (`mrd`, 0/1) is not
   analysed since 11 Dec 2026 (owner decision D1): MRD enters only as `mrd_level` and as the EFS/OS
   covariate below, and the `mrd` column stays in the bundle for the MRD arms. EFS and OS are counted from the end of induction
   (`TIME_ORIGIN=eoi`: time − `eoi_day`, children at or before it left out and counted, in the GWAS,
   PRS validation and GxG) and adjusted for `mrd_level` as one trend term
   (`COX_EXTRA_COVARIATES=mrd_level`); the covariates are sex, age at diagnosis, log10 WBC at
   diagnosis and cytogenetic risk (a categorical covariate: favorable, unfavorable or neutral, reference `favorable`), then the
   first `N_PCS_MODEL` PCs. `ARM=mrd_pos` / `ARM=mrd_neg` run EFS and OS within each MRD group
   without an MRD covariate, `ARM=all` runs the whole cohort and both
   (decided 17 Nov 2026; `docs/WORKFLOW.md` sections 3, 5 and 11).
   The number-changing switches (all recorded in the run record) include `MIN_STRATUM_N`, the
   smallest stratum analysed (default 50, decided 10 Nov 2026), and `MAC_MIN`, the minor allele
   count an ancestry's dose term needs (default 10; the handoff contract says 20, still open).
   `ASSOC_MODEL` picks the association model (`tractor`, the default, or `standard`: total dose and
   covariates only); `SPA_METHOD`, `JOINT_REFIT_P`, `FIRTH_EVENTS_MIN` and `VALID_*` set the small-sample
   corrections and the validity flags ([docs/methods/SPA_CORRECTION.md](docs/methods/SPA_CORRECTION.md)). Since
   1 Dec 2026 a survival or binary variant counts as a hit or a lead SNP only through a test whose validity flag is 1
   (each list says how many it left out), and the pooled file and MR-MEGA weight each stratum by `SE_P_*`, the SE that
   agrees with its corrected p. Since 10 Dec 2026 (the layered rule, `REFIT_SCREEN_P`, default 1e-4) a variant whose
   calibrated p (`P_TOTAL`, `P_<anc>`, `P_JOINT_ACAT`, and `P_JOINT` where it is the likelihood-ratio refit) is below the threshold is refitted with the real model (coxph,
   coxme on the frailty route, glm or lm) and its exact estimates written in new columns (`BETA_<anc>_EXACT`,
   `SE_<anc>_EXACT`, `P_<anc>_EXACT`, `BETA_TOTAL_EXACT`, `P_JOINT_LRT_EXACT`, `P_HET_EXACT`, `P_PH_*` for the
   proportional-hazards check, `REFIT_METHOD`): report effect sizes from those, not from the one-step `BETA` columns
   ([docs/SUMSTATS_SCHEMA.md](docs/SUMSTATS_SCHEMA.md), [SPA_CORRECTION.md section 12](docs/methods/SPA_CORRECTION.md)).
   **Relatives in EFS and OS** (decided 30 Nov and 1 Dec 2026): `SURVIVAL_RELATEDNESS=auto` (this study's setting)
   adds step 1a, which chooses an unrelated set within each analysis (each stratum, within its `SAMPLE_SUBSET`, and
   POOLED) from the PC-Relate kinship before any survival fit (one of each pair above `SURVIVAL_KIN_THRESH`, 0.0884 =
   2nd degree or closer, removed: the person with the most relatives first, ties to the lower call rate, then a seeded
   random pick, `SURVIVAL_TIE_SEED`; no outcome is read). Per analysis, when at most `SURVIVAL_REMOVED_WARN_SHARE`
   (5 %) of its candidates leave the set, its survival GWAS is a Cox model on the set, without the GRM; above it, the
   Cox frailty model on everyone with the GRM (no joint-test refit; its saddlepoint ignores relatedness; it needs
   coxme). Every table and the run record say which, and the share. `ARM=survival_frailty` and
   `ARM=survival_unrelated` run the other model as the sensitivity analysis. `SURVIVAL_RELATEDNESS=spagrm` (2 Dec 2026,
   `ARM=survival_spagrm`) keeps everyone in an ordinary Cox model and takes `P_TOTAL` from SPAGRM (R package GRAB),
   the ancestry-specific tests left empty ([docs/methods/SPA_CORRECTION.md](docs/methods/SPA_CORRECTION.md) section 10).
   **Relatives in binary traits** (2 Dec 2026): `BINARY_RELATEDNESS=auto` applies the same rule and the same sets to the binary
   traits (logistic regression on the set, else the GENESIS logistic mixed model with the GRM, whose uncorrected joint
   test every table then states); an arm with `BINARY_RELATEDNESS=grm` or `unrelated` runs the other model. This study
   has no binary trait since 11 Dec 2026 (owner decision D1: binary MRD is out; `mrd_level` is quantitative), so
   `arm.binary_grm` and `arm.binary_unrelated` are commented out in its settings file. Quantitative traits keep the GRM
   ([docs/WORKFLOW.md](docs/WORKFLOW.md) section 3). **Heterozygosity outliers** (1 Dec 2026):
   `HET_OUTLIERS=exclude` leaves the bundle's |z| > 4 outliers out of every analysis, counted; `ARM=het_keep_all`
   keeps them. **Sex review and sample exclusions** (2 Dec 2026): every launch compares the bundle's sex check
   (`qc/sex_check.tsv`) with the phenotype file's sex and lists the samples to look at in `results/qc/sex_review.tsv`,
   removing nobody; it also counts what the harmonization run flagged but kept (`qc/flags_*.tsv`). Once reviewed,
   `bin/make_exclusion_list.sh --ids <ID>,<ID> --out data/excluded_samples.tsv` writes a list, and
   `EXCLUDE_SAMPLES` leaves its samples out of every analysis, each counted and its reason recorded
   ([docs/WORKFLOW.md](docs/WORKFLOW.md) section 10, "Step 0").
   **Study in EFS and OS** (decided 1 Dec 2026): `COX_STUDY_TERM=strata` makes the main survival model a Cox model
   stratified on the study group (`study_group`): one SNP hazard ratio from all children, each study its own baseline
   hazard. Study as a factor covariate (`covariate`, which assumes the gap between two studies is the same at every
   follow-up time) is fitted beside it for the lead SNPs, as the sensitivity analysis
   (`results/gwas/<trait>/study_term_sensitivity.tsv`). In each analysis a study group with fewer than
   `MIN_EVENTS_PER_STUDY` (10) events is merged with the study period closest to its own: the largest overlap as a share
   of the two periods' combined span (`STUDY_MERGE_OVERLAP=share`; `years` for the overlap in years), else the nearest,
   from the enrolment-period table `STUDY_PERIODS` (this study: `config/study_periods.tsv`; template
   `config/study_periods.template.tsv`); without
   it a merge is refused, never made by another rule; every merge is in `results/gwas/<trait>/study_merges.tsv`. With one
   study (e.g. `SAMPLE_SUBSET=study_group=REDIAL`) the term is a no-op. Binary and quantitative traits are unchanged
   ([docs/WORKFLOW.md](docs/WORKFLOW.md) section 3, "The study term").
4. **Ancestries per stratum.** Each stratum needs `data/tractor/<stratum>/ancestries.txt`, the
   ancestry labels its Tractor files carry; GxG's pooled task and PRS read the cohort-wide
   `data/tractor/ancestries.txt` ([docs/HANDOFF_CONTRACT.md](docs/HANDOFF_CONTRACT.md)). Tractor
   files are read by ancestry label, or through `data/tractor/flare_index_map.tsv` when numbered;
   never by their position in the list. The strata are the bundle's (`ancestry/strata.tsv`; set
   `STRATA_LIST` to run fewer). The adapter checks every sample against its stratum in that
   file (`STRATA_FILE`, default `HANDOFF_DIR/ancestry/strata.tsv`); a stratum under
   `MIN_STRATUM_N` analysable samples is skipped, and the run record says so.
5. **Run record.** Each launch writes `results/run_record/<run_id>/`: `params.tsv` (every
   number-changing switch) at launch, a row per task as it runs, and `trace.tsv` (with MaxRSS and
   Elapsed from `sacct`, and the adapter's sample and variant counts) and `summary.md` once the final
   job, which waits on all the others, has run.
6. **Switches.** Every number-changing switch has one built-in default and a domain (`RR_SWITCHES`,
   `bin/run_record.sh`); the settings file sets this study's values, and an environment variable of
   the same name beats both for one launch. A value outside its domain is refused before anything
   is queued (naming the settings-file line it came from), and `params.tsv` records every value and
   where it came from (`default` / `settings` / `arm:<label>` / `environment`). `RUN_LABEL=<name>`
   writes a sensitivity arm under `results/<name>/`; `PC_SCALE` and `MIX_RETAIN` are two such arms
   ([docs/WORKFLOW.md](docs/WORKFLOW.md) section 9).
7. **QC gates.** Steps file QC verdicts and per-join sample counts into the run record's `qc/`;
   each GWAS task requires the structure step's `pcair_pc_merge` (a survival task with `SURVIVAL_RELATEDNESS`
   auto or unrelated, or a binary task with `BINARY_RELATEDNESS` auto or unrelated, also step 1a's `unrelated_set`), the combine job the adapter's join checks (and `adapter_study_term`, the study term). A failed **or missing** verdict stops the job (exit 3);
   `QC_GATE_OVERRIDE=<id>` proceeds on purpose and is recorded
   ([docs/WORKFLOW.md](docs/WORKFLOW.md) section 10).

Logs go to `<repo>/logs/` (absolute paths; `LOG_DIR` to change). The wrappers under `shell/` are
debug-only, not the execution path. `tests/test_chassis.sh` checks all of this locally with fake
`sbatch`, `sacct` and `conda`.

## Using the pipeline for another study

Nothing specific to this study is built into the code: the traits and their models, the time
origin, the covariates (and which are categorical, with which reference level), the subset arms,
the protocol days the bundle checker enforces and the lead-SNP threshold are all settings. Another
study edits one text file and ships its own phenotype columns:

1. Copy the generic example, which has one binary and one quantitative trait, no survival trait and
   no landmark: `cp config/gwas_settings.example_generic.txt config/my_study.txt`.
2. Edit it: one `name = value` per line, `#` comments. Declare each trait as
   `trait.<column> = binary | quantitative | survival[:<time column>:<event column>]`; categorical
   covariates as `FACTOR_COVARIATES = column:reference_level,...`; subset arms as
   `arm.<label> = SWITCH=value ...` (run with `ARM=<label>`). Every switch, with what it does and
   what it accepts, is in `config/gwas_settings.txt`; the full list is `RR_SWITCHES` in
   `bin/run_record.sh`. An unknown name, a name given twice or an out-of-range value stops the
   launch and names the line.
3. Ship a handoff bundle whose `phenotypes/phenotypes.tsv` has the columns the settings name
   ([docs/HANDOFF_CONTRACT.md](docs/HANDOFF_CONTRACT.md), "Columns that follow from the settings")
   and whose `phenotypes/covariates.txt` lists the study's covariates.
4. Check and dry-run with that file:
   ```bash
   bin/check_handoff_bundle.sh data/handoff --settings config/my_study.txt
   SETTINGS_FILE=config/my_study.txt slurm/submit_full_pipeline.sh --dry-run
   ```
   An environment variable still overrides one setting for one launch, e.g.
   `SETTINGS_FILE=config/my_study.txt MAC_MIN=20 slurm/submit_full_pipeline.sh`.

## Input Requirements

### Samplesheet

Create a CSV file with genotype file paths:

```csv
sample_id,cohort,bed,bim,fam
study1,cohort_A,/path/to/study1.bed,/path/to/study1.bim,/path/to/study1.fam
study2,cohort_B,/path/to/study2.bed,/path/to/study2.bim,/path/to/study2.fam
```

Supported formats: PLINK1 (bed/bim/fam), PLINK2 (pgen/pvar/psam), BGEN, VCF

### Phenotype File

Tab-separated file with sample IDs and phenotype values:

```
IID	trait1	trait2	age	sex	PC1	PC2	PC3	PC4	PC5
sample1	25.3	170.2	45	1	0.01	-0.02	0.005	0.001	-0.003
sample2	28.1	165.8	38	2	-0.01	0.03	-0.002	0.004	0.001
```

**Sex:** enter sex as 1 = male, 2 = female; any other value stops the launch, which names the value and its sample so
it can be corrected. An empty cell or `NA` means unknown: the launch accepts it and does not compare that sample's sex
with its genotypes, but a model with sex as a covariate (this study's) leaves the sample out as an incomplete case,
counted. (This is the REDIAL phenotype file's coding, confirmed by the owner on 4 Dec 2026, and the built-in
`SEX_CODES`; a file coded otherwise needs `SEX_CODES` in `config/gwas_settings.txt`. The launch checks this column
while comparing it with the handoff bundle's sex check, `qc/sex_check.tsv`, so a bundle without that file is not
checked; [docs/WORKFLOW.md](docs/WORKFLOW.md) section 10, "Step 0".)

### Pre-computed Ancestry Calls (Optional but Recommended)

If you have pre-computed ancestry calls, provide a TSV file:

```
IID	ancestry
sample1	EUR
sample2	AFR
sample3	AAC
sample4	LAT1
```

## Key Parameters

### Ancestry Options

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--run_ancestry_inference` | `false` | Run ancestry inference in pipeline |
| `--ancestry_calls_file` | `null` | Pre-computed ancestry calls file |
| `--ancestry_method` | `graf-anc` | Method: graf-anc, admixture, pca |
| `--ancestry_groups` | `EUR,AFR,EAS,SAS,AMR,MID,AAC,AHI,LAT1,LAT2,HET` | Ancestry groups |
| `--min_ancestry_n` | `100` | Minimum samples per ancestry |

### GWAS Tools

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--gwas_tool` | `regenie` | Tool: regenie, saige, bolt-lmm, plink2, **genesis** |
| `--gwas_model` | `additive` | Model: additive, dominant, recessive |
| `--kinship_matrix` | `null` | Pre-computed kinship matrix (for GENESIS) |
| `--p_threshold` | `5e-8` | Genome-wide significance threshold |

### Tractor (Local Ancestry-Aware GWAS)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--run_tractor` | `false` | Run Tractor for admixed populations |
| `--tractor_groups` | `AAC,LATINO` | Groups for Tractor (LATINO = LAT1+LAT2) |
| `--tractor_aac_pops` | `EUR,AFR` | Ancestral populations for African American |
| `--tractor_lat_pops` | `EUR,AFR,NAT` | Ancestral populations for Latino |
| `--local_ancestry_files` | `null` | Local ancestry MSP files (RFMix format) |

### Survival Analysis (SPA-Cox)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--survival_analysis` | `false` | Run time-to-event GWAS |
| `--time_col` | `null` | Time-to-event column name |
| `--event_col` | `null` | Event indicator column (1=event, 0=censored) |

### Meta-Analysis

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--meta_method` | `mr-mega` | Method: mr-mega, metal, metasoft |
| `--mr_mega_env` | `false` | Include environmental variable |

### Fine-Mapping

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--within_ancestry_fm` | `polyfun-susie` | Within-ancestry method |
| `--multi_ancestry_fm` | `mg-flash-fm` | Multi-ancestry method for related traits (`mg-flash-fm`, `multisusie`, `susie-me`) |
| `--single_trait_fm` | `multisusie` | Multi-ancestry method for one trait at a time (`multisusie`, `susie-me`); `multisusie` fine-maps the Tractor-GENESIS groups and needs `--run_tractor` |
| `--related_traits` | `true` | Whether traits are related |
| `--multisusie_*` | see `nextflow.config` | MultiSuSiE settings (hit threshold 5e-6, 3 Mb windows every 1 Mb, L 10, rho 0.75, MAC 20, ...): the same defaults as the SLURM route's `MSUS_*` ([docs/methods/MULTISUSIE.md](docs/methods/MULTISUSIE.md)) |

### Colocalization & QTL Datasets

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--use_curated_qtl` | `true` | Use curated diverse QTL datasets |
| `--qtl_ancestry_matching` | `true` | Match QTL datasets to GWAS ancestry |
| `--custom_qtl_datasets` | `null` | Path to custom QTL samplesheet |

**Curated QTL datasets include:**
- **Blood/Immune**: OneK1K (14 immune cell types), DICE, BLUEPRINT, eQTLGen
- **African ancestry**: GENOA (mQTL/eQTL), AFGR (caQTL)
- **Multi-ethnic**: MESA (EUR, AFR, HISP, EAS), TOPMed
- **Methylation**: GENOA mQTL, GoDMC, BLUEPRINT mQTL
- **Chromatin accessibility**: DICE caQTL, BLUEPRINT hQTL
- **Single-cell**: OneK1K, HCA Immune Atlas

### PRS Methods

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--prs_methods` | `prs-csx,prs-cs,gaudi,ldpred2` | PRS methods to run |
| `--prs_validation` | `true` | Validate PRS in target cohort |
| `--prs_best_method` | `true` | Determine best method per ancestry |

## Ancestry Groups

| Code | Description | Tractor Support |
|------|-------------|-----------------|
| EUR | European | - |
| AFR | African | - |
| EAS | East Asian | - |
| SAS | South Asian | - |
| AMR | Native American | - |
| MID | Middle Eastern | - |
| AAC | African American (admixed) | Yes (2-way: EUR,AFR) |
| AHI | American Hispanic (admixed) | Yes (3-way: EUR,AFR,NAT) |
| LAT1 | Latino Type 1 (Mexican/Central American) | Combined as LATINO |
| LAT2 | Latino Type 2 (Caribbean/South American) | Combined as LATINO |
| HET | Heterogeneous/Other | - |

## Output Structure

```
results/
├── ancestry/
│   ├── graf/                    # GRAF ancestry calls
│   └── stratified/              # Ancestry-stratified genotypes
├── gwas/
│   ├── {ancestry}/{trait}/      # Per-ancestry GWAS results
│   └── tractor/                 # Tractor results (AAC, LATINO)
│       ├── AAC/                 # 2-way admixture results
│       └── LATINO/              # 3-way admixture results (LAT1+LAT2)
├── survival/
│   └── {ancestry}/{trait}/      # SPA-Cox survival GWAS
├── meta_analysis/
│   └── {trait}/                 # MR-MEGA meta-analysis
├── fine_mapping/
│   ├── {ancestry}/{trait}/      # Within-ancestry fine-mapping
│   └── multi_ancestry/{trait}/  # Multi-ancestry fine-mapping (multisusie/: PIPs, credible sets, windows)
├── prs/
│   └── {trait}/                 # PRS weights and scores
├── heritability/
│   └── {ancestry}/{trait}/      # h² estimates
├── functional/
│   └── {trait}/                 # Functional annotations
├── colocalization/
│   └── {trait}/                 # Colocalization results
├── plots/
│   └── {trait}/                 # Manhattan, QQ, regional plots
└── reports/
    ├── multiqc_report.html      # MultiQC report
    └── ancestry_gwas_report.html # Custom pipeline report
```

## Methods Description

### Tractor
Local ancestry-aware GWAS that decomposes genetic effects by ancestral origin:
- Extracts ancestry-specific haplotype dosages from local ancestry calls
- Tests for ancestry-specific effects and heterogeneity
- Particularly powerful for identifying ancestry-specific associations

### GENESIS
R/Bioconductor package for:
- Mixed model association testing accounting for population structure and relatedness
- Score, Wald, and BinomiRare tests
- PC-AiR for ancestry inference in related samples
- PC-Relate for kinship estimation in structured populations

### SPA-Cox
Saddlepoint approximation for Cox proportional hazards GWAS:
- Efficient for large-scale survival analysis
- Handles time-to-event outcomes (e.g., disease onset, death)
- Accounts for censoring
- Assumes unrelated people: on the SLURM path each survival analysis is run on its own unrelated set unless more
  than 5 % of its people are related, when the frailty model on everyone is primary (above, GENESIS); SPAGRM, its
  extension to related samples, is `SURVIVAL_RELATEDNESS=spagrm` (2 Dec 2026)

### MR-MEGA Meta-Analysis
Meta-regression of genetic association data:
- Models allelic effects as a function of axes of genetic variation
- Accounts for ancestry-correlated heterogeneity
- Detects residual heterogeneity beyond ancestry

### PolyFun+SuSIE Fine-Mapping
Annotation-informed fine-mapping:
- PolyFun: Functional annotation-informed prior probabilities
- SuSIE: Sum of Single Effects regression for multiple causal variants
- 95% credible set construction

### MultiSuSiE, MG-FLASH-FM & SuSIE-ME
Multi-ancestry fine-mapping:
- **MultiSuSiE** (Rossen et al. 2026): one trait across the ancestry strata. Loci are chosen from the hits of the
  strata and of their fixed-effect meta-analysis (P < 5e-6, 3 Mb windows, the paper's rule); each stratum then enters
  with its own estimates and its own in-sample LD, and the causal effects may differ between strata. Survival traits
  use a Cox adaptation (population size N, residual variance fixed at 1), checked by simulation. Outputs: a PIP per variant and 95 % credible
  sets with their purity ([docs/methods/MULTISUSIE.md](docs/methods/MULTISUSIE.md))
- **MG-FLASH-FM**: For related traits (shares information across traits)
- **SuSIE-ME**: For single/unrelated traits (an option)

### PRS-CSx & GAUDI
Cross-population PRS:
- **PRS-CSx**: Coupled continuous shrinkage priors across ancestries
- **GAUDI**: Local ancestry-informed PRS for admixed individuals

## Citation

If you use this pipeline, please cite:

```
[Pipeline citation - to be added]

Key methods:
- REGENIE: Mbatchou et al. (2021) Nature Genetics
- SAIGE: Zhou et al. (2018) Nature Genetics
- GENESIS: Gogarten et al. (2019) Bioinformatics
- Tractor: Atkinson et al. (2021) Nature Genetics
- MR-MEGA: Magi et al. (2017) Nature Genetics
- PolyFun: Weissbrod et al. (2020) Nature Genetics
- SuSIE: Wang et al. (2020) J R Stat Soc B
- SuSiE-RSS: Zou et al. (2022) PLoS Genetics
- MultiSuSiE: Rossen et al. (2026) Nature Genetics
- PRS-CSx: Ruan et al. (2022) Nature Genetics
- GAUDI: Marnetto et al. (2020) Nature Communications
```

## Requirements

- Nextflow >= 23.04.0
- Container runtime: Docker, Singularity, or Apptainer
- OR Conda/Mamba for local execution
- For the SLURM path without Nextflow: Slurm and conda (or mamba), with the envs in `envs/`
  (see "Running on SLURM without Nextflow" above)

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contributing

Contributions are welcome! Please read our [contributing guidelines](CONTRIBUTING.md) first.

## Support

- [Open an issue](https://github.com/your-org/ancestry-aware-gwas/issues)
- [Documentation](https://your-org.github.io/ancestry-aware-gwas/)
