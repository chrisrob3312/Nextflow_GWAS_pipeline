# Pipeline workflow: what happens to the data, module by module

This is the current data flow for the multi-ancestry leukemia GWAS pipeline.
Boxes are Nextflow subworkflows or processes; every arrow is a file handed from
one module to the next. The same steps exist as SLURM array scripts under
`slurm/` (section 6), which call the same `bin/` scripts.

## 0. Inputs: what the pipeline expects at the start

| Input | Param | Format | Notes |
|---|---|---|---|
| Samplesheet | `input` | CSV, header. Required column `sample_id` (one row per genotype set, e.g. per cohort), plus ONE of: `bed,bim,fam` / `pgen,pvar,psam` / `bgen,sample[,bgi]` / `vcf[,vcf_index]`; optional `cohort` | Validated by `bin/check_samplesheet.py`; non-PLINK1 sets are converted to bed/bim/fam in QC |
| Phenotype file | `phenotype_file` | TSV, header. **`FID` and `IID` must be the first two columns** (REGENIE, SAIGE, SPA-Cox require it; the R scripts accept `IID` or `sample_id`). `IID` must match the genotype sample IDs | Nothing is inferred from the file |
| Traits | `phenotype_cols` | comma list of column names | **Traits are exactly these columns.** `binary_traits` (0/1) and `survival_traits` (needs `<trait>_time`, `<trait>_event`) pick the model; anything else is quantitative |
| Covariates | `covariate_cols` | comma list of column names | **Covariates are exactly these columns.** List `PC1..PCn` here; with `run_pcair = true` they are replaced by PC-AiR PCs before any model runs |
| Ancestry labels | `gxg_ancestry_col` (default `GRAF_ANC`) | a column of the phenotype file | GRAF-ANC codes or labels; used by GxG and PRS validation to stratify |
| Ancestry calls | `ancestry_calls_file` (when `run_ancestry_inference = false`) | TSV/CSV: `sample_id`, `ancestry` (codes or labels) | Normalised by `ANCESTRY_CALLS_PREPARE`; defines the per-ancestry strata (N ≥ `min_ancestry_n`) |
| Local ancestry | Nextflow: `local_ancestry_files`, `local_ancestry_format`; SLURM: the bundle's `local_ancestry/` (its manifest's `# lai_method`) | RFMix v2 `*.msp.tsv` (default: `rfmix`, also spelt `rfmix2`) or FLARE `*.anc.vcf.gz` (`flare`) | Produced by the genotyping pipeline (RFMix v2 default, FLARE optional); required for Tractor (`run_tractor`). Nextflow: FLARE is converted to MSP by `LAI_FLARE_TO_MSP` (`bin/flare_to_msp.py`), then `TRACTOR_EXTRACT_TRACTS` (`bin/extract_tractor_tracts.py`) builds the Tractor files, both covered by `tests/test_tractor_tools.py`; SLURM: steps 0b-0d (`bin/la_to_tractor.sh`, section 6). Both write `<prefix>.hapcount.<LABEL>.txt.gz` and `<prefix>.dosage.<LABEL>.txt.gz` (CHROM POS ID REF ALT, then the samples) |
| Kinship / GRM | none needed | produced by `GENESIS_PCAIR_PCRELATE` | `kinship_matrix` is only read when `run_pcair = false`. On the SLURM path the bundle ships both: the GRM goes into the binary / quantitative nulls (and the survival frailty model, where it is an analysis's primary model or the sensitivity arm), the kinship chooses the survival traits' unrelated set of each analysis (section 3) |
| LD reference | `ld_reference_dir` | directory with `<ancestry>.bed/bim/fam` (cohort-specific from `calculate_cohort_ld.R`, or a panel) | SuSiE-RSS, PRS, coloc |
| QTL datasets | `custom_qtl_datasets` / `eqtl_datasets` | CSV: `name,type,path[,ancestry,tissue]` | plus the curated megaset via `download_qtl_datasets.R` |

Example phenotype file:

```
FID   IID   sample_id   mrd   mrd_level  eoi_day  efs_time  efs_event  os_time  os_event  protocol  study_group  sex  age_at_diagnosis  wbc_dx_log10  cyto_risk  PC1 ... PC5
```
(`mrd_level` 1–4 = < 0.01 %, 0.01–0.099 %, 0.1–0.99 %, ≥ 1 % at the end of induction; `eoi_day` and the
`*_time` columns in days from diagnosis; `eoi_day` the protocol day: 29 in COG and REDIAL (REDIAL converted to the COG format, 18 Nov 2026), 46 in St. Jude;
`study_group` one of `COG_P9900`, `COG_AALL0232_0331`, `SJ_TXV`, `REDIAL`; `cyto_risk` one of `favorable`, `unfavorable`, `neutral`)
with `phenotype_cols = 'mrd_level,efs,os'`, `survival_traits = 'efs,os'` (`mrd_level`,
in neither list, runs as quantitative; no `binary_traits` since 11 Dec 2026, when the owner took binary end-of-induction
MRD, `mrd`, out of the GWAS: decision D1; the `mrd` column stays, as the MRD arms' subset column),
`covariate_cols = 'sex,age_at_diagnosis,wbc_dx_log10,PC1,PC2,PC3,PC4,PC5'` on the Nextflow path (which has no categorical
covariates yet: section 11). The SLURM path reads all of this from `config/gwas_settings.txt` (section 5).

## 1. End-to-end overview

```mermaid
flowchart TD
    IN["INPUTS<br/>samplesheet (PLINK bed/bim/fam)<br/>phenotype TSV (sample_id, traits, covariates, GRAF_ANC)<br/>kinship RDS<br/>local ancestry MSP (RFMix)"]
    QC["QC_WORKFLOW<br/>MAF / HWE / missingness filters"]
    ANC["ANCESTRY_INFERENCE<br/>GRAF-ANC -> strata<br/>EUR, AAC, LAT1, LAT2, EAS, SAS (N>=50) else OTHER"]
    GWAS["GWAS_WORKFLOW<br/>per stratum x trait<br/>REGENIE / SAIGE / GENESIS / SPA-Cox"]
    TR["TRACTOR-GENESIS<br/>AAC (EUR,AFR) + LATINO (EUR,AFR,AMR)<br/>ALL traits: mrd_level quantitative, efs/os time-to-event"]
    META["META_ANALYSIS<br/>MR-MEGA across strata -> POOLED"]
    VIS["VISUALIZATION<br/>Manhattan, QQ, Miami"]
    FM["FINE_MAPPING<br/>PolyFun+SuSiE (within) / MultiSuSiE (one trait), MG-FLASH-FM (related traits), SuSiE-ME (multi)"]
    COLOC["COLOCALIZATION (parallel)<br/>coloc.susie | HyPrColoc | SMR<br/>QTL matched to the stratum;<br/>OPERA program (run_opera)"]
    H2["HERITABILITY<br/>LDSC (cov-LDSC, S-LDXR, r_admix via script)"]
    PRS["PRS_WORKFLOW<br/>PRS-CSx + GAUDI, DiscoDivas, SDPR_admix, MUSSEL, PROSPER<br/>validation: overall AND per stratum"]
    FUNC["FUNCTIONAL_ANNOT<br/>MAGMA, FUMA, LAVA, FLAMES"]
    GXG["GXG_INTERACTION (end of pipeline)<br/>hits + known loci + custom list -> LD prune<br/>pairwise SNP x SNP: pooled + per stratum<br/>ancestry modification of the interaction"]
    REP["REPORTING<br/>MultiQC + summary report"]

    PCA["GENESIS_PCAIR_PCRELATE<br/>PC-AiR ancestry PCs + PC-Relate GRM<br/>used by every model"]
    IN --> QC --> ANC
    QC --> PCA
    ANC -->|"stratified bed/bim/fam"| GWAS
    ANC -->|"stratified genotypes + MSP"| TR
    PCA -->|"GRM + PC covariates"| GWAS
    PCA -->|"GRM + PC covariates"| TR
    PCA -->|"PC covariates"| GXG
    IN -->|"phenotype"| GWAS
    IN -->|"phenotype"| TR
    GWAS -->|"sumstats per stratum x trait"| META
    TR -->|"tractor_genesis.tsv.gz per group x trait"| META
    GWAS --> VIS
    GWAS -->|"filtered sumstats"| FM
    META -->|"POOLED sumstats"| FM
    TR -->|"MultiSuSiE: each group's table, null model and VCF"| FM
    FM -->|"credible sets"| COLOC
    GWAS --> H2
    META --> H2
    META -->|"ancestry-specific sumstats"| PRS
    ANC -->|"stratified genotypes, local ancestry"| PRS
    META --> FUNC
    GWAS -->|"all sumstats (standard + Tractor + meta + survival)"| GXG
    QC -->|"full-cohort bed/bim/fam"| GXG
    IN -->|"phenotype (traits, covariates, GRAF_ANC)"| GXG
    TR -.->|"optional: ancestry dosages"| GXG
    META --> REP
    FM --> REP
    H2 --> REP
    PRS --> REP
    GXG --> REP
```

## 2. Module inputs and outputs

| Module (subworkflow / process) | Reads | Writes | Feeds |
|---|---|---|---|
| `INPUT_CHECK` | samplesheet CSV | validated genotype channel | QC |
| `QC_WORKFLOW` | bed/bim/fam | QC'd bed/bim/fam, QC report | ANCESTRY, PC-AiR, GxG (full cohort) |
| `GENESIS_PCAIR_PCRELATE` (`bin/genesis_pcair_pcrelate.R`) | QC'd full cohort, phenotype | PC-AiR PCs (`.pcair.pcs.tsv`), PC-Relate GRM (`.pcrelate.grm.rds`), kinship, unrelated set, phenotype with PC1..PCn replaced | GWAS null models, Tractor-GENESIS, GxG, PRS validation (every model uses the same PCs; the binary / quantitative nulls the GRM; the survival traits an unrelated set chosen on the kinship within each analysis instead, or the GRM where too many relatives would go: section 3) |
| `ANCESTRY_INFERENCE` | QC'd genotypes, GRAF reference, MSP | `ancestry_calls.tsv`, stratified bed/bim/fam per group, local ancestry channel | GWAS, Tractor, PRS |
| `GWAS_WORKFLOW` (standard) | stratified genotypes x trait, phenotype, covariates, kinship | `<id>.<ancestry>.<trait>.sumstats.gz`, filtered sumstats, significant variants | META, FM, H2, VIS, GxG |
| `PLINK_TO_VCF` -> `TRACTOR_EXTRACT_TRACTS` (`bin/extract_tractor_tracts.py`) | AAC and merged LATINO genotypes + MSP (FLARE converted by `LAI_FLARE_TO_MSP`); `meta.tractor_pops` | `<id>.hapcount.<LABEL>.txt.gz`, `<id>.dosage.<LABEL>.txt.gz` per ancestry label, all chromosomes in one file (the SLURM route's names; it keeps one file per chromosome) | TRACTOR_GENESIS, PRS (LA partial) |
| `UNRELATED_SET` (`bin/unrelated_set.R`; SLURM: step 1a) | one analysis's genotypes (`.fam`, `.bed` for the call rates), phenotype, PC-Relate kinship | `unrelated.counts.tsv` (the decision: candidates, removed, share, primary model, why), `unrelated.<analysis>.kept.txt`, `unrelated.removed.tsv` | TRACTOR_GENESIS (survival traits), GxG, PRS validation |
| `TRACTOR_GENESIS` (`bin/tractor_genesis_adapter.R`) | dosages + hapcounts, phenotype, kinship (survival traits: step 1a's decision for the analysis, its unrelated set or the GRM), the heterozygosity flags (SLURM), covariates; `meta.model` | `<prefix>.tractor_genesis.tsv.gz` (sorted by P_JOINT), `.genomic_order.tsv.gz`, `.top_hits.tsv`, `.significant.tsv`, `.heterogeneous.tsv`, `.<anc>_specific.tsv`, `.null_model.rds`; a survival trait with a study term also `.study_groups.tsv`, `.study_merges.tsv`, `.study_term_sensitivity.tsv` (section 3) | META, GxG |
| `META_ANALYSIS` | sumstats grouped by trait across strata | MR-MEGA results, heterogeneity table; SLURM path: `bin/meta_analyze_strata.R` -> `POOLED.ivw_descriptive.sumstats.gz` | FM, H2, PRS, FUNC, GxG |
| `FINE_MAPPING` | filtered sumstats, LD reference / cohort LD | credible sets, PIPs | COLOC |
| `MULTISUSIE_PLAN` -> `MULTISUSIE_FIT` -> `MULTISUSIE_MERGE` (`modules/local/multisusie`; `single_trait_fm = 'multisusie'`, the default) | per survival / quantitative trait, each Tractor-GENESIS group's table, null model (`TRACTOR_GENESIS` keeps it when MultiSuSiE is selected) and VCF (`PLINK_TO_VCF`) | `windows.tsv`, `hits.tsv`, `inputs/`; one fit per window; `<trait>.multisusie.pip.tsv.gz`, `.credible_sets.tsv` (`docs/methods/MULTISUSIE.md`) | COLOC (credible sets) |
| `COLOCALIZATION` (`COLOC_RUN` = `bin/run_colocalization.R`) | every ancestry-stratified GWAS (standard + Tractor-GENESIS), tested against its stratum's QTL datasets (`SELECT_QTL_BY_ANCESTRY`, `bin/select_qtl_by_ancestry.py`), and the meta/POOLED GWAS (all datasets); QTL megaset pooled by type (`curated_qtl_sources.yml` via `download_qtl_datasets.R`, `harmonize_qtl.R`); optional cohort LD; with `run_opera`, the OPERA program per stratum (`OPERA_MAKE_BESD`, `OPERA_RUN`; LD reference per ancestry, `docs/methods/OPERA_QTL.md`) | per GWAS: `.coloc_susie.tsv`, `.hyprcoloc.tsv`, `.smr.tsv`, `.opera.tsv` (OPERA program only); per trait: `coloc_combined.tsv`, `coloc_consensus.tsv`, shared / divergent / meta-only tables, PP4 heatmap | REP |
| `HERITABILITY` | sumstats, meta results, LD reference | LDSC h2 per stratum, genetic correlations (cov-LDSC, S-LDXR and r_admix run through `bin/estimate_heritability.R`; see docs/methods/HERITABILITY.md) | REP |
| `PRS_WORKFLOW` (`PRS_METHOD` = `bin/calculate_prs_admixed.R`) | ancestry-specific sumstats per trait, LD reference, full-cohort genotypes, local ancestry, phenotype with PC-AiR PCs | per method: weights and `.sscore`; `<trait>.la_partial.scores.tsv` (Tractor dosages x Tractor-GENESIS betas: the part of each score on EUR / AFR / AMR haplotypes); `<trait>.validation.tsv` (OVERALL + one row per stratum, AUC / R2 / C-index); `prs_comparison.tsv`, `best_prs.tsv` (best overall and per stratum, disparity flags) | REP |
| `FUNCTIONAL_ANNOT` | meta or filtered sumstats | MAGMA / FUMA / LAVA / FLAMES outputs | REP |
| `GXG_INTERACTION` (`bin/run_gxg_interaction.R`) | see section 4 | see section 4 | REP |
| `REPORTING` | everything above | HTML report | user |

## 3. Tractor-GENESIS: one engine for every trait

Every trait goes through the same conditional score test so mrd_level, efs and os (and any
binary trait) are comparable. The trait's `model` (set in `main.nf` from `binary_traits` and
`survival_traits`) only changes where the projection comes from.

```mermaid
flowchart LR
    subgraph inputs
        D["Tractor dosages<br/>Dose_EUR, Dose_AFR, Dose_AMR"]
        H["Tractor hapcounts<br/>LA_AFR, LA_AMR (EUR = reference)"]
        P["phenotype + covariates"]
        K["kinship"]
    end
    subgraph null["null model (fitted once)"]
        NB["binary / quantitative<br/>GENESIS fitNullModel<br/>kinship in Sigma"]
        NS["survival (efs, os)<br/>per analysis (auto): coxph on its unrelated set, no GRM,<br/>or coxme frailty on the GRM when more than 5 % would go<br/>Breslow baseline -> martingale residuals"]
    end
    E["per-variant conditional score test<br/>D = [LA | Dose]<br/>U = D'Py, M = D'PD<br/>Dose block conditioned on LA block<br/>joint k-df test, per-ancestry beta/SE,<br/>covariance-aware heterogeneity, MAC gate"]
    O["tractor_genesis.tsv.gz<br/>P_JOINT, BETA/SE/P per ancestry, MAC per ancestry, P_HET, I2"]
    P --> NB
    K --> NB
    P --> NS
    K --> NS
    NB -->|"Py, cholSigmaInv, CX, CXCXI"| E
    NS -->|"martingale residuals, risk-set information"| E
    D --> E
    H --> E
    E --> O
```

A stratum with one ancestry (k = 1; its `ancestries.txt` has one line, e.g. EUR) needs only the
dose file (the hard-call dosage): no hapcount file is read, every sample carries two haplotypes of
that ancestry, there is no local-ancestry term, and the test is the standard 1-df score test, so
`P_JOINT` is identical to `P_<anc>` (B-01). The GRM stays in the null model as for every stratum.

Samples (CP-17): the adapter analyses the phenotype rows that are in the Tractor files, in the
stratum's `results/strata/<S>.samples.txt` (`--sample_include`), not among the bundle's heterozygosity
outliers (`HET_OUTLIERS=exclude`, below), in the GRM (a joined sample missing from it stops the run:
`sample X missing from GRM`; a survival trait fitted on its analysis's unrelated set has no GRM and is
restricted to that set instead, below), and complete on the outcome and every covariate. Rows dropped for a missing value are counted and reported before the null model is
fitted. The **MAC gate** counts the **minor** allele: a variant is tested only if its stratum-wide
minor allele count, `MAC_STRATUM = min(ALT, 2n - ALT)`, reaches `MAC_MIN`, and an ancestry's dose
term only if that background's minor count, `MAC_<anc> = min(ALT_anc, haplotypes_anc - ALT_anc)`,
does (an allele at ALT frequency 0.94 on a background has a small minor count). `MAC_MIN` stays 10
until decided (the contract says 20). `STRATUM` is the first column of every table. The Tractor files are streamed (M-02, `--read_mode stream`, the default): `--chunk_size` variants are
read from every hapcount and dose file in lockstep (a file out of step stops the run, naming it and
the first variant that differs), so memory grows with chunk x samples, not variants x samples;
`--read_mode full` reads them whole first and gives identical results. The adapter prints its peak
memory at the end. Variants are tested in chunks of `--chunk_size` by `--threads` forked
workers (the GWAS array passes `SLURM_CPUS_PER_TASK`; the results do not depend on it). The null
model is fitted once per stratum x trait and cached in `results/gwas/<trait>/<S>/null_model.rds`
(`--null_model_rds`): the other chromosome tasks log `null loaded`, and a cache fitted on other
samples, covariates or GRM is refitted. A Cox null with a GRM needs coxme (below). The score test
itself is in `bin/tractor_model.R`; `tests/test_tractor_model.R` checks it against `survival::coxph`
(the Cox score statistic agrees to 1e-6, with and without covariates). The survival path needs no
GENESIS, which is loaded only for the binary / quantitative null.

**Association model and small-sample corrections (30 Nov 2026; `docs/methods/SPA_CORRECTION.md`).** Two
models, for every trait type: `ASSOC_MODEL=tractor` (`--assoc_model tractor`, the default: local-ancestry terms
plus one dose per ancestry, and the total-dose test) and `ASSOC_MODEL=standard` (the total dose plus covariates
only: the ancestry-stratified GWAS, `P_TOTAL`; written as `## assoc_model=` and `assoc_model` in the run
counts). The score test's normal approximation is anti-conservative in the risk direction for low-frequency
variants when events are few (the audit: 58 times the nominal rate at P < 1e-5 for MAF 1%, 10% events,
n = 1000), so every 1-df p of a survival or binary trait (`P_TOTAL`, `P_<anc>`) is the **saddlepoint hybrid**
of one method (`SPA_METHOD`): `retrospective` for survival (SPAmix-local: the residuals fixed, each
background's dose Binomial(hapcount, background frequency), taken given each background's allele count by a
double saddlepoint; robust when the hazard depends on ancestry),
`empirical` (SPACox) as the alternative, fastSPA (Bernoulli) for binary traits; quantitative traits keep the
normal approximation. The normal p stays beside it as `P_*_NORMAL`, a diagnostic. The joint test `P_JOINT` (two
or more dose terms) is the score test, **replaced** below `JOINT_REFIT_P` (1e-4) by a likelihood-ratio refit
(coxph / glm; Firth-penalized, our own implementation, when a tested background has fewer than
`FIRTH_EVENTS_MIN` events or cases among its minor-allele carriers or the ML fit fails); `P_JOINT_METHOD` names
the method, `P_JOINT_SCORE` keeps the score p, `P_JOINT_ACAT` (Cauchy combination of the `P_<anc>`) is a
cross-check that no step uses. `TESTABLE_*` flags each test against the validity floor (`VALID_MAC_MIN`,
`VALID_EVENTS_MIN`, read off the null simulations in `tests/sim/`) and never changes a p-value; `TESTABLE_JOINT` is 1
when every dose term of the joint test is testable. **Since 1 Dec 2026 (decision SP-3)** a variant of a survival or
binary trait counts as a hit or a lead SNP only through a test whose flag is 1 (`P_TOTAL` through `TESTABLE_TOTAL`,
`P_<anc>` through `TESTABLE_<anc>`, `P_JOINT` through `TESTABLE_JOINT`): in the adapter's significant, heterogeneous and
ancestry-specific tables, `GWAS_FILTER`, the MR-MEGA lead list, the lead-SNP comparison and STEP 2's counts (section 8);
each says how many it left out, and `top_hits.tsv` keeps the top 1000 with their flags. **And (decision SP-4)** each
1-df test also carries `SE_P_TOTAL` / `SE_P_<anc>`, the SE that agrees with its corrected p (`|BETA| / Phi^-1(1 - p/2)`;
the model SE where none does: `BETA` 0, p 1 or 0): the pooled file and the MR-MEGA inputs weight each stratum by it
(`## se_source=`), since the saddlepoint changes p and not `BETA` / `SE`. **Since 10 Dec 2026 (the layered rule)** the
`BETA` columns are a screen, not the effect sizes to report (the one-step estimate was 7-36 % too large in the
time-to-event simulations): a variant whose smallest calibrated p (`P_TOTAL`, `P_<anc>`, `P_JOINT_ACAT`, and
`P_JOINT` where it is the likelihood-ratio refit) is below
`REFIT_SCREEN_P` (1e-4; 0 = off) is refitted with the real model (coxph with Firth per `FIRTH_EVENTS_MIN`; coxme on
the frailty route; glm; lm) and gets `BETA_<anc>_EXACT` / `SE_<anc>_EXACT` / `P_<anc>_EXACT`, the total-dose
`*_TOTAL_EXACT`, `P_JOINT_LRT_EXACT`, `P_HET_EXACT`, the proportional-hazards checks `P_PH_<anc>` / `P_PH_TOTAL` /
`P_PH_GLOBAL` (survival) and `REFIT_METHOD` (what happened, for every row: not screened, the fit, or why none);
every other column is unchanged (docs/methods/SPA_CORRECTION.md section 12). A survival
analysis fitted on its unrelated set has no GRM in its null (below), so the retrospective saddlepoint (which
assumes unrelated people) and the refit apply to it. With a GRM in the null (the coxme frailty model, where
`SURVIVAL_RELATEDNESS=auto` chose it or as the sensitivity arm, or GENESIS with the GRM) there is no refit
(`P_JOINT_METHOD` says so) and the saddlepoint's CGF ignores the relatedness (it enters through the null only).

**Relatives in the survival traits (decision GW-11, 30 Nov 2026; decisions RL-1, RL-2, the tie-break and the auto
switch, 1 Dec 2026).** A standard Cox model assumes the people are independent. With few relatives, leaving one of
each related pair out costs little power and makes the saddlepoint correction and the joint-test refit valid; with
many, the frailty model on everyone (coxme with the GRM) is the better primary model. Quantitative traits keep the GRM
in their GENESIS linear null whatever the settings say; the **binary traits follow the same rule** since 2 Dec 2026
(`BINARY_RELATEDNESS`, below).

*The unrelated set, chosen within each analysis (RL-1, RL-2).* Once per launch, after step 0 and before any survival
fit, step 1a (`slurm/submit_unrelated_set.sh`, `bin/unrelated_set.R`; also for the binary traits, below) chooses one unrelated set **per analysis**: each
ancestry stratum of the launch (its members in the bundle's `strata.tsv`) and POOLED (everyone the launch analyses:
`STRATA_LIST=POOLED`, GxG's pooled task, PRS validation). The candidates of an analysis are its people only: within
the launch's `SAMPLE_SUBSET` (an MRD arm, a REDIAL-only run), without the heterozygosity outliers the launch leaves
out (below) and without step 0's duplicates / MZ twins. So **nobody is dropped for a relative who is not in that
analysis** (a sib in another stratum, a parent outside the subset). A pair is related when its PC-Relate kinship
(`results/pcair/cohort.pcrelate.kinship.rds`, the bundle's, scaleKin = 1) is above `SURVIVAL_KIN_THRESH` (0.0884 = 2nd
degree or closer; 0.0442 would also remove 3rd-degree pairs such as first cousins); repeatedly the person with the
most relatives above it still in the set is removed, until no such pair is left.

*Ties (decided 1 Dec 2026).* A tie in the number of relatives goes to the lower call rate (the bundle's `.bed`, as the
duplicate rule). A tie left after that is broken by a **seeded random pick, not by the ID**: the IDs are formatted
differently across the studies, and later IDs may have shorter follow-up, which could bias who is kept. Every sample
of the kinship matrix gets one uniform random number, drawn once with the seed `SURVIVAL_TIE_SEED` (default 20261201)
over the samples in a fixed order, and the tied person with the lowest number leaves; the same person has the same
number in every analysis, so a stratum and POOLED break the same tie the same way. The seed is in `params.tsv`, the
removed table and `relatedness.tsv`; the rule never reads an outcome (the only phenotype column step 1a may read is
the `SAMPLE_SUBSET` column, which says who is in the analysis), and the same kinship and seed always give the same
sets.

*The model of each analysis (`SURVIVAL_RELATEDNESS`).*

- `auto` (this study's setting): per analysis, the share removed (removed / candidates) decides. **At most
  `SURVIVAL_REMOVED_WARN_SHARE` (0.05)**: the primary model is Cox (coxph) on the analysis's unrelated set, no GRM.
  **Above it**: the primary model is the Cox frailty model (coxme) on everyone in the analysis, with the GRM. What the
  frailty route lacks, said in every such table and in the log: **no joint-test refit** (`P_JOINT` stays the score
  test), and **its saddlepoint ignores the relatedness** (the CGF treats the people as independent; the GRM enters
  through the null only). SPAGRM (PMID 39915470), the published saddlepoint for related samples, is the option below
  (`spagrm`). The decision is made when each GWAS task runs, from step 1a's output: every survival task gets both
  inputs (the analysis's unrelated set with its kinship, and the GRM) and step 1a's decision table, and the adapter
  takes the one the table names for its analysis (stopping, naming coxme, when coxme is not installed: no fallback).
- `unrelated`: Cox on the unrelated set in every analysis, whatever the share (a loud WARNING in the log, the verdict
  and `summary.md` above the share: the relatives are not few).
- `frailty`: coxme on the GRM, everyone, in every analysis; no step 1a.
- `spagrm` (2 Dec 2026, optional; `ARM=survival_spagrm`): everyone, relatives kept, an ordinary Cox model (coxph, no
  frailty) with the analysis's covariates and study term, and the SNP's p-value from **SPAGRM** (Xu et al., *Nature
  Communications* 2025, PMID 39915470), run through the R package GRAB (Wenjian Bi's group; `envs/gwas-r.yml`). In
  plain words: the test asks how surprising the SNP's association with the Cox residuals is if the genotypes were
  shuffled as inheritance shuffles them, so two sibs' genotypes are drawn together, not as strangers. It takes the
  related pairs from the GRM (pairs above 0.05, GRAB's default; about 4th degree or closer) and, for the pairs, how much
  of their DNA they share identical by descent (estimated by GRAB from the bundle's hard calls,
  `genotypes/cohort.hardcall.maf01`). No step 1a; the task stops if GRAB is not installed. **It tests one genotype per
  variant**, the total allele dose: `P_TOTAL` is SPAGRM's, and the ancestry-specific Tractor terms (`P_<anc>`,
  `P_JOINT`, `P_HET`) have no published SPAGRM form, so they are left empty (`NA`) under it, with a `## tractor_terms=`
  line saying why and a `## P_JOINT=not tested` line from which every reader takes `P_TOTAL` instead. When to choose
  it, what it does not cover and the null simulations: `docs/methods/SPA_CORRECTION.md`, section 10.

The model `auto` did not choose stays available as the sensitivity analysis: `ARM=survival_frailty` (frailty in every
analysis: the sensitivity analysis wherever auto chose the unrelated set) and `ARM=survival_unrelated` (Cox on each
analysis's set: the sensitivity analysis wherever auto chose the frailty model); `relatedness.tsv` says which analysis
is which (section 5). `ARM=survival_spagrm` runs SPAGRM in every analysis beside the primary.

*The binary traits (`BINARY_RELATEDNESS`, decided 2 Dec 2026 by the owner, so MRD and the survival analyses are
methodologically parallel).* Since 11 Dec 2026 this study declares no binary trait (owner decision D1: binary
end-of-induction MRD is not analysed; MRD enters as `mrd_level`), so the rule below acts only on a binary trait
declared again, and the two arms it names are commented out in `config/gwas_settings.txt`. Until 2 Dec a binary trait always used the GENESIS logistic mixed model with the GRM, so
its joint test (`P_JOINT`) was the uncorrected score test: no likelihood-ratio refit is possible with a GRM, and that
test ran 4-27 times the nominal rate at 1e-4 in the null simulations (`docs/methods/SPA_CORRECTION.md` 7.6). Now:

- `auto` (this study's setting): per analysis, with **the same unrelated sets and the same share** as the survival
  traits (step 1a writes a second decision column, `binary_primary`, beside the survival one): **at most
  `SURVIVAL_REMOVED_WARN_SHARE` removed**: ordinary logistic regression (the GENESIS null without the GRM) on the
  unrelated set, so fastSPA and the joint-test refit apply; **above it**: the GENESIS logistic mixed model with the GRM,
  everyone, its uncorrected joint test stated in every table (`## relatedness=grm (...): ... P_JOINT is the score test,
  uncorrected ...`), the verdict and the log, as the survival frailty route states its weaker correction.
- `unrelated`: logistic regression on the unrelated set in every analysis (`ARM=binary_unrelated`).
- `grm`: the mixed model with the GRM, everyone, in every analysis: the rule before 2 Dec 2026 (`ARM=binary_grm`).

GxG and PRS validation of a binary trait keep the binary GWAS's children, as for a survival trait (RL-3). Quantitative
traits (MRD level) keep the GENESIS linear mixed model with the GRM: with a near-normal outcome the score test with the
GRM in the null is well calibrated (the residuals are not skewed and the mixed model is the exact model of the
relatedness), so there is nothing for an unrelated set to fix. Building this showed two faults of the binary GENESIS
route that had never run here (no GENESIS in the test environment): GWASTools refuses an annotation column named `sex`
unless it holds M / F, so the study's numeric `sex` covariate stopped every binary and quantitative null (renamed
`sex_covariate` inside GENESIS's annotation only), and GENESIS 2.40's mixed-model `fitted.values` are on the logit
scale, so fastSPA's probabilities were wrong (now expit of the linear predictor with the random effects, SAIGE's mu).

*What step 1a writes.* `<results>/relatedness/unrelated.<analysis>.kept.txt` (each analysis's kept IDs, after a `#`
line saying what it is), `unrelated.removed.tsv` (per analysis, each removed sample with the relatives still in the set
and the kinships that removed it, the rule that chose it and, when the random pick decided, its draw),
`unrelated.counts.tsv` (**the decision table**: per analysis the candidates, removed, kept, share removed, primary model
and why; `##` lines: the mode, threshold, seed, subset, heterozygosity rule, the candidates, pairs by degree, and the
related pairs split across two strata and kept in both: they enter the pooled file and MR-MEGA as independent), the run
record's `relatedness.tsv`, one sample-accounting row per analysis, and the verdict `unrelated_set` (`FAIL` when a kept
list, read back, holds a pair above the threshold or is missing; `Rscript bin/unrelated_set.R --check <kept list>
--kinship <kinship.rds> --thresh <T>` re-checks one by hand). Every survival GWAS array waits on step 1a, and every
binary one with `BINARY_RELATEDNESS` auto or unrelated; each task reads its analysis's row (a table chosen for another
`SAMPLE_SUBSET` or heterozygosity rule, or without the row, is a `FAIL` of `adapter_relatedness`, and the task stops),
keeps its members of the set (accounting step `unrelated_set`), re-checks them against the kinship, and fits coxph (a
binary trait: logistic regression); or fits coxme (a binary trait: the GRM mixed model) on everyone.

*The cohort-wide set of 30 Nov is not kept as an option.* Its one property the per-analysis sets lack, that a related
pair split across two strata lost a member before the strata were pooled, is reported instead (`## pairs_split_across_strata=`
in the decision table, and `summary.md`), so whether it matters can be seen; a second mode would have doubled what
every table, the tests and these documents must say. A whole-cohort set still exists, as POOLED's.

Every survival table (and, since 2 Dec 2026, every binary table: `unrelated` or `grm`, with `BINARY_RELATEDNESS`) says
which model ran and why: `## relatedness=unrelated (SURVIVAL_RELATEDNESS=auto: 2 of 812
candidates (0.25 %) leave the unrelated set at kinship > 0.0884, at most SURVIVAL_REMOVED_WARN_SHARE 0.05 (5.00 %)): Cox
(coxph) on this analysis's unrelated set ...`, or `## relatedness=frailty (SURVIVAL_RELATEDNESS=auto: ... more than ...):
Cox mixed model (coxme) with a frailty on the GRM, every sample, relatives kept; no joint-test refit, and the
saddlepoint's CGF ignores the relatedness ...` (`docs/SUMSTATS_SCHEMA.md`); the run counts hold `relatedness`,
`relatedness_given` and `relatedness_share`; `params.tsv` records the switches and `SURVIVAL_ANALYSIS` /
`BINARY_ANALYSIS`, the rules in words; `summary.md` has a section "Relatives in the survival and binary analyses" with
every analysis's counts, models and reasons, and says at its top where the frailty or the GRM mixed model is primary. Without `--survival_relatedness` (the adapter run by hand) the
adapter does as before: with a GRM, a coxme null (stopping without coxme, `coxme required`, unless
`--allow_unrelated_cox`), without one a Cox model on every sample, and the table says so.

**Heterozygosity outliers (QC-3, decided 1 Dec 2026).** The bundle flags each sample's ancestry-adjusted heterozygosity
and removes nobody (`qc/heterozygosity_flags.tsv`, `docs/HANDOFF_CONTRACT.md`): `outlier_high_F` (too few heterozygotes)
or `outlier_low_F` (too many) at a robust |z| > 4 within the GrafAnc group, `review` at 3 < |z| <= 4. With
`HET_OUTLIERS=exclude` (the default) the outliers leave the primary analyses: every GWAS trait (accounting step
`het_outliers`, `## heterozygosity=` above every table, with the counts), step 1a's candidates (so an outlier never costs
a relative a place), GxG and PRS validation (`gxg_het_outliers`, `prs_validation_het_outliers`); the review group
stays. `HET_OUTLIERS=keep` keeps everyone: the sensitivity arm, `ARM=het_keep_all` (`results/het_keep_all/`), whose
tables count the outliers they kept. The launcher puts the file's counts in `params.tsv` (`HET_FLAGS`) and the launch
log, `summary.md` has a section "Heterozygosity outliers (QC-3)" with the accounting rows, and a launch with
`HET_OUTLIERS=exclude` refuses a bundle without the file (the bundle checker accepts a bundle with or without it, as
before). The bundle's `qc/flags_samples.tsv` (1 Dec 2026) lists the heterozygosity outliers too; step 0 counts it with the
other QC flags in the launch log (section 10, "Step 0"), and the rule still reads `qc/heterozygosity_flags.tsv`.

**The study term of the survival traits (decided 1 Dec 2026).** The children come from four treatment studies
(`study_group`: COG P9900, COG AALL0232/0331, St. Jude Total XV, REDIAL). The studies differ in protocol, era and
follow-up, so their event rates differ, and each has its own mix of ancestries: left out of the model, study can
confound a SNP's effect. EFS and OS therefore carry a **study term** (`COX_STUDY_TERM`). It works inside each analysis
(one ancestry stratum × one trait); it has nothing to do with the ancestry strata of `STRATA_LIST` (EUR, AFR, LAT1, ...,
POOLED). Three ways to account for study were weighed:

- **(a) A separate GWAS per study**, then a meta-analysis: each study its own model, baseline and SNP effect. **Not done
  here.** Each study × ancestry stratum would be its own, smaller GWAS (many of them below `MIN_STRATUM_N` or with few
  events), and per study × ancestry units are the separate, still unbuilt design for MR-MEGA (section 11, CP-29), not
  this term.
- **(b) Cox stratified on study: `COX_STUDY_TERM=strata`, the main model.**
  `coxph(Surv(time, event) ~ SNP + covariates + strata(study_group))`: **one SNP hazard ratio** estimated from all
  children, while **each study keeps its own baseline hazard**, its own event curve over follow-up, of any shape. A
  child is only compared with children of the same study at the same follow-up time, and nothing is assumed about how
  the studies' curves relate to each other.
- **(c) Study as a covariate: `COX_STUDY_TERM=covariate`, the sensitivity analysis.**
  `coxph(Surv(time, event) ~ SNP + covariates + study_group)`, the study group a factor (0/1 indicators, reference the
  largest group): one baseline hazard, moved up or down by a constant factor per study. It **assumes the gap between two
  studies is the same at every follow-up time** (their hazard ratio is constant), which treatment eras with different
  relapse timing need not meet. When it holds, (b) and (c) give nearly the same SNP effect; when they disagree, (b) is
  the one that does not depend on that assumption.

Both forms run in every launch with a study term: the main form for every variant, the other form for the **lead
SNPs** (`P_TOTAL` or `P_JOINT` below `LEAD_SNP_P`, 1e-5 in this study, in the main model; with `VARIANT_INCLUDE`, every
listed variant), on the same children and the same study groups. `results/gwas/<trait>/study_term_sensitivity.tsv`
(STEP 2: every analysed stratum; per chromosome `chr<N>.study_term_sensitivity.tsv` next to each stratum's results)
puts them side by side: `BETA_TOTAL`, `SE_TOTAL`, `P_TOTAL` (and `P_JOINT`, tractor model) with the suffix
`_STUDY_STRATA` or `_STUDY_COVARIATE`, the main model's first, then `SAME_DIRECTION` and `TESTABLE_TOTAL`; `BETA` is
the log hazard ratio per ALT allele (`exp(BETA)` the hazard ratio). `COX_STUDY_TERM=none` switches the term off.
Binary and quantitative traits are unchanged (`mrd_level` has no study term, nor would a binary trait). With **one study group** among
the analysed children (e.g. `SAMPLE_SUBSET=study_group=REDIAL`) the term is a no-op: the launch log (for such a
subset), the job log, the table header (`## study_term=... a no-op here`) and the verdict say so, and nothing fails.

*Where the term enters the engine.* Every SNP is tested by a score test against one null model per stratum × trait
(above; `docs/methods/SPA_CORRECTION.md`, section 9). The study term is in that null model: under (b) the null is
stratified on the study groups, so the residuals and risk sets every SNP's score uses are within each study; under (c)
the study indicators are covariates of the null, and each SNP's score is taken after adjusting for them. The
saddlepoint correction uses those residuals (`SPA_METHOD=empirical`: one residual distribution per study, the study
indicators in its projection); the likelihood-ratio refit of a top hit's joint test (below `JOINT_REFIT_P`) refits the
full model with the same strata or indicators (coxph, or Firth). The frailty arm (`SURVIVAL_RELATEDNESS=frailty`) puts
the same term into its coxme null. There is no per-SNP Cox fit outside those refits.

*Small studies (`MIN_EVENTS_PER_STUDY`, default 10).* A study with few events in an analysis is a stratum or an
indicator with almost no information (with 0 events the indicator's coefficient is infinite). Within each analysis, on
the children it actually analyses (after the unrelated set, the subsets, the end-of-induction landmark and the complete
cases), a study group with fewer than `MIN_EVENTS_PER_STUDY` events is merged with a neighbouring study period,
repeatedly, until every group has at least that many events (or one group is left):

1. the group with the **fewest events** goes first (tie: the shorter enrolment period; then the name);
2. it joins the group whose enrolment period **overlaps its own the most**, as a **share of the two periods' combined
   span** (first start to last end; `STUDY_MERGE_OVERLAP=share`, decided 2 Dec 2026) or in years (`years`); if it
   overlaps none, the group **nearest in time** (the smallest gap between the two periods). The share is the default
   because a long-running cohort overlaps every shorter study for that study's whole period: in years, SJ_TXV
   (2000-06 to 2007-10) would join REDIAL (2000 to 2025, 7.4 years of overlap) rather than COG_P9900 (2000-03 to
   2005-04, 4.9 years); as a share it joins COG_P9900 (0.64 against 0.29), the trial of its own era. Smoke tests on
   the toy data (study groups REDIAL and COG) set `STUDY_PERIODS=config/study_periods.smoke.tsv`;
3. remaining ties: the closer period midpoint, then the group with fewer events (then the name);
4. the merged group's period is the **span of both**, its events and children the sums; then the next round.

The same merged groups serve the main and the sensitivity model. The enrolment periods come from **`STUDY_PERIODS`**,
a table you provide: `study_group`, `enrol_start`, `enrol_end`, tab-separated, a year (`1996`), year-month or ISO date
(`1996-06-30`), both ends included (1996 to 2000 is five years); start from `config/study_periods.template.tsv`. It is
read only when a merge is needed. **A merge without the table, or without a row for a study group of the analysis, is
refused**: that task stops before any fit, naming what is missing (`adapter_study_term` FAIL, task status
`refused_study_merge`); the groups are never merged by another rule. The launcher checks the table before anything is
queued (its columns, the dates, a group listed twice, no row) and warns about a study group of the phenotype file
without a row; whether an analysis needs a merge is known only when it runs (after step 1a's unrelated set). Every merge
is in the job log, e.g.
`Study merge 1 (AFR / efs): REDIAL (2 events, 2009 to 2014) into COG_AALL0232_0331 (30 events, 2003 to 2011): overlap 3 years -> COG_AALL0232_0331+REDIAL, 32 events, 2003 to 2014`,
and in `results/gwas/<trait>/study_merges.tsv` (STEP 2, every stratum: `STRATUM TRAIT step merged merged_events
merged_period into into_events into_period overlap_years overlap_share gap_years rule new_group new_events new_period`; `rule` says
which tie-break decided); `study_groups.tsv` beside it lists each study group of each stratum, its children and events,
and the group it ended in. Every survival table says which form it used (`## study_term=`) and which groups
(`## study_groups=`: each group with its children and events, and the merges); the verdict `adapter_study_term` (the
combine gate requires it) and the sample-accounting step `study_groups` record the same per task.

*Where the study-cohort sensitivity (arm E, section 5) fits now.* Arm E asks another question: whether the MR-MEGA lead
SNPs, found in per-ancestry analyses, hold when study is accounted for in one whole-cohort model. For the binary and
quantitative traits nothing changes (`study_group` a factor covariate, reference `@largest`). For EFS and OS the main
model already carries the study term, so `arm.pooled_unadjusted`, the reference, now sets `COX_STUDY_TERM=none` (EFS and
OS stay unadjusted for study, as before), and `arm.study_cohort` adjusts them through the study term (the settings
file's `strata`; its `FACTOR_COVARIATES` entry `study_group:@largest` is left out of a survival task, which says so in its
log, since the study enters once). Its `lead_snp_comparison.tsv` is therefore, for EFS and OS, unadjusted versus
stratified on study (before 1 Dec 2026: versus study as a covariate, which is now the `_STUDY_COVARIATE` columns of its
`study_term_sensitivity.tsv`), and names each model's study term (`## primary_study_term=`, `## comparison_study_term=`).

**Survival clock and MRD (decided 17 Nov 2026).** On the SLURM path EFS and OS start at the **end of
induction** (`TIME_ORIGIN=eoi`, the default; `--time_origin eoi`): the adapter uses `<trait>_time − eoi_day`
and leaves out, and counts (`sample_accounting.tsv` step `landmark_eoi`), every child whose event or
censoring is at or before `eoi_day` or who has no `eoi_day`; `bin/landmark.R` does the arithmetic and
the null refuses any time ≤ 0 afterwards. The clock is written above every survival table as
`## time_origin=end_of_induction (<time> - eoi_day; left out: …)` (or `## time_origin=diagnosis`).
MRD enters the survival models in one of two ways, chosen per launch:

- **MRD-stratified Cox** (default, `COX_STRATA=mrd_level`, `--cox_strata`): each MRD level gets its own
  baseline hazard (`strata()` in the coxph / coxme null; `cox_ops` builds the martingale residuals and
  the risk-set information within each level and sums the information). `## method=` ends
  `baseline stratified on mrd_level`. `tests/test_tractor_model.R` checks the score statistic against
  `coxph(... + strata())`, with and without a covariate, and with an event-free and a one-person level.
- **MRD-adjusted** (`COX_STRATA= COX_EXTRA_COVARIATES=mrd_level RUN_LABEL=mrd_adjusted`): `mrd_level`
  is added to the survival traits' covariates (linear in the level), the binary and quantitative traits
  are untouched.

`mrd_level` itself is a fourth GWAS trait, quantitative (`QUANTITATIVE_TRAITS=mrd_level`): the GENESIS
gaussian null, so its betas are per-allele changes in MRD level, a linear trend over the four levels.
`SAMPLE_SUBSET=study_group=REDIAL` (with a `RUN_LABEL`) restricts every trait to those rows
(`--sample_subset`; accounting step `sample_subset`; `## sample_subset=` above every table); the
launcher refuses it without a `RUN_LABEL`, with no row matching, and alongside `RUN_PRS` / `RUN_GXG`,
which do not apply it.

Every covariate must be a numeric phenotype column: the adapter stops, naming the column
(`covariate PCX not found in ...`, `covariate sex is not numeric ...`), before it reads a Tractor
file or fits anything. Each results table starts with `## covariates=<the list used>` (global
ancestry columns included), then its column header. `fread` skips such `## key=value` lines by
itself; the combine step keeps them once (and stops if two chromosomes disagree);
`meta_analyze_strata.R` writes one `## covariates=` line when the strata agree, one
`## covariates_<stratum>=` line each when they do not (`bin/sumstats_io.R`).

The QQ, Manhattan and regional plots (`bin/create_qq_plot.R`, `bin/create_manhattan_plot.R`,
`bin/create_regional_plots.R`) and the Nextflow LAMBDA_GC and MIAMI_PLOT steps read any layout
(Tractor-GENESIS, the pooled file, REGENIE, SAIGE, GENESIS, PLINK2, BOLT) through one reader,
`bin/sumstats_utils.R` (`read_sumstats_std()`), which also chooses the P column; the hit filter
(`bin/filter_gwas_results.py`) applies the same rule in Python. They take `--p-col` (e.g. `--p-col P_EUR`; the plots
also accept `--p-column`); without it they use `P_JOINT`, then `P` / `PVAL` / `P_VALUE` / `PVALUE` /
`p.value` / `Score.pval` / `P_META` / `P_BOLT_LMM`, then a -log10 column (`LOG10P`). The lambda GC shown is
always that of the plotted column, and the title names both; the QQ script writes it to
`<prefix>.lambda.txt` and `<prefix>.lambda.tsv` (with the column), LAMBDA_GC to its lambda file (with
`p_col`); a `--lambda-gc` file is printed for comparison, never used. `--per-ancestry` adds a Manhattan
panel, a QQ series or a regional row per ancestry-specific `P_<anc>` of a Tractor-GENESIS or pooled table
(not with `--p-col`).
The filter also writes a locus table (`--loci`, default `<prefix>.loci.tsv`): **distance-based, not
LD-based**. Per stratum, the suggestive variant with the lowest P is an index variant and every
unassigned suggestive variant within `--window-kb` (default 500) of it on its chromosome joins its
locus; repeat. The table's `##` lines state the method, window, P column and threshold; the variant
list gains `LOCUS`, `LOCUS_INDEX` and `IS_INDEX`.

## 4. GxG interaction (end of pipeline)

```mermaid
flowchart TD
    S["all sumstats for the trait<br/>standard + Tractor-GENESIS + meta + survival"]
    KL["default known leukemia loci<br/>assets/known_leukemia_risk_loci.tsv<br/>(gxg_use_default_loci)"]
    CV["custom GRCh38 list<br/>rsID | chr:pos | chr:pos:ref:alt<br/>(gxg_custom_variants)"]
    SEL["GXG_SELECT_HITS<br/>P < gxg_p_threshold, cap gxg_max_hits<br/>priority: custom > known > GWAS"]
    G["full-cohort genotypes<br/>plink2 --export A on the hit list"]
    PR["Independent-signal selection (gxg_prune_mode = conditional)<br/>walk GWAS hits by P > custom > known;<br/>a hit in LD (r2 > 0.2) with kept hits is tested CONDITIONAL on them<br/>(y ~ hit + kept partners + covariates, LRT); kept if cond P < 1e-4<br/>-> hits_pruned.tsv records status, proxy, conditional P"]
    PAIRS["pair list<br/>skip same-chr pairs < 1 Mb apart"]
    T0["POOLED<br/>y ~ g1 + g2 + g1:g2 + covariates + stratum"]
    T1["per stratum (N >= 50)<br/>EUR, AAC, LAT1, LAT2, EAS, SAS, OTHER"]
    HET["ancestry modification<br/>Cochran's Q / I2 across strata<br/>pooled 3-way LRT g1:g2:stratum"]
    LA["optional Tractor dosages<br/>Dose_anc(SNP1) x Dose_anc(SNP2)"]
    OUT["gxg.<stratum>.tsv, gxg.all.tsv, gxg.significant.tsv<br/>gxg.ancestry_heterogeneity.tsv, gxg.local_ancestry.tsv<br/>gxg_summary.tsv (wide), gxg_top_interactions.tsv"]
    S --> SEL
    KL --> SEL
    CV --> SEL
    SEL --> G --> PR --> PAIRS
    PAIRS --> T0
    PAIRS --> T1
    T1 --> HET
    T0 --> HET
    PAIRS --> LA
    T0 --> OUT
    T1 --> OUT
    HET --> OUT
    LA --> OUT
```

Models: logistic for binary traits, linear for quantitative, Cox for survival.
Each pair reports Wald and LRT p-values with Bonferroni over pairs and BH FDR.

## 5. Traits, covariates, strata: what is customisable

| Setting | Nextflow | SLURM | Notes |
|---|---|---|---|
| Settings file | (none: `nextflow.config` / `-params-file`) | `config/gwas_settings.txt`, or `SETTINGS_FILE=<path>` (`none`: built-in defaults only) | `name = value` lines; built-in default < settings file < `arm.<label>` (with `ARM`) < environment; an unknown name, a repeat or an out-of-domain value is refused, naming the line; `params.tsv` records where each value came from. Nothing study-specific is a built-in default |
| Traits | `phenotype_cols` | `trait.<name> = binary \| quantitative \| survival[:time:event]` lines (this study: `mrd_level`, `efs`, `os`; `trait.mrd = binary` commented out since 11 Dec 2026, owner decision D1); `TRAITS_LIST` runs fewer | phenotype columns; the launcher refuses a trait whose column(s) the phenotype file lacks, or one the settings file does not declare |
| Binary traits | `binary_traits` | everything not in `SURVIVAL_TRAITS` or `QUANTITATIVE_TRAITS` | 0/1 |
| Quantitative traits | in neither `binary_traits` nor `survival_traits` | `trait.<name> = quantitative` (or `QUANTITATIVE_TRAITS`) | GENESIS gaussian null; a trait in both model lists is refused |
| Time-to-event traits | `survival_traits` (+ `survival_time_cols`, `survival_event_cols`) | `trait.<name> = survival[:time:event]` (or `SURVIVAL_TRAITS`; `TIME_COL_<trait>`, `EVENT_COL_<trait>` override one trait) | columns `<trait>_time`, `<trait>_event` unless named; each trait has its own |
| Survival clock | (not passed yet: diagnosis) | `TIME_ORIGIN` (built-in `diagnosis`; this study `eoi`), `EOI_COL` (`eoi_day`) | `eoi`: time − `EOI_COL`, samples at or before it left out and counted, in the GWAS, PRS validation and GxG alike; needs the column (the launcher refuses without one) |
| MRD in the Cox model | (not passed yet) | `COX_EXTRA_COVARIATES` (this study: `mrd_level`, one linear trend term), `COX_STRATA` (empty; one baseline per level when set) | decided 17 Nov 2026: adjusted, one trend term, in the whole cohort; never both on one column (refused); survival traits only (GWAS and GxG) |
| MRD arms | (not passed yet) | `arm.mrd_pos`, `arm.mrd_neg` in the settings file; `ARM=<label>`, `ARM=all` (the whole cohort, then `ARM_ALL`) | each arm: EFS and OS in one MRD group, no MRD covariate, results under `results/<label>/`; `SUBSET_LINKED_COLUMNS` (`mrd,mrd_level`) makes the launcher refuse an MRD trait or covariate inside an MRD subset, naming what to set |
| Sub-cohort | (not passed yet) | `SAMPLE_SUBSET` (default empty), e.g. `study_group=REDIAL` | needs a `RUN_LABEL`; the GWAS, PRS validation and GxG all apply it; refused when no row matches |
| PC scale | (none) | `PC_SCALE` (`stratum` default, or `cohort`) | which PCs a stratum's GWAS adjusts for; POOLED always uses the cohort PCs |
| MIX stratum | (none) | `MIX_RETAIN` (`true` default, or `false`) | `false` leaves the bundle's MIX stratum out of the default strata |
| Run label | (none) | `RUN_LABEL` (empty default) | a sensitivity arm's results go under `results/<RUN_LABEL>/` |
| Relatives in the survival and binary traits | `survival_relatedness` (`auto`; or `spagrm`, 2 Dec 2026: TRACTOR_GENESIS gets each Tractor group's PLINK set for the IBD), `binary_relatedness` (`auto`, 2 Dec 2026), `survival_kin_thresh`, `survival_removed_warn_share`, `survival_tie_seed`, `unrelated_kinship` (RL-4: `UNRELATED_SET` per Tractor group, POOLED for GxG and PRS validation; section 11) | `SURVIVAL_RELATEDNESS` (built-in `unrelated`; this study `auto`; or `frailty`, `spagrm`), `BINARY_RELATEDNESS` (built-in and this study `auto`; or `unrelated`, `grm`), `SURVIVAL_KIN_THRESH` (0.0884), `SURVIVAL_REMOVED_WARN_SHARE` (0.05), `SURVIVAL_TIE_SEED` (20261201); `arm.survival_frailty`, `arm.survival_unrelated`, `arm.survival_spagrm`; `arm.binary_grm`, `arm.binary_unrelated` commented out since 11 Dec 2026 (D1: no binary trait) | decided 30 Nov 2026 (GW-11) and 1 Dec 2026 (RL-1, RL-2, the tie-break, auto): an unrelated set chosen within each analysis; per analysis Cox on it when at most 5 % of its candidates leave it, else coxme on the GRM, everyone (section 3); the other model as `ARM=survival_frailty` / `ARM=survival_unrelated`; a launch whose `SURVIVAL_RELATEDNESS` is not the settings file's needs a `RUN_LABEL`, so the primary results are not overwritten |
| Heterozygosity outliers | (not applied: the Nextflow path reads no bundle) | `HET_OUTLIERS` (`exclude`, the default, or `keep`); `arm.het_keep_all` | decided 1 Dec 2026 (QC-3): the bundle's \|z\| > 4 outliers (`qc/heterozygosity_flags.tsv`) leave every analysis, the review group stays; `keep` is the sensitivity arm (`ARM=het_keep_all`); a launch whose `HET_OUTLIERS` is not the settings file's needs a `RUN_LABEL` |
| Sex review | (none: the Nextflow path reads no bundle) | `SEX_COL` (`sex`), `SEX_CODES` (built-in `male:1,female:2`, PLINK's coding; this study's phenotype file codes sex so: 1 = male, 2 = female, confirmed by the owner 4 Dec 2026) | 2 Dec 2026: step 0 compares the bundle's sex check (`qc/sex_check.tsv`) with the phenotype file's sex and writes `results/qc/sex_review.tsv`; nobody is removed; a value of `SEX_COL` that `SEX_CODES` does not name stops the launch (section 10, "Step 0") |
| Sample exclusions | (not applied) | `EXCLUDE_SAMPLES` (empty: nobody); `bin/make_exclusion_list.sh` writes the list from the sex review | 2 Dec 2026: a file of sample IDs, each with its reason; every listed sample leaves the GWAS, the unrelated sets, GxG and PRS validation, counted, and MR-MEGA checks its inputs were made with the list; an ID not in the cohort is refused; the list, with each reason, is kept in the run record; a launch whose list is not the settings file's needs a `RUN_LABEL` (section 10, "Step 0") |
| Study term of the survival traits | (not passed: none, and every table says so) | `COX_STUDY_TERM` (built-in `none`; this study `strata`, or `covariate`), `MIN_EVENTS_PER_STUDY` (10), `STUDY_MERGE_OVERLAP` (`share`, or `years`), `STUDY_PERIODS` (built-in empty; this study `config/study_periods.tsv`; template `config/study_periods.template.tsv`); the column is `STUDY_GROUP_COL` | decided 1 Dec 2026 (section 3, "The study term"): the main model stratified on the study group, the covariate form for the lead SNPs beside it; a study group with too few events merged with a neighbouring study period, a merge without the periods refused; a launch whose `COX_STUDY_TERM` is not the settings file's needs a `RUN_LABEL`; the study column cannot also be `COX_STRATA`, in `COX_EXTRA_COVARIATES` or in `COVARIATES` (a `FACTOR_COVARIATES` entry on it is left out of the survival tasks); survival traits only |
| Covariates | `covariate_cols`, `gxg_covariates` | `COVARIATES` (default: the bundle's `phenotypes/covariates.txt`, this study `sex, age_at_diagnosis, wbc_dx_log10, cyto_risk`, then `PC1..PC<N_PCS_MODEL>`) | the launcher refuses a name that is not a column, the adapter a non-numeric one that `FACTOR_COVARIATES` does not declare; the list used is written as `## covariates=` above every results table |
| Categorical covariates | (none) | `FACTOR_COVARIATES` (this study `cyto_risk:favorable`) | `column:reference_level` or `column:@largest` (the level with the most analysed samples); 0/1 indicators for the other levels among the analysed samples, added to the model if `COVARIATES` lacks the column; the expansion is written as `## factor_covariates=` and filed as `adapter_factor_covariates` (INFO, with the count per level) |
| PCs in the model | (in `covariate_cols`) | `N_PCS_MODEL` (5) | how many to use: see "How many PCs" below |
| Lead-SNP refit | (none) | `VARIANT_INCLUDE` (a file of variant IDs), `LEAD_SNP_P` (built-in 5e-8; this study 1e-5), `STRATA_LIST=POOLED`, `LEAD_SNP_PRIMARY` (the run the lead SNPs are compared with) | the study-cohort sensitivity arm and its reference, below |
| Ancestry column | `gxg_ancestry_col` | `ANCESTRY_COL` | GRAF-ANC codes or labels |
| Strata rules | `min_stratum_n`, `bin/ancestry_config.R` | `STRATA_LIST` (default: every stratum of the bundle's `ancestry/strata.tsv`; a name it lacks is refused), `MIN_STRATUM_N`, `bin/ancestry_config.R` | `MIN_STRATUM_N` default 50 (decided 10 Nov 2026); a smaller stratum is skipped, and STEP 2 names it in the pooled file's `## strata_skipped=` |
| Known loci | `gxg_known_loci`, `gxg_use_default_loci` | `KNOWN_LOCI`, `GXG_USE_DEFAULT_LOCI` | default table is a starting point; verify positions |
| Custom variants | `gxg_custom_variants` | `GXG_CUSTOM_VARIANTS` | GRCh38, one per line |
| Steps run | (no switch) | `RUN_PRS`, `RUN_COLOC`, `RUN_VALIDATION`, `RUN_GXG` (default `false`) | every SLURM launch prints the steps it deferred |
| Hit selection among LD-correlated hits | `gxg_prune_mode`, `gxg_cond_p_threshold`, `gxg_max_pair_r2`, `gxg_min_distance_kb` | `GXG_PRUNE_MODE`, `GXG_COND_P` | conditional (default): LD-correlated hit tested conditional on kept hits, kept if cond P < 1e-4; precedence GWAS > custom > known |
| Tractor | `tractor_aac_pops`, `tractor_lat_pops`, `tractor_ref_ancestry`, `tractor_mac_min` | `data/tractor/<stratum>/ancestries.txt`, one per stratum, read by `submit_gwas_array.sh`; `MAC_MIN` | no default list: a stratum without the file is refused. `MAC_MIN` default 10; open question: the handoff contract says 20 |

**The three MRD launches (decided 17 Nov 2026).** One for the whole cohort, one per MRD group, each over
every ancestry stratum (and pooled across them in STEP 2):

```bash
slurm/submit_full_pipeline.sh                  # MRD level, EFS, OS; EFS/OS adjusted for mrd_level (one trend term)
ARM=mrd_pos slurm/submit_full_pipeline.sh      # EFS and OS in mrd = 1, no MRD covariate  -> results/mrd_pos/
ARM=mrd_neg slurm/submit_full_pipeline.sh      # EFS and OS in mrd = 0, no MRD covariate  -> results/mrd_neg/
ARM=all slurm/submit_full_pipeline.sh          # the three above, one launch and one run record each
```

`ARM=all` dry-runs every launch first, so a refusal in the last stops it before the first is queued.

**How many PCs (`N_PCS_MODEL`, 5 to 8 for this cohort).** Start at 5. Look at the PC-AiR scree plot (the
variance each PC explains, from the structure step) and the genomic-control lambda of each stratum's EFS
and OS GWAS: add PCs while the scree still drops and lambda is above about 1.05, and stop once lambda
stops falling, since every extra PC costs a degree of freedom in a stratum of a few hundred children. Set
the chosen number in `config/gwas_settings.txt` (and record why in the run's notes); the PC files must
carry that many PCs (the launcher checks).

**The sensitivity analyses of the survival traits' relatives (GW-11, 30 Nov 2026; auto, 1 Dec 2026).** The primary
launch fits EFS and OS, per analysis, with the model `SURVIVAL_RELATEDNESS=auto` chose (section 3; `relatedness.tsv`
names it for each analysis). The model it did not choose runs beside it as an arm, without overwriting the primary:

```bash
slurm/submit_full_pipeline.sh                          # primary: per analysis, Cox on its unrelated set, or coxme above 5 %
ARM=survival_frailty slurm/submit_full_pipeline.sh     # coxme on the GRM, everyone, every analysis -> results/survival_frailty/
ARM=survival_unrelated slurm/submit_full_pipeline.sh   # Cox on each analysis's unrelated set, every analysis -> results/survival_unrelated/
ARM=survival_spagrm slurm/submit_full_pipeline.sh      # Cox on everyone, P_TOTAL by SPAGRM, every analysis -> results/survival_spagrm/
ARM=mrd_pos SURVIVAL_RELATEDNESS=frailty RUN_LABEL=mrd_pos_frailty slurm/submit_full_pipeline.sh   # another arm's frailty version
```

`arm.survival_frailty` sets `SURVIVAL_RELATEDNESS=frailty TRAITS_LIST=efs,os`, `arm.survival_unrelated`
`SURVIVAL_RELATEDNESS=unrelated TRAITS_LIST=efs,os`, `arm.survival_spagrm` `SURVIVAL_RELATEDNESS=spagrm TRAITS_LIST=efs,os`;
`arm.binary_grm` `BINARY_RELATEDNESS=grm TRAITS_LIST=mrd` and `arm.binary_unrelated` `BINARY_RELATEDNESS=unrelated
TRAITS_LIST=mrd` (2 Dec 2026) ran binary MRD the same way; both are commented out since 11 Dec 2026 (owner decision D1:
binary MRD is not analysed), and a study with a binary trait declares them again with its own `TRAITS_LIST`
(`ARM=binary_grm` and `ARM=binary_unrelated` then write `results/binary_grm/` and `results/binary_unrelated/`). Where auto chose the unrelated set (relatives few) the frailty (GRM) arm is that analysis's
sensitivity analysis; where it chose the frailty (GRM) model, the unrelated arm is. None is in `ARM_ALL`, so `ARM=all`
runs none of them.

**The heterozygosity sensitivity arm (QC-3, 1 Dec 2026).** `ARM=het_keep_all slurm/submit_full_pipeline.sh` runs every
trait with the bundle's heterozygosity outliers kept (`HET_OUTLIERS=keep`, `results/het_keep_all/`); every table counts
the outliers and review samples it kept (`## heterozygosity=`).

**Study-cohort sensitivity (decided 17 Nov 2026; replaces env-MR-MEGA as the planned sensitivity).** The
lead SNPs of the MR-MEGA meta-analysis are refitted in the whole cohort in one model (`STRATA_LIST=POOLED`:
the cohort PCs and `data/tractor/cohort/` Tractor files), with `study_group` as a categorical covariate
(reference: the largest study group, `@largest`; 18 Nov 2026) standing in for genotyping chip and treatment era, and the other covariates as in the
main model:

```bash
RUN_MRMEGA=true slurm/submit_full_pipeline.sh            # main run: per-stratum GWAS, then MR-MEGA per trait
bin/mrmega_lead_snps.sh --output results/mrmega/lead_snps.txt \
    results/mrmega/efs/efs.mrmega.result results/mrmega/os/os.mrmega.result   # P < LEAD_SNP_P, one per 500 kb
ARM=pooled_unadjusted slurm/submit_full_pipeline.sh      # the reference -> results/pooled_unadjusted/gwas/<trait>/POOLED.sumstats.gz
ARM=study_cohort slurm/submit_full_pipeline.sh           # once the reference has finished -> results/study_cohort/gwas/<trait>/
                                                         #   POOLED.sumstats.gz and lead_snp_comparison.tsv
```

`bin/mrmega_lead_snps.sh` applies the validity floor (decision SP-3): a lead of a survival or binary trait counts only
when every stratum estimate that entered its meta-analysis is testable, read from `<trait>.testable.tsv`, which STEP 2b
writes next to each result; the others are named and counted (the log and the list's `#` line). A result without that
file (written before 1 Dec 2026) is refused unless `--no_validity_floor`.

`arm.study_cohort` sets `STRATA_LIST=POOLED`, `VARIANT_INCLUDE=results/mrmega/lead_snps.txt`,
`FACTOR_COVARIATES=cyto_risk:favorable,study_group:@largest` (reference: the largest study group) and
`LEAD_SNP_PRIMARY=pooled_unadjusted`. `arm.pooled_unadjusted` is the same whole-cohort refit without the
study covariate: `STRATA_LIST=POOLED` and the same `VARIANT_INCLUDE`, with the settings file's
`FACTOR_COVARIATES=cyto_risk:favorable`, so the two models differ only in `study_group` (cytogenetic risk
is in both, as in the main model). **Since 1 Dec 2026** EFS and OS carry the study term in every launch (section 3,
"The study term"), so `arm.pooled_unadjusted` also sets `COX_STUDY_TERM=none`, and in `arm.study_cohort` EFS and OS
take `study_group` as their study term (stratified, the settings file's `strata`) rather than as a factor: a survival
task leaves the `study_group:@largest` entry out of its `--factor_covariates` and says so in its log; the binary and
quantitative traits keep it. For EFS and OS the comparison is therefore unadjusted versus stratified on study, and the
study-cohort launch's `study_term_sensitivity.tsv` adds study as a covariate for every lead SNP.

**The comparison table (decided 18 Nov 2026).** With `LEAD_SNP_PRIMARY` set, STEP 2 of the study-cohort
launch runs `bin/lead_snp_comparison.sh` per trait and writes
`results/study_cohort/gwas/<trait>/lead_snp_comparison.tsv`. A **lead SNP** is every variant of the
primary model, i.e. every MR-MEGA lead the two refits were given (`--all`; decided 30 Nov 2026, so the
table cannot come out empty because the whole-cohort refit is weaker than MR-MEGA; one with no `P_TOTAL`
in the primary is listed as `untested_in_primary` and never holds). The primary model is the
reference's
`results/pooled_unadjusted/gwas/<trait>/POOLED.sumstats.gz`; it is looked up by `ID` (`chr:pos:ref:alt`,
so the effect allele is the same) in the comparison model, this launch's `POOLED.sumstats.gz`, and it
**holds** when its `BETA_TOTAL` has the same sign there (neither 0) **and** `P_TOTAL < 0.05` there
(P = 0.05 does not hold). The effect compared is the total-dose 1-df test (`BETA_TOTAL`, `SE_TOTAL`,
`P_TOTAL`; `docs/SUMSTATS_SCHEMA.md`), read by column name. Columns: `ID CHR POS beta_primary
se_primary p_primary beta_comparison se_comparison p_comparison same_direction holds note`, smallest
`p_primary` first; `same_direction` is `yes`, `no` or `NA`, `holds` `yes` or `no`, and `note` one of
`holds`, `p_not_below_0.05`, `opposite_direction`, `no_direction` (a `BETA_TOTAL` of 0, or NA in the
primary), `untested_in_comparison` (NA there) and `missing_from_comparison`. A lead SNP missing from, or
untested in, the comparison model **never holds**; each is counted apart, and the job log names the missing ones. The
`##` lines state both rules, both inputs with their `n`, `covariates`, `factor_covariates`,
`variant_include`, `relatedness` (a warning when the two handled relatives differently) and, for a survival trait, `study_term` and `study_groups` (1 Dec 2026), the covariates only one model has (`covariates_comparison_only`: the `study_group`
indicators), and the counts (`n_lead`, `n_holds`, `n_does_not_hold`, `n_missing_from_comparison`,
`n_untested_in_comparison`). With no lead SNP the file has the `##` lines, a `## note=` saying so and the
column header, and the job goes on (exit 0). The launcher refuses `ARM=study_cohort` (a dry run warns)
until the reference's `POOLED.sumstats.gz` exists for every trait, `LEAD_SNP_PRIMARY` on a launch that is
not `STRATA_LIST=POOLED`, and `LEAD_SNP_PRIMARY` naming the launch's own `RUN_LABEL`. By hand, on any two
tables: `bin/lead_snp_comparison.sh --primary A --comparison B --output OUT [--p P]`.

## 6. SLURM orchestration (`slurm/submit_full_pipeline.sh`)

```mermaid
flowchart TD
    S0["STEP 0  submit_pcair.sh<br/>ingest the bundle's PCs (cohort + within-stratum) and GRM<br/>STRUCTURE_SOURCE=compute: PC-AiR / PC-Relate instead"]
    S1["STEP 1  submit_gwas_array.sh<br/>traits x strata, 22-chromosome arrays<br/>Tractor-GENESIS for every trait<br/>--ancestries from data/tractor/&lt;stratum&gt;/ancestries.txt"]
    S0b["STEPS 0b-0d  RUN_TRACTOR_PREP=true<br/>submit_la_extract.sh: local ancestry (RFMix v2 default, or FLARE) -> Tractor (22 tasks, lai)<br/>submit_tractor_layout.sh: ancestries, then strata x 22 split"]
    S0 -.-> S0b -.-> S1
    S1a["STEP 1a  submit_unrelated_set.sh<br/>the survival and binary traits' unrelated set of each analysis<br/>(each stratum, and POOLED) from the PC-Relate kinship,<br/>and its primary models (auto: Cox / logistic, or coxme / GRM above 5 %)<br/>SURVIVAL_ / BINARY_RELATEDNESS=auto (this study) or unrelated"]
    S0 --> S1a -->|"survival traits"| S1
    S0 --> S1
    S2["STEP 2  per trait: strata disjoint, every stratum complete or skipped<br/>chr* -> <stratum>.sumstats.gz, QQ + lambda GC per stratum<br/>bin/meta_analyze_strata.R -> POOLED.ivw_descriptive.sumstats.gz"]
    S3["STEP 3  submit_prs_array.sh<br/>6 PRS methods per trait<br/>RUN_PRS=true"]
    S4["STEP 4  colocalization, one array per trait<br/>results/gwas/&lt;trait&gt;/POOLED.ivw_descriptive.sumstats.gz<br/>one task per QTL type (6)<br/>RUN_COLOC=true"]
    S5["STEP 5  PRS validation tables combined per trait<br/>(the summary report is not implemented)<br/>RUN_VALIDATION=true"]
    S6["STEP 6  submit_gxg_array.sh<br/>per trait: POOLED + each stratum,<br/>then ancestry-heterogeneity job<br/>RUN_GXG=true"]
    S2b["STEP 2b  submit_mrmega.sh, per trait<br/>K strata with sumstats, pc_axes = min(K-2, MRMEGA_PCS)<br/>K=2 fixed effect, K&lt;2 excluded<br/>RUN_MRMEGA=true"]
    S2 -.-> S2b
    S2c["STEP 2c  submit_multisusie.sh, per survival / quantitative trait<br/>plan: inputs from the null models, windows from the hits<br/>then a window array and the merge (afterok), submitted by the plan job<br/>RUN_MULTISUSIE=true"]
    S2 -.-> S2c
    F["run record finalise<br/>afterany on every job<br/>trace.tsv + summary.md"]
    S1 --> S2
    S2 -.-> S3 -.-> S5
    S2 -.-> S4
    S2 -.-> S6
    S2 --> F
```

Dashed steps are off by default and run only with their `RUN_*` variable set to `true`; every
launch prints the ones it deferred. Before step 0's job is queued the launcher reads the bundle's sample QC itself (2 Dec
2026): the QC flag tables, the sex review and the sample exclusions (`EXCLUDE_SAMPLES`), so their counts are in the launch
log and `params.tsv`; nobody is removed by it (section 10, "Step 0"). STEP 1a (one job, after step 0) runs whenever a survival trait runs with
`SURVIVAL_RELATEDNESS=auto` or `unrelated`, or a binary trait with `BINARY_RELATEDNESS=auto` or `unrelated` (2 Dec
2026); those GWAS arrays wait on it and each task reads its analysis's decision when it runs (so every such task gets
both inputs, the unrelated set and the GRM), the quantitative ones do not wait (section 3); with
`SURVIVAL_RELATEDNESS=frailty` or `spagrm` the survival traits read no set, with `BINARY_RELATEDNESS=grm` the binary
ones. Steps 0b-0d (CP-16, `RUN_TRACTOR_PREP=true`) make the Tractor
files from the bundle's local ancestry instead of expecting `data/tractor/<S>/` to be prepared. The
bundle's manifest says which caller made it (`# lai_method`): RFMix v2 (`rfmix2`, the default since
9 Dec 2026) or FLARE (`flare`; a bundle without the line is FLARE's). 0b runs, per chromosome,
`bin/la_to_tractor.sh`: for rfmix2, Tractor's `extract_tracts.py` on the phased dosage VCF restricted
to the maf01 sites and RFMix's `chr{N}.msp.tsv` (labels from the msp's own code line; the log says
how many VCF records fall outside the msp windows and so are not in the Tractor files); for flare,
Tractor's `extract_tracts_flare.py` on FLARE's VCF (labels from the index map, checked against the
FLARE VCF's own `##ANCESTRY` line; `bin/la_flare_to_tractor.sh` is this form under its old name).
Either way every ancestry needs a hapcount and a dosage file and hapcounts sum to 2, and the files go
into `data/tractor/cohort/`; the launcher refuses when the lai env lacks the method's Tractor script; 0c writes each
stratum's `ancestries.txt` (the ancestries carrying at least `LA_MIN_SHARE`, default 0.01, of its
haplotypes; a curated file already there is kept); 0d splits each stratum x chromosome by
`results/strata/<S>.samples.txt`, folding an ancestry left out into EUR, and gives a one-ancestry
stratum a single `chr<N>.ancdose.<anc>.tsv.gz` (the summed hard-call dose) and no hapcount file. STEP 2b (MR-MEGA, CP-20) counts K, the strata whose
`<stratum>.sumstats.gz` exists, and uses `pc_axes = min(K-2, MRMEGA_PCS)` (default 3): K = 2 is a
fixed-effect meta-analysis, not MR-MEGA, and says so in its output header; K < 2 excludes the
trait, and the log says why. `DRY_RUN=1 bash slurm/submit_mrmega.sh <trait>` prints the decision.
Its per-stratum input (one effect per variant: `BETA_TOTAL`, the total-dose test, with `SE_P_TOTAL`, the SE that
agrees with its corrected p; `SE_TOTAL` for a table written before 1 Dec 2026) comes
from `bin/sumstats_to_mrmega.py` (CP-19), which checks EA = ALT / NEA = REF against the bundle's
`.bim`; results go to `results/mrmega/<trait>/` (`docs/SUMSTATS_SCHEMA.md`).
STEP 2c (MultiSuSiE, 15 Dec 2026, `RUN_MULTISUSIE=true`; `docs/methods/MULTISUSIE.md`) submits, per survival and
quantitative trait, a plan job after the trait's combine job (a binary trait is not fine-mapped with it, said in the
log). The plan job reads each stratum's null model and table (`bin/multisusie_inputs.R`), chooses the windows from the
hits of the strata and of the pooled IVW file (`bin/multisusie_windows.py`; P < `MSUS_HIT_P`, 5e-6, the paper's rule),
passes its gate, then submits one array task per window (`bin/run_multisusie.py`: in-sample LD from the bundle's
phased dose VCFs, MultiSuSiE) and the merge job (`bin/multisusie_merge.py`), `afterok` on the array. Fewer than two
strata with a table and a null model: the trait is excluded (exit 0, said). `DRY_RUN=1 bash slurm/submit_multisusie.sh
<trait>` prints the strata, the settings and what it would submit; `MSUS_LOCAL=1` runs every step in one job.
The launcher needs `SLURM_PARTITION` and `SLURM_ACCOUNT` in
the environment and puts them on every sbatch line, with absolute log paths under `LOG_DIR`
(default `<repo>/logs`). Every job activates its conda env first (`source bin/activate_env.sh
gwas-r`, which also puts `TMPDIR` on disk) and writes its row of the run record,
`results/run_record/<run_id>/` (section 9). Site settings: `docs/HPC_SITE.md`; setup and check
steps: the combined runbook (the harmonization repo's `genotyping_pipeline/benchmarking/SMOKE_RUNBOOK.md`,
part "GWAS pipeline").

Results land under `results/gwas/<trait>/<stratum>/`, `results/mrmega/<trait>/`, `results/multisusie/<trait>/`,
`results/prs/<trait>/`, `results/coloc/<trait>/`, `results/gxg/<trait>/`.

## 7. Dual structure: both paths call the same scripts

Every analysis step now has one implementation in `bin/` that both the
Nextflow modules and the SLURM scripts call:

| Step | Script | Nextflow process | SLURM |
|---|---|---|---|
| Structure: ingest the bundle's PCs and GRM | `ingest_structure.R` | (none) | `submit_pcair.sh` (step 0, default) |
| PC-AiR + PC-Relate (comparator) | `genesis_pcair_pcrelate.R` | `GENESIS_PCAIR_PCRELATE` | `submit_pcair.sh` with `STRUCTURE_SOURCE=compute` |
| The survival traits' unrelated set of each analysis, and its model | `unrelated_set.R` | `UNRELATED_SET` (each Tractor group; POOLED for GxG / PRS validation) | `submit_unrelated_set.sh` (step 1a) |
| Local ancestry -> Tractor files (`<prefix>.hapcount.<LABEL>.txt.gz`, `<prefix>.dosage.<LABEL>.txt.gz`) | two implementations, same names and columns: `extract_tractor_tracts.py` (+ `flare_to_msp.py`) on the Nextflow path; Tractor's own `extract_tracts.py` / `extract_tracts_flare.py` through `la_to_tractor.sh` on SLURM. They differ at msp window edges (`extract_tractor_tracts.py`: `spos <= POS <= epos`, sites past the last window skipped; Tractor v1.2.0: `spos <= POS < epos`, sites past the last window take its calls), and `extract_tractor_tracts.py` writes a missing allele of a phased GT as NA but skips a record with any unphased GT, `./.` included | `LAI_FLARE_TO_MSP`, `TRACTOR_EXTRACT_TRACTS` | `submit_la_extract.sh` + `submit_tractor_layout.sh` (steps 0b-0d); `slurm/prepare_tractor_inputs.sh` is a by-hand helper, not called |
| Tractor-GENESIS GWAS | `tractor_genesis_adapter.R` | `TRACTOR_GENESIS` | `submit_gwas_array.sh` |
| Strata meta-analysis | `meta_analyze_strata.R` | (MR-MEGA in Nextflow) | step 2 |
| MultiSuSiE fine-mapping across strata | `multisusie_inputs.R`, `multisusie_windows.py`, `run_multisusie.py`, `multisusie_merge.py` | `MULTISUSIE_PLAN`, `MULTISUSIE_FIT`, `MULTISUSIE_MERGE` (the Tractor-GENESIS groups) | `submit_multisusie.sh` (step 2c) |
| PRS (6 methods, LA partial, stratified validation) | `calculate_prs_admixed.R` | `PRS_METHOD`, `PRS_LA_PARTIAL`, `PRS_VALIDATE_STRATIFIED` | `submit_prs_array.sh` |
| Colocalization (coloc.susie, HyPrColoc, SMR; OPERA program) | `run_colocalization.R`, `opera_tools.py` | `COLOC_RUN`, `COLOC_COMBINE`, `OPERA_MAKE_BESD`, `OPERA_RUN` | step 4 (SMR; OPERA not run there) |
| GxG interaction | `run_gxg_interaction.R` | `GXG_*` | `submit_gxg_array.sh` |
| QC verdicts and sample accounting (sourced) | `qc_assert.R` | inside the scripts above (no gates) | inside the scripts above; gates via `qc_gate.sh` (section 10) |

The wrappers under `shell/` call the same `bin/` scripts but are debug-only, not the execution
path: they do not pass `--stratum`, `--mac_min` or `--chromosome`, activate no env and write no
run record (`shell/README.md`).

The older single-method modules (`prs_csx`, `prs_cs`, `gaudi`, `ldpred2`,
`coloc`, `ecaviar`, `fastenloc`) remain in `modules/local/` but are no longer
wired into the workflow.

## 8. What comes out per ancestry

Tractor-GENESIS reports, for every variant and trait: `P_JOINT` (any effect),
and for each ancestral background `BETA_<anc>`, `SE_<anc>`, `Z_<anc>`,
`P_<anc>`, `MAC_<anc>`, plus `P_HET` and `I2` for whether the effects differ
across backgrounds. The per-stratum SLURM runs add stratum-level results
(one per stratum of the bundle's `strata.tsv`) on top, and `meta_analyze_strata.R` pools each
background across strata.

STEP 2 (one job per trait) first checks the strata: no sample in two
`results/strata/<S>.samples.txt` (else `strata not disjoint`), and every stratum either has all 22
chromosomes' results or was skipped below `MIN_STRATUM_N` on every chromosome (each task's
`run_counts.tsv` says which); anything else stops the job naming the stratum. It then combines
the chromosomes, plots each analysed stratum's QQ for `P_JOINT` and `P_TOTAL` (`qq/<S>.<P column>.qq.png`)
and writes their genomic-control lambdas to `lambda_gc.tsv` (trait, stratum, P column, lambda, number of
P values; also into the run record, section 9: the PC count is chosen from these), and pools the analysed
strata into `POOLED.ivw_descriptive.sumstats.gz` (a
descriptive IVW fixed-effect summary with I² per variant, each stratum weighted by its p-consistent `SE_P_*`, and a
pooled `TESTABLE_*` that is 1 only when every stratum estimate in it is; decided 30 Nov 2026, as the random-effects REML
fit per variant would have taken ~80 h genome-wide in a 4 h job; MR-MEGA is the cross-ancestry test),
whose `##` lines name the strata pooled, the strata
skipped and the backgrounds. Its `P_JOINT` is Fisher's combination of the strata's (descriptive; its
`## P_JOINT=` line says so): the plots, `bin/filter_gwas_results.py`, the local-ancestry PRS fallback,
GxG hit selection and the Nextflow region / MAGMA / lambda steps read that line, default to `P_TOTAL` on
such a file and refuse an explicit `P_JOINT` (30 Nov 2026); a per-stratum table keeps `P_JOINT`, Tractor's
joint test. With fewer than two analysed strata no pooled file is written. On a
launch with `LEAD_SNP_PRIMARY` (the study-cohort arm) it also writes `lead_snp_comparison.tsv`
(section 5). It counts the lead SNPs (decision SP-3) in `lead_snps_floor.tsv`: per analysed stratum and P column
(`P_TOTAL`, `P_JOINT`; the pooled file's `P_TOTAL`), the variants below `LEAD_SNP_P`, how many only through an
untestable test (left out of every lead list of a survival or binary trait; `NA` for a quantitative one) and how many
stay; also into the run record (section 9). For a survival trait with a study term (`COX_STUDY_TERM`, section 3) it gathers every analysed stratum's
`study_groups.tsv`, `study_merges.tsv` and `study_term_sensitivity.tsv` into one of each for the trait (chr1's groups
and merges, which every chromosome repeats; the sensitivity rows of every chromosome). PRS adds the local-ancestry partial scores, and
GxG reports every interaction pooled, per stratum, and for ancestry
modification.

## 9. Run record (SLURM)

Every launch of `slurm/submit_full_pipeline.sh` writes `results/run_record/<run_id>/`
(`results/` is not committed):

| file | written by | content |
|---|---|---|
| `params.tsv` | the launcher, before any job | every number-changing switch: `param`, `value`, `set_by` (`environment`, `default`, or `job` for a file the job picks at run time) |
| `run_info.tsv` | the launcher | run id, git commit, uncommitted changes yes/no, launch time and host, partition, account, deferred steps, the finalise job id |
| `jobs.tsv` | the launcher | every job it submitted: label, job id |
| `trace.d/*.tsv` | each task, for itself | one row per task (below) |
| `trace.tsv` | the finalise job | all rows, plus `state`, `max_rss`, `elapsed` from `sacct`, `exit_from`, `task_status` |
| `summary.md` | the finalise job | tasks per step: exit codes, strata skipped below `MIN_STRATUM_N`, largest MaxRSS, longest Elapsed; the tasks that did not exit 0; the adapter's totals; the QC assertions per id, with every FAIL and OVERRIDE; the relatives in the survival and binary analyses (the rule, step 1a's counts, share, primary models and reasons per analysis, the seed, the related pairs split across strata; at the top, where the frailty model or the GRM mixed model is primary, or the warning when relatives are not few under `SURVIVAL_RELATEDNESS=unrelated` or `BINARY_RELATEDNESS=unrelated`); the heterozygosity outliers (`HET_OUTLIERS`, the bundle's counts, the accounting rows per analysis); step 0's QC flags, sex review and sample exclusions (`QC_FLAGS`, `SEX_REVIEW`, `EXCLUDED_SAMPLES`, each excluded sample with its reason, the accounting rows per analysis); the lead SNPs and the validity floor (`lead_snps.tsv`); the lambda GC table |
| `relatedness.tsv` | step 1a (`bin/unrelated_set.R`) | the decision table: per analysis (each stratum, and POOLED) `analysis`, `n_candidates`, `n_removed`, `n_kept`, `share_removed`, `primary` (unrelated or frailty), `kept_file`, `reason`; `##` lines: the mode, threshold, seed, subset, heterozygosity rule, the candidates, pairs by degree, related pairs split across strata, the kept and removed files, `frailty_primary=` (auto: where the frailty model is primary) or `warning=` (unrelated: where more than `SURVIVAL_REMOVED_WARN_SHARE` is removed) |
| `lambda_gc.d/<trait>.tsv`, `lambda_gc.tsv` | each combine job; merged by the finalise job | genomic-control lambda per trait, stratum and P column (`P_JOINT`, `P_TOTAL`), with the number of P values and the QQ plot's path |
| `lead_snps.d/<trait>.tsv`, `lead_snps.tsv` | each combine job; merged by the finalise job | per trait, stratum and P column: the model, `LEAD_SNP_P`, the variants below it, those left out as untestable (decision SP-3) and those listed |
| `sex_review.tsv` | the launcher (2 Dec 2026) | step 0's sex review as this launch wrote it (also `results/qc/sex_review.tsv`; columns in `docs/SUMSTATS_SCHEMA.md`); header only when nothing is to review |
| `excluded_samples.tsv` | the launcher, when `EXCLUDE_SAMPLES` is set (2 Dec 2026) | the samples this launch leaves out of every analysis, each with its reason; `##` lines: the list it was read from and who set it, `n`, `ids_md5`, the cohort it was checked against. Every job reads this copy, so the list cannot change under a running launch |
| `qc/assertions.d/`, `qc/accounting.d/` | each step, for itself | one small file per QC verdict and per sample-accounting row (section 10) |
| `qc/qc_assertions.tsv` | the finalise job | every verdict: `id`, `verdict` (`PASS`, `FAIL`, `INFO`, `OVERRIDE`), `n`, `message` |
| `qc/sample_accounting.tsv` | the finalise job | samples at every join: `step`, `stratum`, `trait`, `chromosome`, `n_in`, `n_out`, `n_removed`, `reason` (the bundle's `qc/sample_accounting.tsv` columns, plus where) |

`run_id` is `<yyyymmdd-HHMM>_<git commit>_<n>`, computed once at launch and passed to every job; `n`
keeps two launches in the same minute on the same commit apart. A trace row holds: step, Slurm ids,
host, env and the sha256 of its yml (from `envs.tsv`), the sha256 of the job script, the command
line, the md5 of each input, start, end and exit status. For GWAS tasks it also holds the adapter's
counts from `<output_prefix>.run_counts.tsv`: `n_null` (samples in the null model), `n_tested`,
`n_pass_mac`, `n_failed`, and `task_status` (`ok`, `skipped_below_min_stratum_n`, or
`refused_zero_events`, or `refused_study_merge` when the study groups needed merging and could not be). The counts file
itself also holds `n_events` (survival; `n_cases` for a binary trait), `null_converged`, `null_warnings`,
`frailty_variance` (coxme only, per unit of the GRM), `study_term` (`strata`, `covariate`, `none`, or `strata_noop` /
`covariate_noop` with one study group), `n_study_groups`, `n_study_merges` and `n_study_sensitivity` (the lead SNPs
refitted with the other form), `relatedness` (the model fitted: unrelated, frailty, grm, as_given), `relatedness_given`
(`SURVIVAL_RELATEDNESS` as passed: auto, unrelated, frailty), `relatedness_share` (the analysis's share removed, from
step 1a), `n_relatives_left_out`, `het_exclude`, `n_het_outliers_excluded` and `n_excluded_samples` (`EXCLUDE_SAMPLES`);
`params.tsv` has `SURVIVAL_STUDY_TERM`, the study term in words, `SURVIVAL_ANALYSIS`, the relatedness rule in words,
`HET_FLAGS`, the bundle's heterozygosity counts, and step 0's `QC_FLAGS`, `SEX_REVIEW` and `EXCLUDED_SAMPLES` (section 10); other steps have `NA` there. Each task writes its own file, so concurrent array tasks never write to the same
file. The row is written when the task starts, before the env is activated, and rewritten when it
ends: a task that fails at activation still has a row, a task killed by Slurm's time limit records
exit 143, and one killed outright (out of memory) gets its exit status from `sacct` (`exit_from`
says which). Tasks that never started (cancelled after a failed dependency) are listed from `sacct`
too.

The finalise job (`bin/run_record_finalize.sh`) is submitted last, with
`--dependency=afterany:<every job>`, so it starts once all of them have ended, however they ended.
Re-run it by hand at any time: `bin/run_record_finalize.sh results/run_record/<run_id>`. Jobs
submitted later by a running job (the GxG heterogeneity job) are not waited for; re-run it after
them. A script submitted by hand, without the launcher, writes to
`results/run_record/direct_<job id>/`.

In R: `trace <- read.delim("results/run_record/<run_id>/trace.tsv", na.strings = "NA")`.

The switch names are the ones the scripts read. Each has one default and one domain, in
`RR_SWITCHES` in `bin/run_record.sh` (`NAME|DEFAULT|what it changes|DOMAIN`); the scripts read the
default with `$(rr_default NAME)`, so a job submitted by hand gets the launcher's default, and a test
fails if a script carries a default of its own (B-05). The launcher refuses, before anything is
queued, any switch outside its domain (`bool` true / false, `int1` a whole number >= 1, `num` a
number > 0, `enum:...`, `names`, `props`), naming each one: e.g. `REFUSED: MAC_MIN=abc; use a whole
number >= 1`. `params.tsv` says where each value came from: `environment`, `default`, `job`, or
`bundle` (STRATA_LIST and COVARIATES derived from the handoff bundle).

Sensitivity arms (B-05): `RUN_LABEL=<name>` puts a launch's results under `results/<name>/`
(`gwas/`, `prs/`, `coloc/`, `gxg/`, `relatedness/`, `run_record/`, the run's `qc/`); the structure step's
`results/pcair/` and `results/strata/` stay shared, so step 0 runs once (`SKIP_PCAIR=true` for the
later arms). `RUN_LABEL` is recorded in `run_info.tsv`, not in `params.tsv`, so two arms' `params.tsv`
differ exactly in the switches that differ. A dry run prints the `params.tsv` it would write.
`PC_SCALE` (`stratum`, default: each stratum's within-stratum PCs; `cohort`: the cohort PCs; read by
`slurm/submit_gwas_array.sh` and checked by the launcher) and
`MIX_RETAIN` (`true`, default; `false` leaves the bundle's MIX stratum out) are the other arm switches. `STRATUM_MIN_N` (the scripts read `MIN_STRATUM_N`) and
`BUNDLE_RULES` are read by no script; the launcher refuses to start if either of them is set,
rather than ignore it.

## 10. QC verdicts and gates (SLURM)

A check that matters is filed as a verdict, and the next step refuses to start unless the verdict
is there and did not fail. "The check did not run" and "the check passed" are kept apart: a
**missing** verdict stops a gate exactly as a failed one does.

- **Filing** (`bin/qc_assert.R`, sourced by the R steps): `qc_assert(id, pass, n, message)` writes
  one verdict, `qc_account(step, n_in, n_out, reason, stratum, trait, chromosome)` one
  sample-accounting row, each to its own file under `GWAS_QC_DIR` (the launcher sets
  `results/run_record/<run_id>/qc`; a script submitted by hand uses `results/qc`). From a shell:
  `Rscript bin/qc_assert.R --id <id> --verdict PASS|FAIL|INFO [--n N] [--message text]`.
- **Gating** (`bin/qc_gate.sh --require id1,id2`): exit 0 only if every required id has at least
  one row and none of its rows is `FAIL`; otherwise it prints `missing assertion <id>` or
  `assertion <id> failed: <message>` and the job stops with exit 3.
  `QC_GATE_OVERRIDE=<id>[,<id>]` lets the named ids through and records an `OVERRIDE` row (who,
  when, what it overrode); the switch is in `params.tsv`. There is no switch that skips every gate,
  and the required lists (`QC_REQUIRE_*` in `bin/slurm_utils.sh`) are not read from the environment.

| gate | runs in | requires | filed by |
|---|---|---|---|
| step 0 -> 1 | every GWAS task, before the adapter; step 1a | `pcair_pc_merge`: every row of each `*.phenotypes.with_pcs.tsv` has its PCs; `duplicates_removed`: the duplicate / MZ check ran (below) | `bin/ingest_structure.R` (`pcair_pc_merge` once per file: cohort and each stratum), or the comparator `bin/genesis_pcair_pcrelate.R` |
| step 1a -> 1 | every survival GWAS task with `SURVIVAL_RELATEDNESS=auto` or `unrelated`, and every binary one with `BINARY_RELATEDNESS=auto` or `unrelated` (2 Dec 2026), before the adapter (`QC_REQUIRE_UNRELATED`) | `unrelated_set`: every analysis's unrelated set, read back from disk, holds no pair above `SURVIVAL_KIN_THRESH` (`FAIL` when one does, is missing, or the kinship was refused) | `bin/unrelated_set.R` (step 1a) |
| step 1 -> 2 | the combine job, before combining | `adapter_stratum_check` (samples belong to the stratum; `INFO` when no strata file), `adapter_sample_join` (phenotype and Tractor samples overlap), `adapter_grm_cover` (every joined sample is in the GRM; `INFO` without `--kinship`), `adapter_model_n` (the null model was fitted on exactly the complete cases; `INFO` for a stratum skipped below `MIN_STRATUM_N`), `adapter_null_converged` (the null fit converged, with its warnings, e.g. coxph's "coefficient may be infinite" naming the covariate; `INFO` when the fitter reports no convergence, `FAIL` for a survival trait with no event, which also stops the task), `adapter_hapcount_sum` (every sample's hapcounts over the modelled ancestries sum to 2 at every variant; a `FAIL` also stops the task; `INFO` for a one-ancestry stratum without a hapcount file), `adapter_relatedness` (1 Dec 2026: a survival trait fitted on its analysis's unrelated set (`--survival_relatedness unrelated`, or `auto` where step 1a chose it) analysed only members of the set and no pair of them is above the threshold; a `FAIL`, when step 1a's decision or the set is missing, was chosen for another subset or heterozygosity rule, a pair is related, or the frailty model was chosen and coxme is not installed, also stops the task; `INFO` for every other task, naming what it does with relatives, and why), `adapter_study_term` (1 Dec 2026: the study term of a survival trait, its groups and merges, `PASS`; `INFO` for a binary or quantitative trait, without a study term, or when it is a no-op; a `FAIL`, when the study groups needed a merge and the enrolment periods were missing or lacked a group, also stops the task) | `bin/tractor_genesis_adapter.R`, every task |
| MultiSuSiE plan -> windows | the plan job of step 2c, before it submits anything (`QC_REQUIRE_MULTISUSIE_PLAN`) | `multisusie_inputs` (every stratum's null model and table agree on the model, N and events; `varY` computed), `multisusie_windows` (`PASS`, or `INFO` when there is no hit; not filed when an input is unreadable) | `bin/multisusie_inputs.R`, `bin/multisusie_windows.py` |
| MultiSuSiE merge | the merge job of step 2c, after it has written its outputs (`QC_REQUIRE_MULTISUSIE`) | the two above, `multisusie_converged` (every window converged, or was refitted with the residual variance fixed and converged), `multisusie_merge` (every window has its results). The gate reads the launch's whole `qc/`, so a window of one trait that did not converge stops the merge of the traits merged after it; `QC_GATE_OVERRIDE=multisusie_converged` proceeds, recorded | `bin/run_multisusie.py` (each window), `bin/multisusie_merge.py` |

`structure_ingest` (`PASS`, or `FAIL` with the reason the ingest refused) is filed too, for the
record; the ingest's refusal already stops the launch through the job dependency.

Sample-accounting rows, in order: structure step `phenotype_to_fam` (bundle) or
`phenotype_to_genotype` and `sample_include` (comparator), `duplicates`, `stratum`, `pc_merge`; step 1a
`unrelated_set` (per analysis: each stratum, and POOLED); adapter
`phenotype_input`, `stratum`, `tractor_join`, `sample_subset` (with `SAMPLE_SUBSET`), `sample_exclusion` (with
`EXCLUDE_SAMPLES`: the owner's list, below), `het_outliers` (with the
heterozygosity flags: the outliers left out, or kept and counted), `unrelated_set` (a survival trait on its analysis's
unrelated set), `grm_intersection`, `study_groups` (a survival trait with a study term: the
groups, their events and the merges; no sample leaves),
`landmark_eoi` (survival, `TIME_ORIGIN=eoi`), `complete_cases`,
`min_stratum_n`, `model_n`; GxG `gxg_het_outliers`, `gxg_unrelated_set` (a survival trait whose analysis's primary
model is the unrelated set), `gxg_sample_subset`, `gxg_landmark_eoi`, `gxg_sample_exclusion`; PRS validation
`prs_validation_sample_exclusion`, `prs_validation_het_outliers`,
`prs_validation_unrelated_set`, `prs_validation_sample_subset`, `prs_validation_landmark_eoi`. A phenotype row of a sample that was never genotyped is dropped
before the PC merge, and counted; a genotyped sample left without PCs is a `FAIL`, not a silent
`NA` carried into the GWAS.

**Duplicates and MZ twins** (CP-13, `bin/duplicates.R`). Both structure paths apply one rule: a
pair with kinship > 2^(-3/2) = 0.3536 (the duplicate / MZ boundary) is a duplicate; in each group
of samples joined by such pairs the highest call rate stays (ties: the first ID), and the others
are left out of every `*.phenotypes.with_pcs.tsv`, so step 1 never sees them (the GRM and PC files
are unchanged). The list is `results/pcair/cohort.removed_duplicates.tsv` (`kept_iid removed_iid
kinship reason`, the bundle's header; header-only when none). The ingest checks the shipped
kinship and takes call rates from the `.bed` (10 blocks, at most 50,000 variants); the comparator
uses PC-Relate's kinship and the pruned SNPs. `duplicates_removed` is `PASS` once the check has
run, and `FAIL` only where the bundle's own record is contradicted: the manifest says
`duplicates_removed=yes` yet a pair remains, or `qc/removed_duplicates.tsv` lists a sample that is
still in the `.fam`. Whether upstream removes them is recorded per bundle (manifest
`# duplicates_removed`); the first real bundle answers it (X-02).

`SKIP_PCAIR=true` reuses `results/pcair/`; its verdicts (`results/pcair/qc_assertions.tsv`, written
by the structure step) are copied into the run's `qc/`, each message marked
`[carried from ..., SKIP_PCAIR=true]`. Without that file the GWAS gate stops on the missing
`pcair_pc_merge`. The Nextflow path files the same verdicts (into each task's `results/qc`) but
has no gates, except MultiSuSiE's: `MULTISUSIE_MERGE` runs the merge gate above on its trait's own verdicts and fails
the task on a failed or missing one (`multisusie_gate_override`, recorded in the task's `qc/`).

In R: `qc <- read.delim("results/run_record/<run_id>/qc/qc_assertions.tsv")`,
`acc <- read.delim("results/run_record/<run_id>/qc/sample_accounting.tsv", na.strings = "NA")`.

### Step 0: the sex review, the QC flags and the exclusion list (2 Dec 2026)

The harmonization run checks each sample's sex from its own chip's chromosome X (`check_sex = true` there since 1 Dec
2026) and flags, never removes; it also lists every sample and variant its QC checks flagged or removed
(`qc/flags_samples.tsv`, `qc/flags_variants.tsv`; `docs/HANDOFF_CONTRACT.md`). The launcher reads these at every launch,
before any job is queued (step 0's bundle intake), so the GWAS run says what the harmonization run flagged but kept, and
the owner can decide whom to leave out. Nothing in it removes anyone.

1. **The QC flags.** Counts per check and action (`flagged and kept`, `removed upstream`), for samples and for variants,
   in the launch log (`QC flags:`) and `params.tsv` (`QC_FLAGS`). A flagged sample or variant stays in every analysis
   unless `HET_OUTLIERS` (the heterozygosity outliers, read from `qc/heterozygosity_flags.tsv` as before) or
   `EXCLUDE_SAMPLES` leaves it out. A bundle made before 1 Dec 2026 has no flag tables, and the line says so.
2. **The sex review.** The bundle's `qc/sex_check.tsv` against the phenotype file's sex (`SEX_COL`, default `sex`, coded
   per `SEX_CODES`, default `male:1,female:2`). `results/qc/sex_review.tsv` lists every sample the harmonization check
   flagged (`PROBLEM`: the genotype sex is not the reported sex, or is ambiguous) and every sample whose genotype sex
   (male, female or ambiguous) is not the phenotype file's, with both sexes, F, the informative X SNPs, the Y calls, the
   chip and a reason in words (the columns: `docs/SUMSTATS_SCHEMA.md`). `TOO_FEW_X_SNPS` (no genotype sex) and an unknown
   phenotype sex are not compared, and are counted. The counts go to the launch log (`Sex check:`) and `params.tsv`
   (`SEX_REVIEW`); the file is rewritten at every launch (header only when nothing is to review) and copied into the run
   record. A value of `SEX_COL` that `SEX_CODES` does not name stops the launch (the dry run warns): a review on the wrong
   coding would list the wrong people; when most of the samples compared disagree, the log warns that the coding may be
   the wrong way round. A phenotype file without `SEX_COL` gets a warning, and the review then lists the harmonization
   check's `PROBLEM` samples only. Without `qc/sex_check.tsv` (a bundle made before 1 Dec 2026, or `check_sex = false`
   upstream: its summary row says `off`) there is nothing to review, and the log says which.
3. **The exclusion list.** The owner reads the review and chooses:

   ```bash
   bin/make_exclusion_list.sh --ids S002,S006 --out data/excluded_samples.tsv     # or --all; --append adds to a list
   # the primary analysis: in config/gwas_settings.txt,   EXCLUDE_SAMPLES = data/excluded_samples.tsv
   EXCLUDE_SAMPLES=data/excluded_samples.tsv RUN_LABEL=sex_excluded slurm/submit_full_pipeline.sh   # or a sensitivity run
   ```

   `EXCLUDE_SAMPLES` is a file of sample IDs, one per line, each with its reason (the format: `docs/SUMSTATS_SCHEMA.md`;
   the helper takes the review's reason unless `--reason` gives one). The launch refuses (a dry run warns) a list it
   cannot read, an ID given twice, an empty list, and an ID that is not a sample of the bundle (its `.fam`), naming them.
   It writes the list it applies, each ID with its reason, into the run record (`excluded_samples.tsv`; `params.tsv`
   `EXCLUDED_SAMPLES`, with the count and the md5 of the IDs; a table in `summary.md`), and every job reads that copy. The
   listed samples leave every analysis that reads samples, each counted: the GWAS (every trait; accounting step
   `sample_exclusion` and `## sample_exclusion=` above every table, before the heterozygosity outliers and the unrelated
   set), step 1a's unrelated sets (they are not candidates, so none costs a relative a place; `## sample_exclusion=` in
   `relatedness.tsv`), GxG (`gxg_sample_exclusion`) and PRS validation (`prs_validation_sample_exclusion`). MR-MEGA's
   inputs are the strata's GWAS tables: STEP 2b refuses a table whose `## sample_exclusion=` names another list (e.g. one
   left from an earlier launch for a stratum now skipped below `MIN_STRATUM_N`). As for `HET_OUTLIERS`, a list other than
   the settings file's needs a `RUN_LABEL`, so the primary results are not overwritten. The structure (PCs, GRM,
   kinship) is the bundle's and is not recomputed: an excluded sample's rows are simply not used.

**The bundle checker** (`bin/check_handoff_bundle.sh`, run by hand before a launch, as before) validates these files
when they are there, as the harmonization pipeline's copy does: its sections 7 (the flag tables and the QC summary), 7b
(`qc/sex_check.tsv`), 7c (`qc/platform_frequency.tsv`) and 8 (`reports/`), ported on 2 Dec 2026 from that copy at its
commit b1eb603, each section naming the commit it came from, so the two copies can be compared. The flag tables and the
summary come together and must agree with each other and with the bundle; `qc/sex_check.tsv` is one row per `.fam`
sample in `.fam` order with a known status, its `PROBLEM` samples the `sex_check` rows of the flag table, required when
the summary's `sex_check` row is `flag` and refused when it is `off`; `qc/platform_frequency.tsv` likewise for
`platform_frequency`; `reports/` when the manifest says `# reports yes`. A bundle made before 1 Dec 2026, without any of
them, is accepted as before (the harmonization copy refuses it), and the ACCEPTED line says so.

## 11. Not done yet

Recorded here so that what is missing is not mistaken for what is done. Each item says where it would go.

- **Per study × ancestry GWAS units for MR-MEGA (decided 17 Nov 2026; not built).** The meta-analysis
  is to combine **four study groups** — COG P9900s (`COG_P9900`), COG AALL0232 + AALL0331
  (`COG_AALL0232_0331`), St. Jude Total XV (`SJ_TXV`) and REDIAL (`REDIAL`) — each split by ancestry
  stratum, with **MR-MEGA primary**; the planned sensitivity is now the study-cohort refit of the lead
  SNPs (section 5), env-MR-MEGA optional (`docs/ENV_MRMEGA.md`). Each unit adjusts for
  sex, age at diagnosis, log10 WBC at diagnosis, cytogenetic risk (`cyto_risk`, a categorical covariate,
  reference favorable) and its within-stratum PCs (`PC_SCALE=stratum`, the
  default). Today a unit is an ancestry stratum over all studies (`docs/ENV_MRMEGA.md`), and
  `SAMPLE_SUBSET` can restrict a whole launch to one study, but nothing builds the study × stratum
  units, their within-unit PCs, the 50-sample floor per unit, or the MR-MEGA input from them. It
  belongs with **CP-29** (env-MR-MEGA): unit = (`study_group`, stratum), STEP 1 fanned out per unit,
  STEP 2b reading one sumstats file per unit. The contract carries `study_group` and the four covariates (17 Nov 2026).
- **Tractor files on the Nextflow path (merge of the base's Tractor tools, 15 Dec 2026).** `TRACTOR_EXTRACT_TRACTS` needs PHASED genotypes, but it is fed by `PLINK_TO_VCF` from bed/bim/fam, which carries no phase: `bin/extract_tractor_tracts.py` skips every unphased record and stops with 'no variants written', so the Nextflow Tractor path cannot run until a phased VCF input (the bundle's `genotypes/chr<N>.phased.dose.vcf.gz`, as the SLURM route reads) replaces that step. GxG's local-ancestry mode is not wired either: `main.nf` passes the MSP files (`ch_local_ancestry`) where `GXG_INTERACTION` expects the Tractor dosage files, and nothing sets the `meta.tractor_prefix` that `GXG_TEST` reads.
- **The Nextflow path** (`main.nf`, `modules/local/tractor_genesis_adapter`) does not pass
  `--time_origin`, `--cox_strata` or `--sample_subset`: it runs EFS and OS from diagnosis, unstratified,
  on the full cohort, and says so in every table (`## time_origin=diagnosis`). It does run `mrd_level` as quantitative
  when it is listed in `phenotype_cols` and not in `binary_traits`.
- **Relatives on the Nextflow path (RL-4, 1 Dec 2026): built, with these limits.** As the SLURM path, the
  `UNRELATED_SET` process (`modules/local/unrelated_set`, the same `bin/unrelated_set.R`, the same rule, threshold,
  seeded tie-break and `auto` decision; params `survival_relatedness` = `auto`, `survival_kin_thresh`,
  `survival_removed_warn_share`, `survival_tie_seed`, and `unrelated_kinship` when `run_pcair = false`) chooses the
  unrelated set of each analysis, and `TRACTOR_GENESIS` passes its decision table, kept list and kinship with the GRM,
  so a survival trait is Cox on its group's set or coxme on the GRM as the table says, and every table says which and
  why. What remains: (1) the Nextflow analyses are its Tractor groups (AAC, LATINO), each with all its genotyped
  samples that have a phenotype row: the Nextflow path has no `SAMPLE_SUBSET`, landmark, study term or heterozygosity
  flags to apply; (2) its GxG tasks (every stratum, and the heterogeneity process) and its PRS validation take the
  POOLED analysis's decision (an `UNRELATED_SET` on the whole cohort): the Nextflow GxG strata come from `GRAF_ANC`, and
  no unrelated set is chosen per GxG stratum; (3) no gate: the verdict `unrelated_set` is filed in the task's
  `results/qc`, and `TRACTOR_GENESIS` waits on the decision through its channel only; (4) the standard survival route
  (`survival_analysis = true`, `SPA_COX_STEP1/2`) and the other GWAS tools do not use the sets; (5) not run here:
  Nextflow is not installed in the test environment, so the wiring is checked by `tests/nf_audit.py` (process inputs,
  emits, call arity) and the R script by the chassis suite, not by a Nextflow run.
- **Relatives in GxG and PRS validation (RL-3, 1 Dec 2026): built, with these limits.** A survival trait's GxG task
  and PRS validation keep the children of the primary survival model of their analysis, from step 1a's decision table:
  the analysis's unrelated set where that model is Cox on it (`gxg_unrelated_set`, `prs_validation_unrelated_set`),
  everyone where it is the frailty model; binary and quantitative traits are unchanged. (1) Neither has a kinship
  (frailty) model: with the frailty model primary, their Cox fits keep the relatives and treat them as independent,
  and `<prefix>.gxg.analysis.tsv` / `<prefix>.validation_analysis.tsv` say so (`relatedness=`). (2) GxG's per-stratum
  tasks take their stratum's set from step 1a (the bundle's strata) while GxG still groups samples by `GRAF_ANC`
  (the strata comparator item below): a sample whose two groupings differ is left out of that task under the unrelated
  set. (3) GxG's ancestry-heterogeneity job (all strata in one run) and every row of the PRS validation (overall and per
  ancestry group) use POOLED's set, not one re-chosen within each group. A study-cohort comparison
  (`bin/lead_snp_comparison.sh`) of two fits that handled relatives differently is written with a warning, not refused.
- **Relatives: what the per-analysis rule does not do (RL-1, 1 Dec 2026).** (1) Step 1a chooses the set among the
  analysis's people as the launch defines them (stratum, `SAMPLE_SUBSET`, heterozygosity outliers), not per trait: a
  child left out of one trait later (an event before the end-of-induction landmark, a missing covariate) can still have
  cost a relative a place in that trait's set. (2) A related pair split across two strata keeps both members (each in
  its own stratum's set), so both enter the pooled file and MR-MEGA as independent; step 1a counts such pairs
  (`## pairs_split_across_strata=`). (3) The `auto` decision is per analysis, so EFS and OS of one stratum share it,
  and two strata of one launch can differ (`relatedness.tsv`, the pooled file's per-stratum `## relatedness_<S>=`
  lines).
- **The validity floor in the lists (SP-3, 1 Dec 2026): where it does not act.** GxG's hit selection
  (`bin/run_gxg_interaction.R`, and the Nextflow `GXG_SELECT_HITS`) still takes every variant below its P threshold,
  untestable or not; `top_hits.tsv` is the top 1000 by P with the flags; the plots (QQ, Manhattan) show every tested
  variant. Tables written before 1 Dec 2026 have no `TESTABLE_JOINT` (a joint-test list is then not filtered, and says
  so) and no `SE_P_*` (pooled on the model SE, and said so).
- **Heterozygosity outliers (QC-3, 1 Dec 2026): what is not done.** The Nextflow path reads no handoff bundle and
  applies no heterozygosity flags (its QC is its own). The bundle's `qc/flags_samples.tsv` (1 Dec 2026) is counted at
  step 0 but not used by the rule: it reads `qc/heterozygosity_flags.tsv` only.
- **Step 0's sex review and the sample exclusions (2 Dec 2026): what is not done.** (1) The Nextflow path reads no
  bundle: it writes no sex review and does not apply `EXCLUDE_SAMPLES`. (2) The structure is not recomputed without the
  excluded samples: the bundle's PCs and GRM keep them, as for the heterozygosity outliers; the comparator
  (`STRUCTURE_SOURCE=compute`) still runs PC-AiR on everyone. (3) How the phenotype file codes sex is in neither contract.
  For this study it is confirmed (the owner, 4 Dec 2026): 1 = male, 2 = female, `SEX_CODES`'s built-in default (PLINK's
  coding); NA or empty is unknown, any other value (0 included) stops the launch naming the value and its sample, and a
  reversed coding only warns. The check runs with the sex review, so a bundle without `qc/sex_check.tsv` (made before
  1 Dec 2026, or `check_sex = false` upstream) has its sex column not checked at all. (4) The launcher does not run the
  bundle checker: the review reads `qc/sex_check.tsv` as shipped. (5) The list is cohort-wide: no exclusion per trait or
  per stratum.
- **PRS validation and GxG** now count from the landmark, apply `SAMPLE_SUBSET` and (GxG) the factor
  covariates and `COX_EXTRA_COVARIATES` (17 Nov 2026); neither stratifies on `COX_STRATA`, which is off by
  default. GxG's own ancestry grouping (`PRIMARY_ANCESTRIES`, the GRAF-ANC code table) is still written in
  `bin/run_gxg_interaction.R` / `bin/ancestry_config.R`, not in the settings file.
- **The study term of the survival traits: what it does not do (1 Dec 2026; section 3).** (1) Option (a), a separate GWAS
  per study, is not built: that is the per study × ancestry unit item above (CP-29). (2) GxG (`bin/run_gxg_interaction.R`)
  and PRS validation (`bin/calculate_prs_admixed.R`) fit their Cox models without the study term, as before; adding it
  there is open. (3) The Nextflow path does not pass `--study_term`: EFS and OS have no study term there, and every table
  says so (`## study_term=none ...`). (4) The launcher checks `STUDY_PERIODS`' format and warns about a study group
  without a row, but cannot know which analyses will need a merge (that depends on step 1a's unrelated set, made after
  the launch): an analysis that needs one and cannot make it stops when it runs (its chromosomes, then its combine
  job). (5) The other form is fitted for the lead SNPs only; `COX_STUDY_TERM=covariate RUN_LABEL=<label>` runs it
  genome-wide. The side-by-side table has `SAME_DIRECTION` but no "holds" rule: none was decided for it (the 18 Nov rule
  of the study-cohort table could be reused). (6) The coxme frailty arm with the study term (strata or indicators in the
  coxme null) is not run here: coxme is not installed in the test environment. (7) While adding the term, the
  likelihood-ratio refit of the joint test was found to have entered any Cox strata (`COX_STRATA`) as factor covariates
  (`survival::strata()` written inside the formula, which coxph does not take as strata); fixed, with a test. `COX_STRATA`
  is empty in this study, so its results were not affected.
- **The Nextflow path** has no categorical covariates (`FACTOR_COVARIATES`) and no settings file: it reads
  `nextflow.config` / `-params-file`. `config/gwas_settings.txt` is the SLURM path's.
- **Study-cohort sensitivity, the comparison: done** (`bin/lead_snp_comparison.sh`, STEP 2 of
  `ARM=study_cohort`; section 5). What it does not do: it compares the total-dose effect (`BETA_TOTAL`)
  only, not each ancestry background's (`BETA_<anc>`); it runs on the SLURM path only (the Nextflow path
  has no arms); and the reference (`ARM=pooled_unadjusted`) must have finished before the study-cohort
  launch, which refuses otherwise rather than wait for it.
- **The strata comparator (CP-04): not built.** The strata themselves are the bundle's: the launcher
  takes `STRATA_LIST` from `ancestry/strata.tsv`, step 0 writes `results/strata/<S>.samples.txt` from it,
  and the GWAS tasks, STEP 2, MR-MEGA and the Tractor layout read those (section 6). What is missing is the
  other half: nothing re-derives strata from GrafAnc (`ancestry/ancestry_calls.tsv`) to compare with the
  bundle's, and no arm runs on such strata (`BUNDLE_RULES`, the comparator's rule table, is refused:
  section 9). Two optional steps still group samples by a phenotype ancestry column instead of
  `strata.tsv`: GxG's per-stratum tasks (`bin/run_gxg_interaction.R`, `GRAF_ANC` through
  `PRIMARY_ANCESTRIES`) and the per-stratum PRS validation (`bin/calculate_prs_admixed.R`, the first of
  `ancestry`, `population`, `GRAF_ANC`, `global_ancestry` it finds). The Nextflow path makes its own strata
  from GRAF-ANC calls (`subworkflows/ancestry`) and does not read `strata.tsv`. Where the comparator goes
  waits on what it compares (which rule, which verdict) and whether it is also an arm.
- **`STRATA_LIST=POOLED` and the later steps**: POOLED must be listed alone; GxG and MR-MEGA are not meant
  to run on such a launch (GxG's task list would name POOLED twice) and are not refused yet.
- **Small-sample corrections, what is not done (30 Nov 2026; `docs/methods/SPA_CORRECTION.md`).** (1) The
  coxme (GRM) path, since 1 Dec 2026 the primary model only of an analysis where `SURVIVAL_RELATEDNESS=auto` found
  more than `SURVIVAL_REMOVED_WARN_SHARE` of the candidates related (section 3), and the sensitivity arm elsewhere, gets
  the saddlepoint on its frailty-model residuals but not GATE's variance-ratio adjustment, and no joint refit; the
  retrospective CGF assumes unrelated genotypes (SPAGRM, PMID 39915470, would be the related-sample version; not
  implemented). Every such table and the task's log say so. (2) The binary saddlepoint (fastSPA, with SAIGE's
  rescaling under a GRM) needs GENESIS's fitted values and is covered by unit tests and the simulations of the
  same code, not by an end-to-end GENESIS run (not installed here). (3) `P_HET` keeps its normal (chi-square)
  approximation. (4) `BETA` / `SE` are the one-step score estimates. Built 1 Dec 2026 (decision SP-4): MR-MEGA and the
  pooled file weight each stratum by `SE_P_*`, the SE consistent with its corrected p; the model SE stays in
  `SE_TOTAL` / `SE_<anc>`. The Nextflow `MR_MEGA` module hands MR-MEGA the sumstats files as they are (it does not use
  `bin/sumstats_to_mrmega.py`), so neither the p-consistent SE nor the lead list's floor reaches that route. (5) The Nextflow path does not pass `--assoc_model` or the correction switches: it runs the
  adapter's defaults (tractor, retrospective / fastSPA, refit at 1e-4), as the SLURM defaults.
- **Ancestry-specific and ancestry-stratified tests with relatives, all three trait types: designed, not built (4 Dec
  2026; `docs/DESIGN_ANCESTRY_SPECIFIC_TESTS_ACROSS_TRAITS.md`).** Two analyses from one null model per analysis: A, the
  per-background score test given local ancestry (Tractor-Mix's statistic; GENESIS's null for MRD and MRD level,
  coxme's for EFS and OS), and B, the total-dose test per ancestry stratum, then MR-MEGA. The relatives rule stays as
  decided (`auto` for MRD, EFS and OS; MRD level on the GENESIS mixed model), and so do the 1-df corrections (the normal
  p for MRD level, fastSPA for MRD, the retrospective saddlepoint for survival). Since 11 Dec 2026 binary MRD is out of
  this study (owner decision D1), so its binary part applies to a binary trait of another study. To build: `coxme_ops`, the frailty
  model's variance in the scan (today the frailty route treats the predicted frailties as known, so its one-step
  estimates are shrunk toward zero; its p-values are not affected); a relatives variance ratio for the survival
  saddlepoint (per background in A, on the total dose in B); the Cauchy combination as `P_JOINT`, if the owner agrees
  (today the joint test on a GRM null has no refit and no correction); `P_HET` with the p-consistent covariance;
  GENESIS and coxme refits at the hits, which give the effect sizes to publish; and an unrelated-set arm for MRD level.
  Null simulations come first and must meet numeric targets (observed / expected false positives within stated bands
  at 1e-4 per MAC bin and background, at 1e-5 and at 1e-6) before anything is switched on. Phases, checks and the
  owner's three questions: the note's sections 3 and 11 and its final list.
- **Untested here**: the quantitative (`mrd_level`) null needs GENESIS and the stratified Cox null
  with a GRM needs coxme; neither is installed in the test environment, so those two paths are covered
  by the unit tests of `cox_ops` and by the dry runs, not by an end-to-end adapter run. The same holds for the
  survival frailty model (`SURVIVAL_RELATEDNESS=frailty`, or `auto` above 5 %): the decision and its refusal without
  coxme are tested, its coxme fit is not (coxph on the unrelated set runs end to end in the tests).
- **MultiSuSiE fine-mapping, what is not done (15 Dec 2026; `docs/methods/MULTISUSIE.md` section 13).** (1) Binary
  traits (MRD) are refused: the paper's liability-scale conditions are not checked here. (2) The survival traits use
  our Cox adaptation (`varY` 1, population size N, residual variance fixed at 1), checked by simulation (`tests/multisusie/sim_cox.py`;
  `tests/sim/sim_multisusie_cox.sh` at cluster scale), not by the paper. (3) What is fine-mapped is the total-dose test
  (`BETA_TOTAL`), not the ancestry-specific Tractor terms. (4) SLURM: the window jobs are submitted by the plan job,
  after the launch's finalise job, which therefore does not wait for them (their trace rows appear when the run
  record is finalised again); the merge gate reads the launch's whole `qc/`, so one trait's unconverged window stops
  the merges after it. (5) Nextflow: the route has not been run by Nextflow itself (not installed in the test
  environment). Its three script blocks are run by `tests/test_multisusie.sh` and give the SLURM route's PIPs; its
  container is a placeholder, to be built from `modules/local/multisusie/environment.yml`. It fine-maps the
  Tractor-GENESIS groups (AAC, LATINO) and needs `run_tractor = true`; the standard per-ancestry GWAS tables are not
  used.
