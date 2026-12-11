# The 2 x 2 comparison: harmonization {naive, ours} x engine {common practice, ours}

Added 10 Dec 2026. The question: on the ~6,000 REDIAL samples, how much of what our pipeline finds comes from the
ancestry-aware harmonization, and how much from the association engine? Four result sets answer it.

| | engine: common practice | engine: ours |
|---|---|---|
| **harmonization: naive** (merge chips first, QC the merged set, impute once) | `naive:common` | `naive:ours` |
| **harmonization: ours** (the handoff bundle) | `ours:common` | `ours:ours` (the main analysis) |

Same harmonization, different engine: what the engine changes. Same engine, different harmonization: what the
harmonization changes.

## The common-practice engine (this repository)

What a typical multi-ancestry GWAS does, in each GrafAnc stratum.

1. **Samples.** The stratum's genotyped samples that have every column the model needs.
2. **Pruned SNPs.** Common SNPs (MAF >= 0.01, A/C/G/T only), pruned with `plink2 --indep-pairwise 50 5 0.2`.
3. **Relatives.**
   - Time-to-event traits: one of each pair with KING > 0.0884 is removed (`plink2 --king-cutoff`), because SPACox
     assumes unrelated people.
   - Binary traits: everyone is kept, and SAIGE's GRM models the relatives.
4. **Covariates.** `CP_N_PCS` (default 5) PCs computed within the stratum from the pruned SNPs, plus `CP_COVARIATES`
   (default sex and age at diagnosis; numeric columns), plus `CP_FACTOR_COVARIATES` (categorical columns as 0/1
   indicators against a reference level, our `FACTOR_COVARIATES` syntax, e.g. `cyto_risk:favorable`; default none).
   Time-to-event traits can also stratify the Cox null model on a column with `CP_COX_STRATA` (e.g. `study_group`,
   as our `COX_STUDY_TERM=strata`; default none). SAIGE has no strata, so for binary and quantitative traits a study
   term goes in as a factor.
5. **Tests.**
   - Binary and quantitative traits (MRD level; this study has no binary trait since 11 Dec 2026, owner decision D1,
     when binary MRD left its GWAS): SAIGE.
     - Step 1: the null GLMM, with the GRM from the pruned SNPs and LOCO; quantitative traits with
       `--invNormalize=TRUE` (SAIGE's recommendation for quantitative traits).
     - Step 2: SPA tests per chromosome, with Firth for binary traits, `--minMAC 20`.
   - Time-to-event traits (EFS, OS, relapse): SPACox per chromosome. Time can start at diagnosis or at the end of
     induction, as in our engine (`TIME_ORIGIN` / `EOI_COL`).
6. **Saving.** The tools' raw output is saved first, in `<stratum>/raw/`. It is then turned into a table with our
   engine's standard columns, `<stratum>.sumstats.gz` (`docs/SUMSTATS_SCHEMA.md`).
7. **Meta-analysis.** Per trait, a fixed-effect inverse-variance meta-analysis across the strata:
   `meta_analyze_strata.R --method fixed --se_source model`. This is METAL's STDERR weighting: each stratum weighted by
   1 / SE^2 of its model SE, pooled beta = sum(w b) / sum(w), SE = sqrt(1 / sum(w)), with Cochran's Q and I^2. One
   difference from METAL: a variant that only one stratum tests gets no pooled estimate (NA), where METAL would report
   that stratum's estimate. Both engines are pooled by the same script, so the comparison is not affected. The result
   is `POOLED.ivw_descriptive.sumstats.gz`.

| piece | file |
|---|---|
| one stratum x one trait | `bin/common_practice_gwas.sh` (helpers: `bin/common_practice.R` prepare / add_pcs / convert, `bin/run_spacox.R`) |
| SLURM | `slurm/submit_common_practice.sh <stratum> <trait> <model>`, then `... meta <trait> [strata]` |
| Nextflow | `modules/local/common_practice/main.nf` (`COMMON_PRACTICE_GWAS`, `COMMON_PRACTICE_META`), with `--gwas_tool common_practice` |
| settings | `CP_GENO`, `CP_DOSAGE_VCF`, `CP_COVARIATES`, `CP_FACTOR_COVARIATES`, `CP_COX_STRATA`, `CP_N_PCS`, `CP_MIN_MAC`, `CP_KING_CUTOFF`, `CP_CHROMS`, `CP_META_SE` (`bin/run_record.sh`); Nextflow `params.cp_*` |
| comparison | `bin/compare_2x2.R` |
| tests | `tests/test_common_practice.sh` (in `tests/test_chassis.sh`), fakes in `tests/fakes_saige/` |

### Tools

- plink2.
- For binary and quantitative traits, SAIGE: `step1_fitNULLGLMM.R` and `step2_SPAtests.R`, either on PATH or set with
  `SAIGE_STEP1` / `SAIGE_STEP2` (for example, wrappers that run the `wzhou88/saige:1.3.0` image).
- For time-to-event traits, the R package SPACox. In Nextflow these tasks run in `params.cp_spacox_container` (the
  SAIGE image has no SPACox); a survival trait is refused while it is empty. The Nextflow route passes
  `params.time_origin` / `params.eoi_col` (the SLURM route's `TIME_ORIGIN` / `EOI_COL`) and `params.cp_cox_strata`, and
  no strata file: each task gets one ancestry's genotypes from the per-ancestry split upstream.

A missing tool stops the run before anything is computed, with a message that names the tool. Neither SAIGE nor SPACox
is in `envs/` yet; that is a decision for the owner (below).

### Columns

The output has the same columns as our engine's `--assoc_model standard` tables: `STRATUM CHR POS ID REF ALT N
MAC_STRATUM EAF BETA_TOTAL SE_TOTAL P_TOTAL P_TOTAL_NORMAL EV_CARRIER_TOTAL TESTABLE_TOTAL SE_P_TOTAL`.

- **Orientation.** Effects are per ALT allele of the `ID`. A tool row whose alleles are in the other order is flipped.
  A row whose alleles match neither order is dropped and counted in `## allele_mismatch=`.
- **P_TOTAL** is the tool's saddlepoint p.
- **P_TOTAL_NORMAL** is its normal-approximation p.
- **N, MAC_STRATUM, EAF and EV_CARRIER_TOTAL** come from plink2's genotype counts of the analysed samples, read from
  the genotypes the test read: the hard calls, or with `CP_DOSAGE_VCF` the same dosage VCFs (hard calls from the
  dosages), so the VCF's variant set need not match `CP_GENO`.
- **Dosage VCFs** (`CP_DOSAGE_VCF`): samples are matched on IID (plink2 imports a VCF without FIDs); every variant gets
  an ID in the `.bim`'s style (`chr22:pos:ref:alt`), so rsIDs or `.` in the VCF do not matter; a SAIGE row whose
  MarkerID is not such an ID is matched by CHR, POS and its two alleles. SAIGE's `--chrom` is the contig name the VCF
  itself uses (`22` or `chr22`). The VCFs need a `.csi` or `.tbi` index.
- **TESTABLE_TOTAL** uses our validity floor (`VALID_MAC_MIN`, `VALID_EVENTS_MIN`).
- **BETA and SE for SPACox.** SPACox reports only a score statistic. BETA is the one-step score estimate, `Stat / Var`,
  and SE is `1 / sqrt(Var)`. This is the same estimate our engine's score tests report. SPACox may code a variant on
  its minor allele, so the sign is turned to the counted allele by comparing SPACox's `MAF` with the counted allele's
  frequency on the same samples; only at a frequency of exactly 0.5 does the wrapper's own score on the counted dose
  decide.

## The comparison (`bin/compare_2x2.R`)

    Rscript bin/compare_2x2.R \
        --sets naive:common=A/gwas_common_practice,naive:ours=B/results/gwas,ours:common=C/gwas_common_practice,ours:ours=D/results/gwas \
        --out_prefix results/compare_2x2/redial

Each set is a directory laid out as `<trait>/<stratum>.sumstats.gz`, plus `<trait>/POOLED.ivw_descriptive.sumstats.gz`
(called "META" in the outputs).

**Per trait and per stratum (and META), it reports:**
- lambda (genomic control)
- the number of loci at 5e-8 and at 1e-6. Loci are found by distance clumping: take the smallest P, then drop
  everything else within 500 kb.
- the strongest variant

**For each of the six pairs of sets, it reports:**
- what differs between them: harmonization, engine or both
- the variants they share (matched on chromosome, position and both alleles; flipped when written the other way)
- lead-locus overlap, Jaccard index and the loci only one set has
- the effect-size slope (OLS of B on A) and correlation, at all shared variants and at those with P < 1e-6 in either
- the share of variants where both sets give the effect the same direction

**Outputs:**
- `.per_set.tsv`, `.loci.tsv` and `.pairs.tsv`
- a report (`.md`) with plain-language headers
- one PNG per trait x stratum, with the four Manhattan plots above the four QQ plots

The compared test is `P_TOTAL` / `BETA_TOTAL`, the total-dose test both engines run; change it with `--p_col` /
`--beta_col`. A stratum one set lacks appears as "no table" rather than being dropped. A stratum named with `--strata`
that a set lacks is refused.

## The naive harmonization arm: what exists, what is missing

This section was checked read-only against `nextflow_genotype_imputation_and_harmonization` on 10 Dec 2026, in
`genotyping_pipeline/benchmarking/alternative_approaches/`.

### Arm A (`approach_a_{topmed,michigan_1kg}.sh`) is the merge-first route

| Arm | merge | pre-imputation QC | filter |
|---|---|---|---|
| A | before | stringent | server R2 |
| B | before | light | server R2 |
| C | after | thorough | server R2 |
| D | after | light | server R2 |
| E | after | light | MagicalRsq |
| F | after, two passes | light | MagicalRsq |

Arm A runs these steps:

1. **Merge the chips first.** Only variants present on every chip are kept (CHROM:POS:REF:ALT), the samples are
   pooled, and the Rayner check runs.
2. **Stringent QC on the merged multi-ancestry set**, in this order:
   - geno 0.02
   - mind 0.02
   - MAF 0.01
   - HWE 1e-6 (mid-p)
   - heterozygosity within ±3 SD
   - KING > 0.125: one of each related pair removed (greedy)
3. **One imputation job** (TOPMed, or Michigan with the 1000G panel), filtered at server R2 >= 0.3.
4. **Post-imputation QC.** This step is the same for arms A–F:
   - hard calls at 0.1
   - geno 0.05 and mind 0.05
   - heterozygosity within ±3 SD
   - duplicates and MZ twins only (kinship 0.354)
   - a GWAS track at MAF >= 0.01

This is the naive harmonization of the owner's design.

### What arm A lacks for the 2 x 2 (the spec for that repository)

1. **A real-cohort run.** The benchmark runner runs arms on simulated cohorts. Arm A needs a mode that takes the real
   REDIAL chip sets and writes a GWAS input instead of benchmark scores.
2. **A handoff bundle for the arm's output**, in the layout of `docs/HANDOFF_CONTRACT.md`:
   - `genotypes/cohort.hardcall.{maf01,nomaf}` PLINK sets
   - GrafAnc calls on the arm's own genotypes, and `ancestry/strata.tsv` in the same stratum scheme as ours, so that
     strata are compared like for like
   - PCs
   - `phenotypes/phenotypes.tsv`, the same file as ours

   Without a bundle, our engine cannot run on the naive data (`naive:ours`). The common-practice engine needs only the
   PLINK set, the phenotypes and the strata file (`CP_GENO`, `PHENO_IN`, `STRATA_FILE`).
3. **A post-imputation R2 filter of 0.8 as well as 0.3.** Practice varies between the two. A setting such as
   `NAIVE_POSTIMP_R2=0.3|0.8`, applied to the merged imputation, would allow both.
4. **Post-imputation HWE**, which common practice applies (for example 1e-6, in controls or within each GrafAnc
   group). Arm A has none after imputation.
5. **Relatedness to second degree after imputation** (KING 0.0884), as common practice does. Arm A removes only
   duplicates and MZ twins at that stage. Note that the common-practice engine here removes relatives itself for SPACox,
   and SAIGE models them.
6. **Haplotype dosages and LAI** for `naive:ours` with the Tractor model. Without them, `naive:ours` must run our
   engine with `ASSOC_MODEL=standard`. That is still a fair engine contrast, because `P_TOTAL` is what is compared.
7. **A record** of which chips, how many variants were intersected, and the R2 and QC settings, in the bundle's
   `reports/`, so that the comparison can quote them.

## Decisions for the owner

1. **Covariates.** The common-practice engine uses sex, age at diagnosis and PCs, as the design says. Our engine's
   model is larger: the handoff contract fixes the covariates as `sex`, `age_at_diagnosis`, `wbc_dx_log10` and
   `cyto_risk` (categorical, coded against `favorable`), plus the bundle's PCs; survival traits add
   `COX_STUDY_TERM=strata` (the Cox model stratified on `study_group`) and `COX_EXTRA_COVARIATES` (`mrd_level`).
   - For "what practice would publish", keep sex and age (the default).
   - For the closest engine contrast: `CP_COVARIATES=sex,age_at_diagnosis,wbc_dx_log10` and
     `CP_FACTOR_COVARIATES=cyto_risk:favorable`; for survival traits also `CP_COX_STRATA=study_group` and `mrd_level` in
     `CP_COVARIATES`; for binary and quantitative traits a study term only as a factor
     (`CP_FACTOR_COVARIATES=cyto_risk:favorable,study_group:@largest`), since SAIGE has no strata.
   - Differences that remain even then: the common-practice route computes its PCs within each stratum (plink2 on
     pruned SNPs; our engine uses the bundle's PC-AiR PCs), and it handles relatives its own way (SAIGE's GRM; KING
     removal before SPACox).
   - Which one goes in the paper?
2. **Hard calls or dosages.** The default tests hard calls (`CP_GENO`), as our engine's total-dose test does on the
   bundle. `CP_DOSAGE_VCF` lets SAIGE / SPACox read imputed dosages instead, which is common practice.
3. **Meta-analysis SE.**
   - `model` (default): METAL STDERR.
   - `p`: the SE derived from the saddlepoint p, which our engine's pooling prefers.

   `model` is what practice does, but at rare variants it lets the pooled P drift from the strata's saddlepoint Ps.
4. **minMAC 20 and KING 0.0884** for SPACox. These defaults match our validity floor and second-degree cut.
5. **Where SAIGE and SPACox run.** They are not in `envs/`. Choose between the `wzhou88/saige` container (SAIGE) and an
   R environment with SPACox installed from GitHub.
6. **The naive arm's R2 cut** (0.3 or 0.8), and whether it gets post-imputation HWE and second-degree relatedness.
   This is the spec above.
7. **The compared test for our engine.** The default is `P_TOTAL` / `BETA_TOTAL`, the one test both engines share.
   Our Tractor `P_JOINT` has no counterpart in the common-practice engine, so it can be shown as an extra column but
   not as a pair.
