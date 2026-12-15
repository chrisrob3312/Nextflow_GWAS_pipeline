# Synthetic clinical file for benchmarking

**SYNTHETIC - NOT CLINICAL DATA.** Every value is drawn at random by `bin/make_synthetic_clinical.R`. No
clinical file is read or needed. Do not mix these files with real phenotypes.

## What it is for

- Testing the GWAS pipeline end to end on the smoke cohort and on the pooled benchmark cohort (2,385
  simulated and real genomes), which have no clinical data.
- Counting, per GrafAnc group, the events and the effective sample size the calibration design has to work with.
- Null mode only: no variant has an effect. Relatives share a polygenic background, so a test that ignores
  relatedness should show inflation, and a test that models it should not.
- `--mode planted` (causal variants with effects by ancestry) is **not implemented**. The script refuses it
  with exit status 2.

## Event rates (set by the investigators, 9 Dec 2026)

| setting | default | owner's range |
|---|---|---|
| `--os-events` (observed deaths) | 0.10 | about 10 % |
| `--relapse` | 0.15 | owner 10 Dec (range 14-18 %); EFS about 18 % |
| `--death-in-remission` (first event) | 0.02 | |
| `--second-malignancy` (first event) | 0.01 | |
| EFS (first of the three) | about 0.19 | follows from the three above |
| `--mrd-pos` (end-of-induction MRD >= 0.01 %) | 0.26 | 25-27 % |

- The rates are **observed** shares, after censoring. A large Monte Carlo population drawn from the same model
  (`--calib-n`, 200,000) sets the hazards so the expected shares equal the targets. The cohort's own shares
  then differ from the targets by sampling error only. The tests check that they fall within 3 SE.
- Sampling error can take a cohort outside the owner's ranges. At N = 2,000 the SE of the MRD share is about
  0.01, so 25-27 % is only about ±1 SE; at N = 200 most draws fall outside it.
  - A realised relapse or MRD share outside `--relapse-range` (0.14,0.18) or `--mrd-range` (0.25,0.27) is
    **warned about** on the console and listed in params.json (`realised_outside_owner_range`). It is not refused.
  - `--mrd-exact` makes exactly round(0.26 × N) samples MRD positive (the highest liabilities), so the MRD
    share always matches.
  - For relapse, re-run with another `--seed` if every cohort must fall in the range. (Open question for the
    owner: should the generator refuse instead?)
- `--death-in-remission` and `--second-malignancy` are **first-event** shares (`EFS_TYPE`). A death in
  remission after a second malignancy counts as a second malignancy for EFS, and as a death for OS.
- Deaths come mostly after relapse. With the defaults, 2 of the 10 % are deaths in remission and the other
  8 % are deaths after a relapse.
- MRD positive raises the relapse hazard (`--mrd-hr`, default 3).

## Model

- Times are in **days from diagnosis**, the handoff contract's unit. Events start after the end of induction
  (`eoi_day`): day 29, or day 46 for `SJ_TXV` (`--eoi-days`, the same days as `EOI_PROTOCOL_DAY` in
  `config/gwas_settings.txt`). The pipeline's `TIME_ORIGIN=eoi` landmark therefore leaves nobody out.
- Diagnosis date: uniform within the study's enrolment period (`--study-periods`). It ends 2 years (`--fu-min`)
  before the data freeze (`--data-freeze`, default 2026-12-01) at the latest. With the defaults this only cuts
  REDIAL, whose diagnoses then run to about December 2024.
- Follow-up is Uniform(2, 10) years from diagnosis (`--fu-min`, `--fu-max`), cut at the data freeze. Nobody is
  followed past the freeze, so `enrolment_period` and the follow-up agree. Anyone without an event by then is
  censored.
- Relapse uses a Weibull hazard with shape 0.8 (`--relapse-shape`), so the risk is highest early.
- Death in remission and second malignancy use constant hazards.
- Death after relapse comes at the relapse time plus an exponential time.
- A second malignancy ends EFS but not relapse follow-up, so a relapse can come after it.
- MRD uses a liability-threshold model. Its liability is the polygenic part plus noise, cut at
  `qnorm(1 - 0.26)`.
- MRD level of a positive: log10(MRD %) is drawn from a normal with mean -1.0 and sd 0.8 (`--mrd-log10-mean`,
  `--mrd-log10-sd`), truncated to [-2, 2] (0.01 % to 100 %). Most positives fall between 0.01 % and 1 %, with a
  long tail. The truncation raises the realised mean log10 to about -0.86.
- Polygenic background (`--h2-poly`, default 0.2): one random effect per trait (MRD, relapse, QT).
  - Its covariance is 2 × kinship for pairs with kinship ≥ 0.0442 (`--kin-min`); everyone else is unrelated.
  - It is built family cluster by family cluster with a Cholesky factor. A block that is not positive
    definite is replaced by its nearest positive-definite matrix (`Matrix::nearPD`), and the change is logged.
  - On the log-hazard scale, 0.2 is the variance of the log frailty. It weakens the population HR of MRD
    somewhat (about 2.7 instead of 3 in the tests).
- Ancestry-group baseline relapse hazard: **off** by default. To turn it on, name groups and hazard ratios,
  for example `--group-relapse-hr "Latin American 1=1.5,Native American=1.8"`.
  - It is non-genetic. Use it to test confounding control: a model without the group or PCs should then
    show inflation.
  - The overall relapse share is still calibrated to the target.

## Covariates and why

- `sex`: 1 = male, 2 = female (the README's coding), 50/50 (`--sex-female`).
- `age_at_diagnosis` (years): 1 + Gamma(shape 2, scale 2.5), redrawn until below 18.
  - It is right-skewed with a mode of about 3.5, a median of about 5 and a mean of about 6.
  - That matches the childhood ALL peak at ages 2-5 (`--age-shape`, `--age-scale`).
  - It has no effect on any outcome.
- `study`: one of the contract's four study groups. The default shares are `COG_P9900` 0.25,
  `COG_AALL0232_0331` 0.35, `SJ_TXV` 0.10 and `REDIAL` 0.30 (`--studies`).
- `enrolment_period`: a 5-year bin (`--period-breaks`) of the diagnosis date above. The periods come from
  `--study-periods`, default `config/study_periods.tsv` (months honoured: AALL0232/0331 stops in January 2011).
- Covariates written only in the handoff copy, as filler for the contract: `wbc_dx_log10` ~ N(1.0, 0.6) and
  `cyto_risk` (favorable 35 %, neutral 45 %, unfavorable 20 %). Neither has any effect on an outcome.

## Columns

`<out>.phenotypes.tsv`

- `FID`, `IID`: from `--samples`. FID is the .fam/.psam FID where there is one, else the IID.
- `OS_TIME`, `OS_EVENT`: death from any cause.
- `EFS_TIME`, `EFS_EVENT`: the first of relapse, death in remission or second malignancy.
- `EFS_TYPE`: `relapse`, `death_in_remission`, `second_malignancy`, or `none` (censored).
- `RELAPSE_TIME`, `RELAPSE_EVENT`: relapse. Someone who dies in remission is censored at the death
  (cause-specific).
- `MRD_PCT`: end-of-induction MRD in %.
  - For a negative it is a **placeholder** drawn below the 0.01 % detection limit (log10 uniform on
    [-4, -2)). It is not a measurement.
  - Use `MRD_BELOW_LOD`, never `MRD_PCT < 0.01`, as a quantity.
- `MRD_BELOW_LOD`: 1 when MRD is negative (below 0.01 %), else 0.
- `MRD_POS`: 1 when MRD ≥ 0.01 %. It always equals 1 − `MRD_BELOW_LOD`.
- `QT`: a quantitative trait, standard normal overall (polygenic part plus noise).

`<out>.covariates.tsv`: `IID sex age_at_diagnosis study enrolment_period GRAFANC_GROUP`. `GRAFANC_GROUP` is
`NA` for a sample the group file lacks; such samples are counted and named on the console.

`<out>.handoff_phenotypes.tsv` and `<out>.handoff_covariates.txt`: the same draws in the layout of
`docs/HANDOFF_CONTRACT.md`.

- Columns: `FID IID sample_id mrd mrd_level eoi_day efs_time efs_event os_time os_event protocol study_group
  sex age_at_diagnosis wbc_dx_log10 cyto_risk`.
- `mrd_level` is 1 (< 0.01 %), 2 (0.01-0.099 %), 3 (0.1-0.99 %) or 4 (≥ 1 %).
- Copy these into a bundle's `phenotypes/` folder as `phenotypes.tsv` and `covariates.txt` to run the
  launcher unchanged.

`<out>.counts_by_group.tsv`: one row per GrafAnc group, plus `NA (no group)` when there are such samples,
plus `OVERALL`.

- `N`.
- Related pairs at kinship ≥ 0.0442 and ≥ 0.177 (both members in the group).
- `N_EFF` and `N_EFF_RATIO`.
- OS, EFS and relapse events, and EFS by type.
- `MRD_POS`, and the 10th, 50th and 90th percentiles of the positives' MRD %.
- `MIN_EVENTS`: the smallest of the OS events, EFS events, relapse events, MRD positives and MRD negatives.
- `GRADEABLE`: 1 when `MIN_EVENTS` ≥ `--min-events-grade` (20).
- `EXP_FP_1e-04`, `EXP_FP_1e-05`, `EXP_FP_1e-06`: the expected false positives, `--n-tests` × alpha
  (default 1,000,000 tests).
- The first two lines are `#` comments: the SYNTHETIC banner, the seed and the commit. Read the table with
  `fread(f, skip = "GRAFANC_GROUP")`.
- `--suppress-small` blanks every count from 1 to 20 (`--small-max`), and the N_eff or quantiles that go with
  it. Use it before showing the table next to real-data summaries.

`<out>.params.json`: every setting, the seed, the commit (with `+dirty` when the checkout has changes), the
input paths with their md5, the calibrated hazards, the target, calibration and realised shares, and the notes
(non-finite kinships, samples without a group, nearPD fixes). `<out>.README.txt` gives the banner, the seed
and the commit in plain text.

## N_eff

- `N_eff = N² / Σ_ij R_ij`, where R is 1 on the diagonal (2 φ_ii, φ_ii = 0.5) and 2 × kinship off it.
  - Every pair in the kinship table counts, twice (ij and ji). A negative kinship is floored at 0.
  - Unrelated samples give `N_eff = N`.
- This is the same formula and flooring as LAI-sims-accuracy `scripts/cohort-power-summary.py` (line 19, and
  `n_eff()` at line 121), which reports the benchmark cohort's N_eff. This repo had no N_eff formula of its own.
- N_eff is not additive. OVERALL counts pairs across groups as well, so the group N_effs do not sum to it.

## Inputs

- `--samples`: a `.fam` (IID = column 2), a `.psam`, a table with an `IID`, `sample` or `sample_id` column, or
  a header-less list with `--samples-no-header`.
- `--groups`: any of four formats, recognised from the header.
  - `cohort_strata_major.tsv` (`sample`, `graf_anc`). Recommended, because it carries the small-group
    collapse.
  - GrafAnc output such as `grafanc_cohort.txt` (`Sample`, `SNPs`, `AncGroupID`). It is read with the rule of
    LAI-sims-accuracy `scripts/grafanc-to-strata.py --major`, without its `--min-n` collapse:
    - 107, 601, 602, 603 and 800 keep their subgroup label;
    - other codes take their continental group;
    - fewer than 50,000 SNPs gives the continental group;
    - fewer than 10,000 gives NA.
  - The handoff's `strata.tsv` (`sample_id`, `stratum`).
  - The handoff's `ancestry_calls.tsv` (`sample_id`, `MajorGroup`).
- `--kinship`: a plink2 `--make-king-table` or KING `.kin0`, read by column name (`IID1`/`ID1`,
  `IID2`/`ID2`, `KINSHIP`).
  - A KINSHIP that is not a finite number (for example the `-inf` rows of the pilot's `king.kin0`) is
    reported on the console, in params.json and in the README, then taken as unrelated.
  - A pair listed twice keeps its largest kinship.
  - Rows naming samples outside `--samples` are counted and ignored.
- `--seed` is required. The same seed and inputs give byte-identical tables.
- The script refuses, with a non-zero exit and a message, on:
  - duplicate IDs in `--samples` or `--groups`;
  - a group file of unknown format;
  - missing columns;
  - a rate outside (0, 1);
  - an OS target below the deaths in remission;
  - a group named in `--group-relapse-hr` that is not in the cohort;
  - a data freeze that leaves a study no diagnosis window;
  - an output path that is a directory.
- All or nothing: the folder ends with either the complete new set of seven files or exactly what it held
  before.
  - Every file is written into a staging folder `<out>.partial.<pid>/` first, then moved into place.
  - An earlier output of the same name is set aside first. If any move fails, the new files are removed and
    the earlier ones put back.
  - A job killed outright (a Slurm time limit, SIGKILL) can leave `<out>.partial.<pid>/` behind. Delete it;
    it is never read.

## How to run

Smoke cohort (the toy data's two study groups, with the smoke enrolment periods):

```bash
Rscript bin/make_synthetic_clinical.R \
    --samples <smoke>/toy.samples.txt --samples-no-header \
    --groups <smoke>/ancestry/strata.tsv \
    --studies REDIAL=0.5,COG=0.5 --study-periods config/study_periods.smoke.tsv \
    --seed 20261209 --out results/synthetic/smoke
```

Benchmark cohort (2,385 genomes; groups from LAI-sims-accuracy, kinship from its cohort KING run), as a batch
job from the repo root:

```bash
sbatch --partition=<partition> --account=<account> --mail-user=<you@site> \
    --output=logs/synthetic_%j.out --error=logs/synthetic_%j.err \
    slurm/make_synthetic_clinical.sbatch \
    --samples <cohort>/cohort.fam \
    --groups <LAI-sims-accuracy>/results/cohort_strata_major.tsv \
    --kinship <cohort>/king.kin0 \
    --seed 20261209 --out results/synthetic/benchmark
```

- Add `--suppress-small` for any table shown alongside real data.
- Add `--group-relapse-hr "..."` for a confounding test.
- The tests are `Rscript tests/test_synthetic_clinical.R .`, which `tests/test_chassis.sh` also runs. They
  use a toy cohort of 2,000 IDs in 3 groups, with families, one `-inf` kinship row and one block that is not
  positive definite.
  - A second toy cohort of 3,000 sib pairs and 1,000 cousin trios checks the polygenic covariance: the QT
    correlation of relatives is h2 × 2 × kinship.
  - Moves that fail part-way are simulated to check the all-or-nothing write.
  - They need data.table, optparse, survival and Matrix (all in the gwas-r env). jsonlite is optional: without
    it the params.json checks print `skip`.
