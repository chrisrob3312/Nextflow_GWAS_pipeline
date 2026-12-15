# Simulations of the time-to-event Tractor model

What the grid in `tests/sim/sim_tte_grid.R` tests, how the data are made, and how to read what comes
back. Written 10 Dec 2026. The statistics are the pipeline's own (`bin/tractor_model.R`); this note does
not change any of them. `docs/methods/SPA_CORRECTION.md` describes those statistics.

## 1. Why these simulations

The pipeline adapts Tractor (one effect per local-ancestry background) to Cox models for EFS and OS, and
uses it for MRD as a quantitative trait. An earlier audit, with a 2-way AFR/EUR cohort and 15-60 % events,
found:

- the one-step estimate `BETA_<anc> = V^-1 U` was 7-36 % larger than the truth, and its 95 % interval
  covered the truth only 44-93 % of the time; an exact `coxph` refit was unbiased;
- the `P_JOINT` score test was inflated (2.4 times too many hits at 0.01, 6.7 times at 0.001), while
  `P_JOINT_ACAT` and the SPA p-values were calibrated.

Not yet looked at: 3-way admixture with real (planted) effects, event fractions below 15 %, whether
hazards are proportional on each ancestry background, how Tractor compares with the usual
ancestry-stratified GWAS, and power curves. That is what families A to F do.

## 2. How the data are made (the data-generating model)

One causal SNP per replicate; everything else is the non-genetic part of the model.

- **Cohorts.** Global ancestry per person from a Dirichlet distribution, in the order EUR, AFR, AMR:
  - LAT3 (Latino-like): AMR 4.5, EUR 4.5, AFR 1 (means 0.45 / 0.45 / 0.10), as `tests/sim/sim_tractor.R`;
  - CAR3 (Caribbean-like): AMR 1, EUR 4.5, AFR 4.5;
  - AFAM2 (African American-like, 2-way reference): AFR 8, EUR 2.
  Each haplotype's local ancestry is drawn from its person's global proportions (as `sim_tractor.R`). EUR
  is the reference background, as in the pipeline, so the local-ancestry columns are `LA_AFR` and `LA_AMR`.
- **Allele frequencies.** The ALT frequency differs by background ("MAF scenario"). The *focal* background
  is AMR in LAT3 and AFR in CAR3 / AFAM2.

  | scenario | focal | EUR | third background |
  |---|---|---|---|
  | S1 | 0.20 | 0.05 | 0.10 |
  | S2 | 0.10 | 0.01 | 0.05 |
  | S3 | 0.10 | 0.10 | 0.10 |
  | S4 | 0.05 | 0.20 | 0.10 |

  (The third-background values are our choice; the request named focal and EUR only.)
- **Survival (EFS / OS).** Weibull baseline hazard, shape 1.2. Log hazard = 1.0 × global AMR proportion +
  0.3 × x2 (x2 ~ N(0, 1); the same non-genetic effects as `sim_tractor.R`) + Σ_a β_a × Dose_a. Uniform
  censoring, its range tuned by `censor_for_rate()` so the share of people with an event is the target
  (5-60 %). Times are then put on a whole-day scale (median follow-up 1000 days, rounded up), so tied
  event times occur as in real data and the Breslow handling of ties, which the pipeline uses, is used.
- **Effects.** *Focal-only* (β on the focal background, 0 elsewhere), *equal* (the same β on every
  background) or *opposite* (focal +log 1.5, EUR −log 1.5).
- **MRD.** y = the same non-genetic part + Σ_a β_a Dose_a + e, e ~ N(0, 1), with β scaled so the SNP
  explains a set share h² of the variance of y in that sample (per-SNP h² 0.002-0.02). MRD is reported in
  four log levels with fixed clinical cut points (< 0.01 %, 0.01-0.099 %, 0.1-0.99 %, ≥ 1 %), and most
  patients sit in the lowest. So each replicate is also analysed after cutting y into 4 ordered levels at
  the quantiles that give the cohort's level shares, scored 0-3 and tested as a linear trend (the pipeline
  tests `mrd_level` 1-4 as a linear trend: the same test). The shares are one named constant,
  `MRD_LEVEL_PROPS` in `sim_tte_grid.R`, now **0.74 / 0.115 / 0.115 / 0.03, a placeholder to confirm from
  the cohort**: 0.74 below 0.01 % is the owner's 25-27 % MRD-positive figure (`make_synthetic_clinical.R
  --mrd-pos 0.26`); the split of the positives is that generator's log10(MRD %) distribution. Equal-sized
  levels (quartiles) would carry the most information and flatter the 4-level power; this split carries
  about as little as the real one.
- **The null model** adjusts for the non-EUR global proportions and x2, as the pipeline would.

## 3. What is computed in each replicate

All from the pipeline's code unless marked "exact".

| label | what it is |
|---|---|
| `P_TOTAL` (SPA) | the standard total-dose Cox score test with the pipeline's retrospective saddlepoint (`total_dose_test`, `spa_p1`) |
| total, exact Wald | `coxph(Surv ~ covariates + total dose)` |
| `P_<anc>` (SPA), `BETA_<anc>`, `SE_<anc>` | the pipeline's Tractor test (`test_variant_tractor`): one-step BETA = V^-1 U, model SE, SPA p |
| `SE_P_<anc>` | the SE that agrees with the SPA p (`se_from_p`), which the pipeline's meta-analyses use |
| `P_JOINT`, `P_JOINT_SCORE`, `P_JOINT_ACAT`, `Q_HET` | as the pipeline reports them (the score test, replaced by the likelihood-ratio refit below 1e-4) |
| exact refit | `coxph(Surv ~ covariates + LA_AFR + LA_AMR + Dose_<each background>)`: BETA, SE, 95 % CI, the joint likelihood-ratio test of all dose terms, a Wald heterogeneity Q |
| Firth refit (family A) | the same model, Firth-penalized, with the pipeline's own `cox_fit_firth()` (the fit its joint refit switches to when a background has fewer than 10 carrier events): BETA and a Wald SE from the information at the Firth estimate, as coxphf reports it. Its estimate exists where the ML one does not (no event among a sparse background's carriers). coxphf itself recommends profile-likelihood intervals; the Wald interval is used here so the three estimators are compared the same way |
| layered rule | a *candidate* rule, not what the pipeline does today: screen with min(`P_TOTAL`, `P_JOINT_ACAT`) below 1e-4, 1e-5 or 5e-6 (whichever of the two ran), then take the exact refit's p: the joint LRT for the joint test, the focal background's exact Wald p for that ancestry. **Its type I error has not been simulated** (see family B) |
| PH check | `survival::cox.zph` on the exact refit, per dose term and global. **Families A and C only**: D and E have no PH check (run time) |

For MRD the exact refit is `lm`, the joint test an F-test, and there is no SPA (the pipeline uses none for a
quantitative trait).

Dose terms enter the Tractor test and the exact refit only when that background's minor allele count is at
least 10 (the pipeline's `--mac_min`).

## 4. The six families

| family | question | grid | replicates |
|---|---|---|---|
| **A** bias and coverage | Is the one-step BETA biased, does its CI cover the truth, and is the exact refit better, per background and at low events? | LAT3, CAR3, AFAM2 × n 1000, 3000 × events 60, 30, 18, 10, 5 % × focal-only HR 1.2 / 1.5 / 2.0, equal HR 1.5, opposite; MAF S1 | 300 |
| **B** null calibration at low events | Are the p-values right when there is no effect, at 18, 10 and 5 % events? | the existing `sim_tractor.R` (survival): n 1000, 3000 × events 18, 10, 5 % × base MAF 1 %, 5 %; 6 shards per cell (different seeds) of 60 000 (n 1000) or 40 000 (n 3000) variants (whole blocks of 4000), about 15-40 min each on one core; 250 unscreened refits per shard | – |
| **C** proportional hazards | Does `cox.zph` keep its 5 % error when hazards are proportional, does it detect an HR that changes over time, and what do the exact BETA and the screen do then? | LAT3, n 3000 × events 30, 18, 10 % × AMR effect (i) HR 1.5 throughout, (ii) HR 2.0 before t* then 1.0, (iii) 1.0 then 2.0 | 300 |
| **D** Tractor vs stratified GWAS | One cohort of admixed LAT3 (1500) + homogeneous AFR, EUR and AMR (300 each): which analysis finds the SNP? | AMR-only HR 1.5, 2.0; equal HR 1.5 × events 18, 10 % | 300 |
| **E** survival power | Power curves | LAT3 **and** CAR3 × n 500, 1000, 2000, 4000 × events 5, 10, 18, 30 % × HR 1.2, 1.5, 2, 3 × MAF S1-S4 × focal-only, equal | 200 |
| **F** MRD power | Power for the quantitative MRD | LAT3 × n 500, 1000, 2000 × h² 0.002, 0.005, 0.01, 0.02 × MAF S1-S4 × focal-only, equal | 200 |

Details worth knowing:

- **C, t\*.** The time where the HR changes is the median observed event time of the same cohort
  simulated without the genetic effect, at the same event fraction, so about half the events fall on each
  side. The piecewise hazard is simulated by inverting its cumulative hazard.
- **D, the methods.** *Stratified*: each of the four groups alone, the standard total-dose Cox model (with
  the global proportions and x2 in the admixed group, x2 alone in a homogeneous one), `P_TOTAL` with SPA,
  then a fixed-effect inverse-variance meta-analysis of the groups' exact `coxph` BETA / SE (also of the
  one-step BETA with `SE_P`, as the pipeline's pooled file does). *Tractor, admixed only*: the Tractor test
  in the admixed group. *Tractor, pooled*: everyone, with indicators for the three homogeneous groups in
  the null (a homogeneous person's local ancestry is all their group). *Standard pooled*: the total-dose
  test from the same pooled null.
- **B** is the earlier null simulation run as it is: an exponential baseline, no rounding of times, and
  variants in blocks of 4000 (so the variant count is rounded up to whole blocks: the quick cell runs
  8000, the smoke cell 4000). `sim_tractor.R` tests a dose term down to MAC 5, below the pipeline's 10, so
  the validity floor can be read off by MAC. The summary's 1-df rows (`P_TOTAL`, `P_<anc>`) keep only the
  tests at MAC ≥ 10, the ones the pipeline would run (at base MAF 5 % about 7 % of the 1-df tests are
  below it, and they are better calibrated than the rest, so pooling them would hide part of the
  mis-calibration); extra rows show MAC ≥ 20, the TESTABLE floor. The `P_JOINT` rows **use
  `sim_tractor.R`'s MAC-5 gate**: it does not keep each dose term's MAC, so they cannot be re-gated
  (column `mac_gate`).
- **The layered rule has no null simulation.** B refits only the variants its score test screens, plus
  250 unscreened ones per shard (1500 per cell), which cannot resolve 1e-4. The only null evidence for
  the layered rule is B's unscreened ML / Firth refit rows, at 0.01. At low events a plain ML refit on a
  sparse background is exactly where the pipeline switches to Firth.
- **E, the analytic curve.** Hsieh-Lavori (Schoenfeld for an adjusted model): NCP = D × var(G)(1 − R²) ×
  (log HR)², D the mean number of events, var(G)(1 − R²) the variance of the total dose left after
  regressing it on the covariates the Cox model adjusts for (global ancestry, x2), averaged over
  replicates. With 2p(1 − p) in its place the curve would overstate power whenever the frequency differs
  by background (S1, S2, S4), because global ancestry then explains part of the dose. It is drawn
  (dashed) only for the equal-effect cells, where the total dose's HR is the HR; for a focal-only effect
  the total dose carries a diluted effect and the formula does not apply. The summary's sanity line
  (simulated minus analytic) is given for all equal-effect cells and for S3 alone (equal frequencies,
  the cleanest check), twice: for the exact Wald test of the total dose (a normal-theory test, which is
  what the formula describes: the like-for-like check) and for the pipeline's SPA test.

  What to expect (checked on 11 Dec 2026 with four equal-effect cells at 100 replicates each: LAT3,
  HR 1.5, n 2000 and 4000, 18 and 30 % events, S1 and S3):
  - **The curve is conservative at HR 1.5.** The formula takes the dose's variance at HR 1 (a
    local-alternative approximation). At the true HR each risk set weights carriers by the HR, so for a
    10-20 % allele the information is larger: the Wald SE was 10-13 % smaller than the formula's (and
    matched the spread of the estimates), and the Wald power at 5e-8 was 0.1-0.2 above the curve. The gap
    shrinks as the HR goes to 1, so the curve is closest at HR 1.2. Read the dashed curve as a lower bound
    at large HRs, not as a check that failed.
  - **The SPA costs some power for a real effect.** The pipeline's retrospective SPA measures the score
    against its permutation variance (alleles shuffled within each background, residuals fixed). Under
    the null that variance equals the model's, and the SPA tracks a 200 000-draw permutation of the same
    data well (upper and lower tails within 0.6-1.25 of the permutation p at 1e-4, about 20 hits, and
    within 0.8-1.05 at 1e-3). Under a real effect the carriers' residuals are larger, so the permutation
    variance grows (8-15 % above the model's at HR 1.5 in that check) and the SPA z is smaller than the
    model-based z (about 0.3 lower near z = 5): in the four cells the SPA power at 5e-8 was 0.03-0.12
    below the Wald power. This is the price of the SPA's calibration for rare variants, not an error in
    the simulation; whether to accept it is a decision on the pipeline's statistics, which this note
    does not change.

## 5. How to run it on mab

From the repo checkout (`$GWAS`), on the login node:

```bash
bash slurm/submit_tte_sims.sh --quick      # about 25 cells, a tenth of the replicates: a check, under ~30 min
bash slurm/submit_tte_sims.sh              # the full grid, about 1360 cells
```

It sources `~/gwas_site.sh`, copies `tests/sim`, `bin`, `envs.tsv` and `envs/` into
`$GWAS_SCRATCH/tte_sims_<date>_<mode>/code`, and every job runs from that copy, so a `git pull` while the
jobs run changes nothing under them. Options: `--families A,C` (a subset), `--dry-run` (print the sbatch
lines, create nothing), `--local N` (run here with N workers, no SLURM), `--resume` with `--out <run dir>`
(submit only the cells with no output, e.g. after a time-out), `--max-tasks N` (submit at most N array
tasks now, the rest with a later `--resume`), `--mail-user`.

Safety checks it makes:

- **Submit limit.** Before submitting anything it reads the per-user submit limit (`sacctmgr`: the
  association's MaxSubmitJobs and its QOS's MaxSubmitPU, read as MaxSubmitJobsPerUser where an older
  `sacctmgr` does not know that field, as on mab; every array task counts as one job) and the jobs
  already queued, and stops if the run does not fit, saying how many cells each family has. The full
  grid is about 1360 tasks; family E alone is 1024, so at a limit of 1000 even `--families E` does not
  fit and `--max-tasks` is the way: e.g. `--max-tasks 900`, then `--resume --out <run dir>` once those
  have ended. If `sbatch` still refuses a job part-way, it stops there, prints the job ids already queued
  and the `scancel` line, and submits no summary job.
- **Job record.** Every job id goes into `<run dir>/JOBS`. `--resume` refuses while `squeue` still lists
  one of them (a cell still running has no output yet and would run twice). Each submission writes its
  own rows files (`arrays/<family>_<k>_<date_time>.rows`), so a task still pending from an earlier
  submission never reads a later one's.
- **Whole outputs.** A cell writes its output under a temporary name and renames it when complete, so a
  task killed while writing leaves no half-written file. The summary lists a cell file it cannot read
  (with R's message) next to the missing cells, instead of stopping.
- **One BLAS thread per R process** (`OPENBLAS_NUM_THREADS=1` and the rest, as `bin/slurm_utils.sh`
  does for the house jobs): on the mab login node, where the submitter runs R for the manifest, OpenBLAS
  can fail at start-up otherwise, and `--local` would oversubscribe the cores.

One array per family (one cell per task, one core, at most 50 tasks of each array at once; `THROTTLE`
changes it) and a summary job that waits for all of them (`afterany`: it runs even if some cells failed)
and mails at its end. The summary is in `<run dir>/SUMMARY.md`; `<run dir>/sendback_tte.tgz` holds the
tables, the figures and SUMMARY.md (a few MB at most, no raw data).

**Cost.** Measured on a shared 4-core machine (10 Dec 2026, so on the slow side): about 0.25 s per
replicate per 1000 people for A, 0.3 for C, 0.9 for D, 0.15 for E, 0.05 for F, and 0.03-0.06 s per variant
for B (a review on 11 Dec measured 0.024 s per variant at n = 3000 on a lightly loaded machine, peak
memory 1.8 GB, so the B estimates are pessimistic). Family A's Firth refit adds about 0.03-0.09 s per
replicate. The full grid is about 60-70 CPU hours. The submitter prints its own wall-time estimate per
array: the tasks start in array order, at most `THROTTLE` at once, each in the slot that frees first (B,
72 tasks at 50 at once, runs in two waves).

## 6. How to read the outputs

`tables/` (tab-separated, one row per cell × background × estimator or method × threshold):

- `bias_coverage.tsv` (A): `truth`, `mean_est`, `rel_bias` = (mean − truth) / truth, `emp_sd` (the spread
  of the estimates over replicates) against `mean_se` (what the model claims), `se_ratio`, `coverage` of
  the 95 % CI, for the one-step BETA with the model SE, the one-step BETA with `SE_P`, the exact refit and
  the Firth refit. `n_used` is the number of replicates behind each row. The exact estimate of a
  background is judged on its own: it is left out only when *that* background's coefficient is infinite
  (|BETA| ≥ 10 or SE ≥ 5), whatever the other terms in the same fit did. At 5 % events a sparse
  non-focal background often has no event among its carriers, so its ML estimate does not exist; that
  share is itself a result: `ml_infinite` / `n_tested` = `ml_infinite_share` (`n_tested` = replicates
  whose background passed the MAC gate), and SUMMARY.md tabulates it for the low-event cells. The Firth
  estimate exists in all of them.

  What to expect (four quick-grid A cells re-run at 300 replicates on 11 Dec 2026; LAT3 and AFAM2, n
  1000, HR 1.5): the exact and Firth estimates were unbiased (within 0.005 of log 1.5 at 30 % events;
  −0.04 and −0.01 at 5 % events) with coverage 0.94-0.97; the one-step BETA was 14-18 % too large on the
  focal background (coverage 0.88-0.93) and, for the opposite effect, too close to 0 on EUR (−0.31 for a
  truth of −0.41). That is the expected direction: for an allele well under 50 %, the information grows
  with a positive effect and shrinks with a negative one, so one step from 0 overshoots up. At 5 %
  events a background whose ML estimate is sometimes infinite has its finite estimates biased upward
  (the infinite ones, left out, are the negative ones); Firth's are biased up too, less. A quick run (30
  replicates) can show coverage as low as 0.80 for the exact fit by chance: read the full run.
- `null_calibration.tsv` (B): observed / expected hits at 0.01, 1e-3, 1e-4 with a 95 % CI (exact
  binomial). 1 is perfect; a CI that excludes 1 means mis-calibration. With 1e-4 the expected count is
  small, so read the CI, not the point. `mac_gate` says which tests a row counts (≥ 10, the pipeline's;
  ≥ 20, the TESTABLE floor; ≥ 5 for the joint-test rows, `sim_tractor.R`'s gate).
- `ph_check.tsv` (C): the share of replicates where `cox.zph` rejects at 0.05, per dose term and `global`.
  Under PH this is its type I error (should be about 0.05); under the piecewise effects it is its power.
  `hr` and `truth_log_hr` come from the cell (HR 1.5 under PH; HR 2.0 in one half of follow-up under
  "early" / "late"). Also the mean exact BETA under non-PH (an average of the two periods' log HRs,
  weighted by events, so between 0 and `truth_log_hr`) and how often the screen and the exact LRT find the
  SNP.
- `tractor_vs_stratified.tsv` (+ `_bias.tsv`) (D): power at 5e-8, 1e-6 and 1e-4 per method; mean
  estimates against the true AMR log HR. The stratified meta estimates a total-dose effect, a mixture of
  the backgrounds' effects, so its "bias" against the AMR effect is expected, not an error. The table
  holds two kinds of test: the "exact" rows use coxph's Wald or likelihood-ratio p, the rest the
  pipeline's SPA p (or, for "meta of one-step + SE_P", the SE that agrees with it), which for a real
  effect is less significant (section 4, E). Compare like with like: "stratified, meta of one-step +
  SE_P" (the pipeline's own stratified analysis, also in SUMMARY.md) with the SPA-based Tractor rows,
  and "stratified, meta of exact coxph" with the exact rows.
- `power_survival.tsv` (E), `power_mrd.tsv` (F): power per method and threshold. A test that did not run
  (the background below the MAC gate) counts as not significant, as in a real GWAS. The layered rows
  come in two forms: `exact LRT` (the joint test) and `exact Wald focal` (the focal background's own
  test); neither has a null simulation behind it (section 4, B).
- `timings.tsv`: seconds per cell; `missing_cells.tsv`: cells with no output or an unreadable one (column
  `status`; also listed in SUMMARY.md).

`figures/` (PNG and PDF): `A_bias_vs_events`, `A_coverage_vs_events` (one-step vs exact against the event
fraction), `B_calibration_oe` (observed / expected with 95 % CIs, log scale), `C_ph_rejection`,
`D_tractor_vs_stratified`, `E_power_survival_<model>_<effect>_<MAF>` (power at 5e-8 against N, one panel
per HR × event fraction, the analytic curve dashed), `F_power_mrd_<effect>`.

Monte-Carlo error: with 300 replicates a coverage near 0.95 is known to about ±0.025 (95 %); a power near
0.5 to about ±0.06 (200 replicates: ±0.07). Differences smaller than that are noise.

## 7. Tests

`bash tests/test_tte_sims.sh` runs every family with 3 replicates (`--smoke --local 4`), checks every
table has rows and every figure exists, the new columns and rows (C's HR 2.0 cells, the Firth and
`ml_infinite_share` columns, `mac_gate`, the per-ancestry layered rows, the global PH row in SUMMARY.md,
D's row for the pipeline's own stratified analysis and the E heading),
that a missing cell and an unreadable one are listed, that `--dry-run` prints one array per family and an
`afterany` summary job with mail, that a `~/gwas_site.sh` without `SLURM_ACCOUNT` is refused, and, with
stand-in `sbatch` / `squeue` / `sacctmgr` / `scontrol` programs, that a submit limit too small for the
run stops it before anything is submitted, that an `sbatch` refusal part-way stops with the queued job
ids and the `scancel` line, and that `--resume` is refused while a job of the run is still queued. About
2-5 minutes on 4 cores.
