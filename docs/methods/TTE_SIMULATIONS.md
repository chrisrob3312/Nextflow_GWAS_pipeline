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
  four log levels, so each replicate is also analysed after cutting y into 4 ordered levels (its
  quartiles, scored 0-3), as the pipeline analyses `mrd_level`.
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
| layered rule | a *candidate* rule, not what the pipeline does today: screen with min(`P_TOTAL`, `P_JOINT_ACAT`) below 1e-4, 1e-5 or 5e-6, then take the exact refit's p (joint LRT) |
| PH check | `survival::cox.zph` on the exact refit, per dose term and global (families A and C) |

For MRD the exact refit is `lm`, the joint test an F-test, and there is no SPA (the pipeline uses none for a
quantitative trait).

Dose terms enter the Tractor test and the exact refit only when that background's minor allele count is at
least 10 (the pipeline's `--mac_min`).

## 4. The six families

| family | question | grid | replicates |
|---|---|---|---|
| **A** bias and coverage | Is the one-step BETA biased, does its CI cover the truth, and is the exact refit better, per background and at low events? | LAT3, CAR3, AFAM2 × n 1000, 3000 × events 60, 30, 18, 10, 5 % × focal-only HR 1.2 / 1.5 / 2.0, equal HR 1.5, opposite; MAF S1 | 300 |
| **B** null calibration at low events | Are the p-values right when there is no effect, at 18, 10 and 5 % events? | the existing `sim_tractor.R` (survival): n 1000, 3000 × events 18, 10, 5 % × base MAF 1 %, 5 %; 6 shards per cell (different seeds) of 60 000 (n 1000) or 40 000 (n 3000) variants, about 30-40 min each on one core; 250 unscreened refits per shard | – |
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
  variants in blocks of 4000.
- **E, the analytic curve.** Schoenfeld / Hsieh-Lavori: NCP = D × 2p(1 − p) × (log HR)², D the mean number
  of events, p the pooled ALT frequency. It is drawn (dashed) only for the equal-effect cells, where the
  total dose's HR is the HR; for a focal-only effect the total dose carries a diluted effect and the
  formula does not apply.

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
(submit only the cells with no output, e.g. after a time-out), `--mail-user`.

One array per family (one cell per task, one core, at most 50 tasks of each array at once; `THROTTLE`
changes it) and a summary job that waits for all of them (`afterany`: it runs even if some cells failed)
and mails at its end. The summary is in `<run dir>/SUMMARY.md`; `<run dir>/sendback_tte.tgz` holds the
tables, the figures and SUMMARY.md (a few MB at most, no raw data).

**Cost.** Measured on a shared 4-core machine (10 Dec 2026, so on the slow side): about 0.25 s per
replicate per 1000 people for A, 0.3 for C, 0.9 for D, 0.15 for E, 0.05 for F, and 0.03-0.06 s per variant
for B. The full grid is about 60-70 CPU hours; with 50 tasks per family running at once the expected wall
time is about an hour (B's shards are the longest tasks, about 40 min each). The submitter prints its own
estimate.

## 6. How to read the outputs

`tables/` (tab-separated, one row per cell × background × estimator or method × threshold):

- `bias_coverage.tsv` (A): `truth`, `mean_est`, `rel_bias` = (mean − truth) / truth, `emp_sd` (the spread
  of the estimates over replicates) against `mean_se` (what the model claims), `se_ratio`, `coverage` of
  the 95 % CI, for the one-step BETA with the model SE, the one-step BETA with `SE_P`, and the exact refit.
  `exact_unstable` counts replicates whose exact fit warned (e.g. an infinite coefficient with very few
  events on a background); they are left out of the exact rows.
- `null_calibration.tsv` (B): observed / expected hits at 0.01, 1e-3, 1e-4 with a 95 % CI (exact
  binomial). 1 is perfect; a CI that excludes 1 means mis-calibration. With 1e-4 the expected count is
  small, so read the CI, not the point.
- `ph_check.tsv` (C): the share of replicates where `cox.zph` rejects at 0.05, per dose term and global.
  Under PH this is its type I error (should be about 0.05); under the piecewise effects it is its power.
  Also the mean exact BETA under non-PH (an average of the two periods' log HRs, weighted by events) and
  how often the screen and the exact LRT find the SNP.
- `tractor_vs_stratified.tsv` (+ `_bias.tsv`) (D): power at 5e-8, 1e-6 and 1e-4 per method; mean
  estimates against the true AMR log HR. The stratified meta estimates a total-dose effect, a mixture of
  the backgrounds' effects, so its "bias" against the AMR effect is expected, not an error.
- `power_survival.tsv` (E), `power_mrd.tsv` (F): power per method and threshold. A test that did not run
  (the background below the MAC gate) counts as not significant, as in a real GWAS.
- `timings.tsv`: seconds per cell; `missing_cells.tsv`: cells with no output (also listed in SUMMARY.md).

`figures/` (PNG and PDF): `A_bias_vs_events`, `A_coverage_vs_events` (one-step vs exact against the event
fraction), `B_calibration_oe` (observed / expected with 95 % CIs, log scale), `C_ph_rejection`,
`D_tractor_vs_stratified`, `E_power_survival_<model>_<effect>_<MAF>` (power at 5e-8 against N, one panel
per HR × event fraction, the analytic curve dashed), `F_power_mrd_<effect>`.

Monte-Carlo error: with 300 replicates a coverage near 0.95 is known to about ±0.025 (95 %); a power near
0.5 to about ±0.06 (200 replicates: ±0.07). Differences smaller than that are noise.

## 7. Tests

`bash tests/test_tte_sims.sh` runs every family with 3 replicates (`--smoke --local 4`), checks every
table has rows and every figure exists, that a missing cell is listed, that `--dry-run` prints one array
per family and an `afterany` summary job with mail, and that a `~/gwas_site.sh` without `SLURM_ACCOUNT` is
refused. About 2-5 minutes on 4 cores.
