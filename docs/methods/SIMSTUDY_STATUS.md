# Simulation study (`simstudy/`): status

What runs today, what each method id really does, what is still a stub, and which published tools were really
executed. Written after the first full local run of the integrated code. Update it when one of these facts changes.

How to run the study: `simstudy/README.md`, "Run it". The contract between the parts: `simstudy/INTERFACES.md`.

## What works end to end

- **The whole chain runs on one machine** (`--backend local`) on the `tiny5` design. That design has five cells:
  - the centre (K = 3, relatives);
  - K = 2;
  - no relatives;
  - a "clean" special cell;
  - a K = 5 cell with 600 people, so the meta layer gets four or more strata.

  Each cell has 2 datasets with 2 replicates. All four traits run: quantitative, the zero-heavy MRD-like trait,
  binary, and time to event. Both modes run: A (stratified, or mega) and B (local ancestry).
- **Every stage finished**: smoke, simulate (10), analyse (40 in four method groups), meta (10), summarise, report,
  collect. That is 64 of 64 tasks, with exit 0 and an empty `record/failures.tsv`.
  - The contract check on the run (`tests/contract_test.R --run_dir`) passes 62 of 62.
  - Wall time was 12 min 6 s on 4 cores (29 min 26 s user CPU).
- **Resume skips finished work.**
  - A second `submit_chain.sh --resume --out <run>` found 0 simulate, 0 analyse and 0 meta tasks to do.
  - It reran only the three single jobs that always run again: summarise, report and collect.
  - That took 1 min 44 s.
- **The Slurm chain passes dry runs against stub `sbatch`.**
  - Smoke: 6 cells. It plans 10 jobs, including the four analyse arrays, with 36 array tasks.
  - Stage 1: 168 cells and 3,360 datasets. It plans 20,160 array tasks in 24 arrays, each split at 1,000 tasks.
  - Dependencies: `afterok` smoke, then `aftercorr` from simulate to every analyse array and on to meta, then
    `afterany` summarise, `afterok` report, `afterany` collect (mail on END / FAIL).
  - It has **not yet run on a real Slurm cluster**.
- **Report output**:
  - 93 figures drawn, 0 not drawn;
  - `REPORT.md`, scoreboard, type 1 error / power / calibration tables, the runtime and memory tables, and the
    rule-cutoff sweeps.
  - At n = 300 the numbers mean nothing (power at 5e-8 is 0 everywhere). The run checks the plumbing.

Calls in that run (one call = method x trait x replicate x dataset; 234 method ids including the cutoff sweeps,
130 without them):

| status | calls |
|---|---|
| ok | 6,638 |
| not_applicable (trait or mode the method has no model for, stratum too small, rule gate) | 3,919 |
| not_installed (tool not on this machine; recorded, never skipped) | 1,440 |
| failed | 67: all REGENIE time to event, see below |

## What each method id does today

### Engine (`eng.<mode>.<features>`, `simstudy/engine/`)

`<mode>` is `strat` (one analysis per ancestry stratum, mode A), `mega` (pooled with group terms, mode A) or `la`
(local ancestry, mode B). Every engine id fits one null model per stratum (or pooled):
- quantitative / MRD: AI-REML linear mixed model;
- binary: working-response iteration;
- time to event: Cox with a frailty, fitted by `coxme` when installed, otherwise the plain-R fallback.

The relatedness term is dropped when nobody in the analysed set is related. Each row says which fit it got
(`null=coxme|fallback|fixed` in `rule_other`).

| features | what it does now | traits | modes |
|---|---|---|---|
| `base` | score test with the model variance (Cox: the plain Cox information); no correction | all | strat, mega, la |
| `spa` | base + trait-side saddlepoint by rule R1 (fastSPA form for binary, SPACox form for time to event and quantitative) | all | all |
| `spamix` | genotype-side saddlepoint, allele frequency per person from global ancestry (SPAmix type), people independent | all | all |
| `spamixlocal` | as spamix with the background's own frequency (SPAmix-local type) | all | la |
| `spagrm` | genotype-side saddlepoint with related pairs sharing haplotypes by their IBD (SPAGRM type), pooled frequency | all | all |
| `gatevar` | GATE-style Cox score variance `(I + tau W Psi)^-1 W` | tte (others: not_applicable) | all |
| `groupvar` | a residual variance per ancestry group in the null | quant, mrd | all |
| `firth` | Firth refit when carrier events are below `firth_events` (R2); exact refit below `refit_p` (R3) | binary, tte | all |
| `acat` | adds the Cauchy combinations `acat` (shared + each kept background) and `primary` (shared + joint) | all | la |
| `melded` | the single integrated correction: model variance with groupvar and the GATE form, ONE genotype-side saddlepoint with individual (la: individual and local) frequencies and related pairs, R2 / R3, and in la the `acat` / `primary` rows | all | all |
| `double` | deliberate double count (negative control): melded, then the deviation divided again by the variance ratio | all | all |

Each correction is a separate id, and `melded` combines them once. Each part of melded drops out on its own when it
does not apply:
- no relatives: no pairs term;
- one background: no local frequency;
- quantitative traits: no Firth step.

Nothing is corrected twice, except in `double`, which exists to show what a double count looks like.

Every rule's cutoff is an argument, and the `rule_*` columns say whether the rule fired:
- R1 `spa_cutoff`, `spa_skew_eps`;
- R2 `firth_events`;
- R3 `refit_p`;
- R5 `bg_min_count`;
- the `mac_min` gate.

The sweeps in `lib/sweeps.tsv` rerun the engine ids at other cutoffs (`#c0` ... `#b10` method suffixes).

`ref.today.la`: today's production engine (`bin/tractor_model.R`), run unchanged on the same data, as the
reference the new engine has to beat.

### Comparators (`cmp.<tool>.<mode>`, `simstudy/comparators/`)

| tool | executed for real here | what happened in the tiny5 run |
|---|---|---|
| plink2 `--glm` (v2.00a6) | yes | 120 ok; tte not_applicable |
| REGENIE 4.1 (`--qt`, `--bt --firth --approx`, `--t2e`) | yes | 145 ok. Time to event, stratified: step 1 does not converge in strata of 100–200 people ("Level 1 model did not converge"), so 15 calls fail and the 52 meta rows built on them fail as `upstream_failed`. Mega time to event is ok. Expected to go away at real sizes; check it in the smoke run |
| GCTA fastGWA 1.94.1 | yes | 73 ok. `--fastGWA-mlm` tunes on 2,000 variants and tiny datasets have fewer, so those strata are not_applicable with that reason. tte not_applicable |
| GENESIS 2.40.0 (`fitNullModel` + `assocTestSingle`) | yes | 120 ok. Without related pairs in a stratum the null is fitted without the GRM (`grm=none:no_related_pairs`). tte not_applicable |
| Tractor (`run_tractor.R`) | yes | 60 ok (quant, mrd, binary); tte not_applicable |
| MR-MEGA 0.2 (in `meta.mrmega`) | yes | runs where a variant has >= 4 strata (the K = 5 cell); otherwise not_applicable by MR-MEGA's own rule (axes + 3 cohorts) |
| SAIGE, GATE, SPACox, gwasurvivr, GMMAT, BOLT-LMM, Tractor-Mix, FELIX | **no**: not installed on the build machine | every call `not_installed` with the probe's reason. Only their parsers were tested, on output laid out as the tools' documentation shows. The options each one has not yet been checked against are listed in `simstudy/comparators/README.md`, "unverified_flags" |

### Meta layer (`simstudy/meta/`)

| id | what it does now |
|---|---|
| `meta.fe@<strat method>` | inverse-variance fixed effect + Cochran's Q over the strata of one stratified method |
| `meta.re2@<strat method>` | Han-Eskin RE2. The p uses the exact null for the number of strata; `p_base` is the paper's asymptotic mixture |
| `meta.megare2@<strat method>` | the pooled total-dose statistic + RE2's heterogeneity part, plus a Cauchy combination of the mega p and the Q p |
| `meta.mrmega@<strat method>` | MR-MEGA program, `min(3, k - 3)` axes |
| `mega.hetjoint` | one pooled null; per-group scores; `mega_main`, `mega_het`, `mega_joint = main + het`, and `acat` |

## Stubs and known gaps

- **No null-model cache.** Every engine id fits its own null model, so a time-to-event replicate fits the same
  `coxme` null up to 27 times. At stage-1 sizes this is most of the study's cost (see Cost, below).
- **Four "FAIL: inflated" tiles in the tiny5 scoreboard.** These are `eng.la.spagrm` time to event (fam_share block),
  `mega.hetjoint` time to event (special 1), and `meta.fe@cmp.plink2.strat` and `ref.today.la` on the MRD-like trait
  (special 2). Each comes from 2 x 2 replicates at n = 300 or 600 and is read at 0.05 or 0.01, so it is noise-level
  evidence. Watch for them in the smoke run. plink2 and today's engine have no relatedness term, so their failure
  is expected wherever relatives are present.
- **`mega.hetjoint` ignores features.** It is a plain score test. Its registry argument `features=melded` is not
  used: there is no saddlepoint and no Firth step.
- **GENESIS as the engine's null backend is not wired** (`backend = "genesis"` stops with that message). GENESIS runs
  only as a comparator.
- **`spa` (the trait-side saddlepoint) reaches 1-df tests only.** It does not correct `joint`. `het` has no
  saddlepoint in any feature set.
- **`double` is a weak negative control for binary and time to event.** The extra division moves those p-values
  little at this size, so a pass there does not prove the control works.
- **The Cox frailty fallback is not coxme.** When `coxme` is missing, the plain-R fit's variance component differs
  from coxme's on test data. Rows say `null=fallback`.
- **The binary refit has no relatedness term.** The exact refit at hits uses `glm` / Firth without the GRM, and the
  row says `refit=no_rel`. Time to event gets `coxme` when installed.
- Families of three or more enter the genotype CGF as a sum over related pairs (exact for pairs only).
- Haplotype dosages are read, but the genotype CGF is Bernoulli: not checked with imputed dosages.
- REGENIE time to event in toy-sized strata: see the comparator table. The wrapper drops background markers that are
  monomorphic in a stratum before step 1; the non-convergence is REGENIE's own result and is recorded as a failure.

## Not done or not verified

- No run on a real Slurm cluster. Partition limits, `MaxArraySize`, the per-user submit limit and mail have been
  checked against stubs only.
- The eight comparators listed above as not installed have never been started.
- No result of the study yet. `tiny5` checks the plumbing; the smoke run measures cost; stage 1 is the first run
  whose numbers mean anything.
- CPU-hour estimates for smoke and stage 1 are extrapolations from the tiny run (below). The smoke run's
  `record/timing.tsv` replaces them (`--timing`).

## Cost: measured on tiny5, extrapolated

Measured on one machine (4 cores, R 4.5, `coxme` installed, so time-to-event nulls are `coxme` frailty fits).
CPU seconds, not wall: other work shared the machine.

**The tiny5 run.** 5 cells, 10 datasets (2 replicates each), 64 tasks, 12 min 6 s wall on 4 workers, 29 min 26 s
user CPU. Analyse tasks by group (CPU s summed over the 10 datasets): engine_A 492, engine_B 685, cmp_r 100,
cmp_ext 134; meta 77; simulate 20.

**Cost of one engine call** (`run_gwas()` on one dataset, one replicate). The fixed part is measured with 10 tested
variants and the per-variant slope from 10 versus all tested variants:

| call | n = 1,200 (150 tested) | n = 4,000 (220 tested) |
|---|---|---|
| mode A stratified, quantitative, melded | 0.54 s + 0.0018 s / variant | 0.45 s + 0.0093 s / variant |
| mode A stratified, binary, melded | 0.31 s + 0.0021 s / variant | 0.36 s + 0.0072 s / variant |
| mode B, quantitative, melded | 0.32 s + 0.0092 s / variant | 0.34 s + 0.036 s / variant |
| mode B, binary, melded | 0.52 s + 0.036 s / variant | 0.79 s + 0.150 s / variant |
| base (no genotype-side saddlepoint), any mode, quant / binary | under 0.002 s / variant | 0.0006–0.002 s / variant |
| time to event, mode A stratified, any features | 4.7 s, flat in variants | 89–97 s, flat in variants |
| time to event, mode B and mode A mega | about 40 s, flat | not measured; 40 s x 18.9 (the stratified ratio) = about 760 s |

Two facts drive everything:
- **The time-to-event null is refitted on every call.** The engine has no null-model cache, so each of the 27
  time-to-event engine ids per replicate (17 in engine_A, 11 in engine_B with `ref.today.la`) fits its own `coxme`
  null. That fit grows about as n^2.4 (4.7 s to 89 s from n = 1,200 to 4,000).
- **The genotype-side saddlepoint in mode B** (spamix, spamixlocal, spagrm, melded, double) costs 0.15 s per variant
  for binary traits at n = 4,000, growing about as n^1.2.

Check against measured tasks (the probe cell: centre settings at n = 1,200, 150 tested, 2 replicates, run through
the chain): engine_A used 812 CPU s where the call costs above predict 765 s; engine_B used 1,088 CPU s where they
predict 982 s. Time to event was 94 % and 96 % of the two tasks' call time.

**Per replicate at n = 4,000 with 2,020 tested variants (stage 1's centre)**, ids counted from `lib/registry.tsv`,
saddlepoint-type ids at the melded cost, the others at the base cost:
- mode A, quantitative and MRD-like: 2 x 172 s; binary 131 s; time to event 8 x 93 + 8 x 760 + 93 = 6,917 s;
- mode B, quantitative and MRD-like: 2 x 390 s; binary 5 x 303 + 5 x 3.2 = 1,531 s; time to event 11 x 760 = 8,360 s;
- total about 18,000 s = 5.0 CPU hours per replicate, 84 % of it time to event.

Other sizes are scaled as n^2.4 for the time-to-event part and n^1.2 for the rest (factors from the two measured
sizes; an assumption, not measured at 1,000, 2,000, 7,000 or 10,000).

**Smoke** (6 cells: three at n = 4,000, one at 1,000, two at 10,000; 1,020 tested; 2 replicates; no sweeps):
- n = 4,000: 3 cells x 2 x 16,600 s = 99,700 s;
- n = 1,000: 2 x 790 s = 1,600 s;
- n = 10,000: 2 cells x 2 x 146,000 s = 585,600 s;
- total about 687,000 s = **about 190 CPU hours**, against the 36 the chain prints from its default times.
- **The n = 10,000 cells will not fit the default time limits**: engine_B there needs about 2 x 78,000 s = 43 hours
  and engine_A about 35 hours against `--time 4:00:00`. Either cache the null (below) or give those arrays more time
  by hand before the smoke run.

**Stage 1** (168 cells x 20 datasets x 10 replicates = 200 replicates per cell; 2,020 tested; engines only):
- 162 cells at n = 4,000: 162 x 200 x 18,000 s = 161,800 CPU hours;
- n = 1,000 / 2,000 / 7,000: 58 / 223 / 3,611 CPU hours;
- 3 cells at n = 10,000: 25,100 CPU hours;
- total **about 190,000 CPU hours**, plus the cutoff sweeps on the centre and special cells (not counted), against
  the 20,550 printed from default times.
- With the null model fitted once per trait, replicate and pooling (3 time-to-event fits per replicate instead of 27;
  not built), the n = 4,000 replicate drops to about 4,400 s and stage 1 to **about 47,000 CPU hours**.

Comparators, meta, simulation and summaries are small next to this: in the probe cell they took 18, 30, under 10
and under 10 CPU s. The smoke run's `record/timing.tsv` replaces every number here (`--timing`).

**Recommendation before stage 1:** cache the null model inside a task (same dataset, trait, replicate, pooling and
null-relevant features), and decide whether stage 1 needs 10 replicates per dataset for the time-to-event trait.
