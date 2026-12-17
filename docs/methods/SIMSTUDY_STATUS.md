# Simulation study (`simstudy/`): status

What runs today, what each method id really does, what is still a stub, and which published tools were really
executed. First written after the first full local run of the integrated code; brought up to date after the
17 Dec round (the verifier's findings on that code, and the 17 Dec literature review). Update it when one of these
facts changes.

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
  collect. That is 64 of 64 tasks, with exit 0 and an empty `record/failures.tsv` (rerun on 17 Dec after the
  round's merges).
  - The contract check on the run (`tests/contract_test.R --run_dir`) passes 62 of 62.
  - Wall time was 18 min 4 s on 4 workers on a shared machine (33 min 50 s user CPU). Simulate takes longer than
    before (295 s for the stage) because each cell now draws its marginal truth once (below).
  - The engine groups share one null-model cache per dataset (`<run>/cache/<cell>/<block>/`), and meta removes it
    once every analyse task of the block is done.
- **Resume skips finished work.**
  - A second `submit_chain.sh --resume --out <run>` found 0 simulate, 0 analyse and 0 meta tasks to do.
  - It reran only the three single jobs that always run again: summarise, report and collect.
  - That took 1 min 44 s.
- **The Slurm chain passes dry runs against stub `sbatch`** with a stub partition of 2 days and 190,000 MB.
  - Smoke: 6 cells, 8 datasets: the partition's time limit splits c00003 and c00006 (n = 10,000) to one replicate
    per dataset. 10 jobs, 48 array tasks; the largest request is `--time=34:54:00`, `--mem=16000M`.
  - Stage 1: 177 cells and 3,540 datasets (default block size). It plans 21,240 array tasks, each array split at
    1,000 tasks; the largest request is `--time=8:00:00`, `--mem=16000M`. With `--timing` (block sizes from the
    reference timing) the planner stops before submitting anything: see Cost.
  - The planner now reads the partition's time and memory limits (sinfo / scontrol, or `SLURM_MAX_TIME` /
    `SLURM_MAX_MEM_MB`), never asks for more, splits a cell into more datasets when one is too slow, and stops
    with the cells it cannot fit.
  - Dependencies: `afterok` smoke, then `aftercorr` from simulate to every analyse array and on to meta, then
    `afterany` summarise, `afterok` report, `afterany` collect (mail on END / FAIL).
  - It has **not yet run on a real Slurm cluster**.
- **Report output**:
  - 101 figures drawn, 0 not drawn, among them the correction ladder (one coloured line per rung of
    `lib/rungs.tsv` against each factor that creates a situation) and the feature ladder;
  - `REPORT.md`, scoreboard, type 1 error / power / calibration tables, the runtime and memory tables, and the
    rule-cutoff sweeps.
  - At n = 300 the numbers mean nothing (power at 5e-8 is 0 everywhere). The run checks the plumbing.

Calls in that run (one call = method x trait x replicate x dataset; 240 method ids including the cutoff sweeps,
136 without them):

| status | calls |
|---|---|
| ok | 6,846 |
| not_applicable (trait or mode the method has no model for, stratum too small, rule gate) | 4,191 |
| not_installed (tool not on this machine; recorded, never skipped) | 1,440 |
| failed | 67: all REGENIE time to event (step 1 does not converge at n = 300) and the meta rows built on it |

Scoreboard tiles: 1,123 pass, 0 FAIL, 3 `too_few_nulls` (outside nominal, but fewer than 20 expected null
rejections at the level read, so not called a FAIL), 215 not resolvable, 12 failed (REGENIE time to event).

## What each method id does today

### Engine (`eng.<mode>.<features>`, `simstudy/engine/`)

`<mode>` is `strat` (one analysis per ancestry stratum, mode A), `mega` (pooled with group terms, mode A) or `la`
(local ancestry, mode B). Every engine id fits one null model per stratum (or pooled):
- quantitative / MRD: AI-REML linear mixed model;
- binary: working-response iteration;
- time to event: Cox with a frailty, fitted by `coxme` when installed, otherwise the plain-R fallback.

The relatedness term is dropped when nobody in the analysed set is related. Each row says which fit it got
(`null=coxme|fallback|fixed` in `rule_other`) and where it came from (`null_cache=fit|memory|disk`): the null is
fitted once per dataset, trait, replicate, analysed people and null options, and reused by every feature set,
sweep and variant block of the process, and through the disk layer by the other engine group of the same dataset.
Time to event honours delayed entry (`tte_entry__r<r>`) in every null and score (counting-process risk sets).

| features | what it does now | traits | modes |
|---|---|---|---|
| `base` | score test with the model variance (Cox: the plain Cox information); no correction | all | strat, mega, la |
| `spa` | base + trait-side saddlepoint by rule R1 (fastSPA form for binary, SPACox form for time to event and quantitative) | all | all |
| `spamix` | genotype-side saddlepoint, allele frequency per person from global ancestry (SPAmix type); reduces to base's p where no rule fires | all | all |
| `spamixlocal` | as spamix with the background's own frequency (SPAmix-local type) | all | la |
| `spagrm` | genotype-side saddlepoint with related pairs sharing haplotypes by their IBD (SPAGRM type), pooled frequency; the genotype-side variance enters only with pairs | all | all |
| `gatevar` | GATE-style Cox score variance `(I + tau W Psi)^-1 W` | tte (others: not_applicable) | all |
| `groupvar` | a residual variance per ancestry group in the null | quant, mrd | all |
| `robust` | sandwich (HC1) score variance summed within relatedness components | quant, mrd | strat, mega |
| `firth` | Firth refit when carrier events are below `firth_events` (R2); exact refit below `refit_p` (R3). On its own it replaces the p (`refit_replaces = all`), so its type I error can be read one feature at a time | binary, tte | all |
| `acat` | adds the Cauchy combinations `acat` (shared + each kept background) and `primary` (shared + joint); every p is truncated at 0.99 first (`ss_cauchy()`, shared with the comparators), so c(1, 1e-10) gives 2e-10, not 1 | all | la |
| `melded` | the single integrated correction: model variance (per-group residual variance only when rule R6 fires, Brown-Forsythe p < `groupvar_p` = 0.01), ONE genotype-side saddlepoint with individual (la: individual and local) frequencies and related pairs, R2 / R3 refits reported beside the scan p, and in la the `acat` / `primary` rows. Where no rule fires it gives base's p exactly, the local-ancestry `joint` test included: a row where no background's saddlepoint fired (and no relatives' variance, gvar=0) keeps base's K-df quadratic form bit for bit (`joint=model`); the sum of corrected 1-df chi-squares is used only where one fired (`joint=sum`); tested on a clean cell for melded, spamix, spamixlocal, spagrm and double | all | all |
| `double` | deliberate double count (negative control): melded, then the deviation divided again by the variance ratio | all | all |
| `lagakos` | TEST option, off by default, no registry id: martingale-residual score with the genotype-side variance given the allele count, R1 saddlepoint on top | tte | all |

The ladder labels (R0 base, R1 +spa, R2 +spamix, R3 +spamixlocal, R4 +spagrm, R5 small-sample fixes = gatevar,
groupvar, firth, R6 melded; add-ons acat and robust; test lagakos; control double; T and IC not built) live in
`lib/rungs.tsv` and nowhere else; the report reads them from there.

Each correction is a separate id, and `melded` combines them once. Each part of melded drops out on its own when it
does not apply:
- no relatives: no pairs term and no genotype-side variance (base's model variance);
- one background: no local frequency;
- quantitative traits: no Firth step;
- equal residual variance by group (R6 does not fire): one residual variance;
- mega / stratified time to event: the GATE projection is skipped (`var=plain`), because the melded p there comes
  from the model variance with tau = 0 or from the genotype side; local-ancestry melded keeps it.

Nothing is corrected twice, except in `double`, which exists to show what a double count looks like.

Every rule's cutoff is an argument, and the `rule_*` columns say whether the rule fired:
- R1 `spa_cutoff`, `spa_skew_eps`;
- R2 `firth_events`;
- R3 `refit_p`;
- R5 `bg_min_count`;
- R6 `groupvar_p`;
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
| `mega.hetjoint` | one pooled null with one residual variance per ancestry group (quant / mrd, iterative weighted least squares, on by default); per-group scores; `mega_main`, `mega_het`, `mega_joint = main + het`, and `acat`. Time to event takes delayed entry |

## Stubs and known gaps

- **`mega.hetjoint` ignores features.** It is a plain score test (now with per-group residual variance). Its
  registry argument `features=melded` is not used: there is no saddlepoint and no Firth step.
- **GENESIS as the engine's null backend is not wired** (`backend = "genesis"` stops with that message). GENESIS runs
  only as a comparator, and now gets the stratum GRM as a sparse matrix.
- **`spa` (the trait-side saddlepoint) reaches 1-df tests only.** It does not correct `joint`. `het` has no
  saddlepoint in any feature set.
- **The Cox frailty fallback is not coxme.** When `coxme` is missing, the plain-R fit's variance component differs
  from coxme's on test data. Rows say `null=fallback`.
- **The binary refit has no relatedness term.** The exact refit at hits uses `glm` / Firth without the GRM, and the
  row says `refit=no_rel`. Time to event gets `coxme` when installed.
- **Delayed entry is honoured by the engine and `mega.hetjoint` only.** The exact refit in `bin/` cannot take entry,
  so with entry it is skipped (`refit=skipped_entry`); the comparators and `ref.today.la` analyse entry-time data
  without left truncation.
- **Interval censoring is simulated but not analysed.** `visit_detection` writes `tte_left__r<r>`; no method reads
  it (the `IC` add-on of `lib/rungs.tsv` has present = 0), so every method takes the visit time as an exact event
  time. A cell with `visit_detection` on measures what that costs; it does not test an interval-censored method.
- **`lagakos` is a test option only**: no registry id, never run by the chain, not checked against a published
  implementation.
- **`robust` is asymptotic**: HC1 only, no saddlepoint.
- Families of three or more enter the genotype CGF as a sum over related pairs (exact for pairs only).
- Haplotype dosages are read, but the genotype CGF is Bernoulli: not checked with imputed dosages. The simulated
  dosages are calibrated (E[true dose | dosage] = dosage), which is now tested.
- REGENIE time to event in toy-sized strata: see the comparator table. The wrapper drops background markers that are
  monomorphic in a stratum before step 1; the non-convergence is REGENIE's own result and is recorded as a failure.

### Expected behaviour that is not a fault

These came out of the 17 Dec verification. They are properties of the methods or of the simulated traits; read the
report with them in mind.

- **`double` is a weak negative control for time to event, and its direction depends on the trait** (verifier S5).
  With frailty-model residuals the relatives' variance ratio is about 1, so for time to event `double` gives almost
  melded's p. For quantitative traits it is inflated, not conservative (the residual already anti-correlates
  relatives); for binary it is mildly deflated. A pass of `double` for time to event does not show the study can
  see a double count; read the control on the quantitative and MRD-like traits.
- **The MRD-like trait is heteroscedastic by ancestry** (verifier S7). Its near-zero threshold makes the variance
  depend on ancestry whenever `baseline_anc > 0`, so every homoscedastic model-based test (base, plink2, REGENIE,
  today's engine) is somewhat inflated there (about 0.068 at 0.05 at `baseline_anc` 1.5) with truly null variants.
  It is the situation `groupvar`, `robust` and melded's R6 are for, not a leak of genetic effect.
- **Time-to-event base with relatives is strongly conservative** (verifier S8: about 0.025 at 0.05, lambda 0.73,
  with the fallback frailty null). Every feature-versus-base power comparison for time to event with relatives is
  tilted against base; compare features with each other there, or use power at matched type I error
  (`power_matched.tsv`).
- **Local-mode `spagrm` alone is inflated on a background whose frequency differs** (verifier S10). It uses the
  pooled frequency; `spamixlocal` and melded are the methods for that situation. Read it as the situation working,
  not as a SPAGRM failure.
- **Binary and time-to-event effects are scored against the marginal truth** (verifier S9, fixed). Logistic and Cox
  effects are not collapsible: `truth.tsv` keeps the conditional `beta` and adds `beta_marginal` (from one large
  draw of the same generator); `effect.tsv` and rule 4 use it, and `effect_truth.tsv` says which column each block
  used.

## Not done or not verified

- No run on a real Slurm cluster. Partition limits, `MaxArraySize`, the per-user submit limit and mail have been
  checked against stubs only.
- The eight comparators listed above as not installed have never been started.
- No result of the study yet. `tiny5` checks the plumbing; the smoke run measures cost; stage 1 is the first run
  whose numbers mean anything.
- CPU-hour estimates for smoke and stage 1 are the planner's, scaled from the tiny run and one n = 1,200 probe
  (`chain/timing_reference.tsv`, below) with an n-exponent that predates the null cache.
  The smoke run's `record/timing.tsv` replaces them (`--timing`).
- Open decisions from the 17 Dec round, for the owner:
  - melded's per-group residual variance by a rule (R6, `groupvar_p`) or always fitted, as one paper of the
    literature review does;
  - the ladder's R1-R6 labels share names with the rule columns R1-R6 (`rule_*`); rename one of them;
  - the 17 Dec literature items not built in this round (Kendall's tau for relatives' dependence, F09b, the d4-d6
    read-outs), and whether mode A gets the level-2 claims of `claims.tsv`.
- Runs made before this round: meta tasks done before the O5 fix carry no record of the analyse files they read, so
  `--resume` reruns them once. A grid edited by hand now stops `--resume` (O4) instead of being ignored.

## Cost: measured after the null cache, extrapolated

Measured on one shared machine (4 cores, R 4.5, `coxme` installed). CPU seconds, not wall: other work shared the
cores, and wall ran 1.9 to 2.5 times CPU.

**The probe** (the centre cell at n = 1,200, 150 tested variants, 2 replicates, through the chain; the same probe as
before the cache): engine_A 812 -> **208 CPU s** (-74 %), engine_B 1,088 -> **502 CPU s** (-54 %). engine_B keeps
more because mode B's cost is the genotype-side saddlepoint per variant, which the cache does not touch. Simulate
went from 2 to 41 CPU s because of the marginal-truth draw (200,000 people); it is computed once per cell and cached
beside the blocks. Comparators and meta are unchanged (cmp_r 30, cmp_ext 18, meta 11 CPU s).

**The tiny5 run** (5 cells, 10 datasets; CPU s summed over the datasets): engine_A 492 -> 354, engine_B 685 -> 588,
simulate 20 -> 443 (the marginal-truth draw, once per cell). At n = 300 the null fit is cheap, so the cache saves
less than at n = 1,200.

**Per replicate at n = 4,000.** Before the cache it cost about 18,000 CPU s, 84 % of it time to event, because each
of the 27 time-to-event engine ids fitted its own `coxme` null. With the probe's measured savings (engine_A x 0.26,
engine_B x 0.46) it is about 6,800 CPU s (a hand estimate; the planner's figures
below supersede it for stage 1). The savings grow with n (the null fit grows about as n^2.4, the per-variant work about as n^1.2), so 6,800 s is the upper end and the earlier "null fitted once" estimate of about
4,400 s the lower end.

**How the planner counts** (since this round): CPU-hours are summed from CPU seconds (`est_cpu_sec` of the task
lists, scaled from the reference timing's `cpu_sec`); wall seconds only set the `--time` requests and the partition
check. Both scale linearly in replicates, so splitting a cell into one replicate per dataset does not change the
total. The 438,000 printed before this round was the same model summed on wall seconds (2.2x the CPU here, because
the reference was measured on a loaded machine), not a per-dataset start-up ceiling as this section said. The
split by stage and method group is in `<run>/record/cost.tsv`.

**Smoke** (6 cells; design `timing timing_reference.tsv`):
`Rscript simstudy/chain/plan.R --action init --run_dir <dir> --preset smoke` prints **about 74 CPU-hours**
(wall-based 163 core-hours), slowest task c00003 engine_B about 34.7 h wall (two replicates).

**Stage 1** (177 cells x 20 datasets x 10 replicates; the `stage1` design now plans from the same reference timing):
`Rscript simstudy/chain/plan.R --action init --run_dir <dir> --preset stage1` prints

    about 200455 CPU-hours ... (wall-based: 438419 core-hours); by group: simulate 13,092, engine_A 51,245,
    engine_B 126,519, cmp_r 3,506, cmp_ext 1,578, meta 4,514

- That is the one stage-1 figure: **about 200,000 CPU-hours** (scaled from `chain/timing_reference.tsv`; its limits below).
  The two n = 10,000 cells take 31,755 of it and the other 175 cells 168,700 (summed from the task lists of that
  planner run).
- The earlier "50,000 to 75,000" was a hand extrapolation from one n = 4,000 replicate cost and is withdrawn: the
  planner's figure is the one to quote. It still carries two known biases: the engines' n-exponent 1.85 predates
  the null cache (below), and simulate is scaled per dataset although its marginal-truth draw is cached once per
  cell, so simulate's 13,092 is high.
- The n-exponent after the cache, re-measured on 17 Dec (at 93e3f12; the centre cell at n = 1,000 and 2,000, 80
  tested variants, one replicate, through the chain with the local backend): CPU exponent **1.26 for engine_A**
  (166 -> 397 CPU s) and **1.38 for engine_B** (294 -> 764 CPU s); wall 1.33 and 1.54 on the loaded machine. The
  default 1.85 was fitted to pre-cache measurements and is too high after the cache. A what-if with
  `ch_estimate()` at 1.26 / 1.38 over the same stage-1 task list gives engine_A about 23,100 and engine_B about
  66,800 CPU-hours, so **stage 1 would be about 113,000 CPU-hours**, and one n = 10,000 replicate of engine_B
  about 39 h wall / 21 CPU h (engine_A 16 h / 6 CPU h). The default was not changed on one small probe: 80
  tested variants overweight the null fit, and a smoke run fits the exponent from its own two sample sizes.

**The two n = 10,000 cells (c00171, c00172)** do not fit a 48-hour partition. Per replicate, from the stage-1 task
list above (reference timing, n-exponent 1.85, sweeps included):

| group | wall h | CPU h |
|---|---|---|
| engine_B | 105.9 | 56.0 |
| engine_A | 55.1 | 21.7 |
| simulate | 1.2 | 0.9 |
| cmp_r | 1.3 | 0.4 |
| cmp_ext | 0.7 | 0.1 |

Even on CPU seconds one engine_B replicate is over 48 h. A `submit.sh --design simstudy/chain/designs/stage1.tsv
--dry_run` against a 48-hour partition now stops before planning and names the four tasks (before this round, with
no timing, the design's default estimates sized them at about 4 h and they would have been submitted). The options:

1. **Split variant blocks within a replicate** (decision 18: fit the null once, then an array over variant
   blocks). Not supported by the chain yet: `run_analyse.R` runs one task per dataset x method group over all
   variants. The engines already accept a variant subset (`variants=`) and share null fits through the disk cache
   (`SS_ENGINE_CACHE_DIR`), so what is missing is chain work: task rows per (dataset, group, variant block); a
   `run_analyse.R --vblock i/N` that passes its subset; one "null" task per (dataset, group) that runs first so
   the blocks do not race to fit the same null; per-block result files and done markers that `meta` and
   `summarise` merge; and the input hashes, the after-correction pairing and the sizing taught about blocks.
   Three blocks would bring one engine_B replicate under a 48 h limit at the current estimate (105.9 / 3 =
   35.3 h, 44.3 h with the margin), two at the lower exponent.
2. **Leave them out of stage 1** (a design without the two special cells), or move them to stage 2 once a smoke
   run has measured n = 10,000 after the cache (the smoke design has two n = 10,000 cells for that).
3. **A partition with longer jobs**: one replicate of engine_B needs a limit of at least about 133 h (105.9 h x
   1.25 + 10 min) at the reference's wall rate; less on unshared cores, where wall approaches CPU, and less again
   if the lower n-exponent above holds (39 h, so 49 h with the margin).

The smoke run's `record/timing.tsv` replaces every number here (`--timing`).

**Recommendation before stage 1:** run smoke, plan stage 1 with its timing, and decide the n = 10,000 cells and
whether the time-to-event trait needs 10 replicates per dataset.
