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
- CPU-hour estimates for smoke and stage 1 are extrapolations from the tiny run and one n = 1,200 probe (below).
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
engine_B x 0.46) it is about 6,800 CPU s. The savings grow with n (the null fit grows about as n^2.4, the
per-variant work about as n^1.2), so 6,800 s is the upper end and the earlier "null fitted once" estimate of about
4,400 s the lower end.

**Smoke** (6 cells; the design plans from `chain/timing_reference.tsv`, now the post-cache rows): the dry run prints
**about 163 CPU-hours** (257 before the cache), slowest task c00003 engine_B about 17.4 h with one replicate per
dataset. These are scaled from wall seconds of a shared machine, so they are on the high side.

**Stage 1** (177 cells x 20 datasets x 10 replicates; engines dominate):
- extrapolated from the per-replicate cost above: **about 50,000 to 75,000 CPU-hours** (it was about 190,000);
- the planner with `--timing chain/timing_reference.tsv` prints about 438,000 CPU-hours. That figure is wall-based
  (inflated about 2x here) and sizes every dataset to one replicate, so each of 35,400 datasets pays its own
  start-up, simulation and per-task floor: a ceiling, not an estimate;
- **the two n = 10,000 cells (c00171, c00172) still do not fit a 48-hour partition**: one replicate of engine_B is
  about 106 h and of engine_A about 55 h by the reference timing (136 h before the cache). The planner stops before
  submitting and names them. Run them on a partition with longer jobs, leave them out of stage 1, or measure them
  in the smoke run first (the smoke design has two n = 10,000 cells for that).

The smoke run's `record/timing.tsv` replaces every number here (`--timing`).

**Recommendation before stage 1:** run smoke, plan stage 1 with its timing, and decide the n = 10,000 cells and
whether the time-to-event trait needs 10 replicates per dataset.
