# simstudy/chain: the grid generator and the chained, parallel driver

One command plans the simulation study and runs it as a chain of dependent jobs: on a Slurm cluster as array
jobs, or on one machine through `xargs -P`. Both backends run the same script for a task (`stage.sh`).
The contract is `../INTERFACES.md` sections 2, 5 and 6.

## Run it

```bash
# 1. timing run on the cluster: a few full-size cells, software check, seconds and memory per task
bash simstudy/chain/submit_chain.sh --preset smoke

# 2. the study, with block sizes and --time / --mem taken from the timing run
bash simstudy/chain/submit_chain.sh --preset stage1 --timing <smoke run>/record/timing.tsv

# where it stands; after a failure, only what is missing
bash simstudy/chain/status.sh <run dir>
bash simstudy/chain/submit_chain.sh --resume --out <run dir>

# look before submitting: every sbatch line, nothing created, nothing submitted
bash simstudy/chain/submit_chain.sh --preset stage1 --dry-run

# the whole chain on this machine (the tiny design takes minutes)
bash simstudy/chain/submit_chain.sh --preset tiny --backend local --workers 4 --out <scratch folder>
```

- `submit_chain.sh` and `submit.sh` are the same program (`submit.sh --help` lists every option).
- Options may be written with hyphens or underscores (`--dry-run`, `--dry_run`).
- Slurm settings come from `~/gwas_site.sh` (`SLURM_PARTITION`, `SLURM_ACCOUNT`, `GWAS_SCRATCH`, `GWAS_ENVS_DIR`,
  `GWAS_CONDA_MODULE`), read as `slurm/submit_tte_sims.sh` reads them. Nothing about a site is in this folder.

## The chain

| # | Stage | Tasks | Waits for | Cores |
|---|---|---|---|---|
| 0 | `smoke` | one job: the shared tests, and the `tiny` design end to end | - | 4 (local workers) |
| 1 | `simulate` | array, cell x replicate block | `afterok` smoke | 1 |
| 2 | `analyse` | one array per method group, same task order | `aftercorr` simulate (task i waits for dataset i) | 1; `cmp_ext` 4 |
| 3 | `meta` | array, same task order | `aftercorr` every analyse array | 1 |
| 4 | `summarise` | one job | `afterany` every array (runs after failures too) | 2 |
| 5 | `report` | one job: plots, `REPORT.md` | `afterok` summarise | 1 |
| 6 | `collect` | one job, the last | `afterany` every job; mails END / FAIL | 1 |

- **Method groups** (`lib/registry.tsv`): `engine_A`, `engine_B`, `cmp_r`, `cmp_ext`. One task opens its dataset
  once and runs every method of its group on every trait and replicate. Comparators are grouped by environment:
  `cmp_r` (R packages) and `cmp_ext` (programs with their own threads).
- **Threads**: BLAS / OpenMP are pinned to the task's cores. Only `cmp_ext` has more than one.
  Parallelism is across tasks.
- **Arrays** are throttled (`%SS_THROTTLE`, default 50) and split identically at the site's `MaxArraySize`, so
  `aftercorr` still pairs task i with task i.
- **Submit limit**: the per-user limit is read with `sacctmgr` before anything is submitted. If the run does not
  fit, the script stops and prints the `--max_tasks` value that does.
- **Mail**: only the last job (`collect`) mails.

## Files

| File | What |
|---|---|
| `submit.sh`, `submit_chain.sh` | the one command: site file, code snapshot, plan, submit (Slurm) or run (local) |
| `stage.sh` | one task of one stage: environment, threads, already done?, run, record, done marker |
| `status.sh` | done / running / failed / pending per stage, CPU-hours left |
| `make_grid.R` | the cell grid of a design (`--preset` or `--design`, `--list` for counts only) |
| `plan.R` | the task lists, the block size from measured times, what is still to do |
| `run_analyse.R`, `run_meta.R` | one analyse task; the meta layer of one dataset |
| `run_record.R` | task records, done markers, status, failure table, timing table, software table |
| `chain_lib.R` | shared helpers of the R scripts above |
| `designs/*.tsv` | `tiny`, `tiny5`, `smoke`, `stage1`, `stage2`, `full` |
| `interactions.tsv`, `specials.tsv` | pairs of factors to cross; special cells (controls, planted faults, FELIX design) |
| `resources.tsv` | cores, memory, time, environment per stage and method group |
| `smoke_tests.sh`, `rusage.py` | the shared tests as the smoke job runs them; peak memory where GNU time is missing |

## Designs

A design is a small key / value table. It rescales the study and picks cells; it never moves the centre of a
scientific factor (those are in `lib/grid_factors.tsv`).

| Key | Values |
|---|---|
| `set.<factor>` | a new value for `n`, `m_null`, `m_bg`, `n_blocks`, `reps_per_block` or `seed` only |
| `oat` | `all`, `none`, or `factor[:step|step],factor...`: the one-factor-at-a-time cells |
| `interactions` | `all`, `none`, `stage1`, `only:stage2`, or ids of `interactions.tsv` |
| `specials` | the same, for `specials.tsv` |
| `sweeps` | `none`, or the cell kinds (`centre`, `special`, ...) that also run the rule-cutoff sweeps |
| `keep_data` | `yes` or `no` (`no`: a block's haplotype files are deleted once it is analysed) |
| `smoke_tiny` | `yes` or `no`: whether the smoke job also runs the `tiny` design end to end |
| `size_blocks` | `yes` (default) or `no`: whether `--timing` may reset replicates per dataset to `--target_min` (`smoke`: `no`) |
| `timing` | `none` (default) or a timing table in `chain/` for the estimates when no `--timing` is given (`smoke` and `stage1`: `timing_reference.tsv`) |

Cell counts (`Rscript simstudy/chain/make_grid.R --preset <name> --list`):

| Design | Cells | Datasets | What for |
|---|---|---|---|
| `tiny` | 4 | 8 | tests; every stage runs and fits the next. Its numbers mean nothing |
| `tiny5` | 5 | 10 | tiny plus a K = 5 cell of 600 people (four or more strata, so the meta layer and MR-MEGA run) |
| `smoke` | 6 | 6 | timing: full-size cells, one dataset each, two replicates |
| `stage1` | 177 | 3,540 | the main study: centre 1, one factor at a time 97, interactions 66, special 13 (the four F08c frailty-misfit cells among them) |
| `stage2` | 28 | 560 | what stage 2 adds: the centre, 26 interaction cells, 1 special cell |
| `full` | 204 | 4,080 | stage 1 and stage 2 together |

Datasets are counted at the design's own block size (20 per cell). One dataset is 6 array tasks: simulate,
four analyse groups, meta. `--timing` changes the block size, so these counts change with it.

## Block size from the timing run

With `--timing <record/timing.tsv>`:

- For each cell, replicates per dataset are set so that the slowest analysis task lasts about `--target_min`
  minutes (default 30; 20 to 40 is the intended range).
- The number of datasets follows, so the cell keeps at least the replicates the design asked for.
  `--min_blocks` (default 5) keeps several independent genotype draws per cell.
- Each array's `--time` is twice the longest estimate plus 10 minutes; `--mem` is 1.5 times the largest
  estimated peak (in 500 MB steps), both never more than the partition allows (below).
- A cell that also runs the rule-cutoff sweeps (the centre and the special cells in `stage1`) is counted
  longer: (method calls + sweep calls) / method calls of its method group, about 4.4 for the engine groups.
  This assumes a sweep call costs what the method's own call costs; the timing run has no sweeps.
- The choice per cell is written to `record/block_sizing.tsv`.
- Without `--timing`, the design's block size is kept. The estimates then come from the design's reference
  timing (`timing` key; the `smoke` and `stage1` designs have one) or else from the defaults of `resources.tsv`, and the log
  says which: "scaled from the reference timing ..." or "DEFAULT times of chain/resources.tsv, not measured".

### The cost model (`ch_estimate()` in `chain_lib.R`)

From the measured task of the same stage and method group nearest in people and backgrounds (n0, m0, reps0):

    seconds     = wall0 x (n / n0)^n_exp x (m / m0)^m_exp x reps / reps0    (at least 20 s)
    CPU seconds = cpu0  x the same factors                                   (at least 20 s)
    memory      = peak0 + mem_mb_per_1k x (n - n0) / 1000   (only when n > n0)

- The wall estimate (`est_sec` of `tasks/<stage>.tsv`) sets the `--time` request, so a job is not killed. The
  CPU estimate (`est_cpu_sec`: user + system time of the whole task, all its threads, as `getrusage` counts it)
  is what the CPU-hour totals add up: the planner's log line, `record/cost.tsv` (per stage and method group,
  with the wall-based core-hours beside it) and `status.sh`. A timing row without `cpu_sec`, or a stage with
  no measurement, counts wall x cores.
- Both are linear in replicates: one dataset of 10 replicates costs what 10 datasets of one replicate cost,
  apart from the 20 s floor and the simulate task each extra dataset adds. Splitting a cell into more datasets
  does not inflate the total; wall seconds measured on a shared machine do (below).

- `m` is all variants for `simulate`, the tested ones for `analyse` and `meta`.
- Memory is a fixed part plus a per-person part. It does not grow with variants: the simulator, the engines
  and the meta layer stream variants in blocks.
- `n_exp` and `mem_mb_per_1k` are fitted from the timing table when it has two or more sample sizes of at least
  1,000 people, a factor 2 or more apart (log-log slope, kept within 0.5 to 3; a line through the peaks).
  Otherwise they, and always `m_exp`, are the stage's columns of `resources.tsv`.
- A cell of 1,000 people or more is scaled from a measurement of 1,000 or more when the table has one: small
  runs are dominated by start-up.
- `resources.tsv` defaults: engines `n_exp` 1.85, `m_exp` 0.5; `cmp_r` 1.5, `cmp_ext` 1.2; `simulate` and
  `meta` 1 and 1. They are rough: a site's own smoke run (`--timing <smoke run>/record/timing.tsv`) replaces
  them.
- **The engines' 1.85 predates the null cache and is not validated.** It was chosen so that an n 1,200
  measurement scaled to the 35 to 43 h measured for one n 10,000 smoke task of two replicates, and both of
  those measurements were taken before the engines cached their null-model fits. The cache removes most of the
  null fit, the part that grows fastest with n, so the exponent after the cache is probably lower; the reference
  timing cannot fit it (only one of its sample sizes is 1,000 or more). A small
  re-measurement after the cache (17 Dec, at 93e3f12: the centre cell at n 1,000 and 2,000, 80 tested variants,
  one replicate, through the chain; `record/timing.tsv` of that run) gave CPU exponents of 1.26 for engine_A
  (166 -> 397 CPU s) and 1.38 for engine_B (294 -> 764 CPU s); wall 1.33 and 1.54 on a loaded machine. With so few
  variants the null fit weighs more than it will in a real cell, so these are if anything high. The default is
  left at 1.85 (one probe, one replicate) and the estimates from it are on the high side; a smoke run's timing,
  which has two sample sizes of 1,000 or more, fits the exponent itself.

### Partition limits

`submit.sh` reads the partition's limits and the planner never asks for more:

- time per job: `sinfo -h -p $SLURM_PARTITION -o %l`; memory per job: `MaxMemPerNode` of
  `scontrol show partition`, else the largest node of `sinfo -o %m`. `SLURM_MAX_TIME` (minutes, `H:MM:SS`,
  `D-HH:MM:SS`) and `SLURM_MAX_MEM_MB` in `~/gwas_site.sh` replace them. If `sinfo` fails, it stops.
- At planning, a cell whose task would ask for more time than the limit gets fewer replicates per dataset and
  more datasets (the same replicates in all; `record/block_sizing.tsv`, column `limited_by`).
- A cell where ONE replicate of some task does not fit (estimate x 1.25 + 10 min over the time limit, or
  estimate x 1.1 over the memory) stops the run before anything is submitted. The message names each such
  cell, its people and backgrounds, the method group and the estimate.
- At submission each array's request is lowered to the limit when its estimate fits with that margin. A fixed
  `SS_TIME_<STAGE>` / `SS_MEM_<STAGE>` above the limit stops it; a default time or memory (nothing measured) is
  lowered to the limit with a NOTE.

### The reference timing (`timing_reference.tsv`)

The `smoke` design plans with it, so its CPU-hour estimate and its requests are scaled from measurements and
not from the defaults. It holds the record/timing.tsv rows of a `tiny5` run (n 300 and 600, commit b62d5e8)
and of one probe dataset at n 1,200 (150 tested variants, two replicates; simulate and the two engine groups
measured at a076ece, the comparator and meta rows kept from 5b2a0c8, which the null cache does not touch). All
rows are from after the engines began caching their null-model fits, on one shared machine: wall seconds there
ran 1.9 to 2.5 times the CPU seconds because other work shared the cores. The CPU-hour totals are scaled from
its CPU seconds; the `--time` requests and the partition check from its wall seconds, so they are on the safe
(high) side. The `stage1` design plans with it too. It is not your site's: replace it with a newer
`record/timing.tsv`, or plan with `--timing`.

## Checkpoints and resume

- A task writes its done marker last. The marker lists the task's files with their sizes and carries a hash of
  the task's inputs (the cell's factor values, the methods, the traits, the registry, the sweeps).
- A task that finds itself done exits 0 at once. `--resume` submits only tasks without a valid marker.
- Changing a cell's factors, the methods or the traits changes the hash, so that task runs again.
- `--resume` is refused while a job of the run is still queued or running, and when `squeue` fails.
- `summarise`, `report` and `collect` run again on every submission (their inputs grew).

## Run record (`<run>/record/`)

| File | What |
|---|---|
| `run.tsv` | run id, code commit and whether the tree was clean, grid and registry hashes, seed, backend |
| `software.tsv`, `software.smoke.tsv` | every R package and program the registry needs: installed or not, version, path |
| `applicability.tsv` | method x trait: `ok`, `not_applicable` or `not_installed` on this machine |
| `tasks/<stage>/<task>.tsv` | node, job id, array task, start, end, wall and CPU seconds, peak memory, exit, seed, env |
| `JOBS` | one line per submitted job: stage, job id, array range, dependency |
| `failures.tsv` | written by `collect`: every task not done, its state, exit status and the last line of its log |
| `timing.tsv` | written by `collect`: wall time and peak memory per task; the input of `--timing` |
| `status.tsv`, `contract_check.txt` | counts per stage; the contract check of the grid and the summary tables |

## Environments

- Every job activates R with `<run>/code/bin/activate_env.sh gwas-r`.
- `cmp_r` uses `simstudy-comparators-r` when it exists under `GWAS_ENVS_DIR`, else `gwas-r`.
- The `bin/` of `simstudy-comparators` is added to `PATH` for the comparator groups, the smoke job and `meta`.
- A program that is in no environment is recorded as `not_installed` for its methods. Nothing is skipped silently.
- `SS_ENV_<GROUP>` names another env; `SS_TOOL_<NAME>` gives a program's path.

## Tests

```bash
bash simstudy/tests/chain/run_tests.sh            # everything
bash simstudy/tests/chain/run_tests.sh --only dry # unit | cli | dry | slurm | local
```

- `sbatch`, `squeue`, `sacctmgr`, `scontrol` and `sacct` are stub scripts put on `PATH`. No job is submitted.
- The other builders' entry points are replaced by small stand-ins (`tests/chain/stubs/code`), so the tests
  check the chain and nothing else.
- The `slurm` part runs every recorded job here under Slurm's `afterok` / `aftercorr` / `afterany` rules, with
  a planted failure, then `--resume`.
