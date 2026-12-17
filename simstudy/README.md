# simstudy: the simulation study of the GWAS engine

One study, run as chained Slurm array jobs, that answers for every trait type (quantitative incl. the zero-heavy
MRD-like trait, binary, time to event), in both modes (A: ancestry-stratified then meta-analysis, or mega; B: local
ancestry, any K from 2 to 7 backgrounds):

- does each correction (saddlepoint, SPAmix, SPAmix-local, SPAGRM, GATE-style Cox variance, variance per ancestry
  group, sandwich variance, Firth, the Cauchy combination) help where it is meant to and cost nothing where it is not, **one at a time**;
- does the **one integrated ("melded") correction** control false positives and keep power everywhere, while the
  deliberate double count fails;
- how does the engine compare with REGENIE, SAIGE, GATE, SPACox, gwasurvivr, plink2, GENESIS, GMMAT, fastGWA,
  BOLT-LMM, Tractor, Tractor-Mix and FELIX on the same data;
- do Han-Eskin RE2, MR-MEGA, or a main-effect + heterogeneity joint test on top of mega find more than fixed effect
  or mega alone without more false positives.

Simulated data only. Status: every stage runs end to end on the local backend (the `tiny5` design), and the Slurm
chain passes its dry runs and stub tests. It has not yet run on a cluster. The engines share one null-model fit per
dataset, trait and replicate (memory and a per-dataset disk cache), which cut the engines' cost by half to three
quarters. What each method id does today, which parts are still stubs, which results are expected behaviour rather
than faults (the weak time-to-event negative control, the heteroscedastic MRD-like trait, the conservative
time-to-event base with relatives, local SPAGRM on a differing background), and the cost estimates are in
`docs/methods/SIMSTUDY_STATUS.md`.

```
grid_factors.tsv --make_grid--> grid.tsv  (centre + one factor at a time + chosen interactions)
                                   |
   smoke ----> simulate ---------> analyse ----------------------> meta ------> summarise --> report
   (tests,     array:              arrays: cell x block x          array:       one job       plots,
   timing)     cell x block        {engine_A, engine_B,            cell x block               REPORT.md
                  |                 cmp_r, cmp_ext}                    |
                  v                    |                               v
           data/<cell>/b<BBB>/         v                        meta.results.tsv.gz
           haplotypes + tables   <group>.results.tsv.gz
           (4 traits x reps)     <group>.calls.tsv
                                 one row per variant x test, status always recorded

   every task: done marker + run-record row; a resubmitted chain runs only what is missing
```

## Run it

Every box runs from a login node, in the repository's top folder, with bash. The chain reads `~/gwas_site.sh`, as
the other jobs of this repository do. That file is yours and stays out of git. It must set `SLURM_PARTITION`,
`SLURM_ACCOUNT`, `GWAS_SCRATCH`, `GWAS_ENVS_DIR` and `GWAS_CONDA_MODULE`, and it may set `MAIL_USER`. The chain
stops and names any of these that is missing.

**1. Environments (once).** R runs in `gwas-r`, the environment the rest of the pipeline uses. The comparators run in
two more environments under `$GWAS_ENVS_DIR`, built from the files in `envs/`:

```bash
source ~/gwas_site.sh
if [ -n "${GWAS_CONDA_MODULE:-}" ]; then module load "$GWAS_CONDA_MODULE"; fi   # empty: conda is already on PATH
command -v conda || echo "STOP: conda is not on PATH; set GWAS_CONDA_MODULE in ~/gwas_site.sh"
conda env create -p "$GWAS_ENVS_DIR/simstudy-comparators"   -f envs/simstudy-comparators.yml
conda env create -p "$GWAS_ENVS_DIR/simstudy-comparators-r" -f envs/simstudy-comparators-r.yml
"$GWAS_ENVS_DIR/simstudy-comparators-r/bin/Rscript" -e 'install.packages("GMMAT", repos = "https://cloud.r-project.org")'
"$GWAS_ENVS_DIR/simstudy-comparators-r/bin/Rscript" -e 'remotes::install_github("WenjianBI/SPACox")'
```

- Any tool you skip is recorded as `not_installed` for each of its methods. Nothing is dropped silently.
- Tools that are not on conda (Tractor, Tractor-Mix, GATE, FELIX, the SAIGE step scripts) are listed in
  `comparators/README.md`. Point the wrappers at them in `~/gwas_site.sh`. Use `SS_TOOL_<NAME>=<path>` for a
  program and `SS_ENV_<GROUP>=<env name>` to give a method group another environment.

**2. Quick checks (minutes, no jobs).**

```bash
Rscript simstudy/tests/test_lib.R
Rscript simstudy/tests/contract_test.R --self
bash simstudy/chain/submit_chain.sh --preset smoke --dry-run
```

You should see `0 failed` from both tests. The dry run should print a job graph that ends in `collect`, plus the
number of array tasks it would queue. It submits nothing.

**3. Smoke run.** This runs a few full-size cells. It checks every installed tool and measures how long each task
takes. Slurm mails you when the last job ends.

```bash
bash simstudy/chain/submit_chain.sh --preset smoke
```

The run's folder is printed as `Run directory: ...`. Keep that path.

**4. Check the smoke run.** Run these when its mail arrives:

```bash
RUN=<the smoke run directory>
bash simstudy/chain/status.sh "$RUN"
cat "$RUN/record/failures.tsv"
Rscript simstudy/tests/contract_test.R --run_dir "$RUN"
```

You should see every stage `done`, no rows in `failures.tsv` other than ones marked as expected in
`docs/methods/SIMSTUDY_STATUS.md`, and `0 failed` from the contract test.

**5. Stage 1.** Only run this if step 4 was clean. The smoke timings set each array's time, memory and block size:

```bash
SMOKE=<the smoke run directory>
bash simstudy/chain/submit_chain.sh --preset stage1 --timing "$SMOKE/record/timing.tsv" --dry-run
```

Read the planned task count and CPU-hours. If they fit your allocation, submit. The planner reads the partition's
time and memory limits and stops, naming the cells, when one replicate of a task cannot fit (the two n = 10,000
cells of stage 1 need more than 48 hours per replicate by the reference timing):

```bash
bash simstudy/chain/submit_chain.sh --preset stage1 --timing "$SMOKE/record/timing.tsv"
```

**6. After a failure, or a stop at the submit limit.** Resubmit the same run. Only tasks without a valid done marker
run again:

```bash
bash simstudy/chain/submit_chain.sh --resume --out <run directory>
```

What comes back: `<run>/summary/*.tsv`, `<run>/plots/*.png`, `<run>/report/REPORT.md` and `<run>/record/`, which holds
the jobs, timings, failures and software versions.

**Without Slurm (one machine, about 15 to 20 minutes on 4 cores).** The `tiny5` design runs five small cells through every
stage:

```bash
bash simstudy/chain/submit_chain.sh --preset tiny5 --backend local --workers 4 --out <a scratch folder>
```

What works today, and what is still a stub, is listed in `docs/methods/SIMSTUDY_STATUS.md`.

## Layout

| folder | what |
|---|---|
| `lib/` | shared helpers: dataset reader / writer, result table, method registry and runner, grid, seeds, done markers |
| `tests/` | `test_lib.R`, `contract_test.R`, the toy fixture dataset |
| `sim/` | the simulator |
| `engine/` | the integrated engine with its `features` argument |
| `comparators/`, `meta/` | one wrapper per comparator; the meta-analysis layer |
| `chain/` | grid generator, stage drivers, Slurm and local backends, run record, resume |
| `report/` | summary tables, plots, write-up |

`INTERFACES.md` is the contract between them.
