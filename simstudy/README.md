# simstudy: the simulation study of the GWAS engine

One study, run as chained Slurm array jobs, that answers for every trait type (quantitative incl. the zero-heavy
MRD-like trait, binary, time to event), in both modes (A: ancestry-stratified then meta-analysis, or mega; B: local
ancestry, any K from 2 to 7 backgrounds):

- does each correction (saddlepoint, SPAmix, SPAmix-local, SPAGRM, GATE-style Cox variance, variance per ancestry
  group, Firth, the Cauchy combination) help where it is meant to and cost nothing where it is not, **one at a time**;
- does the **one integrated ("melded") correction** control false positives and keep power everywhere, while the
  deliberate double count fails;
- how does the engine compare with REGENIE, SAIGE, GATE, SPACox, gwasurvivr, plink2, GENESIS, GMMAT, fastGWA,
  BOLT-LMM, Tractor, Tractor-Mix and FELIX on the same data;
- do Han-Eskin RE2, MR-MEGA, or a main-effect + heterogeneity joint test on top of mega find more than fixed effect
  or mega alone without more false positives.

Simulated data only. Status: **skeleton**. `lib/`, the contract (`INTERFACES.md`) and its tests exist; `sim/`,
`engine/`, `comparators/`, `meta/`, `chain/` and `report/` are being built against the contract.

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

Checks of the shared code and the contract (seconds, any machine with R, data.table, Matrix, optparse):

```
Rscript simstudy/tests/test_lib.R
Rscript simstudy/tests/contract_test.R --self
```

Tiny end-to-end run on one machine, no Slurm (available once `chain/` is built):

```
bash simstudy/chain/submit.sh --preset tiny --backend local --workers 4 --out <a scratch folder>
```

On the cluster, from a login node (reads `~/gwas_site.sh` for partition, account, scratch and envs, as the other
jobs of this repository do):

```
bash simstudy/chain/submit.sh --preset smoke              # a few cells: checks software, measures timings
bash simstudy/chain/submit.sh --preset stage1
bash simstudy/chain/submit.sh --preset stage1 --resume    # after a failure: only what is missing
```

What comes back: `<run>/summary/*.tsv`, `<run>/plots/`, `<run>/report/REPORT.md`, `<run>/record/`.

Check any output against the contract:

```
Rscript simstudy/tests/contract_test.R --run_dir <run>
```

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
