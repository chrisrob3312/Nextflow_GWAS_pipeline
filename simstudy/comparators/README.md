# simstudy/comparators: the published tools, run on the study's simulated datasets

One file per tool, one function `ss_cmp_<name>(ds, trait, mode, args)` per file, registered in `lib/registry.tsv`
as `cmp.<name>.strat` / `cmp.<name>.mega` (mode A, `args$pooling`) or `cmp.<name>.la` (mode B). The only caller is
the runner, `ss_run_method()` (INTERFACES.md section 3).

- `common.R`: what every wrapper shares: the availability probes, the converters from a dataset to tool inputs (written
  once per dataset under `args$cache_dir` and reused by every tool, trait and replicate), the stratum driver, parsing helpers.
- `probe.R`: `Rscript simstudy/comparators/probe.R [--out probe.tsv] [--matrix]` prints which tools this machine has
  (path, version, and the reason for each one that is missing).
- `stubs/FELIX/`: an empty marker R package (see "Contract notes").

A tool that is not installed is never skipped silently: the runner records `not_installed` (its `requires` check) and
the wrapper itself returns `ss_status("not_installed", <the probe's reason>)` when the runner's check passed but the
tool does not start. A trait a tool has no model for is `not_applicable`. A stratum that is too small
(`min_n` 30, `min_events` 5) or where the tool failed gets ONE `*` row for that stratum with the reason.

## How to run

```bash
Rscript simstudy/comparators/probe.R --matrix                 # what is installed; method x trait matrix
Rscript simstudy/tests/cmp/test_parsers.R                     # every parser on canned output (no tool needed)
Rscript simstudy/tests/cmp/test_convert.R                     # converters, cache, stratum driver, probes
Rscript simstudy/tests/cmp/test_meta.R                        # the meta layer's formulas
Rscript simstudy/tests/cmp/test_real_tools.R                  # REALLY runs every installed tool; skips the others by name
```
```r
source("simstudy/lib/ss_lib.R")                               # with SS_ROOT set, or from a script under simstudy/
ds <- ss_open_dataset("<run>/data/c00001/b001")
r  <- ss_run_method("cmp.regenie.mega", ds, "tte", rep = 1, args = list(cache_dir = "<job scratch>/cmp_cache", threads = 4))
r$call; r$results
```

Programs are found on `PATH` or through `SS_TOOL_<NAME>` (upper case, other characters as `_`): `SS_TOOL_REGENIE`,
`SS_TOOL_GCTA64`, `SS_TOOL_BOLT`, `SS_TOOL_PLINK2`, `SS_TOOL_MR_MEGA`, `SS_TOOL_STEP1_FITNULLGLMM_R`,
`SS_TOOL_STEP2_SPATESTS_R` (SAIGE), `SS_TOOL_RUN_TRACTOR_PY` (the path of Tractor's `run_tractor.R`),
`SS_TOOL_TRACTORMIX_SCORE_R`, `SS_TOOL_FELIXLA`, `SS_TOOL_FELIX_STEP1`, `SS_TOOL_FELIX_STEP2`, or `SS_FELIX_PREFIX`
(a launcher such as `pixi run --manifest-path <felix>/pixi.toml`).

Arguments every wrapper understands: `pooling`, `cache_dir`, `threads`, `variants` (ids or row numbers; default the
null + causal variants), `min_n`, `min_events`. Tool-specific ones are in each file's header (`dosage`, `mac_min`,
`firth_p`, `spa_cutoff`, `rint`, `sparse_grm`, `ac_threshold`, `haplotype_p`).

## Conventions

- REF = `G`, ALT = `A`; every effect is reported for ALT. A tool that reports another allele is turned round
  (`cmp_orient()`), and a result row with an unknown allele stops the call.
- Genotypes: hard calls as a PLINK 1 fileset (`cmp_plink()`), dosages as a PLINK 2 fileset where a tool reads them and
  `args$dosage` is set (`cmp_pgen_dosage()`, plink2 and REGENIE). `rule_other` says `input=hardcall|dosage`.
- Covariates: `ss_covariates(ds)`; a pooled (mega) analysis adds ancestry-group indicators; constant and collinear
  columns of a stratum are dropped and counted.
- Relatedness: the dataset's pedigree GRM (2 x kinship) for the tools that take one (GENESIS, GMMAT, Tractor-Mix,
  fastGWA, SAIGE / FELIX with `sparse_grm`); the tools that fit their own (REGENIE, SAIGE, GATE, BOLT) get the
  background markers. plink2, SPACox, gwasurvivr and Tractor have no relatedness term: they run anyway in cells with
  families and are expected to fail there.
- Mode B test names: Tractor / Tractor-Mix / FELIX `anc<k>` are the contract's `anc1..K` (Tractor counts from 0).

## Applicability and what was really executed

"run here" = executed for real on a toy dataset on the machine the code was written on (tests/cmp/test_real_tools.R,
which also compares the numbers with R's own `lm` / `glm` or with plink2). "canned" = only the parser was tested, on a
table with the tool's documented layout; the command line was written from the tool's documentation and never started.

| tool (ids) | quant, mrd | binary | tte | relatives | status | version run |
|---|---|---|---|---|---|---|
| plink2 --glm (`cmp.plink2.*`) | linear | logistic, firth-fallback | not_applicable | none | run here; equals `lm` / `glm` | v2.00a6 |
| REGENIE (`cmp.regenie.*`) | --qt | --bt --firth --approx | --t2e when `--help` lists it (>= 4.0), else not_applicable | whole-genome model | run here (all three; hard calls and dosage) | v4.1 |
| GCTA fastGWA (`cmp.fastgwa.*`) | --fastGWA-mlm (--fastGWA-lr without relatives) | --fastGWA-mlm-binary | not_applicable | sparse GRM | run here | 1.94.1 |
| Tractor (`cmp.tractor.la`) | linear | logistic | not_applicable | none | run here (`scripts/run_tractor.R`, master); equals `lm` | 1.4 line |
| MR-MEGA (`meta.mrmega`) | - | - | - | - | run here | 0.2 |
| SAIGE (`cmp.saige.*`) | yes | yes | not_applicable (GATE) | own GRM / sparse | canned | - |
| GATE (`cmp.gate.*`) | not_applicable | not_applicable | yes | own GRM | canned (parser shared with SAIGE) | - |
| SPACox (`cmp.spacox.*`) | not_applicable | not_applicable | yes, through `bin/run_spacox.R` | none | canned | - |
| gwasurvivr (`cmp.gwasurvivr.*`) | not_applicable | not_applicable | yes | none | canned | - |
| GENESIS (`cmp.genesis.*`) | Score | Score.SPA | not_applicable | pedigree GRM | canned | - |
| GMMAT (`cmp.gmmat.*`) | glmm.score | glmm.score | not_applicable | pedigree GRM | canned | - |
| BOLT-LMM (`cmp.bolt.*`) | --lmm | not_applicable | not_applicable | own model | canned | - |
| Tractor-Mix (`cmp.tractormix.la`) | yes | yes | not_applicable | pedigree GRM (GMMAT null) | canned | - |
| FELIX (`cmp.felix.la`) | yes | yes | not_applicable (FELIX has none) | sparse GRM with relatives | canned (the layout of FELIX's own example output) | - |

### unverified_flags

Options or file layouts that could not be checked against the program or its source here. Check them on the first
real run of that tool; the wrapper fails loudly (never a silent wrong table) if one is off.

| tool | what is unverified | why it matters |
|---|---|---|
| BOLT-LMM | every option: `--bfile --phenoFile --phenoCol --covarFile --qCovarCol --modelSnps --lmm --LDscoresUseChip --statsFile --numThreads`, written from the manual as remembered; the program was not available | the command may be refused; BOLT also warns below 5,000 people and may refuse small strata |
| gwasurvivr | whether `bed.file` takes the `.bed` name or the prefix in the installed version; the header of `<out>.coxph` (parser expects `RSID A1 PVALUE COEF SE.COEF`, optional `N N.EVENT SAMP_MAF`) | the parser stops and names the missing column |
| GATE | the result columns (assumed SAIGE < 1.0 layout: `SNPID Allele2 BETA SE p.value p.value.NA Is.SPA.converge N`); `SPAGMMATtest()` argument names were read from GATE's `extdata/step2_SPAtests.R` | parser stops on a missing column |
| GENESIS | that `GWASTools::MatrixGenotypeReader` accepts the integer `scanID` used (the people's row numbers) | `fitNullModel` / `assocTestSingle` argument names were read from the package source |
| GMMAT | the column names of `glmm.score()`'s PLINK-input result (`SNP N AF SCORE VAR PVAL` expected) | parser stops on a missing column |
| Tractor-Mix | the spelling of the `AC_count<k>` / `include_anc<k>` columns (they only feed `mac` and `rule_other`) | the tests themselves are read from `Chi2 P Eff_anc<k> SE_anc<k> Pval_anc<k>`, as in `TractorMix.score.R` |
| Tractor | the old `run_tractor.py` route (`--hapdose --phe --method --out`): only `run_tractor.R` was run | used only when the configured script does not end in `.R` |
| SAIGE | step 1 / step 2 options were read from SAIGE's `extdata/step1_fitNULLGLMM.R` / `step2_SPAtests.R` (1.x) but never started | - |
| FELIX | commands follow FELIX's `tutorial/README.md` sections 6-8 literally; not started (FELIX is not built here) | `--chrom` is required: the tested variants are written on one chromosome (`chr1`) for it |
| SPACox | `bin/run_spacox.R` is the pipeline's own runner; SPACox itself is not installed here | - |

## Install routes

`envs/simstudy-comparators.yml` (programs) and `envs/simstudy-comparators-r.yml` (R packages) cover what conda-forge
and bioconda carry; both were solved with `micromamba create --dry-run` on 2026-12-16 (one combined env does NOT
solve). They were not installed on the machine the code was written on (its disk was full): the tools "run here"
were fetched as single binaries.

| tool | route | source |
|---|---|---|
| REGENIE 4.1 | `envs/simstudy-comparators.yml` | bioconda `regenie`; or the static binary of the GitHub release (rgcgithub/regenie) |
| GCTA 1.94.1 (fastGWA) | `envs/simstudy-comparators.yml` | bioconda `gcta` |
| BOLT-LMM 2.5 | `envs/simstudy-comparators.yml` | bioconda `bolt-lmm` |
| MR-MEGA 0.2 | `envs/simstudy-comparators.yml` (or the pipeline's `envs/mrmega.yml`) | bioconda `mr-mega` |
| plink2, bgzip, tabix | `envs/simstudy-comparators.yml` | bioconda `plink2`, `htslib` |
| SAIGE 1.3.1 | `envs/simstudy-comparators-r.yml`; put its `extdata/step1_fitNULLGLMM.R` and `step2_SPAtests.R` on PATH or in `SS_TOOL_STEP1_FITNULLGLMM_R` / `SS_TOOL_STEP2_SPATESTS_R` | bioconda `r-saige`; or the container `wzhou88/saige` |
| GENESIS 2.36, GWASTools | `envs/simstudy-comparators-r.yml` | bioconda `bioconductor-genesis`, `bioconductor-gwastools` |
| gwasurvivr 1.24 | `envs/simstudy-comparators-r.yml` | bioconda `bioconductor-gwasurvivr` |
| GMMAT | by hand in the R env: `install.packages("GMMAT")` | CRAN (not on conda-forge / bioconda) |
| SPACox | by hand: `remotes::install_github("WenjianBI/SPACox")` | GitHub WenjianBI/SPACox (not on CRAN or conda) |
| GATE | container, or by hand: `remotes::install_github("weizhou0/GATE")` (compiles C++; needs the SAIGE build chain) | GitHub weizhou0/GATE; container `wzhou88/saige.survival:0.44.1` |
| Tractor | clone, then `SS_TOOL_RUN_TRACTOR_PY=<clone>/scripts/run_tractor.R` (needs R packages optparse, data.table, R.utils, dplyr, doParallel: in the R env) | GitHub Atkinson-Lab/Tractor |
| Tractor-Mix | clone, then `SS_TOOL_TRACTORMIX_SCORE_R=<clone>/TractorMix.score.R` (needs GMMAT, abind, doParallel) | GitHub Atkinson-Lab/Tractor-Mix |
| FELIX | its own environment: container `lhu1/felix` (Docker / Singularity / Apptainer) or `pixi run setup` in a clone; then `SS_FELIX_PREFIX` or `SS_TOOL_FELIXLA` + `SS_TOOL_FELIX_STEP1` + `SS_TOOL_FELIX_STEP2`, and `R CMD INSTALL simstudy/comparators/stubs/FELIX` | FELIX's repository (tutorial/README.md section 2) |

FELIX and SAIGE both install an R package named `SAIGE` and both ship `step1_fitNULLGLMM.R` / `step2_SPAtests.R`:
keep them in separate environments and point the wrappers at each explicitly (the SAIGE probe says which one it found).

## Contract notes (INTERFACES.md is not edited here; these are the workarounds)

1. `cmp.felix.la` requires `R:FELIX`, but FELIX installs as the R package `SAIGE`. Workaround: the empty marker package
   `stubs/FELIX` (install it only where FELIX is), and the wrapper probes the real programs.
2. `cmp.tractor.la` requires `bin:run_tractor.py`; Tractor now ships `scripts/run_tractor.R`. Workaround: set
   `SS_TOOL_RUN_TRACTOR_PY` to the R script; the wrapper runs it with Rscript.
3. `bin:step1_fitNULLGLMM.R` / `bin:step2_SPAtests.R` are also the names of FELIX's and GATE's scripts. The SAIGE probe
   reports `scripts=felix_fork` when it finds FELIX's.
4. fastGWA needs at least 2,000 variants in the genotype file for its tuning step; the wrapper gives it all variants
   and keeps the tested ones. A dataset with fewer than 2,000 variants is `not_applicable` for the binary model.
5. GATE (`R:GATE`) also needs `bgzip` and `tabix`; the probe checks them.
6. Tests live in `simstudy/tests/cmp/` (the task's instruction), not in `comparators/tests/` (INTERFACES.md section 7).
