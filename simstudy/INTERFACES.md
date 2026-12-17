# simstudy: the interfaces

This file is the contract. Five builders code against it in parallel without talking to each other; if two of them
read it the same way, their code fits together. The vocabulary lives in `lib/constants.R`, the method list in
`lib/registry.tsv`, the grid factors in `lib/grid_factors.tsv`; where this text and those files disagree, the files
win and this text is the bug. `Rscript simstudy/tests/contract_test.R` checks any output against it.

**Do not edit `simstudy/lib/`, `simstudy/tests/contract_test.R`, `simstudy/tests/fixture.R` or this file in a builder
branch.** If the contract is wrong, say so in your report and work around it in your own folder.

## 0. Conventions

- **Start of every R file that is run as a script**

  ```r
  here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
  SS_ROOT <- normalizePath(file.path(here, ".."))            # the simstudy/ folder
  source(file.path(SS_ROOT, "lib", "ss_lib.R"))              # defines SS_REPO (the repository) too
  ```

  A file that only defines functions (a method file the runner sources) sources nothing from `lib/`: it is already
  loaded. It may `source(file.path(SS_REPO, "bin", "tractor_model.R"))` and other `bin/` files.
- **Functions take their parameters as arguments.** A script is a thin `ss_parse_args()` wrapper around a function of
  the same name. No function reads a settings file or the environment for a statistical setting.
- **Options**: long, with underscores (`--run_dir`), as `bin/*.R`. Every script answers `--help`, stops on an unknown
  option, a stray argument or a missing required option (`ss_parse_args(option_list, description, required)`).
- **Failing**: `ss_stop("...")` (message on stderr, non-zero exit). Never `try(..., silent = TRUE)` around a result,
  never a default in place of a missing input. A method that cannot run returns `ss_status()` (section 3.1).
- **Logging**: `ss_log("...")`, `ss_warn("...")`: one line on stderr, `[time] LEVEL message`.
- **Writing**: `ss_fwrite(dt, path)` / `ss_atomic(path, writer)`: temporary name, then rename. Tab-separated, `NA`
  for missing, no quotes; `.gz` when the name ends so.
- **Seeds**: `ss_seed(base, cell_index, block, stream)`; `cell_index` = the cell's row number in `grid.tsv`.
  Streams: 1 samples and genotypes, 2 phenotypes, 3 analysis methods. A dataset is a pure function of
  (grid row, block): deleting it and simulating it again gives the same bytes.
- **Threads**: one BLAS / OpenMP thread per R process (the stage script exports the eight `*_NUM_THREADS=1`
  variables, as `bin/slurm_utils.sh single_threaded_math_libs`). Only external programs of group `cmp_ext` get more
  (`args$threads`).
- **Vectorise**: whole-matrix arithmetic over a block of variants. No per-variant R loop where a matrix form exists.
- **Public repository**: no cluster name or path, no user name, no real count. Site specifics come from
  `~/gwas_site.sh` and `SS_TOOL_<NAME>` variables at run time.
- **Software**: `ss_find_tool("regenie")` (the variable `SS_TOOL_REGENIE`, then `PATH`), `ss_has_pkg("GENESIS")`.
  Never a hard-coded path.

## 1. The simulated dataset (one cell x one replicate block)

**Format choice.** Per-haplotype bytes in a flat file plus small tab-separated tables. One byte holds a haplotype's
allele *and* its local-ancestry background, so any block of variants is one `seek` + one `readBin` into an integer
array, with base R only: no package, no decompression, no per-variant parsing. `.pgen` cannot carry local ancestry
and R cannot read it without a package this machine lacks; `.rds` cannot be read in part. A comparator that needs
PLINK, BGEN or Tractor files writes them itself from the reader, under its `args$tmpdir`
(`bin/spagrm.R write_plink_bed()` already writes a `.bed`).

Folder `<run>/data/<cell_id>/b<BBB>/` (`ss_data_dir(run, cell_id, block)`); read-only for every analysis.

| file | content |
|---|---|
| `dataset.meta.tsv` | `key`, `value`. Required keys: `format_version` (1), `cell_id`, `block`, `seed`, `n`, `m`, `K`, `anc_labels` (K labels, comma-separated, background order), `groups` (the ancestry-group labels of mode A), `reps`, `traits` (`quant,mrd,binary,tte`), `covariates` (column names in `samples.tsv`), `dosage_noise`, `la_error`, `generator`. The simulator also copies every grid column as `grid.<name>`. |
| `samples.tsv` | one row per person, the sample order of every other file. `iid`, `fid`, `pid`, `mid` (father, mother: an `iid` of the dataset or `0`), `sex` (1, 2), `group` (ancestry group for mode A: one of `groups`), `in_family` (0/1), `fam_type`, `q_1..q_K` (true global ancestry, sums to 1), `qhat_1..qhat_K` (global ancestry from the *observed* local-ancestry calls over the dataset's variants, sums to 1), then the covariates. |
| `variants.tsv` | one row per variant, sorted by `chr`, `pos`; the variant order of the haplotype files. `variant_id` (`v000001`...), `chr` (1..22), `pos`, `set` (`bg` polygenic background and step-1 / GRM markers; `null` no effect on any trait, unlinked to every causal variant: type I error; `causal`: power), `af_1..af_K` (true ALT frequency on each background), `af_obs` (observed ALT frequency in the sample). REF is `G`, ALT is `A` wherever a tool wants letters. |
| `truth.tsv` | one row per trait x causal variant x background: `trait`, `variant_id`, `k` (1..K), `beta` (per-ALT-allele effect on background k on the trait's linear-predictor scale: SD units for `quant`, latent SD units for `mrd`, log odds for `binary`, log hazard for `tte`; this is the CONDITIONAL effect, given every other causal variant and the polygenic part), `pattern` (`shared`, `graded`, `focal`, `opposite`, `null`), then (simulator; a reader that lacks them falls back to `beta`) `beta_marginal` (the MARGINAL per-allele effect a one-variant fit with the analysis covariates targets: `= beta` for `quant` and `mrd`; for `binary` and `tte` smaller, because logistic and Cox effects are not collapsible; computed once per cell from a large draw of the same generator, `sim/sim_lib.R ss_sim_marginal_truth()`; under non-proportional hazards the event-weighted average log hazard ratio over the cell's own follow-up; 0 where `beta` is 0) and `beta_marginal_se` (its Monte Carlo standard error; 0 where exact). Score a one-variant estimate (every method's `beta`) against `beta_marginal`, a frailty / mixed-model fit of all causal variants against `beta`. |
| `kinship.tsv` | sparse, upper triangle with the diagonal: `i`, `j` (sample row numbers, `i <= j`), `kinship` (self 0.5), `ibd1`, `ibd2` (probabilities of sharing 1 and 2 alleles identical by descent; diagonal 0 and 1; `kinship = ibd1/4 + ibd2/2`). Unrelated pairs are left out. Pedigree-expected values. |
| `pheno.tsv.gz` | wide: `iid`, then for every replicate `r` = 001..`reps`: `quant__r<r>`, `mrd__r<r>` (>= 0, zero-heavy), `binary__r<r>` (0/1), `tte_time__r<r>` (> 0), `tte_event__r<r>` (0 censored, 1 event of interest, 2 competing event). No missing values. Optional extra columns, listed in the meta key `sim.pheno_extra_columns`: `tte_entry__r<r>` (entry time, left truncation; simulator argument `delayed_entry`) and `tte_left__r<r>` (only when the grid factor `visit_detection` is not `off`: the last event-free visit; with `tte_event = 1` the event lies in (`tte_left`, `tte_time`], `tte_time` being the visit that found it; otherwise `tte_left = tte_time`). |
| `hap_true.bin` | the truth. Raw bytes, no header, exactly `n * 2 * m`, in R array order `dim = c(n, 2, m)`: for each variant, `n` bytes of haplotype 1 then `n` bytes of haplotype 2. Byte = `allele + 2 * (background - 1)` (allele 0 REF / 1 ALT; background 1..K). |
| `hap_obs.bin` | the same layout: what an analysis may use. Backgrounds with the local-ancestry call error applied; alleles = the truth when `dosage_noise = 0`, else the best-guess call. |
| `hapdose_obs.bin` | only when `dosage_noise > 0`. Same layout; byte = `round(250 * P(ALT))` for that haplotype, 0..250. |
| `_DONE` | written last by `ss_finish_dataset(dir)`, after it validated the folder. No `_DONE`, no dataset. |

- Haplotype 1 is the copy inherited from `pid`, haplotype 2 the one from `mid`, for a person whose parents are in
  the dataset. Phase is known; switch errors are not simulated.
- One dataset = one set of people and genotypes with `reps` phenotype replicates of all four traits. Null and
  causal variants are tested in the same replicate, so type I error and power come from one dataset.
- `mrd` is a **quantitative** trait: about `mrd_zero_share` of people at zero or in (0, 0.01), the rest positive,
  roughly normal with extreme tails. It is never a trait type.

Writer (simulator): `ss_hap_open(path)`, `ss_hap_append(h, al1, al2, an1, an2)` (n x B matrices, any number of
variant blocks in order), `ss_hapdose_append(h, d1, d2)`, `ss_hap_close(h)`;
`ss_write_dataset_tables(dir, meta, samples, variants, truth, kinship, pheno)`; `ss_finish_dataset(dir)`.

Reader (everything else):

```r
ds <- ss_open_dataset(dir)       # ds$n $m $K $anc $groups $reps $samples $variants $truth $covariates $seed
                                 # ds$idx$bg / $null / $causal: variant row numbers of each set
h  <- ss_read_hap(ds, idx)                 # list(al1, al2, an1, an2): integer n x length(idx); what = "true" for the truth
hd <- ss_read_hapdose(ds, idx)             # list(d1, d2) in [0, 1] (the hard call when there is no dosage noise)
ss_dose(h, hd = NULL)                      # n x B total ALT dose
ss_hapcount(h, K)                          # list of K: haplotypes on background k (0, 1, 2)
ss_anc_dose(h, K, hd = NULL)               # list of K: ALT dose on background k
ss_tractor_chunk(ds, idx, dosage = FALSE)  # the shape bin/tractor_model.R test_chunk() takes (variants x samples)
ss_pheno(ds, trait, rep)                   # list(trait, type, y) or list(trait, type, time, event, event_code, entry); entry = delayed entry (tte_entry__r<NNN>) or NULL
ss_covariates(ds, ancestry = TRUE)         # numeric matrix: meta covariates + qhat_2..qhat_K, no intercept
ss_read_kinship(ds); ss_read_grm(ds)       # sparse symmetric n x n; GRM = 2 x kinship; dimnames iid
ss_read_ibd(ds)                            # related pairs (i < j): kinship, ibd1, ibd2, iid1, iid2
ss_validate_dataset(dir)                   # character(0) when valid
```

`simstudy/tests/fixture.R ss_make_fixture(dir, n, K, ...)` writes a toy dataset that meets all of the above. Code
against it until the simulator exists.

## 2. The cell grid

`<run>/grid.tsv`: one row per cell. Columns, in this order: `cell_id` (`c00001`, `c00002`, ... in row order),
`design` (`centre`, `oat`, `interaction`, `special`), `stepped` (`none`, a factor name, or `a+b` for an interaction),
then the 38 factors of `lib/grid_factors.tsv` in its order (`ss_grid_cols()`; `ss_read_grid(path)` reads and
validates):

| factor | centre | steps | meaning |
|---|---|---|---|
| `n` | 4000 | 1000, 2000, 4000, 7000, 10000 | sample size |
| `k_anc` | 3 | 2, 3, 4, 5, 7 | local-ancestry backgrounds K |
| `admix_mean` | auto | | K mean proportions, or `auto` = `ss_admix_mean()`: background K gets `minority_share`, the rest equal |
| `admix_spread` | 10 | 1, 3, 10, 30, 100 | Dirichlet concentration of the admixed people |
| `frac_admixed` | 0.6 | 0, 0.3, 0.6, 1 | share of admixed people; the rest are single-background (mode A's groups) |
| `minority_share` | 0.10 | 0.02, 0.05, 0.10, 0.20, 0.33 | share of the smallest background / group |
| `fam_share` | 0.15 | 0, 0.05, 0.15, 0.30, 0.50 | share of people in families |
| `fam_structure` | mixed | sibpair, parent_child, trio, nuclear4, threegen, mixed | family structure |
| `rel_degree` | 1 | 1, 2, 3 | closest degree of relatedness |
| `fam_minority_enrich` | 0 | 0, 0.5 | share of the minority background's carriers placed in families |
| `fst` | 0.05 | 0, 0.01, 0.05, 0.10, 0.15 | allele-frequency distance between backgrounds, every variant (global) |
| `af_gap_local` | 0.05 | 0, 0.02, 0.05, 0.10, 0.20 | extra frequency gap of tested variants, focal background vs the others (local) |
| `maf` | 0.05 | 0.005, 0.01, 0.03, 0.05, 0.20 | base minor allele frequency of tested variants |
| `maf_pattern` | differ | similar, differ | same frequency on every background, or `fst` + `af_gap_local` applied |
| `baseline_anc` | 0.5 | 0, 0.25, 0.5, 1.0, 1.5 | shift of the trait baseline per unit of the focal background's global proportion |
| `var_anc_ratio` | 1 | 1, 1.5, 2, 4 | residual-variance ratio (quantitative), focal background's people vs the others |
| `effect_pattern` | shared | shared, graded, focal, opposite | effect across backgrounds |
| `effect_quant` / `effect_binary` / `effect_tte` | 0.004 / 0.30 / 0.25 | 5 each (placeholders, tuned in the pilot) | variance explained per variant / log OR / log HR |
| `n_causal`, `h2_bg` | 20, 0.3 | -; 0, 0.3, 0.5 | causal variants per dataset; polygenic share |
| `prevalence` | 0.10 | 0.01, 0.05, 0.10, 0.20, 0.50 | binary: share of cases |
| `event_rate` | 0.18 | 0.05, 0.10, 0.18, 0.30, 0.60 | time to event: share with the event |
| `censoring`, `nonph`, `competing_rate` | uniform, none, 0 | uniform / admin / anc_dependent; none / early / late / delayed_converging / smooth; 0, 0.1, 0.3 | censoring, non-proportional hazards (F16 shapes: `sim/README.md`), competing events |
| `frailty_misfit` | none | special cells only: gamma, positive_stable, two_point, heavy | time to event (F08c): distribution of the log frailty (the polygenic part) at the same variance and kinship rank order; `none` = Gaussian, what the GRM frailty model assumes; needs `h2_bg > 0` |
| `visit_detection` | off | 3mo, 6mo, 3mo_jitter | time to event: an event is seen only at the next scheduled visit (interval censoring); adds `tte_left__r<r>` to `pheno.tsv.gz` |
| `quant_shape`, `mrd_zero_share` | normal, 0.75 | normal / skew / heavy; 0.60, 0.75, 0.90 | shape of `quant`; zero share of `mrd` |
| `dosage_noise`, `la_error` | 0, 0 | 0, 0.05, 0.10, 0.20; 0, 0.02, 0.05, 0.10 | imputation noise (1 - r2); local-ancestry call error |
| `m_null`, `m_bg` | 2000, 2000 | | null variants tested; background variants |
| `reps_per_block`, `n_blocks`, `seed` | 10, 20, 20261216 | | replicates = `n_blocks x reps_per_block` |

The focal background is background K (the minority). The generator (`chain/make_grid.R`) builds, from
`grid_factors.tsv`: (1) the centre cell; (2) for every factor with steps, one `oat` cell per non-centre step with
every other factor at its centre; (3) the `interaction` cells listed in `chain/interactions.tsv` (owned by the chain
builder: pairs of factors with the steps to cross, e.g. `fam_share + minority_share`, `fst + baseline_anc`,
`maf + prevalence`, `maf + event_rate`, `k_anc + minority_share`, `effect_pattern + effect_*`); (4) `special` cells
(the FELIX design, the small-minority-with-relatives setting, the planted-fault and clean controls). A `--preset`
(`tiny`, `smoke`, `stage1`, `full`) only rescales `n`, `m_null`, `m_bg`, `n_blocks`, `reps_per_block` and picks the
cells; it never changes a column name.

## 3. The method registry

### 3.1 One function per method

```r
<fn> <- function(ds, trait, mode, args)
```

- `ds`: the dataset handle. `trait`: `quant`, `mrd`, `binary` or `tte` (`SS_TRAITS[[trait]]` is its type).
  `mode`: `"A"` or `"B"`. `args`: a named list = the registry row's `args`, overridden by the caller's, plus what the
  runner adds: `rep` (the phenotype replicate), `seed`, `method_id`, `analysis`, `tmpdir` (a fresh folder, removed
  afterwards), `threads` (default 1) and, for the meta layer, `upstream`.
- Returns `ss_result(variant_id, test, p, ...)`: one row per variant x test x stratum, with any of `stratum`
  (default `ALL`), `df`, `beta`, `se`, `stat`, `p_base`, `n`, `mac`, `mac_events`, `rule_spa`, `rule_firth`,
  `rule_refit`, `rule_other`, `status`. Or returns `ss_status("not_applicable" | "not_installed" | "failed", reason)`.
- Tests the `null` and `causal` variants (`c(ds$idx$null, ds$idx$causal)`) unless `args$variants` says otherwise.
- The runner is the only caller: `ss_run_method(method_id, ds, trait, rep, args, upstream, registry, tag)` returns
  `list(results, call)` and never throws for a method's own failure. Trait or K outside the registry row ->
  `not_applicable`; a missing `requires` entry -> `not_installed`; file or function missing ->
  `failed:not_implemented`; an error -> `failed:<message>`; a return value that breaks the contract ->
  `failed:contract: ...`. Each is one row with `variant_id = "*"`, `test = "*"`, so no cell x method is ever lost.
  `ss_run_methods(method_ids, ds, traits, reps, args)` loops and returns `list(results, calls)`.

### 3.2 The result table

`<run>/results/<cell_id>/b<BBB>/<method_group>.results.tsv.gz` (and `meta.results.tsv.gz` for the meta stage), written
with `ss_write_results()`, read with `ss_read_results()`. Columns, in this order (`SS_RESULT_COLS`):

| column | type | content |
|---|---|---|
| `cell_id`, `block`, `rep` | chr, int, int | the cell, the replicate block, the phenotype replicate within it |
| `method_id` | chr | registry id, `<id>#<tag>` for a settings sweep, `<id>@<upstream id>` for the meta layer |
| `trait` | chr | `quant`, `mrd`, `binary`, `tte` |
| `mode`, `analysis` | chr | `A` with `stratum`, `meta` or `mega`; `B` with `la` |
| `stratum` | chr | an ancestry group (`analysis = stratum`), else `ALL` |
| `variant_id`, `test` | chr | test names below; `*` and `*` for the one row of a call without variant rows |
| `df`, `beta`, `se`, `stat`, `p` | num | `p` in [0, 1] when `status` is `ok`, `NA` otherwise |
| `p_base` | num | the p before any correction (the normal / model-based p): feeds the rule-cutoff sweep |
| `n`, `mac`, `mac_events` | int, num, num | samples used; minor allele count of the test (on background k for `anc<k>`); minor-allele carriers with the event / among cases |
| `rule_spa`, `rule_firth`, `rule_refit` | int 0/1/NA | which automatic rule produced this p: saddlepoint (R1), Firth (R2), exact refit (R3/R4). `NA` = the rule does not exist for this method |
| `rule_other` | chr | `key=value;key=value`, e.g. `bg_dropped=1;var_ratio=0.97;ibd_factor=1` |
| `runtime_sec` | num | wall seconds of the method call that produced the row (the same on all its rows) |
| `status` | chr | `ok`, `not_applicable`, `not_installed`, `failed:<reason>` |

Test names (`SS_TEST_REGEX`): `total` (1-df total dose), `shared` (1-df shared effect, local ancestry adjusted),
`anc1`..`anc7` (1-df, background k), `joint` (K-df), `het` (heterogeneity across backgrounds, or Cochran's Q across
strata), `acat` (Cauchy of the joint and per-background tests; one implementation, `lib/util.R ss_cauchy()`, behind the
engine's `eng_acat()` and the comparators' `cmp_cauchy()`: every p is truncated at 0.99 first, so a p of 1 cannot
swamp a small one), `primary` (a method's own headline p when it is none
of these), `fe`, `re2`, `mrmega`, `mrmega_het_anc`, `mrmega_het_res`, `mega_main`, `mega_het`, `mega_joint`,
`mega_re2`. Row key: (`cell_id`, `block`, `rep`, `method_id`, `trait`, `analysis`, `stratum`, `variant_id`, `test`).

Beside it, `<method_group>.calls.tsv`: one row per method call (`SS_CALL_COLS`: `cell_id`, `block`, `rep`,
`method_id`, `trait`, `mode`, `analysis`, `status`, `n_rows`, `n_ok`, `runtime_sec`, `seed`, `started`, `node`).

### 3.3 The method ids (`lib/registry.tsv`, 60 rows)

Registry columns: `method_id`, `family`, `method_group`, `mode`, `analysis`, `traits`, `k_min`, `k_max`,
`relatives` (`model`, `sparse`, `none`, `inherits`), `requires` (`R:<package>`, `bin:<program>`), `needs` (empty,
`strat`, `strat+mega`), `file`, `fn`, `args`, `note`.

**Integrated engine**: one function, `ss_engine(ds, trait, mode, args)` in `engine/engine.R`, for all 31 ids
`eng.<pooling>.<features>`:

- `pooling`: `strat` (mode A, one fit per `group`, rows with `analysis = stratum`, `stratum = <group>`, test `total`),
  `mega` (mode A, one pooled fit, `stratum = ALL`, test `total`), `la` (mode B: tests `total`, `shared`, `anc<k>`,
  `joint`, `het`, and `acat` where the feature set has it).
- `features`:

| value | what | traits | poolings |
|---|---|---|---|
| `base` | null model with the relatedness term always in; plain score tests; no correction | all | all |
| `spa` | + saddlepoint p by rule R1 | all | all |
| `spamix` | + allele frequency modelled on global ancestry inside the saddlepoint | all | all |
| `spamixlocal` | + allele frequency per local-ancestry background inside the saddlepoint | all | `la` |
| `spagrm` | + relatives' genotype correlation inside the saddlepoint | all | all |
| `gatevar` | + GATE-style variance for the Cox score test with relatives | `tte` | all |
| `groupvar` | + residual variance per ancestry group | `quant`, `mrd` | all |
| `robust` | + sandwich (robust) variance of the score, summed within families (connected relatedness components), HC1 factor n / (n - p); `rule_other` `robust=1;v_ratio=` (robust / model variance). Asymptotic: it can run liberal for rare variants | `quant`, `mrd` | `strat`, `mega` |
| `firth` | + Firth-penalised effect refit by rules R2 / R3 | `binary`, `tte` | all |
| `acat` | + Cauchy combination of the joint and per-background tests | all | `la` |
| `melded` | ONE integrated correction: every part in one statistic, each dropping out by itself when not needed | all | all |
| `double` | negative control: the corrections literally stacked, so the same thing is corrected twice | all | all |
| `lagakos` | TEST option, off by default, no registry id (`run_gwas(features = "lagakos")` only): the martingale-residual score with the genotype-side variance given the allele count (and the pair term with relatives), `gvar=1` always; its exact definition is still to be checked against the source | `tte` | all |

  **Ladder labels** live in `lib/rungs.tsv` (`feature`, `rung`, `label`, `kind` = `rung` / `addon` / `test` /
  `control`, `present`, `what`) and nowhere else: method ids keep their words. Proposed (names not final): R0 base,
  R1 +spa, R2 +spamix, R3 +spamixlocal, R4 +spagrm, R5 +small-sample fixes (`gatevar`, `groupvar`, `firth`), R6
  melded; add-ons that are not rungs: `acat`, `robust`, T (Fleming-Harrington max-combo) and IC (interval censoring),
  the last two `present = 0` (not built). Every `ENG_FEATURES` id has a row.

  A single feature is always "base + that one part", so its effect is read with and without the situation it is
  meant for. `melded` must reduce to `base` in a clean cell, exactly: where no rule fires (no related pair in the
  analysed set, |z| below `spa_cutoff`, the skewness rule off or not met, and for a quantitative trait equal residual
  spread by group) its p IS base's p. The genotype-side variance enters only when related pairs are present (and the
  feature models them: `spagrm`, `melded`, `double`; `rule_other` `gvar=1`), the saddlepoint only by rule R1, the
  per-group residual variance of `melded` only by rule R6 (`groupvar=1`). The same holds for `spamix`,
  `spamixlocal` and `spagrm`. The GATE-style Cox variance (`gatevar`) reaches the `melded` p only in local-ancestry
  mode (through each background test's local-ancestry-adjusted residual); in `strat` / `mega` mode a time-to-event
  `melded` p comes from the model variance with tau = 0 or from the genotype side with pairs, so `melded` skips that
  projection there (`var=plain` in `rule_other`; p_base, beta and se are then the plain-Cox ones). `double` must be visibly wrong where relatives or
  frequency differences exist; it is a check of the study, never a candidate.
- Engine arguments (names fixed; all are plain arguments of `ss_engine`'s `args`): `features`, `pooling`,
  `spa_cutoff` (2), `spa_skew_eps` (NA = off), `firth_events` (10), `refit_p` (1e-4), `bg_min_count` (10),
  `mac_min` (10), `refit_replaces` (`all` for the single feature `firth`, `effect` otherwise; `melded` and `double`
  always keep the scan p and report the refit p as `p_refit=` in `rule_other`), `groupvar_p` (0.01: rule R6, `melded` on a quantitative trait fits a residual variance per ancestry
  group only when the Brown-Forsythe test of equal residual spread gives a p below it), `dosage` (FALSE: hard calls),
  `variants`. Automatic rules are allowed only like this: documented,
  the cutoff an argument, and the row's `rule_*` column saying whether it fired. A correction the user must switch
  on, or one that stays off silently, is not allowed.
- `ref.today.la` (`engine/today.R`, `ss_engine_today`): today's engine unchanged (`bin/tractor_model.R
  test_chunk()` on `ss_tractor_chunk()`), as the study's first check.

**Settings sweeps** (`lib/sweeps.tsv`: `tag`, `rule`, `methods` (a regular expression of method ids), `args`, `what`):
`c0`..`c3` (`spa_cutoff`), `c2e0.05`..`c2e0.25` (`spa_skew_eps`), `f5`/`f10`/`f20` (`firth_events`),
`r1em3`/`r1em4`/`r1em5` (`refit_p`), `b3`/`b5`/`b10`/`b20` (`bg_min_count`). The driver calls
`ss_run_method(id, ..., args = ss_kv(sweep$args), tag = sweep$tag)`; rows are recorded as `<id>#<tag>`.

**Meta layer** (`meta/`):

| id | fn | needs | tests |
|---|---|---|---|
| `meta.fe` | `ss_meta_fe` | `strat` | `fe`, `het` |
| `meta.re2` | `ss_meta_re2` | `strat` | `re2` |
| `meta.mrmega` | `ss_meta_mrmega` (`bin:MR-MEGA`) | `strat` | `mrmega`, `mrmega_het_anc`, `mrmega_het_res` |
| `meta.megare2` | `ss_meta_megare2` | `strat+mega` | `mega_re2` (RE2 on top of mega) |
| `mega.hetjoint` | `ss_mega_hetjoint` (`meta/mega_hetjoint.R`; reads genotypes; array group `engine_A`) | - | `mega_main`, `mega_het`, `mega_joint` |

A method with `needs = strat` gets `args$upstream` = the `analysis = stratum` rows of ONE upstream method for the
same cell, block, replicate and trait (columns of section 3.2); with `strat+mega`, `args$upstream = list(strat = ,
mega = )`, where `mega` is the sibling id (`.strat` replaced by `.mega`). The recorded id is `meta.re2@eng.strat.melded`.
The meta stage applies every meta method to every upstream id of the run's `meta_upstreams` setting (default: every
`*.strat*` id that was run).

**Comparators** (`comparators/<name>.R`, function `ss_cmp_<name>`, `args$pooling`): applicability matrix. FELIX is a
comparator only and has no time to event.

| id(s) | quant, mrd | binary | tte | relatives | requires | group |
|---|---|---|---|---|---|---|
| `cmp.regenie.strat` / `.mega` | yes | yes | yes, version >= 4.0 (else the function returns `not_applicable`) | model | `bin:regenie`, `bin:plink2` | `cmp_ext` |
| `cmp.saige.strat` / `.mega` | yes | yes | no | model | `bin:step1_fitNULLGLMM.R`, `bin:step2_SPAtests.R`, `bin:plink2` | `cmp_ext` |
| `cmp.gate.strat` / `.mega` | no | no | yes | model | `R:GATE` | `cmp_r` |
| `cmp.spacox.strat` / `.mega` | no | no | yes | none | `R:SPACox` | `cmp_r` |
| `cmp.gwasurvivr.strat` / `.mega` | no | no | yes | none | `R:gwasurvivr` | `cmp_r` |
| `cmp.plink2.strat` / `.mega` | yes | yes | no | none | `bin:plink2` | `cmp_ext` |
| `cmp.genesis.strat` / `.mega` | yes | yes | no | model | `R:GENESIS` | `cmp_r` |
| `cmp.gmmat.strat` / `.mega` | yes | yes | no | model | `R:GMMAT` | `cmp_r` |
| `cmp.fastgwa.strat` / `.mega` | yes | yes | no | sparse | `bin:gcta64` | `cmp_ext` |
| `cmp.bolt.strat` / `.mega` | yes | no | no | model | `bin:bolt` | `cmp_ext` |
| `cmp.tractor.la` | yes | yes | no | none | `bin:run_tractor.py` | `cmp_ext` |
| `cmp.tractormix.la` | yes | yes | no | model | `R:GMMAT`, `bin:TractorMix.score.R` | `cmp_r` |
| `cmp.felix.la` | yes | yes | no | sparse | `R:FELIX` | `cmp_r` |

`relatives = none` does not make a method non-applicable in a cell with families: it runs and is expected to fail
there (a planted-fault comparator). `ss_applicability_matrix(registry, K)` prints method x trait with
`ok` / `not_applicable` / `not_installed` for the machine it runs on; the run record keeps it.

## 4. Summaries, plots, write-up (`report/`)

`<run>/summary/<name>.tsv`, columns in this order (`SS_SUMMARY_SPECS`; `ss_validate_summary_dir()`). Keys = `cell_id`,
`method_id`, `trait`, `mode`, `analysis`, `stratum`, `test`. Only rows with `status == "ok"` enter a rate; the others
are counted in `status.tsv`.

| table | columns after the keys | from |
|---|---|---|
| `type1.tsv` | `alpha` (0.05, 0.01, 1e-3, 1e-4, 1e-5, 1e-6, 5e-8), `n_tests`, `n_reject`, `rate`, `ci_lo`, `ci_hi` (exact binomial 95 %, `ss_binom_ci()`), `ratio` (= rate / alpha), `resolvable` (1 when `n_tests * alpha >= 5`) | `null` variants |
| `lambda.tsv` | `quantile` (0.5, 0.1, 0.01, 0.001), `n_tests`, `lambda` (`ss_lambda()`) | `null` variants |
| `power.tsv` | `alpha` (same levels), `n_tests`, `n_reject`, `power`, `ci_lo`, `ci_hi` | `causal` variants |
| `effect.tsv` | `n_est`, `truth_mean`, `bias`, `rel_bias`, `emp_sd`, `mean_se`, `se_ratio` (mean SE / empirical SD), `coverage95`, `rmse` | `causal` variants with `beta`; truth of `anc<k>` = `truth.tsv` column `beta_marginal` when the file has it (a row without one: `beta`), else `beta`; of `total` / `shared` / `fe` = the ALT-count-weighted mean over backgrounds; `mrd` and tests without a single truth: `NA`. The column used is recorded per block in the extra table `effect_truth.tsv` |
| `rules.tsv` | `rule` (`rule_spa`, `rule_firth`, `rule_refit`), `band` (`not_fired`, `fired`, `just_below`, `just_above` the cutoff), `alpha`, `n_tests`, `n_reject`, `rate`, `ci_lo`, `ci_hi` | `null` variants; sweep ids `<id>#<tag>` are ordinary method ids here |
| `runtime.tsv` | keys without `stratum`, `test`; `n_calls`, `n_ok`, `n_not_applicable`, `n_not_installed`, `n_failed`, `sec_total`, `sec_median`, `sec_per_1k_tests` | `*.calls.tsv` |
| `status.tsv` | `cell_id`, `method_id`, `trait`, `mode`, `analysis`, `status`, `n_calls` | `*.calls.tsv` |
| `cells.tsv` | `cell_id`, `blocks_planned`, `blocks_simulated`, `blocks_analysed`, `replicates_analysed` | done markers |

Plots, `<run>/plots/`, each as `.pdf` and `.png`; `<factor>` is a grid factor, the x axis its steps, one line per method:

- `power_vs_<factor>__<trait>__<mode>` and `type1_vs_<factor>__<trait>__<mode>` (`ratio` at 1e-3 and at the smallest
  resolvable alpha, with intervals)
- `qq__<cell_id>__<trait>__<mode>.png` (the centre cell and every `special` cell)
- `feature_ladder__<trait>__<mode>`: base -> each single feature -> melded -> double, with and without the situation
- `ladder__<trait>__<mode>__<factor>`: the correction ladder, one figure per factor a situation selector names, plus `n`;
  false positives (observed / expected) and power against the factor's steps, one coloured line per rung, add-ons dashed;
  legend labels from `lib/rungs.tsv` when present (the engine layout of 3.3, or the short `feature_set`, `label`,
  `order`, `kind` = `rung` | `addon`), else the method-id words (`plots.R --rungs`). One colour per rung NUMBER (the
  R5 features share it and are told apart by symbol and a label naming the feature); `test` / `control` rows are
  drawn as dashed add-ons
- `rule_sweep__<rule>__<trait>`: type I error ratio and power against the cutoff
- `meta_layer__<trait>`: fixed effect, RE2, MR-MEGA, mega, mega + heterogeneity joint, RE2 on mega
- `runtime__<trait>`
- `<run>/report/REPORT.md`: the write-up (what ran, what did not and why, every plot, the pass rules).

## 5. Run directory, run record, checkpoints

```
<run>/code/                      snapshot of simstudy/ bin/ envs.tsv envs/; every job runs from here, never the checkout
<run>/config.tsv                 key, value: every argument of the submission, resolved
<run>/grid.tsv
<run>/tasks/<stage>.tsv          task, task_key, cell_id, block, method_group, est_sec (wall: --time), ..., est_cpu_sec (CPU of the whole task, all cores: CPU-hours) (one row per array task)
<run>/data/<cell_id>/b<BBB>/     section 1
<run>/results/<cell_id>/b<BBB>/  <method_group>.results.tsv.gz, <method_group>.calls.tsv, meta.results.tsv.gz, meta.calls.tsv
<run>/summary/  <run>/plots/  <run>/report/
<run>/record/run.tsv             key, value: run_id, code_commit, code_dirty, grid_md5, registry_md5, seed, preset, backend, submitted
<run>/record/software.tsv        ss_software_table(): kind, name, status, version, path
<run>/record/applicability.tsv   ss_applicability_matrix()
<run>/record/tasks/<stage>/<task_key>.tsv   key, value: stage, task_key, node, job id, array task, started, ended, wall_sec, exit, seed, R version
<run>/record/JOBS                one line per submitted job: stage, job id, array range, dependency
<run>/done/<stage>/<task_key>.done
<run>/logs/<stage>/
```

- `task_key` = `ss_task_key(cell_id, block, method_group)`: `c00012.b003`, `c00012.b003.engine_B`.
- A task writes its `.done` marker last (`ss_mark_done(run, stage, task_key, files, info)`); `ss_is_done()` is true
  only when the marker and every file it lists, at the listed size, are there. A task that finds itself done exits 0
  at once. A resubmitted chain therefore reruns only what is missing.
- `keep_data = no` (default for `full`): the analyse stage's last method group may delete a block's haplotype files
  once every group of that block is done; the dataset can be simulated again from its seed.

## 6. The chain (`chain/`)

Stages, each one script, the same for both backends: `chain/stage.sh <stage> <run_dir> <task number>`.

| # | stage | task | calls | depends on |
|---|---|---|---|---|
| 0 | `smoke` | one job | `tests/test_lib.R`, `tests/contract_test.R --self`, the `tiny` preset end to end, seconds per method -> `tasks/*.tsv est_sec` | - |
| 1 | `simulate` | array: cell x block | `sim/simulate_block.R --grid --cell_id --block --out_dir` | `afterok:smoke` |
| 2 | `analyse` | one array per method group (`engine_A`, `engine_B`, `cmp_r`, `cmp_ext`), same task order as `simulate` | `chain/run_analyse.R --run_dir --cell_id --block --method_group` | `aftercorr:simulate` (task i waits only for dataset i) |
| 3 | `meta` | array: cell x block, same order | `chain/run_meta.R --run_dir --cell_id --block` | `aftercorr:` every `analyse` array |
| 4 | `summarise` | one job (or an array per cell + one merge) | `report/summarise.R --run_dir` | `afterany:` every array (it runs even if cells failed, and lists them) |
| 5 | `report` | one job, mail on END / FAIL | `report/plots.R --run_dir`, `report/report.R --run_dir` | `afterok:summarise` |

- `chain/submit.sh --preset <p> [--out DIR] [--backend slurm|local] [--workers N] [--stages a,b] [--resume]
  [--dry_run] [--method_groups ...] [--methods ...] [--traits ...] [--max_tasks N]`. Slurm settings come from
  `~/gwas_site.sh` (`SLURM_PARTITION`, `SLURM_ACCOUNT`, `GWAS_SCRATCH`, `GWAS_ENVS_DIR`, `GWAS_CONDA_MODULE`), read
  as `slurm/submit_tte_sims.sh` reads them; jobs activate R with `source <run>/code/bin/activate_env.sh gwas-r`.
  `SS_THROTTLE` (array tasks at once, default 50), `SS_EXT_THREADS` (cpus of a `cmp_ext` task, default 4),
  `SS_TIME_<STAGE>`, `SS_MEM_<STAGE>` override the defaults.
- Arrays are throttled (`%SS_THROTTLE`), split identically across stages when a site's `MaxArraySize` is smaller than
  the task list (so `aftercorr` still pairs task i with task i), and submitted with `--kill-on-invalid-dep=yes`.
- Partition limits: no job asks for more time or memory than the partition gives (`sinfo %l`; `scontrol`
  `MaxMemPerNode`, else the largest node of `sinfo %m`; `SLURM_MAX_TIME` and `SLURM_MAX_MEM_MB` in `~/gwas_site.sh`
  replace them). A cell whose tasks would run longer gets fewer replicates per dataset; a cell where one replicate
  does not fit stops the run before anything is submitted, naming the cell and the estimate.
- One core per task except `cmp_ext`. Parallelism is across tasks, not inside R.
- `--backend local --workers N`: the same `stage.sh` for every task of a stage through `xargs -P N`, stage after
  stage, no Slurm. This is what the tests run.
- `--resume`: rebuild the task lists from the done markers, submit only what is missing; refused while a job of the
  run is still queued or running.

## 7. Who owns what

| folder | builder | must provide |
|---|---|---|
| `simstudy/sim/` | simulator | `simulate_block.R` (CLI above; `ss_simulate_block(cell, block, out_dir)`), every factor of section 2, datasets that pass `contract_test.R --dataset` |
| `simstudy/engine/` | engine | `engine.R` (`ss_engine`), `today.R` (`ss_engine_today`), their unit tests in `engine/tests/` |
| `simstudy/comparators/`, `simstudy/meta/` | comparators + meta | one file per comparator (`ss_cmp_<name>`), `meta/meta_methods.R`, `meta/mega_hetjoint.R`, tests in their `tests/` |
| `simstudy/chain/` | chain | `make_grid.R`, `interactions.tsv`, `submit.sh`, `stage.sh`, `run_analyse.R`, `run_meta.R`, `run_record.R`, sbatch templates, `chain/tests/` |
| `simstudy/report/` | report | `summarise.R`, `plots.R`, `report.R`, `report/tests/` |
| `simstudy/lib/`, `simstudy/tests/`, `INTERFACES.md`, `README.md` | architect | frozen for builders |

Nobody edits `bin/`, `tests/sim/`, `slurm/` or `docs/` of the repository for this study; reuse by `source()`.
A builder who needs another builder's output before it exists uses the fixture dataset (section 1), a hand-made
result table through `ss_result()` / `ss_finalize()`, or the toy method `ss_toy_method` in `tests/fixture.R`.

## 8. Existing code to reuse, not rewrite

| file | what it already does |
|---|---|
| `bin/tractor_model.R` | `genesis_ops()` / `cox_ops()`: residuals and projected information from a GENESIS or Cox null (Cox per stratum). `total_dose_test()`. `test_variant_tractor()` / `test_chunk()`: the local-ancestry score test for any number of backgrounds (per-background beta / SE / p, joint, heterogeneity, total dose), allele-count gates. `spa_prepare()` / `spa_p1()`: saddlepoint of a 1-df test in three forms (`retrospective` = SPAmix-local form conditional on each background's allele count, `empirical` = SPACox form, `bernoulli` = SAIGE form), with `cgf_binom`, `cgf_binom_cond`, `cgf_emp`, `spa_two_sided`. `acat()`. `cox_fit_firth()` / `logit_fit_firth()` (own Firth fits). `joint_refit()`, `exact_refit()` (coxph / coxme / glm / lm refit of screened variants, `cox.zph`). `se_from_p()`, `testable_flag()`, `carrier_events()`. The saddlepoint is off for quantitative traits and ignores the GRM for Cox; there is no SPAmix (global-ancestry frequency), no GATE variance, no group variance. |
| `bin/tractor_genesis_adapter.R` | the command-line glue: null models (GENESIS `fitNullModel` for quantitative / binary, `coxph` or `coxme` frailty for time to event), null cache, option handling, output tables. Its null-model code is the reference for the engine's nulls. |
| `bin/spagrm.R` | wrapper around the R package GRAB: sparse GRM, pairwise IBD, `SPAGRM.NullModel`, marker test; `write_plink_bed()` (a `.bed` from a dose matrix). Total dose only. |
| `bin/run_spacox.R` | the SPACox comparator run (R package SPACox), writing the pipeline's table layout. |
| `bin/meta_analyze_strata.R` | fixed-effect inverse-variance pooling per background across strata (`pool()`), Fisher, REML through metafor. No RE2. A script, not a library: lift `pool()`'s arithmetic. |
| `tests/sim/sim_common.R` | vectorised Cox score and Breslow information over a block of variants (`cox_null`, `cox_UV`, `block_MU_cox`, `block_MU_logit`), `censor_for_rate`, `calib_row`. The pattern to follow for speed. |
| `tests/sim/sim_tte_grid.R` | the earlier 1,357-cell grid (families A-F): planted effects, 3-way and 2-way admixture, Weibull times, non-PH, MRD levels; `draw_global`, `draw_geno`, `draw_time`, `censor`, `true_beta`; atomic `.rds` per cell. Unrelated people only, one causal SNP per replicate. |
| `tests/sim/sim_tractor.R`, `sim_binary_relatedness.R`, `sim_spagrm.R` | null calibration of the local-ancestry tests; families (sib pairs, parent-child, trios) by gene dropping with a pedigree GRM: the pattern for the simulator's families. |
| `tests/sim/summarise*.R` | observed / expected tables and the plots of the earlier grid: the pattern for `report/`. |
| `slurm/submit_tte_sims.sh`, `tests/sim/run_tte_cell.sh` | site file, code snapshot, manifest, submit-limit check, array per family, `--resume`, `--local N`, `--dry-run`, summary job with `afterany`: the pattern for `chain/`. |
| `bin/slurm_utils.sh`, `bin/activate_env.sh`, `bin/gwas_settings.sh` | thread settings, env activation, the settings-file reader. |
