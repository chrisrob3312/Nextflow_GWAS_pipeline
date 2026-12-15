# MultiSuSiE: fine-mapping one trait across the ancestry strata

Multi-ancestry fine-mapping with MultiSuSiE (Rossen et al. 2026) of each survival and quantitative trait, on both
routes: SLURM (`slurm/submit_multisusie.sh`, STEP 2c of `slurm/submit_full_pipeline.sh`, `RUN_MULTISUSIE=true`) and
Nextflow (`modules/local/multisusie`, `single_trait_fm = 'multisusie'`). Written 15 Dec 2026, after the owner's
request of 13 Dec 2026 ("for meta-analyzed data I want to use multi-SuSiE for fine mapping").

Multi-trait fine-mapping stays with MG-FLASH-FM (`multi_ancestry_fm = 'mg-flash-fm'`, related traits). MultiSuSiE
is the method for one trait at a time across ancestries. Traits: EFS and OS (survival, Cox) and `mrd_level`
(quantitative). Binary traits are not fine-mapped with it here (section 13).

## 1. What it does, in plain words

A GWAS hit is usually a block of correlated variants, and the strongest p-value in the block is not necessarily
the variant that does something. Fine-mapping asks which variants in the block are most likely causal and gives
each a **posterior inclusion probability (PIP)**: the probability, under the model, that it is one of the causal
variants. It also gives **credible sets**: small groups of variants that hold one causal variant with 95 %
probability.

SuSiE (Wang et al. 2020) does this for one sample: it models the region as a sum of up to `L` single effects,
each pointing at one variant, and needs only the summary statistics and the LD (the correlations between the
variants) of the sample that was tested (Zou et al. 2022, SuSiE-RSS). **MultiSuSiE** (Rossen et al. 2026) extends
it to several ancestry groups at once. Each group keeps its own estimates and its own LD; a causal variant is
assumed to be causal in every group, with effects that are correlated (`rho`, 0.75 by default) but not forced to
be equal. Because LD differs between ancestries, a block that is wide in one group is often narrow in another,
and combining them narrows the credible sets. In the paper's simulations it was well calibrated, more powerful
than SuSiE on one ancestry of the same total size, than the meta-analysis-based strategies, and than the other
multi-ancestry SuSiE extensions it compared (SuSiEx, MESuSiE), and faster than the latter.

In this pipeline the groups are the **ancestry strata** the GWAS was run in (the bundle's strata on the SLURM
route; the Tractor-GENESIS groups, AAC and LATINO, on the Nextflow route).

## 2. Loci come from the meta-analysis; what is fine-mapped is the strata

"Meta-analyzed data" enters in one place: choosing **which loci** to fine-map. A locus is chosen when it holds a
hit in any stratum **or** in the inverse-variance-weighted (IVW) fixed-effect meta-analysis of the strata, as in the
paper. The fine-mapping itself never reads the meta-analysis: it reads each stratum's own estimates and that
stratum's own LD. A meta-analysis has no LD of its own (its samples are a mix of ancestries); fine-mapping it with
a meta-analysed LD matrix was one of the strategies the paper found weaker, and meta-analysis fine-mapping is often
miscalibrated (as the paper notes, citing Kanai et al.).

## 3. What goes in, per stratum

| input | from | notes |
|---|---|---|
| effect `b` | `BETA_TOTAL` | the total-dose 1-df test, per ALT allele (log hazard ratio for a survival trait) |
| standard error `s` | `SE_P_TOTAL` | the SE that agrees with the reported (saddlepoint-corrected) `P_TOTAL` (decision SP-4), so `b / s` is the corrected z; `SE_TOTAL` (the model SE) only where `SE_P_TOTAL` is missing, counted in the header |
| LD | in-sample | signed r on the ALT hard-call dose, on exactly the samples the stratum's test used (section 4) |
| `varY` | null model | quantitative: the variance of the covariate-residualized phenotype (the null model's marginal residuals), as the paper recomputed `Y'Y` after residualizing the covariates; survival: 1 (section 5) |
| population size `n` | null model | quantitative: N; survival: the number of events (section 5) |
| minor allele count | `MAC_STRATUM` | a variant is censored in a stratum where it is below `MSUS_MAC_MIN` (20, the paper's rule) |

The samples, N, events and `varY` are read from the stratum's cached null model (`null_model.rds`, the one every
chromosome's test was computed against) by `bin/multisusie_inputs.R`, and N and events are checked against the
table's own `## n=` and `## n_events=` lines; a mismatch stops the run.

**Which variants.** In a window, the variants fine-mapped are the union over strata of those with MAF > 0.01 in at
least one stratum. Where a stratum has no estimate for a variant (absent, not tested, MAC below 20, or, for a
survival trait, `TESTABLE_TOTAL` not 1, the validity floor), the variant is **censored** there: MultiSuSiE zeroes
its row in that stratum, so the other strata still inform it. Each count is written in the window's header and as
`CENSORED_<S>` per variant (`absent`, `no_estimate`, `mac`, `untestable`).

A survival stratum with fewer events than `MSUS_MAC_MIN` is left out of the window (every variant would be censored
there); the log and the header say so. A trait with fewer than two strata is not fine-mapped (it is said, exit 0).

## 4. LD: in-sample, on exactly the tested samples

The paper recommends in-sample LD for every multiple-causal-variant method; with a reference panel, it asks for a
panel at least 10 % of the GWAS size from each target population. This pipeline has the genotypes, so the LD is
computed from them (`bin/multisusie_ld.py`):

- **the samples**: those of the stratum's null model, listed by `bin/multisusie_inputs.R` (`<S>.samples.txt`): an
  unrelated set where the survival model used one, every sample where the GRM was used;
- **the genotype**: the ALT hard-call count from the phased GT of the bundle's dose VCF, the same dose the
  adapter tests (`docs/SUMSTATS_SCHEMA.md`, "Genotype dose"), coded per ALT allele as the tables are, so r is
  signed on the same allele as `b`; a missing call is mean-imputed, as in the adapter, and counted;
- **the variants**: matched to the tables by `chr:pos:ref:alt`. A variant whose alleles are swapped in the VCF, or
  that the VCF does not have, stops the run naming it. Nothing is flipped silently.

The matrix is float32, checked symmetric with a unit diagonal. It is computed with bcftools and numpy rather than
plink2: plink2 v2.00a6 signs r on the minor allele, not on the ALT allele, so its r has the wrong sign wherever ALT
is the major allele. The test suite checks our matrix against numpy's `corrcoef` and, where plink2 is on `PATH`,
against plink2's after that sign change.

The paper computed its LD on all genotyped individuals, including those with a missing phenotype, and showed by
simulation that this makes little difference. This pipeline uses exactly the tested samples.

## 5. Survival traits: the Cox adaptation

MultiSuSiE is written for a linear model. From each stratum's `b`, `s`, LD, `varY` and `n` it rebuilds what the
linear model would have seen: `Y'Y = varY (n - 1)`, a residual variance `sigma2 = Y'Y / ((b/s)^2 + n - 2)`, and from
them `X'X` and `X'Y`. A Cox model has no `Y'Y`, so the pipeline gives it:

- `b` = the log hazard ratio and `s` = its p-consistent SE;
- `varY` = 1;
- `n` = **the number of events**, not the number of children.

Why: the information the Cox score test has about a variant is about (events) × var(dose), and a linear model with
`n` observations and unit residual variance has information `n` × var(dose). With `n` = events and `varY` = 1,
the statistics MultiSuSiE rebuilds are on the right scale. For the minor-allele-count censoring the pipeline
passes `min(MAC_STRATUM, events)` per variant: MultiSuSiE censors on `min(mac, 2n - mac)`, so with `n` = events
the count must not exceed the events.

This is our adaptation, not the paper's: the paper fine-mapped 14 quantitative traits. It was checked by
simulation (`tests/multisusie/sim_cox.py`): three strata with different LD, N 300, 550 and 800, 20 %, 30 % and
40 % of each with an event, one or two causal variants with the same log hazard ratio in every stratum (drawn
from ±U(0.20, 0.40)), Cox estimates per stratum, and the pipeline's own LD and fit. The same replicates were also
fitted with `n` = N, for comparison. A calibrated PIP keeps the false discovery rate (FDR) at or below
1 − threshold: 0.1 at PIP > 0.9, 0.5 at PIP > 0.5.

100 replicates, seed 2026, 150 variants each (15 Dec 2026; about 40 s for both arms on one core). Coverage is the share
of credible sets (purity ≥ 0.5) that hold a causal variant (target 0.95).

Residual variance estimated (the default, `MSUS_RESIDUAL_VARIANCE=estimate`):

| arm | causal variants | power, PIP > 0.9 | FDR, PIP > 0.9 [95 % CI] | power, PIP > 0.5 | FDR, PIP > 0.5 [95 % CI] | credible sets | coverage | median size | refits | failed fits |
|---|---|---|---|---|---|---|---|---|---|---|
| n = events (the pipeline) | 139 | 0.482 | 0.056 [0.022, 0.136] of 71 | 0.662 | 0.140 [0.087, 0.218] of 107 | 73 | 0.945 | 1 | 0 of 100 | 0 of 100 |
| n = N (comparison) | 139 | 0.468 | 0.044 [0.015, 0.122] of 68 | 0.655 | 0.150 [0.094, 0.229] of 107 | 69 | 0.971 | 1 | 0 | 0 |

Residual variance fixed at `varY` (`MSUS_RESIDUAL_VARIANCE=fixed`):

| arm | causal variants | power, PIP > 0.9 | FDR, PIP > 0.9 [95 % CI] | power, PIP > 0.5 | FDR, PIP > 0.5 [95 % CI] | credible sets | coverage | median size | refits | failed fits |
|---|---|---|---|---|---|---|---|---|---|---|
| n = events (the pipeline) | 139 | 0.446 | 0.016 [0.003, 0.085] of 63 | 0.626 | 0.103 [0.057, 0.179] of 97 | 66 | 0.985 | 1 | 0 | 0 |
| n = N (comparison) | 139 | 0.453 | 0.016 [0.003, 0.083] of 64 | 0.647 | 0.143 [0.089, 0.222] of 105 | 68 | 0.971 | 1 | 0 | 0 |

Every fit converged, and none needed the refit of section 7. In every arm the FDR is within its bound and
coverage is near 0.95: the PIPs are not over-confident. The two population sizes give nearly the same results,
because the PIPs are driven mostly by the z-scores and the LD; events are used because they are the scale of the
Cox information. An imbalanced scenario (20 replicates; strata of 300, 800 and 2,000 with 10 %,
30 % and 50 % events) gave power 0.79 and FDR 0 [0, 0.14] of 23 at PIP > 0.9, and power 0.97 and FDR 0.03 at
PIP > 0.5, with 1 refit and no failed fit.

`tests/test_multisusie.sh` re-runs the 100-replicate simulation (under 5 minutes) and fails when, for `n` =
events, the lower end of either FDR interval is above its bound, or no causal variant is found.
`tests/sim/sim_multisusie_cox.sh` runs it at cluster scale: six scenarios (base, imbalanced strata, few events,
larger strata, weaker effects, four strata) × the two residual-variance settings, 500 replicates each, twelve
array tasks. Expected run time: 12-35 min per task, about 40 min of wall time side by side (2 h limit), under
1 GB each; its header gives the commands.

## 6. Which loci: the windows

The paper's rule (`bin/multisusie_windows.py`):

- **a hit** is a variant with `P_TOTAL` < `MSUS_HIT_P` (5 × 10⁻⁶) in at least one stratum with MAF > 0.01 there, or
  with `P_TOTAL` < 5 × 10⁻⁶ in the IVW fixed-effect meta-analysis with MAF > 0.01 in at least one stratum;
- for a survival trait, a p-value counts only through a test whose validity flag is 1 (`TESTABLE_TOTAL`, decision
  SP-3; the meta-analysis's flag is 1 only when every stratum estimate in it is). The variants that would have been
  hits only through an untestable test are listed in `hits.tsv` with status `untestable` and counted in the header
  and the log. A quantitative trait is not filtered, and the header says so;
- hits inside the three long-range-LD regions (`MSUS_EXCLUDE`; GRCh38 defaults chr6:27-34 Mb, chr8:7-13 Mb,
  chr11:45-58 Mb, as in the paper) are not used to choose a window (listed as `excluded_long_range_ld`). A window
  chosen by another hit is not cut where it overlaps such a region;
- **windows** are 3 Mb long (`MSUS_WINDOW_MB`) and start every 1 Mb (`MSUS_STEP_MB`) from coordinate 1, so they
  overlap. A window is fine-mapped when its **central 1 Mb** holds a hit; the first window of a chromosome also
  counts a hit in its first Mb.

`windows.tsv` lists each fine-mapped window with the reason it was chosen (its hits, the lead variant, its p and
where it came from: a stratum, `meta`, or both).

The threshold is the paper's 5 × 10⁻⁶, not the genome-wide 5 × 10⁻⁸ the other fine-mapping methods here use
(`fm_region_p`): MultiSuSiE is calibrated on any locus, and a looser threshold finds the loci where the strata
together are stronger than each alone. Set `MSUS_HIT_P=5e-8` (or `multisusie_hit_p`) to fine-map genome-wide
significant loci only.

On the SLURM route the meta-analysis is STEP 2's pooled file (`POOLED.ivw_descriptive.sumstats.gz`), whose
`## method=` must be the IVW fixed effect; when that file is absent it is computed from the strata the same way.
The Nextflow route has no pooled file and always computes it (`--meta compute`).

## 7. The fit

`bin/run_multisusie.py`, one window: MultiSuSiE's `multisusie_rss` (package commit a89e091, pinned) with `L` = 10,
`rho` = 0.75 between every two strata, coverage 0.95, `low_memory_mode`, the package's own prior-variance
estimation, and the residual variance as below. Every setting, the package commit, the sha256 of the inputs, and
per stratum N, events, `varY`, the population size and the censoring counts go into the `##` header of both output
tables.

**When a fit fails.** With the residual variance estimated, the package can stop on a window where its estimate goes
below 0 ("minimum residual variance less than 0 ... mismatch between the correlation matrix and association
statistics"); in simulation this happened in strata with few events. The window is then fitted again with the
residual variance fixed at `varY`, and the header says so (`## residual_variance=fixed at varY (refit: ...)`).
`MSUS_RESIDUAL_VARIANCE=fixed` fixes it from the start (section 5 compares the two). A window that fails even then
writes nothing and the task exits 4.

**Convergence.** A window that has not converged within `MSUS_MAX_ITER` (100) iterations is still written, with
`## converged=false`, and its QC verdict `multisusie_converged` is `FAIL`; the merge then stops at its gate
(section 10).

**Purity** is computed by the pipeline, from the LD: the smallest, over pairs of variants in a set, of the largest
|r| over the strata in which both are uncensored. A set with purity below `MSUS_PURITY_FLAG` (0.5) is **flagged**
(`PURITY_FLAG low`), never dropped. Such a set is spread over many weakly correlated variants and says little
about where the signal is; SuSiE drops these by default. Report sets with purity ≥ 0.5, and read a flagged one as
"there is probably a signal in this window, not localised".

## 8. Settings

One default per setting, on both routes; `tests/test_multisusie.sh` checks that the Nextflow defaults equal the
SLURM ones.

| SLURM (`bin/run_record.sh`, `config/gwas_settings.txt`) | Nextflow (`nextflow.config`) | default | what |
|---|---|---|---|
| `RUN_MULTISUSIE` | `single_trait_fm = 'multisusie'` (or `multi_ancestry_fm`) | false / on | run it |
| `MSUS_HIT_P` | `multisusie_hit_p` | 5e-6 | hit threshold |
| `MSUS_MAF` | `multisusie_maf` | 0.01 | MAF for a hit and for a variant to be fine-mapped |
| `MSUS_WINDOW_MB`, `MSUS_STEP_MB` | `multisusie_window_mb`, `multisusie_step_mb` | 3, 1 | window length and step |
| `MSUS_EXCLUDE` | `multisusie_exclude` | the three GRCh38 regions | long-range-LD regions (`none` for no exclusion) |
| `MSUS_L` | `multisusie_L` | 10 | single effects per window |
| `MSUS_RHO` | `multisusie_rho` | 0.75 | prior correlation of a causal effect between two strata (below 1) |
| `MSUS_MAC_MIN` | `multisusie_mac_min` | 20 | censoring threshold per stratum |
| `MSUS_COVERAGE` | `multisusie_coverage` | 0.95 | credible-set coverage |
| `MSUS_PURITY_FLAG` | `multisusie_purity_flag` | 0.5 | purity below which a set is flagged |
| `MSUS_RESIDUAL_VARIANCE` | `multisusie_residual_variance` | estimate | `estimate` (refit fixed when that fails) or `fixed` |
| `MSUS_MAX_ITER` | `multisusie_max_iter` | 100 | iterations |
| `MSUS_ARRAY_MAX`, `MSUS_CPUS`, `MSUS_MEM`, `MSUS_TIME` | `conf/base.config` | 50, 2, 32G, 4:00:00 | window jobs at a time and their resources |
| `QC_GATE_OVERRIDE` | `multisusie_gate_override` | empty | let a failed gate through, recorded |

Every SLURM value is in the run record's `params.tsv`, with where it came from.

## 9. Outputs

Per trait (SLURM: `results/multisusie/<trait>/`; Nextflow: `<outdir>/fine_mapping/multi_ancestry/<trait>/multisusie/`):

| file | what |
|---|---|
| `inputs/strata.tsv`, `inputs/<S>.samples.txt` | per stratum: N, events, `varY` and where it came from, the tested samples, the null model and table used, with md5s |
| `windows.tsv` | the fine-mapped windows and the reason each was chosen |
| `hits.tsv` | every variant that met a p-value rule, with its status (`hit`, `excluded_long_range_ld`, `untestable`) |
| `windows/<window>/pip.tsv`, `credible_sets.tsv` | one window's fit (and, on SLURM, its per-stratum slices) |
| `pip.tsv.gz` (Nextflow: `<trait>.multisusie.pip.tsv.gz`) | one row per variant: the PIP by the merge rule, the posterior mean and SD per stratum, the censoring per stratum, the credible set |
| `credible_sets.tsv` (Nextflow: `<trait>.multisusie.credible_sets.tsv`, and `.flat.tsv` without the `##` lines) | one row per credible set: status, size, coverage, purity and its flag, lead variant and its PIP, the variants |

Column by column, and the `##` lines: `docs/SUMSTATS_SCHEMA.md`, "MultiSuSiE fine-mapping".

**The merge rule.** The windows overlap, so a variant can be fine-mapped up to three times. Its PIP is the paper's:
the PIP from the window whose central 1 Mb holds it (`PIP_RULE central`); when no fine-mapped window has it in its
central part, the smallest of its PIPs (`min_of_<k>`). Its posterior means, SDs, censoring and credible set come
from that same window. A credible set is `central` when its lead variant is in its window's central 1 Mb (the sets
to report), `edge_dup` when its lead is off-centre and another fine-mapped window has it centrally (that window
reports it; listed, not counted), and `edge` when no fine-mapped window has it centrally (counted, flagged).

The posterior means are on the scale of the one-step `BETA_TOTAL` (the score estimate). For an effect size to
report, use the exact refits of the GWAS tables (`*_EXACT`, `docs/methods/SPA_CORRECTION.md` section 12).

## 10. QC verdicts and gates

| verdict | filed by | what it says |
|---|---|---|
| `multisusie_inputs` | `bin/multisusie_inputs.R` | `PASS`; `FAIL` (and the job stops) when a stratum's null model or table is missing, they disagree on the model, N or events, `varY` cannot be computed, or the trait is binary |
| `multisusie_windows` | `bin/multisusie_windows.py` | `PASS`, or `INFO` when there is no hit (no window). On an input problem (a table unreadable or missing a column, a pooled file that is not the IVW fixed effect) the script exits 2 and files nothing, so the gate stops on the missing verdict |
| `multisusie_converged` | `bin/run_multisusie.py`, every window | `PASS`; `FAIL` when the window did not converge, or failed even with the residual variance fixed |
| `multisusie_merge` | `bin/multisusie_merge.py` | `PASS`; `FAIL` when a window of `windows.tsv` has no results; `INFO` when there is no window |

SLURM: the plan job requires the first two before it submits any window (`QC_REQUIRE_MULTISUSIE_PLAN`); the merge
job writes its outputs, then requires all four (`QC_REQUIRE_MULTISUSIE`) and stops with exit 3 on a failed or missing
one. Like every gate of a launch, it reads the launch's whole `qc/` folder, so a window of one trait that did not
converge stops the merge of every trait merged after it; `QC_GATE_OVERRIDE=multisusie_converged` proceeds and is
recorded (`docs/WORKFLOW.md` section 10).

Nextflow: `MULTISUSIE_MERGE` collects the trait's own verdicts (plan and windows) and runs the same gate on them
after writing its outputs; a failed gate fails the task, so its outputs are not published. `multisusie_gate_override`
is the override, recorded in the task's `qc/`. This is the only gate on the Nextflow path.

## 11. Running it

**SLURM.** With `RUN_MULTISUSIE=true` the launcher submits, per survival and quantitative trait, a plan job after the
trait's combine job. The plan job:

1. reads each stratum's null model (`results/gwas/<trait>/<S>/null_model.rds`) and table;
2. chooses the windows and writes each stratum's slice of each window;
3. passes its gate, then submits one array task per window (at most `MSUS_ARRAY_MAX` at a time) and the merge job,
   `afterok` on the array.

Its strata are the bundle's (`STRATA_LIST`) that have a table and a null model. Their tables must have been made with
this launch's sample exclusions (`EXCLUDE_SAMPLES`), as for MR-MEGA. The window tasks read the bundle's phased dose
VCFs (`HANDOFF_DIR/genotypes/chr{chr}.phased.dose.vcf.gz`) with the gwas-r env's bcftools, and run MultiSuSiE in the
gwas-py env.

```bash
DRY_RUN=1 bash slurm/submit_multisusie.sh os        # the strata, the settings and what it would submit
sbatch <site args> slurm/submit_multisusie.sh os    # one trait by hand (the plan job; it submits the rest)
MSUS_LOCAL=1 bash slurm/submit_multisusie.sh os     # every step in this shell, one window after another
```

The window jobs' ids are added to the run record's `jobs.tsv`. The launch's finalise job is submitted before the
windows are known and does not wait for them, so their trace rows appear when the run record is finalised again.

**Nextflow.** With `fine_mapping = true` and `related_traits = false`, `single_trait_fm = 'multisusie'` (the default)
fine-maps each survival and quantitative trait across its Tractor-GENESIS groups (AAC and LATINO). It needs
`run_tractor = true` and stops at the start otherwise, naming the alternative (`susie-me`). `multi_ancestry_fm =
'multisusie'` does the same when `related_traits = true`. MG-FLASH-FM (`mg-flash-fm`, the default there) and
SuSiE-ME stay available; no method was removed.

When MultiSuSiE is selected, `TRACTOR_GENESIS` keeps each group's null model (`--null_model_rds`). The fine-mapping
reads it with the group's table and the VCF that `PLINK_TO_VCF` made for the group, which is the genotype the group
was tested on. There are three processes:

- `MULTISUSIE_PLAN`: the inputs and the windows, one task per trait;
- `MULTISUSIE_FIT`: one task per window;
- `MULTISUSIE_MERGE`: the merge and the gate, one task per trait.

All three use one conda environment (`modules/local/multisusie/environment.yml`, with R, Python, MultiSuSiE and
bcftools, pinned as in `envs/`). The container is a placeholder (`your-registry/multisusie:latest`): build one
from that environment before a container run. Nextflow is not installed in the test environment. The three script
blocks are run by `tests/test_multisusie.sh` (through `tests/nf_script_extract.py`) and give the same PIPs as the
SLURM route, and `tests/nf_audit.py` checks the wiring.

## 12. Environment and tests

MultiSuSiE (GPL-3) and numba are installed by pip from the pinned commit in `envs/gwas-py.yml`
(`git+https://github.com/jordanero/MultiSuSiE@a89e091d45297d983118438f116c3eb5bc1219ed`). `envs.tsv` records the
yml's sha256, and `bin/check_envs.sh` checks that both import.

`tests/test_multisusie.sh` (about 2 min with `--fast`, under 3 min with the simulation, on 4 cores) checks:

- the window rules, the exclusions and the validity-floor hit rule;
- the allele-misalignment refusal;
- that the LD equals numpy's `corrcoef` and is symmetric with a unit diagonal (and equals plink2's after the sign
  change, when plink2 is on `PATH`);
- a quantitative toy with three strata end to end (the causal variant's PIP above 0.9);
- the refusals, the residual-variance refit, non-convergence and the merge rule;
- the Cox simulation;
- the SLURM route under fake `sbatch`;
- the Nextflow route's settings, environment, wiring and script blocks.

`tests/test_chassis.sh` runs it with `--fast` and checks the launcher's STEP 2c.

## 13. Limits, and where this differs from the paper

- **Survival traits** use our adaptation (section 5), checked by simulation, not by the paper. Fine-mapping of a
  Cox model with few events is limited: a stratum with fewer than 20 events is left out, and estimates in small
  strata are noisy. When the residual-variance estimate fails, the fixed-variance refit is used and said.
- **Binary traits** (MRD) are refused. The paper's conditions for a liability-scale binary analysis are not
  checked here.
- **The test fine-mapped is the total-dose test** (`BETA_TOTAL`), one effect per variant and stratum, not the
  ancestry-specific Tractor terms.
- **Admixed strata.** In AAC and LATINO the in-sample LD mixes the ancestral backgrounds in the proportions of that
  stratum. That is correct for the stratum's total-dose test, which was computed on the same samples. Admixture LD
  that reaches beyond the 3 Mb window is not modelled.
- **Relatives.** Where a stratum was fitted with the GRM (the survival frailty model, or the GENESIS mixed model of
  `mrd_level`), the estimates account for relatedness but the LD is the plain sample correlation of every tested
  sample.
- **Low-purity sets** are reported and flagged, not filtered (section 7).
- **Differences from the paper's procedure**: in-sample LD on the tested samples (the paper: LDStore2 on everyone
  genotyped); the p-consistent SE (`SE_P_TOTAL`); censoring also on the validity floor for survival traits;
  exclusions applied to the hits, not to the windows' contents.
- **Not tested here**: a real Nextflow run (not installed), and the GENESIS and coxme null models end to end (not
  installed). The null-model reader is tested on objects of the same shape as the adapter's (a Cox null with its
  type and events; a GENESIS-like fit with marginal residuals), not on nulls fitted by GENESIS or coxme.

## References

- Rossen J, Shi H, Strober BJ, Zhang MJ, Kanai M, McCaw ZR, Liang L, Weissbrod O, Price AL. MultiSuSiE improves
  multi-ancestry fine-mapping in All of Us whole-genome sequencing data. *Nat Genet* 58:67-76 (2026).
  doi:10.1038/s41588-025-02450-5. Software: github.com/jordanero/MultiSuSiE (GPL-3), commit a89e091.
- Zou Y, Carbonetto P, Wang G, Stephens M. Fine-mapping from summary data with the "Sum of Single Effects" model.
  *PLoS Genet* 18:e1010299 (2022). doi:10.1371/journal.pgen.1010299.
- Wang G, Sarkar A, Carbonetto P, Stephens M. A simple new approach to variable selection in regression, with
  application to genetic fine mapping. *J R Stat Soc B* 82:1273-1300 (2020). doi:10.1111/rssb.12388.
