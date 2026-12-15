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
| LD | in-sample | signed r on the ALT hard-call dose, on exactly the samples the stratum's test used, with the null model's covariates regressed out (section 4) |
| `varY` | null model | quantitative: the variance of the covariate-residualized phenotype (the null model's marginal residuals), as the paper recomputed `Y'Y` after residualizing the covariates; survival: 1 (section 5) |
| population size `n` | null model | N, for both (survival: section 5) |
| minor allele count | `MAC_STRATUM` | a variant is censored in a stratum where it is below `MSUS_MAC_MIN` (20, the paper's rule) |

The samples, N, events, `varY` and the covariates are read from the stratum's cached null model (`null_model.rds`,
the one every chromosome's test was computed against) by `bin/multisusie_inputs.R`, and N and events are checked
against the table's own `## n=` and `## n_events=` lines; a mismatch stops the run. The covariates are the null
model's model matrix (PCs included) for a quantitative trait, and for a Cox null its covariate matrix and its Cox
strata (as indicator columns), read from the null's `null_ops` (`bin/tractor_model.R`); a null that declares
covariates the reader cannot find stops the run. They go to `inputs/<S>.covariates.tsv`.

A variant ID that appears twice in a stratum's table stops the run, naming it (the windows step and the fit: which
row is the estimate cannot be chosen, and in the computed meta-analysis it would count twice). An infinite `b` or SE
stops the fit (MultiSuSiE would turn it into a made-up z); `NA` is the way to say "no estimate".

**Which variants.** In a window, the variants fine-mapped are the union over strata of those with MAF > 0.01 in at
least one stratum. Where a stratum has no estimate for a variant (absent, not tested, MAC below 20, or, for a
survival trait, `TESTABLE_TOTAL` not 1, the validity floor), the variant is **censored** there: MultiSuSiE zeroes
its row in that stratum, so the other strata still inform it. Each count is written in the window's header and as
`CENSORED_<S>` per variant (`absent`, `no_estimate`, `mac`, `untestable`).

**Strata left out.** A survival stratum with fewer events than `MSUS_MAC_MIN` cannot pass the censoring anywhere, so
`bin/multisusie_inputs.R` leaves it out of the plan: it is printed, written to `inputs/excluded.tsv` with the reason,
and named in the `multisusie_inputs` verdict. The plan then counts the strata again (SLURM and Nextflow alike); with
fewer than two left, the trait is **not fine-mapped**: the verdict is `INFO`, the plan writes no window, and it exits
0 (`bin/multisusie_windows.py --min_strata`, default 2, does the same for any list of fewer strata). A fit given such
a stratum anyway (an older `strata.tsv`, `--mac_min` raised at the fit) refuses it. A window in which only one
stratum is left uncensored is fitted, warned about, and counted by the merge (section 10): it is a single-ancestry
SuSiE fit, not a multi-ancestry one.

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
  that the VCF does not have, stops the run naming it. Nothing is flipped silently;
- **the covariates**: the null model's covariates (section 3: the PCs, sex and the other model terms; for a Cox null
  also its strata) are regressed out of the standardized genotypes, which are then standardized again before the
  correlation is taken (`multisusie_common.adjust_for_covariates`: a least-squares fit on `[1, covariates]`).
  The estimates were adjusted for those covariates, so the LD that matches them is that of the adjusted
  genotypes: two variants whose frequencies differ along a PC are correlated in the raw genotypes through that PC
  alone, and SuSiE-RSS reads such a correlation as LD the estimates do not have. A variant that is constant once
  the covariates are regressed out but has an estimate stops the run. The window's header names the covariates per
  stratum and gives the largest change in |r| the adjustment made (`## ld_max_change=`).

The matrix is float32, checked symmetric with a unit diagonal. It is computed with bcftools and numpy rather than
plink2: plink2 v2.00a6 signs r on the minor allele, not on the ALT allele, so its r has the wrong sign wherever ALT
is the major allele. The test suite checks the unadjusted matrix against numpy's `corrcoef` and, where plink2 is on
`PATH`, against plink2's after that sign change, and the adjustment against numpy's least squares (and that it
removes the correlation a group covariate alone creates).

The paper computed its LD on all genotyped individuals, including those with a missing phenotype, and showed by
simulation that this makes little difference. This pipeline uses exactly the tested samples.

## 5. Survival traits: the Cox adaptation

MultiSuSiE is written for a linear model. From each stratum's `b`, `s`, LD, `varY` and population size `n` it
rebuilds, per variant, what the linear model would have seen:

- `sigma2_j = varY (n - 1) / (z_j^2 + n - 2)` with `z_j = b_j / s_j` (the residual variance left after fitting
  variant `j` alone),
- `X'X_jj = sigma2_j / s_j^2` and `X'y_j = sigma2_j b_j / s_j^2`, the off-diagonal of `X'X` from the LD,

and, unless it is fixed, estimates the residual variance from them (its expected residual sum of squares over `n`).

A Cox model has no `Y'Y`. Its partial log-likelihood near `beta = 0` is, to second order,
`U' beta - beta' I beta / 2`, with the score `U_j = b_j / s_j^2` and the information `I = D^1/2 R D^1/2`
(`D = diag(1 / s_j^2)`, `R` the LD). That is exactly the log-likelihood of a linear model with `X'X = I`,
`X'y = U` and **residual variance 1**. So the pipeline gives a survival stratum:

- `b` = the log hazard ratio and `s` = its p-consistent SE (the information is carried by `s`: about events ×
  var(dose));
- `varY` = 1;
- `n` = **N**, the number of children in the stratum (`MSUS_SURVIVAL_N=n`, the default);
- the residual variance **fixed** at `varY` = 1 (`MSUS_RESIDUAL_VARIANCE=auto`, the default, which fixes it for a
  survival trait and estimates it for a quantitative one).

With `n` = N, `z^2` is a small share of `n` and `sigma2_j` is close to 1, so the rebuilt `X'X` and `X'y` are the
Cox expansion's `I` and `U`; fixing the residual variance at 1 keeps the expansion's curvature. The minor-allele-count
censoring is on `MAC_STRATUM` as it is (MultiSuSiE censors on `min(mac, 2n - mac)`, which with `n` = N is the minor
allele count).

**Why not `n` = events.** An earlier version of this adaptation set `n` to the number of events, on the argument that
the Cox information is about events × var(dose). But that information already reaches MultiSuSiE through `s`; `n` only
enters `sigma2_j` and the residual-variance estimate. With `n` = events, a strong variant's `z^2` is a large share of
`n`: with 30 events and `z` = 4, `sigma2_j = 29 / 44 = 0.66`, against `299 / 314 = 0.95` with N = 300. The linear model
then believes the variant explains a third of the phenotype's variance, and with the residual variance estimated the
PIPs become over-confident (with it fixed at 1, `n` = events is not: the `events : fixed` rows below). The simulation
shows it: with few events and strong effects, `n` = events with the residual variance estimated puts PIP > 0.9 on 26
non-causal variants where calibrated PIPs expect 0.55, and its credible sets hold a causal variant 86 % of the time
instead of 95 %. `n` = events is kept only as a comparison (`MSUS_SURVIVAL_N=events`, said in the header as a comparison
arm).

This is our adaptation, not the paper's: the paper fine-mapped 14 quantitative traits. It is checked by simulation
(`tests/multisusie/sim_cox.py`): K strata with different LD (haplotypes from different founder sets), one or two
causal variants with a log hazard ratio ±U(lo, hi) in every stratum, exponential event times censored to a set
share of events, the one-step Cox estimate per stratum and variant (checked against R's `coxph` on one replicate),
and the pipeline's own LD and fit functions, called through the same helpers `bin/run_multisusie.py` uses
(`residual_variance_policy`, `survival_population_size`, `mac_for_package`), so a change of default is what is
simulated. A calibrated PIP keeps the false discovery rate at PIP > t at or below 1 − t, the false discoveries at
PIP > 0.9 near their expectation Σ(1 − PIP) (a one-sided Poisson test), and 95 % credible sets holding a causal
variant about 95 % of the time. The gate on the pipeline arm: FDR ≤ 0.10 at PIP > 0.9 and ≤ 0.5 at PIP > 0.5, the
Poisson P ≥ 0.001, coverage ≥ 0.90 (on at least 50 sets), at least 30 discoveries at PIP > 0.9, at most 5 % of fits
failed.

100 replicates per scenario, 150 variants each (15 Dec 2026; 73-78 s per scenario for the four arms on one core).
"Scope" is how strong the causal variants are relative to the events: `z^2` / events over causal variant × stratum.
Arms are `n : residual variance`; the first row of each table is the pipeline's default.

**base** (seed 2026): N 300, 550, 800; 20, 30, 40 % with an event (about 60, 165, 320 events); |log HR| U(0.2, 0.4);
`z^2` / events median 0.032, 90th percentile 0.097.

| arm | causal | power, PIP > 0.9 | FDR, PIP > 0.9 [95 % CI] | expected false discoveries | Poisson P | power, PIP > 0.5 | FDR, PIP > 0.5 | credible sets | coverage | refits |
|---|---|---|---|---|---|---|---|---|---|---|
| N : fixed (pipeline) | 139 | 0.453 | 0.016 [0.003, 0.083] (1 of 64) | 0.99 | 0.63 | 0.647 | 0.143 of 105 | 68 | 0.971 | 0 |
| events : estimate | 139 | 0.482 | 0.056 [0.022, 0.136] (4 of 71) | 1.22 | 0.036 | 0.662 | 0.140 of 107 | 73 | 0.945 | 0 |
| N : estimate | 139 | 0.468 | 0.044 [0.015, 0.122] (3 of 68) | 1.17 | 0.11 | 0.655 | 0.150 of 107 | 69 | 0.971 | 0 |
| events : fixed | 139 | 0.446 | 0.016 [0.003, 0.085] (1 of 63) | 1.13 | 0.68 | 0.626 | 0.103 of 97 | 66 | 0.985 | 0 |

**strong_few** (seed 11): N 300, 550, 800; 10, 15, 20 % with an event (about 30, 83, 160); |log HR| U(0.6, 0.9);
`z^2` / events median 0.195, 90th percentile 0.424.

| arm | causal | power, PIP > 0.9 | FDR, PIP > 0.9 [95 % CI] | expected false discoveries | Poisson P | power, PIP > 0.5 | FDR, PIP > 0.5 | credible sets | coverage | refits |
|---|---|---|---|---|---|---|---|---|---|---|
| N : fixed (pipeline) | 150 | 0.967 | 0.007 [0.001, 0.038] (1 of 146) | 0.63 | 0.47 | 0.987 | 0.039 of 154 | 146 | 0.993 | 0 |
| events : estimate | 150 | 0.967 | **0.152** [0.106, 0.213] (26 of 171) | 0.55 | **2e-34** | 0.987 | 0.213 of 188 | 172 | **0.855** | 12 |
| N : estimate | 150 | 0.973 | 0.007 [0.001, 0.038] (1 of 147) | 0.56 | 0.43 | 0.987 | 0.026 of 152 | 148 | 0.993 | 0 |
| events : fixed | 150 | 0.940 | 0.007 [0.001, 0.039] (1 of 142) | 0.63 | 0.47 | 0.980 | 0.026 of 151 | 143 | 0.993 | 0 |

**imbalanced** (seed 43): N 200, 800, 2,000; 10, 15, 20 % with an event (about 20, 120, 400); |log HR| U(0.5, 0.8);
`z^2` / events median 0.158, 90th percentile 0.341.

| arm | causal | power, PIP > 0.9 | FDR, PIP > 0.9 [95 % CI] | expected false discoveries | Poisson P | power, PIP > 0.5 | FDR, PIP > 0.5 | credible sets | coverage | refits |
|---|---|---|---|---|---|---|---|---|---|---|
| N : fixed (pipeline) | 155 | 0.987 | 0.000 [0.000, 0.024] (0 of 153) | 0.05 | 1 | 1.000 | 0.049 of 163 | 154 | 1.000 | 0 |
| events : estimate | 155 | 0.994 | 0.094 [0.059, 0.147] (16 of 170) | 0.48 | **3e-19** | 1.000 | 0.148 of 182 | 168 | 0.917 | 16 |
| N : estimate | 155 | 0.987 | 0.013 [0.004, 0.046] (2 of 155) | 0.18 | 0.015 | 1.000 | 0.072 of 167 | 155 | 1.000 | 0 |
| events : fixed | 155 | 0.987 | 0.000 [0.000, 0.024] (0 of 153) | 0.13 | 1 | 1.000 | 0.019 of 158 | 154 | 1.000 | 0 |

Every fit converged and none failed. The pipeline's arm passes its gate in all three; `n` = events with the
residual variance estimated fails it where the causal variants are strong relative to the events (strong_few:
FDR, Poisson and coverage; imbalanced: Poisson), and needs the refit of section 7 in 12-16 % of replicates there.
In the base scenario, where `z^2` is a small share of the events, the four arms agree. The pipeline arm's false
discoveries at PIP > 0.9 match what its PIPs expect (1 against 0.99, 1 against 0.63, 0 against 0.05), its coverage
is 0.97-1.00, and its power at PIP > 0.9 is within 0.03 of the other arms'.

What this covers and what it does not: three strata of 200-2,000 with 10-40 % events, |log HR| 0.2-0.9, one or two
causal variants shared by every stratum, no relatives, no covariates. `tests/test_multisusie.sh` re-runs these three
scenarios (100 replicates each, about 2 min on one core) and fails when the pipeline arm fails its gate, or when
strong_few no longer shows `n` = events failing. `tests/sim/sim_multisusie_cox.sh` runs ten scenarios at cluster scale
(500 replicates of 400 variants; base, imbalanced, few events, larger strata, weaker effects, four strata, strong_few,
imbalanced with strong effects, a causal variant in one stratum only, a causal variant rare in one stratum), one array
task each with the pipeline arm and the three comparisons: about 15-25 min per task (measured on 10 replicates), under 1
GB; its header gives the commands. Its results are not in this document yet.

## 6. Which loci: the windows

The paper's rule (`bin/multisusie_windows.py`):

- **a hit** is a variant with `P_TOTAL` < `MSUS_HIT_P` (5 × 10⁻⁶) in at least one stratum with MAF > 0.01 there, or
  with `P_TOTAL` < 5 × 10⁻⁶ in the IVW fixed-effect meta-analysis with MAF > 0.01 in at least one stratum;
- for a survival trait, a p-value counts only through a test whose validity flag is 1 (`TESTABLE_TOTAL`, decision
  SP-3; the meta-analysis's flag is 1 only when every stratum estimate in it is). The variants that would have been
  hits only through an untestable test are listed in `hits.tsv` with status `untestable` and counted in the header
  and the log. A quantitative trait is not filtered, and the header says so;
- hits inside the three long-range-LD regions (`MSUS_EXCLUDE`; GRCh38 defaults chr6:27-34 Mb, chr8:7-13 Mb,
  chr11:45-58 Mb, as in the paper) are not used to choose a window (listed as `excluded_long_range_ld`, counted per
  region in the header, the log and the QC message). A window chosen by another hit is not cut where it overlaps such
  a region;
- **windows** are 3 Mb long (`MSUS_WINDOW_MB`) and start every 1 Mb (`MSUS_STEP_MB`) from coordinate 1, so they
  overlap. A window is fine-mapped when its **central 1 Mb** holds a hit; the first window of a chromosome also
  counts a hit in its first Mb.

`windows.tsv` lists each fine-mapped window with the reason it was chosen (its hits, the lead variant, its p and
where it came from: a stratum, `meta`, or both).

**The MHC is not fine-mapped by default.** The chr6 region holds the MHC (GRCh38 chr6:28,510,120-33,480,577), so an
HLA hit is listed in `hits.tsv` as `excluded_long_range_ld` and labelled `(MHC)` in the counts, and no window is
chosen for it. The three regions are excluded, as in the paper, because their LD reaches beyond a 3 Mb window. In a
leukaemia study an HLA association may matter; to fine-map it anyway, drop the chr6 region and keep the other two:
`MSUS_EXCLUDE=chr8:7000000-13000000,chr11:45000000-58000000` (Nextflow: `multisusie_exclude`). Read such a window with
care: the dose VCF's SNP-level LD in the MHC does not describe HLA alleles, and a credible set there is likely to be
large and impure. The bounds are GRCh38 and whole megabases; from an hg19 source the MHC is about 32 kb lower, which
these bounds still cover.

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
estimation, and the residual variance as below. Every setting, the package commit, the sha256 of the inputs (the
windows table, the slices, the samples and covariates files), and per stratum N, events, `varY`, the population
size, the covariates and the censoring counts go into the `##` header of both output tables, with the number of
strata fitted (`## n_strata_fitted=`) and the memory estimate (`## memory=`).

**Before the fit.** An earlier fit's outputs in the window's folder are removed first, so a run that fails leaves no
outputs for the merge to take. The memory the window needs is estimated (K + 2 dense P × P float32 matrices for K
strata and P variants, plus two genotype matrices per stratum, × 1.2) and compared with the task's limit
(`--mem_limit`; on SLURM the job's `SLURM_MEM_PER_NODE`, or `SLURM_MEM_PER_CPU` × `SLURM_CPUS_PER_TASK`; on
Nextflow the task's memory); a window that would not fit stops with exit 2, its `multisusie_converged` verdict
`FAIL`, and the message to raise `MSUS_MEM` (SLURM) or the `MULTISUSIE_FIT` memory (Nextflow), instead of being
killed without a word. Without a known limit this is not checked, and the header says so.

**The residual variance.** `MSUS_RESIDUAL_VARIANCE=auto` (the default) fixes it at `varY` for a survival trait
(section 5) and lets the package estimate it for a quantitative one; `estimate` and `fixed` apply one choice to both.
With it estimated, the package can stop on a window where its estimate goes below 0 ("minimum residual variance less
than 0 ... mismatch between the correlation matrix and association statistics"). The window is then fitted again
with the residual variance fixed at `varY`, and the header says so (`## residual_variance=fixed at varY (refit:
...)`). A window that fails even then writes nothing and the task exits 4.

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
| `MSUS_RESIDUAL_VARIANCE` | `multisusie_residual_variance` | auto | `auto` (fixed for survival, estimated for quantitative), `estimate` (refit fixed when that fails) or `fixed` |
| `MSUS_SURVIVAL_N` | `multisusie_survival_n` | n | population size of a survival stratum: `n` (N) or `events` (a comparison only; section 5) |
| `MSUS_MAX_ITER` | `multisusie_max_iter` | 100 | iterations |
| `MSUS_ARRAY_MAX`, `MSUS_CPUS`, `MSUS_MEM`, `MSUS_TIME` | `conf/base.config` | 50, 2, 32G, 4:00:00 | window jobs at a time and their resources |
| `QC_GATE_OVERRIDE` | `multisusie_gate_override` | empty | let a failed gate through, recorded |

Every SLURM value is in the run record's `params.tsv`, with where it came from. Each is checked against its domain
before anything runs (`rr_check_domains`): `MSUS_HIT_P`, `MSUS_RHO` and `MSUS_COVERAGE` strictly between 0 and 1;
`MSUS_MAF` from 0 up to 0.5; `MSUS_MEM` a Slurm memory (`32G`, `4000M`); `MSUS_TIME` a Slurm time (`4:00:00`,
`1-00:00:00`); `MSUS_RESIDUAL_VARIANCE` and `MSUS_SURVIVAL_N` one of their values.

## 9. Outputs

Per trait (SLURM: `results/multisusie/<trait>/`; Nextflow: `<outdir>/fine_mapping/multi_ancestry/<trait>/multisusie/`):

| file | what |
|---|---|
| `inputs/strata.tsv`, `inputs/<S>.samples.txt`, `inputs/<S>.covariates.tsv` | per stratum: N, events, `varY` and where it came from, the tested samples, the null model's covariates, the null model and table used, with md5s |
| `inputs/excluded.tsv` | the strata left out by the plan (a survival stratum with fewer events than `MSUS_MAC_MIN`) and why |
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
| `multisusie_inputs` | `bin/multisusie_inputs.R` | `PASS` (naming any stratum left out); `INFO` when fewer than two strata are left (not fine-mapped, exit 0); `FAIL` (and the job stops) when a stratum's null model or table is missing, they disagree on the model, N or events, `varY` or the declared covariates cannot be read, or the trait is binary |
| `multisusie_windows` | `bin/multisusie_windows.py` | `PASS`, or `INFO` when there is no hit (no window) or fewer than two strata (not fine-mapped). On an input problem (a table unreadable or missing a column, a variant ID twice, a pooled file that is not the IVW fixed effect) the script exits 2 and files nothing, so the gate stops on the missing verdict |
| `multisusie_converged` | `bin/run_multisusie.py`, every window | `PASS`; `FAIL` when the window did not converge, failed even with the residual variance fixed, or would not fit in the task's memory |
| `multisusie_merge` | `bin/multisusie_merge.py` | `PASS`; `INFO` when there is no window, or when some windows were fitted on a single stratum (counted); `FAIL` when every window was. `FAIL` and exit 2 when a window of `windows.tsv` has no results, was fitted from another `windows.tsv` (its `## input_sha256=windows` is not this file's: the plan was rerun after the fit), has no `## n_strata_fitted=` (an older fit), or the windows were fitted with different settings |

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

Its strata are the bundle's (`STRATA_LIST`) that have a table and a null model, less those `bin/multisusie_inputs.R`
leaves out (section 3), counted again before the windows are chosen. Their tables must have been made with this
launch's sample exclusions (`EXCLUDE_SAMPLES`), as for MR-MEGA. The window tasks read the bundle's phased dose VCFs
(`HANDOFF_DIR/genotypes/chr{chr}.phased.dose.vcf.gz`) with the gwas-r env's bcftools, and run MultiSuSiE in the
gwas-py env, with numba's cache under `TMPDIR` (`NUMBA_CACHE_DIR`; the env's own folder may not be writable).

```bash
DRY_RUN=1 bash slurm/submit_multisusie.sh os        # the strata, the settings and what it would submit
sbatch <site args> slurm/submit_multisusie.sh os    # one trait by hand (the plan job; it submits the rest)
MSUS_LOCAL=1 bash slurm/submit_multisusie.sh os     # every step in this shell, one window after another
```

The window jobs' ids are added to the run record's `jobs.tsv`. The launch's finalise job is submitted before the
windows are known and does not wait for them, so their trace rows appear when the run record is finalised again.
Each window writes its own trace row (`multisusie_window_<i>`), also when `MSUS_LOCAL=1` runs every window inside one
Slurm job.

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
(`git+https://github.com/jordanero/MultiSuSiE@a89e091d45297d983118438f116c3eb5bc1219ed`), so `git` is listed in that
yml and in the module's `environment.yml` (a fresh conda environment has none). `envs.tsv` records the yml's sha256,
and `bin/check_envs.sh` checks that both import.

`tests/test_multisusie.sh` checks (the `--fast` run skips the simulation):

- the window rules, the exclusions (the MHC labelled), the validity-floor hit rule, duplicate IDs, too few strata;
- the policy helpers (N and the fixed residual variance for survival) and the covariate adjustment of the LD;
- the allele-misalignment refusal;
- that the LD equals numpy's `corrcoef` and is symmetric with a unit diagonal (and equals plink2's after the sign
  change, when plink2 is on `PATH`);
- a quantitative toy with three strata end to end (the causal variant's PIP above 0.9), its header (covariates,
  strata fitted, memory);
- the refusals (an infinite estimate, a duplicate ID, a window too big for its memory), the removal of an earlier
  fit's outputs, the residual-variance refit, non-convergence;
- a survival toy: the events floor in the plan, the Cox null's covariates, the survival header, the refusal at the
  fit;
- the merge rule, and the merge's refusal of stale windows, mixed settings and windows without a strata count;
- the Cox simulation (three scenarios, section 5);
- the SLURM route under fake `sbatch`, including `MSUS_LOCAL=1` inside a Slurm job, the events floor and the domains;
- the Nextflow route's settings, environment (git included), wiring and script blocks.

`tests/test_chassis.sh` runs it with `--fast` and checks the launcher's STEP 2c.

## 13. Limits, and where this differs from the paper

- **Survival traits** use our adaptation (section 5: N, `varY` 1, the residual variance fixed), checked by
  simulation in the scenarios listed there, not by the paper. Fine-mapping of a Cox model with few events is
  limited: a stratum with fewer events than `MSUS_MAC_MIN` (20) is left out of the plan, and estimates in small
  strata are noisy. The one-step Cox estimate's quadratic approximation is the basis of the adaptation; it is good
  for the small effects of GWAS loci (checked against `coxph` in the simulation) and less so for very large ones.
- **Binary traits** (MRD) are refused. The paper's conditions for a liability-scale binary analysis are not
  checked here.
- **The test fine-mapped is the total-dose test** (`BETA_TOTAL`), one effect per variant and stratum, not the
  ancestry-specific Tractor terms.
- **Admixed strata.** In AAC and LATINO the in-sample LD mixes the ancestral backgrounds in the proportions of that
  stratum. That is correct for the stratum's total-dose test, which was computed on the same samples. Admixture LD
  that reaches beyond the 3 Mb window is not modelled.
- **Relatives.** Where a stratum was fitted with the GRM (the survival frailty model, or the GENESIS mixed model of
  `mrd_level`), the estimates account for relatedness but the LD is the covariate-adjusted sample correlation of
  every tested sample, not a GRM-whitened one.
- **Covariates.** The LD is adjusted for the null model's fixed covariates (section 4). A null model whose covariates
  cannot be recovered from `null_model.rds` stops the plan; one fitted with none gives centred genotypes only.
- **Low-purity sets** are reported and flagged, not filtered (section 7).
- **Differences from the paper's procedure**: in-sample LD on the tested samples, with the null model's covariates
  regressed out (the paper: LDStore2 on everyone genotyped); the p-consistent SE (`SE_P_TOTAL`); censoring also on
  the validity floor for survival traits; exclusions applied to the hits, not to the windows' contents.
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
