# Fine-mapping time-to-event GWAS results across ancestry groups: a simulation

Written 16 Dec 2026. Everything here is **simulated**. No cohort data, counts or file paths were read; the group
sizes are round, illustrative numbers.

**The question.** The pipeline fine-maps with MultiSuSiE (multi-ancestry SuSiE; `docs/methods/MULTISUSIE.md`), a
method written for quantitative traits. EFS and OS are time-to-event traits analysed with Cox models. Does the
method still give honest answers on Cox results, and is it better than (a) fine-mapping each ancestry group alone or
(c) meta-analysing first and fine-mapping the meta-analysis?

**Short answer** (250 replicates per scenario; tables in section 5):

- When the causal variant acts in **every** group, MultiSuSiE and meta-then-SuSiE find about the same number of
  causal variants (power 0.83 against 0.83 at 20 % events; 0.49 against 0.46-0.47 at 11 %), and both find far more
  than any single group (best single group 0.37 and 0.18).
- When the causal variant acts in **one group only**, meta-then-SuSiE breaks: power 0.02-0.03 and only 55-67 % of
  its credible sets hold a causal variant (the target is 95 %). MultiSuSiE keeps the power of that group analysed
  alone (0.53 against 0.53 at 20 % events, coverage 0.995; 0.19 against 0.17 at 11 %, where its coverage fell to
  0.924, section 6).
- The number of **events**, not the number of people, sets how much each group contributes: the information in a Cox
  estimate equalled events × genotype variance to within 1 % in every scenario.
- Giving MultiSuSiE "n = events" and letting it estimate the residual variance makes it over-confident: 59 false
  variants at PIP > 0.9 over the six scenarios where its own PIPs predict 19. The pipeline's setting (n = N,
  residual variance fixed at 1) gave 32 where 20 were predicted: closer, but not perfect (section 6).

## 1. What was simulated

One replicate (`tests/sim/sim_susie_tte.py`; the data step is `one_replicate`, `tests/multisusie/sim_cox.py:104`):

- **Three ancestry groups, A, B, C**, one locus of 150 variants. Each group's chromosomes are mosaics of its own set
  of founder haplotypes (6, 14 and 9 founders: `tests/multisusie/sim_cox.py:64`), so the groups differ in LD (long
  blocks in A, short in B) and in allele frequency.
- **One or two causal variants** per replicate (at random), with minor allele frequency above 0.1 in every group.
  Log hazard ratio drawn evenly from a range, sign at random.
- **Time to event**: exponential times under a Cox proportional-hazards model; everyone still event-free at a common
  cut-off time is censored, the cut-off chosen so the stated share has an event (`sim_cox.py:120`).
- **Per-group GWAS**: the Cox score test of each variant from the null model, reported as log hazard ratio = U / I,
  SE = 1 / √I, z = U / √I (`tests/multisusie/toy.py:139`). A variant with fewer than 20 minor alleles in a group has
  no estimate there. No covariates, no relatives.
- **Per-group LD**: the correlation of the allele counts in the same people who were tested.

Scenarios (`tests/sim/sim_susie_tte.py:65`):

| scenario | N in A / B / C | share with an event | log hazard ratio | where the effect is |
|---|---|---|---|---|
| shared_20 | 2,000 / 1,200 / 500 | 20 % each | 0.25-0.45 | all groups |
| shared_11 | 2,000 / 1,200 / 500 | 11 % each | 0.25-0.45 | all groups |
| specific_20 | 2,000 / 1,200 / 500 | 20 % each | 0.35-0.55 | group B only |
| specific_11 | 2,000 / 1,200 / 500 | 11 % each | 0.35-0.55 | group B only |
| unequal_rates | 2,000 / 1,200 / 500 | 10 / 20 / 30 % | 0.25-0.45 | all groups |
| few_events | 600 / 400 / 200 | 11 % each | 0.60-0.90 | all groups |

## 2. What was compared

Every fit used the **MultiSuSiE package** (github.com/jordanero/MultiSuSiE, commit `a89e091`, the one the pipeline
pins: `bin/multisusie_common.py:30`), called through the pipeline's own fit function (`bin/run_multisusie.py:329`).
Up to 10 signals per locus, 95 % credible sets; a set is counted only when its variants are in strong LD with each
other (purity ≥ 0.5; `tests/sim/sim_susie_tte.py:195`).

| arm | what it is |
|---|---|
| SuSiE, A / B / C alone | single-ancestry SuSiE-RSS on one group's results and LD. **Run as MultiSuSiE with one population**, which is the SuSiE model. Not susieR. Checked against R's susieR 0.12.35 `susie_rss` on six replicates: where either gave a PIP above 0.5 (3 replicates) the PIPs correlated 1.000 and the largest PIP differed by at most 0.015; where neither did, PIPs differed by at most 0.14 (`tests/multisusie/test_susie_tte.py`, check "susieR") |
| MultiSuSiE (pipeline) | all three groups together, each with its own LD; the pipeline's survival settings: n = N, residual variance fixed at 1, effect correlation between groups 0.75 (`sim_susie_tte.py:163`) |
| MultiSuSiE, n = events, estimated | the same, but told n = number of events and left to estimate the residual variance (`sim_susie_tte.py:168`) |
| meta then SuSiE, LD by N | inverse-variance fixed-effect meta-analysis of the three groups, then one SuSiE fit with an LD matrix averaged over groups in proportion to N (`sim_susie_tte.py:91`, `:106`) |
| meta then SuSiE, LD by information | the same, LD averaged in proportion to each group's Cox information (1 / SE², about events × genotype variance) per variant |

**MESuSiE and how it differs.** The request named "meSusie". What the repository has, and what ran here, is
MultiSuSiE (Rossen et al.). MESuSiE (Gao and Zhou) is a different multi-ancestry SuSiE: for every signal it asks
whether the causal variant is **shared** between ancestries or **specific to one**, and reports a separate
probability for each case; a shared signal has correlated effects, an ancestry-specific one has an effect of zero
elsewhere. MultiSuSiE instead assumes a causal variant is causal in every group and lets the size of the effect
differ by group (it estimates one effect-size variance per group, which can shrink towards zero where there is no
effect). Both read per-group summary statistics and per-group LD, so the Cox adaptation in section 3 would apply to
MESuSiE unchanged. **MESuSiE was not run**: it is not installed here (`requireNamespace("MESuSiE")` is FALSE) and it
is not part of the pipeline.

> **UNVERIFIED.** The description of MESuSiE above, and the contrast with MultiSuSiE, was written from memory of
> the two papers. It was not checked against the papers or the MESuSiE code when this note was written, and nothing
> in this simulation tests it. Check it against Gao and Zhou before quoting it.

## 3. The adaptation points for time-to-event results

- **Which z-score.** SuSiE needs, per variant, an effect and its SE (or their ratio, z). For a Cox model use the
  score test from the null model: z = U / √I. It is what the GWAS already computes, it needs no model refit per
  variant, and it matched R's `coxph` closely on a simulated group (correlation of z 1.0000, largest difference
  0.039; test check "coxph"). In the real pipeline the SE should be the one that agrees with the reported
  (saddlepoint-corrected) p-value, `SE_P_TOTAL` (`docs/methods/MULTISUSIE.md:47`). That correction was not
  simulated here.
- **Effective sample size: events, not people.** A person who is censored early carries almost no information. In
  every scenario the information in a Cox estimate, written as a sample size (1 / (SE² × genotype variance),
  `sim_susie_tte.py:84`), was **1.00 × the number of events** and 0.11-0.20 × N (columns `neff_per_event`,
  `neff_per_N` of the results file; a group of 2,000 with 11 % events is worth about 220, not 2,000). Three
  consequences:
  - a group's weight in a meta-analysis, and in a mixed LD matrix, follows its events;
  - the minimum-count rule should be read against events: 20 minor alleles among 55 events is a different thing from
    20 among 500 people;
  - this information already reaches SuSiE through the SE. It does **not** follow that SuSiE's sample-size argument
    `n` should be the events (next point).
- **Residual variance.** A Cox model has no outcome variance. Near zero its likelihood behaves like a linear model
  with residual variance exactly 1 (`docs/methods/MULTISUSIE.md:110`). So: outcome variance 1, residual variance
  **fixed** at 1, n = N. With n = events and the residual variance estimated, a strong variant looks as if it
  explains a large share of a small sample, the estimated residual variance drops, and PIPs become too confident:
  in `few_events` that arm needed a refit in 132 of 250 replicates (results file line 42) and put 12 false variants
  at PIP > 0.9 where its PIPs predicted 3.9.
- **Relatives and the GRM. Not simulated.** Everyone here is unrelated. Where the real GWAS uses a relatedness
  matrix, the estimates account for relatives but the LD the pipeline computes is the plain correlation in the
  tested people (`docs/methods/MULTISUSIE.md:445`). How much that matters for fine-mapping is not known from this
  work.
- **Few events.** With 66 / 44 / 22 events and strong effects (`few_events`) the pipeline arm stayed honest
  (coverage 0.997; 4 false at PIP > 0.9 where 3.95 were predicted) and still found 74 % of causal variants, against
  28 % for the largest group alone. A group with fewer than 20 events is left out altogether
  (`tests/multisusie/sim_cox.py:128`); group C, at 22, was just above that. Not simulated: a variant that is rare
  among the events, where the Cox z-score itself is unreliable and the saddlepoint correction matters.

## 4. How to read the measures

- **Power**: of all truly causal variants, the share that sit inside a 95 % credible set.
- **Coverage**: of all credible sets, the share that hold a truly causal variant. Should be about 0.95 or more.
- **Median set size**: how many variants a typical set contains. 1 is a single named variant.
- **False at PIP > 0.9**: non-causal variants given a probability above 0.9, beside the number the method's own
  probabilities predict (the sum of 1 − PIP over them). If the observed count is far above the predicted one, the
  probabilities are too confident; the Poisson P says how surprising the excess is.
- For a single-group arm, "causal" means causal in that group. In the group-B-only scenarios, groups A and C have
  no causal variant, so anything they report is false.

## 5. Results

Source: `docs/methods/susie_tte/susie_tte_results.tsv` (the last column is the line in that file);
PIP bins in `docs/methods/susie_tte/susie_tte_pip_calibration.tsv`. Run of 16 Dec 2026: 6 scenarios × 250
replicates, 16 minutes on 4 cores. The Poisson P is computed from the two numbers beside it.

![Power, coverage, credible-set size and PIP calibration by scenario and arm](susie_tte/susie_tte_fig.png)

**shared_20**: shared effect, 20 % events. N 2,000 / 1,200 / 500; events 400 / 240 / 100; 250 replicates.

| arm | causal variants | power (in a 95 % set) | credible sets | coverage [95 % CI] | median set size | false at PIP > 0.9 (expected; Poisson P) | refits | line |
|---|---|---|---|---|---|---|---|---|
| SuSiE, A alone | 372 | 0.374 | 140 | 0.979 [0.939, 0.993] | 2 | 4 (1.82; 0.11) | 0 | 3 |
| SuSiE, B alone | 372 | 0.250 | 93 | 1.000 [0.960, 1.000] | 1 | 0 (2.19; 1) | 0 | 4 |
| SuSiE, C alone | 372 | 0.027 | 11 | 0.909 [0.623, 0.984] | 2 | 0 (0.21; 1) | 0 | 5 |
| **MultiSuSiE (pipeline)** | 372 | 0.833 | 316 | 0.981 [0.959, 0.991] | 1 | 6 (2.98; 0.082) | 0 | 6 |
| MultiSuSiE, n = events, estimated | 372 | 0.844 | 323 | 0.972 [0.948, 0.985] | 1 | 8 (2.62; 0.0056) | 0 | 7 |
| meta then SuSiE, LD by N | 372 | 0.828 | 310 | 0.994 [0.977, 0.998] | 1 | 2 (2.37; 0.68) | 0 | 8 |
| meta then SuSiE, LD by information | 372 | 0.828 | 309 | 0.997 [0.982, 0.999] | 1 | 1 (2.43; 0.91) | 0 | 9 |

**shared_11**: shared effect, 11 % events. N 2,000 / 1,200 / 500; events 220 / 132 / 55; 250 replicates.

| arm | causal variants | power (in a 95 % set) | credible sets | coverage [95 % CI] | median set size | false at PIP > 0.9 (expected; Poisson P) | refits | line |
|---|---|---|---|---|---|---|---|---|
| SuSiE, A alone | 372 | 0.177 | 67 | 0.955 [0.876, 0.985] | 2 | 2 (1.04; 0.28) | 0 | 10 |
| SuSiE, B alone | 372 | 0.040 | 15 | 0.933 [0.702, 0.988] | 1 | 1 (0.55; 0.42) | 0 | 11 |
| SuSiE, C alone | 372 | 0.000 | 2 | 0.000 [0.000, 0.658] | 2 | 2 (0.14; 0.0089) | 0 | 12 |
| **MultiSuSiE (pipeline)** | 372 | 0.489 | 188 | 0.968 [0.932, 0.985] | 1 | 7 (3.88; 0.099) | 0 | 13 |
| MultiSuSiE, n = events, estimated | 372 | 0.511 | 201 | 0.940 [0.899, 0.966] | 1 | 11 (3.70; 0.0016) | 2 | 14 |
| meta then SuSiE, LD by N | 372 | 0.460 | 171 | 0.994 [0.968, 0.999] | 1 | 1 (2.88; 0.94) | 0 | 15 |
| meta then SuSiE, LD by information | 372 | 0.465 | 171 | 1.000 [0.978, 1.000] | 1 | 1 (3.11; 0.96) | 0 | 16 |

**specific_20**: effect in group B only, 20 % events. N 2,000 / 1,200 / 500; events 400 / 240 / 100; 250 replicates.

| arm | causal variants | power (in a 95 % set) | credible sets | coverage [95 % CI] | median set size | false at PIP > 0.9 (expected; Poisson P) | refits | line |
|---|---|---|---|---|---|---|---|---|
| SuSiE, A alone | 0 | no causal variant here | 0 | none | - | 0 (0.00; 1) | 0 | 17 |
| SuSiE, B alone | 385 | 0.525 | 202 | 1.000 [0.981, 1.000] | 1 | 1 (4.38; 0.99) | 0 | 18 |
| SuSiE, C alone | 0 | no causal variant here | 1 | 0.000 [0.000, 0.793] | 1 | 2 (0.13; 0.0078) | 0 | 19 |
| **MultiSuSiE (pipeline)** | 385 | 0.532 | 206 | 0.995 [0.973, 0.999] | 1 | 4 (4.07; 0.58) | 0 | 20 |
| MultiSuSiE, n = events, estimated | 385 | 0.582 | 228 | 0.978 [0.950, 0.991] | 1 | 8 (3.90; 0.045) | 0 | 21 |
| meta then SuSiE, LD by N | 385 | 0.031 | 22 | 0.545 [0.347, 0.731] | 1 | 12 (0.88; 2e-10) | 0 | 22 |
| meta then SuSiE, LD by information | 385 | 0.034 | 21 | 0.619 [0.409, 0.792] | 1 | 10 (0.81; 1.6e-08) | 0 | 23 |

**specific_11**: effect in group B only, 11 % events. N 2,000 / 1,200 / 500; events 220 / 132 / 55; 250 replicates.

| arm | causal variants | power (in a 95 % set) | credible sets | coverage [95 % CI] | median set size | false at PIP > 0.9 (expected; Poisson P) | refits | line |
|---|---|---|---|---|---|---|---|---|
| SuSiE, A alone | 0 | no causal variant here | 0 | none | - | 0 (0.00; 1) | 0 | 24 |
| SuSiE, B alone | 378 | 0.172 | 65 | 1.000 [0.944, 1.000] | 1 | 1 (1.98; 0.86) | 0 | 25 |
| SuSiE, C alone | 0 | no causal variant here | 1 | 0.000 [0.000, 0.793] | 2 | 0 (0.00; 1) | 0 | 26 |
| **MultiSuSiE (pipeline)** | 378 | 0.193 | 79 | 0.924 [0.844, 0.965] | 1 | 6 (2.15; 0.023) | 0 | 27 |
| MultiSuSiE, n = events, estimated | 378 | 0.246 | 105 | 0.886 [0.811, 0.933] | 1 | 12 (2.35; 6.9e-06) | 0 | 28 |
| meta then SuSiE, LD by N | 378 | 0.016 | 9 | 0.667 [0.354, 0.879] | 1 | 6 (0.65; 6e-05) | 0 | 29 |
| meta then SuSiE, LD by information | 378 | 0.016 | 9 | 0.667 [0.354, 0.879] | 1 | 6 (0.65; 6e-05) | 0 | 30 |

**unequal_rates**: shared effect, 10 / 20 / 30 % events. N 2,000 / 1,200 / 500; events 200 / 240 / 150; 250 replicates.

| arm | causal variants | power (in a 95 % set) | credible sets | coverage [95 % CI] | median set size | false at PIP > 0.9 (expected; Poisson P) | refits | line |
|---|---|---|---|---|---|---|---|---|
| SuSiE, A alone | 383 | 0.117 | 50 | 0.900 [0.786, 0.957] | 2 | 1 (0.79; 0.55) | 0 | 31 |
| SuSiE, B alone | 383 | 0.191 | 74 | 0.986 [0.927, 0.998] | 1 | 1 (1.97; 0.86) | 0 | 32 |
| SuSiE, C alone | 383 | 0.065 | 25 | 1.000 [0.867, 1.000] | 2 | 0 (0.48; 1) | 0 | 33 |
| **MultiSuSiE (pipeline)** | 383 | 0.710 | 277 | 0.982 [0.958, 0.992] | 1 | 5 (2.80; 0.15) | 0 | 34 |
| MultiSuSiE, n = events, estimated | 383 | 0.726 | 284 | 0.979 [0.955, 0.990] | 1 | 8 (2.84; 0.0088) | 0 | 35 |
| meta then SuSiE, LD by N | 383 | 0.700 | 273 | 0.982 [0.958, 0.992] | 1 | 5 (2.43; 0.1) | 0 | 36 |
| meta then SuSiE, LD by information | 383 | 0.710 | 275 | 0.989 [0.968, 0.996] | 1 | 3 (2.62; 0.49) | 0 | 37 |

**few_events**: shared strong effect, 11 % events, small groups. N 600 / 400 / 200; events 66 / 44 / 22; 250 replicates.

| arm | causal variants | power (in a 95 % set) | credible sets | coverage [95 % CI] | median set size | false at PIP > 0.9 (expected; Poisson P) | refits | line |
|---|---|---|---|---|---|---|---|---|
| SuSiE, A alone | 387 | 0.276 | 109 | 0.972 [0.922, 0.991] | 2 | 1 (1.60; 0.8) | 0 | 38 |
| SuSiE, B alone | 387 | 0.145 | 55 | 1.000 [0.935, 1.000] | 1 | 0 (1.72; 1) | 0 | 39 |
| SuSiE, C alone | 387 | 0.028 | 9 | 1.000 [0.701, 1.000] | 1 | 1 (0.43; 0.35) | 0 | 40 |
| **MultiSuSiE (pipeline)** | 387 | 0.742 | 288 | 0.997 [0.981, 0.999] | 1 | 4 (3.95; 0.56) | 0 | 41 |
| MultiSuSiE, n = events, estimated | 387 | 0.713 | 286 | 0.965 [0.937, 0.981] | 1 | 12 (3.89; 0.00072) | 132 | 42 |
| meta then SuSiE, LD by N | 387 | 0.708 | 274 | 1.000 [0.986, 1.000] | 1 | 0 (2.85; 1) | 0 | 43 |
| meta then SuSiE, LD by information | 387 | 0.713 | 276 | 1.000 [0.986, 1.000] | 1 | 0 (2.55; 1) | 0 | 44 |

Pooled over scenarios (sums of the rows above):

| arm | false at PIP > 0.9, all six | predicted | Poisson P | coverage, all six |
|---|---|---|---|---|
| MultiSuSiE (pipeline) | 32 | 19.8 | 0.007 | 0.982 (1,329 of 1,354 sets) |
| MultiSuSiE, n = events, estimated | 59 | 19.3 | 3 × 10⁻¹³ | 0.962 (1,373 of 1,427) |
| meta then SuSiE, LD by N | 26 (8 in the four shared-effect scenarios) | 12.1 (10.5) | 0.0003 (0.82) | 0.980 (1,038 of 1,059) |
| meta then SuSiE, LD by information | 21 (5) | 12.2 (10.7) | 0.013 (0.98) | 0.986 (1,046 of 1,061) |

## 6. What the results say, and what they do not

- **Combining groups is where the power comes from.** With a shared effect, MultiSuSiE put 83 % of causal variants
  in a credible set at 20 % events against 37 %, 25 % and 3 % for groups A, B and C alone (lines 3-6).
- **Halving the events roughly halves the power.** From 20 % to 11 % events, MultiSuSiE went from 0.83 to 0.49
  (lines 6, 13); a trait with fewer events will fine-map fewer loci than one with more at the same effect size.
- **Meta-then-SuSiE is as good as MultiSuSiE only when the effect really is the same everywhere.** Here that
  assumption was true by construction in four scenarios, and there the meta arm was as powerful and slightly better
  calibrated. When the effect was in group B only it failed (lines 22-23, 29-30). In real data one does not know
  which case holds, which is the argument for MultiSuSiE.
- **MultiSuSiE loses nothing against the right single group when the effect is group-specific** (0.53 against 0.53,
  lines 18 and 20), although it was told effects are correlated across groups.
- **Weighting the meta-analysis LD by N or by information made little difference here** (`unequal_rates`: power
  0.70 against 0.71; 5 against 3 false; lines 36-37). The event shares differed only 3-fold; this run does not show
  that N-weighting is safe in general.
- **The pipeline arm is not perfectly calibrated at the top.** Over all six scenarios it gave 32 false variants at
  PIP > 0.9 where 19.8 were predicted (Poisson P 0.007), and in `specific_11` its coverage was 0.924 [0.844, 0.965].
  Read a PIP above 0.9 from few events as "very likely", not as the stated probability.
- **Credible-set sizes say little here**: the median was 1 or 2 variants in every arm, because the simulated locus
  has only 150 variants and the causal variants are common. Real loci will give larger sets.

Limits: one simulated LD pattern per group type, not real haplotypes; 150 variants; common causal variants only;
no covariates, no relatives, no admixture within a group, no saddlepoint correction, no tied event times; censoring
at one common time; three groups; 250 replicates, so a coverage of 0.95 has a 95 % interval of roughly ± 0.03 on 300
sets and far wider on the arms with few sets. Larger, cluster-scale runs of the pipeline arm alone are set up in
`tests/sim/sim_multisusie_cox.sh`; their results are not in this note.

## 7. Running it

```bash
python3 tests/sim/sim_susie_tte.py --list
python3 tests/sim/sim_susie_tte.py --reps 250 --jobs 4 --out_dir docs/methods/susie_tte    # 16 min on 4 cores
python3 tests/sim/plot_susie_tte.py --dir docs/methods/susie_tte
python3 tests/multisusie/test_susie_tte.py --work <an empty folder>                         # about 1 min
```

Needs Python with numpy, scipy, matplotlib and the MultiSuSiE package (the `multisusie` environment,
`modules/local/multisusie/environment.yml`, plus matplotlib for the figure). The test also uses R with `survival`
and `susieR` where they are installed, and says SKIP where they are not. Versions of the run above: Python 3.13,
numpy 2.5.3, scipy 1.18.1, numba 0.68.1, R 4.3.3, survival 3.5.8, susieR 0.12.35.
