# simstudy/engine: the integrated engine

One score-test core with five separable parts. A *feature* is an option of a part, never a second pass over a
p-value. Contract: `../INTERFACES.md` section 3.3.

| file | what |
|---|---|
| `engine.R` | `run_gwas()` (the user-facing function), `ss_engine()` (the registry function of the 31 `eng.*` ids), `eng_plan()` (what a feature set means), the rules, the mode B tests, the refit at hits |
| `null_model.R` | (a) `eng_null()`: null model with the relatedness term, quantitative / binary / Cox; (b) `eng_projector()`: the score's variance |
| `cgf.R` | (c) `eng_af()`, `eng_pairs()`, `eng_cgf_chunk()`: the genotype null distribution; `eng_spa_two_sided()`: THE saddlepoint |
| `linalg.R` | sweep operator for many variants at once, family components, block inverse |
| `today.R` | `ss_engine_today()`: `ref.today.la`, `bin/tractor_model.R test_chunk()` unchanged |
| `run_gwas.R` | the same function from the command line (`--help`) |

## Run it

```r
SS_ROOT <- "simstudy"; source("simstudy/lib/ss_lib.R"); source("simstudy/engine/engine.R")
res <- run_gwas("path/to/dataset", trait = "tte", rep = 1, mode = "local", features = "melded")
```

```bash
Rscript simstudy/engine/run_gwas.R --dataset path/to/dataset --trait tte --mode local --features melded --out res.tsv.gz
Rscript simstudy/tests/engine/test_engine.R            # all tests (about 10 minutes on 1 core); --only <sections> for a part
```

`mode`: `stratified` (one analysis per group, rows `stratum = <group>`), `mega` (everyone, total dose), `local`
(local-ancestry model, K backgrounds read from the dataset, K = 2 to 7). Every setting is an argument; `settings =`
names an optional key / value file that fills in arguments not given in the call.

## The parts

**(a) Null model** `eng_null()`. Fixed effects = the dataset's covariates and global ancestry; random effect on the
GRM (2 x kinship, sparse, block diagonal by family). When nobody in the analysed sample is related the term is dropped
and the null is the ordinary regression. Backends: `coxme` for Cox when the package is installed; otherwise, and for
quantitative and binary traits, a fitter in plain R + Matrix (AI-REML for the linear mixed model; working-response
iteration with an AI-REML step for the variance for binary and Cox). Each row says which: `null=fallback`,
`null=coxme` or `null=fixed` in `rule_other`. GENESIS is not wired (`backend = "genesis"` stops with that message).
Delayed entry: when the dataset has `tte_entry__r<NNN>` (`ss_pheno()$entry`), every time-to-event null, residual,
information and projector uses counting-process risk sets (at risk at t when entry < t <= time), as
`coxph(Surv(entry, time, event))`; the exact refit of `bin/tractor_model.R` cannot take entry times, so with entry it is
skipped (`refit=skipped_entry`, rule_refit 0, the scan p stays).

**(b) Variance of the score** `eng_projector(nul, variance)`. `model`: Sigma^-1 projected on the covariates
(quantitative, binary); for Cox the GATE-style `(I + tau W Psi)^-1 W` with W the Cox information over people,
computed with sparse solves, never an n x n dense inverse. `plain`: the Cox information without the frailty
(what today's engine uses; conservative when the null has a frailty). Per-group residual variance (`groupvar`) is an
option of the null model, so it reaches the variance through Sigma. `robust` (quantitative, mega / stratified only)
replaces the model variance of the score by the sandwich: with e = y - X beta, Var(U) = sum over families (connected
relatedness components) of (sum_i (PG)_i e_i)^2, times n / (n - p) (HC1); beta stays U / (G'PG), se = sqrt(robust) / (G'PG),
and `rule_other` carries `robust=1;v_ratio=` (robust over model variance). It is asymptotic and can be liberal for rare
variants.

**(c) Genotype null distribution** (`cgf.R`). The score is a weighted sum of alleles over haplotypes, residuals held
fixed. Each haplotype's allele is Bernoulli with a frequency from the chosen model: `pooled`; `individual` (a
regression of the alleles on global ancestry, kept only when it is significant and the allele count allows:
SPAmix-type); `local` (the background's own frequency: SPAmix-local-type); `both`. Dependence: `indep`, or `pairs`
(related pairs share a haplotype with the probability their IBD sharing gives, restricted to haplotypes on the same
background: SPAGRM-type). The allele count (per background when frequencies are per background) is conditioned on,
which is what removes the dependence on the estimated frequency. **One** saddlepoint (`eng_spa_two_sided`) is fed
by this CGF whatever the options; "melded" is the richest options in that one saddlepoint.

**(d) Rules** (cutoffs are arguments; the row's `rule_*` column says whether the rule fired; NA = the method has no
such rule):

| rule | argument (default) | what |
|---|---|---|
| R1 | `spa_cutoff` (2), `spa_skew_eps` (NA = off) | the saddlepoint replaces the normal p when \|z\| is at or above the cutoff, or when the skewness term of the tail is above eps -> `rule_spa` |
| rel | (none: the analysed set) | related pairs present and the feature models them (`spagrm`, `melded`, `double`): the normal p uses the genotype-side variance with the pairs term; otherwise the model variance, so the p equals base's where R1 does not fire -> `gvar=0/1` in `rule_other` |
| R6 | `groupvar_p` (0.01) | `melded`, quantitative traits: a residual variance per ancestry group only when the Brown-Forsythe test of equal residual spread (median-centred, on the common-variance null) gives p below it -> `groupvar=0/1;bf_p=` in `rule_other`. The single feature `groupvar` always fits it |
| R2 | `firth_events` (10) | the refit is Firth's when the carrier events are below it -> `rule_firth` |
| R3 | `refit_p` (1e-4) | exact refit of a variant when any scan p is below it -> `rule_refit`. `refit_replaces`: `"all"` (the default for the single feature `firth`, so that feature changes the p of the variants it refits) makes the refit p the p; `"effect"` (the default elsewhere) writes the refit to beta and se only. `melded` / `double` always keep the scan p (the saddlepoint where R1 fired): one p rule; the refit p is in `rule_other` (`p_refit=`) |
| R5 | `bg_min_count` (10) | a background with fewer minor-allele copies has no test of its own (`not_applicable`) and leaves joint / het / acat; `bg_dropped=` in `rule_other` |
| gate | `mac_min` (10) | variants below it are `not_applicable` |

A saddlepoint that finds no root gives `status = failed:spa_no_root` and no p, never a normal p in its place. Where the
saddlepoint changed the p, `se` is the p-consistent SE (`se=p` in `rule_other`).

**(e) Mode B tests** for K backgrounds: `total` (total dose, no local-ancestry terms), `shared` (one effect for all
backgrounds, local-ancestry terms in the model), `anc<k>` (a background's own effect, the others in the model),
`joint` (K df: base's quadratic form U' V^-1 U of the kept backgrounds; with a genotype-side saddlepoint, on a row
where a correction reached a background's p -- its saddlepoint fired (R1), or the subset uses the genotype-side
variance (gvar=1) -- it is instead the sum of the backgrounds' corrected 1-df chi-squares, which are near-independent
given local ancestry; every other row keeps the quadratic form, so with nothing fired the joint p equals base's bit
for bit; `joint=model|sum` per row in `rule_other`), `het` (joint minus shared), and with `acat` / `melded`:
`acat` = Cauchy(shared, each kept background) and `primary` = Cauchy(shared, joint). The Cauchy combination is
`lib/util.R ss_cauchy()` (also the comparators' `cmp_cauchy()`): every p is truncated at 0.99 first (Song et al. 2023),
so a p of 1 cannot swamp a small one (c(1, 1e-10) gives 2e-10; an all-1 row gives 0.99).

**(f) Refit at hits**: `bin/tractor_model.R exact_refit()` (coxph / glm, Firth below `firth_events`). With relatives:
coxme for time to event when installed (`refit=coxme`), otherwise the fixed-effects refit, and the row says
`refit=no_rel`.

## Feature sets

| features | variance | saddlepoint | frequencies | dependence | other |
|---|---|---|---|---|---|
| `base` | model (Cox: plain) | none | | | |
| `spa` | as base | trait side: `bin/tractor_model.R` fastSPA (binary) / SPACox form (tte, quantitative) | | | 1-df tests only |
| `spamix` | as base | genotype side | individual | independent | |
| `spamixlocal` (local) | as base | genotype side | local | independent | |
| `spagrm` | as base | genotype side | pooled | pairs | |
| `gatevar` (tte) | GATE-style | none | | | |
| `groupvar` (quant, mrd) | model, a residual variance per group | none | | | |
| `robust` (quant, mrd; mega / strat) | sandwich (HC1), summed within families | none | | | |
| `lagakos` (tte; TEST option, no registry id) | genotype side given the allele count, always (gvar=1) | genotype side, by R1 | pooled | pairs | |
| `firth` (binary, tte) | as base | none | | | R2 / R3 |
| `acat` (local) | as base | none | | | `acat`, `primary` rows |
| `melded` | model (+ groupvar by rule R6; GATE-style in local-ancestry mode only: in mega / stratified mode a time-to-event melded p never uses it, so the projection is skipped, `var=plain`) | genotype side, once | individual (local mode: both) | pairs | R2 / R3, `acat`, `primary` |
| `double` | as melded | as melded, deviation ALSO divided by sqrt(variance ratio) | local mode: local x individual stacked | pairs | the negative control: must be wrong where relatives or structure are present |

## Known limits (see also the tests' output)

- The fallback Cox frailty fit is not coxme: on test data its variance estimate differs from coxme's.
- Families of three or more enter the CGF as a sum over related pairs (exact for pairs).
- `het` has no saddlepoint; `spa` (trait side) does not reach the joint test.
- Haplotype dosages (`dosage = TRUE`) are read, but the genotype CGF is Bernoulli: not verified with dosages.
- GENESIS is not wired as a backend.
