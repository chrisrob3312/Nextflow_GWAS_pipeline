# simstudy/sim: the simulator

One call makes one dataset (`INTERFACES.md` section 1) for one grid cell and one replicate block.

```
Rscript simstudy/sim/simulate_block.R --grid <run>/grid.tsv --cell_id c00012 --block 3 --out_dir <run>/data/c00012/b003
Rscript simstudy/sim/simulate_block.R --grid <run>/grid.tsv --cell_id c00012 --block 3 --run_dir <run>
Rscript simstudy/sim/simulate_cell.R  --grid <run>/grid.tsv --cell c00012 --rep-block 3 --out <dataset folder>
Rscript simstudy/tests/sim/test_sim.R                       # 108 checks, about a minute
```

- `--out_dir` is the dataset folder. `--run_dir` derives it. `simulate_cell.R` is the same program under other option names.
- From R: `source("simstudy/lib/ss_lib.R"); source("simstudy/sim/sim_lib.R"); ss_simulate_block(cell, block, out_dir, ...)`.
- A finished folder (`_DONE`) is left alone; `--force` simulates it again, to the same bytes.
- Files: `sim_lib.R` (all functions), `simulate_block.R`, `simulate_cell.R`. Tests: `simstudy/tests/sim/test_sim.R`.
- Measured on one core: n 10,000 x 20,000 variants, K 3, in 68 s with a 1.0 GB peak (0.8 GB on disk);
  K 7 with call error, dosage noise and half the people in families in 149 s with a 1.2 GB peak.

## The model

**People** (`ss_sim_people`)

- `fam_share` of the `n` people are in families; the rest are singletons.
- Family structures (`fam_structure`): `sibpair`, `parent_child`, `trio`, `nuclear4`, `threegen` (10 people: two
  grandparents, their two children with spouses, four grandchildren), `mixed` (30 / 20 / 20 / 20 / 10 % of families).
- `rel_degree` 2 uses half sibs, grandparent-grandchild and avuncular pairs; 3 uses first cousins. The connecting
  relatives are simulated and left out of the dataset. `fam_structure` is not used then.
- `kinship.tsv` holds the pedigree-expected kinship, IBD1 and IBD2 of every related pair.
- Global ancestry of a founder: admixed with probability `frac_admixed` (Dirichlet with mean `admix_mean` and
  concentration `admix_spread`), else one background only. A child has the mean of its parents.
- Founders of one family are all admixed or all of the same single background.
- Mode A's group: `G<k>` for a single-background person, `MIX` for everyone else.
- `fam_minority_enrich` = share of the focal background's ancestry that sits in families. The overall mean stays
  `minority_share`.

**Variants** (`ss_sim_variants`)

- Background variants are on chromosomes 1-6, null variants on 7-12, causal variants on 13-22. A null variant shares
  no chromosome with anything that has an effect.
- Every chromosome is `chr_morgans` (1.5) long, 1 cM per Mb. Causal variants are evenly spaced.
- Frequencies per background: Balding-Nichols around an ancestral frequency with `fst`.
  - Background variants: ancestral frequency uniform on 0.05-0.5.
  - Tested variants (null and causal): ancestral frequency `maf`. `maf_pattern = similar`: the same on every
    background. `differ`: Balding-Nichols, then the focal background K gets `+ af_gap_local`.

**Genotypes** (`ss_sim_genotypes`)

- Founder haplotypes: local ancestry in tracts. Between two variants d Morgans apart a tract ends with probability
  `1 - exp(-gen_admix * d)`; the new background is drawn from the person's global proportions. `gen_admix`
  (generations since admixture, default 10) is an argument, not a grid factor.
- The allele is drawn from the frequency of its background. There is no linkage disequilibrium within a background.
- Children: gene dropping with recombination (Haldane map). Haplotype 1 comes from the father, 2 from the mother.
  Local ancestry is inherited with the allele.
- `la_error`: that share of haplotype-sites gets another background, independently per site.
- `dosage_noise` = 1 - r2: the haplotype dosage is a Beta draw with squared correlation r2 with the true allele and
  `P(ALT | dosage) = dosage`. The hard call is dosage >= 0.5. This is Berkson-like (calibrated) error, as a real
  imputed dosage (a posterior mean) has, not classical "truth + noise": the mean true dose given the observed dose
  is the observed dose (Beta mean `p + r2 (a - p)`, concentration `1 / r2`, p = the background's frequency, gives
  exactly that), so a one-variant effect estimate is not attenuated by r2; it only loses precision.
- `qhat` = share of the called local ancestry over all variants.
- Variants are drawn and written `chunk_variants` (256) at a time, so memory does not grow with the number of
  variants.

**Traits** (`ss_sim_phenotypes`), `reps_per_block` replicates of all four on the same genotypes

- Shared linear predictor: `baseline_anc x (focal global proportion) + 0.2 x1 + 0.3 x2 + polygenic part + causal
  effects`.
- Polygenic part: a score over the background variants with new effects per trait and replicate. Each allele is
  centred on the frequency of its background, so the score has no ancestry mean and is shared by relatives only
  through identity by descent. It makes up `h2_bg` of the variance it shares with the residual.
- Causal effects (`truth.tsv`): `shared`, `graded` (0 on background 1 up to the full effect on K), `focal` (K only),
  `opposite` (+ on K, - on background 1). ALT is the effect allele.
  - `effect_quant` is the variance explained at the base frequency under a shared effect; `effect_binary` a log odds
    ratio; `effect_tte` a log hazard ratio.
  - `beta` is the conditional effect (given the other causal variants and the polygenic part). `beta_marginal` is
    what a one-variant fit targets: equal for `quant` and `mrd`, smaller for `binary` and `tte` (non-collapsible).
    It comes from one draw of `--marginal_n` (200,000) unrelated people from the same generator, a fit per causal
    variant with the K background doses and the analysis covariates (logistic; Cox, competing events censored),
    pooled over the variants; `beta_marginal_se` is its Monte Carlo error. Under non-PH the Cox fit gives the
    event-weighted average log HR on the cell's own follow-up. Computed once per cell (about 40 s at K = 3) and cached
    as `truth_marginal_<key>.tsv` in the folder above the block folders; `sim.marginal_key` names it.
- `quant`: residual normal, skewed (gamma) or heavy-tailed (t, 4 df); variance x `var_anc_ratio` for the focal
  background's people (linear in the focal proportion).
- `mrd` (a quantitative trait): a latent score like `quant`. The lowest `mrd_zero_share` of the sample is negative:
  exactly 0 for half, otherwise in (0, 0.01). The others are positive, increasing in the latent score, roughly
  normal (centre 1, SD 0.3), and 2 % of them carry an extra 4-6 SD.
- `binary`: linear predictor + logistic noise above a threshold. The threshold gives exactly `prevalence` cases.
- `tte`: Weibull baseline (shape 1.2).
  - Censoring `uniform`, `admin` (one follow-up length) or `anc_dependent` (shorter follow-up with more focal
    ancestry). The scale is solved so that exactly `event_rate` of the people have the event.
  - `nonph` `early` / `late`: the genetic effect acts only before / only after the change point (the median event
    time), recorded as `sim.tte_change_point`.
  - `nonph` `delayed_converging` (F16): no genetic effect before the 25 % event-time quantile, the full effect up to
    the 75 % quantile, then -0.25 x the effect (the survival curves converge again; Lin et al.'s delayed effect with
    converging tails). `smooth`: the full effect before the 25 % quantile, fading linearly in log time to none at the
    75 % quantile, nothing after: no jump for a piecewise test to find. Both quantiles come from the proportional-
    hazards draw and are recorded as `t25/t75` in `sim.tte_change_point`. Drawn by exact inversion of the piecewise
    cumulative hazard.
  - `frailty_misfit` (F08c; special cells): the polygenic part is the log frailty, Gaussian and following kinship,
    as the engine's GRM frailty model assumes. `gamma`, `positive_stable`, `two_point` (a 20 % high-risk class) and
    `heavy` (log frailty t with 3 df) replace its distribution at the same variance and hand the values out in the
    Gaussian part's rank order (a Gaussian copula), so relatives stay alike. `none` draws nothing extra.
  - `visit_detection` (interval censoring): `3mo` / `6mo` = visits every 3 / 6 months from entry; an event is seen
    at the first visit at or after it (or at the last contact, if that comes first), and the last event-free visit is
    written as `tte_left__r<NNN>`. `3mo_jitter` moves each visit by up to a quarter of the interval. Censoring and
    competing events stay exact (`tte_left = tte_time`). The time unit (the median follow-up) is
    `--visit_unit_months` months (48).
  - `competing_rate`: a second Weibull clock; its scale is solved for that share of event code 2.
  - `--delayed_entry` (argument): that share of people enter late; their event time is drawn given event-free at
    entry. Adds the columns `tte_entry__r<NNN>` to `pheno.tsv.gz`.
- Covariates in the dataset: `x1`, `x2`, `sex`.

**Optional**: `--estimate_kinship` writes `kinship_est.tsv` (`i`, `j`, `kinship`), estimated from the observed
background variants with person-specific allele frequencies (PC-Relate form), pairs at or above 0.04.

## Reproducibility

- Seeds: `ss_seed(run seed, cell number, block, 1)` for people, variants and genotypes; stream 2 for the traits.
- `dataset.meta.tsv` keeps the grid row (`grid.*`), every extra argument and the realised values (`sim.*`).
- The same grid row, block and arguments give the same bytes on any machine.

## Not simulated

- Linkage disequilibrium within a background; tag variants; a trait baseline that follows local ancestry at a locus.
- Local-ancestry errors that cluster at tract edges or differ by background; imputation quality that differs by
  background; phase switch errors.
- Per-pair realised IBD in `kinship.tsv` (it is the pedigree expectation); cryptic distant relatedness; inbreeding.
- Structure inside a background; study as a confounder; the X chromosome.
