# Simulation study: which analysis strategy should the package default to?

The pipeline offers several ways to analyse the same admixed cohort: a pooled ("mega")
GWAS adjusted for PCs, the same adjusted for local ancestry, the Tractor-GENESIS model with
ancestry-specific effects, stratified-by-ancestry runs combined by meta-analysis, with or
without a kinship matrix. Which one has the most power depends on things we do not know in
advance: how heterogeneous the causal effects are across ancestry backgrounds, how many
relatives the cohort contains, how strong population stratification is, and how large the
strata are. This simulation study measures those trade-offs so that the defaults (and the
decision rules in the documentation) rest on numbers rather than intuition.

Everything lives in the repository and runs with Python 3 (numpy, scipy); nothing needs R or
Nextflow, so it also runs on a laptop. The R engine is checked against the Python
implementation as a separate, optional stage.

| piece | file | purpose |
|---|---|---|
| cohort simulator | `bin/simulate_admixed_cohort.py` | admixed, partly related cohort with a binary / quantitative / survival trait; writes the pipeline's own input formats |
| method evaluator | `bin/sim_evaluate_methods.py` | runs every analysis strategy on each replicate, scores power, type-I error, λ, heterogeneity detection, effect bias |
| scenario grid | `sim/scenarios.tsv` | one row per scenario (id, group, description, simulator/evaluator arguments) |
| runner | `bin/sim_run_scenarios.sh` | runs rows of the grid; SLURM-array aware |
| SLURM array | `slurm/submit_simulations.sh` | one array task per scenario |
| Nextflow entry | `simulate.nf` (+ `modules/local/simulation/main.nf`) | the same grid as a workflow, with aggregation and optional R-engine check |
| aggregation | `bin/sim_aggregate.py` | combines scenarios into wide tables, a Markdown report and plots |
| R-engine check | `bin/sim_run_engine.R` | runs `tractor_genesis_adapter.R` on a simulated replicate; scores it; compares its p-values with the Python implementation |
| self-test | `tests/test_simulation.py` | exactness of files, kinship, null calibration, effect recovery, Cox operator |

## 1. What the simulator generates

**Genome.** M unlinked SNPs on one chromosome arm (default 4000 over 20 Mb, 1 cM/Mb) plus,
for the evaluator, an equally large *unlinked null chromosome* that never carries causal
effects. Ancestral allele frequencies are uniform; ancestry-specific frequencies follow a
Balding-Nichols model with per-ancestry F_ST (defaults 0.12 EUR, 0.16 AFR, 0.14 AMR).
Variants are unlinked within an ancestry, so any LD in the sample is admixture LD, which is
exactly the LD that matters for local-ancestry methods.

**Individuals.** Each stratum (`--strata`, default EUR 300, AAC 150, LAT1 400, LAT2 300) has a
mean global-ancestry vector; each person draws their own proportions from a Dirichlet around
it. Founder haplotypes are Markov chains along the genetic map, switching ancestry at
`--generations` per Morgan (default 12) into a state drawn from the person's proportions.
Alleles are drawn from the ancestry-specific frequency of the ancestry at that position.

**Relatives.** `--related-fraction` of each stratum is built from families by simulated
meiosis (Poisson crossovers at one per Morgan; the ancestry label travels with the
haplotype, so the local-ancestry truth is exact for offspring too). Family types: sib pairs,
trios, first cousins, half-sibs. Pedigree kinship is computed recursively and written for the
sampled people; hidden founders are not sampled. The simulator can also hand the evaluator a
GRM estimated from the simulated genotypes (`--kinship grm`) to see what estimation noise
costs.

**Trait.** A liability adds (i) causal effects that may differ by local-ancestry background,
(ii) optionally a direct effect of local ancestry, (iii) population-stratification confounding
through the global proportion of one ancestry, (iv) stratum-level offsets, (v) a polygenic
background that is inherited through the pedigree (so relatives really do share it), (vi) age
and sex, and (vii) noise. Binary traits use a logistic link with the intercept solved for the
target prevalence; survival traits are Weibull with administrative censoring tuned to the target
censored fraction. Because the liability is on the logit / log-hazard / SD scale, the simulated
betas are directly comparable with the estimates.

**Heterogeneity models** (`--het-model`, strength `--het` in 0..1, `--het-anc`):

| model | meaning | what it probes |
|---|---|---|
| homogeneous | same β on every background | the price of the k-df joint test when a 1-df test would do |
| scaled | β × (1 + het·z), z ~ N(0,1) per background | diffuse LA heterogeneity |
| anc_specific | β on `het-anc`, β·(1−het) elsewhere | effects confined to one background (het = 1) |
| sign_flip | β·(1−2·het) on `het-anc` | opposite directions, where pooled tests cancel |
| strata | LA-homogeneous, β × (1 + het·s_stratum) | effect modification by environment/stratum, not by local ancestry |

## 2. Analysis strategies compared

| method | model | df | what it represents in the pipeline |
|---|---|---|---|
| `std` | total dosage, covariates + PCs | 1 | pooled REGENIE/GENESIS-style GWAS |
| `std_la` | total dosage conditional on LA counts | 1 | "Tractor-adjusted" 1-df test |
| `tractor` | [LA(k−1) \| Dose₁..Dose_k], joint test of the dose block | k | Tractor-GENESIS engine (`tractor_genesis_adapter.R`) |
| `acat` | Cauchy combination of `std` and `tractor` | – | an adaptive omnibus the package could default to |
| `strat_std_fe`/`_re` | `std` within each stratum, IVW fixed / random effects | 1 | stratified runs + `meta_analyze_strata.R`-style meta |
| `strat_tractor` | `tractor` within each stratum, Fisher-combined joint P, IVW per-ancestry β | – | the pipeline's stratified Tractor + meta path |

Each is run under three relatedness handlings: **ignore** (GLM/Cox on everyone), **prune**
(GLM/Cox on a maximal unrelated set at kinship ≤ 2^-4.5), **mixed** (LMM for quantitative
traits by REML; logistic GLMM by penalised quasi-likelihood, as in GMMAT/GENESIS, for binary
traits). Survival traits have no frailty model in the Python evaluator; the R engine uses
coxme for that, which is what `sim_run_engine.R` exercises.

The block score tests mirror the R engine exactly: U = D′Py, V = D′PD, the dose block is
conditioned on the LA block through the Schur complement, per-ancestry one-step estimates
are V⁻¹U, and heterogeneity is a covariance-aware contrast test. Ancestry columns with
minor-allele count below `--mac-min` are dropped, as in the engine.

## 3. Metrics

Measured per replicate, averaged with a Monte-Carlo standard error across replicates:

- **power** at α = 5e-8, 1e-6, 1e-5, 1e-4, 1e-3 (fraction of causal variants detected) and mean
  −log10 P at causal variants (gradation even when power is 0);
- **type-I error** at α = 0.05 … 1e-4 and **λ_GC**, both on the unlinked null chromosome, so
  they are not contaminated by admixture LD with the causal region;
- **heterogeneity detection** (fraction of causal variants with P_HET < 0.05 / 1e-3) and the
  false-heterogeneity rate on the null chromosome; the same for Cochran's Q in the stratified
  meta-analysis;
- **effect recovery** per ancestry: bias, RMSE and 95% CI coverage of the Tractor betas against
  the simulated betas, and the per-ancestry test power;
- run time per method.

## 4. The scenario grid (`sim/scenarios.tsv`)

| group | question |
|---|---|
| calibration | Is every test calibrated under the null with 0 / 30 / 60 % relatives, strong polygenic background, confounding, each trait type? |
| heterogeneity | At what degree of LA heterogeneity does the k-df Tractor test overtake the 1-df pooled test, and how much does it lose when effects are homogeneous? Does ACAT get the best of both? Does stratum-level (environmental) modification look like LA heterogeneity? |
| relatedness | How much do ignore / prune / mixed differ in power and calibration as the family fraction grows; does an estimated GRM do as well as pedigree kinship? |
| confounding | PCs vs true proportions vs stratum dummies under strong stratification. |
| trait_type | The same comparisons for survival (OS/DFS-like) and quantitative traits. |
| sample_size | How the ranking changes when the cohort doubles. |
| strata | A Latino-only run; a small EAS-like group below the stratum minimum. |
| admixture | Tract length (6 vs 20 generations) and its effect on local-ancestry methods. |
| mac_gate | Calibration of the stratified Tractor test as the per-ancestry MAC gate rises (10 / 20 / 40) and the power it costs. |

## 5. Running it

```bash
# self-test (under a minute)
python3 tests/test_simulation.py

# one scenario interactively, 10 replicates, small variant counts for speed
bin/sim_run_scenarios.sh -o results/sim_quick -r 10 -i het_homog,het_amr10 -- --n-variants 1000 --n-null-variants 1500

# the whole grid on SLURM (one array task per scenario, 50 replicates each)
mkdir -p logs && sbatch slurm/submit_simulations.sh
REPS=200 sbatch slurm/submit_simulations.sh                       # more replicates
SIM_WRITE_FILES=1 sbatch slurm/submit_simulations.sh              # also keep replicate 1's files for the R engine

# aggregate
bin/sim_aggregate.py --results results/simulations --out results/simulations/summary --scenarios sim/scenarios.tsv

# or as a workflow
nextflow run simulate.nf -profile slurm --sim_replicates 100 --sim_groups heterogeneity,relatedness
nextflow run simulate.nf -profile slurm --sim_engine_check true   # + R engine on each scenario's replicate 1

# R engine on one simulated replicate (HPC with R, GENESIS, coxme)
bin/sim_run_engine.R --prefix results/simulations/het_amr10.rep1 --trait TRAIT --model binary \
    --ancestries EUR,AFR,AMR --out results/simulations/engine/het_amr10
```

The evaluator and the simulator share one argument list, so any simulator option can be put
in a scenario row; options placed after `--` on the runner apply to every row (useful for
`--n-variants`, `--replicates`, `--relatedness-handling mixed`).

Cost: one replicate of the default cohort (1150 people, 4000 + 4000 variants, six methods,
three handlings) takes 15–30 s on four cores; the GLMM nulls dominate. Fifty replicates of a
scenario is therefore 15–25 minutes of one array task.

## 6. How to read the results into design decisions

The decisions the study is meant to settle, and the evidence for each:

1. **Default test for the Tractor engine.** If `tractor` loses little power to `std` under
   `het_homog` but gains much under `het_amr10`/`het_signflip`, the joint test is a safe
   default. If the loss under homogeneity is large, report `acat` as the primary p-value and
   the joint and 1-df tests alongside.
2. **Pooled Tractor vs stratified Tractor + meta.** Compare `tractor` with `strat_tractor`
   across the heterogeneity and strata groups. Stratifying by global ancestry and then
   meta-analysing costs degrees of freedom and, in small strata, calibration (see the
   mac_gate group); the pooled Tractor model already lets effects differ by background. The
   stratified path is still needed when effects differ by *stratum* (`het_strata`), which
   local ancestry cannot express.
3. **Relatedness.** If `mixed` and `ignore` barely differ in calibration at 30 % relatives
   (binary traits dilute the polygenic correlation), the GRM can be optional for case/control
   traits but should stay on for quantitative and survival traits; `prune` always loses power,
   so it is never the recommended default.
4. **Ancestry adjustment.** PCs computed PC-AiR-style (on the unrelated set) should match the
   true proportions under `conf_pcs` vs `conf_q`; if they do not, more PCs or stratum
   dummies are needed.
5. **MAC gate.** The smallest per-ancestry MAC at which the stratified Tractor test is
   calibrated becomes the default for `tractor_mac_min` when running within strata.

Record conclusions in section 7 as the grid is run on the HPC with ≥ 50 replicates; the
numbers below come from short demonstration runs and should be treated as indicative.

## 7. Findings so far (demonstration run)

Fourteen scenarios, 6 replicates each, 1000 causal-region + 1000 null-chromosome variants,
default cohort of 1150 (EUR 300, AAC 150, LAT1 400, LAT2 300), effect 0.6 on the logit scale
for binary traits. Tables: `sim/demo_results/` (power at 1e-5, λ, type-I error at 1e-3, full
summary). Monte-Carlo error on a power value is roughly ±0.05, on λ about ±0.03, so treat
differences smaller than that as noise; the HPC run with 50+ replicates is what the defaults
should finally rest on.

**Calibration.** Every pooled test (`std`, `std_la`, `tractor`, `acat`) is calibrated on the
null chromosome in every null scenario (λ 0.96–1.08, type-I error at 1e-3 within 0.001–0.002),
including 60 % relatives with a strong polygenic background. The Tractor heterogeneity test
is calibrated too: its false-positive rate at 0.05 is 0.04–0.05 in every scenario.

**Local ancestry absorbs population stratification.** With strong confounding and *no*
ancestry adjustment, the pooled test inflates to λ = 1.95, whereas the Tractor joint test
(λ = 0.95) and the LA-adjusted 1-df test (λ = 0.98) stay calibrated: the LA haplotype counts
carry the stratification. With PCs everything is calibrated. ACAT inherits half the inflation
of its worst component (λ = 1.51), so it is only as safe as its inputs.

**Heterogeneity is where the model choice matters.**

| scenario | std (1 df) | std_la | tractor (k df) | acat | strat_std_fe |
|---|---|---|---|---|---|
| homogeneous effect | 0.25 | 0.27 | 0.20 | 0.25 | 0.27 |
| opposite sign on AMR background | 0.03 | 0.03 | 0.20 | 0.18 | 0.03 |
| effect modified by *stratum*, not LA | 0.23 | 0.23 | 0.10 | 0.20 | 0.18 |

(power at 1e-5, mixed-model handling). The k-df joint test costs about a fifth of the power
when effects are homogeneous and gains six-fold when they oppose each other; ACAT of the
1-df and k-df tests recovers the homogeneous case and keeps most of the sign-flip gain. When
the modification is by global stratum rather than local ancestry, the LA model loses and the
pooled test wins; the stratified meta-analysis's Cochran Q detects that modification (47 %)
where the Tractor heterogeneity test cannot (8 %). Conversely the Tractor heterogeneity test
detects LA-level heterogeneity far better than Cochran Q across strata (sign flip 73 % vs 28 %;
AMR-only quantitative effect 58 % vs 12 %). The two heterogeneity tests are complementary and
both should be reported.

**Effects confined to one background are hard to see at N ≈ 1150.** With a 0.6 logit effect
only on the AMR background, no method reaches 1e-5 in more than 5 % of causal variants; the
per-ancestry AMR test reaches 1e-5 in 10–15 % for quantitative and survival traits. Power for
background-specific effects is a sample-size question (see the `sample_size` and `latino_only`
scenarios) more than a method question.

**Relatedness.** For binary traits, ignoring 60 % relatives barely inflates the pooled tests
(λ ≤ 1.03; Tractor 1.08–1.12), but for a quantitative trait with a strong polygenic background
it does (std 1.08, Tractor 1.18) and the LMM restores λ ≈ 1.0. Pruning relatives is calibrated
but costs the most power (quantitative: 0.62 → 0.45 at 1e-5; binary 0.25 → 0.18). The mixed
model keeps nearly all the power of the full sample (0.55 and 0.23). So: keep the GRM on by
default; never prune.

**Stratified Tractor with Fisher-combined joint p-values is anti-conservative in small
strata.** Under GLM or Cox null models, `strat_tractor` shows λ = 1.14–1.36 in every scenario
(strata of 150–400); the stricter MAC gate helps only a little (1.21 → 1.14 from MAC 10 to 40),
and the stratum-level GLMM null brings it to 1.00–1.03. It also has the lowest power of all
methods (0.05–0.10 vs 0.20 for pooled Tractor under homogeneity). Design consequence: when the
pipeline runs Tractor within strata, the GENESIS mixed-model null is mandatory, not optional,
and the pooled Tractor model (which already lets effects differ by background) should be the
primary analysis, with the per-stratum runs reported as secondary. The random-effects
stratified meta-analysis (DerSimonian–Laird with four strata) is conservative everywhere
(λ ≈ 0.8) and should not be the primary stratified result.

**Survival traits behave like the others** (Cox score tests calibrated; Tractor finds the
AMR-only effect where the pooled test finds nothing), but the Python evaluator has no frailty
model, so the relatedness question for OS/DFS has to be answered by the R engine stage
(`sim_run_engine.R`, coxme).

**Recommended defaults pending the full run:** pooled Tractor-GENESIS with the GRM as the
primary analysis for all three trait types; report P_JOINT, the 1-df LA-adjusted test and
their ACAT combination side by side; per-stratum Tractor and the stratified meta-analysis as
secondary analyses with Cochran Q for stratum-level modification; PC-AiR PCs plus the LA
terms for stratification; no pruning of relatives.
