# Small-sample calibration of the GWAS score tests

Saddlepoint approximation (SPA) of the 1-df tests, likelihood-ratio refit of the joint test, and a
validity floor, in the pipeline's own engine (`bin/tractor_model.R`, `bin/tractor_genesis_adapter.R`).
Written 30 Nov 2026. Sources are cited by PubMed ID (PMID); Firth (1993, *Biometrika* 80:27–38) is not
indexed in PubMed.

## 1. The problem

Every test in the adapter is a score test: one null model per stratum × trait, then for each variant
`U = Σ g_i r_i` (r = martingale residuals for Cox, `y − μ` for logistic) and its model variance `V`, with
`p = 2Φ(−|U|/√V)`. When few people carry the minor allele and few have an event, `U` is a sum of a handful
of skewed terms and the normal approximation is wrong in the tail. The audit reproduced it with the
pipeline's own statistic (n = 1000, 10 % events, MAF 1 %): 58× the nominal rate at P < 1e-5, all of the
excess in the risk direction (z > 0). Common variants were fine. Unbalanced binary traits behave the same
way (fastSPA, PMID 28602423; SAIGE, PMID 30104761; time-to-event: SPACox, PMID 32589924; GATE, PMID 36114182).

## 2. The rule: one method per reported p-value

| column | the one method it comes from | beside it (never combined with it) |
|---|---|---|
| `P_TOTAL`, `P_<anc>` | the SPA hybrid of `## spa=` (its own normal approximation for \|z\| < 2, the saddlepoint beyond) | `P_*_NORMAL`: the model-based normal p of `BETA / SE`, a diagnostic |
| `P_JOINT` (≥ 2 dose terms) | the score test (χ²), **replaced** — not combined — by the likelihood-ratio refit when the score p < `JOINT_REFIT_P` (1e-4) | `P_JOINT_SCORE`, `P_JOINT_METHOD` |
| `P_JOINT` (1 dose term) | that term's `P_<anc>` (the same test) | |
| `P_JOINT_ACAT` | Cauchy combination of the `P_<anc>`: a cross-check, used by no decision, filter or gate | |
| `TESTABLE_*` | a flag against the validity floor; it changes no p-value | `EV_CARRIER_*` |
| `*_EXACT`, `P_PH_*` (10 Dec 2026) | the exact refit of a variant the calibrated p-values screened below `REFIT_SCREEN_P` (section 12): reported beside the scan's columns, never in their place | `REFIT_METHOD` |

Corrections are never layered: no p is corrected twice, multiplied, or switched by its own value except
the documented refit threshold. `tests/test_tractor_model.R` recomputes a reported `P_TOTAL` from scratch and
checks it is identical to exactly one method's output; the chassis suite checks `P_JOINT = P_JOINT_SCORE`
wherever `P_JOINT_METHOD = score`, and that the floor leaves every p unchanged.

## 3. What the literature establishes

**The saddlepoint.** For a centred statistic S with cumulant generating function K (derivatives K′, K″),
solve K′(ζ) = s; with `w = sign(ζ)√(2(ζs − K(ζ)))` and `v = ζ√K″(ζ)`,
`P(S < s) ≈ Φ(w + log(v/w)/w)` (Barndorff-Nielsen's form; the two-sided p is the sum of both tails), used
from |z| ≥ 2 on, the normal approximation below (fastSPA PMID 28602423; SPACox PMID 32589924; GATE
PMID 36114182; SPAmix PMID 41102819). Unlike the normal approximation it uses every cumulant, so it is
right in the skewed tail.

**Cox, prospective (SPACox, PMID 32589924).** S = Σ G_i R_i from the null Cox model's martingale residuals
(Σ R = 0, and R is orthogonal to the covariates at the null fit); the residuals are treated as i.i.d. draws, so
K(t) = Σ_i K₀(G_i t) with the empirical CGF K₀(t) = log(n⁻¹ Σ_j e^{t R_j}), computed once per null; the hybrid
with cutoff 2 (our `empirical` option applies it to the genotype projected on the covariates, as fastSPA does).
SPAmix (PMID 41102819) shows that this "identically distributed residuals" assumption fails when the event
rate differs by ancestry — SPACox then gives inflated *or* deflated error rates even with PCs as covariates.

**Cox frailty / GRM (GATE, PMID 36114182).** The frailty likelihood is written as a modified Poisson GLMM;
T = G̃′(δ − μ̂), G̃ = G − X̃(X̃′ŴX̃)⁻¹X̃′G, Ŵ = diag(μ̂); the GRM enters through a variance ratio
r̂ = G̃′Q̂G̃ / G̃′ŴG̃ estimated once from ≥ 30 markers with MAC ≥ 20 (to a CV < 0.001); the SPA uses
K(ξ) = Σ μ̂_i(e^{G̃_i cξ} − G̃_i cξ − 1), c = (r̂ G̃′ŴG̃)^{−1/2}; calibrated down to MAC 20 at 90 % censoring.

**Binary.** fastSPA (PMID 28602423): y_i ~ Bernoulli(μ̂_i) from the null, K(t) = Σ log(1 − μ̂_i + μ̂_i e^{G̃_i t})
− t Σ G̃_i μ̂_i, with a partial normal approximation for non-carriers. SAIGE (PMID 30104761) applies it in a
logistic mixed model, rescaling by the variance ratio. GENESIS (PMID 31329242), whose null models the adapter
uses, has a `Score.SPA` option for binary traits in `assocTestSingle` (package documentation; the package
paper does not describe it). Firth's penalized likelihood (Heinze & Schemper 2002,
PMID 12210625) gives finite estimates under separation; for low-count variants it has the best combination
of type I error and power among logistic tests, and MAC is the parameter that governs calibration
(Ma et al. 2013, PMID 23788246).

**Admixed samples and local ancestry (SPAmix, PMID 41102819).** A *retrospective* test: the residuals R are
fixed and the genotypes are random, G_i ~ Binomial(2, q_i) with individual allele frequencies from PCs. It
needs only residuals, so it applies to any trait with a null model, Cox martingale residuals included.
*SPAmix_local* tests ancestry-specific effects with local ancestry: S^(k) = Σ_i R_i G_i^(k),
G_i^(k) ~ Binomial(h_i^(k), q^(k)) with h the local-ancestry (haplotype) count and q̂^(k) = ΣG^(k)/Σh^(k);
mean q^(k) Σ R_i h_i^(k), variance Σ R_i² h_i^(k) q^(k)(1 − q^(k)), K^(k)(t) = Σ_i h_i^(k) log(1 − q^(k) + q^(k)e^{R_i t})
(centred), the same hybrid with cutoff 2. Its simulations: Tractor (a regular logistic regression) is
inflated for binary traits with low prevalence; SPAmix_local controls type I error and performs like
Tractor otherwise; SPAmix_CCT combines the per-ancestry and the total-genotype p with a Cauchy combination.

**Tractor (PMID 33462486)** itself is the local-ancestry regression (LA terms + one dose per ancestry) with
Wald / likelihood-ratio tests; it has no small-sample correction. **ACAT** (Liu & Xie 2020, PMID 33012899;
Liu et al. 2019, PMID 30849328): T = Σ w_j tan((0.5 − p_j)π), p = 0.5 − arctan(T)/π, valid under arbitrary
dependence in the tail. **Firth for Cox** (Heinze & Schemper 2001, PMID 11252585): l*(β) = l(β) + ½ log|I(β)|,
finite under monotone likelihood; penalized likelihood-ratio tests preferred over Wald.

## 4. Alternatives reviewed, and which fits this study

| approach | what it handles | fit for admixed Latino strata, Cox primary, Tractor model, relatives possible |
|---|---|---|
| SPACox (PMID 32589924) | skewed score, unrelated, one population | **Weak.** Assumes i.i.d. residuals; fails when hazard varies by ancestry (PMID 41102819) — exactly our case (Native American ancestry and relapse, PMID 21297632). Kept as `SPA_METHOD=empirical`. |
| SPAmix / SPAmix_local (PMID 41102819) | skewed score in admixed samples; local-ancestry-specific tests; any trait via residuals | **Best fit; adopted** (`SPA_METHOD=retrospective`, default), made conditional on the allele counts (section 5). Our Tractor files give h and q per background directly. |
| SPAGRM (PMID 39915470) | the retrospective approach with related samples (joint genotype distribution from the GRM) | Needed only if relatives stay in: an analysis is fitted on its unrelated people unless more than 5 % of its candidates are related, when `SURVIVAL_RELATEDNESS=auto` fits the frailty model instead (section 8 item 6). **An option since 2 Dec 2026** (`SURVIVAL_RELATEDNESS=spagrm`, `ARM=survival_spagrm`; section 10): `P_TOTAL` only. |
| GATE (PMID 36114182) | frailty (GRM) Cox + SPA + variance ratio | The coxme path is the primary model only where more than 5 % of an analysis is related (`SURVIVAL_RELATEDNESS=auto`), else the sensitivity arm; its variance ratio needs the frailty model's attenuation term (supplement), not implemented. |
| WtCoxG (PMID 40940456) | weighted Cox for case ascertainment, external MAFs, SPA | Not our problem: trial cohorts, no case ascertainment. |
| GRAB (R package; listed by PMID 41102819) | implements SPACox, SPAmix, SPAGRM, WtCoxG | Owner's decision (30 Nov): no package call; its methods were read for correctness only. **2 Dec 2026: SPAGRM is run through GRAB 0.2.5** (conda-forge `r-grab`, GPL >= 2; section 10), its exported functions only; SPACox and SPAmix stay our own code (section 5). To confirm (section 10, "For the owner"). |
| Firth / penalized LRT (PMIDs 11252585, 12210625, 23788246) | separation, few events, rare variants | **Adopted for the joint-test refit**; too slow genome-wide (SPACox reports Firth > 6,000× slower), so only below the score screen. |
| Efficient resampling (PMID 26363037; with SPA, PMID 31866045) | exact-ish p by permuting only carriers; mid-p | A check for top hits; the retrospective SPA approximates exactly this (genotypes random given residuals). Not implemented. |
| Logistic LRT in related samples (PMID 33542345) | rare binary variants, families | LRT best calibrated; consistent with refitting the joint test. |

## 5. What the pipeline does, established vs. our extension

1-df tests (`P_TOTAL`, `P_<anc>`; `## spa=`):

* **Survival, `retrospective` (default)** — SPAmix_local's CGF (established), applied to *this pipeline's
  statistic*: each 1-df test's score is U = Σ_i R_i g_i with g = Σ_j c_j Dose_j + (local-ancestry part), where
  c are the coefficients of the efficient score of the dose term given the LA terms and the other doses
  (from the information matrix). Under the retrospective model the doses are independent Binomial(h_ij, q_j)
  given local ancestry: S has joint CGF K(τ, ζ) = Σ_j Σ_i h_ij log(1 − q_j + q_j e^{τ_j + ζ c_j R_i}) with the
  background allele counts T_j = Σ_i Dose_ij.
  **Our extensions**: (a) the conditional (efficient) score instead of SPAmix_local's marginal S^(k) — the
  same numerator as the reported `BETA_<anc>` / `Z_<anc>`; (b) for `P_TOTAL` (c_j = 1) the individual allele
  frequency is Σ_j h_ij q_j / 2 from local ancestry instead of a PC regression; (c) for a one-ancestry stratum
  it reduces to SPAmix with one frequency; (d) **the distribution is taken given each background's observed
  allele count** T_j (Skovgaard's double saddlepoint, Skovgaard 1987, *J Appl Prob* 24:875–887, not in PubMed):
  q̂_j = T_j / H_j is estimated from the very genotypes being tested, and plugging it into the binomial model
  gives the *unconditional* distribution (allele count random), whose tails are heavier than those given T
  (for a rare variant its fourth cumulant is larger by about 3·E[R²]² per allele). In our first grid that
  version (SPAmix_local as published, PMID 41102819) was valid but conservative for rare variants — O/E
  0.18–0.6 at 1e-4 with 30 %
  events — and Monte Carlo at fixed MAC confirmed it (MAC 10, z = 3: true 2.7e-3, unconditional SPA 4.6e-3,
  conditional SPA 2.8e-3). Given T the test approximates the permutation test within each background; its
  variance is q̂(1 − q̂)[Σ h R² − (Σ h R)²/H]. Cox strata need nothing extra (the residuals are fixed).
* **Survival, `empirical`** — SPACox's empirical CGF (established), applied to the genotype projected (OLS) on
  the covariates and Cox-stratum indicators, variance Σ G̃_i² var(R); extension: one empirical CGF per Cox
  stratum. K₀ is tabulated once on a dense grid and interpolated (cubic Hermite with K₀′, K₀″).
* **Binary** — fastSPA's Bernoulli CGF (established), G̃ projected with weights μ̂(1 − μ̂), z from the model
  variance; with a GRM this is SAIGE's rescaling but with the exact per-variant variance (G′PG) instead of one
  ratio. Exact, no partial normal approximation (our samples are small).
* **Quantitative** — the normal approximation: a linear model's score is a weighted sum of near-normal
  residuals and its tail is not skewed by the outcome; SPA would change nothing material.

Joint test (`P_JOINT`, k dose terms): a k-df quadratic form has no simple CGF, so below `JOINT_REFIT_P` the
score p is replaced by a **likelihood-ratio refit**: full = covariates (+ Cox strata) + LA + doses vs
reduced = covariates + LA (the H0 of `P_JOINT`), by `survival::coxph` / `glm`; **Firth-penalized** (penalty =
the full model's information in both fits, as coxphf / logistf) when a tested background has fewer than
`FIRTH_EVENTS_MIN` (10) events / cases among its minor-allele carriers, or the ML fit fails, warns of an
infinite coefficient or does not converge. coxphf / logistf are not installable here, so both Firth fits are
our own code; the unit tests check it against coxph, glm and brglm2 and the penalized score against the
numerical gradient. With a GRM there is no refit (no coxme/GLMM likelihood comparison is attempted); a survival analysis
fitted on its unrelated set has none (section 8 item 6), so its joint test is refitted. The
score-screen-then-refit design is ours (Firth fallback screens are common practice, but not from these papers).

## 6. Validity floor

`TESTABLE_*` = 1 when the test's minor allele count ≥ `VALID_MAC_MIN` and the **expected** events (cases)
among the minor-allele carriers, carriers × D/N, ≥ `VALID_EVENTS_MIN`. The observed count among carriers is
reported (`EV_CARRIER_*`) but not used: it depends on the association itself (null variants with many events
among their carriers are precisely the extreme ones), so a floor on it would select on the outcome.
Defaults from section 7: `VALID_MAC_MIN = 20` (the survival saddlepoint holds to P 1e-5 from MAC 20, the binary
one from MAC 10; one setting, so the stricter value), `VALID_EVENTS_MIN = 1` (below about 0.5 expected events
both are anti-conservative). This matches GATE's reported range (MAC ≥ 20, PMID 36114182) and the handoff
contract's MAC 20 (the `MAC_MIN` gate, which decides what is *tested*, stays 10 until you decide).

**Where the flags act (decision SP-3, 1 Dec 2026).** Variants are still tested from `MAC_MIN`, and every table keeps
them with their flags; no p-value is changed. But for a survival or binary trait a variant counts as a hit or a lead SNP
only through a test whose flag is 1: `P_TOTAL` through `TESTABLE_TOTAL`, `P_<anc>` through `TESTABLE_<anc>`, and
`P_JOINT` through `TESTABLE_JOINT`, which is 1 only when every dose term the joint test tests is testable. That holds in
the adapter's significant, heterogeneous and ancestry-specific tables, the study-term sensitivity's lead SNPs,
`GWAS_FILTER` (`bin/filter_gwas_results.py`), the lead-SNP comparison (`bin/lead_snp_comparison.sh`), the MR-MEGA lead
list (`bin/mrmega_lead_snps.sh`: every stratum estimate that entered the variant's meta-analysis must be testable, read
from `<trait>.testable.tsv`) and STEP 2's counts (`lead_snps_floor.tsv`, the run record's `lead_snps.tsv` and
`summary.md`); each says how many it left out. The pooled file's flags follow the same all-strata rule. `top_hits.tsv`
stays the top 1000 by P, with the flags. Quantitative traits are not filtered (normal approximation, by design).

## 7. Null simulations (`tests/sim/`)

Scripts in `tests/sim/`: `sim_cox_standard.R`, `sim_binary_standard.R`, `sim_tractor.R` (local ancestry),
`sim_admixed_total.R`, `sim_power.R`, `summarise.R`; `check_vectorised.R` (run by the chassis suite) shows the vectorised score and
information they use equal `cox_ops`, and every p-value comes from `spa_p1()`, `joint_refit()` and `acat()` of
`bin/tractor_model.R`. Null model: hazard (or logit) 0.5·x1 + 0.5·x2, x1 ~ Bernoulli(0.5), x2 ~ N(0, 1), uniform
censoring tuned to the event rate; genotypes independent of everything. Cells are observed / expected counts
of p < α (O/E, normal → SPA); the Monte-Carlo SD of an O/E is about 1/√expected (±0.3 with 10 expected, ±1 with 1).
No MAC filter in the grids (the floor is read off them); the pipeline itself tests only MAC ≥ `MAC_MIN` (10).

**7.1 Cox, standard model** (3457615 tests over 36 scenarios; 1–1.6 × 10⁵ per scenario, 6 × 10⁴ at
n = 2000). The normal approximation is anti-conservative everywhere below MAF 5 %, always in the risk direction
(risk share = the fraction of normal p < 1e-4 with z > 0); the retrospective SPA brings O/E to ≈ 1 at 1e-3 and
1e-4. Pooled over the grid at 1e-6: normal 773 (2674 observed / 3.5 expected), SPA 12 (42 / 3.5) — almost all
of the remaining far-tail excess is below the floor (MAC < 20 or < 0.5 expected events; 7.4).

| n | events | MAF | tests | 1e-3 | 1e-4 | 1e-5 | risk share |
|---|---|---|---|---|---|---|---|
| 500 | 40 (8%) | 0.005 | 119196 | 19.58 → 3.03 | 115.88 → 8.98 | 782.90 → 66.28 | 1.00 |
| 500 | 40 (8%) | 0.01 | 119996 | 10.63 → 1.08 | 52.59 → 0.83 | 272.51 → 2.50 | 1.00 |
| 500 | 40 (8%) | 0.02 | 100000 | 5.75 → 1.09 | 21.10 → 1.20 | 83.00 → 1.00 | 1.00 |
| 500 | 40 (8%) | 0.05 | 100000 | 3.26 → 0.97 | 7.80 → 1.20 | 28.00 → 2.00 | 1.00 |
| 500 | 50 (10%) | 0.005 | 119246 | 17.63 → 1.11 | 99.89 → 0.84 | 672.67 → 0.84 | 1.00 |
| 500 | 50 (10%) | 0.01 | 119991 | 9.30 → 1.12 | 40.09 → 2.00 | 188.35 → 8.33 | 1.00 |
| 500 | 50 (10%) | 0.02 | 100000 | 4.93 → 1.12 | 16.00 → 1.50 | 63.00 → 3.00 | 1.00 |
| 500 | 50 (10%) | 0.05 | 100000 | 2.17 → 0.99 | 5.30 → 0.90 | 16.00 → 0.00 | 1.00 |
| 500 | 150 (30%) | 0.005 | 119207 | 15.54 → 0.88 | 86.11 → 0.67 | 517.84 → 0.84 | 1.00 |
| 500 | 150 (30%) | 0.01 | 119994 | 6.57 → 0.86 | 25.42 → 1.50 | 110.01 → 6.67 | 1.00 |
| 500 | 150 (30%) | 0.02 | 100000 | 3.49 → 0.94 | 9.40 → 1.10 | 32.00 → 0.00 | 1.00 |
| 500 | 150 (30%) | 0.05 | 100000 | 1.83 → 1.15 | 3.60 → 1.10 | 6.00 → 0.00 | 1.00 |
| 1000 | 80 (8%) | 0.005 | 119997 | 10.28 → 1.09 | 46.50 → 1.42 | 223.34 → 8.33 | 1.00 |
| 1000 | 80 (8%) | 0.01 | 100000 | 5.45 → 1.07 | 21.00 → 1.60 | 81.00 → 3.00 | 1.00 |
| 1000 | 80 (8%) | 0.02 | 100000 | 3.40 → 0.99 | 10.50 → 1.20 | 36.00 → 1.00 | 1.00 |
| 1000 | 80 (8%) | 0.05 | 100000 | 2.13 → 1.00 | 4.20 → 1.20 | 12.00 → 1.00 | 1.00 |
| 1000 | 100 (10%) | 0.005 | 159991 | 9.67 → 1.06 | 42.63 → 0.88 | 210.01 → 1.88 | 1.00 |
| 1000 | 100 (10%) | 0.01 | 160000 | 4.93 → 0.93 | 16.06 → 0.81 | 55.00 → 0.62 | 1.00 |
| 1000 | 100 (10%) | 0.02 | 160000 | 3.24 → 0.93 | 7.19 → 0.56 | 20.00 → 1.25 | 1.00 |
| 1000 | 100 (10%) | 0.05 | 100000 | 1.95 → 1.07 | 3.90 → 0.70 | 9.00 → 2.00 | 1.00 |
| 1000 | 300 (30%) | 0.005 | 119997 | 6.96 → 0.93 | 27.50 → 0.92 | 127.50 → 2.50 | 1.00 |
| 1000 | 300 (30%) | 0.01 | 100000 | 3.26 → 0.91 | 9.40 → 1.00 | 26.00 → 1.00 | 1.00 |
| 1000 | 300 (30%) | 0.02 | 100000 | 2.38 → 1.13 | 6.60 → 1.60 | 19.00 → 1.00 | 1.00 |
| 1000 | 300 (30%) | 0.05 | 100000 | 1.22 → 0.91 | 2.10 → 1.10 | 5.00 → 1.00 | 1.00 |
| 2000 | 160 (8%) | 0.005 | 60000 | 5.67 → 0.87 | 19.17 → 1.00 | 71.67 → 0.00 | 1.00 |
| 2000 | 160 (8%) | 0.01 | 60000 | 3.52 → 1.08 | 9.67 → 1.00 | 31.67 → 0.00 | 1.00 |
| 2000 | 160 (8%) | 0.02 | 60000 | 2.12 → 1.10 | 6.50 → 1.33 | 16.67 → 0.00 | 1.00 |
| 2000 | 160 (8%) | 0.05 | 60000 | 1.42 → 1.05 | 3.17 → 0.83 | 3.33 → 0.00 | 1.00 |
| 2000 | 200 (10%) | 0.005 | 60000 | 5.77 → 1.03 | 19.83 → 1.00 | 80.00 → 3.33 | 1.00 |
| 2000 | 200 (10%) | 0.01 | 60000 | 2.97 → 1.07 | 9.00 → 1.33 | 43.33 → 3.33 | 1.00 |
| 2000 | 200 (10%) | 0.02 | 60000 | 2.48 → 1.27 | 5.50 → 1.17 | 13.33 → 1.67 | 1.00 |
| 2000 | 200 (10%) | 0.05 | 60000 | 1.35 → 0.90 | 2.17 → 1.33 | 6.67 → 1.67 | 1.00 |
| 2000 | 600 (30%) | 0.005 | 60000 | 3.60 → 0.92 | 10.00 → 1.00 | 36.67 → 1.67 | 1.00 |
| 2000 | 600 (30%) | 0.01 | 60000 | 2.62 → 1.03 | 4.50 → 1.50 | 11.67 → 0.00 | 1.00 |
| 2000 | 600 (30%) | 0.02 | 60000 | 1.55 → 0.95 | 2.67 → 0.67 | 6.67 → 1.67 | 1.00 |
| 2000 | 600 (30%) | 0.05 | 60000 | 1.22 → 1.05 | 1.83 → 1.00 | 0.00 → 0.00 | 1.00 |


**7.2 Why retrospective, and why conditional.** The first grid (n = 1000, ten scenarios, 2.66 × 10⁶ tests) ran
SPAmix_local's *unconditional* binomial CGF and SPACox's empirical CGF side by side; pooled O/E at 1e-3 / 1e-4 / 1e-5: unconditional retrospective 0.75 / 0.58 / 0.45, SPACox
0.97 / 0.99 / 0.90 (2.26 at 1e-6, 6 vs 2.7). The unconditional form was valid but conservative (to 0.18 at 1e-4 with 30 % events, MAF 0.5 %),
which led to the conditional form (section 5 (d)). SPACox was calibrated in these *homogeneous* samples, but not
when the hazard depends on ancestry (`sim_admixed_total.R`: two-way admixed, n = 1000, 100 events, hazard
exp(1.5 · global AMR + 0.3 x2) adjusted for global AMR and x2, 1.2 × 10⁵ total-dose tests per pattern):

| allele more common on | normal 1e-2 / 1e-3 / 1e-4 | retrospective (default) | SPACox (empirical) |
|---|---|---|---|
| AMR (q 0.02 vs 0.002) | 1.63 / 4.50 / 14.52 | 0.99 / 0.94 / 0.67 | **1.35 / 1.42 / 1.42** |
| EUR (q 0.02 vs 0.002) | 1.75 / 5.38 / 18.27 | 1.02 / 1.17 / 0.92 | **0.83 / 0.86 / 0.50** |

SPACox is off already at 1e-2 (±0.03 Monte-Carlo error), in either direction depending on where the allele
is common — the failure SPAmix (PMID 41102819) describes, here with the pipeline's own code.

**7.3 Binary, standard model** (fastSPA; 4.8 × 10⁶ tests). Calibrated from MAC 10 at every n and case fraction.

| n | cases | MAF | tests | 1e-3 | 1e-4 | 1e-5 |
|---|---|---|---|---|---|---|
| 500 | 21 (4%) | 0.005 | 218536 | 14.87 → 6.77 | 75.23 → 35.33 | 399.02 → 188.53 |
| 500 | 24 (5%) | 0.02 | 200000 | 4.86 → 0.86 | 15.30 → 0.90 | 50.50 → 1.00 |
| 500 | 25 (5%) | 0.01 | 219995 | 7.93 → 1.13 | 28.91 → 2.05 | 128.64 → 9.09 |
| 500 | 28 (6%) | 0.05 | 200000 | 2.37 → 0.79 | 4.60 → 0.85 | 13.00 → 1.50 |
| 500 | 84 (17%) | 0.005 | 218512 | 3.76 → 0.92 | 10.39 → 1.78 | 33.87 → 2.75 |
| 500 | 93 (19%) | 0.05 | 200000 | 1.24 → 1.05 | 2.30 → 1.30 | 3.00 → 1.50 |
| 500 | 101 (20%) | 0.02 | 200000 | 1.39 → 0.98 | 2.65 → 1.00 | 4.50 → 1.00 |
| 500 | 109 (22%) | 0.01 | 219993 | 1.66 → 1.00 | 3.68 → 1.18 | 4.55 → 1.36 |
| 1000 | 41 (4%) | 0.02 | 200000 | 3.88 → 1.12 | 12.00 → 1.30 | 38.50 → 3.00 |
| 1000 | 46 (5%) | 0.01 | 200000 | 5.33 → 0.91 | 17.90 → 0.85 | 57.00 → 0.50 |
| 1000 | 53 (5%) | 0.05 | 200000 | 2.04 → 1.03 | 4.20 → 0.90 | 9.50 → 0.50 |
| 1000 | 59 (6%) | 0.005 | 219995 | 6.53 → 1.32 | 22.64 → 4.14 | 95.00 → 17.73 |
| 1000 | 191 (19%) | 0.005 | 219991 | 2.37 → 1.11 | 4.77 → 1.14 | 12.73 → 0.00 |
| 1000 | 201 (20%) | 0.05 | 200000 | 1.02 → 0.97 | 1.10 → 0.85 | 2.00 → 1.00 |
| 1000 | 214 (21%) | 0.01 | 200000 | 1.33 → 0.93 | 2.25 → 0.85 | 2.50 → 0.00 |
| 1000 | 226 (23%) | 0.02 | 200000 | 1.11 → 0.98 | 0.95 → 0.45 | 2.50 → 1.50 |
| 2000 | 96 (5%) | 0.05 | 200000 | 1.45 → 0.88 | 2.95 → 1.10 | 7.00 → 1.50 |
| 2000 | 99 (5%) | 0.01 | 200000 | 3.23 → 0.91 | 8.70 → 0.70 | 19.50 → 0.50 |
| 2000 | 103 (5%) | 0.02 | 200000 | 2.08 → 0.93 | 5.30 → 0.75 | 10.00 → 0.50 |
| 2000 | 121 (6%) | 0.005 | 200000 | 4.41 → 0.93 | 13.25 → 1.15 | 43.00 → 1.50 |
| 2000 | 380 (19%) | 0.02 | 200000 | 1.08 → 1.00 | 1.40 → 0.80 | 1.50 → 0.50 |
| 2000 | 396 (20%) | 0.005 | 200000 | 1.69 → 1.03 | 3.00 → 0.90 | 6.00 → 0.50 |
| 2000 | 409 (20%) | 0.05 | 200000 | 0.99 → 0.96 | 1.40 → 1.05 | 1.00 → 0.00 |
| 2000 | 424 (21%) | 0.01 | 200000 | 1.12 → 0.98 | 1.90 → 1.10 | 3.00 → 0.50 |

**7.4 Validity floor** (pooled; E = expected events among carriers, MAC × D/N). Cox, retrospective SPA:

| MAC | tests | normal 1e-4 | SPA 1e-3 | SPA 1e-4 | SPA 1e-5 | SPA 1e-6 |
|---|---|---|---|---|---|---|
| 1-4 | 177969 | 155.17 | 2.43 | 6.24 | 49.45 (88/1.8) | 185.43 (33/0.2) |
| 5-9 | 519639 | 50.84 | 0.99 | 1.19 | 3.27 (17/5.2) | 9.62 (5/0.5) |
| 10-14 | 444005 | 29.12 | 1.04 | 1.10 | 2.93 (13/4.4) | 2.25 (1/0.4) |
| 15-19 | 367791 | 17.59 | 0.98 | 1.03 | 1.09 (4/3.7) | 5.44 (2/0.4) |
| 20-29 | 453424 | 12.75 | 0.98 | 1.30 | 1.76 (8/4.5) | 2.21 (1/0.5) |
| 30-49 | 642082 | 7.51 | 1.05 | 1.01 | 0.62 (4/6.4) | 0.00 (0/0.6) |
| 50+ | 852705 | 3.85 | 1.01 | 1.06 | 1.29 (11/8.5) | 0.00 (0/0.9) |
| **≥ 10, E ≥ 1** | 2667475 | 11.07 | 1.01 | 1.11 | 1.42 (38/26.7) | 1.50 (4/2.7) |
| **≥ 20, E ≥ 1** | 1948211 | 7.12 | 1.01 | 1.10 | 1.18 (23/19.5) | 0.51 (1/1.9) |
| **≥ 30, E ≥ 1** | 1494787 | 5.42 | 1.02 | 1.04 | 1.00 (15/14.9) | 0.00 (0/1.5) |
| E < 0.5 (any MAC) | 186029 | 140.75 | 2.26 | 6.40 | 49.45 (92/1.9) | 193.52 (36/0.2) |

Binary, fastSPA:

| MAC | tests | normal 1e-4 | fastSPA 1e-3 | fastSPA 1e-4 | fastSPA 1e-5 | fastSPA 1e-6 |
|---|---|---|---|---|---|---|
| 1-4 | 215531 | 58.37 | 6.95 | 36.70 | 190.23 (410/2.2) | 1150.65 (248/0.2) |
| 5-9 | 615715 | 22.41 | 1.10 | 2.40 | 10.72 (66/6.2) | 73.09 (45/0.6) |
| 10-14 | 536676 | 11.94 | 1.04 | 1.29 | 1.12 (6/5.4) | 0.00 (0/0.5) |
| 15-19 | 510332 | 9.60 | 0.94 | 0.86 | 0.20 (1/5.1) | 0.00 (0/0.5) |
| 20-29 | 647617 | 8.18 | 0.95 | 0.93 | 1.08 (7/6.5) | 0.00 (0/0.6) |
| 30-49 | 928113 | 5.10 | 0.95 | 0.87 | 1.29 (12/9.3) | 0.00 (0/0.9) |
| 50+ | 1463038 | 3.02 | 0.98 | 0.96 | 0.82 (12/14.6) | 0.00 (0/1.5) |
| **≥ 10, E ≥ 0** | 4085776 | 6.30 | 0.97 | 0.97 | 0.93 (38/40.9) | 0.00 (0/4.1) |
| **≥ 20, E ≥ 1** | 2985084 | 4.52 | 0.96 | 0.92 | 0.97 (29/29.9) | 0.00 (0/3.0) |

Reading: the survival saddlepoint holds to 1e-4 from MAC 10, to 1e-5 and 1e-6 only from MAC 20 (MAC 10–14 is
≈ 3× at 1e-5); the binary one holds to 1e-5 from MAC 10. Below about 0.5 expected events among carriers both
fail. Hence `VALID_MAC_MIN = 20`, `VALID_EVENTS_MIN = 1`.

**7.5 Local-ancestry model, three-way admixed** (Dirichlet global ancestry, means AMR 0.45 / EUR 0.45 / AFR 0.10;
each haplotype's ancestry drawn from its person's proportions; the outcome depends on global AMR ancestry, log HR
or log OR 1.0, adjusted for; per variant each background's frequency is the base MAF × 1/3, 1 or 3; MAC gate 5).
1-df tests, O/E normal → SPA; last column: the SPA within the floor (MAC ≥ 20, E ≥ 1):

| trait | n | events | base MAF | test | tests | 1e-3 | 1e-4 | 1e-5 | SPA 1e-4 within floor |
|---|---|---|---|---|---|---|---|---|---|
| binary | 1000 | 61 (6%) | 0.01 | P_TOTAL | 56350 | 3.96 → 0.89 | 10.47 → 0.71 | 30.17 → 0.00 | 0.77 (3/3.9) |
| binary | 1000 | 61 (6%) | 0.01 | P_EUR | 42394 | 6.37 → 1.01 | 23.59 → 1.42 | 73.12 → 0.00 | 1.08 (2/1.9) |
| binary | 1000 | 61 (6%) | 0.01 | P_AMR | 42761 | 5.36 → 1.19 | 20.58 → 1.17 | 88.87 → 2.34 | 0.53 (1/1.9) |
| binary | 1000 | 61 (6%) | 0.01 | P_AFR | 15360 | 8.27 → 0.78 | 26.69 → 1.30 | 110.68 → 0.00 | - |
| binary | 1000 | 185 (18%) | 0.01 | P_TOTAL | 56219 | 1.65 → 1.00 | 1.96 → 0.53 | 3.56 → 1.78 | 0.52 (2/3.9) |
| binary | 1000 | 185 (18%) | 0.01 | P_EUR | 42590 | 2.21 → 0.87 | 3.99 → 1.64 | 11.74 → 0.00 | 1.61 (3/1.9) |
| binary | 1000 | 185 (18%) | 0.01 | P_AMR | 42733 | 2.01 → 1.22 | 3.28 → 0.47 | 2.34 → 0.00 | 0.00 (0/1.9) |
| binary | 1000 | 185 (18%) | 0.01 | P_AFR | 14388 | 2.71 → 1.11 | 7.65 → 0.00 | 0.00 → 0.00 | - |
| survival | 1000 | 100 (10%) | 0.01 | P_TOTAL | 56250 | 4.25 → 1.10 | 15.11 → 2.49 [SPACox 1.07 / 1.78] | 72.89 → 0.00 | 2.29 (9/3.9) |
| survival | 1000 | 100 (10%) | 0.01 | P_EUR | 42934 | 7.73 → 1.16 | 29.58 → 1.16 | 144.41 → 0.00 | 0.53 (1/1.9) |
| survival | 1000 | 100 (10%) | 0.01 | P_AMR | 42248 | 7.03 → 0.95 | 33.85 → 1.42 | 130.18 → 0.00 | 1.65 (3/1.8) |
| survival | 1000 | 100 (10%) | 0.01 | P_AFR | 15706 | 10.63 → 0.89 | 49.66 → 0.00 | 267.41 → 0.00 | 0.00 (0/0.0) |
| survival | 1000 | 100 (10%) | 0.05 | P_TOTAL | 40000 | 1.98 → 1.07 | 4.75 → 0.50 [SPACox 0.95 / 1.00] | 12.50 → 0.00 | 0.50 (2/4.0) |
| survival | 1000 | 100 (10%) | 0.05 | P_EUR | 39986 | 4.18 → 1.00 | 12.25 → 1.25 | 52.52 → 2.50 | 1.42 (4/2.8) |
| survival | 1000 | 100 (10%) | 0.05 | P_AMR | 39995 | 3.43 → 1.05 | 13.25 → 0.75 | 47.51 → 2.50 | 1.05 (3/2.9) |
| survival | 1000 | 100 (10%) | 0.05 | P_AFR | 29411 | 7.79 → 0.71 | 30.94 → 1.70 | 146.20 → 0.00 | 0.76 (1/1.3) |
| survival | 1000 | 300 (30%) | 0.01 | P_TOTAL | 56270 | 2.81 → 0.92 | 5.51 → 0.71 [SPACox 1.00 / 0.89] | 23.10 → 0.00 | 0.77 (3/3.9) |
| survival | 1000 | 300 (30%) | 0.01 | P_EUR | 42484 | 4.50 → 0.97 | 13.89 → 0.94 | 56.49 → 2.35 | 1.07 (2/1.9) |
| survival | 1000 | 300 (30%) | 0.01 | P_AMR | 42628 | 4.67 → 0.68 | 13.37 → 0.94 | 42.23 → 2.35 | 1.59 (3/1.9) |
| survival | 1000 | 300 (30%) | 0.01 | P_AFR | 15504 | 7.68 → 0.64 | 32.89 → 0.00 | 167.70 → 0.00 | 0.00 (0/0.0) |
| survival | 2000 | 160 (8%) | 0.01 | P_TOTAL | 31846 | 3.20 → 1.04 | 10.36 → 1.26 [SPACox 0.94 / 1.88] | 25.12 → 0.00 | 1.37 (4/2.9) |
| survival | 2000 | 160 (8%) | 0.01 | P_EUR | 29009 | 6.31 → 1.17 | 25.51 → 0.69 | 117.21 → 0.00 | 1.38 (2/1.5) |
| survival | 2000 | 160 (8%) | 0.01 | P_AMR | 29009 | 6.58 → 1.00 | 27.58 → 1.72 | 117.21 → 3.45 | 2.07 (3/1.4) |
| survival | 2000 | 160 (8%) | 0.01 | P_AFR | 14433 | 10.46 → 1.11 | 51.96 → 1.39 | 284.07 → 0.00 | 0.00 (0/0.0) |

After the correction every per-ancestry test is within Monte-Carlo error, and so is the total-dose test in four
of the five survival scenarios. One cell was not: with 10 % events and base MAF 1 % the total-dose test kept
O/E ≈ 2.5 at 1e-4 (14 vs 5.6 expected; 9 vs 3.9 within the floor) — SPACox the same (1.78). A Monte-Carlo check
of the double saddlepoint with 1–3 alleles on a background found its far upper tail 20–50 % light; that, and
chance, were the candidate explanations.

**Rechecked (1 Dec 2026), ten times larger:** the same scenario on two new cohorts (seeds 11 and 12, 200,000
variants each, `Rscript tests/sim/sim_tractor.R survival 1000 0.10 0.01 200000 <out.rds> <seed>`, about 41 min
each), 375,213 total-dose tests. O/E with exact Poisson 95 % intervals:

| set | tests | SPA 1e-3 | SPA 1e-4 | normal 1e-4 | SPACox 1e-4 |
|---|---|---|---|---|---|
| seed 11, all (MAC ≥ 5) | 187,588 | 0.93 (174/187.6) | 1.55 (29/18.8) [1.04–2.22] | 14.7 | 1.39 |
| seed 12, all (MAC ≥ 5) | 187,625 | 0.94 (177/187.6) | 0.96 (18/18.8) [0.57–1.52] | 15.4 | 0.80 |
| both, all (MAC ≥ 5) | 375,213 | 0.94 [0.84–1.04] | 1.25 (47/37.5) [0.92–1.67] | 15.0 | 1.09 |
| both, within the floor (MAC ≥ 20; here ≥ 1.9 expected carrier events) | 261,725 | 0.91 [0.80–1.03] | 0.88 (23/26.2) [0.56–1.32] | 9.6 | 1.03 |

The pooled excess is within chance, the two cohorts differ from each other by as much as the first run differed
from 1, and within the validity floor the test is calibrated (0.88). The first run's 2.5 is read as chance plus
variants below the floor (MAC 5–19). Resolved: no restriction beyond the floor.

**7.6 The joint test** (two or more dose terms). O/E at 1e-3 / 1e-4 / 1e-5 of the score test, of the reported
`P_JOINT` (score, replaced below 1e-4 by the refit) and of ACAT; then, at 1e-4, what the reported column would
be if the refit always started with ML or always used Firth:

| trait | n | events | base MAF | variants | score 1e-3 / 1e-4 / 1e-5 | reported (refit < 1e-4) | ACAT | 1e-4: ML-first / Firth-always | refits |
|---|---|---|---|---|---|---|---|---|---|
| binary | 1000 | 61 | 0.01 | 36461 | 7.93 / 27.43 / 120.68 | 6.06 / 0.55 / 0.00 | 1.07 / 1.10 / 2.74 | 0.55 / 0.55 | 100 (100 Firth) |
| binary | 1000 | 185 | 0.01 | 36210 | 2.57 / 3.87 / 8.29 | 2.49 / 0.28 / 2.76 | 0.91 / 0.83 / 0.00 | 0.55 / 0.28 | 14 (14 Firth) |
| survival | 1000 | 100 | 0.01 | 36636 | 11.16 / 50.50 / 242.93 | 7.42 / 1.09 / 2.73 | 1.34 / 0.55 / 0.00 | 0.27 / 1.09 | 185 (185 Firth) |
| survival | 1000 | 100 | 0.05 | 39996 | 7.18 / 26.25 / 97.51 | 5.38 / 0.00 / 0.00 | 1.03 / 1.00 / 0.00 | 0.00 / 0.00 | 105 (104 Firth) |
| survival | 1000 | 300 | 0.01 | 36592 | 6.86 / 21.59 / 112.05 | 5.57 / 1.91 / 0.00 | 0.55 / 0.55 / 0.00 | 0.55 / 1.91 | 79 (79 Firth) |
| survival | 2000 | 160 | 0.01 | 28796 | 10.45 / 47.23 / 222.25 | 6.84 / 1.74 / 0.00 | 1.08 / 1.74 / 0.00 | 0.69 / 1.74 | 136 (136 Firth) |

The refit's own calibration on random (unscreened) variants, O/E at 1e-2 and 5e-2:

| trait | n | events | base MAF | variants | 1e-2: score / ML / Firth | 5e-2: score / ML / Firth |
|---|---|---|---|---|---|---|
| binary | 1000 | 61 | 0.01 | 1000 | 2.90 / 0.60 / 0.80 | 1.26 / 0.58 / 0.78 |
| binary | 1000 | 185 | 0.01 | 800 | 0.88 / 0.38 / 0.38 | 0.95 / 0.85 / 0.75 |
| survival | 1000 | 100 | 0.01 | 1000 | 2.90 / 0.20 / 0.70 | 1.54 / 0.62 / 0.96 |
| survival | 1000 | 100 | 0.05 | 400 | 4.25 / 2.75 / 3.25 | 1.50 / 1.00 / 1.30 |
| survival | 1000 | 300 | 0.01 | 800 | 1.88 / 0.88 / 1.12 | 1.27 / 0.72 / 1.10 |
| survival | 2000 | 160 | 0.01 | 300 | 4.33 / 0.67 / 1.67 | 1.73 / 0.67 / 1.33 |

Reading: the k-df score test is 4–50× anti-conservative at 1e-4. The refit (almost always Firth here: these
variants have < 10 events among carriers on some background) brings the reported `P_JOINT` to 0–1.9× at 1e-4;
the ML likelihood-ratio test would be conservative (0–0.7), the Firth one runs up to ≈ 2× with few events, and
on unscreened variants both range from 0.2 to 3 at 1e-2 (300–1000 variants per row, so ±0.3–0.6). The Cauchy
combination of the SPA-corrected 1-df p-values was the best-calibrated joint p in every scenario (0.55–1.74 at
1e-4). It is reported only as `P_JOINT_ACAT` (the agreed rule: a cross-check, used by nothing); whether it should
become the reported joint test is a decision for you (section 8).

**7.7 Power** (n = 1000, 300 replicates per row, power at α = 1e-4, Monte-Carlo SE ≈ 1.5–2.7 points): for common
variants the SPA and normal p agree (MAF 0.3: correlation of −log₁₀ p 0.997, median ratio 0.98–0.99, power
within error). At MAF 10 % the SPA p-values are about 5 % smaller on the −log₁₀ scale (median ratio 0.94–0.96;
under an alternative the residual-based variance absorbs part of the effect), power 0.10 vs 0.12 and 0.04 vs
0.07. At MAF 2 % most of the normal test's extra "power" is its anti-conservative tail (7.1). SPACox and the
retrospective test lose the same amount.

| maf | er | log_hr | power_normal | power_retro | power_emp | median_ratio_retro | median_ratio_emp | cor_retro | cor_emp |
|---|---|---|---|---|---|---|---|---|---|
| 0.3 | 0.1 | 0.35 | 0.0933 | 0.0967 | 0.09 | 0.988 | 0.984 | 0.997 | 0.998 |
| 0.1 | 0.1 | 0.5 | 0.12 | 0.1 | 0.09 | 0.956 | 0.954 | 0.993 | 0.994 |
| 0.02 | 0.1 | 1 | 0.313 | 0.157 | 0.157 | 0.828 | 0.827 | 0.97 | 0.97 |
| 0.3 | 0.3 | 0.2 | 0.0667 | 0.06 | 0.05 | 0.979 | 0.983 | 0.997 | 0.998 |
| 0.1 | 0.3 | 0.3 | 0.0733 | 0.0367 | 0.0333 | 0.941 | 0.943 | 0.995 | 0.996 |
| 0.02 | 0.3 | 0.6 | 0.117 | 0.06 | 0.0567 | 0.858 | 0.863 | 0.981 | 0.981 |

## 8. For the owner

1. **SPA method for survival.** You asked for SPACox's empirical CGF. The literature (PMID 41102819) and 7.2 show
   it is miscalibrated in both directions when the hazard depends on ancestry, as it does here (PMID 21297632);
   the default is the retrospective form, conditional on the background allele counts (our extension of
   SPAmix_local). SPACox stays selectable (`SPA_METHOD=empirical`). Confirm the default.
2. **The joint test.** The refit brings `P_JOINT` from 4–50× to 0–1.9× at 1e-4; ACAT of the corrected 1-df p's was
   better calibrated in every scenario (7.6). Under the agreed rule it is a cross-check only. Options: keep the
   refit (as now), report ACAT as `P_JOINT` (one method, no refit), or require both before calling a joint hit.
3. **The floor and the gate.** `VALID_MAC_MIN = 20` / `VALID_EVENTS_MIN = 1` flag; `MAC_MIN` (what is tested)
   is 10. The simulations support the contract's 20 for survival (MAC 10–19 holds to 1e-4 but not to 1e-5).
4. **Open residual — resolved 1 Dec 2026** (7.5): rerun ten times larger on two new cohorts, the total-dose test
   is 1.25× at 1e-4 overall (95 % CI 0.92–1.67) and 0.88× within the validity floor; the first run's 2.5× was
   chance plus variants below the floor. No extra restriction.
5. **Effect sizes for meta-analysis — built 1 Dec 2026** (decision SP-4). SPA changes p, not `BETA`/`SE`, so a
   meta-analysis weighted by the model SE (`1 / SE²`) ignores the correction. Every 1-df test now also carries the
   p-consistent SE, `SE_P_TOTAL` / `SE_P_<anc>` = |BETA| / Φ⁻¹(1 − p/2) (computed as |BETA| / `qnorm(p/2, lower.tail
   = FALSE)`, so a small p keeps its precision): the SE for which 2Φ(−|BETA / SE_P|) is the reported p. The pooled file
   (`bin/meta_analyze_strata.R`) and the MR-MEGA inputs (`bin/sumstats_to_mrmega.py`, also the K = 2 fixed-effect table)
   weight each stratum by it, and say so (`## se_source=`); a stratum whose corrected p is larger than its normal p then
   weighs less. The model SE stays in `SE_TOTAL` / `SE_<anc>`. Where no p-consistent SE exists, the model SE is kept:
   BETA = 0 (0 / z), p = 1 (the corrected statistic exactly 0: the SE would be infinite and the stratum would drop out
   of the pooled estimate instead of counting as a null effect) and p = 0 (below double precision, |z| > 37: an
   infinite weight); the adapter counts those rows (`n_se_p_model`). A table written before 1 Dec 2026 has no `SE_P_*`:
   the pooled file then weights every stratum by its model SE, and its header and log say so. The other option, a MAC
   floor on what is meta-analysed, was not taken; the validity floor acts on the lead lists instead (section 6).
6. **Relatives — built 1 Dec 2026** (decision GW-11 of 30 Nov; decisions RL-1, RL-2, the tie-break and the auto switch
   of 1 Dec 2026). A standard Cox model assumes the people are independent; with few relatives, leaving one of each
   related pair out costs little power and makes this saddlepoint (whose retrospective CGF assumes unrelated genotypes)
   and the joint-test refit valid. Step 1a (`bin/unrelated_set.R`) chooses, before any fit and without reading any
   phenotype, an unrelated set **within each analysis** (each ancestry stratum of a launch, within its `SAMPLE_SUBSET`
   and without the heterozygosity outliers it leaves out; and POOLED, everyone), so nobody is dropped for a relative
   who is not in that analysis: of each pair with PC-Relate kinship above `SURVIVAL_KIN_THRESH` = 0.0884 (2nd degree or
   closer; 0.0442 would also drop 3rd-degree pairs), repeatedly the person with the most relatives still in the set
   goes; ties: the lower call rate, then a **seeded random pick** (`SURVIVAL_TIE_SEED`, default 20261201: one uniform
   draw per sample, the lowest draw goes; not the ID, which is formatted differently across the studies and may follow
   enrolment, hence follow-up). With `SURVIVAL_RELATEDNESS=auto` (this study) each analysis's **primary model** follows
   from the share its set removes: at most `SURVIVAL_REMOVED_WARN_SHARE` (5 %), Cox (coxph) on the set, without the
   GRM (`## relatedness=unrelated ...`; `P_JOINT_METHOD` shows the refit); above it, the **Cox frailty model** (coxme)
   on everyone with the GRM. That route has **no joint-test refit**, and **its saddlepoint ignores the relatedness**: the
   frailty-model residuals are used, the CGF treats the people as independent, and GATE's variance ratio (it needs the
   attenuation term of its supplement) is not applied; SPAGRM (PMID 39915470), the published route if many relatives
   must stay, is an option since 2 Dec 2026 (`SURVIVAL_RELATEDNESS=spagrm`; section 10, with null simulations in
   families that also cover this frailty route). Every table, the log and the run record say which model ran and why (the
   share). The model auto did not choose is the sensitivity analysis (`ARM=survival_frailty`, `ARM=survival_unrelated`);
   `SURVIVAL_RELATEDNESS=unrelated` / `frailty` choose one model for every analysis (`docs/WORKFLOW.md`, section 3).
   The binary traits follow the same rule, with the same sets, since 2 Dec 2026 (`BINARY_RELATEDNESS`, section 11).
7. **Not corrected:** `P_HET` (χ², normal theory); quantitative traits (normal approximation, by design).
   Efficient resampling (PMID 26363037) of the final top hits would be an independent check.

## 9. The study term of the survival models (decided 1 Dec 2026)

The children come from four treatment studies (`study_group`), whose event rates and ancestry mixes differ, so EFS and
OS carry a study term (`COX_STUDY_TERM`; the plain-language account, with the merge rule and where the study-cohort
arm now fits, is `docs/WORKFLOW.md`, section 3, "The study term"). In short:

* **(a) A separate GWAS per study** and a meta-analysis: not done (each study × ancestry stratum a smaller GWAS of its
  own; the per study × ancestry MR-MEGA units are a separate, unbuilt item).
* **(b) Stratified Cox, the main model** (`strata`): `Surv ~ SNP + covariates + strata(study group)`. One SNP log hazard
  ratio, each study group its own baseline hazard of any shape.
* **(c) Study as a factor covariate, the sensitivity analysis** (`covariate`): `Surv ~ SNP + covariates + study group`,
  reference the largest group. One baseline, shifted by a constant factor per study: it assumes the hazard ratio between
  two studies is the same at every follow-up time.

**Where it enters each test.** Every test here is a score test against one null model per stratum × trait (section 1),
so the study term goes into that null, never per SNP:

| piece | (b) strata | (c) covariate |
|---|---|---|
| null model | `coxph(Surv ~ covariates + strata(group))` (coxme with the frailty arm) | `coxph(Surv ~ covariates + group indicators)` |
| score `U`, information `V` (`cox_ops`) | martingale residuals and Breslow risk sets within each study group; the information summed over groups, projected on the covariates | one risk set; the information projected on the covariates and the group indicators |
| retrospective SPA (default) | the residuals as they are (fixed; section 5: "Cox strata need nothing extra") | the same |
| empirical SPA | one empirical residual CGF per study group, the group indicators in the genotype's projection | one CGF; the indicators in the projection through the covariates |
| joint-test refit (top hits) | `coxph(... + strata(group))`, or the Firth fit with the same strata | the indicators among the refit's covariates |
| validity flags | unchanged (MAC, expected events among carriers) | unchanged |

`tests/test_tractor_model.R` checks, on a synthetic three-study cohort with non-proportional baselines, that the score
statistic of the strata form equals `coxph(Surv ~ age + SNP + strata(study))`'s and the covariate form's equals
`coxph(Surv ~ age + factor(study) + SNP)`'s (to 1e-6), that the refit's likelihood ratio equals coxph's with `strata()`,
and the same after a merge; the chassis suite checks that the adapter's strata form is identical to `--cox_strata` on the
study column and its covariate form to `--factor_covariates study_group:@largest`. Writing these tests showed that the
ML refit had entered any Cox strata as factor covariates (`survival::strata(s)` inside the formula, which coxph does not
recognise as strata); fixed (the Firth fit was right). `COX_STRATA` is empty in this study, so no reported result
changed.

**The sensitivity form** is a second null on the same children and the same (merged) study groups; the lead SNPs
(`P_TOTAL` or `P_JOINT` below `LEAD_SNP_P` in the main model, or every `VARIANT_INCLUDE` variant) are tested against it
with the same machinery (saddlepoint, refit), and `study_term_sensitivity.tsv` sets the two side by side. Its p-values
follow the same one-method rule (section 2); they are a comparison, not a second test of the same hypothesis to be
combined with the main one.

**Small study groups.** A study group with fewer than `MIN_EVENTS_PER_STUDY` (10) events in an analysis is merged with a
neighbouring study period (the one its enrolment overlaps most as a share of the two periods' combined span,
`STUDY_MERGE_OVERLAP=share`, 2 Dec 2026; else the nearest; ties: shorter period goes first, closer midpoint, fewer
events), repeatedly, from the enrolment periods in `STUDY_PERIODS` (`config/study_periods.tsv`); without them (or without a
row for a group) the analysis stops rather than merge by another rule. Why: under (c) a group with no event has an
infinite coefficient (monotone likelihood: coxph warns, `adapter_null_converged` records it) and a group with a handful
of events an unstable one; under (b) such a group adds a risk set with almost no information. Merging by time keeps
together the groups whose baseline hazards are most alike.

**To confirm.** (1) `MIN_EVENTS_PER_STUDY = 10` counts events per study group in each analysis; the rule says nothing
about the cells of `COX_STRATA` × study (empty in this study). (2) The last tie-break of the merge rule, the name in byte
order, is ours: the decision's ties end at "the group with fewer events". (3) The covariate form's reference is the
largest group (as `study_group:@largest`, 18 Nov 2026). (4) Whether the side-by-side table needs a "holds" rule like the
study-cohort table's.

## 10. SPAGRM: relatives kept in the survival analysis (2 Dec 2026)

**What it is, in plain words.** Every survival test here asks how surprising a SNP's association with the Cox model's
residuals is (the residuals say who had more or fewer events than expected). The pipeline's default answer
(sections 3-5) treats the genotypes as random and the people as unrelated. Two sibs, or a parent and child, carry
copies of the same DNA, so their genotypes are not independent; if their outcomes are alike too (a shared
predisposition, a shared environment), a test that treats them as strangers is anti-conservative. SPAGRM (Xu et al.,
*Nature Communications* 2025, "SPAGRM: effectively controlling for sample relatedness in large-scale genome-wide
association studies of longitudinal traits", PMID 39915470) keeps the relatives and draws their genotypes **together**:
from the GRM it knows who is related and how closely, and from the pairs' identity-by-descent probabilities how often
they share one or two copies of a stretch of DNA. Its saddlepoint is then taken on that joint distribution.

### 10.1 What the pipeline runs

`SURVIVAL_RELATEDNESS=spagrm`, `ARM=survival_spagrm`; `bin/spagrm.R`, the adapter:

| piece | what | where it comes from |
|---|---|---|
| null model | coxph on **every** analysed sample, the analysis's covariates and study term (strata or indicators, section 9), no frailty; its martingale residuals R | the adapter (`fit_cox_null`), as every other survival null |
| sparse GRM Φ | each analysed sample's GRM diagonal (1 + F) and every pair with GRM value (2 × kinship) above 0.05 (`--spagrm_grm_cutoff`, GRAB's `getSparseGRM` default: kinship 0.025, about 4th degree); pairs at or below it, negative estimates among them, are treated as unrelated | the bundle's GRM (`cohort.pcrelate.grm.rds`, PC-Relate) |
| pairwise IBD (pa, pb, pc) = P(IBD 2, 1, 0) of each related pair | GRAB's `getPairwiseIBD`: P(IBD 0) by moments from the pair's opposite-homozygote rate (its estimator), the other two from it and the pair's GRM value; up to 50,000 evenly spaced autosomal markers with MAF > 0.01 among the analysed samples | the bundle's hard calls (`genotypes/cohort.hardcall.maf01`), through a thinned `.bed` the adapter writes for the related samples; or a table (`--spagrm_ibd`) |
| the null object | GRAB's `SPAGRM.NullModel`: families = connected components of Φ's related pairs (split at the weakest links above 5 members); residual outliers by Tukey's fences (1.5 IQR); `ControlOutlier = FALSE` (no 5 % cap: with 10-30 % events nearly every event is beyond the upper fence, and a cap would send most of them back to the normal approximation); other settings GRAB's defaults | GRAB 0.2.5 |
| each variant's test | GRAB's `GRAB.Marker` on the **total dose** (the sum of the ancestry doses: hard calls, 0 / 1 / 2), written per chunk to a temporary PLINK `.bed`; `P_TOTAL` = its p; `SPA_CUTOFF` its cutoff (2); `SPA_METHOD=none`: its normal approximation throughout | GRAB 0.2.5 |

The statistic is S = Σᵢ Gᵢ Rᵢ, centred at 2p̂ Σᵢ Rᵢ, with variance 2p̂(1 − p̂) R′ΦR: the relatives enter through the
off-diagonal of Φ (`tests/test_tractor_model.R` recomputes GRAB's z from this formula to 1e-14). For the saddlepoint
the cumulant generating function is the sum of independent parts: unrelated samples whose residual is an outlier
(Binomial(2, p̂) each); pairs with an outlier, whose two genotypes are drawn jointly (each of the pair's two allele
"slots" shared with probability ρ₁, ρ₂, ρ₁ρ₂ = pa, (ρ₁ + ρ₂)/2 = pa + pb/2); families of three or more with an outlier,
whose joint genotype distribution is approximated by a Chow-Liu tree of the pairwise distributions (built per MAF grid
point); and everything else, normal with the remaining mean and variance. All of that is GRAB's code, called, not
copied; the plumbing (sparse GRM, thinned `.bed`, per-chunk `.bed`, alignment by sample ID) is ours, and
`tests/test_tractor_model.R` checks it: through our `.bed` writer `spagrm_test` gives `GRAB.Marker`'s p and z on GRAB's
own example (1000 samples, 50 families, 1100 markers) exactly, and `getPairwiseIBD` on gene-dropped families recovers
the sibs' (0.25, 0.5, 0.25) and the parent-child pairs' (0, 1, 0). GRAB installs in the pipeline's env (conda-forge
`r-grab=0.2.5`, an `r-base` 4.5 build of 3 Jul 2026, GPL (>= 2); `envs/gwas-r.yml`, after two pins the env needed
anyway: 10.4).

`BETA_TOTAL` / `SE_TOTAL` stay the Cox model's one-step estimate and its information-based SE, which treat the relatives
as independent (the SE is too small for them); `P_TOTAL_NORMAL` is that SE's normal p, a diagnostic of what ignoring the
relatives gives. `SE_P_TOTAL`, the SE that agrees with SPAGRM's p (decision SP-4), is what the meta-analyses weight by,
so a stratum's weight follows the corrected p. The validity floor (`TESTABLE_*`) is unchanged; it was derived for the
unrelated-sample saddlepoint (section 7.4), not re-derived for SPAGRM.

### 10.2 What it does not cover, and when to choose it

* **The Tractor terms.** SPAGRM tests one genotype per variant. The ancestry-specific doses (`P_<anc>`), the joint test
  and `P_HET` have no published SPAGRM form (none in the SPAGRM paper, GRAB, or the SPAmix papers, which handle local
  ancestry without relatives), so under `spagrm` they are **not tested**: `NA`, said in `## tractor_terms=` and in a
  `## P_JOINT=not tested` line from which every reader takes `P_TOTAL` (`docs/SUMSTATS_SCHEMA.md`). Nothing was
  invented in their place. `MAC_<anc>` / `EAF_<anc>` are kept.
* **Admixture.** SPAGRM draws every genotype from one allele frequency p̂ (the analysed samples'). In an admixed stratum
  the frequency varies with each person's ancestry; the covariates (PCs) keep the residuals orthogonal to it, but the
  variance and the tails still assume one frequency. SPAmix (and our retrospective default, section 5) model the
  individual frequency but not relatives; no published method does both. The IBD estimator also uses one frequency
  (the analysed samples'), which biases P(IBD 0) for pairs of unusual ancestry; it is bounded by the pair's GRM value
  (GRAB clamps it) and affects the tails only, not the variance.
* **The Nextflow route** mirrors the setting (`survival_relatedness = 'spagrm'`; TRACTOR_GENESIS gets each Tractor
  group's PLINK set for the IBD), as the SLURM route.
* **Rare variants.** With p̂ plugged in, the binomial model treats the variant's allele count as random, as our first,
  unconditional retrospective form did (section 7.2): valid but **conservative** for low-frequency variants (10.3).
* **Binary and quantitative traits** are unaffected (SPAGRM here is survival only; binary traits: section 11).

**When to choose it.** Many relatives in an analysis (where `auto` would fit the frailty model), and you want the
relatives kept in an ordinary Cox model (no coxme fit, no frailty variance to estimate) with a test whose relatedness
correction is exact and published; or as a sensitivity analysis beside `auto` (`ARM=survival_spagrm`). Not when the
ancestry-specific (Tractor) terms are the question: it does not test them.

### 10.3 Null simulations in families (`tests/sim/sim_spagrm.R`)

n = 1000, 55 % in families: 100 full-sib pairs, 100 parent-child pairs, 50 parent-parent-child trios (families of three:
the Chow-Liu tree), 450 unrelated; genotypes by gene dropping, independent of the outcome; hazard 0.1·exp(0.5 x1 +
0.5 x2 + b) with a polygenic family effect b ~ N(0, s² GRM), 20 % events; 10 outcome replicates × 20,000 variants per
scenario (200,000 tests; 20 expected at 1e-4). Every p from the pipeline's code (or GRAB): `cox_all_normal` coxph on
everyone, relatives treated as independent, normal p; `cox_all_spa` the same with the default retrospective
saddlepoint; `unrelated` coxph on `bin/unrelated_set.R`'s set (each trio's child, one of each pair) with it;
`frailty_normal` / `frailty` coxme on the GRM, everyone, score test (normal / retrospective saddlepoint, as the adapter);
`spagrm` GRAB with the pedigree's GRM and IBD (or, `estimated`, the IBD from 20,000 simulated genome-wide markers, as the
adapter estimates it). O/E (observed / expected count) at α = 0.05 / 0.01 / 1e-3 / 1e-4:

| s² | MAF | coxph, everyone, normal | coxph, everyone, SPA | unrelated set | frailty, normal | frailty | **spagrm** |
|---|---|---|---|---|---|---|---|
| 1 | 0.2 | 1.08 / 1.12 / 1.29 / 1.35 | 1.07 / 1.09 / 1.18 / 0.95 | 1.01 / 1.01 / 0.97 / 1.10 | 0.77 / 0.65 / 0.60 / 0.50 | 1.02 / 1.00 / 1.05 / 0.80 | **1.00 / 0.99 / 1.01 / 0.80** |
| 2 | 0.2 | 1.11 / 1.15 / 1.44 / 1.95 | 1.09 / 1.10 / 1.26 / 1.35 | 1.00 / 1.03 / 1.10 / 0.85 | 0.70 / 0.56 / 0.49 / 0.35 | 1.02 / 1.00 / 1.07 / 1.00 | **1.01 / 0.98 / 1.01 / 0.90** |
| 1 | 0.05 | 1.07 / 1.19 / 1.63 / 2.45 | 1.04 / 1.08 / 0.99 / 0.80 | 0.99 / 1.01 / 0.78 / 0.55 | 0.78 / 0.73 / 0.81 / 0.95 | 0.99 / 1.01 / 0.87 / 0.75 | **0.99 / 0.98 / 0.72 / 0.45** |
| 1 | 0.05, IBD estimated | 1.07 / 1.21 / 1.69 / 3.65 | 1.04 / 1.10 / 1.22 / 1.25 | 1.00 / 1.02 / 1.01 / 1.15 | 0.83 / 0.81 / 0.99 / 1.60 | 1.00 / 1.03 / 1.08 / 1.00 | **1.00 / 0.98 / 0.94 / 0.70** |
| 2 | 0.05 | 1.10 / 1.28 / 1.89 / 3.05 | 1.07 / 1.16 / 1.24 / 1.05 | 0.99 / 0.99 / 1.06 / 0.95 | 0.70 / 0.59 / 0.59 / 0.40 | 1.00 / 1.04 / 1.05 / 0.80 | **0.99 / 0.98 / 0.84 / 0.55** |
| 1 | 0.01 | 1.06 / 1.59 / 4.37 / 14.30 | 0.99 / 1.07 / 1.24 / 1.15 | 0.93 / 0.99 / 1.04 / 1.10 | 0.81 / 1.09 / 2.55 / 7.50 | 0.95 / 1.01 / 1.15 / 1.05 | **0.95 / 0.83 / 0.68 / 0.45** |

Reading (the Monte-Carlo SD of an O/E is about 1/√expected: ±0.01 at 0.05, ±0.07 at 1e-3, ±0.22 at 1e-4, and more,
since the variants of one replicate share its outcome):

* **Ignoring the relatives inflates**, and more with a stronger family effect: coxph on everyone, normal p, 1.29-1.44 at
  1e-3 for common variants. The unrelated-sample saddlepoint does not fix it (1.18-1.26 at 1e-3, MAF 0.2): it corrects
  skewness, not dependence.
* **SPAGRM controls it**: 0.98-1.01 at 0.05-1e-3 for common variants, at every s². For low-frequency variants it is
  **conservative** at small α (0.68-0.94 at 1e-3, 0.45-0.70 at 1e-4, MAF ≤ 0.05), as expected of a binomial model with
  the frequency plugged in (section 7.2): valid, some power lost there. The estimated IBD gives the same calibration as
  the true one.
* **The two existing routes hold too** in these families: the unrelated set (0.97-1.10 at 1e-3) and, notably, the frailty
  model with the default saddlepoint (1.05-1.15 at 1e-3, 0.75-1.05 at 1e-4), although its CGF ignores the relatedness:
  the frailty absorbs the family effect, so its residuals are nearly independent between relatives. Without the
  saddlepoint the frailty route is conservative for common variants (0.49-0.81 at 1e-3) and anti-conservative for rare
  ones (2.55 at 1e-3, MAF 0.01).

So SPAGRM is a valid way to keep relatives in an ordinary Cox model; in these simulations it is not better calibrated
than the frailty route, and it is more conservative for rare variants. Rerun:
`Rscript tests/sim/sim_spagrm.R <s2> 0.2 <maf> 10 20000 <out.rds> <seed> [true | estimated]`, then
`Rscript tests/sim/sim_spagrm.R --summary <dir>` (about 10 min per scenario; needs coxme and GRAB).

### 10.4 The environment

`envs/gwas-r.yml` gained `r-grab=0.2.5`. A full solve (micromamba 2.10.0, conda-forge + bioconda) showed that the env as
pinned on 9 Nov **did not solve**, for two reasons that have nothing to do with GRAB: bcftools 1.25 has only builds
against gsl 2.6 while r-base 4.5 needs gsl 2.7 (bcftools 1.24 is built against gsl 2.7), and `r-matrix=1.7_6` cannot sit
beside lme4, which every R 4.5 build pins to Matrix 1.7_4 or 1.7_5 and which `bioconductor-seqvartools` pulls in
(logistf → mice → mitml → jomo → lme4), as does GRAB. With `bcftools=1.24` and `r-matrix=1.7_5` the env solves (309
packages) and was created; GRAB 0.2.5, coxme 2.2.22, survival 3.8.12, GENESIS 2.40.0, Matrix 1.7.5 and lme4 2.0.6 load
under R 4.5.3. `bin/check_envs.sh` fails without GRAB.

### 10.5 For the owner

1. **GRAB as a dependency.** Section 4 recorded your 30 Nov decision "no package call" for GRAB. SPAGRM is called from
   GRAB 0.2.5 here (the alternative, re-implementing its families' joint genotype distributions and Chow-Liu trees,
   would copy a large published code base without its authors' tests). Confirm, or say to re-implement.
2. **The sparse GRM cutoff** is GRAB's default, GRM > 0.05 (kinship 0.025, about 4th degree; the unrelated sets use
   0.0884, 2nd degree). Pairs below it are treated as unrelated. A setting is easy if you want one.
3. **The pairwise IBD** comes from the bundle's hard calls, by GRAB's estimator with the analysed samples' allele
   frequencies (10.2, "Admixture"). PC-Relate's own k0 / k2 (ancestry-adjusted) would be better and could be
   shipped in the bundle (a contract change); the adapter already reads such a table (`--spagrm_ibd`).
4. **The Tractor terms are NA under spagrm** (no published method). If ancestry-specific tests with relatives matter,
   the frailty route (which tests them, with the caveats of section 8 item 6) or the unrelated set remain.
5. **Rare variants are conservative under SPAGRM** (10.3). A conditional form (given the allele count, as our default,
   section 5 (d)) is not published for families.

## 11. The binary traits follow the survival rule (`BINARY_RELATEDNESS`, 2 Dec 2026)

**What changed, in plain words.** Until 2 Dec 2026 every binary trait (MRD here) was fitted with the GENESIS logistic
mixed model with the GRM, on every sample. The GRM puts the relatives' resemblance into the null model, but two of the
corrections of sections 3-5 have no form with it. The joint test (`P_JOINT`, two or more dose terms) cannot be refitted
by likelihood ratio (ML or Firth) with a GRM, so it stayed the k-df score test, which ran 4-27 times the nominal rate at
1e-4 in the null simulations (7.6, the binary rows); and fastSPA treats the people as independent (its variance is the
mixed model's G′PG, SAIGE's rescaling, but its tails are those of independent Bernoulli outcomes). The owner decided on
2 Dec 2026 that the binary traits follow the survival rule (section 8, item 6), so that the MRD and survival analyses
are methodologically parallel.

*Since 11 Dec 2026 (owner decision D1) this study declares no binary trait: binary end-of-induction MRD is not analysed,
and MRD enters only as `mrd_level` (quantitative) and as the EFS/OS covariate. This section and its simulations stand
for the binary model, which is unchanged and runs for any `trait.<name> = binary`; "MRD" below is the binary trait as
it was until then.*

### 11.1 What the pipeline runs

`BINARY_RELATEDNESS` (`config/gwas_settings.txt`; the built-in default and this study's setting: `auto`):

| value | model | `P_TOTAL` | `P_JOINT` |
|---|---|---|---|
| `auto` | per analysis, from step 1a's decision: `unrelated` where at most `SURVIVAL_REMOVED_WARN_SHARE` (5 %) of the analysis's candidates leave its unrelated set, `grm` above it | as the model chosen | as the model chosen |
| `unrelated` (`ARM=binary_unrelated`) | logistic regression (the GENESIS null without the GRM) on the analysis's unrelated set | fastSPA | the score test, refitted below 1e-4 (ML, or Firth with few cases among carriers: section 5) |
| `grm` (`ARM=binary_grm`; the rule before 2 Dec 2026) | the GENESIS logistic mixed model with the GRM, every sample | fastSPA with the mixed model's variance | the k-df score test, **uncorrected**, said in every table, the verdict and the log |

The sets are the survival traits' (step 1a, `bin/unrelated_set.R --binary_mode`): within each analysis, of each pair
with PC-Relate kinship above `SURVIVAL_KIN_THRESH` (0.0884) one sample is removed, before any fit and without the
phenotypes; ties go by call rate, then by the seeded pick (`SURVIVAL_TIE_SEED`). The decision table
(`unrelated.counts.tsv`) carries the binary decision (`binary_primary`, `binary_reason`) beside the survival one. One
threshold, one share and one seed serve both trait types, so the survival and MRD analyses of a stratum leave out the
same relatives. Everything the survival rule has, the binary rule has: the table's `## relatedness=` line (`unrelated`
or `grm` first, then why: `docs/SUMSTATS_SCHEMA.md`); `adapter_relatedness` (PASS once the set is re-checked against the
kinship; INFO naming the GRM route's uncorrected joint test); step 1a's verdict `unrelated_set` in the binary task's
gate (with `auto` or `unrelated`); the run record (`BINARY_RELATEDNESS`, an enum of auto, unrelated and grm, in
`params.tsv`, with `BINARY_ANALYSIS` in words, and the summary's "Relatives in the survival and binary analyses"); the
launcher refusing any other value, and refusing a value other than the settings file's without a `RUN_LABEL` (an arm
gives one); the Nextflow route (`binary_relatedness`; UNRELATED_SET gets `--binary_mode`). GxG and PRS validation of a
binary trait keep its GWAS's children (RL-3). Under `SURVIVAL_RELATEDNESS=spagrm` the binary traits are unaffected:
SPAGRM is for survival traits here, and `BINARY_RELATEDNESS` applies as set.

**Quantitative traits** (MRD level) keep the GENESIS linear mixed model with the GRM. For a near-normal outcome the
linear mixed model is the model of the relatives' resemblance, and its score test, with the GRM in the null, is well
calibrated: the residuals are not skewed (no saddlepoint is needed) and the joint test needs no refit, so there is
nothing for an unrelated set to fix (section 8, item 7).

### 11.2 Two faults of the binary GENESIS route, fixed

GENESIS is not in the test environment, so the binary and quantitative nulls had never run in this repository's tests.
Running them in the gwas-r env showed two faults:

1. GWASTools' `ScanAnnotationDataFrame` refuses a column named `sex` unless it holds M / F, so the study's numeric sex
   covariate (0 / 1, CP-08) stopped **every binary and quantitative null**. In GENESIS's annotation only, the column is
   now named `sex_covariate`; the model is the same.
2. GENESIS 2.40's mixed model returns `fit$fitted.values` = Xβ, on the **logit** scale, not probabilities (checked on a
   toy fit: equal to Xβ to the last digit, range −2.1 to 1.4), so fastSPA's μ was not a probability (`NaN` p-values
   where it fell outside (0, 1)) wherever the GRM's variance component was estimated above zero. μ is now expit of
   `fit$linear.predictor` (Xβ plus the random effects: SAIGE's μ), and the adapter stops if any μ is outside (0, 1).
   Without the GRM (and when GENESIS falls back to a GLM, a variance component of zero) `fitted.values` were already
   probabilities.

### 11.3 Null simulations in families (`tests/sim/sim_binary_relatedness.R`)

The families of 10.3 (n = 1000; 100 full-sib pairs, 100 parent-child pairs, 50 parent-parent-child trios, 450
unrelated), here with local ancestry: every founder haplotype carries a background (A or B, probability 0.5 each) and an
allele drawn with that background's frequency (the MAF on A, twice it on B), passed on whole, so relatives share alleles
and backgrounds. The outcome: logit P(case) = a + 0.5 x1 + 0.5 x2 + b, with a polygenic family effect b ~ N(0, s² GRM),
s² = 2 on the logit scale (about 0.38 of the liability's variance), a tuned to 10 % or 20 % cases; independent of every
genotype, so every test is null. Per scenario 200,000 total-dose tests (`P_TOTAL`, 1 df; 20 expected at 1e-4) and about
20,000 joint tests (`P_JOINT`, the two background doses given local ancestry, 2 df; 2 expected at 1e-4), in 10 outcome
replicates (MAF 0.02: 20 smaller ones). Every p from the pipeline's code (`bin/tractor_model.R`) with the GENESIS nulls
as the adapter fits them: `everyone`, logistic regression on everyone with the relatives treated as independent (normal
p, and fastSPA); `unrelated set`, logistic regression on `bin/unrelated_set.R`'s set (each trio's child and one of each
pair leave: 25 % of the sample, so `auto` would choose the GRM here), fastSPA and the refit; `GRM mixed model`, the
GENESIS logistic mixed model with the GRM on everyone, fastSPA with its variance, the joint test uncorrected. `reported`
is `P_JOINT` as written: the score test, replaced below 1e-4 by the refit where the null has no GRM. O/E (observed /
expected count) at α = 0.05 / 0.01 / 1e-3 / 1e-4:

`P_TOTAL`:

| MAF (A; B twice it) | cases | everyone, normal | everyone, fastSPA | **unrelated set** | **GRM mixed model** |
|---|---|---|---|---|---|
| 0.02 | 10 % | 0.99 / 1.04 / 2.00 / 3.75 | 0.99 / 1.01 / 1.11 / 1.05 | **0.93 / 0.95 / 0.90 / 0.90** | **0.93 / 0.90 / 0.95 / 0.70** |
| 0.05 | 10 % | 1.05 / 1.12 / 1.42 / 1.95 | 1.05 / 1.11 / 1.10 / 1.05 | **0.98 / 0.98 / 0.94 / 0.95** | **0.96 / 0.95 / 0.80 / 0.70** |
| 0.2 | 20 % | 1.08 / 1.12 / 1.07 / 1.25 | 1.08 / 1.12 / 1.07 / 1.25 | **1.00 / 0.99 / 0.98 / 0.65** | **1.01 / 0.99 / 0.86 / 1.00** |

`P_JOINT`:

| MAF | cases | everyone, score | everyone, reported | unrelated set, score | **unrelated set, reported** | **GRM mixed model** (score = reported) |
|---|---|---|---|---|---|---|
| 0.02 | 10 % | 0.99 / 1.55 / 3.80 / 8.01 | 0.99 / 1.55 / 3.75 / 0.50 | 0.93 / 1.49 / 3.25 / 7.51 | **0.93 / 1.49 / 3.10 / 1.00** | **0.90 / 1.40 / 3.05 / 7.51** |
| 0.05 | 10 % | 1.08 / 1.43 / 2.25 / 4.00 | 1.08 / 1.43 / 2.20 / 0.00 | 1.01 / 1.26 / 1.85 / 2.50 | **1.01 / 1.26 / 1.80 / 0.00** | **0.95 / 1.17 / 1.50 / 2.00** |
| 0.2 | 20 % | 1.12 / 1.15 / 1.05 / 0.50 | 1.12 / 1.15 / 1.05 / 0.50 | 0.98 / 0.97 / 0.80 / 1.00 | **0.98 / 0.97 / 0.80 / 1.00** | **1.01 / 1.02 / 0.80 / 0.50** |

Reading (Monte-Carlo SD of an O/E about 1/√expected: for `P_TOTAL` ±0.07 at 1e-3 and ±0.22 at 1e-4; for `P_JOINT` ±0.22
at 1e-3, and at 1e-4 every hit moves it by 0.5):

* **Ignoring the relatives inflates**: logistic regression on everyone, normal p, 1.07-2.00 at 1e-3. fastSPA removes the
  skewness, not the dependence: 1.05-1.12 at 0.05 and 0.01 (MAF ≥ 0.05), 1.07-1.11 at 1e-3; less than in the survival
  analysis (its saddlepoint 1.24-1.26 at 1e-3 at s² = 2, 10.3).
* **Both of `auto`'s models control it for `P_TOTAL`**: the unrelated set 0.90-1.00 from 0.05 to 1e-3; the
  GRM mixed model 0.90-1.01 at 0.05 and 0.01 and slightly conservative beyond (0.80-0.95 at 1e-3), although GENESIS's
  penalised quasi-likelihood put the family variance far below the simulated 2 (median 0.17-0.27 per scenario; zero, and
  a GLM fitted instead, in 3 of the 20 replicates at MAF 0.02).
* **The joint test is where they differ.** For low-frequency variants the 2-df score test is anti-conservative in every
  model (3.05-3.80 at 1e-3 and 7.5-8.0 at 1e-4 at MAF 0.02): the small-sample problem of 7.6, not the relatives. The
  refit, possible only without a GRM, brings the reported `P_JOINT` on the unrelated set to 0-1.0 at 1e-4; the GRM mixed
  model keeps its score test, 2.0-7.5 at 1e-4 for MAF ≤ 0.05. Between 1e-4 and 1e-3, where nothing is refitted, every
  model is inflated alike (1.50-3.75 at 1e-3 for MAF ≤ 0.05), as in 7.6. For common variants (MAF 0.2) every joint test
  holds (0.80-1.15).

So in families like these the unrelated set is calibrated for both tests and the GRM mixed model for `P_TOTAL` only; the
GRM route keeps the 25 % of the sample the set leaves out. Rerun: `Rscript tests/sim/sim_binary_relatedness.R 2 <case
fraction> <maf> 10 20000 2000 <out.rds> <seed>` (seeds 401-403 here; about 25 min and 4 GB per scenario: run fewer
variants per replicate where memory is short, as `20 10000 1000` here at MAF 0.02), then `Rscript
tests/sim/sim_binary_relatedness.R --summary <dir>` (needs GENESIS and GWASTools).

### 11.4 For the owner

1. **The built-in default is `auto`**, as this study's setting, so another study launched without a settings line gets
   the new rule; `grm` (the rule before 2 Dec 2026) stays a value and an arm. Confirm, or keep `grm` built in.
2. **One threshold, share and seed for both trait types** (`SURVIVAL_KIN_THRESH`, `SURVIVAL_REMOVED_WARN_SHARE`,
   `SURVIVAL_TIE_SEED`), so the survival and MRD analyses of a stratum leave out the same people. Separate binary
   settings are easy if you want them to differ.
3. **Where `auto` chooses the GRM, the joint test is not corrected** (2.0-7.5 times the nominal rate at 1e-4 for
   low-frequency variants, 11.3; 4-27 in 7.6). Such a table says so; its `P_JOINT` hits need `P_JOINT_ACAT` (the
   cross-check) or the unrelated-set arm (`ARM=binary_unrelated`) beside them. The 5 % switch trades the joint test's
   calibration for sample size; `BINARY_RELATEDNESS=unrelated` as the primary rule would give up the sample instead.
4. **GENESIS estimates a binary trait's family variance by penalised quasi-likelihood**, far below the simulated one
   (11.3); `P_TOTAL` held regardless in these families. No change proposed.
5. **The two faults of 11.2** mean that no binary or quantitative table with the sex covariate could have been written
   before 2 Dec 2026, and that a binary GRM-route table without it had wrong fastSPA p-values: regenerate rather than
   reuse any.

## 12. Exact effect sizes at the screened variants: the layered rule (10 Dec 2026)

**Why.** Every `BETA` the scan writes is a one-step estimate, `V⁻¹U` from the null model: the first Newton step from 0.
For a linear model that step lands exactly on the least-squares estimate. For a Cox or logistic model it does not:
in the time-to-event simulations of 10 Dec 2026 the one-step per-ancestry `BETA` was 7-36 % too large at true effects,
and its 95 % interval covered the truth only 44-93 % of the time, while a `coxph` refit of the same variants was
unbiased. The same simulations found the k-df score `P_JOINT_SCORE` inflated and `P_JOINT_ACAT` calibrated. So the
scan's estimates are good for finding hits and wrong for reporting them.

**The rule, agreed with the owner (three layers).**

1. **Screen** every variant with the calibrated p-values only: `P_TOTAL` and `P_<anc>` (the saddlepoint hybrid of
   section 2), `P_JOINT_ACAT`, and `P_JOINT` where it is the likelihood-ratio refit of `JOINT_REFIT` (11 Dec 2026:
   that p is as calibrated as the others, and a variant whose evidence is joint, say opposite effects in two
   backgrounds, can reach it while each 1-df p stays above the threshold). The uncorrected `P_JOINT_SCORE` is not
   used, nor `P_JOINT` where it is that score test (above `JOINT_REFIT_P`, or on a route without the refit). A
   standard (total-dose) table screens on `P_TOTAL`. `REFIT_METHOD` names the set for each unscreened row.
2. **Refit** a variant whose smallest screen p is below `REFIT_SCREEN_P` (`--refit_screen_p`, default 1e-4; 0 = off)
   with the real model of the trait: the null's covariates, Cox strata and time origin, plus the local-ancestry terms
   and one dose per testable ancestry (the Tractor fit), and separately the summed dose without local ancestry (the
   total-dose fit, the model of `P_TOTAL`). The same samples as the null; a sporadic missing dose is mean-imputed as
   in the scan.
3. **Report** that fit in new columns beside the scan's (docs/SUMSTATS_SCHEMA.md): `BETA_<anc>_EXACT`,
   `SE_<anc>_EXACT`, `P_<anc>_EXACT` (Wald on an ML fit; on a Firth fit the penalized likelihood-ratio test of that
   dose, below), `BETA_TOTAL_EXACT` / `SE_TOTAL_EXACT` / `P_TOTAL_EXACT` (the same rule),
   `P_JOINT_LRT_EXACT` (likelihood ratio of all dose terms, local ancestry kept in the reduced model; on the lm route
   the F test of the same two models), `P_HET_EXACT`
   (Wald Q of the exact betas' contrasts with their covariance, k − 1 df), and for survival the proportional-hazards
   checks `P_PH_<anc>`, `P_PH_TOTAL`, `P_PH_GLOBAL` (`survival::cox.zph`, Kaplan-Meier time scale). The 95 % interval
   is `BETA_EXACT ± 1.96 SE_EXACT` (exponentiated for a hazard or odds ratio), a Wald interval. `REFIT_METHOD` says,
   for every row, what happened; `REFIT_N_EVENTS_CARRIER` the carrier events that decided Firth.

**Section 2's rule still holds.** The refit replaces nothing: every column the scan wrote keeps its value and meaning
(`tests/test_tractor_model.R` checks the old columns are `identical()` with and without the refit; the chassis suite
checks the same on the toy end to end). `BETA_TOTAL` and `SE_P_TOTAL` stay what the pooled file and MR-MEGA read.
The p-values of record for discovery stay the scan's; the `_EXACT` p-values are reported beside them, for the
refitted variants only. Lists of hits are unchanged.

**The fit, by route** (`exact_spec_for` in the adapter, `exact_result` / `exact_refit` in `bin/tractor_model.R`):

| route | the exact fit | Firth | PH check |
|---|---|---|---|
| survival, no GRM in the null (the unrelated set; `--allow_unrelated_cox`) | `coxph`, Breslow ties as the null, `strata()` as the null | when a tested background has fewer than `FIRTH_EVENTS_MIN` (10) events among its minor-allele carriers, or the ML fit warns, fails, or diverges: a dose or local-ancestry coefficient above 15 in size, or a covariate's above 15 per SD of that covariate (11 Dec 2026, here and in `joint_refit`; before, any coefficient above 15, so a covariate on a raw scale such as an unscaled PC sent the fit to Firth); our Firth code, its SE from the information at the penalized estimate, its p the penalized LR test (below) | `cox.zph` (for a Firth fit, at the Firth estimate) |
| survival, frailty on the GRM (`SURVIVAL_RELATEDNESS=frailty`, or `auto` choosing it) | `coxme` with the null's frailty on the same GRM, Breslow ties, the null's covariates and strata; the frailty variance re-estimated with the variant's terms; the LR test on coxme's integrated log-likelihood. A fit that warns (say, the frailty variance at its boundary) is kept, its warning in `REFIT_METHOD` (`coxme frailty on the GRM (warned: ...)`) and counted in `n_exact_warned` | none exists for coxme (`REFIT_METHOD` names the fit; check carrier events yourself) | not computed: `cox.zph` is not defined for a coxme fit (`P_PH_*` NA, said in `REFIT_METHOD`) |
| survival, `SURVIVAL_RELATEDNESS=spagrm` | none (`off: ...`): the relatives are kept without a frailty, so a `coxph` refit would treat them as independent | | |
| binary, no GRM (the unrelated set) | `glm(binomial)` | as survival, counting cases | no columns |
| binary, the GRM (GENESIS logistic mixed model) | none: no per-variant logistic mixed-model refit here (`screened ...; not refitted: ...`) | | |
| quantitative, no GRM | `lm` (the one-step estimate already equals least squares; refitted for one layout across traits; Wald p from lm's t-test; `P_JOINT_LRT_EXACT` from the F test, `anova()` of the two nested models) | | |
| quantitative, the GRM | the one-step estimate copied (`gls`): for a linear mixed model it IS the GLS estimate given the variance components of the null, and its score test the likelihood-ratio test | | |

**The p on a Firth row** (11 Dec 2026). With few carrier events the Wald p of `BETA / SE` is unreliable, which is
why Firth was used; so on a Firth fit `P_<anc>_EXACT` and `P_TOTAL_EXACT` are the penalized likelihood-ratio test
of that dose: the Firth fit again with that dose held at 0 (the other doses, local ancestry and covariates free),
twice the difference of the two penalized log-likelihoods on 1 df, as logistf and coxphf report it. Both
penalized fits use the full design's information, so the two likelihoods are comparable. `REFIT_METHOD` says
`Firth (...), p by penalized likelihood ratio`. In a 9-carrier example of the unit tests the LR p was 5 times the
Wald p; the direction is not fixed (it can be smaller). `SE_EXACT` stays the information SE at the penalized
estimate, so on a Firth row `BETA / SE` does not reproduce the p, and the Wald interval `BETA ± 1.96 SE` may
disagree with it at the margin. Not built: the profile penalized-likelihood interval that would match the p
(logistf's default); our Newton solver has no starting value or offset to profile with, and it would need two more
columns. A one-dose penalized fit that does not converge leaves that p `NA` and says so in `REFIT_METHOD`.

**Failures are said, never hidden.** A fit that errs or does not converge leaves its columns `NA` and
`REFIT_METHOD` says `... FAILED: <why>`; the run counts (`n_exact_refit`, `n_exact_failed` in `run_counts.tsv`) and
the log count them. A fit kept with a remark (a reduced model that warned, a coxme fit that warned) says it in
`REFIT_METHOD`, in square brackets or `(warned: ...)`, and `n_exact_warned` counts those rows. The text has no quote
character or `#` (they are removed when the column is built), so a pasted R error cannot break a tab reader. A variant below the MAC gate says `not tested (mac)`; an unscreened one `not screened (...)` with
its smallest p.

**Cost.** Only screened variants are refitted: under the null a few in 10,000 at 1e-4, since the screen takes the
smallest of k + 2 p-values (k ancestries' `P_<anc>`, `P_TOTAL`, `P_JOINT_ACAT`; one more with the LR `P_JOINT`),
correlated but not one. On the toy (120 samples, Cox, two ancestries: the Tractor fit, its reduced model, the
total-dose fit, two `cox.zph`) a refit took about 40 ms per variant; on 600 samples about 0.15 s. Three model fits
per screened variant (the Tractor fit, its reduced model for the LR test, the total-dose fit, which needs no reduced
model); a Firth row adds one penalized fit per dose for its LR p. Firth fits are slower (our R code), coxme fits much
slower (seconds or more with a dense GRM of a few thousand samples).

**What it does not fix.** The winner's curse: an estimate reported because it passed a threshold is biased away from
zero, refit or not. A refit p next to a screen p is a second look at the same data, not an independent replication.
`tests/test_tractor_model.R` checks each route against a direct `coxph` / `glm` / `lm` fit (and `coxme` where it is
installed; without it, that the route says so and a stand-in fitter for the plumbing). On 11 Dec 2026 the coxme route
was run against the real coxme 2.2-22 (survival 3.8-12, R 4.5, the versions of the mab env) on a GRM with 50
sibling pairs: the estimates, SEs, the integrated-likelihood LR p and the total-dose fit match direct coxme fits, and
the chassis suite runs `--refit_screen_p 1` on the frailty route end to end where coxme is installed.
