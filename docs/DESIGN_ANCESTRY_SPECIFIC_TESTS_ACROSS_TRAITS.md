# Ancestry-specific association tests with relatives, for all three trait types: one plan

*Design note, 4 Dec 2026; narrowed the same day, at the owner's request, from a comparison of options to one plan.
Nothing in it is implemented. "Today" means the code at `d5ae60b`; `model` = `bin/tractor_model.R`, `adapter` =
`bin/tractor_genesis_adapter.R`, `config` = `config/gwas_settings.txt`, with line numbers as in the commit that adds
this note, and § numbers are sections of `docs/methods/SPA_CORRECTION.md`, where the simulations are. The one-page
summary in plain words comes first (section 0), then the plan in one table (section 1), the reasoning behind its rows
(sections 2-7), the build plan (section 8), today's code with file and line (section 9), what was set aside and why
(section 10), the formulas (Appendix A) and the literature (Appendix B). **The questions for you, eleven decisions,
are the numbered list at the very end.** Every paper cited was checked in PubMed and is listed with its DOI; where
something could not be checked, the note says so.*

> The owner, 4 Dec 2026, on the first version of this note: "okay this seems the best fix for the la informed genesis
> like but then we still need the time to event extension for genesis so spamix seemed to be the best or coxme ....
> because we need spa correction for the time to event it sounds like? and how would we fix skew correction for time
> to event in the tractor mix extension we need to narrow down the best of our ideas for the gwas and make a plan
> analagous and well though out"
>
> Earlier the same day: "our whole point of our extension is to have a GENESIS-like time to event and also extend the
> current GENESIS quantitative and binary options with Tractor-like local ancestry adjusted logic that gives
> ancestry-specific beta and p values, so we need to figure out the best options for building and extending"; "we want
> to make sure things are done analogously across phenotypic traits we are measuring ... and keep as much GENESIS-like
> as possible".

## 0. Summary in plain words

**The plan in two sentences.** All three kinds of outcome (MRD as yes/no, MRD level, and event-free and overall
survival) get the same Tractor-style scan with relatives kept in: fit the outcome's model without the SNP once, then
test each SNP's copies on each ancestral background against what that model left unexplained, with one small-count
correction that is the same for every outcome. Only the model fitted once differs by outcome (GENESIS's mixed model
for MRD and MRD level; for survival the Cox model with a family term, coxme), and at the SNPs that pass, that same
model is refitted with the SNP in it to give the effect sizes to publish.

**Your questions, answered.**

1. **"spamix ... or coxme?"** Both, each in its own job; neither can do the other's.
   - **coxme** is survival's mixed model: the Cox model with a family ("frailty") term built from the kinship matrix,
     the survival counterpart of GENESIS's mixed models. It is fitted once per analysis as the scan's starting model,
     and refitted at each hit with the local-ancestry counts and the copies on each background in it. That refit gives
     the **ancestry-specific hazard ratios with confidence intervals**. It cannot be the scan itself: one coxme fit
     takes seconds to a minute (our estimate), and there are millions of SNPs.
   - **SPAmix's local-ancestry version** is the scan's small-count correction. It is built for p-values (for effect
     sizes its authors refit the top variants), and they state that it handles unrelated people only. We already run
     its construction for survival on unrelated people, and it held in our simulations.
2. **"we need spa correction for the time to event it sounds like?"** Yes. Relapse and death are uncommon after
   childhood ALL (in St. Jude Total XV, one of this study's four treatment studies, about 14 % of children had an
   event within 5 years and 6.5 % died; in Children's Oncology Group trials of the same years about 10 % died), and
   on one ancestral background a low-frequency SNP has few copies, so its test often rests on one or two events among
   the carriers. There the usual normal-curve p-value is badly wrong: among 1,000 children with 10 % events and allele
   frequencies of 0.5-1 %, it gave 16-50 times too many false positives at p < 1e-4 in our simulations, all in the
   "risk" direction. The saddlepoint correction brought them back to the expected rate (section 2).
3. **"how would we fix skew correction for time to event in the tractor mix extension?"** By treating the genotypes,
   not the survival times, as the random part. Given a child's local ancestry at a SNP, the number of copies on each
   background behaves like a coin toss with that background's allele frequency. That gives the exact shape of each
   background's test, skew included, by a formula: SPAmix's construction, which we already run. Relatives share
   copies of the same DNA, so for them we widen that shape by how much their copies on that background are shared,
   computed pair by pair. The same research group has published this adjustment for relatives without local ancestry
   (SPAGxE+), and SPAmix's authors name it as their planned extension to relatives; the per-background form is not
   published, so it is **the one new piece of statistics in the plan**, and it serves all three outcomes.
   The joint p-value ("does the SNP matter on any background?") then combines the corrected per-background p-values
   by the Cauchy combination, as SPAmix does; it was the best-calibrated joint test in our simulations (section 3).
4. **"narrow down ... a plan analogous and well thought out."** Section 1: one table, one primary analysis per outcome
   type, and one sensitivity analysis for each (the unrelated set).

**What exists and what is to build.**
- *Exists and tested:* the Tractor-style scan, one code path for all three outcomes; the per-background saddlepoint
  for survival on unrelated people; the Cauchy combination (reported today as a cross-check only); the standard error
  consistent with the corrected p.
- *To build from published pieces:* the survival mixed model's variance inside the scan (today it treats each
  family's term as known, which pulls survival effect sizes toward zero when relatives are kept); the same saddlepoint
  for MRD and MRD level; the refits at the hits; one rule for relatives.
- *New:* the per-background form of the relatives adjustment (published for one genotype), small and cheap. An exact
  version (SPAGRM's family-by-family method extended to ancestral backgrounds) only if the simulations show the simple
  one failing.

**Order of work.** First simulate admixed families with all three outcomes and measure what we have; then build the
scan changes; then the refits; then the one rule for relatives; the exact relatives correction last, and only if
needed. Each step has a pass/fail check before the next one starts (section 8). Rough size of steps 1-4: two to three
months of one developer's time.

**What we need from you.** Eleven decisions, each with our recommendation: the numbered list at the end.

---

## 1. The plan in one table

Each column is one trait type; each analysis (an ancestry stratum, or POOLED) runs it as written. Rows marked
*exists* run today; *build* is new code from published pieces; *new* is the one unpublished piece.

| | MRD level (quantitative) | MRD (binary) | EFS, OS (time to event) |
|---|---|---|---|
| who is in it (primary) | everyone in the analysis, relatives included | the same | the same |
| null model, fitted once without the SNP | GENESIS linear mixed model, sparse GRM (*exists*, dense GRM today) | GENESIS logistic mixed model, sparse GRM (*exists*) | Cox model with a frailty on the sparse GRM, `coxme` (*exists*) |
| what the scan takes from the null | residuals r and projection P, `genesis_ops` (*exists*) | the same (*exists*) | martingale residuals and the frailty projection, `coxme_ops` (*build*, A.2) |
| model per SNP | covariates + LA_1..LA_{k−1} + Dose_1..Dose_k (Tractor) | the same | the same |
| per-background score test | the conditional score test, one code path (*exists*) | the same | the same |
| small-count (skew) correction | the retrospective saddlepoint given local ancestry (SPAmix_local's construction), conditional on each background's allele count (*exists* for survival; *build*: switch on here) | the same, in place of fastSPA (*build*) | the same (*exists*) |
| relatives in that correction | variance ratio from the related pairs, background by background (*new*, section 3.2, A.4) | the same | the same |
| joint p ("any background?") | Cauchy combination of the corrected per-background p (*exists* as `P_JOINT_ACAT`; *build*: it becomes `P_JOINT`) | the same | the same |
| heterogeneity p | Wald test of the contrasts with the p-consistent covariance (*build*, A.5) | the same | the same |
| genome-wide effect sizes | one-step estimate; SE consistent with its corrected p, `SE_P` (*exists*) | the same | the same, correct with relatives once `coxme_ops` is in |
| refit at the hits (the effect sizes to publish) | GENESIS linear mixed model with the terms (REML; Wald) (*build*) | GENESIS logistic mixed model with the terms (PQL; Wald) (*build*) | `coxme` with the terms and the kinship frailty: ancestry-specific hazard ratios, 95 % CI, likelihood-ratio joint test (*build*) |
| the one sensitivity analysis | the unrelated set, the same scan with `lm` (*build*: no such arm today) | the unrelated set with `glm` (*exists*, `ARM=binary_unrelated`) | the unrelated set with `coxph` (*exists*, `ARM=survival_unrelated`) |
| comparators while building (never reported) | Tractor-Mix (conditional); Tractor on the unrelated set | the same, and fastSPA | SPAGRM (`P_TOTAL`); SPACox; coxme refits at random SNPs |

Only two rows depend on the trait: the null model and the refit. Everything between them is one code path, so an
improvement to the test reaches all three outcomes at once. That is the sense in which the plan is analogous across
traits and GENESIS-like: fit the null once with a relationship-matrix random effect, test every variant by the score
from the null, estimate effects from the score (GENESIS's `Est = Score / Var(Score)`, here per background), and take
relatedness from one kinship matrix. GENESIS has no time-to-event model; the Cox frailty model (coxme), fed through the
same algebra, is its time-to-event counterpart.

## 2. Does time to event need the saddlepoint correction here?

**Yes, for every 1-df survival test (each background, and the total dose), and the joint test inherits it.**

**Why the normal curve fails.** A SNP's survival score adds up, over children, the copies each carries times that
child's martingale residual: a child with an event counts about +1, a child followed without an event a small negative
amount. With few events the residuals are lopsided (a few large positive values, many small negative ones). With few
carriers the score is a sum of a handful of such terms, so its distribution is lopsided too, and its tail is not the
normal curve's (`docs/methods/SPA_CORRECTION.md` §1). The saddlepoint approximation computes that tail from the
distribution itself.

**How many events.** This study's children come from four treatment studies (COG P9900, COG AALL0232/0331, St. Jude
Total XV, REDIAL; config:2-3). Published results from one of them, and from the Children's Oncology Group in the years
of COG P9900 (to be replaced by the study's own counts per analysis, decision 10):

| source | patients | 5-year event-free survival | 5-year overall survival |
|---|---|---|---|
| St. Jude Total XV (Pui et al. 2009), this study's `SJ_TXV` | 498 | 85.6 % (about 14 % with an event) | 93.5 % (6.5 % died) |
| Children's Oncology Group trials, children enrolled 2000-2005 (Hunger et al. 2012) | 21,626 enrolled 1990-2005 in all | not given in the abstract | 90.4 % (about 10 % died) |

So about 10-15 % of the children have an EFS event and 6-10 % die: heavy censoring, the regime of SPACox and of most
of our own simulations (8-10 % events).

**How many copies per background.** The GWAS input holds every variant with a frequency of at least 1 % and 10 copies
in at least one ancestry group (`genotypes/cohort.hardcall.maf01`, `docs/HANDOFF_CONTRACT.md`), so within one analysis,
and on one background, many are rarer than that. The test of one background uses only the copies on that background.
For illustration, a background that makes up 40 % of an analysis's haplotypes at the SNP (please give us the real
shares), with 12 % EFS events and 7 % deaths, rates within the published ranges above:

| children in the analysis | allele frequency on that background | copies on it (MAC) | expected EFS events among carriers | expected deaths among carriers |
|---|---|---|---|---|
| 500 | 0.01 | 4 (not tested) | 0.5 | 0.3 |
| 500 | 0.05 | 20 | 2.4 | 1.4 |
| 1,000 | 0.01 | 8 (not tested) | 1.0 | 0.6 |
| 1,000 | 0.05 | 40 | 4.8 | 2.8 |
| 2,000 | 0.01 | 16 (flagged) | 1.9 | 1.1 |
| 2,000 | 0.05 | 80 | 9.6 | 5.6 |

MAC = 2 × n × 0.40 × frequency; expected events among carriers ≈ MAC × event rate (`carrier_events`, model:437-447).
A background is tested from `MAC_MIN` = 10 copies (config:73-74), so among 1,000 children the lowest frequency tested on
such a background is 10 of 800 haplotypes, about 1.25 %; the test is flagged `TESTABLE = 1` from `VALID_MAC_MIN` = 20
copies and at least one expected event (config:99-105). Most tested per-background SNPs at frequencies of 1-5 %
therefore rest on 1-10 events among their carriers.

**What the normal curve does there** (our simulations with the pipeline's own code; O/E = observed / expected false
positives, 1 is right):

- Cox, unrelated, n = 1,000, 10 % events, MAF 1 %: normal 4.9 / 16.1 / 55.0 at 1e-3 / 1e-4 / 1e-5; saddlepoint 0.93 /
  0.81 / 0.62 (§7.1). At 8 % events and MAF 0.5 %: normal 46.5 at 1e-4, saddlepoint 1.42.
- Per background, three-way admixed, n = 1,000, 10 % events, base MAF 1 %: normal 29.6 (EUR), 33.9 (AMR), 49.7 (AFR)
  at 1e-4; saddlepoint 1.16, 1.42, 0.00 (§7.5).
- In families with the frailty model (20 % events): normal 2.55 at 1e-3 and 7.50 at 1e-4 at MAF 1 %; saddlepoint
  1.15 and 1.05 (§10.3).
- The excess is all in the risk direction (§7.1: every normal p < 1e-4 had z > 0): false risk alleles, the kind of
  finding that would be reported.
- The saddlepoint costs nothing for common variants (MAF 0.3: correlation of −log₁₀ p with the normal test 0.997);
  at MAF 10 % its p-values are about 5 % smaller on the −log₁₀ scale; at MAF 2 % most of the normal test's extra
  "power" is its false-positive tail (§7.7).
- Below the validity floor even the saddlepoint is off (MAC 1-4: 6.2 at 1e-4, §7.4), which is why such tests are
  flagged, not trusted.

SPACox's authors found the same of existing Cox tools ("not accurate when testing low-frequency and rare variants"),
and their saddlepoint controlled type I error "regardless of minor allele frequencies" (Bi et al. 2020).

**The other two outcomes.** MRD (yes/no) has the same problem with cases in place of events; today fastSPA corrects
it. MRD level is a four-level score tested as a linear trend, not a normal outcome, and if its spread differs by
ancestry a test that assumes one spread is miscalibrated per background: in SPAmix's simulations Tractor was inflated
for the background with the larger variance and deflated for the other, while SPAmix_local held (Ma et al. 2025).
Using the same correction for all three outcomes removes both risks and costs little.

## 3. The skew correction for the Tractor-style test

### 3.1 One background, unrelated people: the construction, checked

**The construction.** Given local ancestry, the allele count on background k of child i is
G_ik ~ Binomial(h_ik, q_k), where h_ik is the number of the child's haplotypes on background k at the SNP (0, 1 or 2)
and q_k the background's allele frequency. The score Σ_i (G_ik − h_ik q_k) R_i, with R the null model's residuals
(martingale residuals for survival), then has a closed-form cumulant generating function (CGF),
Σ_i h_ik log(1 − q_k + q_k e^{t R_i}) centred, from which the saddlepoint gives the tail. **This is correct, and it is
SPAmix_local exactly** (Ma et al. 2025, Methods: mean q^(k) Σ R_i h_i^(k), variance Σ R_i² h_i^(k) q^(k)(1 − q^(k)),
CGF Σ_i log M(R_i t) with M(t) = (1 − q + q e^t)^{h_i}, and q̂^(k) = Σ G / Σ h). It needs nothing from the outcome
model except the residuals, so it is the same for quantitative, binary and survival outcomes, and the null model's
variance does not enter the p-value (which is why it stayed valid on today's frailty route, section 9.2).

**Two refinements, both already in the pipeline** (`bin/tractor_model.R`):

1. **Conditional on each background's allele count.** With q̂ estimated from the same genotypes and plugged in, the
   binomial model treats the background's allele count as random, and that version was valid but conservative for
   rare variants (O/E 0.18 at 1e-4 with 30 % events and MAF 0.5 %, §7.2). We condition on the observed count T_k
   instead (Skovgaard's double saddlepoint, `cgf_binom_cond`, model:290-324): a saddlepoint approximation to the
   permutation distribution within each background. It is calibrated (§7.1, §7.5).
2. **The Tractor direction.** SPAmix_local tests each background's dose marginally. Our per-background test is the
   efficient score: background k's dose given the other backgrounds' doses and the local-ancestry terms, the same
   hypothesis as Tractor's per-background Wald test. Its statistic is S = Σ_i r_i g_i with g = Σ_k c_k Dose_k plus a
   local-ancestry part (model:695-701). Since different backgrounds are different haplotypes, given local ancestry
   the doses of different backgrounds are independent, and the CGF is a sum over backgrounds:
   K(t) = Σ_k Σ_i h_ik log(1 − q_k + q_k e^{t c_k r_i}), centred (A.4). SPAmix_local's statistic is the special case
   with c = 1 on one background and 0 on the others.

### 3.2 Relatives

Relatives share stretches of DNA, so their allele counts are correlated. A pair sharing one haplotype identical by
descent (IBD) at the SNP carries the same allele on it, and **a shared haplotype has the same ancestral background in
both people**, so the correlation is background-specific: two relatives share background-k copies only where both
have a background-k haplotype. A test that treats relatives as strangers is anti-conservative when their outcomes are
alike (§10.3: Cox on everyone with the unrelated-sample saddlepoint, 1.18-1.26 at 1e-3, MAF 0.2). Three ways to
handle it:

**(a) Recommended: the variance ratio, background by background** (A.4). Compute the score's variance twice, once
treating everyone as independent (what the saddlepoint uses now) and once with the related pairs' sharing:
Var_rel = Var_ind + 2 Σ_k q_k(1 − q_k) Σ_pairs a_ik a_lk E[z_il^(k)], where z_il^(k) is the number of background-k
haplotypes the pair shares IBD at the SNP. Its expectation comes from the pair's IBD probabilities (GRAB's
`getPairwiseIBD`, which the pipeline already runs for SPAGRM) and the pair's local ancestry at the SNP (sharing is
impossible where they have no background in common). Then evaluate today's saddlepoint at the statistic divided by
√ρ, ρ = Var_rel / Var_ind, both conditional on the background allele counts as in 3.1.
- *It is a published device, made here per background.* SPAGxE+ (Ma et al., *Nat Commun* 2025, from SPAmix's
  research group) keeps relatives in a retrospective saddlepoint exactly so: it evaluates the unrelated-sample
  saddlepoint at the observed statistic times σ̂_UR / σ̂_GRM, where σ̂²_GRM = 2q(1 − q) R′ΦR uses the sparse GRM Φ
  and σ̂²_UR is the same without it; one genotype, no local ancestry. With one background ours is that ratio, and its
  relatives variance is SPAGRM's too (A.4). SPAGRM itself rescales its statistic by a variance ratio for its reduced
  families; SAIGE gives its saddlepoint the mixed model's variance (as the pipeline's binary GRM route does today);
  SAIGE-GENE keeps close relatives in a sparse GRM because rare variants' variances depend on family structure; and
  SPAmix's authors give this as their planned extension to relatives: "incorporating genetic relationship matrix
  (GRM) to adjust for the variance of the score statistics" (Ma et al. 2025, Discussion).
- *Cost:* a sum over related pairs per SNP and background, negligible at our size.
- *Its limit:* it matches the variance, not the extra skew that families add (carriers come in clusters). That
  matters when relatives' residuals are alike, and **the mixed-model null is what makes them nearly unalike**: the
  frailty absorbs the family effect. In our families, today's saddlepoint with no relatives correction at all held on
  the frailty null (0.75-1.05 at 1e-4, §10.3) but not on Cox without the frailty (above). The variance ratio is the
  guard on top; per analysis, ρ₀ = r′Φr / r′r (Φ the sparse GRM, unit diagonal) is reported as a diagnostic of how
  much relatives' residuals still co-vary.
- *What it approximates:* the pair's IBD probabilities are genome-wide, not at the SNP; they are spread evenly over
  the pair's haplotypes on a common background (the exact probabilities given local ancestry differ somewhat);
  local-ancestry counts, not phased haplotype labels, decide that. Phase 1's simulations check all three.

**(b) Only if (a) fails in the simulations: the exact family distribution, background by background** (phase 5).
For a related pair the joint distribution of their background-k counts is a mixture over their IBD states, in closed
form (A.4); larger families would be split as SPAGRM splits them, or take SPAGRM's Chow-Liu tree per background. This
is what SPAGRM does for one genotype; doing it per background is research (derivation, Monte Carlo checks against gene
dropping). Its authors list local ancestry as their own future work.

**(c) Drop relatives:** the unrelated set, kept as the sensitivity analysis (section 6).

### 3.3 The joint test

**Recommended: `P_JOINT` = the Cauchy combination (ACAT) of the corrected per-background p-values** (A.5).
- It inherits both corrections, skew and relatives, from its inputs: one correction serves the joint test too.
- It is valid whatever the correlation between the per-background tests, its defining property (Liu et al. 2019);
  here they share the residuals and the local ancestry.
- It was the best-calibrated joint p-value in every scenario we simulated: 0.55-1.74 at 1e-4, against 4-50 for the
  k-df score test and 0-1.9 after the refit (§7.6).
- It is SPAmix's own joint test (SPAmix_CCT). SPAmix_CCT also adds the total-dose p-value to the combination; we leave
  it out, so that `P_JOINT` tests exactly Tractor's joint hypothesis given local ancestry, and `P_TOTAL` keeps its own
  column.
- Its weakness: when the effect is the same on every background, the Cauchy combination is less powerful than a
  quadratic form; that is the case where `P_TOTAL`, reported beside it, is most powerful.

Beside it, never in its place:
- `P_JOINT_SCORE`, the k-df score test (as now);
- `P_JOINT_QF`, the saddlepoint-adjusted quadratic form (SAIGE-GENE's construction: each background's variance
  recalibrated by inverting its corrected p, the model's correlations kept; A.5). It keeps the score test's power when
  effects are spread over backgrounds, but its calibration rests on the model correlations and has not been
  simulated. Promote it only if phase 1 and 2 show it calibrated and more powerful;
- at the hits, the refit's joint test (`REFIT_P_JOINT`: the likelihood-ratio test for coxme, the Wald test for the
  GENESIS refits).

This answers the question left open in `docs/methods/SPA_CORRECTION.md` section 8, item 2, and changes the agreed rule
(since 30 Nov 2026: the score test as `P_JOINT`, replaced by the refit below `JOINT_REFIT_P` where there is one; the
Cauchy combination a cross-check used by nothing), hence decision 5.

### 3.4 The heterogeneity test

`P_HET` (do the backgrounds' effects differ?) becomes the Wald test of the contrasts of the one-step estimates with the
p-consistent covariance: `SE_P` on the diagonal, the model's correlations off it (A.5), k − 1 degrees of freedom.
Today `P_HET` uses the model variance only, a normal-theory test without the small-count correction (WORKFLOW
section 11). At the hits the refit's heterogeneity Wald test is reported beside it.

### 3.5 What the correction assumes

- Hardy-Weinberg proportions within each background (SPAmix found no inflation from imputed dosages without an HWE
  filter in UK Biobank).
- One allele frequency per background within an analysis. SPAmix's global version estimates each person's frequency
  from PCs instead; within a background the main variation is gone, but structure inside a background (two Indigenous
  source populations, say) would break it. Phase 1 simulates it.
- Local-ancestry calls treated as known, as in Tractor and Tractor-Mix. Phase 1 simulates a small error rate.
- The residuals are held fixed (the test is conditional on the outcome model). Any null model gives a valid test; a
  better null gives more power.

## 4. Who does what

| method | what it is (verified) | its job in this plan | why not more |
|---|---|---|---|
| GENESIS (Gogarten et al. 2019) | linear and logistic mixed models with a relationship matrix; score tests from the fitted null | null model of MRD level and MRD; their refit at the hits (the terms as fixed effects, Wald) | no time-to-event model |
| coxme (fits the random-effects Cox model of Pankratz, de Andrade and Therneau 2005) | Cox model with a random effect of general covariance, here τ × kinship; Laplace-approximated penalized partial likelihood | survival's null model with relatives, once per analysis; the refit at the hits, with the LA counts and the per-background doses as fixed effects and the kinship frailty: **ancestry-specific hazard ratios**, 95 % CI, the likelihood-ratio joint test | one fit per SNP is too slow genome-wide; its Wald interval is unreliable with very few carriers; no Firth form |
| `coxme_ops` (to build; A.2) | the score test of that model with the frailty variance fixed at its estimate: GATE's variance, computed exactly | survival with relatives gets the right one-step estimates, model SEs and per-background direction | none |
| SPAmix_local (Ma et al. 2025) | retrospective per-background p-values from local ancestry, closed-form CGF | its construction, made conditional on each background's allele count, is the scan's skew correction for all three outcomes (`cgf_binom_cond`) | unrelated people only, and "primarily" p-values (its authors say both); GRAB's `SPAmix` uses global PCs, not local ancestry, and "does not account for sample relatedness" (its documentation) |
| SPAGxE+ (Ma et al., *Nat Commun* 2025) | retrospective saddlepoint for gene-environment tests with relatives: the unrelated-sample saddlepoint at the statistic scaled by σ̂_UR / σ̂_GRM | the published template of the relatives correction (section 3.2) | one genotype, no local ancestry; built for gene-environment tests |
| SPAGRM (Xu et al. 2025) | retrospective test with relatives: each family's joint genotype distribution from the sparse GRM and pairwise IBD (families up to 5 by default; Chow-Liu trees for three or more); one genotype and one allele frequency per variant | the exact method of section 3.2 (b) for one genotype (ours reduces to its variance with one background); its IBD inputs feed ours; a `P_TOTAL` comparator in the simulations | no per-background form (its authors: "We plan to incorporate global genetic PCs and local ancestry information"); conservative for rare variants in our families (0.45-0.70 at 1e-4, §10.3) |
| SPACox (Bi et al. 2020) | Cox score test with the empirical CGF of the residuals | a comparator only | wrong when the hazard depends on ancestry (§7.2: 1.42 or 0.50 at 1e-4, by where the allele is common), and in childhood ALL Native American ancestry is associated with relapse (Yang et al. 2011) |
| GATE (Dey et al. 2022) | frailty-model score test with a saddlepoint; the variance approximated by one ratio | the published source of A.2's variance (its Q̂ is our P) | the single ratio is a biobank shortcut we do not need at our size; one genotype per test |
| Tractor (Atkinson et al. 2021) | the per-background regression model | the model of every row; the comparator on the unrelated set | unrelated people; no small-count correction |
| Tractor-Mix (Tan et al. 2026; the Tractor authors' extension to relatives) | Tractor with a GMMAT mixed-model null; its conditional option is our algebra exactly (A.3) | comparator for MRD level and MRD in phase 1: given the same null, the same score and variance | no saddlepoint ("could be implemented in the future"), no time to event; no joint p when a background has fewer than 50 copies; evaluated in two-way admixture only (its Mexican cohort was IAM / EUR), while our Latino stratum is three-way |
| Cauchy combination (Liu et al. 2019) | combines p-values, valid under any dependence | `P_JOINT` | none |
| SAIGE-GENE (Zhou et al. 2020) | recalibrates each test's variance by inverting its corrected p | the p-consistent covariance of `P_HET` and `P_JOINT_QF` | none |

**The direct answer to "scan or refit".** The scan is GENESIS / coxme nulls + the conditional score test +
SPAmix_local's correction with the relatives ratio. The refit at the hits is GENESIS (MRD level, MRD) or coxme
(survival) with every Tractor term in the model. Yes: **coxme is the refit that yields the ancestry-specific hazard
ratios**, with the kinship frailty, the per-background doses and the local-ancestry counts.

## 5. Effect sizes

- **Genome-wide: the one-step estimates, as now and labelled so.** β̂ = V_c⁻¹U_c per background, GENESIS's
  `Est = Score / Var(Score)` in its multi-term form (A.3), with the model SE and `SE_P`, the SE consistent with the
  corrected p (`SE_P = |β̂| / qnorm(p/2)`, the model SE kept at β̂ = 0, p = 0 and p = 1; `se_from_p`, model:170-185).
  The meta-analyses weight by `SE_P`, as since 1 Dec 2026. The one-step estimate is accurate for small effects and
  can fall short of large ones: Tractor-Mix found its score-based and Wald estimates "fairly similar", with a small
  downward bias for binary traits that it puts down to the PQL null. SPAmix's authors also offer a score-based estimate,
  after GATE, BOLT-LMM and SAIGE, and advise refitting the top variants where effect sizes are needed.
- **Survival with relatives needs `coxme_ops` for these to be right.** Today's frailty route treats each family's
  predicted frailty as known, so its variance is too large and its estimates too small. Read back from our families'
  O/E for common variants (0.49-0.81 at 1e-3 for the normal test, §10.3), the variance is about 4-12 % too large and
  the estimates about 4-11 % too small: our inference, not a measurement. The p-values are unaffected (the saddlepoint
  uses its own variance), the estimates and `SE_P` are not.
- **At the hits: exact refits, and these are the effect sizes to publish.** For every variant with a testable
  `P_TOTAL`, `P_JOINT` or `P_<anc>` below a refit threshold, proposed at 1e-5 (the value of this study's lead-SNP
  threshold `LEAD_SNP_P`, config:262): the refits of section 1, in new columns of the lead-SNP table:
  `REFIT_BETA_<anc>`, `REFIT_SE_<anc>`, `REFIT_P_<anc>`, `REFIT_P_JOINT`, `REFIT_P_HET`, `REFIT_METHOD`; for survival
  also `REFIT_HR_<anc>` with its 95 % CI.
- **The p-values of record stay the scan's**, one method per column (SPA_CORRECTION §2's rule): a refit p is reported
  beside, never in place.
- **Few carriers.** With a handful of events among a background's carriers a Wald interval breaks down (monotone
  likelihood); the table then flags the refit and reports its likelihood-ratio p. Firth's correction has no standard
  mixed-model form; on the unrelated set the refit is Firth's as today (`joint_refit`, model:556-561).
- **Winner's curse.** An estimate reported because it passed a threshold is biased away from zero, refit or not; the
  table says so beside it.

## 6. Relatives: one rule for all three traits

**One matrix.** The bundle's PC-Relate kinship (`structure/cohort.pcrelate.kinship.rds`, and
`cohort.pcrelate.grm.rds` = 2 × kinship; the bundle ships both), in every model of every trait.

**One threshold**, one setting (for example `KIN_RELATED`, replacing `SURVIVAL_KIN_THRESH`): a pair whose kinship is
above it is related. It defines:
- the **sparse GRM** of every mixed null (pairs at or below it set to zero, the diagonal kept, checked positive
  definite);
- the **related pairs** of the relatives correction (section 3.2), and SPAGRM's sparse GRM when it runs as a
  comparator (2 × the threshold on the GRM scale);
- the **unrelated sets** of the sensitivity analysis.

Recommended value: **0.0442 (2^(-9/2), 3rd degree or closer)**. It is this repository's PC-AiR default (config:346-347);
it counts first cousins (kinship 0.0625) as relatives; it lies between today's unrelated-set value (0.0884) and
SPAGRM's default as the pipeline sets it (0.025). SAIGE-GENE thresholds its GRM the same way to keep close family
structure (Zhou et al. 2020).

**One rule**, GENESIS's, extended to time to event:
1. The primary analysis of every trait fits its mixed null on everyone with the sparse GRM: the linear mixed model,
   the logistic mixed model, or the Cox frailty model.
2. An analysis with no related pair above the threshold fits the ordinary model (`lm`, `glm`, `coxph`; ρ = 1), and its
   table says so.
3. The unrelated set (one of each related pair out, by step 1a's rule and seed) is the **sensitivity analysis for all
   three traits**, including MRD level, which has none today.

Stated once: one config block, one subsection of `docs/WORKFLOW.md` section 3, one `## relatedness=` line worded the
same for every trait.

**Transition.** Keep today's `auto` (the 5 % switch, config:118-141) until phases 2 and 3 pass; change the threshold
and the rule together in phase 4. Changing the threshold alone now would move today's primary analyses (more pairs
counted as related, so more analyses switching to the mixed model).

## 7. GRAB: what it gives out of the box, and what we write

GRAB 0.2.5 is in `envs/gwas-r.yml` (built by runbook G3, rebuilt by G3b). Its documentation was read for this note
(the package's help pages; GRAB itself is not in PubMed).

| piece of the plan | GRAB 0.2.5 out of the box | in the pipeline today | new code | effort |
|---|---|---|---|---|
| related pairs and families | `getSparseGRM` (runs GCTA; not used here) | `spagrm_sparse_grm`, `spagrm_families` from the bundle's GRM (`bin/spagrm.R:38`, `:51`) | the cut-off from the one setting (section 6) | S |
| pairwise IBD probabilities | `getPairwiseIBD` (P(IBD 2), P(IBD 1), P(IBD 0) per related pair) | `spagrm_ibd_from_plink` (`bin/spagrm.R:134`) | none | none |
| per-background saddlepoint, unrelated | no: its `SPAmix` takes global PCs, no local ancestry, unrelated people | `cgf_binom_cond`, `spa_p1` (model:290-324, 393-423), survival only | switch it on for MRD and MRD level (adapter:1306); schema | S |
| relatives' variance ratio per background | no | no | E z per pair, ρ, applied in `spa_p1`; unit tests, including the reduction to SPAGxE+'s ratio with one background | M |
| exact relatives distribution per background (phase 5) | no: `SPAGRM` takes one genotype and one allele frequency, with distributions precomputed on a grid of frequencies | no | pair mixture CGF; per-background Chow-Liu trees | L |
| total-dose test with relatives | `SPAGRM.NullModel` + `GRAB.Marker` | the `spagrm` arm (adapter:1270-1305) | none (becomes a comparator) | none |
| Cauchy combination | `CCT()` | `acat()` (model:425-435) as `P_JOINT_ACAT` | make it `P_JOINT`; keep `P_JOINT_SCORE` | S |
| p-consistent covariance (`P_HET`, `P_JOINT_QF`) | no | `se_from_p` (model:170-185) | the covariance and the two tests | S |
| frailty projection | no (GRAB fits no frailty model) | no | `coxme_ops()` (A.2), the adapter's frailty branch, unit tests | M |
| refits at the hits | no | `joint_refit` on the unrelated set | a GENESIS and coxme refit driver, the `REFIT_*` columns | M |
| admixed families for simulation | `GRAB.SimuGMat` (families, no local ancestry) | `tests/sim/sim_spagrm.R` (gene dropping), `tests/sim/sim_tractor.R` (local ancestry) | join the two, all three outcomes, summaries | M |

Effort, for one developer with tests and documentation (rough): S = days, M = one to three weeks, L = one to three
months including research. Out of the box, then, GRAB gives the relatives' inputs (IBD probabilities, the Cauchy
combination) and the total-dose comparator; every piece that knows about ancestral backgrounds, and the survival mixed
model's projection, is ours to write.

## 8. Build plan

Every phase ends with a check that decides whether the next one starts.

### Phase 1: measure before building (M; no engine change)

- **Generator** `tests/sim/sim_ancestry_families.R`, joining `sim_tractor.R`'s local ancestry with `sim_spagrm.R`'s
  gene dropping: founder haplotypes carry a background and an allele drawn at that background's frequency, and pass
  whole to children.
  - Two- and three-way admixture; sib pairs, parent-child pairs, trios and unrelated children; n = 1,000-3,000.
  - The same children get all three outcomes: a quantitative one (normal; a four-level score; and a version whose
    residual spread differs by ancestry), a binary one (10 % and 25 % cases), and a survival one (6 %, 12 % and 20 %
    events, censored). Each has a polygenic family effect of variance s² × GRM, s² ∈ {0, 1, 2}.
  - Known per-background effects (β_A, β_B) = (0, 0), (b, 0), (0, b), (b, b), (b, 2b), (b, −b), with the allele
    frequency differing by background.
  - Local-ancestry calls true, or with a small error rate; one scenario with structure inside a background.
- **Prototypes inside the simulation script**, so the new pieces are tested before the engine changes: the
  retrospective saddlepoint on the quantitative and binary outcomes; the variance ratio ρ; the Cauchy `P_JOINT`;
  `P_JOINT_QF`; the p-consistent `P_HET`.
- **Today's routes and the comparators** on the same data: original Tractor on the unrelated set; Tractor-Mix,
  conditional and unconditional, on the quantitative and binary outcomes with relatives; SPAGRM's `P_TOTAL`.
- **Summary**: O/E at 1e-2, 1e-3, 1e-4 for every p-value column; power at 1e-4; bias, RMSE and 95 % CI coverage of
  the one-step estimates; the distribution of ρ. Written up as a new section of `docs/methods/SPA_CORRECTION.md`.
- **Check**: a table of which cells (trait × route × test) are calibrated. Phase 2 builds only what the prototypes
  support.

### Phase 2: the scan (M, the core)

- `coxme_ops()` in `bin/tractor_model.R` (A.2); the adapter's frailty branch passes it K and τ̂ from the coxme fit.
- The retrospective saddlepoint for MRD and MRD level (adapter:1306); fastSPA stays selectable for comparison.
- The relatives variance ratio for every per-background and total-dose test; ρ₀ per analysis in the table header.
- `P_JOINT` = the Cauchy combination; `P_JOINT_SCORE` and `P_JOINT_QF` beside it; `P_HET` with the p-consistent
  covariance; `TESTABLE_JOINT` unchanged (every tested background testable, model:707-708).
- Unit tests in `tests/test_tractor_model.R`: `coxme_ops` at τ = 0 is `cox_ops` exactly; its U and D′PD match
  numerical derivatives of the penalized partial likelihood at fixed τ (small n); ρ = 1 with no related pair; with one
  background, ρ reproduces SPAGxE+'s ratio (SPAGRM's GRM variance); the existing tests unchanged.
- Documentation: `docs/WORKFLOW.md` section 3, `docs/SUMSTATS_SCHEMA.md`, SPA_CORRECTION.
- **Check**: phase 1 rerun through the engine meets the acceptance criteria below. If the per-background tests with
  relatives fail for low-frequency variants, phase 5 starts.

### Phase 3: refits at the hits (M)

- A refit driver: GENESIS linear and logistic mixed models with the terms; coxme with the kinship and the terms; the
  existing ML or Firth refit on the unrelated set.
- The `REFIT_*` columns of section 5 in the lead-SNP table; the schema and WORKFLOW.
- **Check**: refit bias and coverage at the true effects; time per refit; agreement of `REFIT_P_JOINT` with `P_JOINT`
  among simulated hits.

### Phase 4: one rule for relatives (M)

- The config block and `KIN_RELATED`; the sparse GRM built once per analysis at that threshold, checked positive
  definite, given to all three nulls, the relatives correction and SPAGRM.
- Everyone in the mixed model as the primary analysis for all three traits; `ARM=quant_unrelated`; `auto` retired.
- One wording of the rule in the run record, the table headers, README, WORKFLOW and HANDOFF_CONTRACT's GRM row;
  chassis tests, including the dry run's statement of the rule.
- **Check**: phases 1-3 rerun with the sparse GRM; SLURM and Nextflow give identical toy results.

### Phase 5, only if phase 2's check fails: the exact relatives distribution per background (L, research)

- The derivation of A.4's pair mixture and its extension to larger families, as a methods note; an implementation
  that reduces to SPAGRM exactly with one background; tests against Monte Carlo gene dropping in fixed pedigrees.
- **Check**: exact Monte Carlo p-values in fixed families; O/E in phase 1's families.

### Acceptance criteria (proposed; yours to change)

- **Type I error**: every reported p-value with `TESTABLE = 1` (`P_TOTAL`, `P_<anc>`, `P_JOINT`, `P_HET`) has O/E at
  1e-3 and 1e-4 inside the 95 % Monte Carlo band of 1, about 0.86-1.14 at 200 expected and 0.6-1.45 at 20 expected.
  That needs at least 200,000 1-df tests (20 expected at 1e-4) per scenario.
- **Estimates**: refit relative bias below 10 % and 95 % CI coverage of 93-97 % on a background with MAC ≥ 50; the
  one-step estimates' bias reported, not required.
- **Comparators**: Tractor-Mix's conditional test against ours on MRD level and MRD, identical to rounding when fed
  the same null, and correlation of z ≥ 0.99 with its own null at MAF ≥ 5 %; original Tractor's Wald β against our
  refit on the unrelated set, correlation ≥ 0.99.

## 9. Today's code

### 9.1 The three routes

File references as in the header.

| | MRD level (quantitative) | MRD (binary) | EFS, OS (time to event) |
|---|---|---|---|
| declared | config:36 | config:35 | config:37-38 |
| relatives rule | always the GRM, every sample (adapter:743, mode `grm`); no unrelated-set arm | `BINARY_RELATEDNESS=auto` (config:131-141): the analysis's unrelated set when at most 5 % of its candidates leave it, else the GRM, everyone; `ARM=binary_grm` / `binary_unrelated` | `SURVIVAL_RELATEDNESS=auto` (config:118-130): the same switch, Cox on the unrelated set or the frailty model; `frailty`, `unrelated`, `spagrm` as settings and arms |
| null model | GENESIS linear mixed model, `cov.mat` = the PC-Relate GRM as given (adapter:1244-1251) | unrelated set: the GENESIS null without a GRM (a logistic regression); else the GENESIS logistic mixed model (adapter:1244-1251) | unrelated set: `coxph`, Breslow ties (adapter:1202-1221); frailty: `coxme`, frailty covariance τ × GRM (adapter:1179-1201); spagrm: `coxph` on everyone (adapter:1207, 1211) |
| projection behind the score test (`BETA_<anc>`, `SE_<anc>`, `P_JOINT`, `P_HET`, the direction of each per-background test) | `genesis_ops` (model:40-58): GENESIS's Σ⁻¹ includes τ × GRM | the same | `cox_ops` (model:64-120): the Breslow information of the linear predictor. Under frailty the linear predictor includes the predicted frailties (adapter:1193, 1223), treated as known offsets: **the random effect is not projected out of the variance** |
| per-background tests, joint, heterogeneity | the conditional score test (model:601-745), one code path for all three trait types | the same | the same, except under spagrm (Tractor terms not tested: model:658-661) |
| 1-df tail correction | none, the normal approximation (adapter:1306) | fastSPA (Bernoulli); with a GRM rescaled to the per-variant mixed-model variance G′PG (SAIGE's idea) | the retrospective conditional saddlepoint (`SPA_METHOD`, config:86-89); people treated as independent, the frailty route included; it computes its own variance, so the row above does not enter these p-values (model:393-423) |
| `P_JOINT` | k-df score test, no refit | unrelated set: score, replaced below 1e-4 by a likelihood-ratio refit (ML or Firth, model:556-561); GRM route: the score test, **uncorrected** (adapter:744-748) | unrelated set: score + refit; frailty: score, **uncorrected**; spagrm: **not tested** |
| `P_TOTAL` with relatives | the score test on the GENESIS null, normal p | fastSPA on the GRM null | frailty: saddlepoint on the frailty residuals; spagrm: SPAGRM through GRAB (adapter:1270-1305, `bin/spagrm.R`) |

Both the SLURM and the Nextflow routes run this adapter (`TRACTOR_GENESIS`, `subworkflows/gwas/main.nf:332`). The
Nextflow `TRACTOR` module is a placeholder (`modules/local/tractor/main.nf:88`).

### 9.2 What our simulations already say (`docs/methods/SPA_CORRECTION.md`)

- **The k-df joint score test fails for low-frequency variants even without relatives**: 4-50 × at 1e-4; the refit
  brings it to 0-1.9 ×; the Cauchy combination of the corrected 1-df p-values was the best calibrated, 0.55-1.74 × at
  1e-4 (§7.6).
- **Binary, GRM route, in families**: `P_TOTAL` holds, but the joint test runs 2.0-7.5 × at 1e-4 for MAF ≤ 0.05,
  because there is no refit (§11.3).
- **Survival in families** (`P_TOTAL` only, §10.3): the frailty null with today's saddlepoint is calibrated (1.05-1.15
  at 1e-3, 0.75-1.05 at 1e-4) although its CGF ignores relatedness; with the normal p it is conservative for common
  variants (0.49-0.81 at 1e-3, the variance problem of section 5) and anti-conservative for rare ones (2.55 at 1e-3,
  MAF 0.01); SPAGRM is calibrated for common variants and conservative for rare ones (0.45-0.70 at 1e-4).
- **Under an ancestry-dependent hazard** SPACox fails in either direction (1.42 or 0.50 at 1e-4); the retrospective
  saddlepoint holds (§7.2).
- **Not yet simulated anywhere**: the Tractor terms for the quantitative trait; the Tractor terms for survival in
  families; the retrospective saddlepoint for binary and quantitative outcomes; the bias and coverage of the
  per-background estimates for any trait. Phase 1 covers all four.

### 9.3 Four definitions of "related" in use today

| where | definition | source |
|---|---|---|
| every mixed model (GENESIS LMM / GLMM, coxme) | the full PC-Relate GRM, no cut-off (unrelated pairs keep their small estimated values) | adapter:1248 (`cov.mat = kinship`), adapter:1186 (`K`) |
| the unrelated sets (step 1a) | kinship > 0.0884 (2nd degree or closer) | config:142-145, `bin/unrelated_set.R:74` |
| SPAGRM's sparse GRM | GRM > 0.05 (GRAB's default value), i.e. kinship > 0.025 (4th degree or closer) | adapter `--spagrm_grm_cutoff` (option at adapter:221) |
| PC-AiR's unrelated set (the structure comparator only) | kinship > 0.0442 (3rd degree) | config:346-347, `bin/genesis_pcair_pcrelate.R:39` |

A stale sentence in config's relatives header still said that binary traits keep the GRM "either way"; binary traits
have followed the survival rule since 2 Dec 2026. The sentence, and the same words in `bin/run_record.sh`'s
description of `SURVIVAL_RELATEDNESS`, are corrected in the commit that adds this note.

## 10. Set aside, and why

| idea | why not | where it went |
|---|---|---|
| Tractor-Mix as the engine for MRD and MRD level | the same algebra as ours, minus the saddlepoint, the validity floor, the joint test with a rare background, and survival | phase 1 comparator |
| SPAGRM as survival's primary or a reported sensitivity analysis | total dose only, no ancestry-specific terms; conservative for rare variants in our families | phase 1 comparator; the template of section 3.2 (b) |
| SPACox's empirical CGF | fails when the hazard depends on ancestry (§7.2) | comparator |
| GATE's single variance ratio | a biobank shortcut; at our size the exact variance (A.2) is affordable | A.2 computes it exactly |
| COXMEG's score test | not needed: coxme's projection gives the scan, coxme the refits; whether its per-variant functions take several terms was not verifiable | none |
| a coxme fit per SNP genome-wide | seconds to a minute per fit (an estimate) × millions of SNPs | refits at the hits only |
| the k-df score test as `P_JOINT`, replaced by the refit below 1e-4 | 4-50 × at 1e-4 before the refit; no refit with relatives | `P_JOINT_SCORE` (diagnostic), `REFIT_P_JOINT` (hits) |
| fastSPA for MRD, the normal p for MRD level | three corrections for three traits where one serves all | fastSPA selectable for comparison; `P_*_NORMAL` diagnostic as now |
| `auto`'s 5 % switch | a different primary model per analysis; four definitions of "related" | one rule (phase 4) |
| Tractor-Mix's unconditional analysis as primary | its estimates do not mean "the effect on this background given local ancestry"; Tractor's and ours do | phase 1 comparator, to show what conditioning costs near fixation |
| adding the total-dose p to the Cauchy combination (SPAmix_CCT) | it would make `P_JOINT` test more than Tractor's joint hypothesis | `P_TOTAL` reported in its own column |

---

## Appendix A. Formulas

### A.1 Model and notation

For one variant and analysis:
- X: covariates (n × q, with intercept);
- L = [LA_1 … LA_{k−1}]: local-ancestry counts of the non-reference backgrounds; h_ik: child i's haplotypes on
  background k (0, 1, 2);
- G = [G_1 … G_k]: allele counts on each background; D = [L | G];
- b ~ N(0, τK): the relatives' random effect, K the sparse GRM; absent on the unrelated set.

```
quantitative:   y = Xα + Lγ + Gβ + b + ε,          ε ~ N(0, σ²I)
binary:         logit P(y = 1 | b) = Xα + Lγ + Gβ + b
time to event:  λᵢ(t | b) = λ₀(t) exp(Xᵢα + Lᵢγ + Gᵢβ + bᵢ)      (strata: one λ₀ per stratum)
```

H₀: β = 0, with γ a nuisance parameter. The null model is fitted once, without L and G.

### A.2 The null's residual r and projection P, per trait

- **Linear mixed model** (GENESIS): Σ = σ²I + τK, P = Σ⁻¹ − Σ⁻¹X(X′Σ⁻¹X)⁻¹X′Σ⁻¹, r = Py.
- **Logistic mixed model** (GENESIS, PQL): W = diag(μ̂ᵢ(1 − μ̂ᵢ)), Σ = W⁻¹ + τK, P as above, r = Pỹ (the working
  response), equal to y − μ̂ at the BLUP.
- **Cox, no relatives** (today's `cox_ops`): I is the Breslow information of the linear predictor at the null fit,
  I = Σ_t d_t [diag(π_t) − π_t π_t′] with π_{t,i} = Yᵢ(t)e^{ηᵢ} / Σⱼ Yⱼ(t)e^{ηⱼ}, summed over Cox strata;
  P = I − IX(X′IX)⁻¹X′I; r = δ − Λ̂₀(t)e^{η̂} (the martingale residuals).
- **Cox frailty (to build, `coxme_ops`)**: at the coxme fit (α̂, b̂, τ̂), I is the Breslow information at
  η̂ = Xα̂ + b̂, and

  ```
  A = I − I (I_n + τ̂ K I)⁻¹ τ̂ K I        ( = (I⁻¹ + τ̂K)⁻¹ when I is invertible; I itself is singular )
  P = A − A X (X′A X)⁻¹ X′A,              r = martingale residuals at (α̂, b̂)
  ```

  This is the score test of the penalized partial likelihood with τ fixed at τ̂, the Laplace approximation of the
  random-effects Cox model (Pankratz et al. 2005) that coxme fits: eliminating b, then α, from that likelihood's
  Hessian (two Schur complements) leaves D′PD. GATE's variance is the same object, Q̂ = Ŝ⁻¹ − Ŝ⁻¹X(X′Ŝ⁻¹X)⁻¹X′Ŝ⁻¹
  with Ŝ = (Ŵ − Û)⁻¹ + τ̂V, which GATE approximates by one ratio r̂ · G̃′ŴG̃ (by our reading Ŵ − Û is the Breslow
  information I; GATE's Supplementary Note, which defines Û, was not read). At τ̂ = 0, A = I and P is `cox_ops`'s.

  *Why today's frailty variance is too large:* A ≤ I, and a projected quadratic form is a minimum over the covariate
  coefficients, so D′(I − IX(X′IX)⁻¹X′I)D, the variance that treats b̂ as known, is never smaller than D′PD.

  *Cost:* one n × n factorization per analysis; per variant D′I by the risk-set cumulative sums `cox_ops` already
  uses, and one solve, O(n²p) dense, as the dense GENESIS routes today. With K sparse, I = diag − a sum of d rank-one
  risk-set terms (d event times), so by the Woodbury identity each solve is O(n·d·p) after one d × d factorization per
  analysis.

### A.3 The conditional score test (all traits; model:601-745)

```
U = D′r,  M = D′PD;  partition D into Z = L (nuisance) and G (tested backgrounds)
U_c = U_G − M_GZ M_ZZ⁻¹ U_Z ,   V_c = M_GG − M_GZ M_ZZ⁻¹ M_ZG
per background: β̂ = V_c⁻¹ U_c (one-step),  SE = √diag(V_c⁻¹)
k-df score test (P_JOINT_SCORE):  U_c′ V_c⁻¹ U_c ~ χ²_{k′}     (k′ = the backgrounds tested)
```

- With k′ = 1 and no L, β̂ = U/V and SE = 1/√V: GENESIS's single-variant `Est = Score / Score.SE²` and
  `Est.SE = 1 / Score.SE` (from GENESIS's documentation; not checked here). V_c⁻¹U_c is their multi-term form.
- This is Tractor-Mix's conditional analysis exactly: E[T_G | T_L] = G̃′PL̃(L̃′PL̃)⁻¹T_L and
  Var[T_G | T_L] = G̃′PG̃ − G̃′PL̃(L̃′PL̃)⁻¹L̃′PG̃.

### A.4 The retrospective saddlepoint, with relatives

**The statistic** of background j's test (model:695-701): S = Σᵢ rᵢgᵢ with g = Σ_k c_k G_k + (a local-ancestry part,
fixed given L); c is the j-th column of V_c⁻¹ scaled by its diagonal on the doses. Write a_ik = c_k rᵢ. The total-dose
test is the same with c_k = 1 for every k and no local-ancestry part.

**Unrelated people** (today). Given L, G_ik ~ Binomial(h_ik, q_k), independent over i and k:

```
K(t) = Σ_k Σ_i h_ik log(1 − q_k + q_k e^{t a_ik}) − t Σ_k q_k Σ_i h_ik a_ik          (cgf_binom, model:278-288)
```

conditional on each background's allele count T_k = Σ_i G_ik (q̂_k = T_k / H_k, H_k = Σ_i h_ik) by Skovgaard's double
saddlepoint (`cgf_binom_cond`, model:290-324). The tail is Barndorff-Nielsen's, P(S ≥ s) ≈ 1 − Φ(w + log(v/w)/w)
with ζ̂ from K′(ζ̂) = s, w = sgn(ζ̂)√(2(ζ̂s − K(ζ̂))), v = ζ̂√K″(ζ̂) (`spa_tail`, model:252-262), the normal
approximation for |z| < 2 (`SPA_CUTOFF`).

**Relatives: the variance ratio** (new in this per-background form; SPAGxE+'s for one genotype). For each related
pair (i, l), kinship above the threshold, with IBD probabilities π1_il = P(IBD 1) and π2_il = P(IBD 2)
(`getPairwiseIBD`'s pb and pa), the expected number of background-k haplotypes the pair shares IBD at the SNP:

```
E z_il^(k) = π1_il · h_ik h_lk / Σ_m h_im h_lm   +   π2_il · 1[h_i· = h_l·] · h_ik        (0 / 0 = 0)
```

(under IBD 1 the one shared haplotype lies on a background both carry, spread evenly over the pair's haplotype pairs
on a common background; IBD 2 needs identical local-ancestry counts, and then all h_ik are shared). With
V_k = q_k(1 − q_k):

```
Var_rel(S)      = Σ_k V_k [ Σ_i a_ik² h_ik + 2 Σ_(i,l) a_ik a_lk E z_il^(k) ]
Cov_rel(S, T_k) = V_k [ Σ_i a_ik h_ik + Σ_(i,l) (a_ik + a_lk) E z_il^(k) ]
Var_rel(T_k)    = V_k [ H_k + 2 Σ_(i,l) E z_il^(k) ]
Var_rel(S | T)  = Var_rel(S) − Σ_k Cov_rel(S, T_k)² / Var_rel(T_k)
Var_ind(S | T)  = the same without the pair sums
ρ = Var_rel(S | T) / Var_ind(S | T);   p = the conditional saddlepoint's two-sided tail at (s − E(S | T)) / √ρ
```

Cost: O(related pairs) per SNP and background. Per analysis, ρ₀ = r′Φr / r′r (Φ the sparse GRM, unit diagonal).

*Reduction to SPAGRM and SPAGxE+:* with one background, h ≡ 2 and no conditioning, E z_il = π1 + 2π2 = 4φ_il = 2Φ_il,
so Var_rel(S) = 2q(1 − q) Σ_i Σ_l a_i a_l Φ_il, the GRM-based variance of SPAGRM's score and SPAGxE+'s σ̂²_GRM; ρ is
then SPAGxE+'s squared ratio σ̂²_GRM / σ̂²_UR.

**Relatives: the exact pair distribution** (phase 5, not derived further here). For a pair sharing z_k background-k
haplotypes,

```
E[e^{t(a_i G_i + a_l G_l)} | z] = Π_k (1 − q_k + q_k e^{t(a_ik + a_lk)})^{z_k}
                                      × (1 − q_k + q_k e^{t a_ik})^{h_ik − z_k} (1 − q_k + q_k e^{t a_lk})^{h_lk − z_k}
```

and the pair's moment generating function is its mixture over the IBD states and the backgrounds of the shared
haplotypes, weighted as in E z above. K(t) = Σ over unrelated children + Σ over pairs of the log of that mixture;
families of three or more would take SPAGRM's Chow-Liu tree, per background.

### A.5 The joint and heterogeneity tests

```
P_JOINT (Cauchy):  T = Σ_{j=1..k′} (1/k′) tan((0.5 − p_j) π),   P_JOINT = 1/2 − arctan(T)/π
                   (acat, model:425-435; its tail form below p = 1e-16)
V_adj = diag(s) R diag(s),   s_j = SE_P_j (model:170-185),   R = the correlation matrix of V_c⁻¹
P_JOINT_QF:        β̂′ V_adj⁻¹ β̂ ~ χ²_{k′}                          (diagnostic; SAIGE-GENE's construction)
P_HET:             (Cβ̂)′ (C V_adj C′)⁻¹ (Cβ̂) ~ χ²_{k′−1},   C = [−1 | I_{k′−1}]
```

### A.6 Refits at the hits

- **MRD level**: GENESIS `fitNullModel` with the covariates, L and G as fixed effects and the sparse GRM (REML): Wald
  per background, the joint Wald β̂′V̂⁻¹β̂ ~ χ²_{k′}, the heterogeneity Wald.
- **MRD**: the same with the logistic link (PQL).
- **EFS, OS**: `coxme(Surv(time, event) ~ covariates [+ strata(study)] + L + G + (1 | sample_id), varlist =
  coxmeMlist(list(K), rescale = FALSE), ties = "breslow")`, K the sparse GRM: the null as it is fitted today
  (adapter:1179-1201, with the study term as the null has it) plus L and G: HR_k = exp(β̂_k) with
  95 % CI exp(β̂_k ± 1.96 SE_k); the joint likelihood-ratio test 2(ℓ_full − ℓ_reduced) on the integrated partial
  log-likelihood, L kept in the reduced model, τ re-estimated in each fit; the heterogeneity Wald.
- **Unrelated set**: as today, `joint_refit` (model:556-561): ML or Firth-penalized `coxph` / `glm` by
  `FIRTH_EVENTS_MIN`.

## Appendix B. Literature (according to PubMed, checked 4 Dec 2026)

| topic | reference | DOI |
|---|---|---|
| Tractor | Atkinson EG et al. Tractor uses local ancestry to enable the inclusion of admixed individuals in GWAS and to boost power. *Nat Genet* 2021;53:195-204 | [10.1038/s41588-020-00766-y](https://doi.org/10.1038/s41588-020-00766-y) |
| Tractor-Mix | Tan T, ..., Atkinson EG. Extending genome-wide association studies to admixed cohorts with high degrees of relatedness. *Nat Genet* 2026;58:1822-1830 (full text read) | [10.1038/s41588-026-02689-6](https://doi.org/10.1038/s41588-026-02689-6) |
| Tractor-Mix (preprint) | the same title, *medRxiv* 2025 | [10.1101/2025.05.27.25328444](https://doi.org/10.1101/2025.05.27.25328444) |
| SPAmix, SPAmix_local, SPAmix_CCT | Ma Y et al. SPAmix: a scalable, accurate, and universal analysis framework for large-scale genetic association studies in admixed populations. *Genome Biol* 2025;26:356 (full text read: Methods for SPAmix_local and SPAmix_CCT; Discussion: "SPAmix cannot adjust for family relatedness and thus only unrelated individuals can be analyzed") | [10.1186/s13059-025-03827-9](https://doi.org/10.1186/s13059-025-03827-9) |
| SPAGRM | Xu H et al. SPAGRM: effectively controlling for sample relatedness in large-scale genome-wide association studies of longitudinal traits. *Nat Commun* 2025;16:1413 (full text read) | [10.1038/s41467-025-56669-1](https://doi.org/10.1038/s41467-025-56669-1) |
| SPACox | Bi W et al. A fast and accurate method for genome-wide time-to-event data analysis and its application to UK Biobank. *Am J Hum Genet* 2020;107:222-233 | [10.1016/j.ajhg.2020.06.003](https://doi.org/10.1016/j.ajhg.2020.06.003) |
| SPAGxE (SPAGxEmix_CCT-local, SPAGxE+) | Ma Y et al. Efficient and accurate framework for genome-wide gene-environment interaction analysis in large-scale biobanks. *Nat Commun* 2025;16:3064 (full text read: SPAGxE+ keeps relatives by evaluating the unrelated-sample saddlepoint at the statistic scaled by σ̂_UR / σ̂_GRM, section 3.2's variance ratio for one genotype; SPAGxEmix_CCT-local handles local ancestry, separately from relatedness) | [10.1038/s41467-025-57887-3](https://doi.org/10.1038/s41467-025-57887-3) |
| GATE | Dey R et al. Efficient and accurate frailty model approach for genome-wide survival association analysis in large-scale biobanks. *Nat Commun* 2022;13:5437 (full text read) | [10.1038/s41467-022-32885-x](https://doi.org/10.1038/s41467-022-32885-x) |
| random-effects Cox | Pankratz VS, de Andrade M, Therneau TM. Random-effects Cox proportional hazards model: general variance components methods for time-to-event data. *Genet Epidemiol* 2005;28:97-109 | [10.1002/gepi.20043](https://doi.org/10.1002/gepi.20043) |
| GENESIS | Gogarten SM et al. Genetic association testing using the GENESIS R/Bioconductor package. *Bioinformatics* 2019;35:5346-5348 | [10.1093/bioinformatics/btz567](https://doi.org/10.1093/bioinformatics/btz567) |
| GMMAT | Chen H et al. Control for population structure and relatedness for binary traits in genetic association studies via logistic mixed models. *Am J Hum Genet* 2016;98:653-666 | [10.1016/j.ajhg.2016.02.012](https://doi.org/10.1016/j.ajhg.2016.02.012) |
| SAIGE | Zhou W et al. Efficiently controlling for case-control imbalance and sample relatedness in large-scale genetic association studies. *Nat Genet* 2018;50:1335-1341 | [10.1038/s41588-018-0184-y](https://doi.org/10.1038/s41588-018-0184-y) |
| SAIGE-GENE | Zhou W et al. Scalable generalized linear mixed model for region-based association tests in large biobanks and cohorts. *Nat Genet* 2020;52:634-639 (full text read: the variances "obtained by inverting those p-values"; the sparse GRM for close family structure) | [10.1038/s41588-020-0621-6](https://doi.org/10.1038/s41588-020-0621-6) |
| ACAT (Cauchy combination) | Liu Y et al. ACAT: a fast and powerful p value combination method for rare-variant analysis in sequencing studies. *Am J Hum Genet* 2019;104:410-421 | [10.1016/j.ajhg.2019.01.002](https://doi.org/10.1016/j.ajhg.2019.01.002) |
| COXMEG | He L, Kulminski AM. Fast algorithms for conducting large-scale GWAS of age-at-onset traits using Cox mixed-effects models. *Genetics* 2020;215:41-58 (abstract only) | [10.1534/genetics.119.302940](https://doi.org/10.1534/genetics.119.302940) |
| childhood ALL outcomes | Pui CH et al. Treating childhood acute lymphoblastic leukemia without cranial irradiation. *N Engl J Med* 2009;360:2730-2741 (St. Jude Total XV: 5-year EFS 85.6 %, OS 93.5 %, 498 patients) | [10.1056/NEJMoa0900386](https://doi.org/10.1056/NEJMoa0900386) |
| childhood ALL outcomes | Hunger SP et al. Improved survival for children and adolescents with acute lymphoblastic leukemia between 1990 and 2005: a report from the Children's Oncology Group. *J Clin Oncol* 2012;30:1663-1669 (5-year survival 90.4 % in 2000-2005) | [10.1200/JCO.2011.37.8018](https://doi.org/10.1200/JCO.2011.37.8018) |
| ancestry and relapse | Yang JJ et al. Ancestry and pharmacogenomics of relapse in acute lymphoblastic leukemia. *Nat Genet* 2011;43:237-241 (Native American ancestry associated with relapse) | [10.1038/ng.763](https://doi.org/10.1038/ng.763) |
| benchmark | Yang Z et al. A benchmark study on current GWAS models in admixed populations. *Brief Bioinform* 2023;25:bbad437 | [10.1093/bib/bbad437](https://doi.org/10.1093/bib/bbad437) |

**Searched for a method combining local ancestry, relatedness and a saddlepoint, or local ancestry and relatedness
for a time-to-event trait** (PubMed, 4 Dec 2026):

| query | result |
|---|---|
| "local ancestry time-to-event genome-wide association admixed" | SPAmix and SPAGxE only (above) |
| "Tractor local ancestry survival Cox" | nothing |
| "saddlepoint approximation related samples time-to-event genome-wide" | nothing |
| "ancestry-specific effect sizes admixed mixed model local ancestry genome-wide" (since 2021) | Tractor-Mix and the benchmark |
| "local ancestry saddlepoint approximation relatedness" (since 2024) | nothing |
| "ancestry-specific association related samples time-to-event" (since 2024) | nothing |
| "admixed related samples genome-wide survival saddlepoint" | nothing |
| "SPAmix OR SPAGRM" | SPAmix, SPAGRM, and SAGELD (Xu et al., *Nat Comput Sci* 2026, [10.1038/s43588-026-01002-z](https://doi.org/10.1038/s43588-026-01002-z): gene-environment tests for longitudinal traits on SPAGRM's framework, no local ancestry) |
| "Tractor-Mix" | the paper and its preprint |

None combines the per-background (local-ancestry) tests with relatedness, for any trait type: SPAGxE offers each,
in separate methods, and SPAmix's and SPAGRM's authors each name the missing half as future work.

**Not verifiable in PubMed, used as stated:**
- the GRAB package's documentation (version 0.2.5, read from the installed help pages: `GRAB.SPAmix`,
  `GRAB.SPAGRM`, `SPAGRM.NullModel`, `getSparseGRM`, `getPairwiseIBD`, `CCT`, `GRAB.SPACox`, `GRAB.SimuGMat`);
- the coxme package (CRAN); GENESIS's `Est` convention (package documentation; GENESIS is not installed here);
- Skovgaard's double saddlepoint (*J Appl Prob* 1987, as in SPA_CORRECTION §5).

---

## Questions for you: eleven decisions, each with our recommendation

Your own four questions of 4 Dec are answered at the top, in section 0.

1. **One plan.** One primary analysis per trait type (everyone in the analysis, the trait's mixed-model null, the
   same Tractor-style scan, the refit at the hits) and one sensitivity analysis (the unrelated set), as in section 1.
   *Recommendation: adopt it as the design the pipeline builds toward.*
2. **Survival's null with relatives: coxme**, the Cox model with a kinship frailty, rather than Cox on everyone with
   relatedness only in the genotype distribution (SPAGRM's way). *Recommendation: coxme. It is the GENESIS-like
   choice, its residuals are what let the unrelated-sample saddlepoint hold in our simulated families (section 3.2),
   and it is also the refit that gives the hazard ratios.*
3. **One skew correction for all three traits**: the retrospective per-background saddlepoint, replacing fastSPA for
   MRD and the plain normal p for MRD level (no correction there today, by design: `docs/methods/SPA_CORRECTION.md`
   section 8, item 7). *Recommendation: yes, once phase 1 confirms it on simulated MRD-like outcomes (it is simulated
   for survival only so far).*
4. **The relatives correction: the variance ratio first**; the exact per-background family distribution only if
   phase 2's check fails. *Recommendation: yes.*
5. **`P_JOINT` = the Cauchy combination of the corrected per-background p-values**, with the k-df score test and the
   saddlepoint-adjusted quadratic form beside it and the refit's joint test at the hits. This replaces the agreed rule
   of 30 Nov (the score test, replaced by the refit below 1e-4; the Cauchy combination a cross-check) and answers
   `docs/methods/SPA_CORRECTION.md` section 8, item 2. *Recommendation: yes.*
6. **`P_HET` with the p-consistent covariance.** *Recommendation: yes; phase 1 checks its calibration.*
7. **Effect sizes.** One-step estimates genome-wide, labelled so; the refits' estimates (hazard ratios for survival)
   are the ones to publish, for every variant with a testable p below 1e-5 (the lead-SNP threshold's value).
   *Recommendation: yes.*
8. **One rule for relatives**: one kinship threshold (0.0442, 3rd degree) for the sparse GRM, the relatives
   correction and the unrelated sets; everyone in the mixed model as the primary analysis of all three traits; the
   unrelated set as the sensitivity analysis of all three, a new arm for MRD level; `auto` retired in phase 4, not
   before. *Recommendation: yes. The alternatives are 0.0884 (today's unrelated sets) or 0.025 (SPAGRM's default).*
9. **Comparators, not results**: SPAGRM, Tractor-Mix, SPACox and fastSPA are run in the simulations to check ours and
   are not reported as analyses. Tractor-Mix needs GMMAT and its own code in an environment. *Recommendation: yes.*
10. **The numbers to size the simulations**, aggregate only, per stratum: children analysed, related pairs above
    0.0442, EFS events and deaths, MRD-positive children, the distribution of MRD level, and the mean local-ancestry
    share of each background. *Please send them when convenient; until then phase 1 uses the published rates of
    section 2.*
11. **Conditional (local-ancestry-adjusted) tests as primary**, as Tractor and as now, rather than Tractor-Mix's
    unconditional default. *Recommendation: conditional; unconditional only as a phase 1 comparator, to show what
    conditioning costs when a background's allele is near fixation.*
