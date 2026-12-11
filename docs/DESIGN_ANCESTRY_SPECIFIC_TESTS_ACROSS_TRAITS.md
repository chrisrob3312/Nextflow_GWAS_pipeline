# Ancestry-specific and ancestry-stratified association tests with relatives, for all three trait types: one plan

*Design note, 4 Dec 2026, revised the same day to answer the owner's requirements of 4 Dec (quoted below). Nothing in
it is implemented. "Today" means the code at the commit that last revised this note, which is also where its line
numbers come from (the engine is unchanged since `d5ae60b`); `model` = `bin/tractor_model.R`, `adapter` =
`bin/tractor_genesis_adapter.R`, `config` = `config/gwas_settings.txt`; § numbers are sections of
`docs/methods/SPA_CORRECTION.md`, where the simulations are. Section 0 is
the plan on one screen. Sections 1-5 answer the requirements one by one: analysis A (1), analysis B (2), "adequate but
not overly conservative" in numbers (3), what we take from each method (4), and the decisions already made, with the
one place this plan departs from one (5). Sections 6-13 give the reasoning, the build plan, today's code and what was
set aside; Appendix A the formulas; Appendix B the literature, according to PubMed and with DOIs (package documentation
is listed as such). **Three questions for you are at the very end**; every other choice is marked "we recommend; say if
not".*

*Note of 11 Dec 2026: the owner took binary end-of-induction MRD out of this study's GWAS (decision D1). MRD stays only
as `mrd_level` (quantitative, one linear trend term) and as the EFS/OS covariate; `trait.mrd = binary` and the two
binary arms are commented out in `config/gwas_settings.txt`. The binary parts of this note still describe the engine's
binary model, which stays available for other studies; where the note says "MRD" as a binary trait of this study, read
it as of 4 Dec 2026.*

> The owner's requirements, 4 Dec 2026, verbatim: "yes but we do not have the ability to get the the output like
> tractor with ancestry specific beta for each variant we want a genesis like and tractor like analysis for time to
> event that corrects for false postiives for rarer variants we so I think we can use tractor mix for a genesis like
> analysis but then make a time to event extension for it that has adequate correction to control but not overly
> conservative for false positives; additionally for our ancestry-stratified traditional gwas analysis we are using
> genesis for binary and quantitative and need to make it extend properly with time to event with appropriate spa as
> needed so that it can handle admixture and relatives well; we may need to merge and blend multiple code and methods
> together instead of just picking one of whats available we have been going down one path but you should see how best
> to achieve what we want; check our current code review the literature and our whole last week or so of conversation
> since we already did a lot fo work here and then lets decide on the best plan forward out of the available options so
> we dont keep changing directions and getting problems in our code"
>
> Earlier the same day: "we want to make sure things are done analogously across phentoypic traits we are measuring ...
> and keep as much genesis like as possible"; and, on the first version of this note: "okay this seems the best fix for
> the la informed genesis like but then we still need the time to event extension for genesis".

## 0. The plan on one screen

**Two analyses, one run.** In each analysis (an ancestry stratum, or the whole cohort) the trait's model without the
SNP is fitted once, and both analyses test every SNP against it.

- **A, the ancestry-specific scan (Tractor-like).** Per SNP, for each ancestral background at that SNP (from local
  ancestry): an effect (beta), its SE and p; a joint p ("does the SNP matter on any background?"); a heterogeneity p
  ("do the backgrounds differ?"). The test is Tractor-Mix's: the Tractor model with relatives in a mixed model, scored
  from the model fitted once. It runs on GENESIS's mixed models for MRD and MRD level and, our extension, on the Cox
  model with a family term (coxme) for EFS and OS.
- **B, the ancestry-stratified traditional GWAS.** Per SNP and ancestry stratum: one beta, SE and p for the usual
  allele count (the total dose, no local-ancestry terms); then MR-MEGA across strata, and a descriptive pooled file.
  For MRD and MRD level it is GENESIS's single-variant score test; for EFS and OS the same test from the Cox model. In a
  stratum with one background, A and B are the same test.

| per SNP | MRD level | MRD (yes/no) | EFS, OS |
|---|---|---|---|
| model fitted once (relatives as you decided, 1-2 Dec) | GENESIS linear mixed model, everyone, with the kinship matrix (GRM) | GENESIS logistic: the unrelated set, or the mixed model with the GRM (`auto`) | Cox on the unrelated set, or Cox with a kinship frailty, coxme (`auto`) |
| beta: A per background (`BETA_<anc>`), B per stratum (`BETA_TOTAL`) | change in MRD level per allele | log odds ratio per allele | log hazard ratio per allele |
| SE | `SE_*`, the model's; `SE_P_*`, the SE that agrees with the corrected p (what MR-MEGA and the pooled file use) | the same | the same |
| p of each 1-df test | GENESIS's normal p; the saddlepoint only if the simulations show the four-level score needs it | fastSPA with relatives in its variance, GENESIS's `Score.SPA` construction (runs today) | the saddlepoint given local ancestry (runs today), widened for relatives (new) |
| joint p (A) | Cauchy combination of the corrected per-background p's (question 1) | the same | the same |
| effect sizes to publish (A: a counted p below 1e-5; B: each MR-MEGA lead) | GENESIS refit with the SNP in the model | the same: odds ratios, 95 % CI | coxme refit: hazard ratios, 95 % CI (A per background, B per stratum) |

**False-positive control, the same rules for every trait.** One correction per p-value, never layered. A test runs
from 10 copies of the allele (on that background in A, in the stratum in B) and counts as a possible hit from 20 copies
and, for MRD, EFS and OS, at least one expected case or event among the carriers. "Adequate but not overly
conservative" is a number that the null simulations must meet before anything is switched on (section 3): between 0.7
and 1.3 times the expected false positives at p < 1e-4 in every copy-count bin of every background, 0.5-1.5 times at
1e-5 (the proof criterion of 30 Nov) and 0.4-1.8 times at 1e-6. Too few false positives fails exactly as too many does.

**What is new.** For time to event: coxme's variance inside the scan (`coxme_ops`, which makes survival betas and SEs
right with relatives), the relatives widening of the saddlepoint (per background in A, on the total dose in B), and
the coxme refits. For every trait: the Cauchy joint p, a heterogeneity p consistent with the corrected p's, and the
GENESIS refits at the hits. Everything else runs today. Simulations first (phase 1), then the build: phases 1-4 are
about one to two and a half months of one developer, and phase 5, only if the simulations call for it, one to three
months more (sections 10-11).

**Your decisions stand** (section 5): the automatic relatives rule at second degree, SPAGRM as an optional setting,
SPACox as the sensitivity setting, fastSPA for MRD, MAC 10, the counting floor, the SE that agrees with the p, and lead
SNPs at 1e-5 with the study-cohort check. This revision withdraws the first version's proposals that would have changed
them. One decision would change: the joint p (question 1).

---

## 1. Analysis A: the ancestry-specific scan

**Tractor-Mix, GENESIS-like, extended to time to event.** Your words map onto the plan as follows.
- *"use tractor mix"*: the per-background test is Tractor-Mix's conditional analysis, the score test of each
  background's dose given local ancestry, from a mixed-model null fitted once. Our code computes exactly its statistic
  (A.3); phase 1 checks it against Tractor-Mix's own code.
- *"for a genesis like analysis"*: the null is GENESIS's `fitNullModel` (the same linear and logistic mixed models that
  Tractor-Mix fits with GMMAT), and the estimate follows GENESIS's single-variant convention, `Est = Score /
  Var(Score)`, per background.
- *"a time to event extension for it"*: the same statistic from the Cox model with a kinship frailty (coxme), through
  `coxme_ops` (A.2), corrected by the retrospective saddlepoint given local ancestry (runs today) widened for relatives
  (new), with coxme refits at the hits for the hazard ratios.
- *"ancestry specific beta for each variant"*: every SNP gets `BETA_<anc>`, `SE_<anc>`, `SE_P_<anc>` and `P_<anc>`, for
  every trait, survival included: the one-step estimate genome-wide, the exact refit at the hits (section 8).

Rows marked *exists* run today; *build* is new code from published pieces; *new* is the one unpublished piece.

| | MRD level (quantitative) | MRD (binary) | EFS, OS (time to event) |
|---|---|---|---|
| who is in it | everyone in the analysis, relatives included (as today) | `BINARY_RELATEDNESS=auto` (2 Dec): the unrelated set when at most 5 % of the analysis's candidates leave it, else everyone | `SURVIVAL_RELATEDNESS=auto` (1-2 Dec): the same switch |
| null model, fitted once without the SNP | GENESIS linear mixed model with the GRM (*exists*) | GENESIS logistic model (unrelated set) or logistic mixed model with the GRM (*exists*) | `coxph` (unrelated set) or `coxme` with the kinship frailty (*exists*); the study as Cox strata (1 Dec) |
| what the scan takes from the null | residuals and projection, `genesis_ops` (*exists*) | the same (*exists*) | `cox_ops` (*exists*); `coxme_ops` on the frailty branch (*build*, A.2) |
| model per SNP | covariates + LA_1..LA_{k−1} + Dose_1..Dose_k (Tractor) | the same | the same |
| per-background test | the conditional score test, one code path: Tractor-Mix's conditional test (*exists*) | the same | the same |
| its p | the normal p, as decided 30 Nov (*exists*); the retrospective saddlepoint only if phase 1 shows the four-level score needs it (*exists* for survival; a switch here) | fastSPA, rescaled to the mixed-model variance on the GRM branch: SAIGE's construction, as in GENESIS's `Score.SPA` (*exists*) | the retrospective saddlepoint given local ancestry, SPAmix_local's construction, conditional on each background's allele count (*exists*) |
| relatives in that p | in the mixed model's variance (*exists*); the variance ratio if the saddlepoint is switched on (*new*) | in the mixed-model variance the saddlepoint is rescaled to (*exists*) | the variance ratio from the related pairs, background by background (*new*, section 7.2, A.4) |
| joint p ("any background?") | Cauchy combination of the corrected per-background p's (*exists* as `P_JOINT_ACAT`; it becomes `P_JOINT` if question 1 is yes) | the same | the same |
| heterogeneity p | Wald test of the contrasts with the p-consistent covariance (*build*, A.5) | the same | the same |
| genome-wide effect sizes | one-step estimate per background, `SE`, `SE_P` (*exists*) | the same | the same; right with relatives once `coxme_ops` is in |
| refit at the hits (the effect sizes to publish) | GENESIS linear mixed model with the terms, Wald (*build*) | GENESIS logistic mixed model with the terms, Wald (*build*); ML or Firth on the unrelated set (*exists*, `joint_refit`) | `coxme` with the terms and the kinship frailty: hazard ratios, 95 % CI, likelihood-ratio joint test (*build*); `coxph` ML or Firth on the unrelated set (*exists*) |
| sensitivity analyses | the unrelated set (*build*: no such arm today) | the other branch of `auto`, `ARM=binary_grm` / `binary_unrelated` (*exists*) | the other branch of `auto`, `ARM=survival_frailty` / `survival_unrelated` (*exists*); SPACox, `SPA_METHOD=empirical` (*exists*); SPAGRM, `ARM=survival_spagrm`, total dose only (*exists*) |
| comparators in phase 1 (not reported) | Tractor-Mix's own code; Tractor on the unrelated set | the same; the retrospective saddlepoint | coxme refits at random SNPs |

Between the null and the refit everything is one code path for all three traits: the same score test, floors, joint
and heterogeneity tests and estimates, so an improvement to the test reaches all three outcomes at once. The 1-df
correction differs by trait as you decided on 30 Nov and 2 Dec, each the one that is valid for its outcome (section 7):
MRD's fastSPA uses each child's own fitted probability; a child's Cox residual has no simple distribution of its own,
which is why SPACox pools all children's residuals, and pooling fails when the hazard depends on ancestry (§7.2), so
survival takes the genotypes as the random part instead. Relatives enter every correction the same way: the
unrelated-sample saddlepoint is evaluated at the statistic rescaled by the ratio of its variance without relatives to
its variance with them (SAIGE's form for MRD, running today; SPAGxE+'s form for survival, per background, new).

**Your four questions of 4 Dec morning, one line each.** "spamix ... or coxme?": both, each in its own job; coxme is
survival's null and refit (the hazard ratios), SPAmix_local's construction its correction (section 4). "we need spa
correction for the time to event?": yes (section 6). "how would we fix skew correction for time to event in the tractor
mix extension?": take the genotypes as the random part given local ancestry, conditional on each background's allele
count, widened for relatives (section 7). "a plan analagous and well though out": sections 0-5.

## 2. Analysis B: the ancestry-stratified traditional GWAS

In plain words: B is the GWAS everyone knows. Each child has one allele count at the SNP (all backgrounds together),
the trait's model has the covariates and the stratum's PCs, it runs separately in each ancestry stratum, and the strata
are then combined. It uses the same null model as A in the same stratum, so it costs one more 1-df test per SNP, and
the adapter already writes it in every table (`BETA_TOTAL`, `SE_TOTAL`, `P_TOTAL`: CP-19; `--assoc_model standard`
writes B alone).

### 2.1 What runs, per trait

| | MRD level | MRD (yes/no) | EFS, OS |
|---|---|---|---|
| null, once per stratum (shared with A) | GENESIS `fitNullModel`, linear mixed model with the GRM, everyone | GENESIS `fitNullModel`: logistic on the unrelated set, or the logistic mixed model with the GRM on everyone (`BINARY_RELATEDNESS=auto`) | `coxph` on the unrelated set, or `coxme` with the kinship frailty on everyone (`SURVIVAL_RELATEDNESS=auto`); study as Cox strata |
| the test | GENESIS's single-variant score test (`assocTestSingle`, `test = "Score"`): its score and variance from the same fitted null, computed by `total_dose_test` with `genesis_ops` | the same on the logistic null | the Cox score of the total dose; its variance from `cox_ops` (unrelated set) or `coxme_ops` (frailty branch, to build) |
| the reported p, `P_TOTAL` | the normal p, `assocTestSingle`'s, as decided 30 Nov; the retrospective saddlepoint only if phase 1 shows it is needed (the normal p then stays in `P_TOTAL_NORMAL`) | fastSPA with the mixed-model variance: `assocTestSingle`'s `test = "Score.SPA"` construction (SAIGE's), as decided 30 Nov and running today | **the blend** (section 2.2): the retrospective saddlepoint on the total dose, each child's allele frequency from local ancestry, conditional on each background's allele count (runs today), widened by the relatives variance ratio (new) |
| beta and SE | `BETA_TOTAL` = Score / Var(Score) (GENESIS's `Est`), MRD-level units per allele; `SE_TOTAL` = 1 / √Var(Score) (`Est.SE`); `SE_P_TOTAL` | the same: log odds ratio per allele | the one-step log hazard ratio per allele (section 2.4) |
| floor | tested from 10 copies in the stratum; `TESTABLE_TOTAL` from 20 | the same, and at least 1 expected case among the carriers | the same, and at least 1 expected event among the carriers |
| across strata | MR-MEGA on `BETA_TOTAL` and `SE_P_TOTAL` (`bin/sumstats_to_mrmega.py`); the descriptive IVW pooled file, weighted by `SE_P_TOTAL` | the same | the same |
| leads | MR-MEGA P < 1e-5 (`LEAD_SNP_P`), counted in every stratum (SP-3); the study-cohort check (refitted in the whole cohort with and without study group; holds with the same direction and P < 0.05) | the same | the same |
| refit at the leads (new) | GENESIS linear mixed model with the total dose, per stratum (Wald) | GENESIS logistic mixed model (Wald): odds ratio with 95 % CI | coxme with the total dose and the kinship frailty, or `coxph` (Firth below `FIRTH_EVENTS_MIN` events) on the unrelated set: hazard ratio with 95 % CI |
| sensitivity | the unrelated set (new arm, as for A) | the other branch of `auto` | the other branch of `auto`; SPAGRM (`ARM=survival_spagrm`, 2 Dec); SPACox (`SPA_METHOD=empirical`, 2 Dec) |

GENESIS is not installed in the test environment, so `assocTestSingle` has never been run against our numbers. Phase 2
adds that comparison on the HPC: `Score`, `Score.SE` and `Est` equal to rounding, and `Score.SPA`'s p equal where both
use the saddlepoint (they may differ slightly where each switches from the normal p). We recommend; say if not.

### 2.2 The time-to-event correction in B: four options, one pick

Inside one stratum two things make a one-frequency correction wrong. **Admixture**: in an admixed stratum children
differ in how many of their copies at a SNP come from each background, so the allele frequency that applies differs from
child to child. **Relatives**: their genotypes are correlated. B's survival correction has to handle both at once.

| option | admixture inside the stratum | relatives | evidence | verdict |
|---|---|---|---|---|
| SPAGRM (Xu et al. 2025): each family's exact joint genotype distribution, one allele frequency per variant | no: one frequency for everyone; its authors: "We plan to incorporate global genetic PCs and local ancestry information" | yes, exactly | conservative for low-frequency variants in our families: 0.45-0.70 at 1e-4 (§10.3), below section 3's lower bound; gives a p only | the optional arm you asked for (2 Dec) and a phase 1 comparator; not primary |
| SPAmix (Ma et al. 2025), each child's frequency from global PCs | yes, from PCs | no: "only unrelated individuals can be analyzed" | not run here | its idea, each child's own frequency, is taken, from local ancestry; PCs only as the fallback for one-background strata |
| **the blend**: the retrospective saddlepoint on the total dose, each child's frequency from local ancestry, conditional on each background's allele count, widened by the relatives variance ratio | yes, child by child at the SNP (runs today) | yes: the ratio from the related pairs' IBD probabilities and shared backgrounds (new; the same function as A's) | admixed, unrelated, within the floor: 0.88 at 1e-4 (23 of 26 expected; §7.5's recheck); one background, unrelated: 1.10 at 1e-4 and 1.18 at 1e-5 (§7.4); frailty null without the ratio: 0.75-1.05 at 1e-4 (§10.3) | **picked** |
| anything better in the literature | | | PubMed, searched 4 Dec: nothing combines admixture, relatives and a saddlepoint for time to event (Appendix B) | none |

The quotations in the table are from the papers' full texts, according to PubMed: SPAGRM,
[10.1038/s41467-025-56669-1](https://doi.org/10.1038/s41467-025-56669-1); SPAmix,
[10.1186/s13059-025-03827-9](https://doi.org/10.1186/s13059-025-03827-9).

**Why the blend.** It is the only option that handles both at once. It is A's correction with the coefficient set to 1
on every background, so A and B share one function and one set of checks. With one background it reduces exactly to
published methods (with relatives, SPAGxE+'s variance ratio and SPAGRM's variance), so in a one-background stratum B is
a published method. And it comes with the one-step beta and the SE that agrees with its p, which MR-MEGA needs.

**In plain words.** The correction treats each child's genotype as the random part. A child's chance of carrying the
allele is set by where their two copies of that stretch of DNA come from: two copies from one background give that
background's frequency, one copy from each of two backgrounds the average of their two. The frequency of each
background is estimated in the stratum, and the calculation is made given how many copies of the allele each background
carries there, which is what keeps it from being too conservative (section 3.3). Relatives carry copies of the same DNA,
so the spread of the statistic is widened by how much the related pairs share, from their IBD probabilities and their
local ancestry at the SNP.

**Also weighed, and set aside.** According to PubMed, WtCoxG (Li et al. 2025,
[10.1038/s43588-025-00864-z](https://doi.org/10.1038/s43588-025-00864-z)) is a Cox test with a saddlepoint for biobanks
that over-sample cases, which gains power from external allele frequencies: it needs a reference whose frequencies
match the people analysed, which no panel does here background by background, and it takes one frequency and no local
ancestry. (Its weights correct for sampling on the outcome. We have no indication that any of the four studies sampled
children by their outcome; if one did, say so, because that would matter for every Cox model here, not only this
choice.) GATE (Dey et al. 2022) is a frailty-model test whose saddlepoint pools the residuals as SPACox does (fails
when the hazard depends on ancestry, §7.2); we take its variance (A.2), computed exactly.

**In a stratum with one background** (B-01: no hapcount file, two haplotypes of that background for every child) the
frequency is one number, and the blend is SPAGxE+'s construction for one genotype, made conditional on the allele
count. Structure inside such a stratum (two source populations, say) would break the one frequency; phase 1 simulates
it, and SPAmix's PC-based frequencies are the fallback, built only if phase 1 needs them.

**Relatives in two strata.** A related pair split between two strata makes those strata's results slightly dependent,
which the meta-analyses ignore. You expected most relatives to share a stratum (1 Dec); the run record will count the
pairs above kinship 0.0442 that are split between strata (phase 4). We recommend; say if not.

### 2.3 How B shares code with A

- **One null per stratum and trait** serves both, fitted once (`genesis_ops`, `cox_ops`, and `coxme_ops` once built).
- **The test**: `total_dose_test` (model:187-198) is the conditional test with one column and no local-ancestry part;
  with one background `BETA_TOTAL` = `BETA_<anc>` and `P_JOINT` = `P_<anc>` (B-01, `docs/WORKFLOW.md` section 3).
- **The correction**: `spa_p1` with c ≡ 1 on every background (model:653), the function A's per-background tests call.
  The relatives ratio is one function, called by A with the conditional test's coefficients and by B with c ≡ 1.
- **The SE and the flags**: `se_from_p`, `testable_flag` and `carrier_events` (model:164-185, 437-447), shared.
- **After the strata** (CP-19, CP-20): `bin/sumstats_to_mrmega.py` gives MR-MEGA `BETA_TOTAL` and `SE_P_TOTAL`; STEP 2b
  (`slurm/submit_mrmega.sh`) runs MR-MEGA with min(K − 2, `MRMEGA_PCS` = 3) axes of genetic variation, K the strata
  with results (with two strata, a fixed-effect meta-analysis, and it says so); `bin/meta_analyze_strata.R` writes the
  pooled file; `bin/mrmega_lead_snps.sh` lists the leads (SP-3); `bin/lead_snp_comparison.sh` runs the study-cohort
  check. None of them changes. (The Nextflow route's MR-MEGA module does not follow them today: it reads the tables
  without `bin/sumstats_to_mrmega.py`, so without `SE_P_TOTAL`, and uses 4 axes whatever K is. You asked on 1 Dec that
  Nextflow mirror the SLURM route; that fix is separate from this plan.)
- **New code for B alone**: none. Its refits are the refit driver's total-dose mode (phase 3, shared with A).

### 2.4 What B writes per variant, for time to event

| where | columns | what they are |
|---|---|---|
| each stratum's table | `BETA_TOTAL` | the one-step log hazard ratio per ALT allele, U / V, from the stratum's null: `coxph` on the unrelated set; coxme through `coxme_ops` on the frailty branch (today's frailty route gives estimates about 4-11 % too small, section 8) |
| | `SE_TOTAL`, `SE_P_TOTAL` | the model SE, 1 / √V; the SE that agrees with `P_TOTAL`, \|`BETA_TOTAL`\| / Φ⁻¹(1 − `P_TOTAL` / 2) (SP-4), which is MR-MEGA's and the pooled file's SE |
| | `P_TOTAL`, `P_TOTAL_NORMAL` | the blend's p, the p of record; the normal p, a diagnostic |
| | `TESTABLE_TOTAL`, `EV_CARRIER_TOTAL`, `MAC_STRATUM`, `EAF`, `N` | the floor flag; events observed among the minor-allele carriers; copies, frequency and children in the stratum |
| across strata | MR-MEGA's association p and heterogeneity p's; the pooled file's IVW log hazard ratio and SE | the cross-ancestry test (leads at P < 1e-5); a descriptive summary |
| at the screened variants (built 10 Dec 2026; these names replace the proposed `REFIT_BETA_TOTAL`, `REFIT_HR_TOTAL`) | `BETA_TOTAL_EXACT`, `SE_TOTAL_EXACT`, `P_TOTAL_EXACT`, `P_PH_TOTAL`, `REFIT_METHOD`, per stratum; the hazard ratio and its 95 % CI are `exp()` of `BETA ± 1.96 SE`, no column of their own | coxme with the total dose and the kinship frailty on the frailty branch; `coxph`, Firth below `FIRTH_EVENTS_MIN` events, on the unrelated set |
| study-cohort check | as today | the lead refitted in the whole cohort with and without study group; it holds with the same direction and P < 0.05 |

MRD level and MRD write the same columns, with the effect per allele in MRD-level units or as a log odds ratio.

## 3. "Adequate but not overly conservative", in numbers

Your aim, 30 Nov: "false type 1 error control while maintinaing power and not being overly conservative either".
A correction is **adequate** when it gives no more false positives than its p-values promise, and **not overly
conservative** when it gives no fewer: fewer false positives than promised means real signals missed. Both are
measured the same way, in null simulations: outcomes with no SNP effect, simulated on admixed families (phase 1), run
through the pipeline's own code. For each threshold α, the number of p-values below α divided by the number expected
(O/E) should be 1. Counts are random, so "1" means "inside a band that a correct method lands in by chance at least
95 % of the time". The pass rates below come from the Poisson distribution of the count.

### 3.1 The target

| α | measured | false positives expected (tests needed) | band for O/E | a correct method passes | a wrong one passes |
|---|---|---|---|---|---|
| 1e-4 | in each MAC bin of each background (and of the total dose), per trait type and relatives route | 50 (500,000 per bin) | 0.7-1.3 | 97 % | 1.5 × too liberal: 14 %; 2 × too conservative: 3 % |
| 1e-5 | pooled over the counted tests at allele frequencies 0.5-5 %, per trait type: the proof criterion of 30 Nov | 20 (2 million) | 0.5-1.5 | 98 % | 2 × too liberal: 6 % |
| 1e-6 | pooled over all counted tests, per trait type | 10 (10 million) | 0.4-1.8 | 98 % | 2.5 × too liberal: 9 %; 3 ×: 1 % |

- **Which p-values**: every reported column with `TESTABLE = 1`: `P_<anc>`, `P_TOTAL`, `P_JOINT` (binned by its
  smallest tested background), `P_HET`.
- **MAC bins**: 20-49, 50-199, 200 and above (the counted tests). MAC 10-19 (tested, flagged) is reported beside them,
  not required.
- **Trait types and routes**: as phase 1 simulates them (section 11): the four-level score, also with a spread that
  differs by ancestry; binary at 10 % and 25 % cases; survival at 6 %, 12 % and 20 % events; the unrelated set, and
  everyone with the GRM.
- **Not costing power**: from MAC 200 the corrected p must agree with the normal p (correlation of −log₁₀ p at least
  0.99; §7.7 found 0.997 at MAF 0.3).
- **Why these thresholds**: 1e-4 is the smallest at which every bin can be measured; per bin at 1e-6 would need 50
  million tests per bin, so the far tail is pooled. The genome-wide 5e-8 cannot be counted in a simulation of any
  feasible size; it rests on the 1e-6 check and on the saddlepoint itself, and a hit near it with MAC below 50 gets its
  refit beside it.
- **The rule that goes with it**: a correction is switched on, or a trait's correction changed, only when it meets the
  target; one that fails stays off and is reported as failing (question 2).

### 3.2 The floors: tested, flagged, dropped

| copies of the minor allele on a background (A) or in the stratum (B) | what happens | why (§7.4: survival, unrelated) |
|---|---|---|
| fewer than 10 (`MAC_MIN`, agreed 30 Nov) | not tested: that background's columns are NA, the other backgrounds are still tested; under 10 in the whole stratum the variant is not tested there | MAC 1-9: 1.2-6.2 × at 1e-4, 3.3-49 × at 1e-5 |
| 10-19 | tested and reported, flagged `TESTABLE = 0`: never a hit, a lead or a refit; the p is not changed (SP-3, 1 Dec) | MAC 10-14: 1.10 at 1e-4, but 2.9 × at 1e-5 |
| 20 or more, with fewer than 1 expected event or case among the carriers (`VALID_EVENTS_MIN`) | tested, flagged `TESTABLE = 0` | below 0.5 expected events: 6.4 × at 1e-4 |
| 20 or more, with at least 1 expected event or case | counted, `TESTABLE = 1` | 1.10 at 1e-4, 1.18 at 1e-5 |

- The joint p counts only when every tested background counts, and a pooled estimate only when every stratum in it
  does (SP-3). You were unsure on 2 Dec; we recommend keeping it, because one background with very few carriers could
  otherwise make a joint p look significant by chance; say if not.
- MRD level has no events, so its flag is copies only, and its leads are not filtered by the flag today. We recommend
  filtering them the same way once phase 1 has measured the four-level score; say if not.
- Upstream, the GWAS input holds variants with a frequency of at least 1 % and 10 copies in at least one ancestry group
  (`genotypes/cohort.hardcall.maf01`), with multi-allelic sites out (4 Dec).

**What the floors mean as allele frequencies.** They are set in copies, not frequency, because the copies decide
whether a test is valid. On a background that holds a share s of the haplotypes of n children, 10 copies is a frequency
of 10 / (2ns) and 20 copies one of 20 / (2ns):

| children in the analysis | share of the background | tested from a frequency of | counted from |
|---|---|---|---|
| 500 | 0.40 | 2.5 % | 5 % |
| 1,000 | 0.40 | 1.25 % | 2.5 % |
| 2,000 | 0.40 | 0.63 % | 1.25 % |
| 1,000 | 0.10 (a minor background, as AFR was in our three-way simulation) | 5 % | 10 % |
| 1,000 | 1 (B, or a one-background stratum) | 0.5 % | 1 % |

The expected-events condition binds only when fewer than 5 % of the children have the event: at 20 copies and 7 %
deaths about 1.4 deaths are expected among the carriers, at 4 % only 0.8, counted from about 25 copies.

### 3.3 Too conservative or too liberal: the known causes, and how the plan avoids each

**Too conservative** (fewer false positives than promised, so power is lost):
- *SPAGRM-type* (each family's exact genotype distribution with one allele frequency): 0.45-0.70 at 1e-4 for
  low-frequency variants in our families (§10.3), below the band. The plan takes its variance, not its distribution;
  SPAGRM stays the optional arm.
- *fastSPA-type* (SAIGE's, as in GENESIS's `Score.SPA`): calibrated at 1e-4 and 1e-5 from MAC 10 (0.97 and 0.93), but
  0 false positives where 4.1 were expected at 1e-6 (§7.4), which a correct method shows 1.7 % of the time: possibly
  conservative in the far tail. With relatives, on the GRM null, it gave 0.70 at 1e-4 in two of three scenarios
  (20 expected each) and 0.80-0.95 at 1e-3 (§11.3): at the band's lower edge. Phase 1's 1e-6 row (10 expected) and
  its family scenarios decide; MRD moves to the retrospective saddlepoint only if fastSPA fails the band and the
  retrospective one passes.
- *Variance-ratio inflation*: one variance ratio, estimated on common variants and applied to rare ones, misstates their
  variance. According to PubMed's full text of SAIGE-GENE (Zhou et al. 2020,
  [10.1038/s41588-020-0621-6](https://doi.org/10.1038/s41588-020-0621-6)), the ratio varies by MAC for extremely rare
  variants, so SAIGE-GENE estimates it separately by MAC category; GATE uses one ratio. The plan's ratio is computed per
  variant and background from the related pairs that share that background: exactly 1 where none does, never a blanket.
- *The unconditional plug-in* (SPAmix_local as published, the background's frequency estimated and plugged in): 0.18
  at 1e-4 with 30 % events and MAF 0.5 % (§7.2). The plan conditions on each background's allele count (runs today).
- *Layering*: correcting one p twice (a saddlepoint, then a genome-wide inflation factor; or the larger of two p's).
  Never: one method per p (your 30 Nov condition, "as long as it doesnt overcorrect by layering approaches"); the refit
  is shown beside the scan's p, never combined (1 Dec); flags never change a p; the Cauchy combination takes p-values
  that are already corrected and adds no correction of its own.

**Too liberal** (more false positives than promised):
- *The normal p with few carriers*: 7.5-50 × at 1e-4 for survival in section 6's examples. Every 1-df test of MRD,
  EFS and OS gets its saddlepoint.
- *Relatives treated as strangers*: 1.18-1.26 at 1e-3 for Cox on everyone with the unrelated-sample saddlepoint
  (§10.3). The frailty null, with the relatives ratio on top.
- *The k-df joint score test*: 4-50 × at 1e-4 (§7.6), and uncorrected on a GRM null (MRD: 2.0-7.5 ×, §11.3). Replaced
  by the Cauchy combination (question 1).
- *SPACox's pooled residuals when the hazard depends on ancestry*: 1.42 or 0.50 at 1e-4 (§7.2). The sensitivity
  setting only, as decided.
- *Below the floor*: flagged, never counted.

### 3.4 Where today's code stands against the target

On unrelated people, by MAC alone (§7.4): survival's retrospective saddlepoint gives 1.13 at 1e-4 for MAC 20-49 and
1.06 from 50, 1.18 at 1e-5 among the counted tests, and 0.51 at 1e-6 (1 of 1.9 expected: too few to judge); MRD's
fastSPA gives 0.89 and 0.96 at 1e-4, 0.97 at 1e-5 and 0 of 3.0 at 1e-6. In three-way admixed children (§7.5) each
per-background cell holds 1.5-5 expected false positives at 1e-4, too few to judge against the band; the total dose
within the floor gave 0.88 (23 of 26 expected). With relatives only the total dose has been measured, with 20 expected
per cell at 1e-4: survival's frailty null with today's saddlepoint 0.75-1.05 (§10.3), MRD's fastSPA on the GRM null
0.70-1.00 (§11.3); both within chance of 1, both near the band's lower edge. Not measured anywhere: the
per-background tests with relatives, MRD level, the 1e-6 row at the size it needs, and the per-bin counts of 3.1.
Phase 1 measures all of them before anything is built.

## 4. What we take from each method

As you put it on 1 Dec: "we want to be using the portions of genesis that do well with admixed or related individuals
to get all the benefits while taking what we need from our adapted extensions". No published method does either
analysis; each contributes a piece. A = GENESIS's null (coxme's for survival) +
Tractor's model + Tractor-Mix's statistic + SPAmix_local's correction made conditional + SPAGxE+'s relatives device,
made per background + ACAT's combination + GENESIS and coxme refits at the hits. B = the same null + GENESIS's
single-variant test + (survival) the same correction on the total dose + MR-MEGA.

| method | what we take | what we do not take | why |
|---|---|---|---|
| GENESIS (Gogarten et al. 2019) | `fitNullModel`: the linear and logistic mixed models with the kinship matrix (and without it on the unrelated set), fitted once per analysis; the single-variant score test and `Est = Score / Var(Score)` for every 1-df test; `Score.SPA`'s construction for MRD; B for MRD level and MRD is its `assocTestSingle`, computed by our code from its null; PC-AiR and PC-Relate upstream | `assocTestSingle` as the engine | it has no local-ancestry terms and no time-to-event model; our code adds both on its null |
| Tractor (Atkinson et al. 2021) | the model: local-ancestry counts and one dose per background; its per-background and joint hypotheses | a regression fit per SNP genome-wide | unrelated people only, no small-count correction; the score test gives the same hypotheses from one fit, with exact refits at the hits |
| Tractor-Mix (Tan et al. 2026) | its conditional score test with a mixed-model null, which is A's per-background test exactly (A.3); its score-based estimates; its own code as the phase 1 comparator | its GMMAT null; its unconditional default; its normal p | GENESIS fits the same models; the unconditional estimates do not mean "the effect on this background given local ancestry"; it has no saddlepoint ("could be implemented in the future") and no time to event |
| SPAmix (Ma et al. 2025) | the retrospective idea: genotypes random, residuals fixed, each child with its own allele frequency; SPAmix_CCT's Cauchy combination of per-background p's | PC-based frequencies (the fallback for one-background strata only); the total-dose p inside the combination | local ancestry gives the frequency at the SNP itself; the joint p should test Tractor's hypothesis only; SPAmix handles unrelated people only |
| SPAmix_local (Ma et al. 2025) | the per-background binomial distribution given local ancestry: survival's correction in A and B (runs today) | its plug-in of the estimated background frequency | conservative for rare variants (0.18, §7.2): we condition on the allele count |
| SPAGRM (Xu et al. 2025) | the related pairs' IBD probabilities (`getPairwiseIBD`); its variance, to which our ratio reduces with one background; the optional arm (2 Dec) and a comparator | its exact family distribution as the primary correction | one allele frequency, no per-background form; 0.45-0.70 at 1e-4 for rare variants in our families |
| SPAGxE+ (Ma et al. 2025) | its way of keeping relatives in a retrospective saddlepoint, the unrelated-sample saddlepoint at the statistic scaled by σ̂_UR / σ̂_GRM, here made per background | its gene-environment tests | we test main effects |
| coxme (Pankratz, de Andrade and Therneau 2005; the coxme package) | the Cox model with a kinship frailty: survival's null on the GRM branch, fitted once, and the refit at the hits (hazard ratios, 95 % CI, likelihood-ratio joint test) | a fit per SNP genome-wide | seconds to a minute per fit (our estimate) times millions of SNPs |
| GATE (Dey et al. 2022) | its frailty-model score variance (its Q̂ is our P, A.2), computed exactly | its single variance ratio; its pooled-residual saddlepoint | the ratio misstates rare variants' variance (3.3); pooled residuals fail when the hazard depends on ancestry |
| SPACox (Bi et al. 2020) | the sensitivity setting `SPA_METHOD=empirical` (2 Dec) | as the primary correction | 1.42 or 0.50 at 1e-4 when the hazard depends on ancestry (§7.2) |
| SAIGE, SAIGE-GENE (Zhou et al. 2018, 2020) | SAIGE's saddlepoint with relatives for MRD (rescaled to the mixed-model variance); SAIGE-GENE's p-consistent covariance for `P_HET` | genome-wide variance ratios | the ratio varies by MAC for rare variants (3.3); ours is per variant |
| ACAT (Liu et al. 2019) | the Cauchy combination of the corrected per-background p's as `P_JOINT` (question 1) | weights other than equal; the total-dose p inside the combination | equal weights give every tested background the same say; the total dose has its own column |
| MR-MEGA (Mägi et al. 2017) | B's meta-analysis across strata, with axes of genetic variation between the strata (CP-20) | env-MR-MEGA (replaced by the study-cohort arm, 17 Nov) | with four studies there are too few points to estimate a study-era effect |
| WtCoxG (Li et al. 2025) | nothing | all of it | built for biobanks that over-sample cases, with external allele frequencies, which no panel gives here background by background; one frequency, no local ancestry |

Every paper in the table is in Appendix B with its DOI, according to PubMed; the quotations are from the full texts
read there (GENESIS's and coxme's package documentation is listed as such).

## 5. Decisions already made (do not reopen)

Your GWAS decisions of the last weeks, from your own messages in this project's sessions. Dates are as the repository
records them where it does (config, `docs/methods/SPA_CORRECTION.md`), else the day of your message; quotation marks
mark your words. "Kept" means this plan follows the decision as it is.

| date | decision | in this plan |
|---|---|---|
| 10 Nov | the smallest stratum analysed: 50 (`MIN_STRATUM_N`) | kept |
| 17 Nov | this study's settings: the four studies and the four traits (config:1-3) | kept |
| 17 Nov | the study-cohort sensitivity arm replaces env-MR-MEGA (on 1 Dec: "right! agreed") | kept: B's leads go through it |
| 18 Nov | lead SNPs at MR-MEGA P < 1e-5, then the study-group check (same direction, P < 0.05): "agreed" | kept; the refits of A and B use the same 1e-5 |
| 18 Nov | cytogenetic risk with favorable as reference, unknown coded neutral ("yes"); the end-of-induction MRD timepoints (COG day 29, St. Jude day 46, REDIAL day 29) | kept |
| 30 Nov | GW-11: Cox on unrelated people if relatives are few, coxme as the sensitivity analysis: "agreed" | kept, as `auto` (1-2 Dec, below) |
| 30 Nov | GW-8: a fixed-effect pooled file, descriptive: "we can do that" | kept: B's pooled file |
| 30 Nov | LS-1, LS-2: the lead-SNP table keeps "without study group" as its baseline and lists every MR-MEGA lead: "agree to both" | kept |
| 30 Nov | "Mac floor 10 is what we agreed upon" | kept: every test runs from 10 copies |
| 30 Nov | binary traits corrected as GENESIS's `Score.SPA` does; MRD level on the normal p, with a saddlepoint optional for skewed traits (as proposed; your reply: "we should double check we are doing this soundly with some lit review") | kept: fastSPA for MRD; MRD level's saddlepoint only if phase 1 shows the four-level score needs it. The first version of this note moved both to the retrospective saddlepoint by default: **withdrawn** |
| 30 Nov | the correction plan "1 + 2 + 4, with 3 as a cross-check" (1: a saddlepoint on every 1-df test; 2: the joint test refitted below 1e-4; 3: the Cauchy combination as a cross-check; 4: the validity floor): "I think I agree with this as long as it doesnt overcorrect by layering approaches" | 1 and 4 kept, and the no-layering condition is section 3.3's rule. **2 and 3 would change**: the Cauchy combination becomes `P_JOINT`, the refit is shown beside it at the hits: **question 1** |
| 30 Nov | the proof, as proposed and not changed since: null simulations with O/E ≈ 1 at P < 1e-5 for allele frequencies of 0.5-5 %; your aim the same day, "false type 1 error control while maintinaing power and not being overly conservative either" | kept, and made numeric: section 3.1 |
| 1 Dec | the study term: Cox strata by study as the main model, the study cohort as a sensitivity arm; small studies merged by overlap (how overlap is measured: 2 Dec) | kept: the coxme null keeps the strata |
| 1 Dec | heterozygosity: robust \|z\| > 4 out of the primary GWAS, 3-4 reviewed, a sensitivity analysis with everyone ("okay agreed", "I think so") | kept (an input, not a test) |
| 1 Dec | a Firth refit of the top hits shown next to the saddlepoint result as a check, never combined: "okay" | kept and extended: with relatives the refit is GENESIS's or coxme's |
| 1 Dec | SP-3: "keep testing from 10, but count a survival hit only when it passes that flag": "agreed" | kept, for MRD as well (as the lead lists already do) |
| 1 Dec | SP-4: an SE consistent with the corrected p for the meta-analyses: "I think this seems reasonable" | kept: `SE_P_*` |
| 1 Dec | relatives: the unrelated set only when relatives are few, otherwise "the related matrix (grm) as genesis uses"; "excluding second degree is close enough" (0.0884); one unrelated set per subset; ties broken by a random pick; GxG and PRS use the primary model's cohort; the Nextflow route mirrors the SLURM one, "including our decisions about related" | kept. The first version proposed 0.0442 for everything and one rule in place of `auto`: **withdrawn**. 0.0442 only lists the related pairs the correction counts (section 9; we recommend, say if not) |
| 1 Dec | coxme as GENESIS's time-to-event counterpart: "we want to be using the portions of genesis that do well with admixed or related individuals" | kept: coxme is the survival null and refit |
| 1-2 Dec | `auto`, your rule of 1 Dec ("only for if the number of related is below a certain threshold in relation to the size of the test cohort"): the unrelated set when at most 5 % of the candidates leave it, else coxme; "okay" | kept |
| 2 Dec | SPAGRM "as an optional setting" | kept: `SURVIVAL_RELATEDNESS=spagrm`, and a phase 1 comparator |
| 2 Dec | the retrospective saddlepoint as survival's primary correction, SPACox as sensitivity (your question then, "you are meaning the spa-mix ...": yes, SPAmix_local's construction) | kept. The first version made SPACox a comparator only: **withdrawn** |
| 2 Dec | MRD follows the survival rule (`BINARY_RELATEDNESS=auto`), to be "analagous to the methods" | kept |
| 2 Dec | heterozygosity outliers out of the unrelated-set choice, GxG and PRS; AALL0331 grouped with AALL0232; a study-periods table for the smoke runs | kept (inputs) |
| 2 Dec | the joint and pooled flags ("hmm unsure") and the SE fallback (unsure) | open since; we recommend keeping both (3.2, section 8); say if not |
| 4 Dec | RFMix v2 as the default local-ancestry caller, FLARE as an option; multi-allelic sites out of the GWAS set | kept: A's and B's local ancestry is RFMix's once steps 0b-0d read it (open work: they build from FLARE today, CP-16) |
| 4 Dec | "analogously across phentoypic traits ... and keep as much genesis like as possible" (on: MRD follows survival; MRD level stays on the GENESIS mixed model) | kept: one scan, one null per trait from GENESIS or its Cox counterpart, and the same floors, joint test and calibration target for all three; MRD level stays on the GENESIS mixed model and gains the unrelated set as its sensitivity analysis, as MRD and survival have (we recommend; say if not) |
| 4 Dec | the requirements quoted at the top | this note |

**Where this plan departs from a decision**: only the joint p (question 1). **Where the first version of this note
departed, now withdrawn**: retiring `auto`, one kinship threshold (0.0442) for everything, SPACox as a comparator only,
and the retrospective saddlepoint for MRD and MRD level by default.

---

## 6. Does time to event need the saddlepoint correction here?

**Yes, for every 1-df survival test (each background, and the total dose), and the joint test inherits it.**

**Why the normal curve fails.** A SNP's survival score adds up, over children, the copies each carries times that
child's martingale residual: a child with an event counts about +1, a child followed without an event a small negative
amount. With few events the residuals are lopsided (a few large positive values, many small negative ones). With few
carriers the score is a sum of a handful of such terms, so its distribution is lopsided too, and its tail is not the
normal curve's (`docs/methods/SPA_CORRECTION.md` §1). The saddlepoint approximation computes that tail from the
distribution itself.

**How many events.** This study's children come from four treatment studies (COG P9900, COG AALL0232/0331, St. Jude
Total XV, REDIAL; config:2-3). Published results, according to PubMed, from one of them (Pui et al. 2009,
[10.1056/NEJMoa0900386](https://doi.org/10.1056/NEJMoa0900386)) and from the Children's Oncology Group in the years of
COG P9900 (Hunger et al. 2012, [10.1200/JCO.2011.37.8018](https://doi.org/10.1200/JCO.2011.37.8018)), to be replaced
by the study's own counts per analysis (question 3):

| source | patients | 5-year event-free survival | 5-year overall survival |
|---|---|---|---|
| St. Jude Total XV (Pui et al. 2009), this study's `SJ_TXV` | 498 | 85.6 % (about 14 % with an event) | 93.5 % (6.5 % died) |
| Children's Oncology Group trials, children enrolled 2000-2005 (Hunger et al. 2012) | 21,626 enrolled 1990-2005 in all | not given in the abstract | 90.4 % (about 10 % died) |

So about 10-15 % of the children have an EFS event and 6-10 % die: heavy censoring, the regime of SPACox and of most
of our own simulations (8-10 % events).

**How many copies per background.** The GWAS input holds every variant with a frequency of at least 1 % and 10 copies
in at least one ancestry group (`genotypes/cohort.hardcall.maf01`, `docs/HANDOFF_CONTRACT.md`), so within one analysis,
and on one background, many are rarer than that. The test of one background uses only the copies on that background.
For illustration, a background that makes up 40 % of an analysis's haplotypes at the SNP (question 3 asks for the real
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
Most tested per-background SNPs at frequencies of 1-5 % therefore rest on 1-10 events among their carriers.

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

According to PubMed, SPACox's authors found the same of existing Cox tools ("not accurate when testing low-frequency
and rare variants"), and their saddlepoint controlled type I error "regardless of minor allele frequencies" (Bi et al.
2020, [10.1016/j.ajhg.2020.06.003](https://doi.org/10.1016/j.ajhg.2020.06.003)).

**The other two outcomes.** MRD (yes/no) has the same problem with cases in place of events; fastSPA corrects it today
(§7.3). MRD level is a four-level score tested as a linear trend, not a normal outcome, and if its spread differs by
ancestry a test that assumes one spread is miscalibrated per background: in SPAmix's simulations Tractor was inflated
for the background with the larger variance and deflated for the other, while SPAmix_local held (Ma et al. 2025).
Whether MRD level needs the saddlepoint is phase 1's to measure against section 3.

## 7. The skew correction for the Tractor-style test

### 7.1 One background, unrelated people: the construction, checked

**The construction.** Given local ancestry, the allele count on background k of child i is
G_ik ~ Binomial(h_ik, q_k), where h_ik is the number of the child's haplotypes on background k at the SNP (0, 1 or 2)
and q_k the background's allele frequency. The score Σ_i (G_ik − h_ik q_k) R_i, with R the null model's residuals
(martingale residuals for survival), then has a closed-form cumulant generating function (CGF),
Σ_i h_ik log(1 − q_k + q_k e^{t R_i}) centred, from which the saddlepoint gives the tail. **This is correct, and it is
SPAmix_local exactly** (Ma et al. 2025, Methods: mean q^(k) Σ R_i h_i^(k), variance Σ R_i² h_i^(k) q^(k)(1 − q^(k)),
CGF Σ_i log M(R_i t) with M(t) = (1 − q + q e^t)^{h_i}, and q̂^(k) = Σ G / Σ h). It needs nothing from the outcome
model except the residuals, so it serves quantitative, binary and survival outcomes alike, and the null model's
variance does not enter the p-value (which is why it stayed valid on today's frailty route, section 12.2).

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
   with c = 1 on one background and 0 on the others; B's total dose is the case c = 1 on every background.

### 7.2 Relatives

Relatives share stretches of DNA, so their allele counts are correlated. A pair sharing one haplotype identical by
descent (IBD) at the SNP carries the same allele on it, and **a shared haplotype has the same ancestral background in
both people**, so the correlation is background-specific: two relatives share background-k copies only where both
have a background-k haplotype. A test that treats relatives as strangers is anti-conservative when their outcomes are
alike (§10.3: Cox on everyone with the unrelated-sample saddlepoint, 1.18-1.26 at 1e-3, MAF 0.2).

Wherever the retrospective saddlepoint runs (survival in A and B; MRD level if its saddlepoint is switched on), it
needs the correction below. MRD's fastSPA already takes relatives the same way in its prospective form: SAIGE's
rescaling of the statistic to the logistic mixed model's variance (runs today; A.4). Three ways to handle it:

**(a) Recommended: the variance ratio, background by background** (A.4). Compute the score's variance twice, once
treating everyone as independent (what the saddlepoint uses now) and once with the related pairs' sharing:
Var_rel = Var_ind + 2 Σ_k q_k(1 − q_k) Σ_pairs a_ik a_lk E[z_il^(k)], where z_il^(k) is the number of background-k
haplotypes the pair shares IBD at the SNP. Its expectation comes from the pair's IBD probabilities (GRAB's
`getPairwiseIBD`, which the pipeline already runs for SPAGRM) and the pair's local ancestry at the SNP (sharing is
impossible where they have no background in common). Then evaluate today's saddlepoint at the statistic divided by
√ρ, ρ = Var_rel / Var_ind, both conditional on the background allele counts as in 7.1. The pairs are those with kinship
above 0.0442 (section 9).
- *It is a published device, made here per background.* According to PubMed's full text, SPAGxE+ (Ma et al., *Nat
  Commun* 2025, [10.1038/s41467-025-57887-3](https://doi.org/10.1038/s41467-025-57887-3), from SPAmix's research
  group) keeps relatives in a retrospective saddlepoint exactly so: it evaluates the unrelated-sample
  saddlepoint at the observed statistic times σ̂_UR / σ̂_GRM, where σ̂²_GRM = 2q(1 − q) R′ΦR uses the sparse GRM Φ
  and σ̂²_UR is the same without it; one genotype, no local ancestry. With one background ours is that ratio, and its
  relatives variance is SPAGRM's too (A.4). SPAGRM itself rescales its statistic by a variance ratio for its reduced
  families; SAIGE gives its saddlepoint the mixed model's variance (as the pipeline's binary GRM route does today);
  SAIGE-GENE keeps close relatives in a sparse GRM because rare variants' variances depend on family structure; and
  SPAmix's authors give this as their planned extension to relatives: "incorporating genetic relationship matrix
  (GRM) to adjust for the variance of the score statistics" (Ma et al. 2025, Discussion,
  [10.1186/s13059-025-03827-9](https://doi.org/10.1186/s13059-025-03827-9)).
- *Cost:* a sum over related pairs per SNP and background, negligible at our size.
- *Its limit:* it matches the variance, not the extra skew that families add (carriers come in clusters). That
  matters when relatives' residuals are alike, and **the mixed-model null is what makes them nearly unalike**: the
  frailty absorbs the family effect. In our families, today's saddlepoint with no relatives correction at all held on
  the frailty null (0.75-1.05 at 1e-4, §10.3) but not on Cox without the frailty (above). The variance ratio is the
  guard on top; per analysis, ρ₀ = r′Φr / r′r (Φ the GRM with the pairs at or below 0.0442 set to zero, unit
  diagonal) is reported as a diagnostic of how much relatives' residuals still co-vary.
- *What it approximates:* the pair's IBD probabilities are genome-wide, not at the SNP; they are spread evenly over
  the pair's haplotypes on a common background (the exact probabilities given local ancestry differ somewhat);
  local-ancestry counts, not phased haplotype labels, decide that. Phase 1's simulations check all three.

**(b) Only if (a) fails in the simulations: the exact family distribution, background by background** (phase 5).
For a related pair the joint distribution of their background-k counts is a mixture over their IBD states, in closed
form (A.4); larger families would be split as SPAGRM splits them, or take SPAGRM's Chow-Liu tree per background. This
is what SPAGRM does for one genotype; doing it per background is research (derivation, Monte Carlo checks against gene
dropping). Its authors list local ancestry as their own future work.

**(c) Drop relatives:** the unrelated set, which `auto` uses when relatives are few and which is the sensitivity
analysis otherwise (section 9).

### 7.3 The joint test

**Recommended: `P_JOINT` = the Cauchy combination (ACAT) of the corrected per-background p-values** (A.5).
- It inherits both corrections, skew and relatives, from its inputs: one correction serves the joint test too.
- It is valid whatever the correlation between the per-background tests, its defining property (according to
  PubMed: Liu et al. 2019, [10.1016/j.ajhg.2019.01.002](https://doi.org/10.1016/j.ajhg.2019.01.002)); here they share
  the residuals and the local ancestry.
- It was the best-calibrated joint p-value in every scenario we simulated: 0.55-1.74 at 1e-4 with about 3-4 expected
  per scenario (within chance), against 4-50 for the k-df score test and 0-1.9 after the refit (§7.6).
- It is SPAmix's own joint test (SPAmix_CCT). SPAmix_CCT also adds the total-dose p-value to the combination; we leave
  it out, so that `P_JOINT` tests exactly Tractor's joint hypothesis given local ancestry, and `P_TOTAL` keeps its own
  column.
- Its weakness: when only one background carries the effect, the combination is about k times that background's p
  (the price of asking "any background?"); when the effect is the same on every background a quadratic form is more
  powerful, and that is the case where `P_TOTAL`, reported beside it, is most powerful.

Beside it, never in its place:
- `P_JOINT_SCORE`, the k-df score test (as now);
- `P_JOINT_QF`, the saddlepoint-adjusted quadratic form (SAIGE-GENE's construction: each background's variance
  recalibrated by inverting its corrected p, the model's correlations kept; A.5). It keeps the score test's power when
  effects are spread over backgrounds, but its calibration rests on the model correlations and has not been
  simulated. Promote it only if phases 1 and 2 show it calibrated and more powerful;
- at the hits, the refit's joint test (`REFIT_P_JOINT`: the likelihood-ratio test for coxme, the Wald test for the
  GENESIS refits).

This answers the question left open in `docs/methods/SPA_CORRECTION.md` section 8, item 2, and changes the agreed rule
(since 30 Nov 2026: the score test as `P_JOINT`, replaced by the refit below `JOINT_REFIT_P` where there is one; the
Cauchy combination a cross-check used by nothing), hence question 1. It also settles what you raised on 2 Dec: MRD's
joint test on the GRM branch is uncorrected today, and the Cauchy combination of its corrected p's is not.

### 7.4 The heterogeneity test

`P_HET` (do the backgrounds' effects differ?) becomes the Wald test of the contrasts of the one-step estimates with the
p-consistent covariance: `SE_P` on the diagonal, the model's correlations off it (A.5), k − 1 degrees of freedom.
Today `P_HET` uses the model variance only, a normal-theory test without the small-count correction (WORKFLOW
section 11). At the hits the refit's heterogeneity Wald test is reported beside it.

### 7.5 What the correction assumes

- Hardy-Weinberg proportions within each background (SPAmix found no inflation from imputed dosages without an HWE
  filter in UK Biobank).
- One allele frequency per background within an analysis. SPAmix's global version estimates each person's frequency
  from PCs instead; within a background the main variation is gone, but structure inside a background (two Indigenous
  source populations, say) would break it. The same holds for a one-background stratum in B. Phase 1 simulates both;
  SPAmix's PC-based frequencies are the fallback.
- Local-ancestry calls treated as known, as in Tractor and Tractor-Mix. Phase 1 simulates a small error rate.
- The residuals are held fixed (the test is conditional on the outcome model). Any null model gives a valid test; a
  better null gives more power.

## 8. Effect sizes

- **Genome-wide: the one-step estimates, as now and labelled so.** β̂ = V_c⁻¹U_c per background, GENESIS's
  `Est = Score / Var(Score)` in its multi-term form (A.3), with the model SE and `SE_P`, the SE consistent with the
  corrected p (`SE_P` = |β̂| / Φ⁻¹(1 − p/2), the model SE kept at β̂ = 0, p = 0 and p = 1: the fallback you were unsure
  of on 2 Dec, which we recommend keeping because without it those rows would drop out of the meta-analyses or weigh
  infinitely; `se_from_p`, model:170-185). B's `BETA_TOTAL` is the same estimate for the total dose. The meta-analyses
  weight by `SE_P`, as since 1 Dec 2026. The one-step estimate is accurate for small effects and can fall short of
  large ones: Tractor-Mix found its score-based and Wald estimates "fairly similar", with a small downward bias for
  binary traits that it puts down to the PQL null. SPAmix's authors also offer a score-based estimate, after GATE,
  BOLT-LMM and SAIGE, and advise refitting the top variants where effect sizes are needed.
- **Survival with relatives needs `coxme_ops` for these to be right.** Today's frailty route treats each family's
  predicted frailty as known, so its variance is too large and its estimates too small. Read back from our families'
  O/E for common variants (0.49-0.81 at 1e-3 for the normal test, §10.3), the variance is about 4-12 % too large and
  the estimates about 4-11 % too small: our inference, not a measurement. The p-values are unaffected (the saddlepoint
  uses its own variance), the estimates and `SE_P` are not.
- **Built 10 Dec 2026, the layered rule (agreed with the owner; SPA_CORRECTION.md section 12).** The refit runs inside
  the scan, not in a separate driver: every variant whose smallest calibrated p (`P_TOTAL`, `P_<anc>`,
  `P_JOINT_ACAT`, and since 11 Dec 2026 `P_JOINT` where it is the likelihood-ratio refit; not the inflated
  `P_JOINT_SCORE`) is below `REFIT_SCREEN_P` (1e-4) is refitted in its stratum, and the
  stratum's tables carry the result in `BETA_<anc>_EXACT`, `SE_<anc>_EXACT`, `P_<anc>_EXACT`, `BETA_TOTAL_EXACT`,
  `SE_TOTAL_EXACT`, `P_TOTAL_EXACT`, `P_JOINT_LRT_EXACT`, `P_HET_EXACT`, `P_PH_<anc>` / `P_PH_TOTAL` / `P_PH_GLOBAL`
  (survival, `cox.zph`), `REFIT_N_EVENTS_CARRIER` and `REFIT_METHOD` (these names replace the `REFIT_*` ones proposed
  below). Routes built: `coxph` (ML or Firth) on the unrelated set, `coxme` with the null's frailty on the GRM, `glm`
  (ML or Firth), `lm`; a quantitative trait with the GRM copies the one-step estimate, which for a linear mixed model is
  the GLS estimate given the variance components of the null. Not built: a GENESIS logistic mixed-model refit (MRD on the
  GRM route says `not refitted`), REML re-estimation of the variance components for MRD level, `cox.zph` on the coxme
  route, the refit of B's MR-MEGA leads in strata where they were not screened, HR and CI columns (exp of
  BETA ± 1.96 SE; see SUMSTATS_SCHEMA), and the profile penalized-likelihood interval on a Firth row (its p is the
  penalized likelihood-ratio test, its interval Wald; SPA_CORRECTION.md section 12). The text below is the plan as
  proposed on 4 Dec.
- **At the hits: exact refits, and these are the effect sizes to publish.** In A, every variant with a counted
  `P_TOTAL`, `P_JOINT` or `P_<anc>` below 1e-5 (the value of this study's lead-SNP threshold `LEAD_SNP_P`,
  config:262); in B, every MR-MEGA lead, refitted in each stratum. The refits of sections 1 and 2.1, in new columns of
  the lead-SNP tables: `REFIT_BETA_<anc>` or `REFIT_BETA_TOTAL`, the matching `REFIT_SE_*` and `REFIT_P_*`,
  `REFIT_P_JOINT`, `REFIT_P_HET`, `REFIT_METHOD`; for survival also `REFIT_HR_*` with its 95 % CI. We recommend; say if
  not.
- **The p-values of record stay the scan's**, one method per column (SPA_CORRECTION §2's rule): a refit p is reported
  beside, never in place.
- **Few carriers.** With a handful of events among a background's carriers a Wald interval breaks down (monotone
  likelihood); the table then flags the refit and reports its likelihood-ratio p. Firth's correction has no standard
  mixed-model form; on the unrelated set the refit is Firth's as today (`joint_refit`, model:556-561).
- **Winner's curse.** An estimate reported because it passed a threshold is biased away from zero, refit or not; the
  table says so beside it.

## 9. Relatives: the rule as decided, and the one list the correction adds

**The rule stays as you decided it** (1-2 Dec; config:107-149):
- MRD level: GENESIS's linear mixed model with the kinship matrix, everyone, in every analysis (as today).
- MRD, EFS and OS: `auto`, per analysis. When at most 5 % of the analysis's candidates leave its unrelated set
  (`SURVIVAL_REMOVED_WARN_SHARE`), the unrelated set with the ordinary model (logistic regression; `coxph`); otherwise
  everyone with the mixed model (GENESIS's logistic mixed model; coxme with the kinship frailty). The other branch is
  the sensitivity analysis.
- The unrelated sets: one per subset; from each pair related above kinship 0.0884 (second degree or closer) the person
  with the most relatives is removed, ties by call rate and then by a random pick; phenotypes are never read (step 1a).
- The mixed models use the bundle's PC-Relate kinship matrix as given, as today.

**New for MRD level** (we recommend; say if not): the unrelated set as its sensitivity analysis (`ARM=quant_unrelated`),
so that every trait has the same two analyses, everyone with the mixed model and the unrelated set; only which one is
primary differs, as you decided.

**The one list the correction adds** (we recommend; say if not): the relatives ratio counts the pairs with kinship
above 0.0442 (third degree or closer), in every analysis, the unrelated sets included: a set built at 0.0884 still
holds third-degree pairs such as first cousins (kinship 0.0625). The list changes no one's inclusion; with no such pair
the ratio is 1 and the correction is today's.

**Withdrawn from the first version**: one threshold (0.0442) for the GRM, the correction and the unrelated sets, and one
rule (everyone in the mixed model) in place of `auto`. Both contradicted your 1-2 Dec decisions. The four definitions
of "related" in the code (section 12.3) serve four purposes; the run record names each.

## 10. GRAB: what it gives out of the box, and what we write

GRAB 0.2.5 is in `envs/gwas-r.yml` (built by runbook G3, rebuilt by G3b). Its documentation was read for this note
(the package's help pages; GRAB itself is not in PubMed). Its methods (POLMM, SAGELD, SPACox, SPAGRM, SPAmix, WtCoxG)
include none that takes local ancestry and relatives together.

| piece of the plan | GRAB 0.2.5 out of the box | in the pipeline today | new code | effort |
|---|---|---|---|---|
| related pairs and families | `getSparseGRM` (runs GCTA; not used here) | `spagrm_sparse_grm`, `spagrm_families` from the bundle's GRM (`bin/spagrm.R:38`, `:51`) | the list of pairs above 0.0442 for the ratio (section 9) | S |
| pairwise IBD probabilities | `getPairwiseIBD` (P(IBD 2), P(IBD 1), P(IBD 0) per related pair) | `spagrm_ibd_from_plink` (`bin/spagrm.R:134`) | none | none |
| per-background saddlepoint, unrelated | no: its `SPAmix` takes global PCs, no local ancestry, unrelated people | `cgf_binom_cond`, `spa_p1` (model:290-324, 393-423), survival | none; a switch for MRD level if phase 1 needs it | none or S |
| relatives' variance ratio per background | no | no | E z per pair, ρ, applied in `spa_p1` for A and for B (c ≡ 1); unit tests, including the reduction to SPAGxE+'s ratio with one background | M |
| exact relatives distribution per background (phase 5) | no: `SPAGRM` takes one genotype and one allele frequency, with distributions precomputed on a grid of frequencies | no | pair mixture CGF; per-background Chow-Liu trees | L |
| total-dose test with relatives | `SPAGRM.NullModel` + `GRAB.Marker` | the `spagrm` arm (adapter:1270-1305) | none (the optional arm) | none |
| Cauchy combination | `CCT()` | `acat()` (model:425-435) as `P_JOINT_ACAT` | make it `P_JOINT`; keep `P_JOINT_SCORE` | S |
| p-consistent covariance (`P_HET`, `P_JOINT_QF`) | no | `se_from_p` (model:170-185) | the covariance and the two tests | S |
| frailty projection | no (GRAB fits no frailty model) | no | `coxme_ops()` (A.2), the adapter's frailty branch, unit tests | M |
| refits at the hits | no | `joint_refit` on the unrelated set | a GENESIS and coxme refit driver (A's terms or B's total dose), the `REFIT_*` columns | M |
| admixed families for simulation | `GRAB.SimuGMat` (families, no local ancestry) | `tests/sim/sim_spagrm.R` (gene dropping), `tests/sim/sim_tractor.R` (local ancestry) | join the two, all three outcomes, summaries | M |

Effort, for one developer with tests and documentation (rough): S = days, M = one to three weeks, L = one to three
months including research. Out of the box, then, GRAB gives the relatives' inputs (IBD probabilities, the Cauchy
combination) and the total-dose arm; every piece that knows about ancestral backgrounds, and the survival mixed model's
projection, is ours to write.

## 11. Build plan

Every phase ends with a check that decides whether the next one starts.

### Phase 1: measure before building (M; no engine change)

- **Generator** `tests/sim/sim_ancestry_families.R`, joining `sim_tractor.R`'s local ancestry with `sim_spagrm.R`'s
  gene dropping: founder haplotypes carry a background and an allele drawn at that background's frequency, and pass
  whole to children.
  - Two- and three-way admixture; one-background strata, also with structure inside (two source populations); sib
    pairs, parent-child pairs, trios and unrelated children; n = 1,000-3,000 (sized by question 3's numbers).
  - The same children get all three outcomes: the four-level score (also with a spread that differs by ancestry),
    binary (10 % and 25 % cases) and survival (6 %, 12 % and 20 % events, censored), each with a polygenic family
    effect of variance s² × GRM, s² ∈ {0, 1, 2}.
  - Known per-background effects (β_A, β_B) = (0, 0), (b, 0), (0, b), (b, b), (b, 2b), (b, −b), with the allele
    frequency differing by background; local-ancestry calls true, or with a small error rate.
- **Prototypes inside the simulation script**, so the new pieces are tested before the engine changes: the relatives
  ratio (A per background, B with c ≡ 1); `coxme_ops`; the Cauchy `P_JOINT`; `P_JOINT_QF`; the p-consistent `P_HET`.
- **Every correction on every trait type, side by side**: the normal p, fastSPA, the retrospective saddlepoint with and
  without the ratio; and the comparators: Tractor-Mix's own code (conditional and unconditional) on the quantitative
  and binary outcomes, Tractor on the unrelated set, SPAGRM's and SPACox's `P_TOTAL`.
- **Size**: section 3.1's counts (500,000 tests per MAC bin and background at 1e-4; 10 million per trait type at 1e-6).
- **Summary**: section 3.1's table for every p column, power at 1e-4, bias, RMSE and 95 % CI coverage of the one-step
  estimates, the distribution of ρ; written up as a new section of `docs/methods/SPA_CORRECTION.md`.
- **Check**: section 3.1, cell by cell. Phase 2 builds only what passes; a trait's correction changes only where the
  decided one fails and another passes.

### Phase 2: the scan (M, the core)

- `coxme_ops()` in `bin/tractor_model.R` (A.2); the adapter's frailty branch passes it K and τ̂ from the coxme fit.
- The relatives ratio in `spa_p1` for every retrospective test (survival in A and B; MRD level if phase 1 switched its
  saddlepoint on); ρ₀ per analysis in the table header.
- `P_JOINT` = the Cauchy combination (if question 1 is yes); `P_JOINT_SCORE` and `P_JOINT_QF` beside it; `P_HET` with
  the p-consistent covariance; `TESTABLE_JOINT` unchanged (every tested background counted, model:707-708).
- Unit tests in `tests/test_tractor_model.R`: `coxme_ops` at τ = 0 is `cox_ops` exactly; its U and D′PD match
  numerical derivatives of the penalized partial likelihood at fixed τ (small n); ρ = 1 with no related pair; with one
  background ρ is SPAGxE+'s ratio (SPAGRM's variance); the existing tests unchanged. On the HPC, B's MRD level and MRD
  numbers against GENESIS's `assocTestSingle` (section 2.1).
- Documentation: `docs/WORKFLOW.md` section 3, `docs/SUMSTATS_SCHEMA.md`, SPA_CORRECTION.
- **Check**: phase 1 rerun through the engine meets section 3.1. If the tests with relatives fail for low-frequency
  variants, phase 5 starts.

### Phase 3: refits at the hits (M)

*Mostly built 10 Dec 2026, inside the scan (section 8's first "Built" bullet; SPA_CORRECTION.md section 12); the
GENESIS mixed-model refits and B's leads outside the screen remain.*

- A refit driver: GENESIS linear and logistic mixed models with the terms; coxme with the kinship and the terms; the
  existing ML or Firth refit on the unrelated set. A's terms (local ancestry, one dose per background) or B's total
  dose.
- The `REFIT_*` columns of sections 2.4 and 8 in the lead-SNP tables; the schema and WORKFLOW.
- **Check**: refit bias and coverage at the true effects; time per refit; agreement of `REFIT_P_JOINT` with `P_JOINT`
  among simulated hits.

### Phase 4: the arms and the record (S)

- `ARM=quant_unrelated` (MRD level's unrelated set); the list of pairs above 0.0442 for the ratio, built once per
  analysis; the count of related pairs split between strata; one wording of the relatives rule in the run record, the
  table headers, README, WORKFLOW and HANDOFF_CONTRACT's GRM row; chassis tests, including the dry run's statement of
  the rule.
- **Check**: phases 1-3 rerun end to end on the toy data; SLURM and Nextflow give identical toy results.

### Phase 5, only if phase 2's check fails: the exact relatives distribution per background (L, research)

- The derivation of A.4's pair mixture and its extension to larger families, as a methods note; an implementation
  that reduces to SPAGRM exactly with one background; tests against Monte Carlo gene dropping in fixed pedigrees.
- **Check**: exact Monte Carlo p-values in fixed families; section 3.1 in phase 1's families.

### Acceptance criteria

- **Type I error**: section 3.1 (question 2).
- **Estimates**: refit relative bias below 10 % and 95 % CI coverage of 93-97 % on a background with MAC ≥ 50; the
  one-step estimates' bias reported, not required.
- **Comparators**: Tractor-Mix's conditional test against ours on MRD level and MRD, identical to rounding when fed
  the same null, and correlation of z ≥ 0.99 with its own null at MAF ≥ 5 %; original Tractor's Wald β against our
  refit on the unrelated set, correlation ≥ 0.99; B's MRD level and MRD against `assocTestSingle` (section 2.1).

**Not part of this plan, but needed by it:** the local ancestry from RFMix v2, your 4 Dec choice. Steps 0b-0d (CP-16)
build the Tractor files from FLARE today; reading RFMix's `msp.tsv` there is separate work.

## 12. Today's code

### 12.1 The three routes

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

### 12.2 What our simulations already say (`docs/methods/SPA_CORRECTION.md`)

- **The k-df joint score test fails for low-frequency variants even without relatives**: 4-50 × at 1e-4; the refit
  brings it to 0-1.9 ×; the Cauchy combination of the corrected 1-df p-values was the best calibrated, 0.55-1.74 × at
  1e-4 (§7.6).
- **Binary, GRM route, in families**: `P_TOTAL` holds, but the joint test runs 2.0-7.5 × at 1e-4 for MAF ≤ 0.05,
  because there is no refit (§11.3).
- **Survival in families** (`P_TOTAL` only, §10.3): the frailty null with today's saddlepoint is calibrated (0.87-1.15
  at 1e-3, 0.75-1.05 at 1e-4) although its CGF ignores relatedness; with the normal p it is conservative for common
  variants (0.49-0.81 at 1e-3, the variance problem of section 8) and anti-conservative for rare ones (2.55 at 1e-3,
  MAF 0.01); SPAGRM is calibrated for common variants and conservative for rare ones (0.45-0.70 at 1e-4).
- **Under an ancestry-dependent hazard** SPACox fails in either direction (1.42 or 0.50 at 1e-4); the retrospective
  saddlepoint holds (§7.2).
- **Not yet simulated anywhere**: the Tractor terms for the quantitative trait; the Tractor terms for survival in
  families; the retrospective saddlepoint for binary and quantitative outcomes; the bias and coverage of the
  per-background estimates for any trait. Phase 1 covers all four.

### 12.3 Four definitions of "related" in use today

| where | definition | source |
|---|---|---|
| every mixed model (GENESIS LMM / GLMM, coxme) | the full PC-Relate GRM, no cut-off (unrelated pairs keep their small estimated values) | adapter:1248 (`cov.mat = kinship`), adapter:1186 (`K`) |
| the unrelated sets (step 1a) | kinship > 0.0884 (2nd degree or closer) | config:142-145, `bin/unrelated_set.R:74` |
| SPAGRM's sparse GRM | GRM > 0.05 (GRAB's default value), i.e. kinship > 0.025 (4th degree or closer) | adapter `--spagrm_grm_cutoff` (option at adapter:221) |
| PC-AiR's unrelated set (the structure comparator only) | kinship > 0.0442 (3rd degree) | config:346-347, `bin/genesis_pcair_pcrelate.R:39` |

The plan adds a fifth list, inside the correction only: the pairs above 0.0442 whose sharing the relatives ratio counts
(section 9). A stale sentence in config's relatives header said that binary traits keep the GRM "either way"; binary
traits have followed the survival rule since 2 Dec 2026. The sentence, and the same words in `bin/run_record.sh`'s
description of `SURVIVAL_RELATEDNESS`, were corrected in the commit that first added this note.

## 13. Set aside, and why

| idea | why not | where it went |
|---|---|---|
| Tractor-Mix's code as the engine for MRD and MRD level | the same statistic as ours (A.3), minus the saddlepoint, the validity floor, the joint test with a rare background, and time to event | its statistic is A's; its code is the phase 1 comparator |
| SPAGRM as survival's primary correction, in A or B | one allele frequency (wrong inside an admixed stratum), no per-background form; conservative for low-frequency variants in our families | the optional arm (2 Dec); a comparator; its IBD inputs and its variance feed the ratio |
| SPAmix's PC-based frequencies as B's correction | unrelated people only; local ancestry gives each child's frequency at the SNP itself | the fallback for one-background strata, if phase 1 needs it |
| SPACox as survival's primary correction | fails when the hazard depends on ancestry (§7.2) | the sensitivity setting (2 Dec) |
| WtCoxG | built for case ascertainment with external allele frequencies; one frequency; no local ancestry | none |
| GATE's single variance ratio | a biobank shortcut that misstates rare variants' variance (3.3) | A.2 computes the variance exactly |
| COXMEG's score test | not needed: coxme's projection gives the scan, coxme the refits; whether its per-variant functions take several terms was not verifiable | none |
| a coxme fit per SNP genome-wide | seconds to a minute per fit (an estimate) × millions of SNPs | refits at the hits only |
| the k-df score test as `P_JOINT`, replaced by the refit below 1e-4 | 4-50 × at 1e-4 before the refit; no refit with relatives genome-wide | `P_JOINT_SCORE` (diagnostic), `P_JOINT_LRT_EXACT` (screened variants, built 10 Dec 2026; the proposed `REFIT_P_JOINT`); question 1 |
| the retrospective saddlepoint for MRD by default (this note's first version) | fastSPA, decided 30 Nov, meets the target so far (3.4) | phase 1 compares the two; a switch only on evidence |
| retiring `auto`, and one kinship threshold for everything (this note's first version) | contradicted your 1-2 Dec decisions | withdrawn; 0.0442 only lists the pairs the ratio counts (section 9) |
| Tractor-Mix's unconditional analysis as primary | its estimates do not mean "the effect on this background given local ancestry"; Tractor's and ours do | phase 1 comparator, to show what conditioning costs near fixation |
| adding the total-dose p to the Cauchy combination (SPAmix_CCT) | it would make `P_JOINT` test more than Tractor's joint hypothesis | `P_TOTAL` in its own column (B) |

---

## Appendix A. Formulas

### A.1 Model and notation

For one variant and analysis:
- X: covariates (n × q, with intercept);
- L = [LA_1 … LA_{k−1}]: local-ancestry counts of the non-reference backgrounds; h_ik: child i's haplotypes on
  background k (0, 1, 2);
- G = [G_1 … G_k]: allele counts on each background; D = [L | G];
- b ~ N(0, τK): the relatives' random effect, K the PC-Relate GRM as the null uses it today (section 9); absent on the
  unrelated set.

```
quantitative:   y = Xα + Lγ + Gβ + b + ε,          ε ~ N(0, σ²I)
binary:         logit P(y = 1 | b) = Xα + Lγ + Gβ + b
time to event:  λᵢ(t | b) = λ₀(t) exp(Xᵢα + Lᵢγ + Gᵢβ + bᵢ)      (strata: one λ₀ per stratum)
```

H₀: β = 0, with γ a nuisance parameter. The null model is fitted once, without L and G. B is the same with
G = G_1 + … + G_k in place of the per-background doses and no L.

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
  uses, and one solve, O(n²p) with today's dense GRM, as the dense GENESIS routes today. With a sparse K,
  I = diag − a sum of d rank-one risk-set terms (d event times), so by the Woodbury identity each solve is O(n·d·p)
  after one d × d factorization per analysis.

### A.3 The conditional score test (all traits; model:601-745)

```
U = D′r,  M = D′PD;  partition D into Z = L (nuisance) and G (tested backgrounds)
U_c = U_G − M_GZ M_ZZ⁻¹ U_Z ,   V_c = M_GG − M_GZ M_ZZ⁻¹ M_ZG
per background: β̂ = V_c⁻¹ U_c (one-step),  SE = √diag(V_c⁻¹)
k-df score test (P_JOINT_SCORE):  U_c′ V_c⁻¹ U_c ~ χ²_{k′}     (k′ = the backgrounds tested)
```

- With k′ = 1 and no L, β̂ = U/V and SE = 1/√V: GENESIS's single-variant `Est = Score / Score.SE²` and
  `Est.SE = 1 / Score.SE` (from GENESIS's documentation; not checked here). V_c⁻¹U_c is their multi-term form, and
  B's total-dose test (`total_dose_test`, model:187-198) is the case k′ = 1 with G the total dose.
- This is Tractor-Mix's conditional analysis exactly: E[T_G | T_L] = G̃′PL̃(L̃′PL̃)⁻¹T_L and
  Var[T_G | T_L] = G̃′PG̃ − G̃′PL̃(L̃′PL̃)⁻¹L̃′PG̃.

### A.4 The saddlepoint corrections, with relatives

**The statistic** of background j's test (model:695-701): S = Σᵢ rᵢgᵢ with g = Σ_k c_k G_k + (a local-ancestry part,
fixed given L); c is the j-th column of V_c⁻¹ scaled by its diagonal on the doses. Write a_ik = c_k rᵢ. **B's
total-dose test** is the same with c_k = 1 for every k and no local-ancestry part: each child's ALT count is then a sum
of independent binomials over its backgrounds, with mean Σ_k h_ik q_k, an individual allele frequency Σ_k h_ik q_k / 2
taken from local ancestry; in a one-background stratum h_i = 2 and q is one number.

**Unrelated people** (today). Given L, G_ik ~ Binomial(h_ik, q_k), independent over i and k:

```
K(t) = Σ_k Σ_i h_ik log(1 − q_k + q_k e^{t a_ik}) − t Σ_k q_k Σ_i h_ik a_ik          (cgf_binom, model:278-288)
```

conditional on each background's allele count T_k = Σ_i G_ik (q̂_k = T_k / H_k, H_k = Σ_i h_ik) by Skovgaard's double
saddlepoint (`cgf_binom_cond`, model:290-324). The tail is Barndorff-Nielsen's, P(S ≥ s) ≈ 1 − Φ(w + log(v/w)/w)
with ζ̂ from K′(ζ̂) = s, w = sgn(ζ̂)√(2(ζ̂s − K(ζ̂))), v = ζ̂√K″(ζ̂) (`spa_tail`, model:252-262), the normal
approximation for |z| < 2 (`SPA_CUTOFF`).

**Relatives: the variance ratio** (new in this per-background form; SPAGxE+'s for one genotype). For each related
pair (i, l), kinship above 0.0442, with IBD probabilities π1_il = P(IBD 1) and π2_il = P(IBD 2) (`getPairwiseIBD`'s
pb and pa), the expected number of background-k haplotypes the pair shares IBD at the SNP:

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

Cost: O(related pairs) per SNP and background. Per analysis, ρ₀ = r′Φr / r′r (Φ the GRM with the pairs at or below
0.0442 set to zero, unit diagonal).

*Reduction to SPAGRM and SPAGxE+:* with one background, h ≡ 2 and no conditioning, E z_il = π1 + 2π2 = 4φ_il = 2Φ_il,
so Var_rel(S) = 2q(1 − q) Σ_i Σ_l a_i a_l Φ_il, the GRM-based variance of SPAGRM's score and SPAGxE+'s σ̂²_GRM; ρ is
then SPAGxE+'s squared ratio σ̂²_GRM / σ̂²_UR.

**Relatives in MRD's fastSPA** (today; SAIGE's form, model:393-423). z = U / √V with V = G′PG from the logistic mixed
model; K_B(t) = Σ_i [log(1 − μ̂_i + μ̂_i e^{t g̃_i}) − t μ̂_i g̃_i], children independent, g̃ the genotype
adjusted for the covariates with weights μ̂(1 − μ̂); p = the saddlepoint tail of K_B at s = z √K_B″(0). That is the
independent-children saddlepoint at the statistic rescaled from the mixed model's variance to its own: the
prospective twin of ρ.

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

- **MRD level**: GENESIS `fitNullModel` with the covariates, L and G as fixed effects and the GRM (REML): Wald per
  background, the joint Wald β̂′V̂⁻¹β̂ ~ χ²_{k′}, the heterogeneity Wald.
- **MRD**: the same with the logistic link (PQL).
- **EFS, OS**: `coxme(Surv(time, event) ~ covariates [+ strata(study)] + L + G + (1 | sample_id), varlist =
  coxmeMlist(list(K), rescale = FALSE), ties = "breslow")`, K the GRM: the null as it is fitted today
  (adapter:1179-1201, with the study term as the null has it) plus L and G: HR_k = exp(β̂_k) with
  95 % CI exp(β̂_k ± 1.96 SE_k); the joint likelihood-ratio test 2(ℓ_full − ℓ_reduced) on the integrated partial
  log-likelihood, L kept in the reduced model, τ re-estimated in each fit; the heterogeneity Wald.
- **B at its leads**: the same fits with G = the total dose and no L, in each stratum.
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
| SPAGxE (SPAGxEmix_CCT-local, SPAGxE+) | Ma Y et al. Efficient and accurate framework for genome-wide gene-environment interaction analysis in large-scale biobanks. *Nat Commun* 2025;16:3064 (full text read: SPAGxE+ keeps relatives by evaluating the unrelated-sample saddlepoint at the statistic scaled by σ̂_UR / σ̂_GRM, section 7.2's variance ratio for one genotype; SPAGxEmix_CCT-local handles local ancestry, separately from relatedness) | [10.1038/s41467-025-57887-3](https://doi.org/10.1038/s41467-025-57887-3) |
| WtCoxG | Li Y et al. Applying weighted Cox regression to genome-wide association studies of time-to-event phenotypes. *Nat Comput Sci* 2025;5:1064-1079 (abstract read: a weighted Cox null for case ascertainment, a hybrid saddlepoint for low-frequency variants, external minor allele frequencies for power) | [10.1038/s43588-025-00864-z](https://doi.org/10.1038/s43588-025-00864-z) |
| GATE | Dey R et al. Efficient and accurate frailty model approach for genome-wide survival association analysis in large-scale biobanks. *Nat Commun* 2022;13:5437 (full text read) | [10.1038/s41467-022-32885-x](https://doi.org/10.1038/s41467-022-32885-x) |
| random-effects Cox | Pankratz VS, de Andrade M, Therneau TM. Random-effects Cox proportional hazards model: general variance components methods for time-to-event data. *Genet Epidemiol* 2005;28:97-109 | [10.1002/gepi.20043](https://doi.org/10.1002/gepi.20043) |
| GENESIS | Gogarten SM et al. Genetic association testing using the GENESIS R/Bioconductor package. *Bioinformatics* 2019;35:5346-5348 | [10.1093/bioinformatics/btz567](https://doi.org/10.1093/bioinformatics/btz567) |
| GMMAT | Chen H et al. Control for population structure and relatedness for binary traits in genetic association studies via logistic mixed models. *Am J Hum Genet* 2016;98:653-666 | [10.1016/j.ajhg.2016.02.012](https://doi.org/10.1016/j.ajhg.2016.02.012) |
| SAIGE | Zhou W et al. Efficiently controlling for case-control imbalance and sample relatedness in large-scale genetic association studies. *Nat Genet* 2018;50:1335-1341 | [10.1038/s41588-018-0184-y](https://doi.org/10.1038/s41588-018-0184-y) |
| SAIGE-GENE | Zhou W et al. Scalable generalized linear mixed model for region-based association tests in large biobanks and cohorts. *Nat Genet* 2020;52:634-639 (full text read: the variances "obtained by inverting those p-values"; the sparse GRM for close family structure; the variance ratios "vary by MAC for the extremely rare variants", so they are "estimated separately for different MAC categories") | [10.1038/s41588-020-0621-6](https://doi.org/10.1038/s41588-020-0621-6) |
| ACAT (Cauchy combination) | Liu Y et al. ACAT: a fast and powerful p value combination method for rare-variant analysis in sequencing studies. *Am J Hum Genet* 2019;104:410-421 | [10.1016/j.ajhg.2019.01.002](https://doi.org/10.1016/j.ajhg.2019.01.002) |
| MR-MEGA | Mägi R et al. Trans-ethnic meta-regression of genome-wide association studies accounting for ancestry increases power for discovery and improves fine-mapping resolution. *Hum Mol Genet* 2017;26:3639-3650 | [10.1093/hmg/ddx280](https://doi.org/10.1093/hmg/ddx280) |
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
| "admixed related individuals saddlepoint approximation association" (since 2025) | SPAmix only |
| "time-to-event genome-wide related admixed saddlepoint" (since 2025) | SPAmix and SPAGxE only |
| "SPAmix OR SPAGRM" | SPAmix, SPAGRM, and SAGELD (Xu et al., *Nat Comput Sci* 2026, [10.1038/s43588-026-01002-z](https://doi.org/10.1038/s43588-026-01002-z): gene-environment tests for longitudinal traits on SPAGRM's framework, no local ancestry) |
| "Tractor-Mix" | the paper and its preprint |

None combines the per-background (local-ancestry) tests with relatedness, for any trait type: SPAGxE offers each,
in separate methods, and SPAmix's and SPAGRM's authors each name the missing half as future work.

**Not verifiable in PubMed, used as stated:**
- the GRAB package's documentation (version 0.2.5, read from its help pages: `GRAB.SPAmix`, `GRAB.SPAGRM`,
  `SPAGRM.NullModel`, `getSparseGRM`, `getPairwiseIBD`, `CCT`, `GRAB.SPACox`, `GRAB.WtCoxG`, `GRAB.SimuGMat`);
- the coxme package (CRAN); GENESIS's `Est` convention and `assocTestSingle` options (package documentation; GENESIS
  is not installed here);
- Skovgaard's double saddlepoint (*J Appl Prob* 1987, as in SPA_CORRECTION §5).

---

## Questions for you: three, each with our recommendation

1. **`P_JOINT` = the Cauchy combination of the corrected per-background p-values**, with the k-df score test and the
   saddlepoint-adjusted quadratic form beside it, and the refit's joint test beside it at the hits. This changes items
   2 and 3 of the plan you agreed on 30 Nov (the score test, replaced by a refit below 1e-4; the Cauchy combination a
   cross-check). Why: with relatives there is no refit genome-wide, and without one the score test gives 4-50 times too
   many false positives at 1e-4; the Cauchy combination was the best-calibrated joint p in every scenario we simulated,
   needs no refit, and inherits the corrections of its inputs, so it also fixes MRD's uncorrected joint test that you
   raised on 2 Dec. The refit stays as the check beside it, never combined, as you decided for Firth on 1 Dec. Its
   cost: when only one background carries the effect, the joint p is about k times that background's p, which is
   reported beside it (section 7.3). *Recommendation: yes.*
2. **Section 3.1 as the definition of "adequate but not overly conservative"**: the bands at 1e-4 (per MAC bin and
   background), 1e-5 and 1e-6, and the rule that a correction is switched on, or a trait's correction changed, only
   when it meets them. *Recommendation: yes. The bands can be tightened later by running more tests; they cannot be
   judged with fewer.*
3. **A request rather than a decision: the numbers to size phase 1**, aggregate only, per stratum: children analysed;
   related pairs above kinship 0.0442 and above 0.0884; EFS events and deaths; MRD-positive children; how many children
   are at each of the four MRD levels; the mean local-ancestry share of each background. *Until then phase 1 uses the
   published rates of section 6.*

**We recommend; say if not.** Each is explained where it is cited.
- MRD level keeps GENESIS's normal p; the retrospective saddlepoint with the relatives ratio is switched on only if
  phase 1 shows the four-level score outside section 3.1 without it (the 30 Nov plan: a saddlepoint optional for
  skewed traits), and its leads are then filtered by the same flag as MRD's (3.2).
- MRD keeps fastSPA (30 Nov); it moves to the retrospective saddlepoint only if fastSPA fails section 3.1's 1e-6 row
  and the retrospective one passes (3.3).
- B's survival correction is the blend (2.2); SPAmix's PC-based frequencies are built only if a one-background stratum
  needs them.
- The relatives ratio counts the pairs above kinship 0.0442 in every analysis; it changes no one's inclusion
  (section 9).
- MRD level gains the unrelated set as its sensitivity analysis (section 9).
- Refits at the hits for every counted p below 1e-5 in A and every MR-MEGA lead in B; their estimates are the ones to
  publish, the scan's p-values stay the p-values of record (section 8).
- `P_HET` with the p-consistent covariance (7.4).
- The joint and pooled flags (SP-3) and the SE fallback kept, both open since 2 Dec (3.2, section 8).
- Conditional (local-ancestry-adjusted) per-background tests as primary, as Tractor and as now (section 13).
- The exact per-background relatives distribution (phase 5) only if the ratio fails.
- B's MRD level and MRD numbers checked against GENESIS's `assocTestSingle` on the HPC (2.1).
- The run record counts the related pairs split between strata (2.2).
