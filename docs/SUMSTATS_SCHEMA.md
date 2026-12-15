# Summary statistics: what the GWAS writes

This file describes the tables the Tractor-GENESIS step writes
(`results/gwas/<trait>/<stratum>/chr<N>.tractor_genesis.*`, combined into
`results/gwas/<trait>/<stratum>.sumstats.gz` and pooled into `POOLED.ivw_descriptive.sumstats.gz`), and the
tables made from them downstream: the MR-MEGA input and results, and the MultiSuSiE fine-mapping outputs.

## Columns of a stratum's table

Every effect is per **ALT** allele (`ALT` is the effect allele, `REF` the other). Order as written:

| column | what |
|---|---|
| `STRATUM` | the stratum (`--stratum`); the first column |
| `CHR`, `POS`, `ID`, `REF`, `ALT` | the variant, from the Tractor files (`ID` = `chr:pos:ref:alt`) |
| `N` | samples in the test (complete cases; sporadic missing doses are mean-imputed; without the samples of the owner's exclusion list, `## sample_exclusion=`; without the bundle's heterozygosity outliers when they are left out, `## heterozygosity=`; for a survival or binary trait fitted on its analysis's unrelated set, members of that set only: `## relatedness=`) |
| `MAC_STRATUM` | minor allele count in the stratum, `min(ALT, 2N - ALT)`; below `MAC_MIN` nothing is tested |
| `EAF` | ALT allele frequency in the stratum, `ALT / 2N` |
| `BETA_TOTAL`, `SE_TOTAL`, `P_TOTAL` | the **total-dose 1-df score test**: the summed ALT dose of all ancestries, no local-ancestry term, the same null model (CP-19). One effect per variant and stratum, the standard single-effect GWAS test; what MR-MEGA pools. With one ancestry it is the conditional test itself (`BETA_TOTAL` = `BETA_<anc>`) |
| `STAT_JOINT`, `DF_JOINT`, `P_JOINT` | the joint test of all testable dose terms, given local ancestry (`DF_JOINT` = number of testable backgrounds; with one, `P_JOINT` = `P_<anc>`) |
| `MAC_<anc>` | minor allele count on that background, `min(ALT_anc, haplotypes_anc - ALT_anc)`; its dose term is tested only at `MAC_MIN` or more |
| `EAF_<anc>` | ALT frequency on that background, `ALT_anc / haplotypes_anc` (`NA` with no haplotypes) |
| `BETA_<anc>`, `SE_<anc>`, `Z_<anc>`, `P_<anc>` | that background's dose effect, conditional on local ancestry and the other doses (one-step score estimate) |
| `Q_HET`, `DF_HET`, `P_HET`, `I2` | covariance-aware heterogeneity of the background effects (`DF_HET` = testable backgrounds - 1) |
| `P_JOINT_SCORE` | the k-df score test of the dose terms (chi-square). `P_JOINT` is this p unless it was replaced (30 Nov 2026) |
| `P_JOINT_METHOD` | where `P_JOINT` came from, one method: `score`; `lrt` / `firth_lrt` (the likelihood-ratio refit, two or more dose terms, score p below `--joint_refit_p`; `firth_lrt (ML failed)` when coxph / glm failed); `spa_1df` / `1df` (one dose term: `P_JOINT` is that term's `P_<anc>`); `score (...)` when a refit was wanted but not possible (a GRM in the null, or the refit failed) |
| `P_JOINT_ACAT` | Cauchy combination (ACAT) of the reported `P_<anc>` of the tested backgrounds: a cross-check column, used by no decision, filter or gate |
| `P_TOTAL_NORMAL`, `P_<anc>_NORMAL` | the model-based normal p of the 1-df test, `2 Phi(-|BETA / SE|)`: a diagnostic beside the reported `P_TOTAL` / `P_<anc>` (which, for survival and binary traits, is the saddlepoint hybrid; `## spa=`) |
| `EV_CARRIER_TOTAL`, `EV_CARRIER_<anc>` | events (survival) or cases (binary) among the carriers of the **minor** allele, overall / on that background (information; it also decides Firth for the joint refit); `NA` for a quantitative trait |
| `TESTABLE_TOTAL`, `TESTABLE_<anc>` | the validity floor (`## validity_floor=`, from the null simulations in `tests/sim/`): 1 when the test's minor allele count (`MAC_STRATUM` / `MAC_<anc>`) reaches `VALID_MAC_MIN` (20) and the **expected** events / cases among the minor-allele carriers (carriers × events / N; not the observed `EV_CARRIER_*`, which depends on the association) reach `VALID_EVENTS_MIN` (1), else 0; `NA` when the test did not run. No p-value is changed or removed; the lists of hits read it (below) |
| `TESTABLE_JOINT` | (1 Dec 2026, decision SP-3) the joint test's flag: 1 when every dose term it tests is testable (`TESTABLE_<anc>` 1 for each), else 0; `NA` when it did not run. Tractor tables only |
| `SE_P_TOTAL`, `SE_P_<anc>` | (1 Dec 2026, decision SP-4) the SE that agrees with the reported p of that 1-df test, `\|BETA\| / Phi^-1(1 - P/2)`, so `2 Phi(-\|BETA / SE_P\|)` gives `P_TOTAL` / `P_<anc>` back. The saddlepoint changes p, not `BETA` / `SE`, so this is what the pooled file and the MR-MEGA inputs weight each stratum by; the model SE stays in `SE_TOTAL` / `SE_<anc>`. It is the model SE where none agrees with p: `BETA` = 0, `P` = 1 (an infinite SE would drop the stratum from a pooled estimate instead of counting it as a null effect), `P` = 0 (below double precision); the adapter counts those rows (`n_se_p_model` in `run_counts.tsv`). `NA` when the test did not run |
| `BETA_<anc>_EXACT`, `SE_<anc>_EXACT`, `P_<anc>_EXACT` | (10 Dec 2026, the layered rule; `## exact_refit=`, docs/methods/SPA_CORRECTION.md section 12) **the effect sizes to report.** A variant whose smallest calibrated p (`P_TOTAL`, `P_<anc>`, `P_JOINT_ACAT`, and `P_JOINT` where it is the likelihood-ratio refit of `JOINT_REFIT`; the standard model: `P_TOTAL`) is below `REFIT_SCREEN_P` (1e-4) is refitted with the real model: covariates, Cox strata and time origin of the null + the local-ancestry terms + one dose per testable background (survival: `coxph`, Breslow ties, or `coxme` with the null's frailty on the GRM; binary: `glm`; quantitative: `lm`; Firth-penalized below `FIRTH_EVENTS_MIN` carrier events / cases, or when the ML fit fails or diverges: a dose or local-ancestry coefficient above 15 in size, or a covariate's above 15 per SD of that covariate). That fit's coefficient and its SE (from the information matrix); its p is the Wald p on an ML fit and, on a Firth fit (`REFIT_METHOD` says `Firth ..., p by penalized likelihood ratio`), the penalized likelihood-ratio test of that dose (the fit again with that dose held at 0, as logistf and coxphf do), which with few carriers can differ from the Wald p of `BETA / SE` several-fold in either direction. 95 % CI = `BETA ± 1.96 SE` (a hazard / odds ratio: `exp()` of both ends), a Wald interval; on a Firth row it is centred on the penalized estimate, and the profile penalized-likelihood interval that matches the p is not built. `NA` when the variant was not refitted (`REFIT_METHOD` says why). Tractor tables only |
| `BETA_TOTAL_EXACT`, `SE_TOTAL_EXACT`, `P_TOTAL_EXACT` | (10 Dec 2026) the same for the total dose: covariates + the summed ALT dose, no local-ancestry term (the model of `P_TOTAL`); every table, the standard model's too |
| `P_JOINT_LRT_EXACT` | (10 Dec 2026) the likelihood-ratio test of all tested dose terms in that fit, local ancestry kept in the reduced model (penalized likelihoods for a Firth fit; coxme's integrated log-likelihood on the frailty route; on the lm route the F test of the same two nested models, which a chi-square of the LR statistic would make slightly too small in a small sample). Beside `P_JOINT`, never in its place. Tractor tables only |
| `P_HET_EXACT` | (10 Dec 2026) Wald Q of the contrasts of the `BETA_<anc>_EXACT` with their covariance from the fit, k − 1 df (`NA` with one tested background). Tractor tables only |
| `P_PH_<anc>`, `P_PH_TOTAL`, `P_PH_GLOBAL` | (10 Dec 2026) survival tables only: the proportional-hazards check of the exact fit, `survival::cox.zph` (Kaplan-Meier time scale): the per-ancestry dose terms, the total dose (its own fit), and the global test over every term of the Tractor fit, covariates included. A small p says the dose's hazard ratio changes over follow-up time. For a Firth fit, cox.zph at the Firth estimate. `NA` on the coxme route (cox.zph is not defined for a coxme fit) |
| `REFIT_N_EVENTS_CARRIER` | (10 Dec 2026) the events (cases) among the minor-allele carriers that decided Firth: the fewest over the tested backgrounds (tractor), `EV_CARRIER_TOTAL` (standard); `NA` for a quantitative trait |
| `REFIT_METHOD` | (10 Dec 2026) what happened, always filled: `not screened (smallest of P_TOTAL, P_<anc>, P_JOINT_ACAT 0.03 >= 1e-04)` (`..., P_JOINT (likelihood-ratio refit) ...` where that refit ran; `not screened (P_TOTAL 0.03 >= 1e-04)` in a standard table); `screened (smallest p 2.1e-06 < 1e-04); tractor: coxph; total: coxph`; `... tractor: coxph Firth (6 carrier events < 10), p by penalized likelihood ratio ...`; `... coxph Firth (the ML fit warned (...)), p by penalized likelihood ratio ...`; a fit kept with a remark carries it in square brackets, `... coxph [the reduced model warned (...)] ...`; `... coxme frailty on the GRM ...; P_PH_* not computed (...)`, or `coxme frailty on the GRM (warned: ...)` (kept, counted in `n_exact_warned` of `run_counts.tsv`); `... glm ...`, `... lm ...`; `... gls: the one-step estimate (...)` (quantitative with the GRM: the one-step estimate already is the GLS estimate, copied); the text never holds a quote character or `#` (removed where the column is built; a pasted R error keeps its words), so `read.table(..., quote = "")` and other tab readers take it as one field; `... FAILED: <why>` (that fit's columns `NA`); `screened ...; not refitted: <why>` (binary with the GRM: no per-variant logistic mixed-model refit); `off: ...` (`SURVIVAL_RELATEDNESS=spagrm`); `off (REFIT_SCREEN_P = 0)`; `not tested (mac)` / `not tested (error)` |

With `--assoc_model standard` (`ASSOC_MODEL=standard`, the ancestry-stratified GWAS without local-ancestry
terms) a table has only `STRATUM CHR POS ID REF ALT N MAC_STRATUM EAF BETA_TOTAL SE_TOTAL P_TOTAL
P_TOTAL_NORMAL EV_CARRIER_TOTAL TESTABLE_TOTAL SE_P_TOTAL` and (10 Dec 2026) `BETA_TOTAL_EXACT SE_TOTAL_EXACT
P_TOTAL_EXACT [P_PH_TOTAL] REFIT_N_EVENTS_CARRIER REFIT_METHOD` (`P_PH_TOTAL` for survival only), and is sorted on `P_TOTAL`. `P_TOTAL` is the same test as in a
tractor table (identical values); `meta_analyze_strata.R` pools such tables (no `P_JOINT` to combine).

**Each reported p-value comes from exactly one method** (docs/methods/SPA_CORRECTION.md): the 1-df `P_*` from
the saddlepoint hybrid named in `## spa=`, `P_JOINT` as `P_JOINT_METHOD` says. Corrections are never layered or
combined; `P_*_NORMAL`, `P_JOINT_SCORE` and `P_JOINT_ACAT` are there to be compared, `TESTABLE_*` to be read.

**The validity floor in the lists of hits (decision SP-3, 1 Dec 2026).** Variants are tested from `MAC_MIN` and every
table keeps them, with their flags. For a survival or binary trait (`## model=`) a variant enters a list of hits or lead
SNPs only through a test whose flag is 1 (`P_TOTAL`: `TESTABLE_TOTAL`, `P_<anc>`: `TESTABLE_<anc>`, `P_JOINT`:
`TESTABLE_JOINT`), and each list says how many it left out: the adapter's `significant.tsv`, `heterogeneous.tsv` and
`<anc>_specific.tsv` (`## validity_floor_filter=`; `n_significant_untestable` in `run_counts.tsv`), the lead SNPs of
`study_term_sensitivity.tsv` (`## n_excluded_untestable=`), `bin/filter_gwas_results.py` (its log and the locus table's
`## validity_floor=` / `## n_excluded_untestable=`), `bin/lead_snp_comparison.sh` (a lead untestable in the primary
model is left out; one untestable in the comparison model does not hold), `bin/mrmega_lead_snps.sh` (below) and STEP 2's
`lead_snps_floor.tsv` (per stratum and P column: below `LEAD_SNP_P`, left out, listed; the run record's `lead_snps.tsv`
and `summary.md`). `top_hits.tsv` stays the top 1000 by P, flags included. A quantitative trait, or a table without the
flag column, is not filtered, and each says so.

`BETA` columns are log odds ratios (a binary trait; this study has none since 11 Dec 2026, owner decision D1), log
hazard ratios (`efs`, `os`) or trait units (quantitative, `mrd_level`), from a one-step score estimate: accurate near zero, but for a Cox or logistic model not the fitted
estimate (in the time-to-event simulations, 7-36 % too large at true effects, its 95 % interval covering the truth
44-93 % of the time). They screen; the effect sizes to report are the `*_EXACT` columns of the refitted variants
(10 Dec 2026, the layered rule). Every column except the `*_EXACT`, `P_PH_*` and `REFIT_*` ones is the screen's and
keeps its meaning: `BETA_TOTAL` / `SE_P_TOTAL` stay what the pooled file and MR-MEGA read. The saddlepoint
changes p-values, not `BETA` / `SE`: for a rare variant `Z_<anc>` (= `BETA / SE`) and `P_<anc>` no longer
correspond through the normal distribution, and `P_<anc>_NORMAL` is the p that `Z_<anc>` implies.

## The pooled file (`POOLED.ivw_descriptive.sumstats.gz`, `bin/meta_analyze_strata.R`)

Per variant, over the strata that have it: `N` (summed), `N_STRATA`, `STRATA`; `BETA_TOTAL`,
`SE_TOTAL`, `P_TOTAL` (the total-dose effect pooled; the file is sorted on `P_TOTAL`),
`I2_STRATA_TOTAL`, `N_STRATA_TOTAL`, `METHOD` (`REML` with metafor, `IVW`, or `IVW (REML failed)`);
`P_JOINT`, the strata's `P_JOINT` combined with Fisher's method (descriptive); per background
`MAC_<anc>` (summed over the strata that contribute to that background's estimate only), `BETA_`,
`SE_`, `Z_`, `P_<anc>`, `I2_STRATA_<anc>`, `N_STRATA_<anc>`; and `Q_HET_NAIVE`, `DF_HET_NAIVE`,
`P_HET_NAIVE`, `I2_NAIVE`, a Cochran's Q across the pooled background estimates that ignores their
covariance (named apart from the adapter's covariance-aware `Q_HET` / `P_HET` / `I2`). A variant
(or a background) in fewer than two strata is not pooled: its estimates are `NA`. Each stratum is weighted by its
`SE_P_TOTAL` / `SE_P_<anc>` (decision SP-4, 1 Dec 2026), so the pooled `SE_TOTAL` / `SE_<anc>` and `P_TOTAL` / `P_<anc>`
follow from the strata's reported (corrected) p-values; when a stratum's table has no `SE_P_*` (written before
1 Dec 2026) every stratum is weighted by its model SE, and the log and `## se_source=` say so. `TESTABLE_TOTAL` /
`TESTABLE_<anc>` (decision SP-3): 1 when every stratum estimate pooled into it is testable, else 0; `NA` when not pooled.
`##` lines: `strata`, `strata_skipped`, `backgrounds`, `method`, `sorted_on`, `P_JOINT`, `se_source`, `validity_floor`,
`model`, `covariates`, `heterozygosity`, and for a survival trait `relatedness`, `study_term` and `study_groups` (one line
each when the strata agree, `<key>_<stratum>` otherwise). A reader
that picks a P column by default (the QQ / Manhattan / regional plots and the Nextflow lambda and Miami
steps, all through `bin/sumstats_utils.R`; `bin/filter_gwas_results.py`, the local-ancestry PRS fallback,
GxG hit selection, the Nextflow region and MAGMA steps) reads the `## P_JOINT=` line: on this file it takes
`P_TOTAL` and refuses an explicit `P_JOINT` (30 Nov 2026).

`--se_source auto|p|model` (10 Dec 2026) picks the SE that weights the strata.
- `auto` (the default, unchanged) uses `SE_P_*` when every stratum has it, and otherwise the model SE.
- `p` requires `SE_P_*`.
- `model` always uses the model SE, which is METAL's STDERR scheme and the common-practice route.

The choice is stated in `## se_source=`.

## The common-practice engine's tables (`bin/common_practice_gwas.sh`, 10 Dec 2026)

The common-practice engine (SAIGE or SPACox per stratum; `docs/COMMON_PRACTICE_2X2.md`) writes
`gwas_common_practice/<trait>/<stratum>.sumstats.gz`. It has exactly the standard-model columns above and no `P_JOINT`.

- **Effects** are per ALT allele of `ID`.
- **P_TOTAL** is the tool's saddlepoint p, and **P_TOTAL_NORMAL** is its normal-approximation p.
- **For SPACox**, `BETA_TOTAL` is the one-step score estimate `Stat / Var`, with `SE_TOTAL = 1 / sqrt(Var)`.

Its `## key=value` lines add:
- `engine=common_practice`
- `tool=`
- `pcs=`
- `relatedness=`
- `p_source=`
- `min_mac=`
- `genotypes=`
- `samples=`
- `allele_mismatch=` (the tool rows dropped because their alleles match neither REF/ALT order)

The tool's raw output stays next to the table, in `<stratum>/raw/`. The strata are pooled with
`meta_analyze_strata.R --method fixed --se_source model`.

## The study term's tables (survival traits with `COX_STUDY_TERM`, 1 Dec 2026)

The adapter writes, next to a stratum's results (`results/gwas/<trait>/<stratum>/chr<N>.*`), and STEP 2 gathers per trait
(`results/gwas/<trait>/*.tsv`, every analysed stratum; the groups and merges from chromosome 1, which every chromosome
repeats; the sensitivity rows from every chromosome):

| file | rows | columns |
|---|---|---|
| `study_groups.tsv` | one per study group among the analysed children | `STRATUM TRAIT STUDY_TERM study_group n events enrol_start enrol_end group group_n group_events`: the study group's children and events, its enrolment period (`NA` when no merge was needed, so the periods were not read), the group it is in after the merges, and that group's children and events |
| `study_merges.tsv` | one per merge (header only when none) | `STRATUM TRAIT step merged merged_events merged_period into into_events into_period overlap_years overlap_share gap_years rule new_group new_events new_period`: the group merged, the one it joined, the years of overlap of their periods (`NA` when they do not overlap) or the gap between them (`NA` when they do), why (`rule`: which group went first and which tie-break chose the target), and the merged group |
| `study_term_sensitivity.tsv` | one per lead SNP (`P_TOTAL` or `P_JOINT` below `LEAD_SNP_P` in the main model; with `VARIANT_INCLUDE`, every listed variant) | `STRATUM CHR POS ID REF ALT N MAC_STRATUM EAF`, then `BETA_TOTAL SE_TOTAL P_TOTAL` (and `P_JOINT`, tractor model) under the main form, then under the other form, with the suffix `_STUDY_STRATA` (Cox stratified on the study group) or `_STUDY_COVARIATE` (the study group as a factor covariate), then `SAME_DIRECTION` (yes / no / NA: `BETA_TOTAL` of the same sign, neither 0) and `TESTABLE_TOTAL`. `##` lines: per chromosome the stratum, `n`, `n_events`, both models, the selection, the study groups, both covariate lists and the sensitivity null's warnings; per trait the forms, the strata gathered and the selection |

## The MR-MEGA input (`bin/sumstats_to_mrmega.py`)

One file per stratum, `results/mrmega/<trait>/<S>.mrmega_in.tsv`, MR-MEGA's column names:

| column | from |
|---|---|
| `MARKERNAME` | `ID` |
| `CHROMOSOME`, `POSITION` | `CHR` (without `chr`), `POS` |
| `EA`, `NEA` | `ALT`, `REF` |
| `EAF`, `N` | `EAF`, `N` |
| `BETA`, `SE` | `BETA_TOTAL`, and `SE_P_TOTAL`, the SE that agrees with the corrected `P_TOTAL` (decision SP-4, 1 Dec 2026; a table written before then gives `SE_TOTAL`, and the header and the log say so); rows without them are left out; MR-MEGA runs with `--qt` |

Its `##` lines name the sources (`beta_source=BETA_TOTAL`, `se_source=SE_P_TOTAL (...)`, `ea=ALT`,
`nea=REF`, the input file, the stratum) and how many rows passed the orientation check: with the
bundle's `.bim` (`--variants`), every row found there (by chromosome, position and allele pair)
must have `NEA` = its ref and `EA` = its alt, or the conversion stops. MR-MEGA is given copies
without the `##` lines. `slurm/submit_mrmega.sh` writes `<trait>.mrmega.result.tsv` (K >= 3 strata;
`##` lines: method, pc_axes, K, strata, beta_source, se_source) or, for K = 2, `<trait>.fixed_effect.tsv`
("pc_axes=0: fixed-effect meta-analysis, not MR-MEGA"; columns `MARKERNAME CHROMOSOME POSITION EA NEA N
BETA SE P N_STRATA`; a variant in one stratum only, `N_STRATA` 1, is not pooled: `BETA`, `SE`, `P` are `NA`,
as in the pooled file). `bin/mrmega_lead_snps.sh` reads either layout by column name.

Beside each result, `<trait>.testable.tsv` (decision SP-3, 1 Dec 2026): one row per variant, `MARKERNAME N_STRATA
N_UNTESTABLE UNTESTABLE_STRATA TESTABLE`, where `TESTABLE` is 1 only when every stratum estimate that entered the
meta-analysis is testable (its `TESTABLE_TOTAL` 1) and `UNTESTABLE_STRATA` names the others (`none`); `##` lines: the
strata's `model`, the rule, the trait (from the per-stratum `<S>.testable.tsv`). `bin/mrmega_lead_snps.sh` keeps a lead of
a survival or binary trait only when its `TESTABLE` is 1, names and counts the others (log and the list's `#` line), and
refuses a result without this file unless `--no_validity_floor`.

## MultiSuSiE fine-mapping (`bin/multisusie_*.py`, `bin/run_multisusie.py`, 15 Dec 2026)

Per trait, under `results/multisusie/<trait>/` (SLURM) or `<outdir>/fine_mapping/multi_ancestry/<trait>/multisusie/`
(Nextflow, the merged files prefixed `<trait>.multisusie.`). The method, the rules and the settings:
[`docs/methods/MULTISUSIE.md`](methods/MULTISUSIE.md). Every table starts with `##` lines (below); `fread` skips them.
`.` is an empty cell.

**`inputs/strata.tsv`** (`bin/multisusie_inputs.R`), one row per stratum: `STRATUM MODEL N N_EVENTS VARY VARY_RAW
VARY_SOURCE SAMPLES SAMPLES_MD5 NULL_MODEL NULL_MD5 SUMSTATS`. `N` and `N_EVENTS` come from the stratum's null model
and must equal its table's `## n=` and `## n_events=`. `VARY` is the variance of the covariate-residualized phenotype
(quantitative; `VARY_RAW` is the raw outcome variance beside it) or 1 (survival). `VARY_SOURCE` says how it was
computed. `SAMPLES` is `<S>.samples.txt`, the tested samples in the null model's order (the LD is computed on these).

**`windows.tsv`** (`bin/multisusie_windows.py`), one row per fine-mapped window: `WINDOW_ID` (`chr<N>_<start>_<end>`),
`CHR START END`, `CENTRAL_START CENTRAL_END` (the central part, which must hold a hit), `N_HITS`, `LEAD_ID LEAD_P
LEAD_SOURCE` (the smallest p among its central hits and where it came from: a stratum, `meta`, or both, `;`-joined),
`HIT_IDS`, `REASON` (the same in words), `ROWS_<S>` (the stratum's rows inside the window). `##` lines: `trait`,
`model`, `strata`, `rule` (the hit rule with its thresholds), `meta` (the pooled file and its method, or `computed`),
`validity_floor` (the `TESTABLE_TOTAL` rule, or `not applied (quantitative trait)`), `windows` (length, step, the
central part), `exclude` (the long-range-LD regions), `counts`. An empty `windows.tsv` (header only) means no hit.

**`hits.tsv`**: every variant that met a p-value rule: `ID CHR POS P_MIN SOURCE STATUS WINDOW_ID`, where `STATUS` is
`hit`, `excluded_long_range_ld` (inside `MSUS_EXCLUDE`: not used) or `untestable` (a hit only through a test whose
`TESTABLE_TOTAL` is not 1: not used), and `WINDOW_ID` is the window it chose (`.` for the others). Same `##` lines as
`windows.tsv`.

**`windows/<WINDOW_ID>/<S>.sumstats.tsv.gz`** (SLURM; Nextflow keeps them in the task): the stratum's rows inside the
window, with the columns MultiSuSiE reads (`STRATUM CHR POS ID REF ALT N MAC_STRATUM EAF BETA_TOTAL SE_TOTAL P_TOTAL
TESTABLE_TOTAL SE_P_TOTAL`) and the stratum table's own `##` lines first.

**`windows/<WINDOW_ID>/pip.tsv`** (`bin/run_multisusie.py`), one row per variant fine-mapped in the window:

| column | what |
|---|---|
| `ID`, `CHR`, `POS`, `REF`, `ALT` | the variant (`ID` = `chr:pos:ref:alt`; effects per ALT allele, as in the GWAS tables) |
| `PIP` | the posterior inclusion probability in this window |
| `POST_MEAN_<S>`, `POST_SD_<S>` | the posterior mean and SD of its effect in stratum S (the one-step `BETA_TOTAL` scale; log hazard ratio for a survival trait) |
| `CENSORED_<S>` | why the variant carries no information in S: `absent` (not in the table), `no_estimate` (no `BETA_TOTAL` / SE), `mac` (`MAC_STRATUM` below `MSUS_MAC_MIN`), `untestable` (survival: `TESTABLE_TOTAL` not 1); `.` when it is used |
| `CS_ID` | the credible set it belongs to (`<WINDOW_ID>_L<k>`, k the single effect), `.` for none |
| `IN_CENTRAL` | 1 when the variant is in the window's central part |
| `WINDOW_ID` | the window |

**`windows/<WINDOW_ID>/credible_sets.tsv`**, one row per credible set: `WINDOW_ID CS_ID SIZE COVERAGE PURITY PURITY_FLAG
LEAD_ID LEAD_PIP N_IN_CENTRAL VARIANTS`. `COVERAGE` is the set's own probability (at least `MSUS_COVERAGE`).
`PURITY` is the pipeline's: the smallest |r| over pairs of its variants, each pair's r taken as the largest over the
strata where both are uncensored. `PURITY_FLAG` is `low` below `MSUS_PURITY_FLAG`; such a set is kept, never dropped.
`LEAD_ID` is the variant with the largest single-effect probability in the set and `LEAD_PIP` is its PIP.
`VARIANTS` lists the set's variants in order of that probability, comma-separated.

`##` lines of both window tables:

- `trait`, `model`, `window` (its span, central part and reason);
- `method` (MultiSuSiE, the package commit, the sha256 of its module);
- `settings` (L, rho, coverage, `low_memory_mode`, the MAC and MAF rules, the residual-variance setting, the survival
  population size, the covariate-adjusted LD, `max_iter`, the purity flag);
- `inputs_b`, `inputs_s` (`BETA_TOTAL`; `SE_P_TOTAL`, with the `SE_TOTAL` fallback counted);
- `quantitative` or `survival` (how `varY` and the population size were set);
- `converged` (`true` / `false`) and `niter`;
- `residual_variance` (`estimated (the package's)`, `fixed at varY (--residual_variance auto, survival trait)`,
  `fixed at varY`, or `fixed at varY (refit: ...)` after a failed fit);
- `n_variants`, `strata_fitted`, `n_strata_fitted` (the merge counts windows fitted on one stratum and refuses a
  window without this line);
- `memory` (the window's estimated need and the task's limit, or that it was not known);
- `ld_max_change` (per stratum, the largest change in |r| from regressing the null model's covariates out of the
  genotypes);
- one `stratum_<S>` line per stratum: N, events, `varY` and its source, the population size, the residual variance,
  the variants used, each censoring count, the `SE_TOTAL` fallbacks, the LD's samples and covariates;
- `note` lines, one per remark (e.g. a stratum with no uncensored variant in the window);
- `input_sha256` (`windows.tsv`, `strata.tsv`, each slice, each stratum's samples and covariates files); the merge
  refuses a window whose `windows` sha256 is not that of the `windows.tsv` it merges.

**`pip.tsv.gz`** (`bin/multisusie_merge.py`), one row per variant over all windows: `ID CHR POS REF ALT PIP PIP_RULE
PIP_WINDOW N_WINDOWS CS_ID CONVERGED`, then `POST_MEAN_<S> POST_SD_<S> CENSORED_<S>` per stratum.

- `PIP_RULE` is `central` (the PIP of the window whose central part holds the variant) or `min_of_<k>` (no
  fine-mapped window has it centrally: the smallest of its k PIPs).
- `PIP_WINDOW` is the window the row's values come from.
- `N_WINDOWS` is how many fine-mapped windows had the variant.
- `CONVERGED` is that window's convergence (`true` / `false`).

**`credible_sets.tsv`** (Nextflow: also `.flat.tsv` without the `##` lines), one row per credible set of every window:
`WINDOW_ID CS_ID CS_STATUS SIZE COVERAGE PURITY PURITY_FLAG LEAD_ID LEAD_PIP N_IN_CENTRAL VARIANTS CONVERGED`.
`CS_STATUS` is one of:

- `central`: the lead is in its window's central part. These are the sets the trait reports.
- `edge_dup`: the lead is off-centre and another fine-mapped window has it centrally, so that window reports it.
  Listed, not counted.
- `edge`: the lead is off-centre and no fine-mapped window has it centrally. Counted and flagged.

`##` lines of the merged tables:

- `trait`, `rule` (the PIP rule), `credible_sets` (the `CS_STATUS` rule);
- `method` and `settings` (the windows' own; windows fitted with different settings stop the merge);
- `windows` (how many, how many not converged);
- `windows_sha256` (the `windows.tsv` every window was fitted from) and `single_stratum_windows` (how many, and which,
  were fitted on one stratum);
- `counts` (variants, PIP > 0.5, PIP > 0.9, the credible sets reported and how many of them are flagged `low`);
- the plan's lines prefixed `windows_` (`windows_strata`, `windows_model`, `windows_rule`, `windows_meta`,
  `windows_validity_floor`, `windows_exclude`).

## Genotype dose: hard calls in every stratum, including k = 1

One rule for every stratum (decision M-06):

- The allele dose an ancestry term carries is the **hard-call** count of ALT alleles on that
  ancestry's haplotypes, from the phased genotypes (`GT`) that local ancestry was called on: the
  Tractor `dosage` files, 0, 1 or 2 per sample, alongside the `hapcount` files (the number of
  haplotypes of that ancestry, 0, 1 or 2).
- This holds for a stratum with one ancestry (k = 1, e.g. EUR) too: its single dose term is the
  hard-call genotype from the same phased calls. It does **not** switch to the imputed dosage
  (`FORMAT/DS` of the dosage VCFs), so a k = 1 stratum's effect sizes are on the same scale as the
  ancestry-specific effects of a k = 2 or 3 stratum, and the pooled meta-analysis combines like
  with like.
- The imputed dosages (`FORMAT/DS`, and the per-haplotype `FORMAT/HDS`) stay in the handoff bundle
  for reporting and for any later dosage-based analysis; no step of this pipeline reads them into a
  model.
- Consequence to state in methods: imputation uncertainty is not carried into the effect
  estimates (a hard call is used where the imputed dosage was, say, 1.4). Quality filtering
  happened upstream with MagicalRsq-X (`docs/HANDOFF_CONTRACT.md`, rule 5).

## One sample key

The `.fam` IID is the only sample key (`docs/HANDOFF_CONTRACT.md`, rule 1): VCF header sample IDs,
`.fam` IID and `phenotypes.tsv` IID / `sample_id` must agree. `bin/check_handoff_bundle.sh` refuses a
bundle where they do not, with `sample ID mismatch: <file> vs fam: ...`, and names PLINK's FID_IID
VCF export (sample names such as `F_S001_S001`) when that is the cause. With `--qc-dir` (or
`GWAS_QC_DIR` set) it also files `handoff_sample_ids` (PASS or FAIL) and a sample-accounting row.

## `## key=value` lines

A table may start with lines `## key=value` (no tab in them) before its column header:

| key | written by | value |
|---|---|---|
| `stratum`, `trait`, `model`, `n` | the adapter, every table | the stratum, the trait, the model (binary, quantitative, survival) and the samples in the null model |
| `n_events` / `n_cases` | the adapter, every table of a survival / binary trait | the events (`<event column>` = 1) / cases among those samples (30 Nov 2026) |
| `method` | the adapter, every table | the tests (conditional Tractor score test + total-dose 1-df test) and the null model actually fitted (GENESIS logistic / linear, with or without the GRM; Cox with coxme frailty on the GRM as given, Breslow ties, or Cox without it) |
| `assoc_model` | the adapter, every table (30 Nov 2026) | `tractor (...)` or `standard (...)` (`--assoc_model`) |
| `spa` | the adapter, every table | the 1-df correction: `retrospective SPA (SPAmix-local ...)` (survival default), `empirical SPA (SPACox ...)`, `fastSPA (Bernoulli ...)` (binary), `SPAGRM (Xu et al. 2025, PMID 39915470; R package GRAB <version>) for P_TOTAL ...` (`SURVIVAL_RELATEDNESS=spagrm`, 2 Dec 2026: there `P_TOTAL_NORMAL` is the normal p of the Cox information's z, which treats the relatives as independent), or `none: normal approximation` (quantitative, or switched off), with the cutoff |
| `p_joint` | the adapter, tractor tables | how `P_JOINT` is made: the score test, the refit threshold and method (coxph / glm, Firth rule), or why there is no refit; `not tested (SURVIVAL_RELATEDNESS=spagrm ...)` under SPAGRM |
| `tractor_terms` | the adapter, tractor tables of `SURVIVAL_RELATEDNESS=spagrm` (2 Dec 2026), after `p_joint` | why the Tractor terms are `NA`: SPAGRM tests one genotype per variant (the total dose, `P_TOTAL`); `BETA` / `SE` / `Z` / `P_<anc>` and their `_NORMAL`, `SE_P_`, `EV_CARRIER_` and `TESTABLE_` columns, `P_JOINT`, `P_HET` and `I2` have no published SPAGRM form, so they are not tested rather than tested with a correction that treats relatives as independent; `MAC_<anc>` and `EAF_<anc>` are kept |
| `P_JOINT` | the adapter, tractor tables of `SURVIVAL_RELATEDNESS=spagrm` (2 Dec 2026), after `tractor_terms` | `not tested (SURVIVAL_RELATEDNESS=spagrm: the Tractor terms are NA, ## tractor_terms=); P_TOTAL is this table's test`: the machine-readable line (as the pooled file's `## P_JOINT=Fisher ...`) from which every reader that picks a P column (`bin/sumstats_io.R` / `sumstats_utils.R`: the plots; `filter_gwas_results.py`; GxG; the Nextflow fine-mapping, MAGMA and GxG modules) takes `P_TOTAL`, refuses an explicit `P_JOINT`, and STEP 2 plots no `P_JOINT` QQ; the LA-PRS refuses such a table (no per-ancestry betas) |
| `exact_refit` | the adapter, every table (10 Dec 2026), the last `##` line | the layered rule in words: the screen (`P_TOTAL`, `P_<anc>`, `P_JOINT_ACAT`, and `P_JOINT` when it is the likelihood-ratio refit; the standard model: `P_TOTAL`), `REFIT_SCREEN_P`, the fit of this route (coxph with Firth rule; coxme; glm; lm; the GLS copy; or why none), and what the exact columns hold; `off (REFIT_SCREEN_P=0)` when switched off |
| `validity_floor` | the adapter, every table; `meta_analyze_strata.R` (pooled file: the all-strata rule) | the `TESTABLE_*` rule (MAC and events / cases among carriers) |
| `validity_floor_filter` | the adapter's `significant.tsv`, `heterogeneous.tsv`, `<anc>_specific.tsv` (1 Dec 2026, SP-3) | which flag each list's P column was read through, and how many variants were left out as untestable; for a quantitative trait, `not applied` |
| `se_source` | `meta_analyze_strata.R` (pooled file), `sumstats_to_mrmega.py`, `submit_mrmega.sh` (1 Dec 2026, SP-4) | the SE each stratum was weighted by: `SE_P_TOTAL` / `SE_P_<anc>` (p-consistent), or the model SE when an input had none |
| `null_warnings` | the adapter, only when the null fit warned | the fit's warnings, ` \| `-separated (e.g. coxph's "coefficient may be infinite", with the covariate named) |
| `relatedness` | the adapter, every survival table (1 Dec 2026; decisions GW-11, RL-1, auto) and every binary table with `BINARY_RELATEDNESS` (2 Dec 2026), after `validity_floor`; `meta_analyze_strata.R` (pooled file) | which model handled relatives, and why: the model's word first (`unrelated`, `frailty`, `none`), then, in brackets, the reason from step 1a's decision table (the analysis's share removed and the rule), then the model in words. E.g. `unrelated (SURVIVAL_RELATEDNESS=auto: 2 of 812 candidates (0.25 %) leave the unrelated set at kinship > 0.0884, at most SURVIVAL_REMOVED_WARN_SHARE 0.05 (5.00 %)): Cox (coxph) on this analysis's unrelated set unrelated.EUR.kept.txt: of each pair with kinship > 0.0884 (2nd degree or closer) one sample was removed before any fit, among this analysis's candidates, without the phenotypes (ties: the lower call rate, then the seeded random pick, seed 20261201); no GRM in the null`, or `frailty (SURVIVAL_RELATEDNESS=auto: 60 of 800 candidates (7.50 %) would leave ..., more than ...): Cox mixed model (coxme) with a frailty on the GRM, every sample, relatives kept; no joint-test refit, and the saddlepoint's CGF ignores the relatedness (SPAGRM, PMID 39915470, ...)`; with an explicit `SURVIVAL_RELATEDNESS=unrelated` / `frailty` the bracket says so. `spagrm (SURVIVAL_RELATEDNESS=spagrm): Cox (coxph) on every sample, relatives kept, no frailty; P_TOTAL by SPAGRM (GRAB <version>) on the sparse GRM of <GRM file> above 0.05 (<pairs> related pair(s) among <n> samples in <k> families (size: ...)) and the pairwise IBD probabilities (<source>); no joint-test refit, the Tractor terms not tested` (2 Dec 2026). A **binary** table carries the line too since 2 Dec 2026 (`BINARY_RELATEDNESS`): `unrelated (BINARY_RELATEDNESS=auto: ... at most ...): logistic regression (the GENESIS null without the GRM) on this analysis's unrelated set ...; no GRM in the null, so the fastSPA saddlepoint and the joint-test refit apply`, or `grm (BINARY_RELATEDNESS=auto: ... more than ...): the GENESIS logistic mixed model with the GRM, every sample, relatives kept; P_JOINT is the score test, uncorrected: there is no likelihood-ratio refit with a GRM ...`. The share is the analysis's, so every chromosome of a stratum carries the same line, and the pooled file one line per stratum when they differ (`relatedness_<stratum>`). Without `--survival_relatedness` (a run by hand): `frailty on the GRM (coxme), every sample ...` or `none: ...`. Quantitative tables, and binary tables without `--binary_relatedness` (a run by hand), have no such line (the GRM in the GENESIS null, unchanged) |
| `heterozygosity` | the adapter, every table (1 Dec 2026; QC-3), after `sample_subset`; `meta_analyze_strata.R` (pooled file) | the bundle's heterozygosity outliers among the analysis's samples: `outliers excluded (robust \|z\| > 4 within the GrafAnc group): 2 of 812 (1 outlier_high_F, 1 outlier_low_F); the review group (3 < \|z\| <= 4) kept: 5; heterozygosity_flags.tsv` (`HET_OUTLIERS=exclude`), `everyone kept (HET_OUTLIERS=keep, the sensitivity arm): ...` (`keep`), or `not applied: no --het_flags ...` |
| `sample_exclusion` | the adapter, every table of a run with a list (2 Dec 2026; none without one, as `sample_subset`), after `sample_subset`, before `heterozygosity`; `meta_analyze_strata.R` (pooled file: `sample_exclusion_<stratum>`, as each stratum counts its own) | the owner's sample exclusions (`EXCLUDE_SAMPLES`, below): `EXCLUDE_SAMPLES excluded_samples.tsv: 3 sample(s) listed (ids md5 <32 hex>); 1 of them among the 812 samples here, left out`. The md5 is of the listed IDs, sorted and unique, one per line: STEP 2b (`slurm/submit_mrmega.sh`) refuses a stratum's table whose md5 is not this launch's list (a table without the line passes only when this launch has no list) |
| `study_term` | the adapter, every survival table (1 Dec 2026), after `relatedness`; `meta_analyze_strata.R` (pooled file) | the study term of the main model, in words, and the sensitivity form fitted for the lead SNPs: `strata (the main model, decided 1 Dec 2026): Cox stratified on study_group, a baseline hazard per study group and one SNP effect from all of them; sensitivity, for the lead SNPs (study_term_sensitivity.tsv): study_group as a factor covariate (reference: the largest group)` (`COX_STUDY_TERM=strata`), `covariate (the main model): ...` (`=covariate`), `strata on study_group: a no-op here, one study group ...`, or `none: no study term ...` (`=none`, or `--study_term` not given: the Nextflow path). The same in every stratum (except a no-op), so the pooled file keeps it once |
| `study_groups` | the adapter, every survival table (1 Dec 2026), the last line; `meta_analyze_strata.R` (`study_groups_<stratum>`) | the study groups the model used, after any merge, each with its children and events, the number of merges with `MIN_EVENTS_PER_STUDY` (and the periods file), and, for the covariate form, the factor's reference group; e.g. `COG_P9900 (n=60, events=37); SJ_TXV (n=40, events=31); COG_AALL0232_0331+REDIAL (n=60, events=32); 1 merge at MIN_EVENTS_PER_STUDY=10 (enrolment periods from study_periods.tsv; each merge in study_merges.tsv)`; `not used (no study term)` without one. The same on every chromosome of a stratum (the combine step checks it), per stratum in the pooled file |
| `covariates` | the adapter, every table; kept once by the combine step; `meta_analyze_strata.R` | the covariate list the null model used, global-ancestry columns included (`none` when there are none); `covariates_<stratum>` per stratum in the pooled file when the strata differ |
| `strata` | `meta_analyze_strata.R` (pooled file) | the strata pooled |
| `model` | `meta_analyze_strata.R` (pooled file; 1 Dec 2026) | the strata's model line, carried so the readers of the pooled file know whether the validity floor applies |
| `method`, `sorted_on`, `P_JOINT` | `meta_analyze_strata.R` (pooled file) | how it pooled (IVW fixed effect, or metafor REML random effects), the column it is sorted on, and what its `P_JOINT` is (Fisher's combination) |
| `strata_skipped` | `meta_analyze_strata.R` (pooled file) | the strata left out because they were skipped below `MIN_STRATUM_N` (`none` when none) |
| `backgrounds` | `meta_analyze_strata.R` (pooled file) | the ancestry backgrounds pooled (from the `BETA_<anc>` columns) |

`data.table::fread` skips these lines by itself; `bin/sumstats_io.R` reads them
(`sumstats_meta()`) and writes them (`fwrite_sumstats()`); `bin/sumstats_utils.R` (the plots' reader) and
`bin/filter_gwas_results.py` skip them by count and read the `## P_JOINT=` line.

## Step 0's sex review (`results/qc/sex_review.tsv`, 2 Dec 2026)

Written by the launcher (`slurm/submit_full_pipeline.sh`, step 0's bundle intake) at every launch that is not a dry run,
always (header only when nothing is to review, or the bundle has no sex check), so a review of another bundle is never
left behind; a copy goes into the run record (`results/run_record/<run_id>/sex_review.tsv`). One file for every
`RUN_LABEL`, as step 0's other outputs (`results/pcair/`, `results/strata/`). **Nobody is removed by it**: the owner
reads it and chooses, with `EXCLUDE_SAMPLES` (below). `docs/WORKFLOW.md` section 10, "Step 0".

It compares the harmonization run's sex check (the bundle's `qc/sex_check.tsv`: per sample, the sex from the genotypes of
its own chip's chromosome X against the reported sex upstream; `docs/HANDOFF_CONTRACT.md`) with the phenotype file's sex
(`SEX_COL`, default `sex`, coded per `SEX_CODES`, default `male:1,female:2`; `NA` or empty is unknown, and a value the codes
do not name stops the launch). A sample is listed when

- the harmonization check flagged it (`sex_check_status` `PROBLEM`: its genotype sex is not the reported sex, or is
  ambiguous), or
- its genotype sex (`male`, `female`, or `ambiguous`: chromosome X F between the female and the male cut-offs upstream)
  is not the phenotype file's `male` / `female`.

Not compared, so never listed for it: `TOO_FEW_X_SNPS` (too few informative X SNPs: no genotype sex) and a sample whose
phenotype sex is unknown. `## key=value` lines come first: `table`, `rule`, `sex_check` (the file read, or why there is
none), `phenotype` (the file, `SEX_COL`, `SEX_CODES`), `counts` (the line of the launch log and of `params.tsv`'s
`SEX_REVIEW`), `run`, `next` (how to exclude). Then the columns:

| column | what |
|---|---|
| `sample_id` | the sample (the `.fam` IID) |
| `platform` | the genotyping chip whose chromosome X gave the genotype sex |
| `genotype_sex` | `male`, `female` or `ambiguous`, from the chip's chromosome X (upstream `plink --check-sex`) |
| `phenotype_sex` | `male`, `female` or `unknown` from `SEX_COL` and `SEX_CODES`; `not in the phenotype file` when it has no row |
| `reported_sex`, `reported_sex_source` | what the harmonization check compared with (`male`, `female`, `unknown`; from `reported_sex_file`, `fam` or `none`) |
| `F`, `x_snps`, `y_calls` | the chromosome X inbreeding coefficient, the informative X SNPs called for the sample, its called Y genotypes (`NA`: no Y SNP on the chip) |
| `sex_check_status` | the harmonization status: `PROBLEM`, `OK`, `NO_REPORTED_SEX` |
| `flagged_by` | `sex_check` (the harmonization check only: the phenotype file agrees with the genotypes, or has no sex for it), `phenotype` (the phenotype file only), `both` |
| `reason` | in words, e.g. `flagged by the harmonization sex check: the genotypes say male (chromosome X F 0.99), but the reported sex is female (from the input .fam); the phenotype file says male (sex = 1), as the genotypes do`, or `the genotypes say male (chromosome X F 0.95), but the phenotype file says female (sex = 2); the harmonization sex check did not flag it (OK: the reported sex is male, from the input .fam)` |

## The sample exclusion list (`EXCLUDE_SAMPLES`, 2 Dec 2026)

A plain text file: one sample ID per line, the first word; the rest of the line, after a tab or a space, is its reason
(optional); `#` lines and blank lines are ignored; a first line `sample_id reason` (or `IID ...`) is a header. An ID
twice is refused. `bin/make_exclusion_list.sh` writes it from the sex review (`--all`, or `--ids A,B,...`; `--append`
adds), header `sample_id<TAB>reason` and the review's reason for each unless `--reason` gives one. The launcher reads it
as every step does (`bin/slurm_utils.sh` `exclusion_rows`, `bin/qc_assert.R` `read_sample_exclusions`), refuses an ID
that is not a sample of the bundle (its `.fam`), and writes the list it applies into the run record,
`excluded_samples.tsv`: `##` lines (`table`, `source` and who set it, `n`, `ids_md5`, `cohort`), then `sample_id reason`
(`(no reason given)` where there was none). Every job of the launch reads that copy (`GWAS_EXCLUDE_FILE`). The listed
samples leave the GWAS (accounting step `sample_exclusion`, `## sample_exclusion=` above every table, `n_excluded_samples`
in `run_counts.tsv`), the unrelated sets of step 1a (not candidates), GxG (`gxg_sample_exclusion`, `sample_exclusion` in
`<prefix>.gxg.analysis.tsv`) and PRS validation (`prs_validation_sample_exclusion`, `sample_exclusion` in
`<prefix>.validation_analysis.tsv`).
