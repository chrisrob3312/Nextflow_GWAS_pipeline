# simstudy/meta: the meta layer

| id | function | file | needs | tests written |
|---|---|---|---|---|
| `meta.fe` | `ss_meta_fe` | `meta_methods.R` | stratum rows of one upstream method | `fe`, `het` (Cochran's Q) |
| `meta.re2` | `ss_meta_re2` | `meta_methods.R` | the same | `re2` |
| `meta.mrmega` | `ss_meta_mrmega` | `meta_methods.R` | the same + the `MR-MEGA` program | `mrmega`, `mrmega_het_anc`, `mrmega_het_res` |
| `meta.megare2` | `ss_meta_megare2` | `meta_methods.R` | stratum rows + the sibling mega rows | `mega_re2`, `acat` |
| `mega.hetjoint` | `ss_mega_hetjoint` | `mega_hetjoint.R` | the dataset (reads genotypes) | `mega_main`, `mega_het`, `mega_joint`, `acat` |

The formulas, with their sources, are in the header of each file. In short:

- **Fixed effect**: inverse variance, the arithmetic of `bin/meta_analyze_strata.R`.
- **RE2** (Han & Eskin 2011): the likelihood ratio against "no mean effect and no heterogeneity". `p` uses the exact
  null distribution of the statistic for the variant's number of strata with equal variances (a one-dimensional
  integral, no Monte-Carlo table); `p_base` is the paper's asymptotic 50:50 chi-square mixture, which is conservative
  for few strata (rejection rate 0.027 at 0.05 with 2 strata, 0.032 with 5, in `tests/cmp/test_meta.R`).
  `re2_null=asymptotic` reports the mixture instead. The statistic equals the fixed-effect z squared whenever the
  estimated heterogeneity is zero. Not cross-checked against the METASOFT program (it could not be downloaded here).
- **MR-MEGA**: the program, with `min(pcs, k - 3)` axes (`pcs` default 3) and at least 4 strata: MR-MEGA 0.2 tests a
  variant only when it has at least axes + 3 cohorts (verified by running it). Allele frequencies come from the
  dataset; the axes are computed from the tested variants only.
- **mega + RE2** (`meta.megare2`): the pooled total-dose test's statistic plus RE2's heterogeneity part of the same
  method's strata, same null as RE2. Its `acat` row is the Cauchy combination of the mega p and Cochran's Q p.
- **Pooled main + heterogeneity** (`mega.hetjoint`): one pooled null model; per-group score vector and covariance;
  `mega_joint = mega_main + mega_het` exactly. Relatives enter through a kinship term in the score covariance that is
  zero without relatives. No saddlepoint or Firth step: it is a plain score test (its `features=melded` registry
  argument is not used).

Arguments: `test` (which upstream test to pool; default `total`), `re2_null`, `pcs`, `group_min_mac` (10),
`kinship_variance` (TRUE; time to event: delayed entry from `tte_entry__r<NNN>` is honoured, counting-process risk sets), `groupvar` (TRUE: quant/mrd fit one residual variance per ancestry group by iterative weighted least squares; groups under 10 people join the largest), `variants`, `min_n`, `min_events`.

Tests: `Rscript simstudy/tests/cmp/test_meta.R` (formulas, known answers, agreement with metafor / R's score tests,
null calibration); `Rscript simstudy/tests/cmp/test_real_tools.R` runs MR-MEGA when it is installed.
