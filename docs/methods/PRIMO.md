# PRIMO: association patterns across the GWAS and several QTL studies

Status: 18 Dec 2026. What runs, what it was checked against, and what was **not** checked.

## Method and software

- Gleason KJ, Yang F, Pierce BL, He X, Chen LS. Primo: integration of multiple GWAS and omics QTL summary
  statistics for elucidation of molecular mechanisms of trait-associated SNPs and detection of pleiotropy in
  complex traits. *Genome Biol* 2020;21:236. PMID 32912334, doi:10.1186/s13059-020-02125-w.
- R package Primo 0.2.1, github.com/kjgleason/Primo (GPL-3), pinned at commit
  `431adf58a93041c54ac8aae7337d4a57e146bef0`.
- Primo needs `limma` (Bioconductor) and `lcmix` (R-Forge). There is no conda package for either Primo or
  lcmix. The lcmix copy we use is the GitHub mirror `rforge/lcmix`, subdirectory `pkg`, pinned at commit
  `e076ba483d332fc372ec500ea6be7af42a3be1bb`. The install lines are in `envs/gwas-r.yml` and
  `modules/local/primo/environment.yml`.

For each variant, Primo gives the posterior probability of each of the 2^d association patterns, that is, which
of the d studies the variant is associated with. Each study is modelled as a two-group mixture. The correlation
between studies (Gamma) is estimated from variants that look null in every study, so overlapping samples are
allowed for.

## What the pipeline adds, and what it does not

`bin/run_primo.R` calls the package and computes no posterior itself. Its jobs are these:

- It reads one aligned table (`SNP CHR POS` plus `<study>.BETA`/`<study>.SE`, or `<study>.P`). The studies must
  already be on the same effect allele.
- It checks the input and **refuses** in each of these cases:
  - fewer than 100 complete variants;
  - more than 10 studies;
  - duplicate SNP IDs;
  - missing columns;
  - incomplete rows, unless `--drop-incomplete` is given;
  - a Gamma matrix that is not symmetric, does not have a unit diagonal, or is not positive definite;
  - `--ld` given without `--lead-snps`, or the reverse;
  - an LD matrix that does not cover every candidate and lead.
- In `tstat` mode, `--dfs` is required and has no default. Use the residual degrees of freedom of each study.
- In `tstat` mode it runs `limma::fitFDist` on each study's SE² first. When the degrees of freedom come out
  infinite, as happens when every SE in a study is the same, Primo_tstat fails with NaN. The script refuses
  before that point and tells the user to use `--mode pval`.
- `--alt-props estimate` sets each study's alt_prop to 1 − `limma::propTrueNull(p, method = "lfdr")`.
  **This estimator is our choice. It is not part of Primo**: the paper and the package expect the user to
  supply alt_props. The source of each value is recorded in `.primo.params.tsv`. `--alt-prop-floor` raises
  any estimate that falls below it.
- It names each pattern by its studies, for example `GWAS+eQTL_blood`. It writes:
  - Primo's trait marginals (`collapse_pp_trait`);
  - `pp_gwas_and_any_qtl`, the sum over the patterns that contain the GWAS and at least one QTL;
  - Bayesian FDR (`calc_fdr` and `calc_fdr_conditional`).
- The conditional step is optional and runs in `tstat` only, with `--ld` and `--lead-snps`. It calls
  `Primo_conditional` on each candidate, meaning each variant that has `pp_gwas_and_any_qtl > --pp-thresh` and
  is not itself a lead. It conditions only on leads with r² below `--ld-r2-thresh`.
  - Conditioning on a lead at r = 0 leaves the candidate's pattern unchanged. The test checks this.
  - Primo's model does not always demote a variant that is in LD with a lead. Read
    `conditional_status = failed` as "Primo's conditional pattern lost the GWAS + QTL share". It is not a
    general test for an LD shadow.
- Ancestry: `--gwas-ancestry` and `--study-ancestry` label each QTL study. A QTL study whose ancestry differs
  from the GWAS is marked `MISMATCHED_ANCESTRY` in `.primo.params.tsv`. Primo assumes the studies share one LD
  structure, so choose QTL studies of the GWAS stratum's ancestry (`SELECT_QTL_BY_ANCESTRY`).

Time-to-event GWAS: a Cox Wald β and SE can be used in `tstat` mode, with the residual degrees of freedom
(≈ N − number of covariates). With a large N this is effectively a z statistic. When only an SPA-corrected
p-value is trustworthy, use `--mode pval` with those p-values.

## Fail closed

When Primo, lcmix or limma cannot be loaded, `run_primo.R` exits with status 1, prints which package is missing,
and writes no result file. The Nextflow task fails as a result. The `-stub` block writes header-only files so
the wiring can be checked. Those files are never results.

## Wiring

`modules/local/primo` (process `PRIMO`) exists and passes `tests/nf_audit.py`. **It is not yet called from any
subworkflow.** A caller has to build the aligned table per GWAS stratum × locus set from the harmonised QTL data.
The parameters are in `nextflow.config`, under `primo_*`.

## Checked

`tests/test_primo.R` (run as `Rscript tests/test_primo.R <repo>`) simulates 4,001 variants across three studies.
The variants fall into these groups:

- 3,400 null;
- 200 eQTL-only;
- 150 mQTL-only;
- 150 GWAS + eQTL;
- 100 associated with all three studies;
- 1 variant in LD with a lead at r = 0.8.

The SEs are realistic, derived from the MAF and the sample size. The test checks these things:

- the fail-closed exit when a package is missing;
- output shape and coarse recovery of the true patterns in `tstat` and `pval` mode;
- estimated alt_props;
- that the conditional wiring matches a direct `Primo_conditional` call;
- every refusal listed above;
- the ancestry-mismatch label.

When Primo is not installed, the test first tries to install it from GitHub. If that fails, the checks that
need Primo print `SKIP` with the reason, and the fail-closed checks still run.

## Not checked

- The conda solve of `envs/gwas-r.yml` and `modules/local/primo/environment.yml` with the new packages was not
  run. Primo was tested against limma 3.58.1 (R 4.3) in a scratch library. The env specifies limma 3.66.0.
- No real GWAS or QTL data has been run through PRIMO.
