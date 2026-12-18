# Related traits on the same children: HyPrColoc and mvSuSiE

`bin/run_colocalization.R --mode related_traits` (code: `bin/related_traits_coloc.R`; settings `COLOC_RT_*`;
test `tests/test_related_traits_coloc.R`). Added 18 Dec 2026.

The question is whether a region's signal for MRD level, EFS and OS is one shared causal variant, a variant
shared by only some of them (e.g. EFS and OS but not MRD level), or separate ones. All three traits come from
one ancestry stratum's GWAS, so every child is in every analysis (complete sample overlap). The traits are
also correlated: an OS death is an EFS event, and MRD level predicts EFS. Methods that assume independent
studies would read that correlation as evidence of sharing, so both engines here are given it.

## Methods and references

| engine | what it is | reference |
|---|---|---|
| `hyprcoloc` | HyPrColoc, multi-trait colocalisation with one causal variant per trait per region; the R package `hyprcoloc` (jrs95/hyprcoloc 0.0.2) | Foley CN et al. *Nat Commun* 2021;12:764. PMID 33536417, [doi:10.1038/s41467-020-20885-8](https://doi.org/10.1038/s41467-020-20885-8) |
| `mvsusie` | mvSuSiE, joint fine-mapping of several traits with several causal variants per region; `mvsusieR::mvsusie_rss` (mvsusieR 0.3.0) | Zou Y et al. *Nat Genet* 2026;58:454-462. PMID 41634413, [doi:10.1038/s41588-025-02486-7](https://doi.org/10.1038/s41588-025-02486-7) |
| trait correlation | the rule of `mashr::estimate_null_correlation_simple` (z_thresh = 2) | Urbut SM et al. *Nat Genet* 2019;51:187-195. PMID 30478440, [doi:10.1038/s41588-018-0268-8](https://doi.org/10.1038/s41588-018-0268-8) |

`COLOC_RT_METHOD` is `both` by default (the two engines side by side), or `hyprcoloc` or `mvsusie`.

Considered and not used: **flashfm** takes quantitative traits only (it needs trait means and covariances,
ybar / covY), so it cannot take Cox traits. **ColocBoost** is a preprint only.

## Inputs

- `--rt_traits NAME=file:kind,...`. A kind is `cox` (EFS, OS: the log hazard ratio), `trend` (MRD level:
  the linear-trend beta), `linear` or `logistic`. At least two traits are required. Each table needs CHR,
  POS and the two alleles (REF/ALT or EA/OA), plus the effect column `COLOC_RT_BETA_COL` (default
  `BETA_TOTAL`) and the SE column `COLOC_RT_SE_COL` (default `SE_P_TOTAL`). An `N` column is read if present.
- `--rt_regions`: a table with region_id, chr, start and end.
- `--rt_ld_dir`: `<region_id>.ld.rds` for each region, the in-sample LD of the same stratum
  (`bin/calculate_cohort_ld.R --format coloc`, signed r with chr/pos/ref/alt). One LD matrix is used per
  region for all traits, so all traits must come from the same children.
- `--rt_null_snps`: a list of LD-pruned variant IDs from the stratum's genotypes (e.g. `plink2
  --indep-pairwise` at r² < 0.1). Alternatively, `--rt_trait_cor` reads a correlation saved by an earlier run.
- `--rt_n`: one N for all traits. mvSuSiE needs it; HyPrColoc alone does not.
- `--rt_rlib` / `COLOC_RT_RLIB`: an R library put first on `.libPaths()` (see Installation).

**z-scores.** Both engines work on z = effect / SE. For a Cox trait this treats the log hazard ratio under
the Wald (normal) approximation. No colocalisation method has been validated for Cox models, and every output
row says so (`z_model`). The default SE is `SE_P_TOTAL`, the SE that agrees with the engine's
saddlepoint-corrected p, so z carries that calibration. This matters for low-event traits such as OS, where
the plain Wald SE is least reliable.

**Alignment.** The traits are joined on chr:pos, using the first trait as the reference. A swapped or
strand-complemented allele pair flips the effect's sign. Variants that do not match, or that are missing from
any trait, are dropped and counted, never filled in (`<prefix>.related_alignment.tsv`). The LD is oriented to
the reference trait's effect allele (`ld_for_unit`).

## The trait correlation

The correlation is the correlation of z-scores across the pruned null variants with |z| < `COLOC_RT_NULL_Z`
(default 2) in every trait. This is the rule `mashr::estimate_null_correlation_simple` uses, and the test
checks that our estimate equals mashr's on the same variants. The run stops (exit 1) without a correlation if:

- fewer than `COLOC_RT_MIN_NULL` (default 1000) variants qualify, or
- the matrix is not symmetric, does not have a unit diagonal, or is not positive definite.

The identity matrix is never used as a substitute. The estimate goes to `<prefix>.related_trait_cor.tsv`,
together with n_null and its source.

**Attenuation.** Truncating at |z| < 2 biases the correlation toward 0. In the test's simulation (true MRD-EFS
0.3, MRD-OS 0.2, EFS-OS 0.5; 4,000 null variants), the estimate was 0.23, 0.15 and 0.40, against a truncated-normal
expectation of 0.23, 0.14 and 0.42. In the prototype (MRD-EFS 0.3, EFS-OS 0.6, MRD-OS 0.2), it was 0.23, 0.51 and
0.12. The test compares the estimate with the truncated-normal expectation, not with the
untruncated truth. No correction for the attenuation is applied: neither mashr nor HyPrColoc documents one.

## HyPrColoc as run here

- `sample.overlap` = a matrix of 1s (everyone in every trait), and `trait.cor` = the estimate above.
  HyPrColoc multiplies the two.
- `ld.matrix` = the region's in-sample LD.
- `binary.outcomes`: 1 for `logistic` traits, and for `cox` traits when `COLOC_RT_COX_PRIOR = logit` (the
  default). That setting gives the log hazard ratio HyPrColoc's log-odds prior scale (W = 0.2/SE rather than
  0.15/SE for a continuous trait). This scale is a choice, not a validated prior for Cox models.
- HyPrColoc draws its prior SD ratios with `runif()` jitter, so `set.seed(1)` is set before each call and
  reruns give identical tables (tested).
- `cor.adj.priors` and `branch.jump` are hard-coded to `FALSE` inside `hyprcoloc()` (jrs95 0.0.2 and the
  cnfoley original), so the correlation-adjusted priors described for correlated traits cannot be switched on
  through the package's API. They are not.
- **Sensitivity row.** Each region is run twice. `trait_cor_model = estimated` is the primary analysis;
  `identity` is the same run with the identity correlation. When the two disagree, report that.

**Observed behaviour (prototype, 18 Dec 2026).** The regional posterior falls as `trait.cor` rises for a
truly shared signal. For an EFS+OS signal with z about 4.8 and 4.1, raising the EFS-OS correlation from 0
toward 0.6 moved the regional probability from 0.84 to 0.64 (r 0.1), 0.36 (r 0.2) and 0.02 (r 0.6). From
about r 0.2 the region was called "None", which is the wrong answer. With stronger signals (non-centrality 6
to 12, EFS-OS r 0.5, AR(1) LD 0.6, 100 variants), the estimated-correlation run grouped both the all-three
and the EFS+OS locus correctly in 9 or 10 of 10 replicates at non-centrality 6, and in 10 of 10 at 8 to 12.
So a weak shared signal between strongly correlated traits can be missed by the primary HyPrColoc row. mvSuSiE
recovered the weak EFS+OS locus in the prototype case where HyPrColoc returned "None". This comes from the
method's likelihood without prior adjustment, not from the Eigen patch: the regional step uses unpatched code,
and r = 1e-6 reproduces the identity result exactly.

Output: `<prefix>.related_hyprcoloc.tsv`, HyPrColoc's own results table with region_id, trait_cor_model,
n_variants, `in_cluster_<trait>` columns, z_model and n_note added.

## mvSuSiE as run here

- `mvsusieR::mvsusie_rss(Z, R, N, prior_variance, residual_variance = V, estimate_residual_variance = FALSE,
  L, coverage)`: Z is the region's z-scores (variants × traits, with no missing values: rows missing in any
  trait were dropped at alignment, because mvsusie_rss would otherwise set them to 0), R is the in-sample LD,
  N is `--rt_n`, and V is the estimated trait correlation, held fixed.
- **Prior.** A mixture prior with equal weights over mvsusieR's canonical matrices (each trait alone, and all
  traits shared with between-trait correlation 0, 0.25, 0.5, 0.75 and 1), plus one matrix per
  `COLOC_RT_PATTERNS` entry (default `EFS_OS=EFS+OS`: an effect in EFS and OS only). Each matrix is scaled by
  0.2. Not estimated from data: with three traits and a handful of loci there is too little data to learn the
  patterns.
- **Calls.** A credible set is called in a trait when its single-effect lfsr there is below `COLOC_RT_LFSR`
  (default 0.01). This is fine-mapping-based sharing, not a colocalisation posterior. Do not report it as
  "PP of colocalisation".
- `L` = `COLOC_RT_L` (10), `coverage` = `COLOC_RT_COVERAGE` (0.95). Convergence is written for each region.
- **One N.** mvsusie_rss takes a single N. Traits whose `N` columns differ from `--rt_n` stop the run, unless
  `--rt_allow_n_mismatch` is given; the mismatch is then written in every row (n_note).

Output: `<prefix>.related_mvsusie_cs.tsv` (one row per credible set: variants, lead variant and PIP, purity,
`lfsr_<trait>`, traits_called, converged, lfsr_threshold) and `<prefix>.related_mvsusie_pip.tsv`.

## Regions skipped and failures

- A region with fewer than `--min_shared_snps` variants in every trait, or without an LD file, is written to
  `<prefix>.related_skipped.tsv` with the reason. That file is always written.
- An engine that errors in any region is written to `<prefix>.related_errors.tsv`, and the run exits 1.
- A missing package stops the run before any work, naming the package. Nothing is run in its place.

## Installation

`bin/install_related_traits_pkgs.sh <dir> [hyprcoloc|mvsusie|all]` fetches each package at a pinned commit
and installs it with `R CMD INSTALL`:

- hyprcoloc: jrs95/hyprcoloc 0348bbd
- mashr: cd086f7 (0.2.81)
- susieR: 30aac05 (2.0.0)
- mvsusieR: e260e28 (0.3.0)
- missing dependencies, including CRAN packages from the github.com/cran mirror

A build failure stops the script with its full log.

- **hyprcoloc and Eigen 3.4.** The pinned commit does not compile against RcppEigen 0.3.4 (Eigen 3.4), because
  two files index a matrix with doubles. `containers/hyprcoloc/eigen34_index.patch` casts those indices to
  `Eigen::Index`, which is what Eigen 3.3 did implicitly. The plain `remotes::install_github` route fails to
  build there.
- **A separate library for mvsusieR.** mvsusieR needs susieR ≥ 0.15.54, but the gwas-r env pins susieR
  0.14.2 for coloc 5.2.3. So mvsusieR, its susieR and mashr go into their own library, given with
  `--rt_rlib` / `COLOC_RT_RLIB`. The QTL mode no longer loads coloc/susieR at start-up. If an older susieR is
  already loaded when related-traits mode starts, the run stops, because R cannot swap a loaded package.
- **System libraries needed:** GMP, GSL, BLAS/LAPACK and a Fortran compiler.

## What is not done or not verified

- **Wiring.** The pipeline does not yet launch this mode. There is no launcher or Slurm step, and nothing
  chooses regions or produces the per-region in-sample LD and the pruned null list. These need decisions
  (which regions, which strata) and are left open.
- **Cox validity.** Neither engine has been validated for Cox z-scores. Both are run under the Wald
  approximation with the SPA-consistent SE.
- **Not read.** The Supplementary Notes of Zou et al. 2026 and Foley et al. 2021 were not read in full for
  this build.
- **Not checked as conda packages.** hyprcoloc, mvsusieR, susieR ≥ 0.15.54 and mashr. Bioconda reportedly has
  r-hyprcoloc 0.0.2 for r-base 4.5 (`docs/methods/PRISM_XQTL.md`), but that route has not been tried.
- **Build environment.** Built and tested on R 4.3.3. No R 4.5 build and no conda solve were run.
- **Mixed sources.** External QTL data cannot join the same mvSuSiE run: it has different samples, N and LD.
