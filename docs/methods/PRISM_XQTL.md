# PRISM-xQTL: a reimplementation of the framework's computational steps

Status: 18 Dec 2026. What runs, what it was checked against, and what was **not** checked.

## Source and what "PRISM-xQTL" means here

- Enduru N, Zhao Z. PRISM-xQTL: integrative multiomic QTL framework dissects pleiotropic mechanisms in
  Alzheimer's disease and immune-mediated diseases. *Alzheimers Dement* 2026;22(2):e71073. PMID 41611629,
  PMCID PMC12854938, doi:10.1002/alz.71073.
- **The authors have released no code.** Checked 18 Dec 2026: the paper names no repository, and its
  availability statements point to no implementation.
- `bin/run_prism_xqtl.R` is **our reimplementation** of the steps that the paper's Methods describe. It uses
  the packages and formulas the paper names. It is not the authors' software, and its outputs must not be
  reported as "PRISM-xQTL results" without that qualification.

## Steps

The section numbers below are the paper's.

| step | paper | what computes it here | output |
|---|---|---|---|
| `coloc` | 2.1.7 | The locus is ± `--window` bp around each pleiotropic lead (paper: 500 kb). For each QTL dataset × gene, **HyPrColoc** runs on the GWAS and that trait over the variants they share. The PPFC (HyPrColoc's `posterior_prob`) must be above `--ppfc-thresh` (paper: 0.7). HyPrColoc is from Foley CN et al., *Nat Commun* 2021;12:764, PMID 33536417, github.com/jrs95/hyprcoloc. | `<prefix>.prism_coloc.tsv`, `.log` |
| `mr` | 2.2 | Two-sample MR. The steps are: instruments at exposure P < `--iv-p` (paper: 5e-5); greedy clumping at r² < `--clump-r2` (paper: 0.001) within `--clump-kb` (paper: 10,000 kb), against a supplied LD matrix; Steiger filtering; then the Wald ratio for one instrument, or IVW for two or more. | `<prefix>.prism_mr.tsv`, `.log` |
| `mediation` | 2.3 | Two-step MR mediation. Indirect effect = b1·b2. Proportion mediated = b1·b2 / b3. Sobel test with SE = √(b2²·se1² + b1²·se2²). | `<prefix>.prism_mediation.tsv`, `.log` |
| `pleiotropy` | 2.1.1 | **Not implemented.** The cond/conjFDR scan that chose the leads. The step exits 1 and writes nothing. Supply the leads with `--leads`. | none |
| `annotate` | 2.4–2.6 | **Not implemented.** AlphaGenome, LDlink LDpair, DrugBank and the Alzheimer's Cell Atlas are web services and manual review. The step exits 1 and writes nothing. | none |

The paper used xQTLbiolinks to query GTEx (2.1.2). That is a data-access step. Here, the QTL table comes from the
pipeline's own QTL preparation (`PREPARE_QTL_DATA` / `SELECT_QTL_BY_ANCESTRY`).

### MR estimators

The paper used the TwoSampleMR package (v0.6.9). We do not depend on the package here. The script ports these
functions line for line from **TwoSampleMR 0.7.15** (MIT licence, github.com/MRCIEU/TwoSampleMR, commit
`dc7c503`):

- `mr_wald_ratio`;
- `mr_ivw`, which uses multiplicative random effects, SE / min(1, σ), and Cochran's Q;
- the Steiger direction and test of `steiger_filtering`. Here r² = F / (n − 2 + F) with F = (b/se)²
  (`get_r_from_bsen`), and the test is the Fisher-z test of two independent correlations (`psych::r.test`).

The port was compared with those functions sourced from that commit: IVW b, SE and Q, and the Wald ratio, were
identical. The unit test also checks it against the closed form.

**Steiger needs care with binary and survival outcomes.** For an outcome in log-odds units, TwoSampleMR
computes r² with `get_r_from_lor`, which needs case and control counts and the prevalence. This port does not
include that. With `--outcome-type binary` or `survival`, Steiger filtering is **not run**, and the `steiger`
column says so. For the pipeline's EFS/OS (Cox) and MRD (binary) outcomes this matters, so read the MR results
as unfiltered by Steiger.

## Fail closed

- `coloc` without the hyprcoloc package exits 1 and writes no table.
- `pleiotropy` and `annotate` exit 1 and write nothing.
- `mr` refuses in these cases:
  - no `--ld` and no `--ivs-preclumped`, because the instruments must be independent;
  - Steiger with a quantitative outcome but no `N` column.
- `coloc` refuses without `--gwas-binary`, which has no default. HyPrColoc's prior on the effect size differs
  for a log-odds or log-hazard GWAS.

## Choices that are ours, not the paper's

- `--min-snps 10`: the minimum number of shared variants before HyPrColoc runs. Pairs below it are written with
  `status = not_run`.
- Gene selection. The paper tested only the SNP–gene–tissue pairs that GTEx reported as significant for the
  lead. Here this is `--lead-qtl-p` (the lead's QTL P below the value you give). Without that option, every
  dataset × gene with variants in the window is tested, and the log says so.
- LD in HyPrColoc. The paper does not say an LD matrix was given. Without `--ld`, HyPrColoc's default (identity)
  is used. HyPrColoc assumes the studies share one LD structure, so match the QTL ancestry to the GWAS stratum.
- Instruments missing from the LD matrix are dropped before clumping. The count is in `n_iv_no_ld`.

## Checked

`tests/test_prism_xqtl.R` (run as `Rscript tests/test_prism_xqtl.R <repo>`) checks these things:

- the fail-closed steps;
- that a shared causal variant colocalizes at the lead;
- that a QTL with a different causal variant does not colocalize;
- that the PPFC equals a direct `hyprcoloc()` call;
- `--lead-qtl-p`;
- that clumping and Steiger remove the planted variants;
- IVW, Q and the Wald ratio against their closed forms, and against `TwoSampleMR::mr_ivw` when that package is
  installed;
- Steiger not run for a binary outcome;
- the mediation arithmetic.

When hyprcoloc is missing, the test tries to install it from GitHub before it skips the coloc checks.

## Not checked, and not done

- **HyPrColoc 0.0.2 (commit 0348bbd) does not compile against the RcppEigen in our R 4.3 test environment.**
  `align2.cpp` indexes an Eigen map with `double` subscripts, which newer Eigen reads as an `IndexedView`. The
  tests ran on a scratch build in which those subscripts were cast to `int`. That change only alters types and
  does not change the arithmetic. The env installs hyprcoloc from GitHub (`envs/gwas-r.yml`). Bioconda now has
  `r-hyprcoloc 0.0.2` built for r-base 4.5, which may avoid the compile. **Neither route has been tried in the
  real env.**
- No real data has been run.
- There is no Nextflow module yet. The script is standalone.
- Sensitivity MR methods are not ported. The paper mentions MR-Egger in its results.
