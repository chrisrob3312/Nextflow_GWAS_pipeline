# Heritability and cross-ancestry genetic correlation: what runs, what does not

Two routes estimate heritability:

- **Nextflow route.** The `HERITABILITY` subworkflow (`subworkflows/heritability/main.nf`) runs
  standard LDSC only: `LDSC_MUNGE`, `LDSC_H2`, `LDSC_RG` and `H2_COMPARISON`. Any `h2_method` other
  than `ldsc` stops the run with an error.
- **Script route.** `bin/estimate_heritability.R` (bash wrapper `shell/estimate_heritability.sh`)
  runs every method in the table below.

Every method on the script route **fails closed**. If a tool, a file or an option it needs is
missing, the run stops with an error that says what is missing and that nothing was estimated. No
method falls back to a different method, and none writes a placeholder number.

## Status

| method (`--method`) | what it estimates | status | needs | limits |
|---|---|---|---|---|
| `ldsc` | SNP h² from summary statistics, with an external LD reference | runs (standard LDSC) | `ldsc.py`, `munge_sumstats.py`, an LD score reference (`--ld_scores`) | Out-of-sample LD scores are biased in admixed samples. Use it for a homogeneous stratum only. |
| `cov_ldsc` (**default**) | SNP h² for an admixed stratum | **runs**: in-sample, covariate-adjusted LD scores (`bin/cov_ldsc_scores.py`), then `ldsc.py --h2` on those scores | the stratum's PLINK genotypes (`--bfile`), the GWAS covariates/PCs (`--cov_file`), python3 + numpy, `ldsc.py`, `munge_sumstats.py` | 22 autosomes required. Without `--cov_file` the run stops unless `--allow_unadjusted` is given. |
| `s_ldxr` | stratified squared trans-ancestry genetic correlation between two **homogeneous** populations | **wrapped**: calls `s-ldxr.py --gcor` and checks its 31 documented output columns | `s-ldxr.py` (Python 2.7, `--sldxr_python`), cross-population LD scores, weights, frequency files and annotations (all made beforehand, see below) | Accepts only the labels in `--sldxr_homogeneous_labels` (default `EUR,AFR,EAS,SAS`) and refuses every other one, admixed (`AAC`, `AHI`, `LAT1`-`LAT3`), `HET`, pooled (`POOLED`, `META`) or unknown: S-LDXR assumes two homogeneous populations. The old denylist `--sldxr_admixed_labels` let `AHI` and `HET` through and now stops the script if given. |
| `admix_rg` | the genetic correlation of effects across local-ancestry backgrounds within admixed individuals (r_admix), and optionally h² at r = 1 | **wrapped**: `admix admix-grm`, `admix genet-cor`, `admix summarize-genet-cor`; the JSON summary is parsed by `bin/admix_rg_summary.py` | admix-kit (`admix` on PATH), `gcta64` on PATH, a PLINK2 pfile plus a `.lanc` file (`admix lanc-convert`), the phenotype and covariates | Quantitative traits only; binary, survival and ordinal traits are refused. Two-way admixture only. admix-kit quantile-normalises the phenotype. The HPDI can come back as several intervals; this is flagged in `status`. |
| `greml` | SNP h² with a GRM | runs (GCTA) | `gcta64`, GRM, phenotype | Individual-level data. |
| `bolt_reml` | SNP h² (BOLT-REML) | runs if BOLT-LMM is installed; the h² line of its log is kept in the `.rds`, not parsed into a table | `bolt`, `--plink`, phenotype | Individual-level data. |
| rg `popcorn` (`--rg_method popcorn`) | trans-ethnic genetic correlation | Popcorn runs, but its output is **not parsed** into the result table | `popcorn` | The silent fallback to LDSC rg was removed. Popcorn itself has not been verified here. |
| `local_ancestry_h2` | — | **removed**: the method now stops with an error | — | It summed BETA² over local-ancestry SNPs. That is not an estimator of h², so it is never reported as h². |
| Zaitlen et al. 2014 local-ancestry h² | h² from local-ancestry sharing (h²γ) | **not implemented** | — | The estimator has not been verified against the paper or reference code. It also assumes F_STC-scaled local-ancestry sharing; this has not been checked for three-way admixture. |

No method here estimates heritability for a survival or ordinal trait. r_admix takes quantitative
traits only, and LDSC on Cox summary statistics has not been checked.

## cov-LDSC

Reference: Luo Y, Li X, Wang X, et al. *Estimating heritability and its enrichment in tissue-specific
gene sets in admixed populations.* Hum Mol Genet 2021;30(16):1521-1534. PMID 33987664,
doi:10.1093/hmg/ddab130. The reference code is github.com/immunogenomics/cov-ldsc, a Python 2.7
fork of ldsc under GPL-3.

`bin/cov_ldsc_scores.py` is an independent reimplementation in python3 + numpy. It does not copy
the reference code. For each SNP it:

1. standardises the genotypes (missing calls set to the mean);
2. projects out the covariates through an orthonormal basis of the centred covariate matrix. This is
   the same as taking ordinary least-squares residuals, and it does not depend on how the PCs are
   scaled;
3. re-standardises;
4. sums the bias-corrected r² = r² − (1 − r²)/(n − 2) over a window. The default window is 20 cM,
   as in the paper; `--ld-wind-kb` and `--ld-wind-snps` are also available.

It writes ldsc-format files: `<out><chr>.l2.ldscore.gz`, `.l2.M` and `.l2.M_5_50`. Each window is
exact for every SNP. ldsc's block-chunked window can take in up to `chunk-1` extra SNPs; this one
does not.

`tests/test_cov_ldsc.py` simulates a two-way admixed cohort and compares the scores with a
brute-force calculation, both with and without the adjustment (they agree to about 1e-8). It also
checks that the adjustment removes the ancestry-driven long-range LD: the mean L2 falls from 3.5 to
2.5, against 2.5 when the true individual ancestry is used. Further checks cover PC-scale
invariance, chunking, missing calls, the windows, and the fail-closed paths.

```
estimate_heritability.R --method cov_ldsc --sumstats trait.tsv --bfile stratum \
    --cov_file covariates.txt --trait EFS --ancestry LATINO --output_prefix out/EFS.LATINO
```

Outputs:

- `<prefix>.h2_results.tsv`, with columns `method trait ancestry h2_observed h2_observed_se ...
  intercept ...`;
- `<prefix>.h2.log`, the log as ldsc wrote it;
- `<prefix>.covld.*`, the LD scores.

The LD scores serve as both `--ref-ld-chr` and `--w-ld-chr`, and the munge step is restricted to
the stratum's own SNPs.

A Nextflow process for this route exists: `HERITABILITY_COV_LDSC` in
`modules/local/heritability/main.nf`. No workflow includes it yet.

## S-LDXR

Reference: Shi H, Gazal S, Kanai M, et al. *Population-specific causal disease effect sizes in
functionally important regions impacted by selection.* Nat Commun 2021;12:1098. PMID 33597505.
Software: github.com/huwenboshi/s-ldxr (Python 2.7).

The cross-population LD scores have to be made beforehand with S-LDXR itself, from a reference
panel of each population. Per chromosome:

```
python2 s-ldxr.py --score allelic --ld-wind-cm 1.0 --bfile pop1_ref pop2_ref \
    --annot annot. --out ldscore/pop1_pop2.
```

The wrapper then runs `s-ldxr.py --gcor ... --apply-shrinkage 0.5 --save-pseudo-coef` and writes
`<prefix>.s_ldxr.tsv`. The sumstats must have the columns `SNP CHR BP A1 A2 Z N`.

## r_admix (admix-kit)

References:

- Hou K, Ding Y, Xu Z, et al. *Causal effects on complex traits are similar for common variants
  across segments of different continental ancestries within admixed individuals.* Nat Genet 2023.
  PMID 36941441.
- admix-kit: Bioinformatics 2024, PMID 38490256. Software: github.com/KangchengHou/admix-kit.

admix-kit is installed with pip and is not vendored here, because its licence is not stated.
`admix` finds `gcta64` on PATH. The wrapper requires `gcta64` on PATH, so admix-kit never downloads
a binary at run time.

The output, `<prefix>.admix_rg.tsv`, has these columns: `rg_mode`, the 50% and 95% HPDI, the
p-value for r_admix = 1, `h2_at_rg1` (given `--admix_snp_info`), and `status`.

`tests/test_heritability.sh` exercises the R wrapper end to end against recording stand-ins for
`ldsc.py`, `munge_sumstats.py`, `admix`, `gcta64` and `s-ldxr.py`.
