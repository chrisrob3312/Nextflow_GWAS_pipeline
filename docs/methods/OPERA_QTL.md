# OPERA, SMR and ancestry-matched QTL selection

Status: 18 Dec 2026. What runs, what it was checked against, and what was **not** checked.

## What changed

Before 18 Dec 2026 the pipeline's "OPERA" was not OPERA:

- `modules/local/opera_multiomics` named a container that does not exist (`quay.io/biocontainers/opera:1.0.0`).
  When OPERA was missing it wrote a "marginal_ppa" of `1 - min(1, P * x)`. That number was made up and has been removed.
- `bin/run_colocalization.R --methods opera` called OPERA with flags OPERA does not have. When the program
  was absent, it wrote an R single-SNP SMR test to `<prefix>.opera.tsv` as if OPERA had produced it.
- `SELECT_QTL_BY_ANCESTRY` was defined but never called. Its inline code read only the `primary` and `secondary`
  keys, so the HISP entry (`public_primary`, `public_secondary`) selected nothing.

## Methods, as they run now

| method | what computes it | output |
|---|---|---|
| `smr` (`run_colocalization.R --methods smr`, the default in `COLOC_RUN` and SLURM step 4) | the single-SNP SMR test of Zhu et al. 2016 (Nat Genet 48:481, PMID 27019110) at the lead QTL variant, in R. **No HEIDI test.** The lead variant is an instrument only at QTL p < `--smr_peqtl` (5e-8, the SMR software's `--peqtl-smr` default); BH FDR within each QTL type over the instrumented rows (`--smr_fdr`), and `significant` is TRUE only for those. In `COLOC_COMBINE` an SMR row counts only through `significant` (never its raw `smr_p`), and only toward `medium`: `high` needs a colocalisation method (coloc PP4 >= 0.8, HyPrColoc >= 0.8 or OPERA PPA >= 0.9) with two or more methods testing the gene, because without HEIDI the SMR test cannot tell one causal variant from linkage. | `<prefix>.smr.tsv`, `.smr.significant.tsv` |
| `opera` | the OPERA program of Wu et al. 2023 (Cell Genomics 3:100344, PMID 37601976), github.com/wuyangf7/OPERA, run through `bin/opera_tools.py` | `<prefix>.opera.tsv` (the associations OPERA reported), `.opera.combo.tsv` (the PPA of every combination), `.opera.smr.tsv` (OPERA's pairwise SMR and HEIDI), `.opera.priors.tsv`, `.opera.log` |

`bin/opera_tools.py` computes no statistic of its own. It does five things:

1. It writes the GWAS as a GCTA-COJO `.ma` file (`SNP A1 A2 freq b se p N`). Variant IDs are renamed to the LD
   reference's `.bim` IDs, matched by chr:pos and the allele pair in either order.
2. It writes one SMR/OPERA query file per QTL dataset. The file has OPERA's 14 columns. Probe IDs take the form
   `<dataset>__<gene>`, so every dataset keeps its own identity, and a probe map records which probe belongs to which dataset.
3. It makes each BESD with OPERA's own `--qfile <q> --make-besd`. OPERA carries SMR's data-management code
   (`SMR.cpp`, `make_besd_byQfile`).
4. It runs the two stages as OPERA's README gives them:
   - stage 1: `--besd-flist --gwas-summary --bfile --estimate-pi --out`;
   - stage 2, once per chromosome: the same flags plus `--chr --prior-pi-file --prior-var-file --print-smr-res --print-combo-ppa-res --thresh-ppa --thresh-heidi`.
5. It checks that every file OPERA must write exists, then parses OPERA's output files:
   `<out>_<k>_expos_assoc.ppa`, `<out>_combo.res`, `<out>.smr`, `.pi`, `.var` and the FDR/FPR lines of the log.
   In the `.ppa` files, `Expo<j>` is the j-th exposure *of the combination*. The dataset is recovered from the probe ID,
   not from the position.

The thresholds are OPERA's own defaults: `--thresh-ppa 0.9` and `--thresh-heidi 0.01`
(`params.opera_thresh_ppa`, `params.opera_thresh_heidi`).

## The program and its container

`containers/opera/Dockerfile` downloads `opera_Linux.zip` from the OPERA repository's main branch
(`raw.githubusercontent.com/wuyangf7/OPERA/main/opera_Linux.zip`). The repository has no releases, so both
files are pinned by sha256:

| file | sha256 |
|---|---|
| `opera_Linux.zip` (1,266,340 bytes, fetched 18 Dec 2026) | `1ff9bd3ccf4545804df3dd63710df9ed4e5fec730f52dbc9f18f531f58ef00b2` |
| `opera_Linux/opera_Linux` inside it (dated 2 Apr 2024) | `1dd0b249824bb56a9f373ef5006d83398e604c325d780cd0be7dc4a7b38e0ce3` |

If the repository replaces the zip, the build fails at the checksum step. Build the image with
`docker build -t gwas-opera:2024-04-02 containers/opera` and set `params.opera_container` to that tag
(or to a Singularity image converted from it).

The SMR program is **not** in the image by default. Its official download host could not be reached from the
build session, so no URL or checksum for it was verified. BESD files are made with OPERA's own
`--make-besd`, so SMR is not needed. To add SMR anyway, pass the build args `SMR_URL` and `SMR_SHA256`
together; giving only one of them stops the build.

## Fail closed

Each of these stops the run with a message, and none writes a result:

- `--methods opera` (R) or `OPERA_RUN` (Nextflow) when the OPERA binary is not found. The R script and
  `opera_tools.py` look for `--opera_bin`, then `$OPERA_BIN`, then `opera` or `opera_Linux` on PATH. Nothing runs in OPERA's place.
- No LD reference:
  - in R, `--geno` missing, or its `.bed`/`.bim`/`.fam` missing;
  - in Nextflow, a GWAS stratum with no row in `params.opera_ld_reference`.
- OPERA exits non-zero, or does not write `.pi`, `.var` or `_combo.res`.
- A GWAS table with only Tractor-style `BETA_TOTAL` columns, unless the columns are named. Also a GWAS table with no N column and no `--n`.
- A QTL table without alleles. A gene without a position is dropped and named in the log; give `params.opera_gene_pos` to keep it.
- `params.run_opera` without QTL ancestry matching. OPERA runs each stratum with its own datasets and LD.

The `stub:` blocks (`nextflow -stub`) write header-only files so the wiring can be checked. They are never results.

## Ancestry-matched QTL datasets

`SELECT_QTL_BY_ANCESTRY` (`bin/select_qtl_by_ancestry.py`) runs once for each ancestry-stratified GWAS stratum.
A dataset is selected for the stratum in either of two cases:

- the config's `pooling_strategy` entry for the stratum's QTL group lists it. `primary` or `public_primary`
  gives role `primary`; `secondary` or `public_secondary` gives role `secondary`.
- the QTL samplesheet's `ancestry` column for the dataset names the stratum or its group. This gives role `declared_ancestry`.

The stratum's QTL group is the stratum itself when `pooling_strategy` has an entry of that name: EUR, AFR, AAC, EAS.
Otherwise it is `stratum_qtl_group[stratum]`, which maps LAT1, LAT2 and LATINO to HISP.
**AMR, SAS, MID, AHI and HET have no group.** Which QTL sources fit them is not decided, so such a stratum stops the run
(`params.qtl_unmatched_stratum = 'fail'`). There are three ways past this:

- name the stratum in the samplesheet's `ancestry` column;
- add it to `stratum_qtl_group`;
- set `qtl_unmatched_stratum = 'skip'`, which leaves the stratum out of colocalization with a warning.

At start, the colocalization subworkflow warns which of the strata ancestry inference can produce (EUR, AFR, EAS,
SAS, AMR, MID, AAC, AHI, HET, LAT1, LAT2, LATINO) have no QTL group in the config, so a run that would stop here says
so before the GWAS, not hours in. With the curated config these are SAS, AMR, MID, AHI and HET.

`COLOC_RUN` gets the stratum's table as `--qtl_selection` and tests only those datasets. A meta or POOLED GWAS has
no single ancestry, so it is tested against every dataset. `params.qtl_ancestry_matching = false` turns matching off.

QTL dataset names in the run must match the names in the config, or be declared in the samplesheet's `ancestry` column.
A custom dataset with neither is not selected for any stratum.

## LD reference

OPERA reads LD from `--bfile`. The LD must come from the GWAS stratum's own ancestry: LD from another ancestry gives
wrong HEIDI and multi-exposure results. `params.opera_ld_reference` is a CSV with the columns `ancestry,bfile`, one
PLINK prefix per stratum. No default panel is shipped. OPERA is not run on a multi-ancestry (meta or POOLED) GWAS,
because one LD reference cannot describe it.

## What was not checked

- **The binary was not run** in the build session: there was no container engine. The parser was tested in
  `tests/test_opera_tools.py` against a fake `opera` that writes files in the formats taken from OPERA's source
  (`OPERA.cpp`, `SMR.cpp`, main branch, Dec 2026). The first real run should be compared by hand with OPERA's own
  output files, which are kept in the task directory.
- Time-to-event GWAS: the `.ma` takes `b`/`se` as given (a Cox log-HR and its SE). OPERA's SMR step treats them as a
  Wald effect and SE. That this approximation behaves for a log-HR in OPERA has not been validated.
- SMR's official download location (see above).
- The `SELECT_QTL_BY_ANCESTRY` image (`params.qtl_select_container`, default `gwas-qtl-select:1.0`) is built from
  `containers/qtl_select/Dockerfile` (pandas 2.2.3 + PyYAML 6.0.2, both imported at build time). It replaces the
  pandas-only `quay.io/biocontainers/pandas:2.0.0`, in which PyYAML was never confirmed. The image was not built in
  the build session (no container engine); with docker or singularity, build it before the run, or the task fails
  to find the image. The conda route installs both packages.

## Tests

- `tests/test_opera_tools.py`: make-ma, make-query, make-besd, run and parse against the fake opera; the fail-closed paths.
- `tests/test_select_qtl_by_ancestry.py`: groups, HISP's `public_*` keys, declared ancestry, fail and skip.
- `tests/test_coloc_run.sh` covers four things:
  - SMR;
  - `--methods opera` with no binary and with no `--geno`;
  - `--qtl_selection`;
  - `COLOC_COMBINE` reading OPERA's table, including a 2-exposure row.
- `tests/nf_audit.py`: includes, argument counts and emits of the new wiring. Nextflow is not installed, so the wiring
  was not run with `-stub`.
