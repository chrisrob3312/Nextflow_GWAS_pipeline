# Handoff contract — harmonization pipeline → GWAS pipeline

**One directory, one manifest, no guessing.** The harmonization pipeline writes everything the GWAS
pipeline needs into `handoff/<run_id>/`, lists it in `manifest.tsv`, and `check_handoff_bundle.sh`
refuses the bundle if anything is missing, empty, mis-shaped, or mis-keyed. Every file below is named
exactly as written; the chromosome placeholder `{N}` is 1–22 with no `chr` prefix in the file name
(contigs *inside* VCFs are `chr`-prefixed, hg38).

| File | Role downstream | Format and required content | Produced by |
|---|---|---|---|
| `manifest.tsv` | the contract itself | tab-separated, header `path sha256 bytes role`; one row per file below (every required path must be listed); header lines `# run_id`, `# upstream_git_sha`, `# imputation_server` (topmed \| michigan \| anvil), `# duplicates_removed` (yes \| no), `# imputation_quality_method` (magicalrsq \| magicalrsqx; 20 Nov 2026), `# build` (hg38), and since 2 Dec 2026 `# reports` (yes \| no: the bundle carries `reports/`; absent in a manifest made before). `role` is the producer's vocabulary (`hardcall_maf01`, `hardcall_nomaf`, `dosage_vcf`, `ancestry_calls`, `strata`, `cohort_pcs`, `stratum_pcs`, `structure_rds`, `flare_anc`, `phenotypes`, `covariates`, `qc_*`, `report`, `run_record`, …); the checker verifies the two hard-call roles | `make_handoff_manifest.sh` |
| `genotypes/cohort.hardcall.maf01.bed/.bim/.fam` | **the GWAS input**: the QC-complete cohort with every variant that is common in at least one GrafAnc group; stratum keep-files, the per-stratum MAC gate, GrafAnc audit; the call rates of step 1a's tie-break; with `SURVIVAL_RELATEDNESS=spagrm` (2 Dec 2026) the related pairs' pairwise IBD probabilities (GRAB::getPairwiseIBD on up to 50,000 of its autosomal markers) | PLINK 1 trio; hg38; QC-complete (the QC runs after GrafAnc, 30 Nov 2026); a variant is kept when, in at least one GrafAnc `MajorGroup` of the final samples, MAF ≥ `maf_threshold` (1 %) AND MAC ≥ `mac_threshold` (10) -- so a variant common only in a minority group is kept although its cohort-wide MAF is below 1 % (until 30 Nov 2026: cohort-wide MAF ≥ 1 %); the minor-allele-count gate (MAC ≥ 20) is still applied per stratum downstream (open question: the downstream default `MAC_MIN` is still 10, not yet decided); `.fam` IID is the sample key used everywhere else; `.bim` IDs `chr:pos:ref:alt` | Module 6 `11_final_datasets` (`*_final_maf01.*`) |
| `genotypes/cohort.hardcall.nomaf.bed/.bim/.fam` | the full QC-complete set with **no MAF filter**: rare-variant association, and anyone who wants QC-ready data without re-running QC | PLINK 1 trio; identical `.fam` to the maf01 set; a superset of its sites — every maf01 site is in it | Module 6 `11_final_datasets` (`*_final_nomaf.*`) |
| `genotypes/chr{N}.phased.dose.vcf.gz` + `.csi` | FLARE input (phased GT); SeqVarGDS source; Tractor extraction (per-haplotype dosages) | bgzipped VCF, hg38, `chr{N}` contigs, phased `GT` (`|`), `FORMAT/DS` present, **`FORMAT/HDS` declared `Number=2`**: per sample the expected ALT count on haplotype 1 and on haplotype 2 of the phased `GT`, with HDS1 + HDS2 = DS within 0.01 (rule 7); INFO carries the per-service quality field and the MagicalRsq-X score as `INFO/MRSQ` (plain MagicalRsq) or `INFO/MRSQX` (MagicalRsq-X), the one the manifest's `imputation_quality_method` declares, and not the other; sample order identical to `.fam` | Module 6 per-chromosome filtered VCFs (`FINAL_DOSAGE_VCF`, which writes an All of Us return's `FORMAT/AP1`,`AP2` as `FORMAT/HDS`) |
| `ancestry/ancestry_calls.tsv` | stratification, per-stratum MAC gate, the label on every result, the 21 continuous scores as covariates or figures | tab-separated, 24 columns exactly: `sample_id AncGroupID MajorGroup GD1 GD2 GD3 EA1 EA2 EA3 EA4 AF1 AF2 AF3 EU1 EU2 EU3 SA1 SA2 IC1 IC2 IC3 Pe Pf Pa`. `AncGroupID` is one of GrafAnc 1.0.0's 46 three-digit codes; `MajorGroup` is derived from its hundreds digit (1 AFR, 2 MEN, 3 EUR, 4 SAS, 5 EAS, 6 AMR, 7 OCN, 8 MIX) — GrafAnc emits no text group itself. One row per `.fam` IID, no duplicates. Made by `grafanc_to_calls.sh`, which also survives GrafAnc's multi-round output (later rounds are *appended* with a repeated header) and strips an `FID_` prefix from `Sample` if that is what the `.fam` matches | Module 7 `01_grafanc`, from `*_grafanc_results.txt` |
| `ancestry/grafanc_raw.txt` | audit only | GrafAnc's own 27-column output, untouched: `Sample #SNPs GD1-3 EA1-4 AF1-3 EU1-3 SA1-2 IC1-3 Pe Pf Pa RawPe RawPf RawPa AncGroupID` (tab-delimited with a header, inferred from the author's own reader). Since 30 Nov 2026 GrafAnc runs before the sample QC, so it has a row for every sample it ran on -- a superset of the `.fam` (`ancestry_calls.tsv` is exactly the `.fam`) | Module 7 |
| `qc/heterozygosity_flags.tsv`, `qc/heterozygosity_summary.txt` | ancestry-adjusted heterozygosity of every sample, **flagged, never removed upstream** (since 30 Nov 2026): the decision to drop a flagged sample is downstream's | header `IID grafanc_group n_snps observed_het expected_het F z z_reference flag`, one row per `.fam` IID in `.fam` order; F = 1 - O/E with E from the person's ADMIXTURE proportions; z robust within the GrafAnc group (`z_reference` `group`, or `pooled` for a group below `het_min_group_n`); `flag` `outlier_high_F` (too few heterozygotes), `outlier_low_F` (too many), `review` or `none`. **Included, not required by the checker** (role `other` in the manifest). Downstream (QC-3, decided 1 Dec 2026): the GWAS, the survival traits' unrelated sets, GxG and PRS validation leave the outliers out (`HET_OUTLIERS=exclude`, the default) and keep the review group; `HET_OUTLIERS=keep` is the sensitivity arm; a launch that leaves them out refuses a bundle without this file | Module 6 `FLAG_HETEROZYGOSITY` |
| `ancestry/strata.tsv` | the analysis unit for every downstream result; the adapter checks each stratum's Tractor samples against it (copied to `data/ancestry/strata.tsv`) | tab-separated, header `sample_id stratum`; one row per `.fam` IID; strata already bundled by the rule in `strata_rule.txt` (floor: 50 per stratum, the same as the downstream `MIN_STRATUM_N`), MIX retained as its own stratum | Module 9, `ASSIGN_STRATA` |
| `ancestry/strata_rule.txt` | so a stratum set is reproducible | the floor, the bundling rule applied, and the list of groups bundled or dropped | Module 9, `ASSIGN_STRATA` |
| `structure/cohort.pcair.pcs.tsv` | the whole-cohort PCs for the pooled analysis and as covariates | header `sample_id PC1 … PCn`; one row per `.fam` IID | Module 9 `STRUCTURE_COHORT` (PC-AiR, cohort scale) |
| `structure/strata/<stratum>.pcair.pcs.tsv` | the within-stratum PCs for each stratified GENESIS run | one file per stratum in `strata.tsv`, same header, rows = that stratum's members | Module 9 `STRUCTURE_STRATUM` (PC-AiR, stratum scale) |
| `structure/cohort.pcrelate.grm.rds`, `structure/cohort.pcrelate.kinship.rds` | the relatedness term of the quantitative null models, and of the binary ones and the survival frailty model where they are an analysis's model; for survival and (since 2 Dec 2026, `BINARY_RELATEDNESS`) binary traits the kinship chooses an unrelated set within each analysis (decisions GW-11 and RL-1, 1 Dec 2026: one of each pair above `SURVIVAL_KIN_THRESH`, 0.0884, removed without the phenotypes), Cox or logistic regression is fitted on it without a GRM where at most 5 % of the analysis is removed, and the frailty / GRM mixed model, everyone, above it; with `SURVIVAL_RELATEDNESS=spagrm` the GRM's pairs above 0.05 are SPAGRM's sparse GRM | R matrices with **dimnames = `.fam` IID**; KING-robust divergence used throughout the PC-AiR / PC-Relate iteration | Module 9 `STRUCTURE_COHORT` (PC-Relate) |
| manifest `# lai_method` | which caller made the local ancestry (9 Dec 2026) | header line `# lai_method<TAB>rfmix2` (RFMix v2, the default) or `…<TAB>flare`: ONE caller. Absent = `flare` (a bundle made before), except that a bundle with `local_ancestry/rfmix2/` and no such line is refused, naming the line to add. Also read, when `# lai_method` is absent: `# local_ancestry` (`rfmix2`, `flare` or `rfmix2,flare`; an interim key of the harmonization branch), as `rfmix2` whenever it names it | harmonization `make_handoff_manifest.sh --lai-method` (Module 9) |
| `local_ancestry/rfmix2/chr{N}.msp.tsv` (`lai_method rfmix2`) | Tractor extraction (`extract_tracts.py`, with `genotypes/chr{N}.phased.dose.vcf.gz` restricted to the maf01 positions; Tractor writes no row for a site before the first msp window or between two windows, and `bin/la_to_tractor.sh` prints how many records that drops per chromosome) | RFMix v2's own output, uncompressed: line 1 `#Subpopulation order/codes:`, then spaces or tabs, then `LABEL=0<TAB>LABEL=1…` (the same codes on every chromosome; its labels = `ancestry_labels.txt`; the only record of which code is which label), line 2 `#chm spos epos sgpos egpos n snps <IID>.0 <IID>.1 …` in `.fam` order (Tractor pairs these columns with the VCF's samples by position), windows on contig `chr{N}` | Module 7 `RFMIX_V2` |
| `local_ancestry/rfmix2_sample_map.txt` (`lai_method rfmix2`) | provenance of the LAI reference | the exact sample map given to rfmix: `sample<TAB>label`; its sorted labels = `ancestry_labels.txt` | Module 7 |
| `local_ancestry/flare/chr{N}.anc.vcf.gz` + `.csi` (`lai_method flare`) | Tractor extraction (`extract_tracts_flare.py`) | FLARE output per chromosome, **indexed by upstream** (FLARE does not index); samples identical to `.fam` | Module 7 `FLARE_LAI` |
| `local_ancestry/flare_panels.txt` (`lai_method flare`) | provenance of the LAI reference | the exact FLARE `ref-panel=` sample map used: `sample<TAB>label` | Module 7 (copied from `params.flare_panel_file`) |
| `local_ancestry/ancestry_labels.txt` | the cohort's ancestry labels; each stratum's own list, `data/tractor/<stratum>/ancestries.txt` (what the adapter is given as `--ancestries`), is the subset of these that the stratum's Tractor files carry | one label per line, **alphabetical** — the order the Tractor-GENESIS adapter reads and reports in, so a column is always identifiable by name | derived from the panel file (FLARE) or the sample map (RFMix v2) |
| `local_ancestry/flare_index_map.tsv` (`lai_method flare`) | the bridge from FLARE's numbering to those labels | header `anc_index label`; rows `0,1,2…` in the panel file's order of first appearance, which is how FLARE numbers `anc0…ancK-1`; the extraction step renames by this map so every downstream file is keyed by label | derived from the panel file |
| `phenotypes/phenotypes.tsv` | the three GWAS outcomes (`mrd_level`, `efs`, `os`; binary `mrd` out since 11 Dec 2026, owner decision D1), the MRD arms' subset column `mrd`, the null models, the Cox branch, covariates | tab-separated, header `FID IID sample_id mrd mrd_level eoi_day efs_time efs_event os_time os_event protocol study_group <covariates…>` (any column order; the checker finds each by name); `sample_id == IID` on every row (checked); `mrd` 0/1 (end-of-induction MRD ≥ 0.01 %; not a GWAS trait since 11 Dec 2026, D1, but still shipped: the MRD arms select on it, and it is checked, `REQUIRED_COLUMNS` and `COLUMN_LEVELS`); `mrd_level` the end-of-induction MRD level, **1** < 0.01 %, **2** 0.01–0.099 %, **3** 0.1–0.99 %, **4** ≥ 1 %, `NA` where unknown (never 9; checked); `eoi_day` the end of induction in **days from diagnosis**: the **protocol day**: 29 in COG and REDIAL (REDIAL's data converted to the COG format, its MRD the day-29 marrow; 18 Nov 2026) and 46 in St. Jude Total XV, numeric ≥ 0 or `NA` (checked: every row of a listed study group at its protocol day, the rule being `EOI_PROTOCOL_DAY` in `config/gwas_settings.txt`; decided 17 Nov 2026); `*_time` in **days from diagnosis**, numeric ≥ 0 (negative refused) — the GWAS moves the origin to `eoi_day` itself, so ship the times from diagnosis; `*_event` 0/1, `NA` where unknown; `study_group` the MR-MEGA study, one of `COG_P9900`, `COG_AALL0232_0331`, `SJ_TXV`, `REDIAL` (never blank; checked); the covariates (17 Nov 2026) are `sex`, `age_at_diagnosis` (years), `wbc_dx_log10` (log10 of the WBC at diagnosis, ×10^3/µL) and `cyto_risk`, a **categorical** column with the values `favorable` / `unfavorable` / `neutral` (checked: `COLUMN_LEVELS`), which the GWAS turns into 0/1 indicators against `favorable` (`FACTOR_COVARIATES`; an unknown result is coded `neutral`, 18 Nov 2026); any other categorical covariate ships the same way, as short text codes declared in the settings, never as free text; `protocol` is a short code for the treatment protocol the participant was enrolled on (never free text; `NA` where unknown) — the study-level environmental covariate for env-MR-MEGA (`docs/ENV_MRMEGA.md`); **no free-text columns** (no `comments`, `cyto_text`, `death_cause`…, no `mrn`, no `dob` — derive age upstream) | the study, placed here by the harmonization run |
| `phenotypes/covariates.txt` | what the model adjusts for | one column name per line, every name present in `phenotypes.tsv` | the study |
| `qc/removed_duplicates.tsv` | answers "were duplicates removed upstream" | header `kept_iid removed_iid kinship reason`; header-only when nothing was removed (never a 0-byte file); consistent with `# duplicates_removed`. Downstream re-checks the shipped kinship either way (pairs > 0.3536; `docs/WORKFLOW.md` section 10) and fails if a listed sample is still in the `.fam` | Module 6 kinship step |
| `qc/sample_accounting.tsv` | n at every join | header `step n_in n_out n_removed reason` from first intake to this bundle | every Module |
| `qc/qc_assertions.tsv` | the upstream verdicts | header `id verdict n message`; verdict is `PASS`, `FAIL` or `INFO`; any `FAIL` is refused, and a bundle with no `PASS` row is refused — "did not run" is not "passed" | every Module's `qc_assert` fragments, concatenated by Module 9 |
| `qc/flags_samples.tsv`, `qc/flags_variants.tsv`, `qc/qc_summary.tsv` | **what every upstream QC check found** (1 Dec 2026): each sample or variant that failed a check, removed upstream (`action remove`: not in the bundle) or only flagged (`flag`: kept); one summary row per check. Step 0 of every launch counts them per check and action in the launch log and `params.tsv` (`QC_FLAGS`); a flagged sample or variant stays in the analyses unless `HET_OUTLIERS` (heterozygosity, from `qc/heterozygosity_flags.tsv`) or `EXCLUDE_SAMPLES` leaves it out | headers `sample_id check metric value threshold action detail` (variants: `variant_id ...`) and `module step check applies_to threshold action n_tested n_flagged n_removed file`; the checks, the counts and "nothing removed is in the bundle" as the harmonization contract says. **Optional here**: the three come together and are then checked (bin/check_handoff_bundle.sh section 7, ported from the harmonization copy, which requires them); a bundle made before 1 Dec 2026, without them, is accepted as before | harmonization Modules 6, 7, 9 |
| `qc/sex_check.tsv` | **the sex check** (1 Dec 2026; `check_sex = true` upstream): read by step 0, which compares each genotype sex with the phenotype file's sex and writes `results/qc/sex_review.tsv` (`docs/SUMSTATS_SCHEMA.md`); nobody is removed, the owner chooses with `EXCLUDE_SAMPLES` | header `sample_id platform reported_sex reported_sex_source genotype_sex F x_snps y_calls status`, one row per `.fam` IID in `.fam` order; `status` `OK`, `PROBLEM` (the `sex_check` rows of `qc/flags_samples.tsv`), `NO_REPORTED_SEX` or `TOO_FEW_X_SNPS`. Required when `qc/qc_summary.tsv`'s `sex_check` row is `flag`, refused when it is `off` or when the QC tables are absent (section 7b of the checker) | harmonization Module 1 `SEX_CHECK`, Module 9 |
| `qc/platform_frequency.tsv` | the platform (chip) allele-frequency check (2 Dec 2026): its failing variants are the `platform_frequency` rows of `qc/flags_variants.tsv` (flagged and kept by default: they stay in the GWAS) | header `group_level group n_group platform n_platform n_rest rest_platforms status n_pcs n_variants_tested n_variants_failed min_p`. Required when the summary's `platform_frequency` row is `flag` or `remove`, refused when it is `off` (section 7c) | harmonization Module 6 |
| `reports/` (`accounting.tsv`, `accounting.md`, `dropped_samples.tsv`, `index.tsv`, `qc_summary.tsv`, `variants/`, copies) | the harmonization run's accounting (2 Dec 2026): not read by the analyses | declared by the manifest's `# reports yes` (role `report`) and then checked as the harmonization checker does (section 8; it needs the QC tables); without the field (a manifest made before 2 Dec 2026) `reports/` must be absent | harmonization Module 9 |
| `run_record/params.tsv`, `run_record/trace.tsv` | provenance | the upstream run's resolved parameters and execution trace | Nextflow run |

## One bundle, complete

The bundle is delivered **once**, at M-COHORT, and it is complete: both imputation passes, MagicalRsq-X
after each, QC, GrafAnc, strata, PC-AiR and PC-Relate at both scales, FLARE local ancestry, phenotypes.
Nothing downstream runs on a partial bundle, so there is no stage flag — an unqualified
`check_handoff_bundle.sh` demands everything. PC-AiR and stratification are computed once, on the
final data, and never redone.

## Seven rules

1. **One key.** The sample key is the `.fam` IID. `phenotypes.tsv` `sample_id`, every VCF header,
   `ancestry_calls.tsv`, and the FLARE VCFs must carry exactly that set, in the same order where order
   matters (VCFs). The checker fails on the first mismatch, with `sample ID mismatch: <file> vs fam`, and
   names PLINK's FID_IID VCF export (`F_S001_S001`) when that is the cause (`docs/SUMSTATS_SCHEMA.md`).
2. **Two hard-call sets, one sample set.** `maf01` is the GWAS input — QC-complete, every variant with MAF ≥ 1 % and
   MAC ≥ 10 in at least one GrafAnc group (since 30 Nov 2026; before, cohort-wide MAF ≥ 1 %).
   `nomaf` is the same QC-complete cohort with no MAF filter, for rare-variant association and for anyone who
   wants QC-ready data without re-running QC. Same `.fam`, byte-exact, and every `maf01` site is in `nomaf`.
   The checker refuses a bundle where either fails.
3. **The bundle is complete or it is not a bundle.** `manifest.tsv` lists every file; the checker fails on
   the first listed path that is missing or zero bytes, and on any `.fam` IID absent from the phenotypes.
4. **Structure is computed once, upstream, on the whole cohort — and shipped.** PC-AiR and PC-Relate run
   in the harmonization pipeline at both scales (cohort and within stratum), because the stratified runs
   depend on quantities that need everyone together. The bundle carries the PCs at both scales and the
   GRM; downstream ingests them (`slurm/submit_pcair.sh` → `bin/ingest_structure.R`: each stratum's run uses its
   within-stratum PCs, POOLED the cohort PCs, every model the shipped GRM unchanged) and re-derives one stratum
   only to *verify*, never to replace. Strata are
   assigned upstream too. Downstream computes only what is per-run: the MAC gate and the Tractor extraction.
5. **Quality filtering happened upstream, once per imputation, with a calibrated score.** Upstream's default
   is plain MagicalRsq (CF_2k models, decided 20 Nov 2026, until a model trained on REDIAL WGS exists), written
   to `INFO/MRSQ`; MagicalRsq-X writes `INFO/MRSQX`. The manifest's `# imputation_quality_method` names which,
   the run record agrees, and the checker refuses the other field or `server_rsq` (no score). The downstream
   reports the score; it does not re-filter on raw `R2`/`DR2`.
6. **Nothing identifiable beyond the sample ID.** Study sample IDs are fine. Free-text clinical fields,
   MRNs and dates of birth are refused by the checker by column name.
7. **Per-haplotype dosages ship with the dosages.** Every `chr{N}.phased.dose.vcf.gz` declares
   `##FORMAT=<ID=HDS,Number=2,Type=Float,…>`: per sample, the expected ALT allele count on haplotype 1 and
   on haplotype 2, in the order of the phased `GT`. Local-ancestry-aware association (Tractor) credits an
   allele to the local ancestry of the haplotype carrying it, which needs HDS; without it the only fallback
   is the phased hard calls. **HDS ≈ DS:** for every sample, `|HDS1 + HDS2 − DS| ≤ 0.01` (the servers round
   each number on its own, minimac4 to 3 decimals and Beagle to 2, so a correct sum can differ from DS by up
   to 0.01 and no more); DS present with HDS missing, or HDS not two values, breaks the rule. TOPMed and
   Michigan (minimac4) write HDS themselves. **All of Us** (Beagle 5) writes the same two numbers as
   `FORMAT/AP1` and `FORMAT/AP2`, and only when Beagle runs with `ap=true`, which the All of Us submission
   tool cannot request, so whether All of Us returns them is unknown. When it does, upstream Module 6 writes
   `FORMAT/HDS = AP1,AP2` and drops AP1/AP2; when it does not, upstream Module 5 stops the run, and TOPMed or
   Michigan has to be chosen for pass two. Upstream asserts HDS on every final dosage VCF and HDS ≈ DS on its
   first 10,000 records. The checker refuses a dosage VCF with no HDS header line or with HDS not declared
   `Number=2` (every chromosome), and one whose HDS disagrees with DS on the first 200 records (first and
   last chromosome).
   **Since 9 Dec 2026 HDS is optional for All of Us** (`imputation_server anvil`; the service returns GT, DS
   and GP, no AP1/AP2): the checker accepts such a bundle and says so in its ACCEPTED line ("FORMAT/HDS:
   absent ..."); HDS that is there is still checked as above, but for `anvil` a failed check (not `Number=2`,
   or disagreeing with DS) is reported in the ACCEPTED line ("FORMAT/HDS: NOT USABLE ..."), never refused.
   TOPMed and Michigan bundles still need it, and are refused on any of these. What
   the GWAS actually reads: the Tractor files (`bin/la_to_tractor.sh`, Tractor's `extract_tracts.py` /
   `extract_tracts_flare.py`) count haplotypes and ALT alleles from the **phased hard-call GT** plus the local
   ancestry; nothing in the GWAS pipeline reads HDS, so Tractor / Tractor-Mix and the Tractor-GENESIS adapter
   run without it.

## How the GWAS consumes it — three outcomes, in parallel

The adapter is called per **trait × stratum × chromosome**, so the work fans out as SLURM arrays:
`mrd_level` (quantitative: the four levels as a linear trend, GENESIS gaussian null),
`efs` and `os` (time-to-event via `--time_col efs_time --event_col efs_event`, likewise `os_*`). These are
this study's `trait.<name>` lines in `config/gwas_settings.txt`; nothing in the code names them.
Binary end-of-induction MRD (`mrd`) was a fourth outcome until 11 Dec 2026, when the owner took it out of the
GWAS (decision D1): MRD enters only as `mrd_level` and as the EFS/OS covariate. Its `trait.mrd` line and the
two binary arms stay in the settings file as comments; the binary model itself is unchanged and runs for any
`trait.<name> = binary`.

**Survival from the end of induction (decided 17 Nov 2026).** EFS and OS are counted from the end of
induction, a landmark: the GWAS, PRS validation and GxG use `<trait>_time − eoi_day`. A child whose event
or censoring is at or before `eoi_day` was not at risk at the landmark, and a child without `eoi_day`
cannot be placed on that clock; both are left out of that trait, counted in `sample_accounting.tsv` (steps
`landmark_eoi`, `gxg_landmark_eoi`, `prs_validation_landmark_eoi`), and named in the sumstats header
(`## time_origin=`; GxG and PRS validation write it to `<prefix>.gxg.analysis.tsv` /
`<prefix>.validation_analysis.tsv`). The checker's ACCEPTED line gives the same counts for the bundle as
shipped. Counting from diagnosis instead (`TIME_ORIGIN=diagnosis`) would credit every child with the
induction weeks it had to survive to have an end-of-induction MRD value.

**MRD (decided 17 Nov 2026).** The whole-cohort EFS and OS models adjust for `mrd_level` as one linear
trend term (`COX_EXTRA_COVARIATES=mrd_level`; `COX_STRATA`, one baseline per level, stays available and is
off). `ARM=mrd_pos` and `ARM=mrd_neg` run EFS and OS within `mrd = 1` and `mrd = 0`, without an MRD
covariate; the launcher refuses an MRD trait or covariate inside an MRD subset (`SUBSET_LINKED_COLUMNS`,
which keeps `mrd` as the subset column after 11 Dec 2026, so `mrd_level` stays out of those subsets).
`SAMPLE_SUBSET=study_group=REDIAL` (with a `RUN_LABEL`) runs the same GWAS on REDIAL alone.

## Columns that follow from the settings

The checker reads the same settings as the launcher (`config/gwas_settings.txt`, or `--settings FILE` /
`SETTINGS_FILE`; an environment variable of the same name beats the file), so the required phenotype
columns are not a fixed list:

| setting | columns `phenotypes.tsv` must carry | checked |
|---|---|---|
| always | `FID`, `IID`, `sample_id` | `sample_id == IID`; one key with the `.fam` |
| `trait.<name> = binary` | `<name>` | 0, 1 or `NA` |
| `trait.<name> = quantitative` | `<name>` | numeric or `NA` |
| `trait.<name> = survival[:time:event]` | `<name>_time`, `<name>_event` (or the columns named) | time numeric ≥ 0 or `NA`, event 0 / 1 / `NA` |
| `TIME_ORIGIN = eoi` (with a survival trait) | `EOI_COL` (`eoi_day`) | numeric ≥ 0 or `NA` |
| `EOI_PROTOCOL_DAY = group:day,...` | `STUDY_GROUP_COL` (`study_group`) | every row of a listed group at that day; other groups any day ≥ 0 or `NA` |
| `COX_STUDY_TERM = strata \| covariate` (with a survival trait; 1 Dec 2026) | `STUDY_GROUP_COL` (`study_group`) | present (a blank or `NA` study group leaves that child out of the survival traits, counted as an incomplete case) |
| `FACTOR_COVARIATES = column:reference,...` | each column | the reference level occurs |
| `COLUMN_LEVELS = column:a/b/...,...` | each column (this study: `mrd` 0/1, `mrd_level` 1-4, `cyto_risk`, `study_group`) | only those values or `NA` |
| `REQUIRED_COLUMNS = a,b` | each column (this study: `protocol`, `study_group`, `mrd`; `mrd` since 11 Dec 2026, when it stopped being a trait but stayed the MRD arms' subset column) | never blank (`NA` allowed) |
| `phenotypes/covariates.txt` | each name listed | present |

This study's values give the header listed in the table at the top. The first column missing is refused,
naming what needs it, so a bundle made before a setting changed says what to re-export.

**Bundles made before 17 Nov 2026** lack `mrd_level`, `eoi_day` and `study_group` and are **refused** by
the checker, naming the first missing column. No real bundle had been delivered by then, so refusing costs
a re-export of a test bundle at most, while accepting one would run EFS and OS on the old clock without
anyone choosing it. Hard calls come from `maf01`; the dosage VCFs are restricted to the `maf01` site list (its `.bim`) before
extraction, so every test runs on one site set -- common (MAF ≥ 1 %, MAC ≥ 10) in at least one GrafAnc group -- with the per-stratum MAC gate on top (20 here;
the downstream default `MAC_MIN` is 10, an open question). The stratum floor is 50 on both sides: upstream bundles
groups below 50 (`strata_rule.txt`), and downstream skips a stratum with fewer than `MIN_STRATUM_N` = 50 analysable samples.
Structure is shared — one GRM, one PC set per scale, from this bundle — so the only per-trait
work is the null model (4 × K, in parallel) and the score tests (4 × K × 22, in parallel), bounded by the
cluster's `MaxArraySize` and QOS recorded in `docs/HPC_SITE.md`.

**Each stratum's ancestry list is written downstream, not shipped.** The Tractor extraction step
writes `data/tractor/<stratum>/ancestries.txt` next to that stratum's per-chromosome files: the
labels from `local_ancestry/ancestry_labels.txt` that the stratum's dosage and hapcount files carry,
one per line, in the same alphabetical order. `slurm/submit_gwas_array.sh` passes exactly that list
as `--ancestries`; there is no cohort-wide default, and a stratum without the file is refused (the
launcher refuses before queuing anything, each array task again, naming the path). The file is not
part of the bundle, so `check_handoff_bundle.sh` does not look for it. The cohort-wide Tractor files
(`data/tractor/all_chr.*`, used by GxG's pooled task and the PRS local-ancestry scores) have their
list next to them in the same way, `data/tractor/ancestries.txt`.

**Which file is which ancestry.** The extraction step names the Tractor files by label (renaming
the extraction's `anc0…ancK-1` through the msp's own code line for RFMix v2, or `flare_index_map.tsv` for FLARE). The adapter and the PRS scores read files
named by label; numbered files are read only through an index map (`--ancestry_index_map`; on the
SLURM path a copy of `local_ancestry/flare_index_map.tsv` at `data/tractor/flare_index_map.tsv`),
and without one the run stops, naming the numbered files it found. An ancestry's position in
`ancestries.txt` is never taken to be its file number.

## How to use it

```
# upstream, at the end of a harmonization run
make_handoff_manifest.sh handoff/<run_id> --run-id <run_id> --git-sha <sha> --server topmed --dups yes
# downstream, before anything runs
check_handoff_bundle.sh handoff/<run_id>          # exit 0 = accepted; non-zero names the first failure; no stage flag
check_handoff_bundle.sh ladder/<rung> --chromosomes 21,22   # a module-ladder bundle built on two chromosomes
# bcftools and Rscript must be on PATH for the VCF checks (sample order, FORMAT/DS, FORMAT/HDS, HDS vs DS, the method's INFO/MRSQ or INFO/MRSQX) and the GRM checks;
# --allow-missing-tools accepts a bundle without them and names what was SKIPPED
```
