#!/usr/bin/env bash
# Build a small, internally consistent stub handoff bundle for exercising bin/check_handoff_bundle.sh.
# usage: make_stub_bundle.sh <out_dir> [--chromosomes 1-22|21,22]
# Nothing in it is real data: 8 samples, 6 unfiltered sites of which 4 pass MAF >= 1 %. Where bcftools is on
# PATH the dosage VCFs are real bgzipped VCFs with a .csi: contig chr{N}, the 8 samples in .fam order, phased
# GT, FORMAT/DS, FORMAT/HDS (Number=2, HDS1 + HDS2 = DS), INFO/R2 and the quality method's score (INFO/MRSQ for
# STUB_QUALITY_METHOD=magicalrsq, the default since 20 Nov 2026; INFO/MRSQX for magicalrsqx), so the checker's VCF checks
# run on them; without bcftools they are placeholder bytes (those checks are then SKIPPED). Where Rscript is
# on PATH the two .rds files are matrices with dimnames = the .fam IIDs; otherwise placeholders. The FLARE
# VCFs are always placeholder bytes (the checker reads only their presence). What the stub exercises is every
# structural rule in the contract: the one key, the two hard-call sets, the subset rule, the 24-column
# ancestry table, strata and per-stratum PCs, the alphabetical label list and the panel-order index map, the
# phenotype header for MRD/EFS/OS, the covariate list, the QC verdicts and the manifest.
# By default the stub is a bundle made before 1 Dec 2026: no QC flag tables, no sex check, no reports/. The QC tables of
# 1-2 Dec 2026 (bin/check_handoff_bundle.sh sections 7-8), all synthetic:
#   STUB_QC_TABLES=1      qc/flags_samples.tsv, qc/flags_variants.tsv, qc/qc_summary.tsv (S999 and two variants removed
#                         upstream; S002 and S005 flagged by the sex check; one variant each flagged by hwe,
#                         platform_frequency and differential_missingness), qc/sex_check.tsv and qc/platform_frequency.tsv
#     STUB_SEX_CHECK=off  the sex check did not run (check_sex = false): its summary row off, no qc/sex_check.tsv
#     STUB_PLATFORM_FREQ=off  no platform frequency check (its row off, no qc/platform_frequency.tsv)
# Local ancestry and the server (9 Dec 2026):
#   STUB_LAI_METHOD=rfmix2  RFMix v2's layout (local_ancestry/rfmix2/chr{N}.msp.tsv with codes AFR=0 AMR=1 EUR=2, one window
#                           per chromosome, haplotype columns <IID>.0 <IID>.1 in .fam order; rfmix2_sample_map.txt) and
#                           '# lai_method rfmix2'; =flare writes '# lai_method flare' with the FLARE files; unset (the
#                           default) writes the FLARE files and no '# lai_method' line, as a bundle made before 9 Dec 2026
#   STUB_SERVER=anvil       '# imputation_server anvil' (All of Us) instead of topmed
#   STUB_NO_HDS=1           dosage VCFs without FORMAT/HDS (GT and DS only, as an All of Us return)
#     STUB_REPORTS=1      reports/ as upstream Module 9 writes it, and '# reports yes' in the manifest
# The sex check (phenotype sex 1 = male, 2 = female, as the stub's phenotype file codes it): S001, S003, S004 OK and
# agreeing with the phenotype file; S002 PROBLEM (genotype male, reported female) and the phenotype says female; S005
# PROBLEM (genotype male, reported female) but the phenotype says male, as the genotypes do; S006 OK upstream (genotype
# and reported male) but the phenotype file says female; S007 TOO_FEW_X_SNPS (no genotype sex); S008 NO_REPORTED_SEX
# with an ambiguous genotype sex, the phenotype file female.
set -euo pipefail
OUT="${1:?out_dir}"; shift || true
CHROM_SPEC="1-22"
while [[ $# -gt 0 ]]; do case "$1" in --chromosomes) CHROM_SPEC="$2"; shift 2;; *) echo "unknown arg $1" >&2; exit 1;; esac; done
CHROMS=(); for part in ${CHROM_SPEC//,/ }; do if [[ "$part" =~ ^([0-9]+)-([0-9]+)$ ]]; then CHROMS+=($(seq "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}")); elif [[ "$part" =~ ^[0-9]+$ ]]; then CHROMS+=("$part"); else echo "bad --chromosomes value: $part" >&2; exit 1; fi; done
rm -rf "$OUT"; mkdir -p "$OUT"/{genotypes,ancestry,structure/strata,local_ancestry/flare,phenotypes,qc,run_record}
cd "$OUT"

SAMPLES=(S001 S002 S003 S004 S005 S006 S007 S008)
# .fam: FID IID father mother sex pheno — IID is the key
for s in "${SAMPLES[@]}"; do printf 'F_%s\t%s\t0\t0\t1\t-9\n' "$s" "$s"; done > genotypes/cohort.hardcall.nomaf.fam
cp genotypes/cohort.hardcall.nomaf.fam genotypes/cohort.hardcall.maf01.fam
# .bim: chr id cm pos a1 a2 ; nomaf has 6 sites, maf01 the 4 common ones (a subset)
printf '1\tchr1:10000:A:G\t0\t10000\tG\tA\n1\tchr1:20000:C:T\t0\t20000\tT\tC\n1\tchr1:30000:G:A\t0\t30000\tA\tG\n2\tchr2:10000:T:C\t0\t10000\tC\tT\n2\tchr2:20000:A:C\t0\t20000\tC\tA\n2\tchr2:30000:G:T\t0\t30000\tT\tG\n' > genotypes/cohort.hardcall.nomaf.bim
grep -v -e 'chr1:30000' -e 'chr2:30000' genotypes/cohort.hardcall.nomaf.bim > genotypes/cohort.hardcall.maf01.bim
# .bed: 3 magic bytes + ceil(8/4)=2 bytes per variant
mkbed() { local nv=$1 out=$2; { printf '\x6c\x1b\x01'; head -c $((2 * nv)) /dev/zero; } > "$out"; }
mkbed 6 genotypes/cohort.hardcall.nomaf.bed; mkbed 4 genotypes/cohort.hardcall.maf01.bed
# the imputation-quality method and the INFO field its score is written to (upstream lib/ImputationQuality.groovy)
QMETHOD="${STUB_QUALITY_METHOD:-magicalrsq}"
case "$QMETHOD" in magicalrsq) QFIELD=MRSQ; QLABEL="plain MagicalRsq" ;; *) QFIELD=MRSQX; QLABEL="MagicalRsq-X" ;; esac
QFIELD="${STUB_SCORE_FIELD:-$QFIELD}"
# dosage VCFs: three records per chromosome; per sample HDS = two haplotype ALT dosages, DS = their sum (3 dp),
# GT = each haplotype's dosage rounded, phased
mkdose() { local n=$1
  { printf '##fileformat=VCFv4.2\n##contig=<ID=chr%s>\n' "$n"
    printf '##INFO=<ID=R2,Number=1,Type=Float,Description="Estimated imputation accuracy (stub)">\n'
    printf '##INFO=<ID=%s,Number=1,Type=Float,Description="%s recalibrated imputation quality (stub)">\n' "$QFIELD" "$QLABEL"
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">\n'
    printf '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated ALT dose">\n'
    [[ "${STUB_NO_HDS:-0}" == 1 ]] || printf '##FORMAT=<ID=HDS,Number=2,Type=Float,Description="Estimated ALT dose on haplotype 1 and haplotype 2">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT'; printf '\t%s' "${SAMPLES[@]}"; printf '\n'
    awk -v c="chr$n" -v ns="${#SAMPLES[@]}" -v qf="$QFIELD" -v nohds="${STUB_NO_HDS:-0}" 'BEGIN { split("A G C T G A", al, " ")
      for (r = 1; r <= 3; r++) {
        printf "%s\t%d\t%s:%d:%s:%s\t%s\t%s\t.\tPASS\tR2=0.9%d;%s=0.8%d\t%s", c, r * 10000, c, r * 10000, al[2*r-1], al[2*r], al[2*r-1], al[2*r], r, qf, r, (nohds == 1 ? "GT:DS" : "GT:DS:HDS")
        for (s = 1; s <= ns; s++) { h1 = ((s * 7 + r * 3) % 10) / 10; h2 = ((s * 3 + r * 5) % 10) / 10
          if (nohds == 1) printf "\t%d|%d:%.3f", (h1 >= 0.5), (h2 >= 0.5), h1 + h2
          else printf "\t%d|%d:%.3f:%.3f,%.3f", (h1 >= 0.5), (h2 >= 0.5), h1 + h2, h1, h2 }
        printf "\n" } }'; } ; }
for n in "${CHROMS[@]}"; do
  if command -v bcftools >/dev/null; then
    mkdose "$n" | bcftools view -Oz -o "genotypes/chr${n}.phased.dose.vcf.gz" - && bcftools index -f -c "genotypes/chr${n}.phased.dose.vcf.gz"
  else
    printf 'placeholder dosage vcf chr%s\n' "$n" | gzip -c > "genotypes/chr${n}.phased.dose.vcf.gz"; printf 'csi' > "genotypes/chr${n}.phased.dose.vcf.gz.csi"
  fi; done

# ancestry: 24 columns; codes from GrafAnc 1.0.0; MajorGroup = hundreds digit
{ printf 'sample_id\tAncGroupID\tMajorGroup'; for c in GD1 GD2 GD3 EA1 EA2 EA3 EA4 AF1 AF2 AF3 EU1 EU2 EU3 SA1 SA2 IC1 IC2 IC3 Pe Pf Pa; do printf '\t%s' "$c"; done; printf '\n'
  codes=(300 300 301 100 101 600 600 800); groups=(EUR EUR EUR AFR AFR AMR AMR MIX)
  for i in "${!SAMPLES[@]}"; do printf '%s\t%s\t%s' "${SAMPLES[$i]}" "${codes[$i]}" "${groups[$i]}"; for k in $(seq 1 21); do printf '\t0.%02d' "$((i + k))"; done; printf '\n'; done; } > ancestry/ancestry_calls.tsv
{ printf 'Sample\t#SNPs\tGD1\tGD2\tGD3\tEA1\tEA2\tEA3\tEA4\tAF1\tAF2\tAF3\tEU1\tEU2\tEU3\tSA1\tSA2\tIC1\tIC2\tIC3\tPe\tPf\tPa\tRawPe\tRawPf\tRawPa\tAncGroupID\n'
  for s in "${SAMPLES[@]}"; do printf '%s\t100000' "$s"; for k in $(seq 1 24); do printf '\t0.1'; done; printf '\t300\n'; done; } > ancestry/grafanc_raw.txt
{ printf 'sample_id\tstratum\n'; strata=(EUR EUR EUR AFR AFR AMR AMR MIX); for i in "${!SAMPLES[@]}"; do printf '%s\t%s\n' "${SAMPLES[$i]}" "${strata[$i]}"; done; } > ancestry/strata.tsv
printf 'MajorGroup from GrafAnc AncGroupID hundreds digit; floor 50 per stratum with bundling; MIX retained (stub)\n' > ancestry/strata_rule.txt

# structure: cohort PCs, per-stratum PCs, placeholder rds
{ printf 'sample_id\tPC1\tPC2\tPC3\tPC4\tPC5\tPC6\n'; for s in "${SAMPLES[@]}"; do printf '%s\t0.01\t0.02\t0.03\t0.04\t0.05\t0.06\n' "$s"; done; } > structure/cohort.pcair.pcs.tsv
for S in $(awk -F'\t' 'NR>1{print $2}' ancestry/strata.tsv | sort -u); do
  { printf 'sample_id\tPC1\tPC2\tPC3\tPC4\tPC5\n'; awk -F'\t' -v s="$S" 'NR>1 && $2==s {printf "%s\t0.01\t0.02\t0.03\t0.04\t0.05\n", $1}' ancestry/strata.tsv; } > "structure/strata/${S}.pcair.pcs.tsv"; done
if command -v Rscript >/dev/null; then
  IDS="${SAMPLES[*]}" Rscript --vanilla -e 'ids <- strsplit(Sys.getenv("IDS"), " ")[[1]]; m <- diag(length(ids)); dimnames(m) <- list(ids, ids); saveRDS(m, "structure/cohort.pcrelate.grm.rds"); saveRDS(m / 2, "structure/cohort.pcrelate.kinship.rds")'
else
  printf 'placeholder rds' > structure/cohort.pcrelate.grm.rds; printf 'placeholder rds' > structure/cohort.pcrelate.kinship.rds
fi

# local ancestry: panel file in first-appearance order EUR, AFR, AMR -> index map 0,1,2; labels sorted
printf 'AFR\nAMR\nEUR\n' > local_ancestry/ancestry_labels.txt
LAI_METHOD="${STUB_LAI_METHOD:-}"
if [[ "$LAI_METHOD" == rfmix2 ]]; then
  # RFMix v2: the sample map given to rfmix, and per chromosome its msp (codes in RFMix's order AFR, AMR, EUR)
  rmdir local_ancestry/flare; mkdir -p local_ancestry/rfmix2
  printf 'REF001\tEUR\nREF002\tAFR\nREF003\tEUR\nREF004\tAMR\nREF005\tAFR\n' > local_ancestry/rfmix2_sample_map.txt
  for n in "${CHROMS[@]}"; do
    { printf '#Subpopulation order/codes: AFR=0\tAMR=1\tEUR=2\n'
      printf '#chm\tspos\tepos\tsgpos\tegpos\tn snps'; for s in "${SAMPLES[@]}"; do printf '\t%s.0\t%s.1' "$s" "$s"; done; printf '\n'
      printf 'chr%s\t10000\t30000\t0.00\t0.20\t3' "$n"; for i in "${!SAMPLES[@]}"; do printf '\t%d\t%d' $((i % 3)) $(((i + 1) % 3)); done; printf '\n'
    } > "local_ancestry/rfmix2/chr${n}.msp.tsv"
  done
else
  # FLARE: panel file in first-appearance order EUR, AFR, AMR -> index map 0,1,2; labels sorted
  printf 'REF001\tEUR\nREF002\tAFR\nREF003\tEUR\nREF004\tAMR\nREF005\tAFR\n' > local_ancestry/flare_panels.txt
  printf 'anc_index\tlabel\n0\tEUR\n1\tAFR\n2\tAMR\n' > local_ancestry/flare_index_map.tsv
  for n in "${CHROMS[@]}"; do printf 'placeholder flare vcf chr%s\n' "$n" | gzip -c > "local_ancestry/flare/chr${n}.anc.vcf.gz"; printf 'csi' > "local_ancestry/flare/chr${n}.anc.vcf.gz.csi"; done
fi

# phenotypes: MRD (0/1: no GWAS trait of this study since 11 Dec 2026, owner decision D1, but the MRD arms' subset
# column) and its level (1-4), EFS and OS (time, event; days from diagnosis), four
# covariates (sex, age at diagnosis, log10 WBC at diagnosis, cytogenetic risk: categorical), then the
# end of induction (eoi_day: the protocol day, 29 in COG and REDIAL, 46 in St. Jude) and the study group. Column positions are fixed: the tests edit columns by number.
{ printf 'FID\tIID\tsample_id\tmrd\tefs_time\tefs_event\tos_time\tos_event\tprotocol\tsex\tage_at_diagnosis\twbc_dx_log10\tcyto_risk\tmrd_level\teoi_day\tstudy_group\n'
  i=0; protos=(P1 P2 P3); groups=(COG_P9900 COG_AALL0232_0331 SJ_TXV REDIAL); cyto=(favorable unfavorable neutral)
  for s in "${SAMPLES[@]}"; do
    g=$((i % 4)); case $g in 0|1|3) e=29 ;; 2) e=46 ;; esac
    printf 'F_%s\t%s\t%s\t%d\t%s\t%d\t%s\t%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\n' "$s" "$s" "$s" $((i % 2)) "$((300 + i * 10)).5" $((i % 2)) "$((400 + i * 10))" $(( (i + 1) % 2 )) "${protos[$((i % 3))]}" $((1 + i % 2)) $((5 + i)) "1.$((2 + i))" "${cyto[$((i % 3))]}" $(( i % 2 == 0 ? 1 : 3 )) "$e" "${groups[$g]}"; i=$((i + 1)); done; } > phenotypes/phenotypes.tsv
printf 'sex\nage_at_diagnosis\nwbc_dx_log10\ncyto_risk\n' > phenotypes/covariates.txt

# qc and run record
printf 'kept_iid\tremoved_iid\tkinship\treason\n' > qc/removed_duplicates.tsv   # header-only: nothing removed
# heterozygosity flags (upstream FLAG_HETEROZYGOSITY; flagged, never removed): every sample 'none' here; the tests set a flag
{ printf 'IID\tgrafanc_group\tn_snps\tobserved_het\texpected_het\tF\tz\tz_reference\tflag\n'
  groups=(EUR EUR EUR AFR AFR AMR AMR MIX)
  for i in "${!SAMPLES[@]}"; do printf '%s\t%s\t100000\t0.30\t0.30\t0.00\t0.%d\tgroup\tnone\n' "${SAMPLES[$i]}" "${groups[$i]}" "$i"; done; } > qc/heterozygosity_flags.tsv
printf 'step\tn_in\tn_out\tn_removed\treason\n01_intake\t8\t8\t0\t-\n11_final_datasets\t8\t8\t0\t-\n' > qc/sample_accounting.tsv
printf 'id\tverdict\tn\tmessage\nM6_callrate_95\tPASS\t8\tall samples >= 0.95\nM6_mrsqx_applied\tPASS\t6\tMagicalRsq-X applied after each pass\n' > qc/qc_assertions.tsv
printf 'param\tvalue\nrun_lai\ttrue\nlai_methods\t%s\nimputation_quality_method\t%s\n' "${LAI_METHOD:-flare}" "$QMETHOD" > run_record/params.tsv
printf 'task_id\tname\tstatus\n1\tMODULE1:harmonize\tCOMPLETED\n' > run_record/trace.tsv

# The QC tables of 1-2 Dec 2026 (STUB_QC_TABLES=1; the header above says what each sample stands for)
REPORTS=no
if [[ "${STUB_QC_TABLES:-0}" == 1 ]]; then
  SEX_ON=1; [[ "${STUB_SEX_CHECK:-on}" == off ]] && SEX_ON=0
  PF_ON=1; [[ "${STUB_PLATFORM_FREQ:-on}" == off ]] && PF_ON=0
  # one sample (S999) removed upstream by the call rate: the intake had 9
  printf 'step\tn_in\tn_out\tn_removed\treason\n01_intake\t9\t9\t0\t-\n05_sample_call_rate\t9\t8\t1\tcall rate below 0.95\n11_final_datasets\t8\t8\t0\t-\n' > qc/sample_accounting.tsv
  { printf 'sample_id\tcheck\tmetric\tvalue\tthreshold\taction\tdetail\n'
    printf 'S999\tsample_call_rate\tcall_rate\t0.91\t0.95\tremove\tcall rate below the threshold\n'
    if [[ $SEX_ON == 1 ]]; then
      printf 'S002\tsex_check\tx_chromosome_F\t0.97\tfemale < 0.2, male > 0.8\tflag\tgenotype sex male, reported female (reported_sex_file), chipA\n'
      printf 'S005\tsex_check\tx_chromosome_F\t0.99\tfemale < 0.2, male > 0.8\tflag\tgenotype sex male, reported female (fam), chipB\n'
    fi; } > qc/flags_samples.tsv
  { printf 'variant_id\tcheck\tmetric\tvalue\tthreshold\taction\tdetail\n'
    printf 'chr3:1000:A:G\tvariant_call_rate\tcall_rate\t0.90\t0.95\tremove\tcall rate below the threshold\n'
    printf 'chr3:2000:C:T\tvariant_call_rate\tcall_rate\t0.85\t0.95\tremove\tcall rate below the threshold\n'
    printf 'chr1:20000:C:T\thwe\thwe_p_min\t1e-08\t1e-06\tflag\tsmallest HWE p in EUR\n'
    [[ $PF_ON == 1 ]] && printf 'chr1:10000:A:G\tplatform_frequency\tchip_vs_rest_p_min\t1e-12\t5e-08\tflag\tp < 5e-08 in major EUR: chipA (2) vs rest (1)\n'
    printf 'chr2:20000:A:C\tdifferential_missingness\tcallrate_gap\t0.05\t0.02\tflag\tcall-rate gap between GrafAnc groups\n'; } > qc/flags_variants.tsv
  { printf 'module\tstep\tcheck\tapplies_to\tthreshold\taction\tn_tested\tn_flagged\tn_removed\tfile\n'
    printf '6\t01_quality_pass2\timputation_quality\tvariants\tINFO/MRSQ >= 0.3 (magicalrsq_threshold)\tremove\t10\t4\t4\t-\n'
    printf '6\t05_callrate\tvariant_call_rate\tvariants\tcall rate >= 0.95\tremove\t8\t2\t2\tqc/flags_variants.tsv\n'
    printf '6\t05_callrate\tsample_call_rate\tsamples\tcall rate >= 0.95\tremove\t9\t1\t1\tqc/flags_samples.tsv\n'
    printf '6\t07_duplicates\tduplicates\tsamples\tKING kinship > 0.354\tremove\t8\t0\t0\tqc/flags_samples.tsv\n'
    printf '6\t07_duplicates\trelated_pairs\tsample_pairs\tKING kinship >= 0.0884\tlist\t8\t0\t0\tqc/related_pairs.tsv\n'
    printf '6\t08_heterozygosity\theterozygosity\tsamples\trobust |z| > 4\tflag\t8\t0\t0\tqc/flags_samples.tsv\n'
    printf '6\t08_heterozygosity\theterozygosity_review\tsamples\t3 < robust |z| <= 4\tflag\t8\t0\t0\tqc/flags_samples.tsv\n'
    printf '6\t09_hwe\thwe\tvariants\tHWE p < 1e-06\tflag\t6\t1\t0\tqc/flags_variants.tsv\n'
    if [[ $PF_ON == 1 ]]; then printf '6\t09b_platform_frequency\tplatform_frequency\tvariants\tp < 5e-08 (platform_freq_p)\tflag\t6\t1\t0\tqc/flags_variants.tsv\n'
    else printf '6\t09b_platform_frequency\tplatform_frequency\tvariants\toff (platform_freq_action = off)\toff\t0\t0\t0\t-\n'; fi
    printf '6\t12_final_maf01\tmaf_mac\tvariants\tMAF >= 0.01 and MAC >= 10 in a GrafAnc group\tsplit\t6\t2\t0\t-\n'
    printf '7\t02_callrate_by_ancestry\tdifferential_missingness\tvariants\tcall-rate gap > 0.02\tflag\t8\t1\t0\tqc/flags_variants.tsv\n'
    if [[ $SEX_ON == 1 ]]; then printf '1\t-\tsex_check\tsamples\tfemale F < 0.2, male F > 0.8, >= 200 informative X SNPs\tflag\t6\t2\t0\tqc/sex_check.tsv\n'
    else printf '1\t-\tsex_check\tsamples\toff (check_sex = false)\toff\t0\t0\t0\t-\n'; fi; } > qc/qc_summary.tsv
  printf 'iid1\tiid2\tkinship\tdegree\taction\n' > qc/related_pairs.tsv
  if [[ $SEX_ON == 1 ]]; then
    { printf 'sample_id\tplatform\treported_sex\treported_sex_source\tgenotype_sex\tF\tx_snps\ty_calls\tstatus\n'
      printf 'S001\tchipA\tmale\treported_sex_file\tmale\t0.98\t412\t30\tOK\n'
      printf 'S002\tchipA\tfemale\treported_sex_file\tmale\t0.97\t405\t28\tPROBLEM\n'
      printf 'S003\tchipA\tmale\treported_sex_file\tmale\t0.96\t410\t29\tOK\n'
      printf 'S004\tchipA\tfemale\treported_sex_file\tfemale\t0.02\t399\t1\tOK\n'
      printf 'S005\tchipB\tfemale\tfam\tmale\t0.99\t388\tNA\tPROBLEM\n'
      printf 'S006\tchipB\tmale\tfam\tmale\t0.95\t391\tNA\tOK\n'
      printf 'S007\tchipB\tmale\tfam\tnot_called\tNA\t150\tNA\tTOO_FEW_X_SNPS\n'
      printf 'S008\tchipB\tunknown\tnone\tambiguous\t0.51\t380\tNA\tNO_REPORTED_SEX\n'; } > qc/sex_check.tsv
  fi
  if [[ $PF_ON == 1 ]]; then
    { printf 'group_level\tgroup\tn_group\tplatform\tn_platform\tn_rest\trest_platforms\tstatus\tn_pcs\tn_variants_tested\tn_variants_failed\tmin_p\n'
      printf 'major\tEUR\t3\tchipA\t2\t1\tchipB:1\ttested\t10\t6\t1\t1e-12\n'
      printf 'major\tEUR\t3\tchipB\t1\t2\tchipA:2\tsame test as chipA vs rest (two chips in the group)\t-\t-\t-\t-\n'
      printf 'major\tAFR\t2\tchipB\t2\t0\t-\tnot tested (one chip in the group)\t-\t-\t-\t-\n'; } > qc/platform_frequency.tsv
  fi
  if [[ "${STUB_REPORTS:-0}" == 1 ]]; then
    REPORTS=yes; mkdir -p reports/variants
    vlist() { local out="$1"; shift; { printf 'variant_id\treason\n'; printf '%s\n' "$@"; } | gzip -n > "$out"; }
    vlist reports/variants/qc_variant_call_rate__cohort.txt.gz $'chr3:1000:A:G\tcall rate 0.90 < 0.95' $'chr3:2000:C:T\tcall rate 0.85 < 0.95'
    vlist reports/variants/qc_hwe__cohort.txt.gz $'chr1:20000:C:T\tHWE p 1e-08 < 1e-06 (flagged)'
    { printf 'stage\tmodule\tprocess\tunit\tn_samples_in\tn_samples_out\tn_samples_removed\tn_samples_flagged\tn_variants_in\tn_variants_out\tn_variants_removed\tn_variants_flagged\taction\tdetail_file\n'
      printf 'qc_sample_call_rate\t6\tSAMPLE_CALL_RATE\tcohort\t9\t8\t1\t0\tNA\tNA\tNA\tNA\tremove\treports/dropped_samples.tsv\n'
      printf 'qc_variant_call_rate\t6\tVARIANT_CALL_RATE\tcohort\tNA\tNA\tNA\tNA\t8\t6\t2\t0\tremove\treports/variants/qc_variant_call_rate__cohort.txt.gz\n'
      printf 'qc_hwe\t6\tHWE\tcohort\tNA\tNA\tNA\tNA\t6\t6\t0\t1\tflag\treports/variants/qc_hwe__cohort.txt.gz\n'
      if [[ $SEX_ON == 1 ]]; then printf 'sex_check\t1\tSEX_CHECK\tcohort\t8\t8\t0\t2\tNA\tNA\tNA\tNA\tflag\tqc/sex_check.tsv\n'; fi
      printf 'accuracy\t8\tACCURACY\tcohort\tnot run\tnot run\tnot run\tnot run\tnot run\tnot run\tnot run\tnot run\tnot run\t-\n'; } > reports/accounting.tsv
    printf '# Run accounting (stub)\n\nSee accounting.tsv.\n' > reports/accounting.md
    { printf 'sample_id\tstage\treason\taction\n'
      printf 'S999\tqc_sample_call_rate\tcall rate 0.91 < 0.95\tremove\n'
      if [[ $SEX_ON == 1 ]]; then printf 'S002\tsex_check\tgenotype sex male, reported female\tflag\nS005\tsex_check\tgenotype sex male, reported female\tflag\n'; fi; } > reports/dropped_samples.tsv
    cp qc/qc_summary.tsv reports/qc_summary.tsv
    { printf 'report\tfile\tsource\tstatus\n'
      printf 'accounting\treports/accounting.tsv\taccounting_report.py\twritten\n'
      printf 'accounting_md\treports/accounting.md\taccounting_report.py\twritten\n'
      printf 'dropped_samples\treports/dropped_samples.tsv\taccounting_report.py\twritten\n'
      printf 'qc_summary\treports/qc_summary.tsv\tqc/qc_summary.tsv\tcopied\n'
      printf 'variants_call_rate\treports/variants/qc_variant_call_rate__cohort.txt.gz\taccounting_report.py\twritten\n'
      printf 'variants_hwe\treports/variants/qc_hwe__cohort.txt.gz\taccounting_report.py\twritten\n'
      printf 'accuracy\treports/accuracy\tModule 8\tnot run (run_benchmarking = false)\n'; } > reports/index.tsv
  fi
fi

# manifest in the documented format
role() { case "$1" in
  genotypes/cohort.hardcall.nomaf.*) echo hardcall_nomaf;; genotypes/cohort.hardcall.maf01.*) echo hardcall_maf01;; genotypes/chr*.phased.dose.vcf.gz) echo dosage_vcf;;
  genotypes/chr*.phased.dose.vcf.gz.csi) echo dosage_vcf_index;; ancestry/ancestry_calls.tsv) echo ancestry_calls;; ancestry/strata.tsv) echo strata;; ancestry/strata_rule.txt) echo strata_rule;;
  structure/strata/*.pcair.pcs.tsv) echo stratum_pcs;; structure/cohort.pcair.pcs.tsv) echo cohort_pcs;; structure/cohort.pcrelate.*.rds) echo structure_rds;;
  ancestry/grafanc_raw.txt) echo grafanc_raw;; local_ancestry/flare/chr*.anc.vcf.gz) echo flare_anc;;
  local_ancestry/flare/chr*.anc.vcf.gz.csi) echo flare_anc_index;; local_ancestry/flare_panels.txt) echo flare_panels;;
  local_ancestry/rfmix2/chr*.msp.tsv) echo rfmix2_msp;; local_ancestry/rfmix2_sample_map.txt) echo rfmix2_sample_map;;
  local_ancestry/ancestry_labels.txt) echo ancestry_labels;; local_ancestry/flare_index_map.tsv) echo flare_index_map;; phenotypes/phenotypes.tsv) echo phenotypes;;
  phenotypes/covariates.txt) echo covariates;; qc/removed_duplicates.tsv) echo removed_duplicates;;
  qc/sample_accounting.tsv) echo sample_accounting;; qc/qc_assertions.tsv) echo qc_assertions;;
  qc/flags_samples.tsv) echo qc_flags_samples;; qc/flags_variants.tsv) echo qc_flags_variants;; qc/qc_summary.tsv) echo qc_summary;;
  qc/sex_check.tsv) echo qc_sex_check;; qc/platform_frequency.tsv) echo qc_platform_frequency;; reports/*) echo report;;
  run_record/*) echo run_record;; *) echo other;; esac; }
DIRS=(genotypes ancestry structure local_ancestry phenotypes qc run_record); [[ "$REPORTS" == yes ]] && DIRS+=(reports)
{ printf '# run_id\tstub-run\n# upstream_git_sha\t0000000\n# imputation_server\t%s\n# duplicates_removed\tno\n# imputation_quality_method\t%s\n# build\thg38\n' "${STUB_SERVER:-topmed}" "${STUB_MANIFEST_METHOD:-$QMETHOD}"
  [[ -n "$LAI_METHOD" ]] && printf '# lai_method\t%s\n' "$LAI_METHOD"
  [[ "$REPORTS" == yes ]] && printf '# reports\tyes\n'
  printf 'path\tsha256\tbytes\trole\n'
  find "${DIRS[@]}" -type f | LC_ALL=C sort | while read -r p; do
    printf '%s\t%s\t%s\t%s\n' "$p" "$(sha256sum "$p" | cut -d' ' -f1)" "$(stat -c %s "$p")" "$(role "$p")"; done; } > manifest.tsv
echo "stub bundle written to $OUT (chromosomes $CHROM_SPEC)"
