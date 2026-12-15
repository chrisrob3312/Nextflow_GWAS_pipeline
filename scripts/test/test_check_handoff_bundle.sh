#!/usr/bin/env bash
# Exercise bin/check_handoff_bundle.sh: an intact stub is accepted; each deliberate break is refused
# with its own message. usage: scripts/test/test_check_handoff_bundle.sh [work_dir]
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; REPO="$(cd "$HERE/../.." && pwd)"
CHECK="$REPO/bin/check_handoff_bundle.sh"; MK="$HERE/make_stub_bundle.sh"
W="${1:-$(mktemp -d)}"; mkdir -p "$W"; pass=0; failn=0; skipn=0
ok()   { echo "  ok   $1"; pass=$((pass + 1)); }
bad()  { echo "  FAIL $1"; failn=$((failn + 1)); }
TOOLS=(); command -v bcftools >/dev/null && command -v Rscript >/dev/null || TOOLS=(--allow-missing-tools)
expect_accept() { # name, bundle, args...
  local name=$1 b=$2; shift 2
  if out=$("$CHECK" "$b" "${TOOLS[@]}" "$@" 2>&1); then ok "$name: accepted"; else bad "$name: refused — $out"; fi; }
expect_refuse() { # name, bundle, pattern, args...
  local name=$1 b=$2 pat=$3; shift 3
  out=$("$CHECK" "$b" "${TOOLS[@]}" "$@" 2>&1); rc=$?
  if [[ $rc -ne 0 && "$out" == *"$pat"* ]]; then ok "$name: refused with '$pat'"; else bad "$name: rc=$rc, output: $out"; fi; }
remanifest() { # rewrite checksums after a deliberate edit so the break under test is the first failure
  ( cd "$1" && { grep '^#' manifest.tsv; printf 'path\tsha256\tbytes\trole\n'
      dirs=(); for d in genotypes ancestry structure local_ancestry phenotypes qc run_record; do [[ -d "$d" ]] && dirs+=("$d"); done
      find "${dirs[@]}" -type f | LC_ALL=C sort | while read -r p; do
        r=other; case "$p" in genotypes/cohort.hardcall.maf01.*) r=hardcall_maf01;; genotypes/cohort.hardcall.nomaf.*) r=hardcall_nomaf;; esac
        printf '%s\t%s\t%s\t%s\n' "$p" "$(sha256sum "$p" | cut -d' ' -f1)" "$(stat -c %s "$p")" "$r"; done; } > manifest.new && mv manifest.new manifest.tsv ); }
fresh() { "$MK" "$W/$1" "${@:2}" >/dev/null; echo "$W/$1"; }

b=$(fresh intact);                                         expect_accept "intact bundle" "$b"
b=$(fresh intact_nosha);                                   expect_accept "intact bundle, --no-sha" "$b" --no-sha
b=$(fresh ladder --chromosomes 21,22);                     expect_accept "ladder bundle on chr21-22 with --chromosomes 21,22" "$b" --chromosomes 21,22
b=$(fresh ladder_default --chromosomes 21,22);             expect_refuse "ladder bundle checked as 1-22" "$b" "chr1.phased.dose.vcf.gz is missing or empty"
b=$(fresh extra_site); printf '3\tchr3:5:A:T\t0\t5\tT\tA\n' >> "$b/genotypes/cohort.hardcall.maf01.bim"; printf '\0\0' >> "$b/genotypes/cohort.hardcall.maf01.bed"; remanifest "$b"
                                                           expect_refuse "maf01 site absent from nomaf" "$b" "site(s) absent from nomaf"
b=$(fresh bed_short); truncate -s 10 "$b/genotypes/cohort.hardcall.maf01.bed"; remanifest "$b"
                                                           expect_refuse "truncated maf01 .bed" "$b" "cohort.hardcall.maf01.bed is 10 bytes"
b=$(fresh fam_differ); sed -i 's/^F_S008\tS008/F_S008\tS999/' "$b/genotypes/cohort.hardcall.nomaf.fam"; remanifest "$b"
                                                           expect_refuse "nomaf and maf01 .fam differ" "$b" ".fam files differ"
b=$(fresh old_pheno); sed -i '1s/efs_time\tefs_event\tos_time\tos_event/time\tevent\tos_time\tos_event/' "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "old two-column time/event header" "$b" "lacks column 'efs_time'"
b=$(fresh event2); awk -F'\t' 'BEGIN{OFS="\t"} NR==2{$8=2} {print}' "$b/phenotypes/phenotypes.tsv" > "$b/p.tmp" && mv "$b/p.tmp" "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "os_event = 2" "$b" "os_event has a value other than 0, 1 or NA"
b=$(fresh mrn); sed -i '1s/$/\tmrn/' "$b/phenotypes/phenotypes.tsv"; sed -i '2,$s/$/\t1/' "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "forbidden column mrn" "$b" "forbidden column 'mrn'"
b=$(fresh no_lai); rm -r "$b/local_ancestry"; remanifest "$b"
                                                           expect_refuse "bundle without local_ancestry/" "$b" "local_ancestry/flare_panels.txt is missing or empty"
b=$(fresh labels_unsorted); printf 'EUR\nAFR\nAMR\n' > "$b/local_ancestry/ancestry_labels.txt"; remanifest "$b"
                                                           expect_refuse "ancestry_labels.txt not alphabetical" "$b" "not in alphabetical order"
b=$(fresh index_order); printf 'anc_index\tlabel\n0\tAFR\n1\tEUR\n2\tAMR\n' > "$b/local_ancestry/flare_index_map.tsv"; remanifest "$b"
                                                           expect_refuse "flare_index_map.tsv not panel order" "$b" "order of first appearance"
b=$(fresh bad_code); sed -i '2s/\t300\tEUR/\t999\tEUR/' "$b/ancestry/ancestry_calls.tsv"; remanifest "$b"
                                                           expect_refuse "AncGroupID 999" "$b" "is not a GrafAnc code"
b=$(fresh wrong_group); sed -i '2s/\t300\tEUR/\t300\tAFR/' "$b/ancestry/ancestry_calls.tsv"; remanifest "$b"
                                                           expect_refuse "MajorGroup disagrees with code" "$b" "does not match AncGroupID"
b=$(fresh no_pass); printf 'id\tverdict\tn\tmessage\nM6_note\tINFO\t8\tinformational only\n' > "$b/qc/qc_assertions.tsv"; remanifest "$b"
                                                           expect_refuse "no PASS in qc_assertions (INFO only)" "$b" "no PASS verdict"
b=$(fresh dups_contradict); printf 'S002\tS001\tduplicate\n' >> "$b/qc/removed_duplicates.tsv"; remanifest "$b"
                                                           expect_refuse "duplicates_removed=no with removals listed" "$b" "duplicates_removed=no but"
b=$(fresh covariate_missing); printf 'not_a_column\n' >> "$b/phenotypes/covariates.txt"; remanifest "$b"
                                                           expect_refuse "covariate not a phenotype column" "$b" "covariate 'not_a_column' not in"
b=$(fresh checksum_drift); sed -i 's/flare/flarf/' "$b/run_record/params.tsv"
                                                           expect_refuse "checksum drift (same size)" "$b" "checksum mismatch"
b=$(fresh size_drift); printf 'x' >> "$b/run_record/params.tsv"
                                                           expect_refuse "size drift" "$b" "size mismatch"

if ! command -v bcftools >/dev/null || ! command -v Rscript >/dev/null; then
  b=$(fresh tools_default); out=$("$CHECK" "$b" 2>&1); rc=$?
  if [[ $rc -ne 0 && "$out" == *"is not on PATH"* ]]; then ok "missing tools refused by default (no --allow-missing-tools)"; else bad "missing tools: rc=$rc $out"; fi
fi
# M-06: one sample key; PLINK's FID_IID VCF naming is named as the cause
if command -v bcftools >/dev/null; then
  rehead() { local b=$1 names=$2; for v in "$b"/genotypes/chr*.phased.dose.vcf.gz; do
      bcftools reheader -s "$names" -o "$v.new" "$v" && mv "$v.new" "$v" && bcftools index -f -c "$v"; done; remanifest "$b"; }
  b=$(fresh fid_iid); awk '{print $1 "_" $2}' "$b/genotypes/cohort.hardcall.maf01.fam" > "$W/fid_iid.txt"; rehead "$b" "$W/fid_iid.txt"
  expect_refuse "VCF header uses FID_IID" "$b" "sample ID mismatch: chr1.phased.dose.vcf.gz vs fam: the VCF names its samples FID_IID (e.g. F_S001_S001, .fam IID S001)"
  out=$("$CHECK" "$b" "${TOOLS[@]}" --qc-dir "$W/qc_fid" 2>&1)
  grep -q $'^handoff_sample_ids\tFAIL\t8\tsample ID mismatch: chr1.phased.dose.vcf.gz vs fam' "$W"/qc_fid/assertions.d/*.tsv 2>/dev/null \
    && grep -q $'^handoff_sample_ids\tcohort\tNA\tNA\t8\t0\t8\t' "$W"/qc_fid/accounting.d/*.tsv 2>/dev/null \
    && ok "--qc-dir: the FID_IID refusal is filed as handoff_sample_ids FAIL with an accounting row 8 -> 0" || bad "qc-dir fail rows: $(cat "$W"/qc_fid/*/*.tsv 2>&1)"
  b=$(fresh vcf_order); awk '{print $2}' "$b/genotypes/cohort.hardcall.maf01.fam" | sed '1{h;d};2{G}' > "$W/swapped.txt"; rehead "$b" "$W/swapped.txt"
  expect_refuse "VCF samples in another order" "$b" "sample ID mismatch: chr1.phased.dose.vcf.gz vs fam: same samples, different order (first difference at line 1)"
  b=$(fresh ids_agree); out=$("$CHECK" "$b" "${TOOLS[@]}" --qc-dir "$W/qc_ok" 2>&1); rc=$?
  [[ $rc -eq 0 ]] && grep -q $'^handoff_sample_ids\tPASS\t8\tVCF samples (chr1, chr22) == .fam IID in order == phenotypes.tsv IID == sample_id$' "$W"/qc_ok/assertions.d/*.tsv \
    && grep -q $'^handoff_sample_ids\tcohort\tNA\tNA\t8\t8\t0\t' "$W"/qc_ok/accounting.d/*.tsv \
    && ok "IDs agree: accepted; --qc-dir gets handoff_sample_ids PASS and an accounting row 8 -> 8" || bad "ids agree: rc=$rc $out"
fi
b=$(fresh pheno_id); sed -i 's/^F_S008\tS008\tS008\t/F_S008\tS999\tS999\t/' "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "phenotype sample_id not a .fam IID" "$b" "sample ID mismatch: phenotypes.tsv vs fam: the sample_id set differs from the .fam IID set"
b=$(fresh rel_path); ( cd "$W" && "$CHECK" rel_path "${TOOLS[@]}" >/dev/null 2>&1 ) && ok "relative bundle path accepted" || bad "relative bundle path refused"
b=$(fresh many_extra); awk 'BEGIN{for(i=1;i<=200000;i++) printf "3\tchr3:%d:A:T\t0\t%d\tT\tA\n", i, i}' >> "$b/genotypes/cohort.hardcall.maf01.bim"; head -c $((2 * 200000)) /dev/zero >> "$b/genotypes/cohort.hardcall.maf01.bed"; remanifest "$b"
                                                           expect_refuse "200,000 maf01 sites absent from nomaf (no SIGPIPE death)" "$b" "maf01 carries 200000 site(s) absent from nomaf"
b=$(fresh no_protocol); awk -F'\t' 'BEGIN{OFS="\t"} {$9=""; print}' "$b/phenotypes/phenotypes.tsv" | sed '1s/\t\t/\t/' > "$b/p.tmp"; sed -i '1s/os_event\tsex/os_event\tsex/' "$b/p.tmp"; awk -F'\t' 'BEGIN{OFS="\t"} NR==1{$9="dropme"} {print}' "$b/p.tmp" > "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "phenotypes without a protocol column" "$b" "lacks column 'protocol'"
b=$(fresh blank_protocol); awk -F'\t' 'BEGIN{OFS="\t"} NR==3{$9=""} {print}' "$b/phenotypes/phenotypes.tsv" > "$b/p.tmp" && mv "$b/p.tmp" "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "blank protocol value" "$b" "blank protocol"
# 17 Nov 2026: mrd_level (1-4, NA), eoi_day (days from diagnosis), study_group; the landmark counts in the ACCEPTED line
pheno_set() { # bundle, row, column, value: one phenotype cell
  awk -F'\t' -v r="$2" -v c="$3" -v v="$4" 'BEGIN{OFS="\t"} NR==r{$c=v} {print}' "$1/phenotypes/phenotypes.tsv" > "$1/p.tmp" && mv "$1/p.tmp" "$1/phenotypes/phenotypes.tsv"; }
b=$(fresh pre_17nov); cut -f1-13 "$b/phenotypes/phenotypes.tsv" > "$b/p.tmp" && mv "$b/p.tmp" "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "bundle made before 17 Nov (no mrd_level, eoi_day, study_group)" "$b" "lacks column 'mrd_level'"
b=$(fresh mrd_level9); pheno_set "$b" 2 14 9; remanifest "$b"
                                                           expect_refuse "mrd_level = 9 (COLUMN_LEVELS)" "$b" "mrd_level has the value '9', not one of 1, 2, 3, 4 or NA"
b=$(fresh mrd_level5); pheno_set "$b" 2 14 5; remanifest "$b"
                                                           expect_refuse "mrd_level = 5 (COLUMN_LEVELS)" "$b" "mrd_level has the value '5', not one of 1, 2, 3, 4 or NA"
b=$(fresh cyto_bad); pheno_set "$b" 3 13 high; remanifest "$b"
                                                           expect_refuse "cyto_risk = high (COLUMN_LEVELS)" "$b" "cyto_risk has the value 'high', not one of favorable, unfavorable, neutral or NA"
# The binary model's 0/1 check, kept generic: since 11 Dec 2026 (owner decision D1) this study declares no binary trait,
# so a test-local settings file declares one (trait.mrd = binary), as another study would
printf 'trait.mrd = binary\n' > "$W/settings_binary_mrd.txt"
b=$(fresh mrd2); pheno_set "$b" 2 4 2; remanifest "$b"
                                                           expect_refuse "binary trait mrd = 2 (a test-local settings file declaring trait.mrd = binary)" "$b" "mrd has a value other than 0, 1 or NA (binary trait)" --settings "$W/settings_binary_mrd.txt"
# The study's own settings after D1 (11 Dec 2026): mrd is no trait, but the MRD arms subset on it, so the checker still
# asks for it (REQUIRED_COLUMNS) and its 0/1 coding (COLUMN_LEVELS mrd:0/1)
                                                           expect_refuse "mrd = 2 under this study's settings (COLUMN_LEVELS mrd:0/1, 11 Dec 2026)" "$b" "mrd has the value '2', not one of 0, 1 or NA (COLUMN_LEVELS"
b=$(fresh no_mrd); cut -f1-3,5- "$b/phenotypes/phenotypes.tsv" > "$b/p.tmp" && mv "$b/p.tmp" "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "no mrd column under this study's settings (the MRD arms' subset column, REQUIRED_COLUMNS, 11 Dec 2026)" "$b" "lacks column 'mrd' (needed by REQUIRED_COLUMNS"
# the quality-score field follows the upstream method (20 Nov 2026): plain MagicalRsq -> INFO/MRSQ (default), MagicalRsq-X -> INFO/MRSQX
if command -v bcftools > /dev/null; then
b=$(fresh q_plain); out=$("$CHECK" "$b" "${TOOLS[@]}" 2>&1); rc=$?
[[ $rc -eq 0 && "$out" == *"score=INFO/MRSQ (imputation_quality_method=magicalrsq)"* ]] && ok "plain MagicalRsq bundle (INFO/MRSQ): accepted, the field named" || bad "q_plain: rc=$rc $out"
b=$(STUB_QUALITY_METHOD=magicalrsqx fresh q_x); out=$("$CHECK" "$b" "${TOOLS[@]}" 2>&1); rc=$?
[[ $rc -eq 0 && "$out" == *"score=INFO/MRSQX (imputation_quality_method=magicalrsqx)"* ]] && ok "MagicalRsq-X bundle (INFO/MRSQX): accepted" || bad "q_x: rc=$rc $out"
b=$(STUB_SCORE_FIELD=MRSQX fresh q_mismatch)
                                                           expect_refuse "manifest magicalrsq, VCFs carry INFO/MRSQX" "$b" "has no INFO/MRSQ (the plain MagicalRsq score"
fi
b=$(STUB_MANIFEST_METHOD=server_rsq fresh q_server)
                                                           expect_refuse "imputation_quality_method server_rsq" "$b" "imputation_quality_method 'server_rsq': the dosage VCFs carry no calibrated score"
b=$(fresh q_params); sed -i 's/^imputation_quality_method\tmagicalrsq$/imputation_quality_method\tmagicalrsqx/' "$b/run_record/params.tsv"; remanifest "$b"
                                                           expect_refuse "run record disagrees with the manifest's method" "$b" "manifest.tsv says imputation_quality_method=magicalrsq but run_record/params.tsv records magicalrsqx"
b=$(fresh no_cyto_ref); sed -i 's/\tfavorable\t/\tneutral\t/' "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "FACTOR_COVARIATES reference level absent" "$b" "cyto_risk: the reference level 'favorable' (FACTOR_COVARIATES"
# eoi_day (decided 17 Nov 2026, REDIAL 18 Nov): the protocol day, 29 in COG and REDIAL (converted to the COG format),
# 46 in St. Jude; the rule is EOI_PROTOCOL_DAY in the settings file, not in the checker
b=$(fresh eoi_cog_off); pheno_set "$b" 2 15 31; pheno_set "$b" 6 15 NA; remanifest "$b"
                                                           expect_refuse "COG rows off day 29" "$b" "eoi_day: 2 row(s) of study_group COG_P9900 are not at the protocol day 29 (EOI_PROTOCOL_DAY"
b=$(fresh eoi_sj_off); pheno_set "$b" 4 15 29; remanifest "$b"
                                                           expect_refuse "St. Jude row off day 46" "$b" "eoi_day: 1 row(s) of study_group SJ_TXV are not at the protocol day 46"
b=$(fresh eoi_redial_off); pheno_set "$b" 5 15 41; remanifest "$b"
                                                           expect_refuse "REDIAL row off day 29" "$b" "eoi_day: 1 row(s) of study_group REDIAL are not at the protocol day 29"
b=$(fresh eoi_group_unlisted); pheno_set "$b" 5 15 41; pheno_set "$b" 9 15 NA; remanifest "$b"
out=$(EOI_PROTOCOL_DAY=COG_P9900:29,COG_AALL0232_0331:29,SJ_TXV:46 "$CHECK" "$b" "${TOOLS[@]}" 2>&1); rc=$?
[[ $rc -eq 0 ]] && ok "a group the setting does not list keeps each child's own day (41) or NA (another study's use)" || bad "unlisted group: rc=$rc $out"
b=$(fresh eoi_rule_env); remanifest "$b"
out=$(EOI_PROTOCOL_DAY=COG_P9900:28 "$CHECK" "$b" "${TOOLS[@]}" 2>&1); rc=$?
[[ $rc -ne 0 && "$out" == *"of study_group COG_P9900 are not at the protocol day 28"* ]] && ok "the protocol day comes from the settings (EOI_PROTOCOL_DAY=COG_P9900:28 in the environment beats the file)" || bad "rule from settings: rc=$rc $out"
out=$("$CHECK" "$b" "${TOOLS[@]}" --settings "$REPO/config/gwas_settings.example_generic.txt" 2>&1); rc=$?
[[ $rc -ne 0 && "$out" == *"lacks column 'case_status' (needed by trait case_status"* ]] && ok "--settings: another study's settings ask for its own columns" || bad "--settings generic: rc=$rc $out"
b=$(fresh eoi_negative); pheno_set "$b" 2 15 -3; remanifest "$b"
                                                           expect_refuse "negative eoi_day" "$b" "eoi_day has a negative value"
b=$(fresh os_negative); pheno_set "$b" 3 7 -12; remanifest "$b"
                                                           expect_refuse "negative os_time" "$b" "os_time has a negative value"
b=$(fresh blank_group); pheno_set "$b" 4 16 ""; remanifest "$b"
                                                           expect_refuse "blank study_group" "$b" "blank study_group"
b=$(fresh landmark_note); pheno_set "$b" 2 5 20; pheno_set "$b" 5 15 NA; remanifest "$b"
# REDIAL is at its protocol day here (18 Nov 2026), so the NA row needs a group the rule does not list (another study's use)
out=$(EOI_PROTOCOL_DAY=COG_P9900:29,COG_AALL0232_0331:29,SJ_TXV:46 "$CHECK" "$b" "${TOOLS[@]}" 2>&1) && [[ "$out" == *"landmark: at or before eoi_day efs 1, os 0, no eoi_day 1"* ]] \
  && ok "ACCEPTED line counts the children the landmark leaves out (efs_time 20 <= eoi_day 29; one eoi_day NA in a group without a protocol day)" || bad "landmark note: $out"
b=$(fresh iid_ne_sid); awk -F'\t' 'BEGIN{OFS="\t"} NR==2{$3="S002"} NR==3{$3="S001"} {print}' "$b/phenotypes/phenotypes.tsv" > "$b/p.tmp" && mv "$b/p.tmp" "$b/phenotypes/phenotypes.tsv"; remanifest "$b"
                                                           expect_refuse "IID differs from sample_id on a row" "$b" "IID != sample_id"
b=$(fresh fail_verdict); printf 'M6_het\tFAIL\t8\tthree samples beyond 3 SD\n' >> "$b/qc/qc_assertions.tsv"; remanifest "$b"
                                                           expect_refuse "a FAIL verdict in qc_assertions" "$b" "FAIL verdict(s): M6_het"
b=$(fresh unlisted); grep -v $'^ancestry/strata_rule.txt\t' "$b/manifest.tsv" > "$b/m.tmp" && mv "$b/m.tmp" "$b/manifest.tsv"
                                                           expect_refuse "required file missing from the manifest" "$b" "not listed in manifest.tsv: ancestry/strata_rule.txt"
b=$(fresh dup_header); printf 'sample_id\tkept_of\treason\n' > "$b/qc/removed_duplicates.tsv"; remanifest "$b"
                                                           expect_refuse "removed_duplicates.tsv with the wrong header" "$b" "header must be kept_iid removed_iid kinship reason"
b=$(fresh strata_prefix); sed -i '1s/stratum/stratumX/' "$b/ancestry/strata.tsv"; remanifest "$b"
                                                           expect_refuse "strata header column named stratumX" "$b" "strata.tsv header must start"
b=$(fresh cov_regex); printf 'age.at.diagnosis\n' >> "$b/phenotypes/covariates.txt"; remanifest "$b"
                                                           expect_refuse "covariate name with regex dots is not a column" "$b" "covariate 'age.at.diagnosis' not in"
b=$(fresh cov_nonl); printf 'not_a_column' >> "$b/phenotypes/covariates.txt"; remanifest "$b"
                                                           expect_refuse "last covariate without a trailing newline" "$b" "covariate 'not_a_column' not in"
b=$(fresh bad_role); sed -i $'s/\thardcall_maf01$/\thardcall/' "$b/manifest.tsv"
                                                           expect_refuse "wrong manifest role on a hard-call row" "$b" "manifest role of a hard-call file"
b=$(fresh clean_on_refuse); printf 'x' >> "$b/run_record/params.tsv"; "$CHECK" "$b" "${TOOLS[@]}" >/dev/null 2>&1 || true
                                                           if ls -A "$b" | grep -q '^\.'; then bad "refused bundle left scratch dotfiles"; else ok "refused bundle left no scratch files"; fi

# Per-haplotype dosages (FORMAT/HDS). These edit the stub's real dosage VCFs, so they need bcftools; without it
# the stub's VCFs are placeholders, the checker SKIPS its VCF checks, and these cases are reported as skipped.
vcf_filter() { # bundle, chr, filter command...: VCF text through the filter, re-bgzipped and re-indexed in place
  local v="$1/genotypes/chr$2.phased.dose.vcf.gz"; shift 2
  bcftools view "$v" | "$@" | bcftools view -Oz -o "$v.tmp" - && mv "$v.tmp" "$v" && bcftools index -f -c "$v"; }
s003_first() { # replace DS:HDS of sample S003 (column 12) on the first record; GT kept
  awk -v cell="$1" 'BEGIN { FS = OFS = "\t" } !/^#/ && !done { split($12, a, ":"); $12 = a[1] ":" cell; done = 1 } { print }'; }
HDS_CASES=("dosage VCF without FORMAT/HDS (chr1)" "dosage VCF without FORMAT/HDS on a middle chromosome (chr12)" "FORMAT/HDS declared Number=1"
           "FORMAT/HDS inconsistent with FORMAT/DS (chr22)" "FORMAT/HDS missing where FORMAT/DS is present" "FORMAT/HDS off FORMAT/DS by exactly 0.01 (rounding)")
if command -v bcftools >/dev/null; then
  b=$(fresh no_hds); vcf_filter "$b" 1 bcftools annotate -x FORMAT/HDS -; remanifest "$b"
                                                           expect_refuse "${HDS_CASES[0]}" "$b" "chr1.phased.dose.vcf.gz has no FORMAT/HDS header line"
  b=$(fresh no_hds_mid); vcf_filter "$b" 12 bcftools annotate -x FORMAT/HDS -; remanifest "$b"
                                                           expect_refuse "${HDS_CASES[1]}" "$b" "chr12.phased.dose.vcf.gz has no FORMAT/HDS header line"
  b=$(fresh hds_number1); v="$b/genotypes/chr1.phased.dose.vcf.gz"
  bcftools view -h "$v" | sed 's/^##FORMAT=<ID=HDS,Number=2,/##FORMAT=<ID=HDS,Number=1,/' > "$W/hds_number1.hdr"
  bcftools reheader -h "$W/hds_number1.hdr" -o "$v.tmp" "$v" && mv "$v.tmp" "$v" && bcftools index -f -c "$v"; remanifest "$b"
                                                           expect_refuse "${HDS_CASES[2]}" "$b" "chr1.phased.dose.vcf.gz declares FORMAT/HDS with Number=1, not Number=2"
  b=$(fresh hds_vs_ds); vcf_filter "$b" 22 s003_first '0.500:0.250,0.750'; remanifest "$b"
                                                           expect_refuse "${HDS_CASES[3]}" "$b" "chr22.phased.dose.vcf.gz: FORMAT/HDS disagrees with FORMAT/DS (|HDS1+HDS2-DS| must be <= 0.01) at chr22:10000 sample S003 (HDS 0.25,0.75 sums to 1, DS 0.5)"
  b=$(fresh hds_missing); vcf_filter "$b" 1 s003_first '0.500:.'; remanifest "$b"
                                                           expect_refuse "${HDS_CASES[4]}" "$b" "at chr1:10000 sample S003 (DS 0.5, HDS .: not two haplotype values against one DS)"
  b=$(fresh hds_rounding); vcf_filter "$b" 1 s003_first '0.500:0.250,0.240'; remanifest "$b"
                                                           expect_accept "${HDS_CASES[5]}" "$b"
else
  for c in "${HDS_CASES[@]}"; do echo "  skip $c: needs bcftools"; skipn=$((skipn + 1)); done
fi
# Local ancestry by caller (9 Dec 2026): the manifest's '# lai_method' (rfmix2, the default; flare; absent = flare)
expect_accept_with() { # name, bundle, text the ACCEPTED line must carry, args...
  local name=$1 b=$2 want=$3; shift 3
  if out=$("$CHECK" "$b" "${TOOLS[@]}" "$@" 2>&1) && [[ "$out" == *"$want"* ]]; then ok "$name: accepted, saying '$want'"; else bad "$name: $out"; fi; }
fresh_rf() { STUB_LAI_METHOD=rfmix2 "$MK" "$W/$1" "${@:2}" >/dev/null; echo "$W/$1"; }
b=$(fresh lai_absent);                                     expect_accept_with "no '# lai_method' line (made before 9 Dec 2026): FLARE files" "$b" "local ancestry: flare (no '# lai_method' line"
b=$(STUB_LAI_METHOD=flare "$MK" "$W/lai_flare" >/dev/null; echo "$W/lai_flare")
                                                           expect_accept_with "'# lai_method flare' with the FLARE files" "$b" "local ancestry: flare,"
b=$(fresh_rf rf_intact);                                   expect_accept_with "'# lai_method rfmix2' with RFMix v2's layout" "$b" "local ancestry: rfmix2, K=3 (AFR=0 AMR=1 EUR=2)"
b=$(fresh_rf rf_ladder --chromosomes 21,22);               expect_accept "rfmix2 ladder bundle on chr21-22" "$b" --chromosomes 21,22
b=$(fresh lai_bogus); sed -i '/^# build/a # lai_method\trfmix' "$b/manifest.tsv"
                                                           expect_refuse "'# lai_method rfmix' (not a method)" "$b" "'# lai_method' is 'rfmix', not rfmix2 or flare"
b=$(fresh lai_says_rf); sed -i '/^# build/a # lai_method\trfmix2' "$b/manifest.tsv"
                                                           expect_refuse "'# lai_method rfmix2' on a bundle with FLARE files only" "$b" "local_ancestry/rfmix2_sample_map.txt is missing or empty"
# the manifest key: '# local_ancestry' (the harmonization branch's interim key) is read when '# lai_method' is absent;
# no key at all on a bundle with local_ancestry/rfmix2/ is refused saying which line to add
b=$(fresh_rf lai_oldkey); sed -i 's/^# lai_method\trfmix2$/# local_ancestry\trfmix2/' "$b/manifest.tsv"
                                                           expect_accept_with "'# local_ancestry rfmix2' (no '# lai_method') with RFMix v2's layout" "$b" "local ancestry: rfmix2, K=3 (AFR=0 AMR=1 EUR=2) (read from '# local_ancestry rfmix2'"
b=$(fresh_rf lai_oldkey_both); sed -i 's/^# lai_method\trfmix2$/# local_ancestry\trfmix2,flare/' "$b/manifest.tsv"
                                                           expect_accept_with "'# local_ancestry rfmix2,flare' reads as rfmix2 (the default)" "$b" "local ancestry: rfmix2, K=3"
b=$(fresh_rf lai_nokey_rf); sed -i '/^# lai_method\t/d' "$b/manifest.tsv"
                                                           expect_refuse "no '# lai_method' line on a bundle with local_ancestry/rfmix2/" "$b" "no '# lai_method' line, so this bundle is read as a FLARE bundle (made before 9 Dec 2026), but local_ancestry/rfmix2/ exists"
b=$(fresh_rf lai_two); sed -i 's/^# lai_method\trfmix2$/# lai_method\trfmix2,flare/' "$b/manifest.tsv"
                                                           expect_refuse "'# lai_method rfmix2,flare' (two callers)" "$b" "names the ONE caller whose local ancestry the bundle carries; re-make the manifest upstream with make_handoff_manifest.sh --lai-method rfmix2"
b=$(fresh_rf lai_disagree); sed -i '/^# lai_method\t/a # local_ancestry\tflare' "$b/manifest.tsv"
                                                           expect_refuse "'# lai_method rfmix2' with '# local_ancestry flare'" "$b" "'# lai_method rfmix2' disagrees with '# local_ancestry flare'"
# the code line: a tab (or several spaces) after 'codes:' is RFMix's line all the same, as the extraction reads it
b=$(fresh_rf rf_codes_tab); for f in "$b"/local_ancestry/rfmix2/chr*.msp.tsv; do sed -i '1s/codes: /codes:\t/' "$f"; done; remanifest "$b"
                                                           expect_accept_with "msp code line with a tab after 'codes:'" "$b" "local ancestry: rfmix2, K=3 (AFR=0 AMR=1 EUR=2)"
b=$(fresh_rf rf_codes_mixed); sed -i '1s/codes: /codes:   /' "$b/local_ancestry/rfmix2/chr4.msp.tsv"; remanifest "$b"
                                                           expect_accept "msp code line spaced differently on one chromosome, same codes" "$b"
b=$(fresh_rf rf_no_chr5); rm "$b/local_ancestry/rfmix2/chr5.msp.tsv"; remanifest "$b"
                                                           expect_refuse "rfmix2 bundle without chr5.msp.tsv" "$b" "local_ancestry/rfmix2/chr5.msp.tsv is missing or empty"
b=$(fresh_rf rf_codes_differ); sed -i '1s/.*/#Subpopulation order\/codes: EUR=0\tAMR=1\tAFR=2/' "$b/local_ancestry/rfmix2/chr9.msp.tsv"; remanifest "$b"
                                                           expect_refuse "chr9's msp numbers the ancestries differently" "$b" "chr9.msp.tsv: line 1 numbers the ancestries differently from chr1"
b=$(fresh_rf rf_labels); for f in "$b"/local_ancestry/rfmix2/chr*.msp.tsv; do sed -i '1s/AMR=1/NAT=1/' "$f"; done; remanifest "$b"
                                                           expect_refuse "msp labels are not ancestry_labels.txt" "$b" "line 1 labels (AFR,NAT,EUR) are not those of ancestry_labels.txt (AFR,AMR,EUR)"
b=$(fresh_rf rf_codes_gap); for f in "$b"/local_ancestry/rfmix2/chr*.msp.tsv; do sed -i '1s/EUR=2/EUR=3/' "$f"; done; remanifest "$b"
                                                           expect_refuse "msp codes not 0..K-1" "$b" "line 1 codes are not 0..K-1"
b=$(fresh_rf rf_order); sed -i '2s/S001\.0\tS001\.1\tS002\.0\tS002\.1/S002.0\tS002.1\tS001.0\tS001.1/' "$b/local_ancestry/rfmix2/chr3.msp.tsv"; remanifest "$b"
                                                           expect_refuse "msp haplotype columns in another sample order" "$b" "chr3.msp.tsv: the haplotype columns are not <IID>.0 <IID>.1 of the .fam IIDs in .fam order"
b=$(fresh_rf rf_contig); sed -i '3s/^chr7\t/7\t/' "$b/local_ancestry/rfmix2/chr7.msp.tsv"; remanifest "$b"
                                                           expect_refuse "msp window on contig '7' instead of chr7" "$b" "chr7.msp.tsv: window on contig '7', not chr7"
b=$(fresh_rf rf_nowin); sed -i '3,$d' "$b/local_ancestry/rfmix2/chr2.msp.tsv"; remanifest "$b"
                                                           expect_refuse "msp with no windows" "$b" "chr2.msp.tsv has no windows"
b=$(fresh_rf rf_gz); sed -i '1s/^/x/' "$b/local_ancestry/rfmix2/chr1.msp.tsv"; remanifest "$b"
                                                           expect_refuse "msp line 1 not RFMix v2's code line, quoted" "$b" "chr1.msp.tsv: line 1 is not RFMix v2's '#Subpopulation order/codes: LABEL=0<TAB>...' line (line 1 is: 'x#Subpopulation order/codes:"
b=$(fresh_rf rf_map); printf 'REF006\tNAT\n' >> "$b/local_ancestry/rfmix2_sample_map.txt"; remanifest "$b"
                                                           expect_refuse "sample map label not in ancestry_labels.txt" "$b" "not the sorted set of labels in rfmix2_sample_map.txt"
b=$(fresh_rf rf_map_shape); printf 'REF006 NAT\n' >> "$b/local_ancestry/rfmix2_sample_map.txt"; remanifest "$b"
                                                           expect_refuse "sample map line not sample<TAB>label" "$b" "rfmix2_sample_map.txt line 6 is not sample<TAB>label"

# All of Us bundles may go without FORMAT/HDS (9 Dec 2026): reported, never refused. Needs real dosage VCFs (bcftools).
AOU_CASES=("All of Us bundle without FORMAT/HDS" "All of Us rfmix2 bundle without FORMAT/HDS" "TOPMed bundle without FORMAT/HDS" "All of Us bundle whose HDS is there but wrong" "All of Us bundle without HDS on one chromosome" "All of Us bundle whose HDS is declared Number=1")
if command -v bcftools >/dev/null; then
  b=$(STUB_SERVER=anvil STUB_NO_HDS=1 "$MK" "$W/aou_nohds" >/dev/null; echo "$W/aou_nohds")
                                                           expect_accept_with "${AOU_CASES[0]}" "$b" "FORMAT/HDS: absent (All of Us returns GT, DS and GP; HDS is optional for imputation_server anvil"
  b=$(STUB_SERVER=anvil STUB_NO_HDS=1 STUB_LAI_METHOD=rfmix2 "$MK" "$W/aou_nohds_rf" >/dev/null; echo "$W/aou_nohds_rf")
                                                           expect_accept_with "${AOU_CASES[1]}" "$b" "FORMAT/HDS: absent (All of Us"
  b=$(STUB_NO_HDS=1 "$MK" "$W/topmed_nohds" >/dev/null; echo "$W/topmed_nohds")
                                                           expect_refuse "${AOU_CASES[2]}" "$b" "only an All of Us bundle (imputation_server anvil) may go without"
  b=$(STUB_SERVER=anvil "$MK" "$W/aou_badhds" >/dev/null; echo "$W/aou_badhds"); vcf_filter "$b" 22 s003_first '0.500:0.250,0.750'; remanifest "$b"
                                                           expect_accept_with "${AOU_CASES[3]}: reported, not refused" "$b" "FORMAT/HDS: NOT USABLE on 1 chromosome(s): chr22 disagrees with DS at 1 sample value(s)"
  b=$(STUB_SERVER=anvil "$MK" "$W/aou_mixed" >/dev/null; echo "$W/aou_mixed"); vcf_filter "$b" 12 bcftools annotate -x FORMAT/HDS -; remanifest "$b"
                                                           expect_accept_with "${AOU_CASES[4]}" "$b" "FORMAT/HDS: absent on 1 of 22 chromosome(s) (chr12), checked where present"
  b=$(STUB_SERVER=anvil "$MK" "$W/aou_hds_num1" >/dev/null; echo "$W/aou_hds_num1"); v="$b/genotypes/chr3.phased.dose.vcf.gz"
  bcftools view -h "$v" | sed 's/^##FORMAT=<ID=HDS,Number=2,/##FORMAT=<ID=HDS,Number=1,/' > "$W/aou_hds_num1.hdr"
  bcftools reheader -h "$W/aou_hds_num1.hdr" -o "$v.tmp" "$v" && mv "$v.tmp" "$v" && bcftools index -f -c "$v"; remanifest "$b"
                                                           expect_accept_with "${AOU_CASES[5]}: reported, not refused" "$b" "FORMAT/HDS: NOT USABLE on 1 chromosome(s): chr3 declares Number=1, not 2"
else
  for c in "${AOU_CASES[@]}"; do echo "  skip $c: needs bcftools"; skipn=$((skipn + 1)); done
fi
echo "passed $pass, failed $failn$( [[ $skipn -gt 0 ]] && echo ", skipped $skipn (need bcftools)")"; [[ $failn -eq 0 ]]
