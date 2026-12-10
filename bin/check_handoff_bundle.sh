#!/usr/bin/env bash
# Refuse a handoff bundle that is incomplete, mis-shaped, or mis-keyed. Exits non-zero naming the FIRST
# failure, so the message is always one thing to fix. Run downstream before anything else.
# usage: check_handoff_bundle.sh <bundle_dir> [--no-sha] [--chromosomes 1-22|21,22] [--allow-missing-tools]
#   One bundle, complete: second-pass imputation, QC, ancestry, strata, structure, local ancestry, phenotypes.
#   --no-sha              skip the slow checksum pass
#   --chromosomes LIST    which chromosomes the bundle must carry (default 1-22); a module-ladder
#                         bundle built on two chromosomes is checked with --chromosomes 21,22
#   --allow-missing-tools accept a bundle even when bcftools / Rscript are absent: their checks are then
#                         SKIPPED and named in the ACCEPTED line. Without it a missing tool is a refusal,
#                         because "did not run" must never read as "passed".
#   --settings FILE       the GWAS settings whose traits, landmark and checks the phenotypes must meet
#                         (default: SETTINGS_FILE, else config/gwas_settings.txt; bin/gwas_settings.sh).
#                         Environment variables of the same names beat the file, as in a launch.
#   --qc-dir DIR          also file the sample-ID verdict (handoff_sample_ids, PASS or FAIL) and its
#                         sample-accounting row there, as bin/qc_assert.R does (default: $GWAS_QC_DIR when
#                         set; otherwise nothing is filed). The bundle itself is never written.
#   Per-haplotype dosages (FORMAT/HDS): from TOPMed or Michigan every chromosome's header declares FORMAT/HDS with
#   Number=2, and on a sample of records (first and last chromosome) |HDS1 + HDS2 - DS| <= 0.01. From All of Us
#   (imputation_server anvil) HDS is OPTIONAL (decided 9 Dec 2026): the service returns GT, DS and GP, not AP1/AP2,
#   so a bundle without HDS is accepted with a line saying so in the ACCEPTED message; HDS that is there is checked
#   as above, and for anvil a failed check is reported in the ACCEPTED line, never refused (report it, never fail on
#   it). Nothing downstream reads HDS: the Tractor files come from the phased GT and the local ancestry.
#   Local ancestry (9 Dec 2026): the manifest's '# lai_method' says which caller made it. rfmix2 (RFMix v2, the
#   default): local_ancestry/rfmix2/chr{N}.msp.tsv (line 1 '#Subpopulation order/codes: LABEL=0<TAB>...', the same
#   on every chromosome, its labels = ancestry_labels.txt; haplotype columns <IID>.0 <IID>.1 in .fam order; contig
#   chr{N}), local_ancestry/rfmix2_sample_map.txt (sample<TAB>label, the map given to rfmix; its sorted labels =
#   ancestry_labels.txt), local_ancestry/ancestry_labels.txt. flare, or no '# lai_method' line (a bundle made
#   before 9 Dec 2026): the FLARE files as before.
#   One sample key (M-06): VCF header sample IDs == .fam IID (same order) == phenotypes IID/sample_id; a
#   mismatch is refused as "sample ID mismatch: <file> vs fam", naming PLINK's FID_IID export when that is
#   the cause.
#   The QC tables of 1-2 Dec 2026 (sections 7, 7b, 7c and 8, ported on 2 Dec 2026 from the harmonization pipeline's
#   copy of this checker, genotyping_pipeline/helper_scripts/check_handoff_bundle.sh at its commit b1eb603, file blob
#   92f4d4c; each section names the commit it came from, so the two copies can be compared): qc/flags_samples.tsv,
#   qc/flags_variants.tsv (every sample or variant that failed a QC check; action remove = taken out upstream, flag =
#   kept) and qc/qc_summary.tsv (one row per QC check); qc/sex_check.tsv when the summary's sex_check row is flag;
#   qc/platform_frequency.tsv when its platform_frequency row is flag or remove; reports/ when the manifest says
#   '# reports yes'. What differs from the harmonization copy: here the three QC tables are checked WHEN PRESENT, and a
#   bundle made before 1 Dec 2026, without any of them, is accepted as before (the harmonization copy requires them);
#   such a bundle may then carry no qc/sex_check.tsv or qc/platform_frequency.tsv either (the summary row that would
#   say whether they belong there is missing), and '# reports yes' needs the QC tables. The sections' code is the
#   harmonization copy's otherwise.
set -euo pipefail
B="${1:?bundle dir}"; shift; NOSHA=""
CHROM_SPEC="1-22"; ALLOW_MISSING=0; QC_DIR="${GWAS_QC_DIR:-}"
while [[ $# -gt 0 ]]; do case "$1" in
  --no-sha) NOSHA="--no-sha"; shift;;
  --qc-dir) [[ $# -ge 2 ]] || { echo "--qc-dir needs a directory" >&2; exit 1; }; QC_DIR="$2"; shift 2;;
  --chromosomes) [[ $# -ge 2 ]] || { echo "--chromosomes needs a value (e.g. 1-22 or 21,22)" >&2; exit 1; }; CHROM_SPEC="$2"; shift 2;;
  --allow-missing-tools) ALLOW_MISSING=1; shift;;
  --settings) [[ $# -ge 2 ]] || { echo "--settings needs a file" >&2; exit 1; }; SETTINGS_FILE="$2"; export SETTINGS_FILE; shift 2;;
  *) echo "unknown arg $1" >&2; exit 1;; esac; done
CHROMS=(); for part in ${CHROM_SPEC//,/ }; do
  if [[ "$part" =~ ^([0-9]+)-([0-9]+)$ ]]; then CHROMS+=($(seq "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}"))
  elif [[ "$part" =~ ^[0-9]+$ ]]; then CHROMS+=("$part")
  else echo "bad --chromosomes value: $CHROM_SPEC" >&2; exit 1; fi; done
[[ ${#CHROMS[@]} -gt 0 ]] || { echo "empty --chromosomes" >&2; exit 1; }
for n in "${CHROMS[@]}"; do [[ "$n" -ge 1 && "$n" -le 22 ]] || { echo "--chromosomes: $n is outside 1-22 (the contract carries autosomes only)" >&2; exit 1; }; done
[[ -z "$QC_DIR" ]] || { mkdir -p "$QC_DIR" && QC_DIR="$(cd "$QC_DIR" && pwd)"; }   # absolute before the cd below
# qc_row ID VERDICT N MESSAGE / acct_row STEP N_IN N_OUT REASON: one file per row under QC_DIR (bin/qc_assert.R's layout)
qc_row()   { [[ -n "$QC_DIR" ]] || return 0; mkdir -p "$QC_DIR/assertions.d"
             printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "${4//$'\t'/ }" > "$QC_DIR/assertions.d/$1.handoff.$$.tsv"; }
acct_row() { [[ -n "$QC_DIR" ]] || return 0; mkdir -p "$QC_DIR/accounting.d"
             printf '%s\tcohort\tNA\tNA\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$(($2 - $3))" "$4" > "$QC_DIR/accounting.d/$1.handoff.$$.tsv"; }
fail() { echo "HANDOFF REFUSED: $*" >&2; exit 2; }
# id_fail FILE N_MATCHING MESSAGE: a sample-ID refusal, filed as a FAIL with its accounting row first
id_fail() { qc_row handoff_sample_ids FAIL "$NS" "sample ID mismatch: $1 vs fam: $3"
            acct_row handoff_sample_ids "$NS" "$2" "fam IIDs matched in $1"; fail "sample ID mismatch: $1 vs fam: $3"; }
[[ -d "$B" ]] || fail "$B is not a directory"
# The settings (read before the cd: a relative settings path is taken from where the checker runs)
if [[ -n "${SETTINGS_FILE:-}" && "${SETTINGS_FILE}" != none && "${SETTINGS_FILE}" != /* ]]; then SETTINGS_FILE="${PWD}/${SETTINGS_FILE}"; export SETTINGS_FILE; fi
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/run_record.sh"    # RR_SWITCHES, rr_default, gs_* (bin/gwas_settings.sh)
gs_load || fail "the settings file is wrong (REFUSED lines above)"
SET_SRC="settings: ${GS_FILE:-none read, built-in defaults}"
B="$(cd "$B" && pwd)"                       # absolute, so a relative bundle path works after the cd below
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT  # scratch lives outside the bundle; a refused or read-only bundle stays clean
cd "$B"
: > "$T/required"
need() { echo "$1" >> "$T/required"; [[ -s "$1" ]] || fail "$1 is missing or empty"; }
SKIPPED=()
hdr() { awk -F'\t' -v k="# $1" '$1==k {print $2; exit}' manifest.tsv; }

# 1. the manifest and its header fields (the manifest is not listed in itself)
[[ -s manifest.tsv ]] || fail "manifest.tsv is missing or empty"
for f in run_id upstream_git_sha imputation_server duplicates_removed imputation_quality_method build; do
  [[ -n "$(hdr "$f")" ]] || fail "manifest.tsv lacks header field '# $f'"; done
SERVER=$(hdr imputation_server); DUPS=$(hdr duplicates_removed); QMETHOD=$(hdr imputation_quality_method)
# The calibrated imputation-quality score is the field the manifest's method declares (upstream
# lib/ImputationQuality.groovy, 20 Nov 2026): magicalrsq -> INFO/MRSQ (plain MagicalRsq, the upstream default),
# magicalrsqx -> INFO/MRSQX. The other method's field must be absent; server_rsq writes no score and is refused.
case "$QMETHOD" in
  magicalrsq)  SCORE=MRSQ;  OTHER=MRSQX; SCORE_LABEL="the plain MagicalRsq score" ;;
  magicalrsqx) SCORE=MRSQX; OTHER=MRSQ;  SCORE_LABEL="the MagicalRsq-X score" ;;
  server_rsq)  fail "imputation_quality_method 'server_rsq': the dosage VCFs carry no calibrated score (INFO/MRSQ or INFO/MRSQX), which the contract requires; the bundle must be made with imputation_quality_method = magicalrsq (or magicalrsqx)" ;;
  *)           fail "imputation_quality_method '$QMETHOD' is not magicalrsq|magicalrsqx" ;;
esac
# the run record, when it records the setting, must agree with the manifest
if [[ -s run_record/params.tsv ]]; then
  RQ=$(awk -F'\t' '$1 == "imputation_quality_method" { print tolower($2); exit }' run_record/params.tsv)
  [[ -z "$RQ" || "$RQ" == "$QMETHOD" ]] || fail "manifest.tsv says imputation_quality_method=$QMETHOD but run_record/params.tsv records $RQ"
fi
[[ "$SERVER" =~ ^(topmed|michigan|anvil)$ ]] || fail "imputation_server '$SERVER' is not topmed|michigan|anvil"
# which caller made the local ancestry (9 Dec 2026): '# lai_method' rfmix2 (the default) or flare. Read exactly as
# bin/slurm_utils.sh bundle_lai_method reads it: no '# lai_method' but '# local_ancestry' (the harmonization branch's
# interim key: rfmix2, flare or rfmix2,flare) -> rfmix2 when named (the default), else flare; neither line -> flare (a
# bundle made before 9 Dec 2026), refused when local_ancestry/rfmix2/ exists (an RFMix v2 bundle without the line).
LAI_DECL=$(hdr lai_method); LAI_OLD=$(hdr local_ancestry)
if [[ -n "$LAI_DECL" ]]; then
  [[ "$LAI_DECL" =~ ^(rfmix2|flare)$ ]] || fail "manifest.tsv '# lai_method' is '$LAI_DECL', not rfmix2 or flare. It names the ONE caller whose local ancestry the bundle carries; re-make the manifest upstream with make_handoff_manifest.sh --lai-method rfmix2 (the default) or --lai-method flare"
  [[ -z "$LAI_OLD" || ",$LAI_OLD," == *",$LAI_DECL,"* ]] || fail "manifest.tsv '# lai_method $LAI_DECL' disagrees with '# local_ancestry $LAI_OLD'; re-make the manifest upstream so that the two agree (or drop the '# local_ancestry' line)"
  LAI_METHOD="$LAI_DECL"
elif [[ -n "$LAI_OLD" ]]; then
  case "$LAI_OLD" in
    rfmix2|rfmix2,flare|flare,rfmix2) LAI_METHOD=rfmix2 ;;
    flare) LAI_METHOD=flare ;;
    *) fail "manifest.tsv has no '# lai_method' line, and '# local_ancestry' is '$LAI_OLD', not rfmix2, flare or rfmix2,flare; add the header line '# lai_method<TAB>rfmix2' (or flare) to the manifest" ;;
  esac
else
  LAI_METHOD=flare
  [[ ! -d local_ancestry/rfmix2 ]] || fail "manifest.tsv has no '# lai_method' line, so this bundle is read as a FLARE bundle (made before 9 Dec 2026), but local_ancestry/rfmix2/ exists: re-make the manifest upstream with make_handoff_manifest.sh --lai-method rfmix2, which writes the header line '# lai_method<TAB>rfmix2'"
fi
[[ "$DUPS" =~ ^(yes|no)$ ]] || fail "duplicates_removed '$DUPS' is not yes|no"
grep -q $'^path\tsha256\tbytes\trole$' manifest.tsv || fail "manifest.tsv column header must be: path sha256 bytes role"

# 2. every listed file exists, is non-empty, has the listed size; checksum unless --no-sha
grep -v '^#' manifest.tsv | tail -n +2 | while IFS=$'\t' read -r p sha bytes role; do
  [[ -s "$p" ]] || fail "listed in manifest but missing or empty: $p"
  [[ "$(stat -c %s "$p")" == "$bytes" ]] || fail "size mismatch: $p (manifest says $bytes bytes, found $(stat -c %s "$p"))"
  [[ "$NOSHA" == "--no-sha" ]] || [[ "$(sha256sum "$p" | cut -d' ' -f1)" == "$sha" ]] || fail "checksum mismatch: $p"
done

# 3. the fixed file set, and every required path must be LISTED in the manifest
for set in maf01 nomaf; do for ext in bed bim fam; do need "genotypes/cohort.hardcall.${set}.${ext}"; done; done
for f in ancestry/ancestry_calls.tsv ancestry/grafanc_raw.txt ancestry/strata.tsv ancestry/strata_rule.txt \
         structure/cohort.pcair.pcs.tsv structure/cohort.pcrelate.grm.rds structure/cohort.pcrelate.kinship.rds \
         phenotypes/phenotypes.tsv phenotypes/covariates.txt \
         qc/removed_duplicates.tsv qc/sample_accounting.tsv qc/qc_assertions.tsv run_record/params.tsv run_record/trace.tsv; do need "$f"; done
for n in "${CHROMS[@]}"; do need "genotypes/chr${n}.phased.dose.vcf.gz"; need "genotypes/chr${n}.phased.dose.vcf.gz.csi"; done
if [[ "$LAI_METHOD" == rfmix2 ]]; then
  need local_ancestry/rfmix2_sample_map.txt; need local_ancestry/ancestry_labels.txt
  for n in "${CHROMS[@]}"; do need "local_ancestry/rfmix2/chr${n}.msp.tsv"; done
else
  need local_ancestry/flare_panels.txt; need local_ancestry/ancestry_labels.txt; need local_ancestry/flare_index_map.tsv
  for n in "${CHROMS[@]}"; do need "local_ancestry/flare/chr${n}.anc.vcf.gz"; need "local_ancestry/flare/chr${n}.anc.vcf.gz.csi"; done
fi
# The QC tables of 1 Dec 2026 (harmonization ec81eec) come together: all three, required, listed and checked in section
# 7; or none of them (a bundle made before 1 Dec 2026, accepted as before: the harmonization copy requires them)
QC_TABLES=(qc/flags_samples.tsv qc/flags_variants.tsv qc/qc_summary.tsv); HAS_QC_TABLES=0; n_qt=0
for f in "${QC_TABLES[@]}"; do [[ -e "$f" ]] && n_qt=$((n_qt + 1)); done
if [[ $n_qt -eq ${#QC_TABLES[@]} ]]; then
  HAS_QC_TABLES=1; for f in "${QC_TABLES[@]}"; do need "$f"; done
elif [[ $n_qt -gt 0 ]]; then
  for f in "${QC_TABLES[@]}"; do [[ -e "$f" ]] || fail "$f is missing, but the bundle carries the other QC tables of 1 Dec 2026 (qc/flags_samples.tsv, qc/flags_variants.tsv and qc/qc_summary.tsv come together)"; done
else
  for f in qc/sex_check.tsv qc/platform_frequency.tsv; do
    [[ ! -e "$f" ]] || fail "$f is in the bundle without qc/qc_summary.tsv, whose row says whether it belongs there (a bundle made on or after 1 Dec 2026 carries qc/flags_samples.tsv, qc/flags_variants.tsv and qc/qc_summary.tsv)"
  done
fi
while read -r p; do
  awk -F'\t' -v p="$p" '!/^#/ && $1==p {f=1} END{exit !f}' manifest.tsv || fail "required file is not listed in manifest.tsv: $p"
done < "$T/required"
awk -F'\t' '!/^#/ && $1 ~ /^genotypes\/cohort\.hardcall\.maf01\./ && $4 != "hardcall_maf01" {bad=1}
            !/^#/ && $1 ~ /^genotypes\/cohort\.hardcall\.nomaf\./ && $4 != "hardcall_nomaf" {bad=1} END{exit bad+0}' manifest.tsv \
  || fail "manifest role of a hard-call file is not hardcall_maf01 / hardcall_nomaf (see the contract's manifest row)"

# 4. both PLINK trios are internally consistent: bed bytes == 3 + ceil(n_samples/4) * n_variants; the two .fam
#    files are byte-identical (one sample set, one order); maf01 (the GWAS input: MAF >= 1 % and MAC >= 10 in at least one GrafAnc group since 30 Nov 2026; cohort-wide MAF >= 1 % before) is a subset
#    of nomaf's sites
for set in maf01 nomaf; do
  ns=$(wc -l < genotypes/cohort.hardcall.$set.fam); nv=$(wc -l < genotypes/cohort.hardcall.$set.bim)
  exp=$(( 3 + ((ns + 3) / 4) * nv )); got=$(stat -c %s genotypes/cohort.hardcall.$set.bed)
  [[ "$got" -eq "$exp" ]] || fail "cohort.hardcall.$set.bed is $got bytes; $ns samples x $nv variants implies $exp"
done
cmp -s genotypes/cohort.hardcall.nomaf.fam genotypes/cohort.hardcall.maf01.fam \
  || fail "nomaf and maf01 .fam files differ (the contract requires one byte-identical .fam)"
awk '{print $2}' genotypes/cohort.hardcall.maf01.bim | LC_ALL=C sort > "$T/bim_maf01"
awk '{print $2}' genotypes/cohort.hardcall.nomaf.bim | LC_ALL=C sort > "$T/bim_nomaf"
LC_ALL=C comm -23 "$T/bim_maf01" "$T/bim_nomaf" > "$T/extra"
NEXTRA=$(wc -l < "$T/extra")
[[ "$NEXTRA" -eq 0 ]] || fail "maf01 carries $NEXTRA site(s) absent from nomaf (first: $(head -1 "$T/extra")): maf01 must be a subset of the unfiltered set"
NS=$(wc -l < genotypes/cohort.hardcall.maf01.fam); NV=$(wc -l < genotypes/cohort.hardcall.maf01.bim); NV_ALL=$(wc -l < genotypes/cohort.hardcall.nomaf.bim)

# 5. one key: .fam IID (maf01 and nomaf share it) == phenotypes sample_id == IID == ancestry_calls sample_id == VCF samples
awk '{print $2}' genotypes/cohort.hardcall.maf01.fam > "$T/fam_order"
LC_ALL=C sort "$T/fam_order" > "$T/fam_iid"
# The phenotype columns follow from the settings (17 Nov 2026; docs/HANDOFF_CONTRACT.md): every trait's
# column (binary 0/1/NA, quantitative numeric/NA) or a survival trait's time and event columns; the
# landmark column (EOI_COL) under TIME_ORIGIN=eoi; the study-group column when EOI_PROTOCOL_DAY names
# groups, or when a survival trait has a study term (COX_STUDY_TERM, 1 Dec 2026); FACTOR_COVARIATES' columns; REQUIRED_COLUMNS. The first one missing is refused, with what
# needs it, so a bundle made before a setting changed says what to re-export.
H=$(head -1 phenotypes/phenotypes.tsv)
col() { awk -F'\t' -v n="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==n) {print i; exit}}' phenotypes/phenotypes.tsv; }
tcol() { local v="TIME_COL_$1";  printf '%s' "${!v:-$(gs_value "$v" || printf '%s' "$1_time")}"; }
ecol() { local v="EVENT_COL_$1"; printf '%s' "${!v:-$(gs_value "$v" || printf '%s' "$1_event")}"; }
TRAITS_S="$(gs_effective TRAITS_LIST)"; SURV_S="$(gs_effective SURVIVAL_TRAITS)"; QUANT_S="$(gs_effective QUANTITATIVE_TRAITS)"
TORIG="$(gs_effective TIME_ORIGIN)"; EOI="$(gs_effective EOI_COL)"; GRP="$(gs_effective STUDY_GROUP_COL)"
PDAYS="$(gs_effective EOI_PROTOCOL_DAY)"; LEVELS="$(gs_effective COLUMN_LEVELS)"; FACT="$(gs_effective FACTOR_COVARIATES)"; REQ="$(gs_effective REQUIRED_COLUMNS)"
[[ -n "$TRAITS_S" ]] || fail "no traits ($SET_SRC): declare trait.<name> lines in the settings file, or set TRAITS_LIST"
NEED=(); declare -A WHY=()
add_need() { [[ -n "${WHY[$1]+x}" ]] || { NEED+=("$1"); WHY[$1]="$2"; }; }
for c in FID IID sample_id; do add_need "$c" "the contract's sample key"; done
SURV_T=()
for t in ${TRAITS_S//,/ }; do
  if [[ ",$SURV_S," == *",$t,"* ]]; then SURV_T+=("$t"); add_need "$(tcol "$t")" "survival trait $t"; add_need "$(ecol "$t")" "survival trait $t"
  else add_need "$t" "trait $t"; fi
done
[[ ${#SURV_T[@]} -gt 0 && "$TORIG" == eoi ]] && add_need "$EOI" "TIME_ORIGIN=eoi, the landmark (EOI_COL)"
[[ ${#SURV_T[@]} -gt 0 && "$(gs_effective COX_STUDY_TERM)" != none ]] && add_need "$GRP" "COX_STUDY_TERM, the survival traits' study term (STUDY_GROUP_COL)"
[[ -n "$PDAYS" ]] && add_need "$GRP" "EOI_PROTOCOL_DAY (STUDY_GROUP_COL)"
for c in ${FACT//,/ }; do add_need "${c%%:*}" "FACTOR_COVARIATES"; done
for c in ${REQ//,/ }; do add_need "$c" "REQUIRED_COLUMNS"; done
for c in "${NEED[@]}"; do
  grep -qP "(^|\t)${c}(\t|$)" <<<"$H" || fail "phenotypes.tsv lacks column '$c' (needed by ${WHY[$c]}; $SET_SRC; a bundle made before these settings must be re-exported with it)"; done
IC=$(col IID); SC=$(col sample_id)
awk -F'\t' -v i="$IC" -v s="$SC" 'NR>1 && $i != $s {print $i; exit 1}' phenotypes/phenotypes.tsv > "$T/badrow" \
  || id_fail phenotypes.tsv "$NS" "a row where IID != sample_id (IID $(cat "$T/badrow")); the contract keys everything on one id"
for c in ${REQ//,/ }; do
  awk -F'\t' -v p="$(col "$c")" 'NR>1 && ($p == "" || $p ~ /^[[:space:]]+$/) {exit 1}' phenotypes/phenotypes.tsv \
    || fail "phenotypes.tsv has a blank $c (REQUIRED_COLUMNS: use NA where unknown; a short code, never free text)"
done
# column:value/value/... (COLUMN_LEVELS): only these values, or NA
for spec in ${LEVELS//,/ }; do
  c="${spec%%:*}"; vals="${spec#*:}"; ci=$(col "$c")
  [[ -n "$ci" ]] || fail "COLUMN_LEVELS names $c, which is not a column of phenotypes.tsv ($SET_SRC)"
  v=$(awk -F'\t' -v c="$ci" -v ok="/${vals}/" 'NR>1 && $c != "NA" && index(ok, "/" $c "/") == 0 {print $c; exit}' phenotypes/phenotypes.tsv)
  [[ -z "$v" ]] || fail "phenotypes.tsv $c has the value '$v', not one of ${vals//\//, } or NA (COLUMN_LEVELS, $SET_SRC; code an unknown as NA)"
done
for t in ${TRAITS_S//,/ }; do
  [[ ",$SURV_S," == *",$t,"* ]] && continue
  ci=$(col "$t")
  if [[ ",$QUANT_S," == *",$t,"* ]]; then
    awk -F'\t' -v c="$ci" 'NR>1 && $c !~ /^(NA|-?[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?)$/ {exit 1}' phenotypes/phenotypes.tsv || fail "phenotypes.tsv $t has a non-numeric value (quantitative trait)"
  else
    awk -F'\t' -v c="$ci" 'NR>1 && $c !~ /^(0|1|NA)$/ {exit 1}' phenotypes/phenotypes.tsv || fail "phenotypes.tsv $t has a value other than 0, 1 or NA (binary trait)"
  fi
done
EC=""
if [[ ${#SURV_T[@]} -gt 0 && "$TORIG" == eoi ]]; then
  EC=$(col "$EOI")
  awk -F'\t' -v c="$EC" 'NR>1 && $c ~ /^-/ {exit 1}' phenotypes/phenotypes.tsv \
    || fail "phenotypes.tsv $EOI has a negative value (days from diagnosis to the landmark)"
  awk -F'\t' -v c="$EC" 'NR>1 && $c !~ /^(NA|[0-9]+(\.[0-9]+)?)$/ {exit 1}' phenotypes/phenotypes.tsv \
    || fail "phenotypes.tsv $EOI has a non-numeric value"
fi
# EOI_PROTOCOL_DAY (group:day): every row of a listed study group carries that day; other groups keep
# each sample's own day (>= 0 or NA, checked above)
if [[ -n "$PDAYS" ]]; then
  [[ -n "$EC" ]] || EC=$(col "$EOI")
  [[ -n "$EC" ]] || fail "phenotypes.tsv lacks column '$EOI' (needed by EOI_PROTOCOL_DAY; $SET_SRC)"
  GCI=$(col "$GRP")
  for spec in ${PDAYS//,/ }; do
    g="${spec%%:*}"; d="${spec#*:}"
    r=$(awk -F'\t' -v gc="$GCI" -v ec="$EC" -v sc="$SC" -v g="$g" -v d="$d" 'NR>1 && $gc == g && ($ec == "NA" || $ec + 0 != d + 0) {k++; if (!ex) ex = $sc " has " $ec} END {if (k) print k "|" ex}' phenotypes/phenotypes.tsv)
    [[ -z "$r" ]] || fail "phenotypes.tsv $EOI: ${r%%|*} row(s) of $GRP $g are not at the protocol day $d (EOI_PROTOCOL_DAY, $SET_SRC); e.g. ${r#*|}"
  done
fi
# FACTOR_COVARIATES (column:reference): the reference level occurs
for spec in ${FACT//,/ }; do
  c="${spec%%:*}"; ref="${spec#*:}"
  [[ "$ref" == "@largest" ]] && continue          # chosen from the data at run time: nothing to check here
  awk -F'\t' -v c="$(col "$c")" -v r="$ref" 'NR>1 && $c == r {f = 1} END {exit !f}' phenotypes/phenotypes.tsv \
    || fail "phenotypes.tsv $c: the reference level '$ref' (FACTOR_COVARIATES, $SET_SRC) never occurs"
done
LANDMARK=""
for t in ${SURV_T[@]+"${SURV_T[@]}"}; do
  tc=$(col "$(tcol "$t")"); ec=$(col "$(ecol "$t")")
  awk -F'\t' -v e="$ec" 'NR>1 && $e !~ /^(0|1|NA)$/ {exit 1}' phenotypes/phenotypes.tsv || fail "phenotypes.tsv $(ecol "$t") has a value other than 0, 1 or NA"
  awk -F'\t' -v t="$tc" 'NR>1 && $t ~ /^-/ {exit 1}' phenotypes/phenotypes.tsv \
    || fail "phenotypes.tsv $(tcol "$t") has a negative value (times are days from diagnosis; the GWAS moves the origin to the landmark itself)"
  awk -F'\t' -v t="$tc" 'NR>1 && $t !~ /^(NA|[0-9]+(\.[0-9]+)?)$/ {exit 1}' phenotypes/phenotypes.tsv || fail "phenotypes.tsv $(tcol "$t") has a non-numeric value"
  # the landmark (TIME_ORIGIN=eoi) leaves out a sample whose time is at or before it
  [[ -n "$EC" ]] && LANDMARK+="${LANDMARK:+, }$t $(awk -F'\t' -v t="$tc" -v e="$ec" -v d="$EC" 'NR>1 && $t != "NA" && $e != "NA" && $d != "NA" && $t+0 <= $d+0 {k++} END {print k+0}' phenotypes/phenotypes.tsv)"
done
NO_EOI=""; [[ -n "$EC" ]] && NO_EOI=$(awk -F'\t' -v d="$EC" 'NR>1 && $d == "NA" {k++} END {print k+0}' phenotypes/phenotypes.tsv)
for bad in mrn dob comments cyto_text oth_features death_cause relapse_site_oth; do
  grep -qiP "(^|\t)${bad}(\t|$)" <<<"$H" && fail "phenotypes.tsv carries forbidden column '$bad'"; done
awk -F'\t' -v c="$SC" 'NR>1{print $c}' phenotypes/phenotypes.tsv | LC_ALL=C sort > "$T/ph_id"
cmp -s "$T/fam_iid" "$T/ph_id" || id_fail phenotypes.tsv "$(LC_ALL=C comm -12 "$T/fam_iid" "$T/ph_id" | wc -l)" \
  "the sample_id set differs from the .fam IID set (first difference: $(LC_ALL=C comm -3 "$T/fam_iid" "$T/ph_id" | head -1 | tr -d '\t'))"
ANC_HDR=$'sample_id\tAncGroupID\tMajorGroup\tGD1\tGD2\tGD3\tEA1\tEA2\tEA3\tEA4\tAF1\tAF2\tAF3\tEU1\tEU2\tEU3\tSA1\tSA2\tIC1\tIC2\tIC3\tPe\tPf\tPa'
[[ "$(head -1 ancestry/ancestry_calls.tsv)" == "$ANC_HDR" ]] || fail "ancestry_calls.tsv header is not the 24-column GrafAnc-normalised header (sample_id AncGroupID MajorGroup GD1-3 EA1-4 AF1-3 EU1-3 SA1-2 IC1-3 Pe Pf Pa)"
awk -F'\t' 'NR>1{print $1}' ancestry/ancestry_calls.tsv | LC_ALL=C sort > "$T/anc_id"
[[ "$(sort -u "$T/anc_id" | wc -l)" -eq "$(wc -l < "$T/anc_id")" ]] || fail "ancestry_calls.tsv has a duplicated sample_id (GrafAnc appends later rounds; the normaliser must not)"
cmp -s "$T/fam_iid" "$T/anc_id" || fail "ancestry_calls.tsv sample set differs from .fam IID set"
# the 46 AncGroupID codes GrafAnc 1.0.0 can emit, and the hundreds digit -> MajorGroup rule
GRAF_CODES=" 100 101 102 103 104 105 106 107 108 200 201 202 203 300 301 302 303 304 305 306 307 308 400 401 402 403 404 405 500 501 502 503 504 505 506 507 508 509 510 511 600 601 602 603 700 800 "
MSG=$(awk -F'\t' -v codes="$GRAF_CODES" 'BEGIN{split("AFR MEN EUR SAS EAS AMR OCN MIX",G," ")}
  NR>1 { if (index(codes, " " $2 " ")==0) {print "AncGroupID " $2 " is not a GrafAnc code (sample " $1 ")"; exit}
         if ($3 != G[int($2/100)]) {print "MajorGroup " $3 " does not match AncGroupID " $2 " (sample " $1 ")"; exit} }' ancestry/ancestry_calls.tsv)
[[ -z "$MSG" ]] || fail "ancestry_calls.tsv: $MSG"
head -1 ancestry/grafanc_raw.txt | grep -qP '^Sample\t' || fail "grafanc_raw.txt does not start with GrafAnc's header (first column Sample)"
if command -v bcftools >/dev/null; then
  # Every chromosome's header (a header read is cheap): FORMAT/DS, the method's score INFO/$SCORE (and not the
  # other method's INFO/$OTHER), and the per-haplotype dosages
  # FORMAT/HDS declared Number=2. The header is read once into a file, so a grep that stops early cannot
  # SIGPIPE bcftools into a false miss under pipefail.
  # All of Us (imputation_server anvil): HDS is optional (owner, 9 Dec 2026: report it, never fail on it), so an
  # HDS that is absent, mis-declared or disagrees with DS is a NOTE in the ACCEPTED line there (BAD_HDS), not a refusal
  NO_HDS=(); BAD_HDS=(); SKIP_HDS=()
  for n in "${CHROMS[@]}"; do
    v="genotypes/chr${n}.phased.dose.vcf.gz"
    bcftools view -h "$v" > "$T/vcf_hdr" 2>/dev/null || fail "chr${n}.phased.dose.vcf.gz is not a readable VCF (bcftools view -h failed)"
    grep -q '^##FORMAT=<ID=DS[,>]' "$T/vcf_hdr" || fail "chr${n}.phased.dose.vcf.gz has no FORMAT/DS"
    grep -q "^##INFO=<ID=${SCORE}[,>]" "$T/vcf_hdr" || fail "chr${n}.phased.dose.vcf.gz has no INFO/${SCORE} (${SCORE_LABEL}, the field the manifest's imputation_quality_method=${QMETHOD} declares)"
    if grep -q "^##INFO=<ID=${OTHER}[,>]" "$T/vcf_hdr"; then
      fail "chr${n}.phased.dose.vcf.gz declares INFO/${OTHER}, the score of another method; the manifest's imputation_quality_method=${QMETHOD} declares INFO/${SCORE}"
    fi
    if ! grep -q '^##FORMAT=<ID=HDS[,>]' "$T/vcf_hdr"; then
      [[ "$SERVER" == anvil ]] || fail "chr${n}.phased.dose.vcf.gz has no FORMAT/HDS header line: the contract requires per-haplotype dosages from TOPMed and Michigan (minimac4 writes them); only an All of Us bundle (imputation_server anvil) may go without"
      NO_HDS+=("chr${n}"); continue
    fi
    if ! grep -qE '^##FORMAT=<ID=HDS,([^"]*,)?Number=2[,>]' "$T/vcf_hdr"; then
      hds_num=$(sed -nE 's/^##FORMAT=<ID=HDS,([^"]*,)?Number=([^,>]*).*/\2/p' "$T/vcf_hdr")
      [[ "$SERVER" == anvil ]] || fail "chr${n}.phased.dose.vcf.gz declares FORMAT/HDS with Number=${hds_num}, not Number=2 (two haplotype ALT dosages per sample)"
      BAD_HDS+=("chr${n} declares Number=${hds_num}, not 2"); SKIP_HDS+=("chr${n}"); continue
    fi
  done
  # First and last chromosome: the sample set and order, and HDS against DS on the first $HDS_RECORDS records
  # (enough to catch a wrong sample set, a wrong order or a broken conversion; the full check is a run-time job).
  # |HDS1 + HDS2 - DS| <= 0.01 per sample value (servers round each number to 2-3 decimals; 1e-6 of slack absorbs
  # binary floating point). DS and HDS both missing is accepted; one without the other, or HDS not two values, is not.
  HDS_RECORDS=200
  HDS_AWK='BEGIN { FS = "\t"; tol = 0.01 + 1e-6 }
    { n++
      for (i = 2; i + 2 <= NF; i += 3) {
        smp = $i; d = $(i + 1); h = $(i + 2)
        if (d == "." && h == ".") { miss++; continue }
        k = split(h, a, ",")
        if (d == "." || d == "" || k != 2 || a[1] == "." || a[2] == "." || a[1] == "" || a[2] == "") {
          bad++; if (first == "") first = $1 " sample " smp " (DS " d ", HDS " h ": not two haplotype values against one DS)"; continue }
        diff = a[1] + a[2] - d; if (diff < 0) diff = -diff
        vals++; if (diff > maxd) maxd = diff
        if (diff > tol) { bad++; if (first == "") first = $1 " sample " smp " (HDS " h " sums to " (a[1] + a[2]) ", DS " d ")" }
      }
      if (n >= max) exit }
    END { printf "%d %d %d %d %.4f %s\n", n, vals, miss, bad, maxd, (first == "" ? "-" : first) }'
  for n in "${CHROMS[0]}" "${CHROMS[-1]}"; do
    v="genotypes/chr${n}.phased.dose.vcf.gz"
    bcftools query -l "$v" > "$T/vcf_ids"
    if ! cmp -s "$T/vcf_ids" "$T/fam_order"; then
      # PLINK writes FID_IID as the VCF sample name unless told otherwise; say so when that is the cause
      awk '{print $1 "_" $2}' genotypes/cohort.hardcall.maf01.fam > "$T/fid_iid"
      n_match=$(LC_ALL=C comm -12 <(LC_ALL=C sort "$T/vcf_ids") "$T/fam_iid" | wc -l)
      if cmp -s "$T/vcf_ids" "$T/fid_iid"; then
        id_fail "chr${n}.phased.dose.vcf.gz" "$n_match" "the VCF names its samples FID_IID (e.g. $(head -1 "$T/vcf_ids"), .fam IID $(head -1 "$T/fam_order")), PLINK's default VCF naming; the contract keys on the .fam IID (export with plink2 --export vcf id-paste=iid, or bcftools reheader)"
      elif cmp -s <(LC_ALL=C sort "$T/vcf_ids") "$T/fam_iid"; then
        id_fail "chr${n}.phased.dose.vcf.gz" "$n_match" "same samples, different order (first difference at line $(cmp "$T/vcf_ids" "$T/fam_order" 2>/dev/null | awk '{print $NF}'))"
      else
        id_fail "chr${n}.phased.dose.vcf.gz" "$n_match" "$n_match of $NS .fam IIDs are VCF samples (e.g. VCF $(head -1 "$T/vcf_ids"), .fam $(head -1 "$T/fam_order"))"
      fi
    fi
    # an All of Us chromosome without HDS (accepted above, reported in the ACCEPTED line) has no HDS to compare
    [[ " ${NO_HDS[*]} ${SKIP_HDS[*]} " == *" chr${n} "* ]] && continue
    # the reader stops after $HDS_RECORDS records; '|| true' absorbs the writer's SIGPIPE, and a reader that saw no record fails
    read -r h_rec h_vals h_miss h_bad h_max h_first <<<"$( { bcftools query -f '%CHROM:%POS[\t%SAMPLE\t%DS\t%HDS]\n' "$v" 2>/dev/null || true; } | awk -v max="$HDS_RECORDS" "$HDS_AWK")"
    [[ "$h_rec" -gt 0 ]] || fail "chr${n}.phased.dose.vcf.gz: no record could be read for the FORMAT/HDS-against-FORMAT/DS check"
    if [[ "$h_bad" -ne 0 ]]; then
      [[ "$SERVER" == anvil ]] || fail "chr${n}.phased.dose.vcf.gz: FORMAT/HDS disagrees with FORMAT/DS (|HDS1+HDS2-DS| must be <= 0.01) at $h_first; $h_bad bad of the sample values in the first $h_rec records"
      BAD_HDS+=("chr${n} disagrees with DS at $h_bad sample value(s) of the first $h_rec records (first: $h_first)")
    fi
  done
  if [[ ${#BAD_HDS[@]} -gt 0 ]]; then
    HDS_NOTE="; FORMAT/HDS: NOT USABLE on ${#BAD_HDS[@]} chromosome(s): $(IFS=';'; echo "${BAD_HDS[*]}")"
    [[ ${#NO_HDS[@]} -eq 0 ]] || HDS_NOTE+="; absent on ${#NO_HDS[@]} chromosome(s) ($(IFS=,; echo "${NO_HDS[*]}"))"
    HDS_NOTE+=" (optional for imputation_server anvil, so accepted; nothing downstream reads HDS: the Tractor files are made from phased GT)"
  elif [[ ${#NO_HDS[@]} -eq 0 ]]; then
    HDS_NOTE="; FORMAT/HDS: present, Number=2, agrees with DS"
  elif [[ ${#NO_HDS[@]} -eq ${#CHROMS[@]} ]]; then
    HDS_NOTE="; FORMAT/HDS: absent (All of Us returns GT, DS and GP; HDS is optional for imputation_server anvil, and the Tractor files are made from phased GT)"
  else
    HDS_NOTE="; FORMAT/HDS: absent on ${#NO_HDS[@]} of ${#CHROMS[@]} chromosome(s) ($(IFS=,; echo "${NO_HDS[*]}")), checked where present (optional for imputation_server anvil)"
  fi
  qc_row handoff_sample_ids PASS "$NS" "VCF samples (chr${CHROMS[0]}, chr${CHROMS[-1]}) == .fam IID in order == phenotypes.tsv IID == sample_id"
  acct_row handoff_sample_ids "$NS" "$NS" "fam IIDs that are VCF samples and phenotype rows"
else
  [[ "$ALLOW_MISSING" -eq 1 ]] || fail "bcftools is not on PATH, so the VCF sample-order, FORMAT/DS, FORMAT/HDS and INFO/${SCORE} checks cannot run (pass --allow-missing-tools to accept the bundle with those checks SKIPPED)"
  SKIPPED+=("VCF sample order / FORMAT/DS / FORMAT/HDS / INFO/${SCORE} (no bcftools)")
  qc_row handoff_sample_ids INFO "$NS" "phenotypes.tsv IID == sample_id == .fam IID; the VCF samples were NOT checked (no bcftools)"
fi

# 5b. strata and structure: every sample has a stratum; cohort PCs and one PC file per stratum; GRM dimnames
head -1 ancestry/strata.tsv | grep -qP '^sample_id\tstratum(\t|$)' || fail "strata.tsv header must start sample_id<TAB>stratum"
awk -F'\t' 'NR>1{print $1}' ancestry/strata.tsv | LC_ALL=C sort > "$T/st_id"
cmp -s "$T/fam_iid" "$T/st_id" || fail "strata.tsv sample set differs from .fam IID set"
head -1 structure/cohort.pcair.pcs.tsv | grep -qP '^sample_id\tPC1(\t|$)' || fail "cohort.pcair.pcs.tsv header must start sample_id<TAB>PC1"
awk -F'\t' 'NR>1{print $1}' structure/cohort.pcair.pcs.tsv | LC_ALL=C sort > "$T/pc_id"
cmp -s "$T/fam_iid" "$T/pc_id" || fail "cohort.pcair.pcs.tsv sample set differs from .fam IID set"
awk -F'\t' 'NR>1{print $2}' ancestry/strata.tsv | LC_ALL=C sort -u > "$T/strata"
while read -r S; do
  [[ -s "structure/strata/${S}.pcair.pcs.tsv" ]] || fail "no per-stratum PCs for stratum '$S' (structure/strata/${S}.pcair.pcs.tsv)"
  awk -F'\t' -v s="$S" 'NR>1 && $2==s {print $1}' ancestry/strata.tsv | LC_ALL=C sort > "$T/st_members"
  awk -F'\t' 'NR>1{print $1}' "structure/strata/${S}.pcair.pcs.tsv" | LC_ALL=C sort | cmp -s - "$T/st_members" \
    || fail "structure/strata/${S}.pcair.pcs.tsv samples differ from stratum '$S' members in strata.tsv"
done < "$T/strata"
if command -v Rscript >/dev/null; then
  FAMIDS="$T/fam_iid" Rscript --vanilla -e 'ids<-readLines(Sys.getenv("FAMIDS")); for(f in c("structure/cohort.pcrelate.grm.rds","structure/cohort.pcrelate.kinship.rds")){m<-readRDS(f); if(is.null(rownames(m))||!identical(sort(rownames(m)),sort(ids))) {cat(f,"\n"); quit(status=3)}}' \
    || fail "a structure .rds has no dimnames or its dimnames differ from the .fam IID set"
else
  [[ "$ALLOW_MISSING" -eq 1 ]] || fail "Rscript is not on PATH, so the GRM/kinship dimnames check cannot run (pass --allow-missing-tools to accept the bundle with it SKIPPED)"
  SKIPPED+=("GRM/kinship dimnames (no Rscript)")
fi

# 6. covariates named exist (whole-field match); labels alphabetical; index map explicit; QC files shaped as the contract says
while read -r cv || [[ -n "$cv" ]]; do
  [[ -z "$cv" ]] && continue
  awk -F'\t' -v c="$cv" 'NR==1{for(i=1;i<=NF;i++) if($i==c) f=1} END{exit !f}' phenotypes/phenotypes.tsv || fail "covariate '$cv' not in phenotypes.tsv"
done < phenotypes/covariates.txt
LC_ALL=C sort -c local_ancestry/ancestry_labels.txt 2>/dev/null || fail "ancestry_labels.txt is not in alphabetical order"
if [[ "$LAI_METHOD" == rfmix2 ]]; then
  # the sample map given to rfmix: sample<TAB>label, two fields per line; its labels = ancestry_labels.txt
  awk -F'\t' 'NF != 2 || $1 == "" || $2 == "" {print NR; exit 1}' local_ancestry/rfmix2_sample_map.txt > "$T/sm_bad" \
    || fail "rfmix2_sample_map.txt line $(cat "$T/sm_bad") is not sample<TAB>label"
  cut -f2 local_ancestry/rfmix2_sample_map.txt | LC_ALL=C sort -u > "$T/panel_labels"
  cmp -s "$T/panel_labels" local_ancestry/ancestry_labels.txt || fail "ancestry_labels.txt is not the sorted set of labels in rfmix2_sample_map.txt"
  # each chromosome's msp: RFMix v2's code line, the same everywhere, naming exactly those labels; haplotype columns
  # <IID>.0 <IID>.1 in .fam order (Tractor pairs them with the VCF's samples by position); windows on chr{N}
  awk '{print $1 ".0"; print $1 ".1"}' "$T/fam_order" | paste -sd'\t' - > "$T/msp_haps"
  # line 1 is read as bin/la_rfmix2_msp.py and bin/slurm_utils.sh read it: 'codes:' then any spaces or tabs, then
  # LABEL=code entries split on spaces or tabs; chromosomes are compared by those entries, not by spelling
  CODES_RE='^#Subpopulation order/codes:[[:blank:]]*'; FIRST_M=""
  for n in "${CHROMS[@]}"; do
    m="local_ancestry/rfmix2/chr${n}.msp.tsv"
    l1=$(head -1 "$m"); l2=$(sed -n 2p "$m")
    [[ "$l1" =~ $CODES_RE ]] || fail "$m: line 1 is not RFMix v2's '#Subpopulation order/codes: LABEL=0<TAB>...' line (line 1 is: '${l1:0:160}'); the msp must be RFMix v2's own output, its first line unchanged"
    tr ' \t' '\n\n' <<< "${l1#"${BASH_REMATCH[0]}"}" | awk 'NF' > "$T/codes_n"
    if [[ -z "$FIRST_M" ]]; then
      FIRST_M="$m"; mv "$T/codes_n" "$T/codes"
      awk -F= 'NF != 2 || $2 !~ /^[0-9]+$/ {exit 1}' "$T/codes" || fail "$m: line 1 entries are not LABEL=code"
      cut -d= -f2 "$T/codes" | sort -n | awk '$1 != NR - 1 {exit 1}' || fail "$m: line 1 codes are not 0..K-1"
      cut -d= -f1 "$T/codes" | LC_ALL=C sort -u | cmp -s - local_ancestry/ancestry_labels.txt \
        || fail "$m: line 1 labels ($(cut -d= -f1 "$T/codes" | paste -sd, -)) are not those of ancestry_labels.txt ($(paste -sd, local_ancestry/ancestry_labels.txt))"
    elif ! cmp -s "$T/codes_n" "$T/codes"; then
      fail "$m: line 1 numbers the ancestries differently from chr${CHROMS[0]} ($(paste -sd' ' "$T/codes_n") vs $(paste -sd' ' "$T/codes")); one rfmix run per chromosome with one sample map gives one numbering"
    fi
    [[ "$(cut -f1-6 <<< "$l2")" == $'#chm\tspos\tepos\tsgpos\tegpos\tn snps' ]] || fail "$m: line 2 is not RFMix v2's '#chm spos epos sgpos egpos n snps <IID>.0 <IID>.1 ...' header"
    cut -f7- <<< "$l2" | cmp -s - "$T/msp_haps" || fail "$m: the haplotype columns are not <IID>.0 <IID>.1 of the .fam IIDs in .fam order (first: $(cut -f7 <<< "$l2"), .fam: $(head -1 "$T/fam_order").0); Tractor pairs msp columns with the VCF's samples by position"
    rc=0; awk -F'\t' -v c="chr${n}" '!/^#/ && $1 != c {print $1; bad = 1; exit 1} !/^#/ {r++} END {if (bad) exit 1; if (!r) exit 2}' "$m" > "$T/msp_bad" || rc=$?
    [[ $rc -ne 2 ]] || fail "$m has no windows (no rows after its two header lines)"
    [[ $rc -eq 0 ]] || fail "$m: window on contig '$(cat "$T/msp_bad")', not chr${n} (the dosage VCFs' contig; Tractor matches the two as strings)"
  done
  LAI_NOTE="; local ancestry: rfmix2, K=$(wc -l < "$T/codes") ($(paste -sd' ' "$T/codes"))"
  [[ -n "$LAI_DECL" ]] || LAI_NOTE+=" (read from '# local_ancestry $LAI_OLD': no '# lai_method' line)"
else
awk '{print $2}' local_ancestry/flare_panels.txt | LC_ALL=C sort -u > "$T/panel_labels"
cmp -s "$T/panel_labels" local_ancestry/ancestry_labels.txt || fail "ancestry_labels.txt is not the sorted set of labels in flare_panels.txt"
head -1 local_ancestry/flare_index_map.tsv | grep -qP '^anc_index\tlabel(\t|$)' || fail "flare_index_map.tsv header must be anc_index<TAB>label"
awk '{print $2}' local_ancestry/flare_panels.txt | awk '!seen[$0]++' > "$T/first_seen"
awk -F'\t' 'NR>1{print $2}' local_ancestry/flare_index_map.tsv | cmp -s - "$T/first_seen" \
  || fail "flare_index_map.tsv labels are not in the panel file's order of first appearance (that is how FLARE numbers anc0..ancK-1)"
awk -F'\t' 'NR>1 && $1 != NR-2 {exit 1}' local_ancestry/flare_index_map.tsv || fail "flare_index_map.tsv anc_index must be 0,1,2,... in row order"
LAI_NOTE="; local ancestry: flare"
if [[ -z "$LAI_DECL" && -n "$LAI_OLD" ]]; then LAI_NOTE+=" (read from '# local_ancestry $LAI_OLD': no '# lai_method' line)"
elif [[ -z "$LAI_DECL" ]]; then LAI_NOTE+=" (no '# lai_method' line: a bundle made before 9 Dec 2026)"; fi
fi
head -1 qc/removed_duplicates.tsv | grep -qP '^kept_iid\tremoved_iid\tkinship\treason(\t|$)' || fail "removed_duplicates.tsv header must be kept_iid removed_iid kinship reason (header-only when nothing was removed)"
NR_DUP=$(($(wc -l < qc/removed_duplicates.tsv) - 1))
[[ "$DUPS" == "yes" || "$NR_DUP" -eq 0 ]] || fail "duplicates_removed=no but removed_duplicates.tsv lists $NR_DUP removals"
head -1 qc/sample_accounting.tsv | grep -qP '^step\tn_in\tn_out\tn_removed\treason(\t|$)' || fail "sample_accounting.tsv header must be step n_in n_out n_removed reason"
head -1 qc/qc_assertions.tsv | grep -qP '^id\tverdict\tn\tmessage(\t|$)' || fail "qc_assertions.tsv header must be id verdict n message"
FAILS=$(awk -F'\t' 'NR>1 && $2=="FAIL" {print $1}' qc/qc_assertions.tsv | paste -sd, -)
[[ -z "$FAILS" ]] || fail "qc_assertions.tsv carries FAIL verdict(s): $FAILS — an upstream check failed; the bundle is not analysis-ready"
awk -F'\t' 'NR>1 && $2 !~ /^(PASS|FAIL|INFO)$/ {exit 1}' qc/qc_assertions.tsv || fail "qc_assertions.tsv has a verdict other than PASS, FAIL or INFO"
[[ "$(awk -F'\t' 'NR>1 && $2=="PASS"' qc/qc_assertions.tsv | wc -l)" -ge 1 ]] || fail "qc_assertions.tsv has no PASS verdict — 'did not run' is not 'passed'"

# Sections 7, 7b and 7c run on a bundle that carries the QC tables (section 3). Their code is the harmonization copy's,
# line for line, so it is not indented under the if below: diff it against that file's sections 7-7c.
SEX_NOTE=""; PF_NOTE=""
if [[ $HAS_QC_TABLES -eq 1 ]]; then
# 7. the QC flag tables and the QC summary (1 Dec 2026): every sample or variant that failed a QC check, in one
#    layout; action remove = taken out upstream (so not in the bundle), flag = kept. One summary row per check, whose
#    counts are the flag tables' rows. The check names are lib/QcActions.groovy's FLAG_CHECKS.
#    [harmonization ec81eec, 1 Dec 2026; the check lists as of d06658c (sex_check from 92f0011, platform_frequency
#    from d06658c)]
[[ "$(head -1 qc/flags_samples.tsv)" == $'sample_id\tcheck\tmetric\tvalue\tthreshold\taction\tdetail' ]] \
  || fail "flags_samples.tsv header must be sample_id check metric value threshold action detail"
[[ "$(head -1 qc/flags_variants.tsv)" == $'variant_id\tcheck\tmetric\tvalue\tthreshold\taction\tdetail' ]] \
  || fail "flags_variants.tsv header must be variant_id check metric value threshold action detail"
[[ "$(head -1 qc/qc_summary.tsv)" == $'module\tstep\tcheck\tapplies_to\tthreshold\taction\tn_tested\tn_flagged\tn_removed\tfile' ]] \
  || fail "qc_summary.tsv header must be module step check applies_to threshold action n_tested n_flagged n_removed file"
SAMPLE_CHECKS="sample_call_rate duplicates heterozygosity heterozygosity_review sex_check"
VARIANT_CHECKS="variant_call_rate hwe platform_frequency differential_missingness"
MSG=$(awk -F'\t' -v ok=" $SAMPLE_CHECKS " 'NR>1 && (NF!=7 || index(ok, " " $2 " ")==0 || ($6!="remove" && $6!="flag")) {print "line " NR " (" $2 ", " $6 ")"; exit}' qc/flags_samples.tsv)
[[ -z "$MSG" ]] || fail "flags_samples.tsv $MSG: a row is 7 fields, a check among $SAMPLE_CHECKS and action remove or flag"
MSG=$(awk -F'\t' -v ok=" $VARIANT_CHECKS " 'NR>1 && (NF!=7 || index(ok, " " $2 " ")==0 || ($6!="remove" && $6!="flag")) {print "line " NR " (" $2 ", " $6 ")"; exit}' qc/flags_variants.tsv)
[[ -z "$MSG" ]] || fail "flags_variants.tsv $MSG: a row is 7 fields, a check among $VARIANT_CHECKS and action remove or flag"
MSG=$(awk -F'\t' 'NR==FNR {f[$1]=1; next} FNR>1 && $6=="remove" && ($1 in f) {print $1 " (" $2 ")"; exit}' "$T/fam_iid" qc/flags_samples.tsv)
[[ -z "$MSG" ]] || fail "flags_samples.tsv lists $MSG as removed upstream, but it is in the .fam"
MSG=$(awk -F'\t' 'NR==FNR {f[$1]=1; next} FNR>1 && $6=="remove" && ($1 in f) {print $1 " (" $2 ")"; exit}' "$T/bim_nomaf" qc/flags_variants.tsv)
[[ -z "$MSG" ]] || fail "flags_variants.tsv lists $MSG as removed upstream, but it is in the nomaf .bim"
MSG=$(awk -F'\t' 'NR>1 && (NF!=10 || $7!~/^[0-9]+$/ || $8!~/^[0-9]+$/ || $9!~/^[0-9]+$/) {print $3; exit}' qc/qc_summary.tsv)
[[ -z "$MSG" ]] || fail "qc_summary.tsv row of '$MSG' is not 10 tab-separated fields with whole-number counts"
for c in $SAMPLE_CHECKS $VARIANT_CHECKS; do
  case " $SAMPLE_CHECKS " in *" $c "*) ft=qc/flags_samples.tsv;; *) ft=qc/flags_variants.tsv;; esac
  NROW=$(awk -F'\t' -v c="$c" 'NR>1 && $3==c' qc/qc_summary.tsv | wc -l)
  [[ "$NROW" -eq 1 ]] || fail "qc_summary.tsv has $NROW row(s) for check $c; exactly one is needed (action off when it did not run)"
  read -r S_ACT S_FLAG S_REM <<<"$(awk -F'\t' -v c="$c" 'NR>1 && $3==c {print $6, $8, $9}' qc/qc_summary.tsv)"
  N_F=$(awk -F'\t' -v c="$c" 'NR>1 && $2==c' "$ft" | wc -l)
  N_R=$(awk -F'\t' -v c="$c" 'NR>1 && $2==c && $6=="remove"' "$ft" | wc -l)
  [[ "$N_F" -eq "$S_FLAG" && "$N_R" -eq "$S_REM" ]] || fail "qc_summary.tsv says check $c ($S_ACT) flagged $S_FLAG and removed $S_REM, but $ft lists $N_F, $N_R with action remove"
done
# 7b. the sex check (1 Dec 2026; upstream Module 1, on each chip's genotyped chromosome X, check_sex = true): with the
#     summary's sex_check row at flag, qc/sex_check.tsv is required -- one row per .fam IID in .fam order, a known
#     status -- its PROBLEM samples are the sex_check rows of flags_samples.tsv and the summary's tested count is its OK
#     and PROBLEM rows; with the row off (check_sex = false: not run) the file must be absent.
#     [harmonization 92f0011, 1 Dec 2026]
SEX_ACT=$(awk -F'\t' 'NR>1 && $3=="sex_check" {print $6; exit}' qc/qc_summary.tsv)
SEX_HDR=$'sample_id\tplatform\treported_sex\treported_sex_source\tgenotype_sex\tF\tx_snps\ty_calls\tstatus'
if [[ "$SEX_ACT" == flag ]]; then
  [[ -s qc/sex_check.tsv ]] || fail "qc_summary.tsv says the sex check ran (sex_check flag) but qc/sex_check.tsv is missing or empty"
  awk -F'\t' '!/^#/ && $1=="qc/sex_check.tsv" {f=1} END{exit !f}' manifest.tsv || fail "required file is not listed in manifest.tsv: qc/sex_check.tsv"
  [[ "$(head -1 qc/sex_check.tsv)" == "$SEX_HDR" ]] \
    || fail "sex_check.tsv header must be sample_id platform reported_sex reported_sex_source genotype_sex F x_snps y_calls status"
  awk -F'\t' 'NR>1 {print $1}' qc/sex_check.tsv | cmp -s - "$T/fam_order" || fail "sex_check.tsv rows are not the .fam IIDs in .fam order (one row per sample of the bundle)"
  MSG=$(awk -F'\t' 'NR>1 && (NF!=9 || $9 !~ /^(OK|PROBLEM|NO_REPORTED_SEX|TOO_FEW_X_SNPS)$/) {print $1 " (" $9 ")"; exit}' qc/sex_check.tsv)
  [[ -z "$MSG" ]] || fail "sex_check.tsv row of $MSG: 9 tab-separated fields and a status OK, PROBLEM, NO_REPORTED_SEX or TOO_FEW_X_SNPS"
  awk -F'\t' 'NR>1 && $9=="PROBLEM" {print $1}' qc/sex_check.tsv | LC_ALL=C sort > "$T/sex_problem"
  awk -F'\t' 'NR>1 && $2=="sex_check" {print $1}' qc/flags_samples.tsv | LC_ALL=C sort > "$T/sex_flagged"
  cmp -s "$T/sex_problem" "$T/sex_flagged" || fail "the sex_check rows of flags_samples.tsv are not the PROBLEM samples of sex_check.tsv"
  S_TESTED=$(awk -F'\t' 'NR>1 && $3=="sex_check" {print $7; exit}' qc/qc_summary.tsv)
  N_CMP=$(awk -F'\t' 'NR>1 && ($9=="OK" || $9=="PROBLEM")' qc/sex_check.tsv | wc -l)
  [[ "$S_TESTED" -eq "$N_CMP" ]] || fail "qc_summary.tsv says the sex check tested $S_TESTED, but sex_check.tsv has $N_CMP OK or PROBLEM rows"
  SEX_NOTE="sex check: $(wc -l < "$T/sex_problem") PROBLEM of $N_CMP compared"
elif [[ "$SEX_ACT" == off ]]; then
  [[ ! -e qc/sex_check.tsv ]] || fail "qc_summary.tsv says the sex check is off, but qc/sex_check.tsv is in the bundle"
  SEX_NOTE="sex check off"
else
  fail "qc_summary.tsv sex_check action '$SEX_ACT' is not flag or off"
fi
# 7c. the platform (chip) frequency check (2 Dec 2026; upstream Module 6 CHECK_PLATFORM_FREQUENCY, flag by default): with
#     the summary's platform_frequency row at flag or remove, qc/platform_frequency.tsv is required -- one row per
#     comparison group and chip, a known status; a tested row's failed count never exceeds the summary's flagged
#     variants, nothing is tested when no row is, and a flagged variant needs a tested row that failed it. With the row
#     off (platform_freq_action = off: not run) the file must be absent.
#     [harmonization d06658c, 2 Dec 2026]
PF_ACT=$(awk -F'\t' 'NR>1 && $3=="platform_frequency" {print $6; exit}' qc/qc_summary.tsv)
PF_HDR=$'group_level\tgroup\tn_group\tplatform\tn_platform\tn_rest\trest_platforms\tstatus\tn_pcs\tn_variants_tested\tn_variants_failed\tmin_p'
if [[ "$PF_ACT" == flag || "$PF_ACT" == remove ]]; then
  [[ -s qc/platform_frequency.tsv ]] || fail "qc_summary.tsv says the platform frequency check ran (platform_frequency $PF_ACT) but qc/platform_frequency.tsv is missing or empty"
  awk -F'\t' '!/^#/ && $1=="qc/platform_frequency.tsv" {f=1} END{exit !f}' manifest.tsv || fail "required file is not listed in manifest.tsv: qc/platform_frequency.tsv"
  [[ "$(head -1 qc/platform_frequency.tsv)" == "$PF_HDR" ]] \
    || fail "platform_frequency.tsv header must be group_level group n_group platform n_platform n_rest rest_platforms status n_pcs n_variants_tested n_variants_failed min_p"
  MSG=$(awk -F'\t' 'NR>1 && (NF!=12 || $8 !~ /^(tested|not tested \(too few samples\)|not tested \(one chip in the group\)|not tested \(one chip in the cohort\)|same test as .* vs rest \(two chips in the group\))$/ || ($8=="tested" && ($10 !~ /^[0-9]+$/ || $11 !~ /^[0-9]+$/))) {print $1 " " $2 " " $4 " (" $8 ")"; exit}' qc/platform_frequency.tsv)
  [[ -z "$MSG" ]] || fail "platform_frequency.tsv row of $MSG: 12 tab-separated fields, a known status, whole-number counts on a tested row"
  read -r PF_TESTED PF_FLAG <<<"$(awk -F'\t' 'NR>1 && $3=="platform_frequency" {print $7, $8; exit}' qc/qc_summary.tsv)"
  read -r PF_NROWS PF_MAXF <<<"$(awk -F'\t' 'NR>1 && $8=="tested" {n++; if ($11+0 > m) m = $11+0} END {print n+0, m+0}' qc/platform_frequency.tsv)"
  (( PF_NROWS > 0 || PF_TESTED == 0 )) || fail "qc_summary.tsv says the platform frequency check tested $PF_TESTED variant(s), but platform_frequency.tsv has no tested comparison"
  (( PF_MAXF <= PF_FLAG && (PF_FLAG == 0 || PF_MAXF > 0) )) || fail "platform_frequency.tsv's failed counts (largest $PF_MAXF) do not fit the $PF_FLAG variant(s) qc_summary.tsv says were flagged"
  PF_NOTE=", platform frequency: $PF_FLAG flagged of $PF_TESTED tested in $PF_NROWS comparison(s) ($PF_ACT)"
elif [[ "$PF_ACT" == off ]]; then
  [[ ! -e qc/platform_frequency.tsv ]] || fail "qc_summary.tsv says the platform frequency check is off, but qc/platform_frequency.tsv is in the bundle"
  PF_NOTE=", platform frequency off"
else
  fail "qc_summary.tsv platform_frequency action '$PF_ACT' is not flag, remove or off"
fi
fi   # HAS_QC_TABLES

# 8. reports/ (2 Dec 2026; upstream Module 9, helper_scripts/accounting_report.py): the run's accounting and copies of
#    the reports other steps write, declared by the manifest's '# reports' field. yes: the folder is required and
#    checked -- accounting.tsv (its header; every count a whole number, NA or 'not run'; a step that did not run says
#    'not run' in every count, never 0; for every remove or flag row in - removed = out; every detail file in the
#    bundle, and every variant list under reports/variants/ a readable gzip whose rows are its row's removed + flagged),
#    dropped_samples.tsv (its header; a removed sample is not in the .fam; its removals are every removal of
#    qc/sample_accounting.tsv; every flagged sample of qc/flags_samples.tsv is in it), index.tsv (every file of reports/
#    listed; a report it says was not run or not found is absent), every file of reports/ listed in the manifest with
#    the role 'report'. no, or no field (a manifest made before 2 Dec 2026): reports/ must be absent.
#    [harmonization 2e250b4, 2 Dec 2026, as merged in b1eb603; here '# reports yes' also needs the QC tables, which
#    came first (1 Dec 2026) and which the dropped-samples check reads]
REPORTS_DECL=$(hdr reports)
case "$REPORTS_DECL" in
  yes)
    [[ $HAS_QC_TABLES -eq 1 ]] || fail "the manifest declares reports/ ('# reports yes') but the bundle has no QC tables (qc/flags_samples.tsv, qc/flags_variants.tsv, qc/qc_summary.tsv): a bundle with reports/ (2 Dec 2026) carries them"
    for f in reports/accounting.tsv reports/accounting.md reports/dropped_samples.tsv reports/index.tsv reports/qc_summary.tsv; do
      [[ -s "$f" ]] || fail "$f is missing or empty (the manifest declares reports/: '# reports yes')"
    done
    find reports -type f | LC_ALL=C sort > "$T/report_files"
    while read -r f; do
      awk -F'\t' -v p="$f" '!/^#/ && $1==p && $4=="report" {f=1} END{exit !f}' manifest.tsv || fail "$f is not listed in manifest.tsv with the role report"
    done < "$T/report_files"
    ACC_HDR=$'stage\tmodule\tprocess\tunit\tn_samples_in\tn_samples_out\tn_samples_removed\tn_samples_flagged\tn_variants_in\tn_variants_out\tn_variants_removed\tn_variants_flagged\taction\tdetail_file'
    [[ "$(head -1 reports/accounting.tsv)" == "$ACC_HDR" ]] || fail "reports/accounting.tsv header must be: $(tr '\t' ' ' <<<"$ACC_HDR")"
    MSG=$(awk -F'\t' '
      function cnt(x) { return x ~ /^[0-9]+$/ || x == "NA" || x == "not run" }
      NR > 1 {
        if (NF != 14) { print "line " NR " has " NF " fields, not 14"; exit }
        for (i = 5; i <= 12; i++) if (!cnt($i)) { print "line " NR " (" $1 " " $4 "): count " $i " is not a whole number, NA or not run"; exit }
        if ($13 !~ /^(remove|flag|report|not run)$/) { print "line " NR " (" $1 "): action " $13 " is not remove, flag, report or not run"; exit }
        if ($13 == "not run") {
          for (i = 5; i <= 12; i++) if ($i != "not run") { print "line " NR " (" $1 "): a step that did not run must say not run in every count, never 0"; exit }
          next
        }
        for (i = 5; i <= 12; i++) if ($i == "not run") { print "line " NR " (" $1 " " $4 "): not run in a count of a step that ran"; exit }
        if ($13 == "remove" || $13 == "flag") {
          if ($5 ~ /^[0-9]+$/ && $6 ~ /^[0-9]+$/ && $7 ~ /^[0-9]+$/ && $5 - $7 != $6) { print "line " NR " (" $1 " " $4 "): samples " $5 " in - " $7 " removed is not the " $6 " out"; exit }
          if ($9 ~ /^[0-9]+$/ && $10 ~ /^[0-9]+$/ && $11 ~ /^[0-9]+$/ && $9 - $11 != $10) { print "line " NR " (" $1 " " $4 "): variants " $9 " in - " $11 " removed is not the " $10 " out"; exit }
        }
      }' reports/accounting.tsv)
    [[ -z "$MSG" ]] || fail "reports/accounting.tsv $MSG"
    # the detail files: in the bundle (a name with <N> stands for one file per chromosome); a variant list holds the
    # row's removed + flagged variants
    while IFS=$'\t' read -r st unit dfile vrem vflag; do
      [[ "$dfile" == "-" ]] && continue
      if [[ "$dfile" == *"<N>"* ]]; then
        for n in "${CHROMS[@]}"; do [[ -s "${dfile//<N>/$n}" ]] || fail "reports/accounting.tsv: the detail file of $st $unit, ${dfile//<N>/$n}, is not in the bundle"; done
        continue
      fi
      [[ -s "$dfile" ]] || fail "reports/accounting.tsv: the detail file of $st $unit, $dfile, is not in the bundle"
      if [[ "$dfile" == reports/variants/*.txt.gz ]]; then
        [[ "$vrem" =~ ^[0-9]+$ && "$vflag" =~ ^[0-9]+$ ]] || fail "reports/accounting.tsv: $st $unit names the variant list $dfile but no whole-number variant counts"
        gzip -t "$dfile" 2>/dev/null || fail "$dfile is not a readable gzip file"
        [[ "$(gzip -dc "$dfile" | head -1)" == $'variant_id\treason' ]] || fail "$dfile header must be variant_id reason"
        NL=$(gzip -dc "$dfile" | awk 'NR > 1' | wc -l)
        [[ "$NL" -eq $((vrem + vflag)) ]] || fail "$dfile lists $NL variant(s), but reports/accounting.tsv says $st $unit removed $vrem and flagged $vflag"
      fi
    done < <(awk -F'\t' 'NR > 1 { print $1 "\t" $4 "\t" $14 "\t" $11 "\t" $12 }' reports/accounting.tsv)
    [[ "$(head -1 reports/dropped_samples.tsv)" == $'sample_id\tstage\treason\taction' ]] || fail "reports/dropped_samples.tsv header must be sample_id stage reason action"
    MSG=$(awk -F'\t' 'NR==FNR {f[$1]=1; next} FNR>1 && (NF!=4 || ($4!="remove" && $4!="flag")) {print "line " FNR " is not 4 fields with action remove or flag"; exit}
                      FNR>1 && $4=="remove" && ($1 in f) {print $1 " (" $2 ") is listed as removed but is in the .fam"; exit}' "$T/fam_iid" reports/dropped_samples.tsv)
    [[ -z "$MSG" ]] || fail "reports/dropped_samples.tsv: $MSG"
    N_RM=$(awk -F'\t' 'NR>1 && $4=="remove"' reports/dropped_samples.tsv | wc -l)
    N_ACC=$(awk -F'\t' 'NR>1 {s += $4} END {print s + 0}' qc/sample_accounting.tsv)
    [[ "$N_RM" -eq "$N_ACC" ]] || fail "reports/dropped_samples.tsv names $N_RM removed sample(s), but qc/sample_accounting.tsv removes $N_ACC"
    MSG=$(awk -F'\t' 'NR==FNR {if (FNR>1) d[$1]=1; next} FNR>1 && !($1 in d) {print $1 " (" $2 ")"; exit}' reports/dropped_samples.tsv qc/flags_samples.tsv)
    [[ -z "$MSG" ]] || fail "qc/flags_samples.tsv flags $MSG, which reports/dropped_samples.tsv does not name"
    [[ "$(head -1 reports/index.tsv)" == $'report\tfile\tsource\tstatus' ]] || fail "reports/index.tsv header must be report file source status"
    while read -r f; do
      [[ "$f" == reports/index.tsv ]] && continue
      awk -F'\t' -v p="$f" 'NR>1 && $2==p {f=1} END{exit !f}' reports/index.tsv || fail "$f is in reports/ but not in reports/index.tsv"
    done < "$T/report_files"
    while IFS=$'\t' read -r rfile rstatus; do
      case "$rstatus" in
        written|copied) [[ -s "$rfile" ]] || fail "reports/index.tsv says $rfile was $rstatus, but it is missing or empty" ;;
        "not run"*|"not found"*) [[ ! -e "$rfile" || -z "$(ls -A "$rfile" 2>/dev/null)" ]] || fail "reports/index.tsv says $rfile is $rstatus, but it is in the bundle" ;;
        *) fail "reports/index.tsv: status '$rstatus' of $rfile is not written, copied, not run or not found" ;;
      esac
    done < <(awk -F'\t' 'NR > 1 { print $2 "\t" $4 }' reports/index.tsv)
    N_STEPS=$(awk -F'\t' 'NR>1 {s[$1]=1} END {n=0; for (k in s) n++; print n}' reports/accounting.tsv)
    N_NOTRUN=$(awk -F'\t' 'NR>1 && $13=="not run"' reports/accounting.tsv | wc -l)
    N_FL=$(awk -F'\t' 'NR>1 && $4=="flag"' reports/dropped_samples.tsv | wc -l)
    REPORT_NOTE="; reports: $N_STEPS step(s) accounted ($N_NOTRUN not run), $N_RM sample(s) removed and $N_FL flagged in dropped_samples.tsv"
    ;;
  no|"")
    [[ ! -e reports ]] || fail "reports/ is in the bundle but the manifest does not declare it ('# reports yes')"
    REPORT_NOTE="; reports: none (manifest '# reports' ${REPORTS_DECL:-absent: made before 2 Dec 2026})"
    ;;
  *) fail "manifest.tsv '# reports' is '$REPORTS_DECL', not yes or no" ;;
esac

if [[ $HAS_QC_TABLES -eq 1 ]]; then
  NFLAG_S=$(awk 'NR>1' qc/flags_samples.tsv | wc -l); NFLAG_V=$(awk 'NR>1' qc/flags_variants.tsv | wc -l)
  QC_NOTE=", QC flags: $NFLAG_S sample row(s), $NFLAG_V variant row(s), $SEX_NOTE$PF_NOTE"
else
  QC_NOTE=", QC flags: none (no qc/flags_samples.tsv, qc/flags_variants.tsv or qc/qc_summary.tsv: a bundle made before 1 Dec 2026)"
fi
NOTE=""; [[ -n "$LANDMARK" ]] && NOTE="; landmark: at or before $EOI ${LANDMARK}, no $EOI ${NO_EOI}"
[[ ${#SKIPPED[@]} -eq 0 ]] || NOTE+="; SKIPPED: $(IFS='; '; echo "${SKIPPED[*]}")"
echo "HANDOFF ACCEPTED: $B  ($NS samples, $NV GWAS-input variants (MAF >= 1 % and MAC >= 10 in a GrafAnc group), $NV_ALL unfiltered, chromosomes $CHROM_SPEC, server=$SERVER, duplicates_removed=$DUPS, score=INFO/$SCORE (imputation_quality_method=$QMETHOD)${HDS_NOTE:-}$LAI_NOTE$QC_NOTE$REPORT_NOTE$NOTE)"
