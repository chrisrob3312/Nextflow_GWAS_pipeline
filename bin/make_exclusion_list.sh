#!/usr/bin/env bash
# ============================================================================
# make_exclusion_list.sh: write the sample exclusion list (EXCLUDE_SAMPLES) from step 0's sex review
# ============================================================================
# Step 0 of every launch writes results/qc/sex_review.tsv: the samples whose sex the harmonization run's sex check
# flagged, or whose genotype sex is not the phenotype file's (docs/WORKFLOW.md section 10, "Step 0"). Nobody is removed
# by it. Once the owner has looked at it, this writes the list of the samples she chooses, each with its reason, in the
# format EXCLUDE_SAMPLES reads, so the list is never edited by hand:
#
#   bin/make_exclusion_list.sh --all --out data/excluded_samples.tsv                   every sample of the review
#   bin/make_exclusion_list.sh --ids S002,S006 --out data/excluded_samples.tsv         these samples of the review
#   bin/make_exclusion_list.sh --ids S008 --append --out data/excluded_samples.tsv     add one to the list
#
#   --review FILE   the review to take them from (default: <repo>/results/qc/sex_review.tsv)
#   --all           every sample of the review
#   --ids A,B,...   these samples (commas or spaces; --ids may be given more than once); each must be a row of the review
#   --reason TEXT   the reason written for each (default: "sex review: " and the review's own reason, in words)
#   --out FILE      the list to write: a '#' line saying where it came from, the header sample_id<TAB>reason, one row
#                   per sample. An existing file is refused unless --append (add to it; a sample already in it is kept
#                   as it is, and said) or --force (replace it).
#
# Then set EXCLUDE_SAMPLES=<the list> in config/gwas_settings.txt to leave them out of the primary analysis, or in the
# environment with a RUN_LABEL (a sensitivity run). The launch checks every ID against the cohort, refuses one that is
# not in it, and keeps a copy with each reason in its run record (excluded_samples.tsv). The list holds sample IDs and
# the reasons (which can name a sample's sex): keep it next to the data, outside version control, unless the study's
# rules allow otherwise (data/, next to the bundle, is not in the repository). Refusals exit 2, write nothing and say why.
# ============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${HERE}/.." && pwd)"
source "${HERE}/slurm_utils.sh"        # exclusion_rows: the list is read as every step reads it

REVIEW="${REPO}/results/qc/sex_review.tsv"; ALL=0; IDS=(); REASON=""; OUT=""; MODE=new
die() { echo "REFUSED: $*" >&2; exit 2; }
usage() { awk 'NR > 2 && /^# =+$/ {if (++n == 2) exit; next} NR > 2 {sub(/^# ?/, ""); print}' "${BASH_SOURCE[0]}"; }
while [[ $# -gt 0 ]]; do
    case "$1" in
        --review) [[ $# -ge 2 ]] || die "--review needs a file"; REVIEW="$2"; shift 2 ;;
        --all) ALL=1; shift ;;
        --ids) [[ $# -ge 2 && -n "$2" ]] || die "--ids needs sample IDs (A,B,...)"; read -ra _ids <<< "${2//,/ }"; IDS+=("${_ids[@]}"); shift 2 ;;
        --reason) [[ $# -ge 2 && -n "$2" ]] || die "--reason needs a text"; REASON="${2//$'\t'/ }"; shift 2 ;;
        --out) [[ $# -ge 2 && -n "$2" ]] || die "--out needs a file"; OUT="$2"; shift 2 ;;
        --append) [[ "$MODE" == new ]] || die "--append and --force are exclusive"; MODE=append; shift ;;
        --force) [[ "$MODE" == new ]] || die "--append and --force are exclusive"; MODE=force; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown argument $1 (--help lists them)" ;;
    esac
done
[[ -n "$OUT" ]] || die "--out is required (the list to write)"
[[ $ALL -eq 1 || ${#IDS[@]} -gt 0 ]] || die "say which samples: --all (every sample of the review) or --ids A,B,..."
[[ $ALL -eq 0 || ${#IDS[@]} -eq 0 ]] || die "--all and --ids are exclusive"
[[ -s "$REVIEW" ]] || die "${REVIEW} is missing or empty (step 0 of a launch writes it: slurm/submit_full_pipeline.sh)"
HDR=$'sample_id\tplatform\tgenotype_sex\tphenotype_sex\treported_sex\treported_sex_source\tF\tx_snps\ty_calls\tsex_check_status\tflagged_by\treason'
[[ "$(awk '!/^##/ {print; exit}' "$REVIEW")" == "$HDR" ]] || die "${REVIEW} is not a sex review (its header must be: $(tr '\t' ' ' <<< "$HDR"))"
RUN="$(sed -n 's/^## run=//p' "$REVIEW" | head -1)"
# the review's samples: ID, flagged_by, reason
ROWS="$(awk -F'\t' '/^##/ {next} !h {h = 1; next} {print $1 "\t" $11 "\t" $12}' "$REVIEW")"
[[ -n "$ROWS" ]] || die "${REVIEW} lists no sample (nothing to review${RUN:+ in run ${RUN}}): there is nothing to exclude"
if [[ $ALL -eq 1 ]]; then
    PICK="$ROWS"
else
    WANT="$(printf '%s\n' "${IDS[@]}" | awk 'NF && !seen[$0]++')"
    MISSING="$(awk -F'\t' 'NR == FNR {r[$1] = 1; next} !($1 in r)' <(printf '%s\n' "$ROWS") <(printf '%s\n' "$WANT") | paste -sd, - | sed 's/,/, /g')"
    [[ -z "$MISSING" ]] || die "not in the sex review ${REVIEW}: ${MISSING} (only its samples can be taken; its samples: $(cut -f1 <<< "$ROWS" | paste -sd, - | sed 's/,/, /g'))"
    PICK="$(awk -F'\t' 'NR == FNR {w[$1] = NR; next} ($1 in w) {print w[$1] "\t" $0}' <(printf '%s\n' "$WANT") <(printf '%s\n' "$ROWS") | sort -n -k1,1 | cut -f2-)"
fi
# the rows to write: ID <TAB> reason
NEW="$(awk -F'\t' -v OFS='\t' -v why="$REASON" '{print $1, (why != "" ? why : "sex review (" $2 "): " $3)}' <<< "$PICK")"
OLD=""; KEPT=""
if [[ -e "$OUT" ]]; then
    case "$MODE" in
        new) die "${OUT} exists (--append adds to it, --force replaces it)" ;;
        append) OLD="$(exclusion_rows "$OUT" 2>&1)" || die "${OUT}: $(tail -1 <<< "$OLD")"
                KEPT="$(awk -F'\t' 'NR == FNR {if ($1 != "") o[$1] = 1; next} ($1 in o) {print $1}' <(printf '%s\n' "$OLD") <(printf '%s\n' "$NEW") | paste -sd, - | sed 's/,/, /g')"
                NEW="$(awk -F'\t' 'NR == FNR {if ($1 != "") o[$1] = 1; next} !($1 in o)' <(printf '%s\n' "$OLD") <(printf '%s\n' "$NEW"))" ;;
    esac
elif [[ "$MODE" == append ]]; then
    MODE=new           # nothing to append to: a new list
fi
mkdir -p "$(dirname "$OUT")"
TMP="${OUT}.tmp.$$"; trap 'rm -f "$TMP"' EXIT
{
    if [[ "$MODE" == append ]]; then
        cat "$OUT"
        [[ -z "$(tail -c 1 "$OUT")" ]] || printf '\n'
    else
        printf 'sample_id\treason\n'
    fi
    printf '# %s: %s from %s%s, by bin/make_exclusion_list.sh\n' "$(date +%Y-%m-%d)" \
        "$([[ $ALL -eq 1 ]] && echo "every sample" || echo "the samples chosen")" "$REVIEW" "${RUN:+ (run ${RUN})}"
    [[ -z "$NEW" ]] || printf '%s\n' "$NEW"
} > "$TMP"
exclusion_rows "$TMP" > /dev/null 2> "${TMP}.err" || { m="$(tail -1 "${TMP}.err")"; rm -f "${TMP}.err"; die "the list would not read back: ${m}"; }
rm -f "${TMP}.err"
mv -f "$TMP" "$OUT"; trap - EXIT
N_NEW=0; [[ -z "$NEW" ]] || N_NEW="$(wc -l <<< "$NEW")"
N_ALL="$(exclusion_rows "$OUT" | wc -l)"
echo "$([[ "$MODE" == append ]] && echo "added" || echo "wrote") ${N_NEW} sample(s) to ${OUT}$([[ -z "$NEW" ]] || echo ": $(cut -f1 <<< "$NEW" | paste -sd, - | sed 's/,/, /g')")"
[[ -z "$KEPT" ]] || echo "already in the list, kept as they were: ${KEPT}"
# the path to give EXCLUDE_SAMPLES: from the repo root when the list is inside it (as the launcher reads it), else absolute
OUT_ABS="$(cd "$(dirname "$OUT")" && pwd)/$(basename "$OUT")"; SETTING="${OUT_ABS}"
[[ "${OUT_ABS}" != "${REPO}/"* ]] || SETTING="${OUT_ABS#"${REPO}/"}"
echo "${OUT} now lists ${N_ALL} sample(s). To leave them out of every analysis: EXCLUDE_SAMPLES = ${SETTING} in config/gwas_settings.txt" \
     "(the primary analysis), or EXCLUDE_SAMPLES=${SETTING} RUN_LABEL=<label> slurm/submit_full_pipeline.sh (a sensitivity run)"
