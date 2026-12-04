#!/usr/bin/env bash
# ============================================================================
# mrmega_lead_snps.sh: the lead variants of one or more MR-MEGA results, for the study-cohort
# sensitivity arm (VARIANT_INCLUDE; docs/WORKFLOW.md, "Study-cohort sensitivity")
# ============================================================================
# usage: bin/mrmega_lead_snps.sh --output FILE [--p P] [--window_kb KB] [--all] RESULT [RESULT ...]
#   RESULT       an MR-MEGA output (<trait>.mrmega.result, or <trait>.mrmega.result.tsv with its '##'
#                lines: MarkerName, Chromosome, Position, P-value_association, ...), or the K = 2
#                fixed-effect table (<trait>.fixed_effect.tsv: '##' lines, then MARKERNAME, CHROMOSOME,
#                POSITION, P); slurm/submit_mrmega.sh writes both under results/mrmega/<trait>/. Columns
#                are found by name in either layout, after any leading '##' lines (30 Nov 2026: the K = 2
#                table used to stop the script as lacking MarkerName)
#   --p P        association P (P-value_association, or P) below which a variant counts (default LEAD_SNP_P: the environment,
#                else the settings file, else 5e-8; bin/run_record.sh)
#   --window_kb  one lead per locus: walking from the smallest P, a variant within KB kb of a lead
#                already kept on its chromosome is passed over (default 500)
#   --all        every variant below P, no per-locus thinning
#   --no_validity_floor   list a variant below P even when a stratum estimate behind it is untestable (below)
# The validity floor (decision SP-3, 1 Dec 2026): variants are tested from MAC_MIN, but for a survival or binary
# trait a lead counts only when every stratum's total-dose estimate that entered the meta-analysis is testable
# (TESTABLE_TOTAL 1: VALID_MAC_MIN, VALID_EVENTS_MIN). slurm/submit_mrmega.sh writes those flags next to each result,
# <trait>.testable.tsv; a variant with an untestable stratum is left out, counted and named. A RESULT without its
# <trait>.testable.tsv is refused unless --no_validity_floor; a quantitative trait's ('## model=quantitative') is
# not filtered.
# Writes FILE: one MarkerName (the Tractor ID chr:pos:ref:alt) per line, the union over the RESULTs,
# with a '#' line saying where it came from and how many were left out as untestable (the adapter's
# --variant_include skips '#' lines). Says how many it kept; exits 1 (and writes nothing) when no variant
# is below P (and testable), so a sensitivity arm is never queued on an empty list.
# ============================================================================
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/run_record.sh"   # rr_default, gs_effective
OUT=""; P=""; WIN=500; ALL=0; NOFLOOR=0; INPUTS=()
while [[ $# -gt 0 ]]; do case "$1" in
    --output) OUT="$2"; shift 2 ;;
    --p) P="$2"; shift 2 ;;
    --window_kb) WIN="$2"; shift 2 ;;
    --all) ALL=1; shift ;;
    --no_validity_floor) NOFLOOR=1; shift ;;
    -h|--help) sed -n '2,28p' "$0"; exit 0 ;;
    -*) echo "unknown option $1" >&2; exit 2 ;;
    *) INPUTS+=("$1"); shift ;;
esac; done
[[ -n "$OUT" && ${#INPUTS[@]} -gt 0 ]] || { echo "usage: $0 --output FILE [--p P] [--window_kb KB] [--all] RESULT [RESULT ...]" >&2; exit 2; }
[[ -n "$P" ]] || P="$(gs_effective LEAD_SNP_P)"
problem="$(rr_domain_problem LEAD_SNP_P "$P")"; [[ -z "$problem" ]] || { echo "ERROR: --p ${P}: ${problem}" >&2; exit 2; }
[[ "$WIN" =~ ^[0-9]+$ ]] || { echo "ERROR: --window_kb ${WIN}: a whole number of kb" >&2; exit 2; }
for f in "${INPUTS[@]}"; do [[ -s "$f" ]] || { echo "ERROR: ${f} is missing or empty" >&2; exit 1; }; done

# below P, from every input: MarkerName, chromosome, position, P (columns found by name, in the MR-MEGA
# or the K = 2 fixed-effect layout; the leading '##' lines skipped). A variant the K = 2 table did not pool
# (in one stratum only: P is NA there, CP-23) never counts.
TMP="$(mktemp)"; TX="$(mktemp)"; trap 'rm -f "$TMP" "$TX"' EXIT
FLOOR_NOTES=()
for f in "${INPUTS[@]}"; do
    # the validity flags next to the result: <dir>/<trait>.testable.tsv (slurm/submit_mrmega.sh)
    b="$(basename "$f")"; trait="${b%%.mrmega.result*}"; trait="${trait%.fixed_effect.tsv}"
    tf="$(dirname "$f")/${trait}.testable.tsv"; model=""
    if [[ -s "$tf" ]]; then model="$(sed -n 's/^## model=//p' "$tf" | head -1)"; fi
    if [[ $NOFLOOR == 1 ]]; then tf=""; FLOOR_NOTES+=("${b}: not applied (--no_validity_floor)")
    elif [[ ! -s "$tf" ]]; then
        echo "ERROR: ${f}: no ${tf} (the validity flags slurm/submit_mrmega.sh writes since 1 Dec 2026): rerun STEP 2b, or pass --no_validity_floor to list without the floor" >&2; exit 1
    elif [[ ",${model}," != *,survival,* && ",${model}," != *,binary,* ]]; then
        FLOOR_NOTES+=("${b}: not applied (model ${model:-unknown}: the floor concerns survival and binary traits)"); tf=""
    fi
    awk -F'\t' -v p="$P" -v f="$f" -v tf="${tf}" -v tx="$TX" '
        BEGIN { if (tf != "") while ((getline line < tf) > 0) { if (line ~ /^##/ || line ~ /^MARKERNAME\t/) continue
                    split(line, a, "\t"); if (a[5] == "0") bad[a[1]] = a[4] } }
        !h && /^##/ { next }
        !h { h = 1
             for (i = 1; i <= NF; i++) { if ($i == "MarkerName" || $i == "MARKERNAME") m = i; if ($i == "Chromosome" || $i == "CHROMOSOME") c = i
                                         if ($i == "Position" || $i == "POSITION") q = i; if ($i == "P-value_association") pc = i }
             if (!pc) for (i = 1; i <= NF; i++) if ($i == "P") pc = i
             if (!m || !pc || !c || !q) { print "ERROR: " f " lacks MarkerName / Chromosome / Position / P-value_association (MR-MEGA), or MARKERNAME / CHROMOSOME / POSITION / P (the K = 2 fixed-effect table)" > "/dev/stderr"; exit 3 }
             next }
        $pc != "NA" && $pc != "nan" && $pc != "" && $pc + 0 < p + 0 {
             if ($m in bad) { print $m "\t" bad[$m] > tx; next }
             print $m "\t" $c "\t" $q "\t" $pc }' "$f" >> "$TMP"
done
N_BELOW="$(cut -f1 "$TMP" | sort -u | wc -l)"
N_UNTEST="$(cut -f1 "$TX" | sort -u | wc -l)"
if [[ "$N_UNTEST" -gt 0 ]]; then
    echo "Validity floor: ${N_UNTEST} variant(s) below P = ${P} left out, a stratum estimate behind each untestable: $(sort -u "$TX" | head -5 | awk -F'\t' '{printf "%s%s (untestable in %s)", (NR > 1 ? ", " : ""), $1, $2}')$([[ "$N_UNTEST" -gt 5 ]] && echo ", ...")"
fi
if [[ "$N_BELOW" -eq 0 ]]; then
    echo "No variant below P = ${P}$([[ "$N_UNTEST" -gt 0 ]] && echo " with every stratum testable (${N_UNTEST} left out as untestable)") in: ${INPUTS[*]}; ${OUT} not written" >&2; exit 1
fi
mkdir -p "$(dirname "$OUT")"
{
    printf '# lead variants: association P (MR-MEGA P-value_association, or the K = 2 fixed-effect P) < %s%s; from %s\n' "$P" "$([[ $ALL == 1 ]] && echo ", every variant" || echo ", one per ${WIN} kb locus")" "${INPUTS[*]}"
    printf '# validity floor (SP-3): a lead counts only when every stratum estimate behind it is testable; %s left out as untestable%s\n' "${N_UNTEST}" "$([[ ${#FLOOR_NOTES[@]} -gt 0 ]] && printf '; %s' "${FLOOR_NOTES[@]}")"
    sort -t$'\t' -k4,4g "$TMP" | awk -F'\t' -v w="$((WIN * 1000))" -v all="$ALL" '
        seen[$1]++ { next }
        all == 1 { print $1; next }
        { for (j = 1; j <= n[$2]; j++) { d = pos[$2, j] - $3; if (d < 0) d = -d; if (d <= w) next }
          n[$2]++; pos[$2, n[$2]] = $3; print $1 }'
} > "$OUT"
echo "Lead variants: $(grep -vc '^#' "$OUT") written to ${OUT} (${N_BELOW} variant(s) below P = ${P} with every stratum testable; ${N_UNTEST} left out as untestable)"
