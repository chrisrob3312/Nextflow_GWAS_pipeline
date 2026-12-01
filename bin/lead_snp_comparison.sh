#!/usr/bin/env bash
# ============================================================================
# lead_snp_comparison.sh: each lead SNP of a primary model beside its estimate in a comparison
# model (the study-cohort sensitivity; docs/WORKFLOW.md, "Study-cohort sensitivity")
# ============================================================================
# usage: bin/lead_snp_comparison.sh --primary FILE --comparison FILE --output FILE [--p P | --all]
#   --primary     the model the lead SNPs come from: a GWAS table (.gz or plain, '##' lines
#                 allowed), e.g. the whole-cohort refit without the study covariate,
#                 results/pooled_unadjusted/gwas/<trait>/POOLED.sumstats.gz
#   --comparison  the model each lead SNP is looked up in, e.g. the study-adjusted refit,
#                 results/study_cohort/gwas/<trait>/POOLED.sumstats.gz
#   --p P         a lead SNP: P_TOTAL < P in the primary model (default LEAD_SNP_P: the
#                 environment, else the settings file, else 5e-8; bin/run_record.sh)
#   --all         every variant of the primary model is a lead SNP, whatever its P (decided 30 Nov
#                 2026 for the study-cohort sensitivity: the refits test only the MR-MEGA lead list,
#                 so every MR-MEGA lead goes in the table); one with no P_TOTAL in the primary is
#                 listed with note untested_in_primary and never holds
# The rule (decided 18 Nov 2026): a lead SNP HOLDS when, in the comparison model, its effect has
# the same direction as in the primary model (BETA_TOTAL of the same sign, neither 0) AND
# P_TOTAL < 0.05 (strictly: P = 0.05 does not hold). A lead SNP missing from the comparison
# model, or untested there (NA), never holds; its note says which, and the count and a warning
# name it.
# The validity floor (decision SP-3, 1 Dec 2026): variants are tested from MAC_MIN, but for a survival or binary
# trait ('## model=') a lead SNP whose primary test is untestable (TESTABLE_TOTAL 0: below VALID_MAC_MIN or
# VALID_EVENTS_MIN) is left out of the table, counted (## n_excluded_untestable=) and named in the log; one testable in
# the primary but not in the comparison model is listed with note untestable_in_comparison and never holds. A
# quantitative trait is not filtered; a table without TESTABLE_TOTAL is not either, and the '##' lines say so.
# Columns are found by name, never by position: ID, BETA_TOTAL, SE_TOTAL, P_TOTAL (CHR, POS, TESTABLE_TOTAL when
# present), the total-dose 1-df test, one effect per ALT allele (docs/SUMSTATS_SCHEMA.md). The
# two models are joined on ID (chr:pos:ref:alt), so a row names the same effect allele in both.
# Writes FILE: '##' lines (the two rules, both inputs with their n, covariates, factor
# covariates, variant list, handling of relatives and, for a survival trait, study term and study groups
# (1 Dec 2026), the covariates only one model has, the counts), then
#   ID CHR POS beta_primary se_primary p_primary beta_comparison se_comparison p_comparison
#   same_direction holds note
# one row per lead SNP, smallest p_primary first. same_direction: yes / no / NA; holds: yes / no;
# note: holds, p_not_below_0.05, opposite_direction, no_direction (a BETA_TOTAL is 0, or NA in
# the primary), untested_in_comparison, untestable_in_comparison, missing_from_comparison.
# No lead SNP: the '##' lines with a '## note=' saying so, and the column header; exit 0.
# Exit 1: an input missing or unreadable, a column missing, an ID twice in one input, or the two
# inputs naming different traits ('## trait='); exit 2: usage.
# ============================================================================
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/run_record.sh"   # rr_domain_problem, gs_effective
HOLD_P=0.05      # decided 18 Nov 2026: a lead SNP holds at P_TOTAL < 0.05 in the comparison model
PRIMARY=""; COMPARISON=""; OUT=""; P=""; ALL=0
while [[ $# -gt 0 ]]; do case "$1" in
    --primary) PRIMARY="${2:-}"; shift 2 ;;
    --comparison) COMPARISON="${2:-}"; shift 2 ;;
    --output) OUT="${2:-}"; shift 2 ;;
    --p) P="${2:-}"; shift 2 ;;
    --all) ALL=1; shift ;;
    -h|--help) sed -n '2,32p' "$0"; exit 0 ;;
    *) echo "unknown argument $1" >&2; exit 2 ;;
esac; done
[[ -n "$PRIMARY" && -n "$COMPARISON" && -n "$OUT" ]] \
    || { echo "usage: $0 --primary FILE --comparison FILE --output FILE [--p P | --all]" >&2; exit 2; }
[[ "$ALL" -eq 0 || -z "$P" ]] || { echo "ERROR: --p and --all together: --all lists every variant of the primary model" >&2; exit 2; }
[[ -n "$P" ]] || P="$(gs_effective LEAD_SNP_P)"
problem="$(rr_domain_problem LEAD_SNP_P "$P")"; [[ -z "$problem" ]] || { echo "ERROR: --p ${P}: ${problem}" >&2; exit 2; }
for f in "$PRIMARY" "$COMPARISON"; do [[ -s "$f" ]] || { echo "ERROR: ${f} is missing or empty" >&2; exit 1; }; done

TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
# gzip -cdf: a .gz decompressed, a plain table passed through unchanged
gzip -cdf "$PRIMARY" > "${TMP}/primary.tsv" 2>/dev/null || { echo "ERROR: cannot read ${PRIMARY}" >&2; exit 1; }
gzip -cdf "$COMPARISON" > "${TMP}/comparison.tsv" 2>/dev/null || { echo "ERROR: cannot read ${COMPARISON}" >&2; exit 1; }

# The comparison model is read first (which=c), then the primary (which=p): each lead SNP of the
# primary is looked up as it is read. Rows go to rows (unsorted), the '##' lines to meta, the
# summary to summary.
awk -v lead="$P" -v all="$ALL" -v hold="$HOLD_P" -v fp="$PRIMARY" -v fc="$COMPARISON" \
    -v rows="${TMP}/rows" -v metaf="${TMP}/meta" -v summ="${TMP}/summary" '
    function isnum(x) { return x ~ /^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$/ }
    function sgn(x) { return (x + 0 > 0) ? 1 : ((x + 0 < 0) ? -1 : 0) }
    function na(x) { return (x == "") ? "NA" : x }
    # a "## key=" value of one input; absent: "none" for what the adapter writes only when used
    # (factor_covariates, variant_include), "not stated" for relatedness (written above survival tables since
    # 1 Dec 2026), "unknown" for what it always writes (n, covariates, trait)
    function m(w, k) { return ((w, k) in meta) ? meta[w, k] : ((k == "factor_covariates" || k == "variant_include") ? "none" : \
                       ((k == "relatedness" || k == "study_term" || k == "study_groups") ? "not stated (a binary or quantitative table, or one written before 1 Dec 2026)" : \
                       ((k == "heterozygosity") ? "not stated (a table written before 1 Dec 2026)" : "unknown"))) }
    function word1(x,   w) { split(x, w, " "); return w[1] }
    function fail(msg) { print "ERROR: " msg > "/dev/stderr"; err = 1; exit }
    # the validity floor applies to a survival or binary trait (the primary model'"'"'s ## model= line)
    function floor_on() { return (("p", "model") in meta) && (meta["p", "model"] == "survival" || meta["p", "model"] == "binary") }
    # the names in list a (comma-separated) that list b lacks; "unknown" when either is not known
    function only_in(a, b,    xa, xb, inb, na_, nb_, i, out) {
        if (a == "none" && b == "none") return "none"
        na_ = split(a, xa, ","); nb_ = split(b, xb, ",")
        for (i = 1; i <= nb_; i++) inb[xb[i]] = 1
        out = ""
        for (i = 1; i <= na_; i++) if (xa[i] != "none" && !(xa[i] in inb)) out = out (out == "" ? "" : ",") xa[i]
        return (out == "") ? "none" : out
    }
    BEGIN { FS = OFS = "\t"; name["p"] = fp; name["c"] = fc }
    /^##/ && !got[which] {
        line = $0; sub(/^##[ ]*/, "", line); e = index(line, "=")
        if (e > 1) meta[which, substr(line, 1, e - 1)] = substr(line, e + 1)
        next
    }
    !got[which] {
        for (i = 1; i <= NF; i++) col[which, $i] = i
        miss = ""
        n = split("ID BETA_TOTAL SE_TOTAL P_TOTAL", need, " ")
        for (j = 1; j <= n; j++) if (!((which, need[j]) in col)) miss = miss " " need[j]
        if (miss != "") fail(name[which] " lacks column(s)" miss " (found by name; docs/SUMSTATS_SCHEMA.md)")
        if (which == "p" && (("p", "trait") in meta) && (("c", "trait") in meta) && meta["p", "trait"] != meta["c", "trait"])
            fail("the primary model is trait " meta["p", "trait"] " (" fp "), the comparison model trait " meta["c", "trait"] " (" fc ")")
        got[which] = 1; next
    }
    which == "c" {
        id = $(col["c", "ID"])
        if (id in cb) fail("ID " id " appears twice in " fc)
        cb[id] = $(col["c", "BETA_TOTAL"]); cs[id] = $(col["c", "SE_TOTAL"]); cp[id] = $(col["c", "P_TOTAL"])
        if (("c", "TESTABLE_TOTAL") in col) ct[id] = $(col["c", "TESTABLE_TOTAL"])
        n_comp++; next
    }
    which == "p" {
        id = $(col["p", "ID"])
        if (id in seen) fail("ID " id " appears twice in " fp)
        seen[id] = 1
        pp = $(col["p", "P_TOTAL"])
        chr = (("p", "CHR") in col) ? $(col["p", "CHR"]) : "NA"
        pos = (("p", "POS") in col) ? $(col["p", "POS"]) : "NA"
        if (!isnum(pp)) {
            if (all + 0 != 1) next
            n_lead++; n_untp++                                   # --all: listed, never holds
            print id, na(chr), na(pos), "NA", "NA", "NA", "NA", "NA", "NA", "NA", "no", "untested_in_primary" > rows
            next
        }
        n_prim++
        if (all + 0 != 1 && !(pp + 0 < lead + 0)) next
        # the validity floor (SP-3): an untestable primary test is no lead SNP of a survival or binary trait
        if (floor_on() && (("p", "TESTABLE_TOTAL") in col) && $(col["p", "TESTABLE_TOTAL"]) == "0") { n_xu++; xu = xu " " id; next }
        n_lead++
        pb = $(col["p", "BETA_TOTAL"]); ps = $(col["p", "SE_TOTAL"])
        if (!(id in cb)) {
            bc = sc = pc = "NA"; sd = "NA"; h = "no"; note = "missing_from_comparison"
            n_miss++; missing = missing " " id
        } else {
            bc = cb[id]; sc = cs[id]; pc = cp[id]
            if (!isnum(bc) || !isnum(pc))                        { sd = "NA";  h = "no";  note = "untested_in_comparison"; n_unt++ }
            else if (floor_on() && (id in ct) && ct[id] == "0")  { sd = "NA";  h = "no";  note = "untestable_in_comparison"; n_utc++ }
            else if (!isnum(pb) || sgn(pb) == 0 || sgn(bc) == 0) { sd = "NA";  h = "no";  note = "no_direction"; n_no++ }
            else if (sgn(pb) != sgn(bc))                         { sd = "no";  h = "no";  note = "opposite_direction"; n_no++ }
            else if (!(pc + 0 < hold + 0))                       { sd = "yes"; h = "no";  note = "p_not_below_" hold; n_no++ }
            else                                                 { sd = "yes"; h = "yes"; note = "holds"; n_hold++ }
        }
        print id, na(chr), na(pos), na(pb), na(ps), pp, na(bc), na(sc), na(pc), sd, h, note > rows
    }
    END {
        if (err) exit 1
        printf "" > rows
        out = "## table=lead-SNP comparison: each lead SNP of the primary model beside its estimate in the comparison model\n"
        out = out (all + 0 == 1 ? "## lead_rule=every variant of the primary model (its VARIANT_INCLUDE list: the MR-MEGA leads), whatever its P (--all)\n" : "## lead_rule=P_TOTAL < " lead " in the primary model (LEAD_SNP_P)\n")
        out = out "## holds_rule=same direction (BETA_TOTAL of the same sign, neither 0) AND P_TOTAL < " hold " in the comparison model (P = " hold " does not hold); a lead SNP missing from, untested in, or (survival / binary) untestable in the comparison model does not hold\n"
        out = out "## effect=BETA_TOTAL / SE_TOTAL / P_TOTAL: the total-dose 1-df test, per ALT allele; the models joined on ID (chr:pos:ref:alt), so the effect allele is the same in both\n"
        out = out "## trait=" ((("p", "trait") in meta) ? meta["p", "trait"] : m("c", "trait")) "\n"
        out = out "## primary=" fp "\n## comparison=" fc "\n"
        nk = split("n covariates factor_covariates variant_include heterozygosity relatedness study_term study_groups", keys, " ")
        for (w = 1; w <= 2; w++) { wh = (w == 1) ? "p" : "c"; lab = (w == 1) ? "primary" : "comparison"
            for (k = 1; k <= nk; k++) out = out "## " lab "_" keys[k] "=" m(wh, keys[k]) "\n" }
        cvp = m("p", "covariates"); cvc = m("c", "covariates")
        if (cvp == "unknown" || cvc == "unknown") { oc = "unknown"; op = "unknown" } else { oc = only_in(cvc, cvp); op = only_in(cvp, cvc) }
        out = out "## covariates_comparison_only=" oc "\n## covariates_primary_only=" op "\n"
        out = out "## n_variants_primary=" n_prim + 0 "\n## n_variants_comparison=" n_comp + 0 "\n"
        out = out "## n_lead=" n_lead + 0 "\n## n_holds=" n_hold + 0 "\n## n_does_not_hold=" n_no + 0 "\n"
        if (all + 0 == 1) out = out "## n_untested_in_primary=" n_untp + 0 "\n"
        out = out "## n_missing_from_comparison=" n_miss + 0 "\n## n_untested_in_comparison=" n_unt + 0 "\n"
        out = out "## validity_floor=" (floor_on() ? ((("p", "TESTABLE_TOTAL") in col) ? "applied (" meta["p", "model"] " trait, decision SP-3): a lead SNP whose primary TESTABLE_TOTAL is 0 is left out; one untestable in the comparison model does not hold" : \
                  "not applied: the primary table has no TESTABLE_TOTAL (written before 30 Nov 2026)") : "not applied (model " m("p", "model") ": the floor concerns survival and binary traits)") "\n"
        out = out "## n_excluded_untestable=" n_xu + 0 "\n## n_untestable_in_comparison=" n_utc + 0 "\n"
        rule_has  = (all + 0 == 1) ? "in the primary model (--all)" : "has P_TOTAL < " lead " in the primary model"
        rule_with = (all + 0 == 1) ? "in the primary model (--all)" : "with P_TOTAL < " lead " in the primary model"
        if (n_lead + 0 == 0)
            out = out "## note=no lead SNP: no variant " rule_has " (" n_prim + 0 " variants with a P_TOTAL); nothing to compare\n"
        printf "%s", out > metaf
        if (n_lead + 0 == 0) {
            printf "Lead-SNP comparison: no variant %s, %s (%d with a P_TOTAL); header and note only\n", rule_has, fp, n_prim > summ
        } else {
            printf "Lead-SNP comparison: %d lead SNP(s) %s, %s; in %s: %d hold (same direction, P_TOTAL < %s), %d do not, %d untested, %d untestable, %d missing%s%s\n", \
                n_lead, rule_with, fp, fc, n_hold, hold, n_no, n_unt, n_utc, n_miss, (all + 0 == 1 ? "; " n_untp + 0 " untested in the primary" : ""), \
                (n_xu + 0 > 0 ? "; " n_xu " left out as untestable in the primary (the validity floor)" : "") > summ
        }
        if (n_miss + 0 > 0) printf "WARNING: %d lead SNP(s) not in the comparison model, counted as not holding:%s\n", n_miss, missing > "/dev/stderr"
        if (n_xu + 0 > 0) printf "Validity floor: %d lead SNP(s) left out, their primary test untestable (TESTABLE_TOTAL 0):%s\n", n_xu, xu > "/dev/stderr"
        # two survival fits that handled relatives differently (decision GW-11: the unrelated set vs the frailty
        # on everyone) differ in more than the study covariate: said, not refused. The model is the first word of the line
        # (unrelated, frailty, none); the share that follows it may differ without the model differing
        if ((("p", "relatedness") in meta) && (("c", "relatedness") in meta) && word1(meta["p", "relatedness"]) != word1(meta["c", "relatedness"]))
            printf "WARNING: the two models handle relatives differently (primary: %s; comparison: %s): the comparison mixes that with the covariates\n", meta["p", "relatedness"], meta["c", "relatedness"] > "/dev/stderr"
    }' which=c "${TMP}/comparison.tsv" which=p "${TMP}/primary.tsv"

mkdir -p "$(dirname "$OUT")"
{
    cat "${TMP}/meta"
    printf 'ID\tCHR\tPOS\tbeta_primary\tse_primary\tp_primary\tbeta_comparison\tse_comparison\tp_comparison\tsame_direction\tholds\tnote\n'
    awk -F'\t' '$6 != "NA"' "${TMP}/rows" | LC_ALL=C sort -t$'\t' -k6,6g -k1,1    # smallest p_primary first
    awk -F'\t' '$6 == "NA"' "${TMP}/rows" | LC_ALL=C sort -t$'\t' -k1,1            # untested in the primary last
} > "${OUT}.tmp.$$"
mv -f "${OUT}.tmp.$$" "$OUT"
echo "$(cat "${TMP}/summary"); written to ${OUT}"
