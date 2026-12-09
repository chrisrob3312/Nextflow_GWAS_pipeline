#!/usr/bin/env bash
# ============================================================================
# sumstats_to_avinput.sh: ANNOVAR input (avinput) from a FULL per-variant GWAS table, columns found by NAME
# ============================================================================
#   sumstats_to_avinput.sh <sumstats[.gz]> <out.avinput>
#
# Columns are looked up by their header name, never by position (a Tractor table from the SLURM path starts
# with STRATUM; REGENIE has CHROM GENPOS ID ALLELE0 ALLELE1; PLINK2 #CHROM POS ID REF ALT; ...):
#   chromosome : CHR CHROM #CHROM chr chromosome Chromosome
#   position   : POS GENPOS BP pos position Position base_pair_location
#   variant ID : ID SNP MarkerID variant_id variant.id rsid RSID MarkerName SNPID   (carried as column 6)
#   alleles    : REF/ALT, else ALLELE0/ALLELE1 (REGENIE, BOLT), else Allele1/Allele2 (SAIGE: Allele1 = reference)
#                else, when the ID is chr:pos:ref:alt (GENESIS has no allele columns), the ID's alleles
# Leading "## key=value" lines are skipped. VCF-style alleles are written the way ANNOVAR's convert2annovar
# writes them (the shared leading base removed; '-' for the empty side of an indel; end = start + len(ref) - 1).
# A variant repeated in the table (one row per STRATUM) is written once. Counts go to stderr. Exits non-zero,
# naming what is missing, when a needed column is not there: no avinput is better than a wrong one.
# ============================================================================
set -euo pipefail
if [[ $# -ne 2 ]]; then echo "usage: $(basename "$0") <sumstats[.gz]> <out.avinput>" >&2; exit 2; fi
in="$1"; out="$2"
[[ -s "$in" ]] || { echo "ERROR: sumstats_to_avinput: input ${in} is missing or empty" >&2; exit 1; }

tmp="${out}.tmp.$$"
trap 'rm -f "$tmp"' EXIT
set +e
zcat -f -- "$in" | awk -F'\t' -v OFS='\t' -v SRC="$in" '
function pick(names,   n, a, i) { n = split(names, a, " "); for (i = 1; i <= n; i++) if (a[i] in col) return col[a[i]]; return 0 }
/^##/ && !h { next }
!h {
    h = 1
    for (i = 1; i <= NF; i++) { c = $i; sub(/\r$/, "", c); if (!(c in col)) col[c] = i }
    ci = pick("CHR CHROM #CHROM chr chromosome Chromosome")
    pi = pick("POS GENPOS BP pos position Position base_pair_location")
    ii = pick("ID SNP MarkerID variant_id variant.id rsid RSID MarkerName SNPID")
    ri = pick("REF"); ai = pick("ALT"); how = "REF/ALT"
    if (!(ri && ai)) { ri = pick("ALLELE0"); ai = pick("ALLELE1"); how = "ALLELE0/ALLELE1 (ALLELE0 taken as the reference)" }
    if (!(ri && ai)) { ri = pick("Allele1"); ai = pick("Allele2"); how = "Allele1/Allele2 (SAIGE: Allele1 taken as the reference)" }
    if (!(ri && ai)) { ri = 0; ai = 0; how = "parsed from the ID (chr:pos:ref:alt)" }
    miss = ""
    if (!ci) miss = miss " chromosome (CHR / CHROM / #CHROM)"
    if (!pi) miss = miss " position (POS / GENPOS / BP)"
    if (!ri && !ii) miss = miss " alleles (REF+ALT, ALLELE0+ALLELE1 or Allele1+Allele2, or an ID of the form chr:pos:ref:alt)"
    if (miss != "") { printf "ERROR: sumstats_to_avinput: %s has no%s column; header: %s\n", SRC, miss, $0 > "/dev/stderr"; bad = 3; exit 3 }
    printf "sumstats_to_avinput: alleles: %s\n", how > "/dev/stderr"
    next
}
{
    chr = $ci; sub(/^chr/, "", chr); pos = $pi; id = (ii ? $ii : chr ":" pos)
    if (ri) { ref = $ri; alt = $ai }
    else {
        n = split(id, p, ":")
        if (n < 4) { noal++; next }
        ref = p[n - 1]; alt = p[n]
    }
    if (chr == "" || pos !~ /^[0-9]+$/ || ref == "" || alt == "" || ref == "NA" || alt == "NA") { skipped++; next }
    key = chr SUBSEP pos SUBSEP ref SUBSEP alt
    if (key in seen) { dup++; next }
    seen[key] = 1
    # convert2annovar style: remove the shared leading bases, then the empty side is "-"
    s = pos + 0; r = ref; a = alt
    while (length(r) > 0 && length(a) > 0 && substr(r, 1, 1) == substr(a, 1, 1) && (length(r) > 1 || length(a) > 1)) { r = substr(r, 2); a = substr(a, 2); s++ }
    if (r == "") { r = "-"; st = s - 1; en = s - 1 }            # insertion: after the last shared base
    else { if (a == "") a = "-"; st = s; en = s + length(r) - 1 }
    print chr, st, en, r, a, id
    nw++
}
END {
    if (bad) exit bad
    if (!h) { printf "ERROR: sumstats_to_avinput: %s has no header line\n", SRC > "/dev/stderr"; exit 4 }
    printf "sumstats_to_avinput: %d variants written, %d repeated rows (e.g. one per STRATUM) written once, %d rows without chromosome/position/alleles left out%s\n",
        nw, dup, skipped, (noal ? sprintf(", %d rows whose ID is not chr:pos:ref:alt left out", noal) : "") > "/dev/stderr"
    if (nw == 0) { printf "ERROR: sumstats_to_avinput: no variant could be written from %s\n", SRC > "/dev/stderr"; exit 5 }
}' > "$tmp"
rc=$?
set -e
if [[ $rc -ne 0 ]]; then exit "$rc"; fi
mv "$tmp" "$out"
trap - EXIT
