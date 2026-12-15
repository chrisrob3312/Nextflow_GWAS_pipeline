#!/usr/bin/env bash
# ============================================================================
# run_table_annovar.sh: ANNOVAR table_annovar.pl on a FULL per-variant GWAS table (ANNOVAR_ANNOTATE)
# ============================================================================
#   run_table_annovar.sh --sumstats <table[.gz]> --humandb <dir> --buildver hg19|hg38 \
#       --protocols refGene,<db2>,... --operations g,<op2>,... --out-prefix <prefix> \
#       [--annovar-dir <dir with table_annovar.pl>] [-- <extra table_annovar.pl arguments>]
#
# - The avinput is built by column NAME (bin/sumstats_to_avinput.sh), never by position.
# - ONE -protocol with the comma-separated list and ONE -operation with the matching list (table_annovar.pl
#   takes each option once; a repeated -protocol keeps only the last). The two lists must be the same length
#   and every operation one of g, gx, r, f: the names come from the annovar_protocols / annovar_operations
#   parameters, never guessed here (database names differ by version and build).
# - Each protocol's database must be in --humandb (<buildver>_<protocol>.txt): a missing one is named before
#   ANNOVAR runs, with the annotate_variation.pl command that downloads it.
# - ANNOVAR's own output (<prefix>.<buildver>_multianno.txt, and .avinput) is kept as written: nothing here
#   filters it. table_annovar.pl's log is <prefix>.annovar.log.
# Exits non-zero with a message on every failure; nothing is skipped silently.
# ============================================================================
set -euo pipefail
die() { echo "ERROR: run_table_annovar: $*" >&2; exit 1; }
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

ss=""; db=""; build=""; prot=""; ops=""; prefix=""; adir=""; extra=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --sumstats) ss="$2"; shift 2 ;;
        --humandb) db="$2"; shift 2 ;;
        --buildver) build="$2"; shift 2 ;;
        --protocols) prot="$2"; shift 2 ;;
        --operations) ops="$2"; shift 2 ;;
        --out-prefix) prefix="$2"; shift 2 ;;
        --annovar-dir) adir="$2"; shift 2 ;;
        --) shift; extra=("$@"); break ;;
        *) die "unknown argument $1" ;;
    esac
done
for v in ss db build prot ops prefix; do [[ -n "${!v}" ]] || die "--${v/ss/sumstats} is required"; done
[[ "$build" == hg19 || "$build" == hg38 ]] || die "--buildver ${build}: use hg19 (GRCh37) or hg38 (GRCh38)"
[[ -d "$db" ]] || die "--humandb ${db} is not a directory (params.annovar_db: the ANNOVAR humandb directory)"

IFS=',' read -r -a P <<< "$prot"
IFS=',' read -r -a O <<< "$ops"
[[ ${#P[@]} -eq ${#O[@]} ]] || die "annovar_protocols has ${#P[@]} entries (${prot}) but annovar_operations has ${#O[@]} (${ops}): give one operation per protocol, in the same order (g = gene-based, r = region-based, f = filter-based, gx = gene-based with cross-reference)"
for i in "${!P[@]}"; do
    [[ -n "${P[$i]}" ]] || die "annovar_protocols '${prot}' has an empty entry"
    case "${O[$i]}" in g|gx|r|f) ;; *) die "annovar_operations entry '${O[$i]}' (for ${P[$i]}) is not one of g, gx, r, f" ;; esac
done
missing=()
for i in "${!P[@]}"; do
    p="${P[$i]}"
    if ! compgen -G "${db}/${build}_${p}.txt" >/dev/null && ! compgen -G "${db}/${build}_${p}*.txt" >/dev/null; then missing+=("$p"); fi
done
if [[ ${#missing[@]} -gt 0 ]]; then
    msg="these annovar_protocols have no database in ${db} (expected ${build}_<protocol>.txt):"
    for p in "${missing[@]}"; do msg+=$'\n'"  ${p}: annotate_variation.pl -buildver ${build} -downdb -webfrom annovar ${p} ${db}"; done
    die "$msg"
fi

[[ -n "$adir" ]] && export PATH="${adir}:${PATH}"
command -v table_annovar.pl >/dev/null 2>&1 || die "table_annovar.pl is not on PATH: ANNOVAR needs a licence and its own download (https://annovar.openbioinformatics.org); set params.annovar_dir to the directory that holds table_annovar.pl"

"${here}/sumstats_to_avinput.sh" "$ss" "${prefix}.avinput"

echo "run_table_annovar: -protocol ${prot} -operation ${ops} -buildver ${build}"
table_annovar.pl "${prefix}.avinput" "$db" \
    -buildver "$build" \
    -out "$prefix" \
    -protocol "$prot" \
    -operation "$ops" \
    -nastring . \
    -otherinfo \
    "${extra[@]}" 2>&1 | tee "${prefix}.annovar.log"
out="${prefix}.${build}_multianno.txt"
[[ -s "$out" ]] || die "table_annovar.pl wrote no ${out} (its log: ${prefix}.annovar.log)"
echo "run_table_annovar: ${out} ($(($(wc -l < "$out") - 1)) variants), unfiltered"
