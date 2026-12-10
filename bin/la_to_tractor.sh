#!/usr/bin/env bash
# ============================================================================
# la_to_tractor.sh: one chromosome's local-ancestry calls -> the adapter's Tractor files (CP-16)
# ============================================================================
#   bin/la_to_tractor.sh rfmix2 <chrN.phased.dose.vcf.gz> <chrN.msp.tsv> <out_prefix> [--sites <maf01.bim>] [--extractor <extract_tracts.py>]
#   bin/la_to_tractor.sh flare  <chrN.anc.vcf.gz> <flare_index_map.tsv> <out_prefix> [--extractor <extract_tracts_flare.py>]
#
# The bundle says which caller made its local ancestry (manifest '# lai_method': rfmix2, the default since
# 9 Dec 2026, or flare; absent = flare, a bundle made before then). Either way the output is the same:
#   <out_prefix>.hapcount.<LABEL>.txt.gz / <out_prefix>.dosage.<LABEL>.txt.gz, header CHROM POS ID REF ALT <IID...>:
# per ancestry, the haplotypes of that ancestry per sample (0-2) and the ALT alleles on them (0-2), counted from the
# PHASED HARD-CALL GT. Nothing here reads FORMAT/DS or FORMAT/HDS: the Tractor files, and so the Tractor-GENESIS
# adapter and Tractor-Mix that read them, need only phased GT plus the local ancestry.
#
# rfmix2: Tractor's own extract_tracts.py (Atkinson-Lab/Tractor 2860728, v1.2.0: --vcf and --msp take complete file
#   names, the msp read as plain text) on the bundle's phased dosage VCF and RFMix v2's chr<N>.msp.tsv, --num-ancs K.
#   K and which code is which label come from the msp's own line 1 ('#Subpopulation order/codes: AFR=0<TAB>...'),
#   never from alphabetical order. Before it, bin/la_rfmix2_msp.py precheck refuses what Tractor would get silently
#   wrong (it pairs VCF samples with msp columns by position and matches contigs as strings): another sample order,
#   another contig spelling, GT not first or not phased. With --sites (the bundle's maf01 .bim, as
#   slurm/submit_la_extract.sh passes it) the VCF is first restricted to those positions with bcftools
#   (docs/HANDOFF_CONTRACT.md: every test runs on the maf01 site set).
# flare: Tractor's extract_tracts_flare.py on FLARE's .anc.vcf.gz (GT plus AN1 / AN2), labels from the index map
#   (the panel file's order of first appearance, how FLARE numbers anc0..ancK-1). Unchanged from before 9 Dec.
# Then (both): index k -> label renaming and packaging, and bin/la_tractor_check.py: every file there, hapcounts sum
# to 2, 0 <= dosage <= hapcount, and the first 200 records recomputed from what the extraction read.
# rfmix2, last: how many of the VCF records given to Tractor are NOT in its files. Tractor v1.2.0 writes a site only
# when it lies in an msp window (spos <= POS < epos) or past the last one (taking the last window's calls); a site
# before the first window or between two windows (epos_i <= POS < spos_i+1, which includes the last SNP of every
# inner window, as RFMix's epos is that SNP itself) is skipped with one INFO line on stderr. The dosage VCF is
# imputed and so much denser than the SNPs RFMix ran on, so the gaps hold GWAS sites: the line 'Tractor files: N of M
# ... records dropped' says how many, split into before-first-window and between-windows. Reported, not refused
# (the owner decides whether the share is acceptable).
# bin/la_flare_to_tractor.sh is the flare form under its old name.
# ============================================================================
set -euo pipefail
USAGE="usage: la_to_tractor.sh rfmix2 <phased.vcf.gz> <chrN.msp.tsv> <out_prefix> [--sites <maf01.bim>] [--extractor PATH]
       la_to_tractor.sh flare  <anc.vcf.gz> <flare_index_map.tsv> <out_prefix> [--extractor PATH]"
METHOD="${1:?$USAGE}"; VCF="${2:?$USAGE}"; LAI="${3:?$USAGE}"; OUT="${4:?$USAGE}"; shift 4
SITES=""; EXTRACTOR=""
while [[ $# -gt 0 ]]; do case "$1" in
    --sites) [[ $# -ge 2 ]] || { echo "ERROR: --sites needs a .bim file" >&2; exit 2; }; SITES="$2"; shift 2 ;;
    --extractor) [[ $# -ge 2 ]] || { echo "ERROR: --extractor needs a path" >&2; exit 2; }; EXTRACTOR="$2"; shift 2 ;;
    *) echo "ERROR: unknown argument '$1'" >&2; echo "$USAGE" >&2; exit 2 ;;
esac; done
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

case "$METHOD" in
    rfmix2) SCRIPT=extract_tracts.py ;;
    flare)  SCRIPT=extract_tracts_flare.py
            [[ -z "$SITES" ]] || { echo "ERROR: --sites is for rfmix2 (FLARE's VCF holds the sites FLARE was run on)" >&2; exit 2; } ;;
    *) echo "ERROR: method '${METHOD}' is not rfmix2 or flare (the bundle manifest's '# lai_method')" >&2; exit 2 ;;
esac
[[ -n "$EXTRACTOR" ]] || EXTRACTOR="$(command -v "$SCRIPT" || true)"
[[ -s "$VCF" ]] || { echo "ERROR: ${VCF} is missing or empty" >&2; exit 1; }
[[ -s "$LAI" ]] || { echo "ERROR: ${LAI} is missing or empty" >&2; exit 1; }
[[ -n "$EXTRACTOR" && -f "$EXTRACTOR" ]] || { echo "ERROR: Tractor's ${SCRIPT} is not on PATH (the lai env: copy scripts/${SCRIPT} from Tractor commit 2860728 into <lai prefix>/bin, as docs/HPC_SITE.md says)" >&2; exit 1; }

WORK="$(mktemp -d "${TMPDIR:-/tmp}/la_extract.XXXXXX")"
trap 'rm -rf "${WORK:?}"' EXIT
mkdir -p "${WORK}/in" "${WORK}/out"

if [[ "$METHOD" == rfmix2 ]]; then
    MAP="${WORK}/index_map.tsv"
    python3 "${HERE}/la_rfmix2_msp.py" codes "$LAI" > "$MAP"
    python3 "${HERE}/la_rfmix2_msp.py" precheck --msp "$LAI" --vcf "$VCF"
    IN_VCF="$VCF"
    if [[ -n "$SITES" ]]; then
        [[ -s "$SITES" ]] || { echo "ERROR: --sites ${SITES} is missing or empty" >&2; exit 1; }
        command -v bcftools >/dev/null || { echo "ERROR: bcftools is not on PATH (the lai env carries it) and --sites needs it to restrict the VCF" >&2; exit 1; }
        CONTIG="$(awk -F'\t' '!/^#/ && NF {print $1; exit}' "$LAI")"
        # the .bim may spell the chromosome 22 or chr22; the targets use the VCF's (= the msp's) spelling
        awk -v c="$CONTIG" 'BEGIN { OFS = "\t"; cc = c; sub(/^chr/, "", cc) } { b = $1; sub(/^chr/, "", b); if (b == cc) print c, $4 }' "$SITES" \
            | sort -k2,2n -u > "${WORK}/targets.tsv"
        [[ -s "${WORK}/targets.tsv" ]] || { echo "ERROR: ${SITES} has no site on ${CONTIG}: nothing to extract on this chromosome" >&2; exit 1; }
        IN_VCF="${WORK}/in/$(basename "$VCF")"
        [[ "$IN_VCF" == *.gz ]] || IN_VCF="${IN_VCF}.gz"
        bcftools view -T "${WORK}/targets.tsv" -Oz -o "$IN_VCF" "$VCF"
        echo "Restricted ${VCF} to the $(wc -l < "${WORK}/targets.tsv") ${CONTIG} positions of ${SITES}"
    fi
else
    MAP="$LAI"
    IN_VCF="$VCF"
    head -1 "$MAP" | grep -qP '^anc_index\tlabel$' || { echo "ERROR: ${MAP}: header must be anc_index<TAB>label" >&2; exit 1; }
fi
K=$(( $(wc -l < "$MAP") - 1 ))
LABELS=(); while IFS=$'\t' read -r k lab; do LABELS[$k]="$lab"; done < <(tail -n +2 "$MAP")
[[ ${#LABELS[@]} -eq $K && $K -ge 1 ]] || { echo "ERROR: ${MAP}: anc_index must be 0..$((K - 1))" >&2; exit 1; }

echo "Extracting ${IN_VCF} (${METHOD}, K=${K}: ${LABELS[*]}) with ${EXTRACTOR}"
if [[ "$METHOD" == rfmix2 ]]; then
    python3 "$EXTRACTOR" --vcf "$IN_VCF" --msp "$LAI" --num-ancs "$K" --output-dir "${WORK}/out"
else
    python3 "$EXTRACTOR" --vcf "$IN_VCF" --num-ancs "$K" --output-dir "${WORK}/out"
fi

base="$(basename "$IN_VCF")"; base="${base%.gz}"; base="${base%.vcf}"
mkdir -p "$(dirname "$OUT")"
for k in $(seq 0 $((K - 1))); do
    for kind in hapcount dosage; do
        src=""
        for c in "${WORK}/out/${base}.anc${k}.${kind}.txt" "${WORK}/out/${base}.anc${k}.${kind}.txt.gz"; do [[ -s "$c" ]] && src="$c" && break; done
        [[ -n "$src" ]] || { echo "ERROR: the extraction wrote no ${kind} file for ancestry index ${k} (${LABELS[$k]}) in ${WORK}/out" >&2; ls "${WORK}/out" >&2; exit 1; }
        dst="${OUT}.${kind}.${LABELS[$k]}.txt.gz"
        if [[ "$src" == *.gz ]]; then cp "$src" "$dst"; else gzip -c "$src" > "$dst"; fi
        echo "  anc${k} ${kind} -> $(basename "$dst")"
    done
done
if [[ "$METHOD" == rfmix2 ]]; then
    python3 "${HERE}/la_tractor_check.py" --prefix "$OUT" --labels "$(IFS=,; echo "${LABELS[*]}")" --vcf "$IN_VCF" --msp "$LAI" --rows 200
    # VCF records given to Tractor vs rows it wrote, and where the missing ones lie against the msp windows
    N_IN="$(gzip -cd "$IN_VCF" | awk '!/^#/ {n++} END {print n + 0}')"
    N_OUT="$(gzip -cd "${OUT}.hapcount.${LABELS[0]}.txt.gz" | awk 'NR > 1 {n++} END {print n + 0}')"
    read -r N_BEFORE N_GAP N_PAST < <(gzip -cd "$IN_VCF" | awk -F'\t' -v msp="$LAI" '
        BEGIN { while ((getline l < msp) > 0) { if (l ~ /^#/) continue; split(l, e, "\t"); nw++; s[nw] = e[2] + 0; t[nw] = e[3] + 0 }
                close(msp); w = 1 }
        !/^#/ { p = $2 + 0
                if (nw == 0 || p < s[1]) { before++; next }
                while (w < nw && p >= t[w] && p >= s[w + 1]) w++
                if (p >= s[w] && p < t[w]) next
                if (w == nw) { past++; next }
                gap++ }
        END { print before + 0, gap + 0, past + 0 }')
    N_DROP=$(( N_IN - N_OUT ))
    echo "Tractor files: ${N_OUT} of ${N_IN} VCF records written; ${N_DROP} dropped (outside RFMix's msp windows: ${N_BEFORE} before the first window, ${N_GAP} between windows), ${N_PAST} past the last window kept with its calls"
    [[ $(( N_BEFORE + N_GAP )) -eq $N_DROP ]] \
        || echo "WARNING: ${N_DROP} records are missing from the Tractor files but the msp windows account for $(( N_BEFORE + N_GAP )); the extractor is not following Tractor v1.2.0's window rule (spos <= POS < epos), so check its version" >&2
else
    python3 "${HERE}/la_tractor_check.py" --prefix "$OUT" --labels "$(IFS=,; echo "${LABELS[*]}")" --vcf "$IN_VCF" --index_map "$MAP" --rows 200
fi
