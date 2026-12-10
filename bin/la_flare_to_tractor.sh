#!/usr/bin/env bash
# ============================================================================
# la_flare_to_tractor.sh: the FLARE form of bin/la_to_tractor.sh, under its old name (CP-16)
# ============================================================================
#   bin/la_flare_to_tractor.sh <chrN.anc.vcf.gz> <flare_index_map.tsv> <out_prefix> [extractor]
# is
#   bin/la_to_tractor.sh flare <chrN.anc.vcf.gz> <flare_index_map.tsv> <out_prefix> [--extractor <extractor>]
# Since 9 Dec 2026 RFMix v2 is the default local-ancestry caller and FLARE an option; the bundle manifest's
# '# lai_method' says which one made a bundle, and slurm/submit_la_extract.sh calls bin/la_to_tractor.sh with it.
# This name is kept so commands written for FLARE keep working.
# ============================================================================
set -euo pipefail
VCF="${1:?usage: la_flare_to_tractor.sh <anc.vcf.gz> <flare_index_map.tsv> <out_prefix> [extractor]}"
MAP="${2:?index map required}"
OUT="${3:?output prefix required}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${4:-}" ]]; then
    exec bash "${HERE}/la_to_tractor.sh" flare "$VCF" "$MAP" "$OUT" --extractor "$4"
fi
exec bash "${HERE}/la_to_tractor.sh" flare "$VCF" "$MAP" "$OUT"
