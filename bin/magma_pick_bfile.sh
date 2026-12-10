#!/usr/bin/env bash
# ============================================================================
# magma_pick_bfile.sh: the PLINK LD reference MAGMA_GENE uses (prints its prefix, without .bed)
# ============================================================================
#   magma_pick_bfile.sh <staged magma_reference dir> <ancestry or ''>
#
# One .bed under the directory (searched recursively, links followed): that one. Several: the one named
# <ancestry>.bed (an LD reference must match the GWAS's ancestry). Otherwise exits 1, listing what is there.
# ============================================================================
set -euo pipefail
dir="${1:?usage: magma_pick_bfile.sh <dir> <ancestry>}"; anc="${2:-}"
mapfile -t beds < <(find -L "$dir" -name '*.bed' | sort)
if [[ ${#beds[@]} -eq 0 ]]; then
    echo "ERROR: MAGMA_GENE: no .bed file in magma_reference (params.magma_reference: a PLINK LD reference <prefix>.bed/.bim/.fam, or a directory of them named <ANCESTRY>.bed)" >&2
    exit 1
fi
if [[ ${#beds[@]} -eq 1 ]]; then echo "${beds[0]%.bed}"; exit 0; fi
for b in "${beds[@]}"; do
    if [[ -n "$anc" && "$(basename "$b" .bed)" == "$anc" ]]; then echo "${b%.bed}"; exit 0; fi
done
names=(); for b in "${beds[@]}"; do names+=("$(basename "$b")"); done
echo "ERROR: MAGMA_GENE: magma_reference holds ${#beds[@]} PLINK references (${names[*]}) and none is named '${anc:-<ancestry>}.bed' for this GWAS (ancestry '${anc}'): name each reference after its ancestry, or give a single .bed" >&2
exit 1
