#!/usr/bin/env bash
# Runs the inline R of COLOC_DIVERGENCE_ANALYSIS and COLOC_ANCESTRY_HEATMAP (modules/local/coloc_divergence)
# on toy coloc_susie.tsv tables as bin/run_colocalization.R writes them. Needs R with dplyr, tidyr, ggplot2,
# patchwork, pheatmap; skips (exit 0, says so) without them.
#   bash tests/test_coloc_divergence.sh <repo> <scratch dir>
set -uo pipefail
REPO="$(cd "${1:-.}" && pwd)"; W="${2:-$(mktemp -d)}"
pass=0; failn=0
ok()  { echo "  ok   $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL $1"; failn=$((failn + 1)); }
has() { grep -qF -- "$2" <<< "$1"; }
if ! Rscript -e 'quit(status = !all(sapply(c("dplyr", "tidyr", "ggplot2", "patchwork", "pheatmap"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    echo "  SKIP coloc divergence: R packages dplyr / tidyr / ggplot2 / patchwork / pheatmap not all installed"; echo "coloc_divergence passed 0, failed 0"; exit 0
fi
M="${REPO}/modules/local/coloc_divergence/main.nf"
TD="${W}/coloc_div"; rm -rf "${TD:?}"; mkdir -p "$TD"
H=$'qtl_type\tgene\tdataset\tmethod\tn_snps\tqtl_n_used\tn_cs_pairs\tbest_cs_row\tPP0\tPP1\tPP2\tPP3\tPP4\tcolocalizes'
row() { printf '%s\t%s\t%s\tcoloc.abf (no LD matrix)\t20\t500\t1\t1\t0\t0\t0\t0.1\t%s\tTRUE\n' "$@"; }
# prefixes as COLOC_RUN names them: <id>.<ancestry>.<trait>; G1 colocalizes in EUR, AFR and META (shared);
# G2 in AFR only (divergent); sQTL cluster id with ':' (G3) in META only; G1 in another eQTL study only in EUR
{ echo "$H"; row eqtl G1 S1 0.95; row eqtl G1 S2 0.90; row eqtl G2 S1 0.2; } > "${TD}/os.EUR.os.coloc_susie.tsv"
{ echo "$H"; row eqtl G1 S1 0.92; row eqtl G2 S1 0.88; } > "${TD}/os.AFR.os.coloc_susie.tsv"
{ echo "$H"; row eqtl G1 S1 0.97; row sqtl 'chr1:100:200:clu_1' SQ 0.91; } > "${TD}/os.META.os.coloc_susie.tsv"
echo "$H" > "${TD}/os.AMR.os.coloc_susie.tsv"     # no gene tested in AMR: header only

python3 -I "${REPO}/tests/nf_script_extract.py" "$M" COLOC_DIVERGENCE_ANALYSIS "${TD}/div.R" \
    "ancestry_coloc_files=os.EUR.os.coloc_susie.tsv os.AFR.os.coloc_susie.tsv os.AMR.os.coloc_susie.tsv" \
    meta_coloc_file=os.META.os.coloc_susie.tsv trait=os pp4_thresh=0.8 task.process=COLOC_DIVERGENCE_ANALYSIS
out="$(cd "$TD" && Rscript div.R 2>&1)"; rc=$?
shared="$(awk -F'\t' 'NR > 1 { print $2 "/" $3 "/" $4 "=" $6 }' "${TD}/os.shared_coloc.tsv" 2>/dev/null | paste -sd, -)"
[[ $rc -eq 0 && "$shared" == "G1/eqtl/S1=AFR,EUR" ]] \
    && ok "PP4 column read (was PP.H4.abf only, so every file was dropped): G1/eqtl/S1 shared by AFR and EUR, ancestry from the file name" \
    || bad "shared: rc=$rc '$shared' $(tail -5 <<< "$out")"
div="$(awk -F'\t' 'NR > 1 { print $2 "/" $4 "=" $6 }' "${TD}/os.divergent_coloc.tsv" | sort | paste -sd, -)"
[[ "$div" == "G1/S2=EUR,G2/S1=AFR" ]] && ok "divergent: each QTL study its own locus (G1/S2 EUR only; G2/S1 AFR only)" || bad "divergent: '$div'"
mo="$(awk -F'\t' 'NR > 1 { print $2 }' "${TD}/os.meta_only_coloc.tsv")"
[[ "$mo" == "chr1:100:200:clu_1" ]] && ok "meta-only: an sQTL cluster id with ':' kept whole (the locus separator is '|')" || bad "meta only: '$mo'"
printf 'qtl_type\tgene\tPP0\n' > "${TD}/os.BAD.os.coloc_susie.tsv"
python3 -I "${REPO}/tests/nf_script_extract.py" "$M" COLOC_DIVERGENCE_ANALYSIS "${TD}/div2.R" \
    "ancestry_coloc_files=os.EUR.os.coloc_susie.tsv os.BAD.os.coloc_susie.tsv" meta_coloc_file=os.META.os.coloc_susie.tsv trait=os2 pp4_thresh=0.8 task.process=X
out="$(cd "$TD" && Rscript div2.R 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "os.BAD.os.coloc_susie.tsv: no PP4 / PP.H4.abf column" && ok "a coloc table without PP4: the task stops naming it (was dropped silently)" || bad "bad file: rc=$rc $(tail -3 <<< "$out")"

python3 -I "${REPO}/tests/nf_script_extract.py" "$M" COLOC_ANCESTRY_HEATMAP "${TD}/hm.R" \
    "coloc_files=os.EUR.os.coloc_susie.tsv os.AFR.os.coloc_susie.tsv os.META.os.coloc_susie.tsv" trait=os task.process=COLOC_ANCESTRY_HEATMAP
out="$(cd "$TD" && Rscript hm.R 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(head -1 "${TD}/os.coloc_pp4_matrix.tsv")" == $'AFR\tEUR\tMETA' && "$(grep -c '^G1|eqtl|S1' "${TD}/os.coloc_pp4_matrix.tsv")" -eq 1 ]] \
    && ok "heatmap matrix: columns AFR / EUR / META from the file names, rows gene|qtl_type|dataset" || bad "heatmap: rc=$rc $(head -3 "${TD}/os.coloc_pp4_matrix.tsv" 2>/dev/null) $(tail -3 <<< "$out")"
python3 -I "${REPO}/tests/nf_script_extract.py" "$M" COLOC_ANCESTRY_HEATMAP "${TD}/hm2.R" coloc_files=os.AMR.os.coloc_susie.tsv trait=empty task.process=X
out="$(cd "$TD" && Rscript hm2.R 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(cat "${TD}/empty.coloc_pp4_matrix.tsv")" == locus ]] && has "$out" "No gene was tested in any of 1 coloc table(s)" \
    && ok "heatmap with no gene tested: header-only matrix and a log line" || bad "heatmap empty: rc=$rc $(tail -3 <<< "$out")"

echo "coloc_divergence passed ${pass}, failed ${failn}"
[[ $failn -eq 0 ]]
