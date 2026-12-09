#!/usr/bin/env bash
# Checks of bin/prepare_qtl_data.py (PREPARE_QTL_DATA / POOL_QTL_DATASETS) on toy tables. Needs python3 + pandas.
#   bash tests/test_prepare_qtl_data.sh <repo> <scratch dir>
set -uo pipefail
REPO="$(cd "${1:-.}" && pwd)"; W="${2:-$(mktemp -d)}"
pass=0; failn=0
ok()  { echo "  ok   $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL $1"; failn=$((failn + 1)); }
has() { grep -qF -- "$2" <<< "$1"; }
P="${REPO}/bin/prepare_qtl_data.py"
TD="${W}/prepqtl"; rm -rf "${TD:?}"; mkdir -p "$TD"
hdr() { python3 -I -c 'import pandas as pd, sys; print(",".join(pd.read_csv(sys.argv[1], sep="\t").columns))' "$1"; }

# GTEx-like table (gene_id, slope, slope_se, pval_nominal) and a second study on the same variant-gene pairs
printf 'variant_id\tchr\tpos\tref\talt\tgene_id\tslope\tslope_se\tpval_nominal\tmaf\n1:100:A:G\t1\t100\tA\tG\tENSG1\t0.5\t0.1\t1e-6\t0.2\n1:200:A:G\t1\t200\tA\tG\tENSG1\t0.2\t0.1\t1e-2\t0.3\n' > "${TD}/gtex.tsv"
printf 'SNP\tCHR\tPOS\tREF\tALT\tgene\tBETA\tSE\tP\n1:100:A:G\t1\t100\tA\tG\tENSG1\t-0.4\t0.1\t1e-9\n1:200:A:G\t1\t200\tA\tG\tENSG1\t0.1\t0.1\t0.5\n' > "${TD}/other.tsv"
out="$(python3 -I "$P" standardize --name GTEx --type eqtl --input "${TD}/gtex.tsv" --output "${TD}/GTEx.std.tsv.gz" 2>&1)"; rc=$?
h="$(hdr "${TD}/GTEx.std.tsv.gz")"
[[ $rc -eq 0 ]] && has ",$h," ",gene," && ! has ",$h," ",gene_id," && has ",$h," ",beta,se,pvalue," && has ",$h," ",dataset," \
    && ok "standardize: gene_id -> gene (the name run_colocalization.R reads), slope / slope_se / pval_nominal -> beta / se / pvalue, dataset label" || bad "standardize: rc=$rc $h $out"
python3 -I "$P" standardize --name Other --type eqtl --input "${TD}/other.tsv" --output "${TD}/Other.std.tsv.gz" >/dev/null 2>&1
out="$(python3 -I "$P" stack --type eqtl --names GTEx Other --inputs "${TD}/GTEx.std.tsv.gz" "${TD}/Other.std.tsv.gz" --output "${TD}/eqtl.by_dataset.tsv.gz" --stats "${TD}/eqtl.json" 2>&1)"; rc=$?
rows="$(python3 -I -c 'import pandas as pd, sys; d = pd.read_csv(sys.argv[1], sep="\t"); print(";".join(f"{a}:{b}:{c}" for a, b, c in zip(d.dataset, d.variant_id, d.beta)))' "${TD}/eqtl.by_dataset.tsv.gz")"
[[ $rc -eq 0 && "$rows" == "GTEx:1:100:A:G:0.5;GTEx:1:200:A:G:0.2;Other:1:100:A:G:-0.4;Other:1:200:A:G:0.1" ]] && has "$out" "not pooled" \
    && ok "stack: all 4 rows kept, each with its study label (the old pooling kept 2 rows, each from whichever study had the smaller p)" || bad "stack: rc=$rc rows=$rows $out"
grep -q '"duplicate_variant_gene_rows": 0' "${TD}/eqtl.json" && grep -q '"note": "not pooled' "${TD}/eqtl.json" && ok "stack stats: per-dataset counts, and the note that nothing is pooled" || bad "stats: $(cat "${TD}/eqtl.json")"

printf 'variant_id\tbeta\tse\n1:100:A:G\t0.1\t0.1\n' > "${TD}/nogene.tsv"
out="$(python3 -I "$P" standardize --name X --type eqtl --input "${TD}/nogene.tsv" --output "${TD}/X.tsv.gz" 2>&1)"; rc=$?
[[ $rc -eq 2 && ! -e "${TD}/X.tsv.gz" ]] && has "$out" "REFUSED: ${TD}/nogene.tsv (X): no gene column" \
    && ok "a table without a gene column: refused (exit 2), no output (was a warning and a table nothing could use)" || bad "no gene: rc=$rc $out"
printf 'gene\tbeta\tse\n' > "${TD}/empty.tsv"
out="$(python3 -I "$P" standardize --name E --type eqtl --input "${TD}/empty.tsv" --output "${TD}/E.tsv.gz" 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "neither a variant ID column nor chr + pos" && ok "no variant ID and no chr + pos: refused" || bad "no variant: rc=$rc $out"
out="$(python3 -I "$P" stack --type eqtl --names A --inputs "${TD}/missing.tsv.gz" --output "${TD}/y.tsv.gz" --stats "${TD}/y.json" 2>&1)"; rc=$?
[[ $rc -eq 1 && ! -e "${TD}/y.tsv.gz" ]] && has "$out" "REFUSED: cannot read ${TD}/missing.tsv.gz (A)" && ok "stack with an unreadable dataset: stops (was skipped with a warning)" || bad "unreadable: rc=$rc $out"

# bin/harmonize_qtl.R (the SLURM side's QTL harmonizer): studies are not merged; eQTLGen's effect allele
if Rscript -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    printf 'variant_id\tchr\tvariant_pos\tref\talt\tgene_id\tslope\tslope_se\tpval_nominal\tmaf\nchr1_100_A_G\t1\t100\tA\tG\tENSG1\t0.5\t0.1\t1e-6\t0.2\n' > "${TD}/g1.tsv"
    printf 'variant_id\tchr\tvariant_pos\tref\talt\tgene_id\tslope\tslope_se\tpval_nominal\tmaf\nchr1_100_A_G\t1\t100\tA\tG\tENSG1\t-0.3\t0.1\t1e-9\t0.2\n' > "${TD}/g2.tsv"
    printf 'path\tsource\ttissue\tancestry\tqtl_type\n%s\tStudyA\tblood\tEUR\teqtl\n%s\tStudyB\tblood\tAFR\teqtl\n' "${TD}/g1.tsv" "${TD}/g2.tsv" > "${TD}/manifest.tsv"
    out="$(cd "$TD" && Rscript "${REPO}/bin/harmonize_qtl.R" --manifest manifest.tsv --format gtex --output hq 2>&1)"; rc=$?
    rows="$(zcat "${TD}/hq.harmonized.tsv.gz" 2>/dev/null | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } { print $c["source"] ":" $c["beta"] }' | sort | paste -sd, -)"
    [[ $rc -eq 0 && "$rows" == "StudyA:0.5,StudyB:-0.3" ]] && ok "harmonize_qtl.R: the same variant-gene in two studies -> both rows kept (best_p kept only StudyB's)" || bad "harmonize dedup: rc=$rc rows=$rows $(tail -3 <<< "$out")"
    # --input <directory>: each file is its own study (source = its file name). 9 Dec 2026 review: every file took the
    # directory's name, so best_p kept study A's row only and dropped study B's opposite-sign effect as a "repeat"
    mkdir -p "${TD}/qdir"
    cp "${TD}/g1.tsv" "${TD}/qdir/studyA.tsv"; gzip -c "${TD}/g2.tsv" > "${TD}/qdir/studyB.tsv.gz"
    out="$(cd "$TD" && Rscript "${REPO}/bin/harmonize_qtl.R" --input qdir --format gtex --output hd 2>&1)"; rc=$?
    rows="$(zcat "${TD}/hd.harmonized.tsv.gz" 2>/dev/null | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } { print $c["source"] ":" $c["beta"] }' | sort | paste -sd, -)"
    [[ $rc -eq 0 && "$rows" == "studyA:0.5,studyB:-0.3" ]] && has "$out" "one study per file (source = file name): studyA, studyB" \
        && ok "harmonize_qtl.R --input <dir>: one study per file (source studyA / studyB), both rows of one variant-gene kept (was study B's dropped)" || bad "harmonize dir: rc=$rc rows=$rows $(tail -3 <<< "$out")"
    mkdir -p "${TD}/qdup"; cp "${TD}/g1.tsv" "${TD}/qdup/s.tsv"; gzip -c "${TD}/g2.tsv" > "${TD}/qdup/s.tsv.gz"
    out="$(cd "$TD" && Rscript "${REPO}/bin/harmonize_qtl.R" --input qdup --format gtex --output hdd 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "two files have one study name (s)" && ok "harmonize_qtl.R --input <dir> with s.tsv and s.tsv.gz: stops (one study name for two files)" || bad "harmonize dir dup: rc=$rc $(tail -2 <<< "$out")"
    printf 'SNP\tSNPChr\tSNPPos\tAssessedAllele\tOtherAllele\tGene\tZscore\tPvalue\tNrSamples\nrs1\t1\t100\tG\tA\tENSG1\t5\t1e-6\t25\n' > "${TD}/eqtlgen.tsv"
    out="$(cd "$TD" && Rscript "${REPO}/bin/harmonize_qtl.R" --input eqtlgen.tsv --format eqtlgen --output eg 2>&1)"; rc=$?
    al="$(zcat "${TD}/eg.harmonized.tsv.gz" 2>/dev/null | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } { print $c["ref"] ">" $c["alt"] " " $c["beta"] }')"
    [[ $rc -eq 0 && "$al" == "A>G 1" ]] && ok "eQTLGen: AssessedAllele (the Z-score's allele) is alt, the effect allele (it was ref); beta = Z / sqrt(N)" || bad "eqtlgen: rc=$rc '$al' $(tail -3 <<< "$out")"
    cut -f1-8 "${TD}/eqtlgen.tsv" > "${TD}/eqtlgen_non.tsv"
    out="$(cd "$TD" && Rscript "${REPO}/bin/harmonize_qtl.R" --input eqtlgen_non.tsv --format eqtlgen --output eg2 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "without its NrSamples column beta and se cannot be derived" && ok "eQTLGen without NrSamples: stops (the Z-score went out as beta, with no se column)" || bad "eqtlgen no N: rc=$rc $(tail -2 <<< "$out")"
else
    echo "  SKIP harmonize_qtl.R checks: R with data.table and optparse not available"
fi

echo "prepare_qtl_data passed ${pass}, failed ${failn}"
[[ $failn -eq 0 ]]
