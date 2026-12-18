#!/usr/bin/env bash
# End-to-end checks of bin/run_colocalization.R on toy tables, with toy stand-ins for the coloc and
# hyprcoloc R packages (installed into a scratch library; they mimic the shapes of coloc 5's return
# values: coloc.abf a named-vector summary, coloc.susie a data.table summary with one row per credible-set
# pair and SNP.PP.H4.row<k> columns, LD read from each dataset). Needs R with data.table, optparse.
#   bash tests/test_coloc_run.sh <repo> <scratch dir>
# Prints "  ok ..." / "  FAIL ..." per check, then "coloc_run passed N, failed M"; exits 1 on any failure.
set -uo pipefail
REPO="$(cd "${1:-.}" && pwd)"; W="${2:-$(mktemp -d)}"
pass=0; failn=0
ok()  { echo "  ok   $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL $1"; failn=$((failn + 1)); }
has() { grep -qF -- "$2" <<< "$1"; }
CO="${REPO}/bin/run_colocalization.R"
TD="${W}/coloc_run"; rm -rf "${TD:?}"; mkdir -p "${TD}/lib" "${TD}/pkg/coloc/R" "${TD}/pkg/hyprcoloc/R" "${TD}/qtl"

# ---- toy packages -------------------------------------------------------------------------------------
cat > "${TD}/pkg/coloc/DESCRIPTION" <<'EOF'
Package: coloc
Version: 0.0.1
Title: toy
Description: Toy stand-in for tests/test_coloc_run.sh; not the coloc package.
License: MIT
Author: test
Maintainer: test <t@example.org>
Imports: data.table
EOF
printf 'export(coloc.abf, coloc.susie)\nimport(data.table)\n' > "${TD}/pkg/coloc/NAMESPACE"
cat > "${TD}/pkg/coloc/R/coloc.R" <<'EOF'
chk <- function(d, i) {   # the parts of coloc's check_dataset the pipeline must satisfy
    if (length(d$snp) != length(d$beta) || length(d$beta) != length(d$varbeta)) stop("dataset", i, ": snp / beta / varbeta lengths differ")
    if (anyDuplicated(d$snp)) stop("dataset", i, ": duplicated snps")
    if (d$type == "quant" && is.null(d$sdY) && (is.null(d$MAF) || is.null(d$N))) stop("dataset", i, ": must give sdY for type quant, or MAF and N")
    if (!is.null(d$MAF) && anyNA(d$MAF)) stop("dataset", i, ": MAF has NA")
}
coloc.abf <- function(dataset1, dataset2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5) {
    chk(dataset1, 1); chk(dataset2, 2)
    f <- Sys.getenv("TOY_MAF_DUMP"); if (nzchar(f)) cat(sprintf("%s\t%s\t%s\n", dataset1$snp, format(dataset1$MAF), format(dataset2$MAF)), file = f, sep = "", append = TRUE)
    z <- (dataset1$beta^2 / dataset1$varbeta); w <- z / sum(z)
    list(summary = c(nsnps = length(dataset1$snp), PP.H0.abf = 0.01, PP.H1.abf = 0.02, PP.H2.abf = 0.03, PP.H3.abf = 0.04, PP.H4.abf = 0.9),
         results = data.frame(snp = dataset1$snp, V.df1 = dataset1$varbeta, SNP.PP.H4 = w), priors = c(p1 = p1, p2 = p2, p12 = p12))
}
coloc.susie <- function(dataset1, dataset2, back_calculate_lbf = FALSE, susie.args = list(), ...) {
    for (i in 1:2) { d <- list(dataset1, dataset2)[[i]]; chk(d, i)
        if (is.null(d$LD)) stop("dataset", i, ": LD required")
        if (!identical(rownames(d$LD), d$snp)) stop("dataset", i, ": LD dimnames do not match snp") }
    f <- Sys.getenv("TOY_LD_DUMP"); if (nzchar(f)) saveRDS(dataset1$LD, f)
    if (nzchar(Sys.getenv("TOY_NO_CS"))) return(list(summary = NULL, results = NULL))
    n <- length(dataset1$snp)
    list(summary = data.table::data.table(nsnps = n, hit1 = dataset1$snp[1:2], hit2 = dataset1$snp[c(1, 3)], PP.H0.abf = 0, PP.H1.abf = 0,
                                          PP.H2.abf = 0, PP.H3.abf = c(0.3, 0.05), PP.H4.abf = c(0.7, 0.95), idx1 = 1:2, idx2 = 1:2),
         results = data.table::data.table(snp = dataset1$snp, SNP.PP.H4.row1 = rep(1 / n, n), SNP.PP.H4.row2 = c(1, rep(0, n - 1))))
}
EOF
cat > "${TD}/pkg/hyprcoloc/DESCRIPTION" <<'EOF'
Package: hyprcoloc
Version: 0.0.1
Title: toy
Description: Toy stand-in for tests/test_coloc_run.sh; not the hyprcoloc package.
License: MIT
Author: test
Maintainer: test <t@example.org>
EOF
printf 'export(hyprcoloc)\n' > "${TD}/pkg/hyprcoloc/NAMESPACE"
cat > "${TD}/pkg/hyprcoloc/R/h.R" <<'EOF'
hyprcoloc <- function(effect.est, effect.se, trait.names, snp.id, ...) {
    f <- Sys.getenv("TOY_HYPR_DUMP"); if (nzchar(f)) write.table(cbind(snp = snp.id, effect.est), f, sep = "\t", quote = FALSE, row.names = FALSE)
    list(results = data.frame(iteration = 1, traits = paste(trait.names, collapse = ", "), posterior_prob = 0.9, regional_prob = 0.95,
                              candidate_snp = snp.id[1], posterior_explained_by_snp = 0.5, dropped_trait = NA))
}
EOF
for p in coloc hyprcoloc; do
    R CMD INSTALL -l "${TD}/lib" "${TD}/pkg/${p}" > "${TD}/install_${p}.log" 2>&1 || { echo "  FAIL R CMD INSTALL of the toy ${p}: $(tail -3 "${TD}/install_${p}.log")"; exit 1; }
done

# ---- toy tables ---------------------------------------------------------------------------------------
# GWAS in the pipeline's layout (CHR POS ID REF ALT BETA SE P MAF), 30 variants at 1:1000..1:30000
{ printf 'CHR\tPOS\tID\tREF\tALT\tBETA\tSE\tP\tMAF\n'
  for i in $(seq 1 30); do printf '1\t%d\trs%d\tA\tG\t0.%02d\t0.05\t0.01\t0.2\n' $((i * 1000)) "$i" "$i"; done; } > "${TD}/gwas.tsv"
# eQTL as PREPARE_QTL_DATA wrote it until 9 Dec: gene in gene_id. G1 in two studies (S1 and S2) on rs1..rs12; in S2
# the alleles are swapped (ref G, alt A) with the same |beta|; G2 (S1) on 5 variants only; S1/G1 has its lead at rs3
{ printf 'variant_id\tchr\tpos\tref\talt\tgene_id\tbeta\tse\tpvalue\tmaf\tdataset\n'
  for i in $(seq 1 12); do p=$([[ $i -eq 3 ]] && echo 1e-9 || echo 1e-4)
      printf 'chr1:%d:A:G\t1\t%d\tA\tG\tG1\t0.3\t0.05\t%s\t0.2\tS1\n' $((i * 1000)) $((i * 1000)) "$p"
      printf 'chr1:%d:G:A\t1\t%d\tG\tA\tG1\t-0.3\t0.05\t%s\t0.2\tS2\n' $((i * 1000)) $((i * 1000)) "$p"; done
  for i in $(seq 20 24); do printf 'chr1:%d:A:G\t1\t%d\tA\tG\tG2\t0.3\t0.05\t1e-4\t0.2\tS1\n' $((i * 1000)) $((i * 1000)); done; } | gzip > "${TD}/qtl/eqtl.harmonized.tsv.gz"
# sQTL for G1 (one study), rows in reverse order, alleles swapped: HyPrColoc must line it up by SNP and sign
{ printf 'variant_id\tchr\tpos\tref\talt\tgene\tbeta\tse\tpvalue\tmaf\tdataset\n'
  for i in $(seq 12 -1 1); do printf 'chr1:%d:G:A\t1\t%d\tG\tA\tG1\t-0.%02d\t0.05\t1e-4\t0.2\tSQ\n' $((i * 1000)) $((i * 1000)) "$i"; done; } | gzip > "${TD}/qtl/sqtl.harmonized.tsv.gz"
# LD over rs1..rs30 (identity: the toy coloc.susie only checks the names)
Rscript -e 'ids <- paste0("rs", 1:30); m <- diag(30); dimnames(m) <- list(ids, ids); saveRDS(m, commandArgs(TRUE)[1])' "${TD}/ld.rds"

co() { (cd "$TD" && R_LIBS="${TD}/lib" Rscript "$CO" --gwas gwas.tsv --qtl_dir qtl --gwas_n 1000 --qtl_n 500 --output_prefix out "$@" 2>&1); }
col() { awk -F'\t' -v c="$2" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == c) k = i; next } { print $k }' "$1"; }

# 1. gene_id is read as the gene; each study is its own test; too few shared variants -> skipped table
out="$(co --qtl_types eqtl --methods coloc_susie)"; rc=$?
[[ $rc -eq 0 && "$(col "${TD}/out.coloc_susie.tsv" gene | sort | paste -sd, -)" == "G1,G1" && "$(col "${TD}/out.coloc_susie.tsv" dataset | sort | paste -sd, -)" == "S1,S2" ]] \
    && ok "QTL gene column gene_id (PREPARE_QTL_DATA's name): G1 tested, once per study (S1, S2), not pooled" || bad "gene_id / per study: rc=$rc $(tail -5 <<< "$out")"
[[ "$(tail -n +2 "${TD}/out.coloc_skipped.tsv" | cut -f1-4,7 | paste -sd'|' -)" == $'coloc_susie\teqtl\tS1\tG2\tfewer than 10 shared variants (5)' ]] \
    && ok "G2 (5 shared variants): listed in out.coloc_skipped.tsv with its reason, not dropped silently" || bad "skipped: $(cat "${TD}/out.coloc_skipped.tsv")"
[[ "$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "n_beta_sign_flipped") k = i; next } { print $2 "/" $3 "=" $k }' "${TD}/out.coloc_variant_match.tsv" | sort | paste -sd, -)" == "S1/G1=0,S1/G2=0,S2/G1=12" ]] \
    && has "$out" "Variant matching (alleles): 29 QTL rows, 29 shared, 12 beta signs flipped" \
    && ok "variant matching per gene written: S2's 12 swapped-allele rows flipped (and counted), log line with totals" || bad "match table: $(cat "${TD}/out.coloc_variant_match.tsv") $(grep 'Variant matching' <<< "$out")"
[[ "$(tail -n +2 "${TD}/out.coloc_susie.snp_pp.tsv" | wc -l)" -eq 24 && "$(head -1 "${TD}/out.coloc_susie.snp_pp.tsv")" == $'qtl_type\tgene\tdataset\tmethod\tcs_row\tsnp\tSNP.PP.H4' ]] \
    && ok "per-SNP SNP.PP.H4 for every SNP of every tested gene (24 rows: 2 tests x 12 SNPs)" || bad "snp_pp: $(head -3 "${TD}/out.coloc_susie.snp_pp.tsv")"
[[ "$(col "${TD}/out.coloc_susie.tsv" method | sort -u)" == "coloc.abf (no LD matrix)" ]] && ok "method column says coloc.abf (no LD matrix)" || bad "method: $(col "${TD}/out.coloc_susie.tsv" method)"

# 2. LD given: coloc.susie gets LD inside each dataset, its data.table summary is read, every pair row is kept
out="$(co --qtl_types eqtl --methods coloc_susie --ld ld.rds)"; rc=$?
[[ $rc -eq 0 && "$(tail -n +2 "${TD}/out.coloc_susie.cs_pairs.tsv" | wc -l)" -eq 4 && "$(col "${TD}/out.coloc_susie.tsv" PP4 | sort -u)" == "0.95" ]] \
    && [[ "$(col "${TD}/out.coloc_susie.tsv" best_cs_row | sort -u)" == 2 && "$(col "${TD}/out.coloc_susie.tsv" method | sort -u)" == "coloc.susie" ]] \
    && ok "coloc.susie (data.table summary, 2 credible-set pairs): all 4 pair rows in cs_pairs.tsv; gene row = the max-PP4 pair (0.95, row 2)" \
    || bad "susie: rc=$rc $(tail -4 <<< "$out") $(cat "${TD}/out.coloc_susie.tsv" 2>/dev/null)"
[[ "$(tail -n +2 "${TD}/out.coloc_susie.snp_pp.tsv" | wc -l)" -eq 48 && "$(col "${TD}/out.coloc_susie.snp_pp.tsv" cs_row | sort -u | paste -sd, -)" == "1,2" ]] \
    && ok "coloc.susie per-SNP posteriors: SNP.PP.H4.row1/row2 in long form (48 rows, cs_row 1 and 2)" || bad "susie snp_pp: $(head -3 "${TD}/out.coloc_susie.snp_pp.tsv")"
out="$(TOY_NO_CS=1 co --qtl_types eqtl --methods coloc_susie --ld ld.rds)"; rc=$?
[[ $rc -eq 0 && "$(col "${TD}/out.coloc_susie.tsv" method | sort -u)" == "coloc.abf (coloc.susie: no credible set)" ]] \
    && ok "coloc.susie finds no credible set: coloc.abf on the same SNPs, labelled so in the method column" || bad "no cs: rc=$rc $(tail -3 <<< "$out")"

# 3. nothing testable: exit 0, coloc_susie.tsv header only, and the log says why
out="$(co --qtl_types eqtl --methods coloc_susie --min_shared_snps 50)"; rc=$?
[[ $rc -eq 0 && "$(wc -l < "${TD}/out.coloc_susie.tsv")" -eq 1 && "$(head -1 "${TD}/out.coloc_susie.tsv" | cut -f1-3)" == $'qtl_type\tgene\tdataset' ]] \
    && has "$out" "coloc per gene (max-PP4 pair):" && has "$out" "header only: 0 test(s) run, none with a result; why each gene was not tested is in out.coloc_skipped.tsv" \
    && [[ "$(tail -n +2 "${TD}/out.coloc_skipped.tsv" | wc -l)" -eq 3 ]] \
    && ok "no gene testable: out.coloc_susie.tsv written header-only (the Nextflow output is not optional), 3 skips listed, log line" || bad "empty: rc=$rc $(tail -6 <<< "$out")"

# 4. SMR (--methods smr, formerly OPERA's R fallback): per study, lead variant aligned (S2's swapped alleles do not flip the SMR sign)
out="$(co --qtl_types eqtl --methods smr)"; rc=$?
s1="$(awk -F'\t' 'NR > 1 && $3 == "S1" && $1 == "G1" { print $4, $7, $13 }' "${TD}/out.smr.tsv")"
s2="$(awk -F'\t' 'NR > 1 && $3 == "S2" && $1 == "G1" { print $4, $7, $13 }' "${TD}/out.smr.tsv")"
[[ $rc -eq 0 && "$s1" == "chr1:3000:A:G 12 0.1" && "$s2" == "chr1:3000:G:A 12 0.1" ]] \
    && ok "SMR: per study, lead at rs3, 12 QTL rows of G1 (not every row of the file), same smr_beta for S1 and S2 (S2's alleles swapped, sign aligned)" \
    || bad "smr: rc=$rc S1='$s1' S2='$s2' $(tail -4 <<< "$out")"
[[ "$(awk -F'\t' '$1 == "smr"' "${TD}/out.coloc_skipped.tsv" | wc -l)" -eq 0 ]] && has "$out" "Testing 2 genes across 1 QTL types" \
    && ok "SMR: G2 tested too (its lead is in the GWAS); the Testing line names 2 genes" || bad "smr genes: $(grep Testing <<< "$out")"
# 4b. SMR instrument threshold (--smr_peqtl, 5e-8 = SMR's --peqtl-smr default): G1's lead (QTL p 1e-9) is an instrument,
#     G2's (1e-4) is not: its row is kept, with no FDR and never significant; the FDR is over instrumented rows only
inst() { awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next } { print $h["gene"] "/" $h["dataset"] "|" $h["instrument_ok"] "|" $h["fdr_within_qtl"] "|" $h["significant"] }' "${TD}/out.smr.tsv" | sort | paste -sd' ' -; }
v="$(inst)"
[[ "$v" == "G1/S1|TRUE|0.550492482749823|FALSE G1/S2|TRUE|0.550492482749823|FALSE G2/S1|FALSE||FALSE" ]] && has "$out" "with an instrument (QTL p < 5e-08 ): 2" \
    && ok "SMR: a lead QTL variant at p >= 5e-8 (G2, 1e-4) is no instrument: kept, no FDR, never significant; FDR over G1's two rows only" \
    || bad "smr instrument: '$v' $(grep 'pairs tested' <<< "$out")"
out="$(co --qtl_types eqtl --methods smr --smr_peqtl 1e-3)"; rc=$?
[[ $rc -eq 0 && "$(inst)" == *"G2/S1|TRUE|"* ]] && ok "SMR: --smr_peqtl 1e-3 makes G2's lead (1e-4) an instrument" || bad "smr_peqtl: rc=$rc $(inst)"
out="$(co --qtl_types eqtl --methods smr --smr_peqtl 0)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "--smr_peqtl must be in (0, 1]" && ok "SMR: --smr_peqtl 0 refused" || bad "smr_peqtl 0: rc=$rc $(tail -2 <<< "$out")"

# 5. HyPrColoc: traits lined up by SNP and allele (sQTL rows reversed and swapped)
out="$(TOY_HYPR_DUMP="${TD}/hypr.tsv" co --qtl_types eqtl,sqtl --methods coloc_susie,hyprcoloc --tier2_threshold 0.5)"; rc=$?
row="$(awk -F'\t' 'NR > 1 && $1 == "rs5"' "${TD}/hypr.tsv" 2>/dev/null)"
[[ $rc -eq 0 && -s "${TD}/out.hyprcoloc.tsv" && "$(head -1 "${TD}/hypr.tsv")" == $'snp\tGWAS\teqtl:S1\teqtl:S2\tsqtl:SQ' && "$row" == $'rs5\t0.05\t0.3\t0.3\t0.05' ]] \
    && ok "HyPrColoc on G1: GWAS + eqtl:S1 + eqtl:S2 + sqtl:SQ, each column matched by SNP and allele (rs5: 0.05, 0.3, 0.3, 0.05)" \
    || bad "hyprcoloc: rc=$rc row='$row' head='$(head -1 "${TD}/hypr.tsv" 2>/dev/null)' $(tail -4 <<< "$out")"
[[ "$(col "${TD}/out.hyprcoloc.tsv" gene | paste -sd, -)" == G1 ]] && ok "HyPrColoc tested G1 only (the candidate), not every gene" || bad "hypr genes: $(cat "${TD}/out.hyprcoloc.tsv")"

# 6. --drop_ambiguous is stated in the log; an ID-only match with LD is refused
out="$(co --qtl_types eqtl --methods coloc_susie --drop_ambiguous)"
has "$out" "Strand-ambiguous (A/T, C/G) variants are DROPPED (--drop_ambiguous)" && ok "--drop_ambiguous: the log says so" || bad "drop_ambiguous log"
cut -f3,6,7 "${TD}/gwas.tsv" | sed '1s/ID/SNP/' > "${TD}/gwas_noalleles.tsv"
out="$(co --gwas gwas_noalleles.tsv --qtl_types eqtl --methods coloc_susie --ld ld.rds)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "coloc.susie with LD uses the beta signs, and the alleles of" && ok "GWAS without alleles + LD: refused (the sign could not be aligned)" || bad "id+ld: rc=$rc $(tail -2 <<< "$out")"
out="$(co --qtl_types eqtl --methods coloc_susie --qtl_n NA)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "coloc needs, for the QTL (a quantitative trait), --qtl_sdy or else a sample size with a MAF column: qtl/eqtl.harmonized.tsv.gz has no n column and --qtl_n is not given" && ok "no --qtl_n, no n column, no --qtl_sdy: refused, naming the file (coloc's check_dataset fails on every gene otherwise)" || bad "qtl_n: rc=$rc $(tail -2 <<< "$out")"

mkdir -p "${TD}/qtln"; zcat "${TD}/qtl/eqtl.harmonized.tsv.gz" | awk -F'\t' -v OFS='\t' 'NR == 1 { print $0, "n"; next } { print $0, ($11 == "S1" ? 700 : 300) }' | gzip > "${TD}/qtln/eqtl.harmonized.tsv.gz"
out="$(co --qtl_dir qtln --qtl_types eqtl --methods coloc_susie --qtl_n NA)"; rc=$?
[[ $rc -eq 0 && "$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "qtl_n_used") k = i; next } { print $3 "=" $k }' "${TD}/out.coloc_susie.tsv" | sort | paste -sd, -)" == "S1=700,S2=300" ]] \
    && ok "the QTL table's n column gives each study its own N (S1 700, S2 300; no --qtl_n needed)" || bad "per-study n: rc=$rc $(tail -3 <<< "$out")"

# ---- review 9 Dec 2026 -------------------------------------------------------------------------------
# 7. The default engine's own header: REGENIE (CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ ... BETA SE LOG10P).
#    GENPOS used not to be read as the position, so matching fell back to ID only, alleles unchecked.
#    Here the IDs are the QTL's chr:pos:ref:alt of S1, so an ID-only match would find S1 and miss S2
{ printf 'CHROM\tGENPOS\tID\tALLELE0\tALLELE1\tA1FREQ\tINFO\tN\tTEST\tBETA\tSE\tCHISQ\tLOG10P\tEXTRA\n'
  for i in $(seq 1 30); do printf '1\t%d\tchr1:%d:A:G\tA\tG\t0.9\t1\t1000\tADD\t0.%02d\t0.05\t4\t2\tNA\n' $((i * 1000)) $((i * 1000)) "$i"; done; } > "${TD}/gwas_regenie.tsv"
out="$(co --gwas gwas_regenie.tsv --qtl_types eqtl --methods smr)"; rc=$?
ac() { awk -F'\t' -v d="$1" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "alleles_checked") k = i; next } $3 == d && $1 == "G1" { print $13, $k }' "${TD}/out.smr.tsv"; }
s1="$(ac S1)"; s2="$(ac S2)"
[[ $rc -eq 0 && "$s1" == "0.1 TRUE" && "$s2" == "0.1 TRUE" ]] && has "$out" "Variant matching (alleles): 29 QTL rows, 29 shared, 12 beta signs flipped" \
    && ok "REGENIE GWAS (GENPOS, ALLELE0/ALLELE1): allele mode, S2's swapped alleles aligned in the SMR fallback (smr_beta 0.1 for both, alleles_checked TRUE)" \
    || bad "regenie: rc=$rc S1='$s1' S2='$s2' $(grep 'Variant matching' <<< "$out")"
# 8. Each dataset its own MAF: REGENIE A1FREQ 0.9 (MAF 0.1) for the GWAS, the QTL's maf 0.2 for the QTL
rm -f "${TD}/maf.tsv"
out="$(TOY_MAF_DUMP="${TD}/maf.tsv" co --gwas gwas_regenie.tsv --qtl_types eqtl --methods coloc_susie)"; rc=$?
[[ $rc -eq 0 && -s "${TD}/maf.tsv" && "$(cut -f2,3 "${TD}/maf.tsv" | sort -u | paste -sd, -)" == $'0.1\t0.2' ]] \
    && ok "coloc gets the GWAS's own MAF (0.1, from A1FREQ) for dataset 1 and the QTL's (0.2) for dataset 2 (was the QTL's for both)" \
    || bad "maf: rc=$rc $(sort -u "${TD}/maf.tsv" 2>/dev/null | head -3) $(tail -3 <<< "$out")"
[[ "$(col "${TD}/out.coloc_susie.tsv" n_maf_gwas_from_qtl | sort -u)" == 0 ]] && ! has "$out" "had no GWAS MAF" \
    && ok "no MAF borrowed: n_maf_gwas_from_qtl 0, no NOTE line" || bad "maf borrow 0: $(col "${TD}/out.coloc_susie.tsv" n_maf_gwas_from_qtl)"
cut -f1-5,7-14 "${TD}/gwas_regenie.tsv" > "${TD}/gwas_regenie_nofreq.tsv"
rm -f "${TD}/maf.tsv"
out="$(TOY_MAF_DUMP="${TD}/maf.tsv" co --gwas gwas_regenie_nofreq.tsv --qtl_types eqtl --methods coloc_susie)"; rc=$?
[[ $rc -eq 0 && "$(col "${TD}/out.coloc_susie.tsv" n_maf_gwas_from_qtl | sort -u)" == 12 ]] \
    && has "$out" "NOTE: 24 tested variant(s) had no GWAS MAF: coloc got the QTL's MAF for the GWAS there" \
    && ok "GWAS without a frequency column: the QTL's MAF used for the GWAS, counted per gene (12) and said in the log" \
    || bad "maf borrow: rc=$rc $(col "${TD}/out.coloc_susie.tsv" n_maf_gwas_from_qtl) $(grep NOTE <<< "$out")"
# 9. ID-only match (GWAS without alleles): SMR rows say alleles_checked FALSE, and the log says the sign is not checked
cut -f3,10,11 "${TD}/gwas_regenie.tsv" | sed '1s/ID/SNP/' > "${TD}/gwas_ids_only.tsv"     # IDs = S1's variant_id, no alleles
rm -f "${TD}/out.smr.tsv"
out="$(co --gwas gwas_ids_only.tsv --qtl_types eqtl --methods smr)"; rc=$?
[[ $rc -eq 0 && "$(col "${TD}/out.smr.tsv" alleles_checked | sort -u)" == FALSE && "$(col "${TD}/out.smr.tsv" match_status | sort -u)" == id_only ]] \
    && has "$out" "WARNING: SMR rows of eqtl say alleles_checked = FALSE" \
    && ok "ID-only match: every SMR row says alleles_checked FALSE, with a WARNING (smr_p is sign-free; smr_beta's direction is not)" \
    || bad "id smr: rc=$rc $(head -2 "${TD}/out.smr.tsv") $(grep WARNING <<< "$out")"
# 10. HyPrColoc's table names its QTL types, and COLOC_COMBINE puts its row with the gene's other methods
out="$(co --qtl_types eqtl,sqtl --methods coloc_susie,hyprcoloc,smr --tier2_threshold 0.5)"; rc=$?
[[ $rc -eq 0 && "$(col "${TD}/out.hyprcoloc.tsv" qtl_type)" == "eqtl;sqtl" && "$(col "${TD}/out.hyprcoloc.tsv" alleles_checked)" == TRUE ]] \
    && ok "HyPrColoc table: qtl_type eqtl;sqtl (every QTL type in the trait set), alleles_checked TRUE" \
    || bad "hypr qtl_type: rc=$rc $(head -2 "${TD}/out.hyprcoloc.tsv" 2>/dev/null) $(tail -3 <<< "$out")"
mkdir -p "${TD}/comb/results"; rm -f "${TD}"/comb/results/*
for k in coloc_susie hyprcoloc smr; do cp "${TD}/out.${k}.tsv" "${TD}/comb/results/os.EUR.os.${k}.tsv"; done
python3 -I "${REPO}/tests/nf_script_extract.py" "${REPO}/modules/local/colocalization/main.nf" COLOC_COMBINE "${TD}/comb/combine.R" \
    prefix=os task.process=COLOC_COMBINE meta.trait=os
cout="$(cd "${TD}/comb" && Rscript combine.R 2>&1)"; rc=$?
g1e="$(awk -F'\t' 'NR > 1 && $1 == "G1" && $2 == "eqtl" { print $3 "|" $4 "|" $NF }' "${TD}/comb/os.coloc_consensus.tsv" 2>/dev/null)"
g1s="$(awk -F'\t' 'NR > 1 && $1 == "G1" && $2 == "sqtl" { print $3 "|" $4 }' "${TD}/comb/os.coloc_consensus.tsv" 2>/dev/null)"
na="$(awk -F'\t' 'NR > 1 && ($2 == "" || $2 == "NA")' "${TD}/comb/os.coloc_consensus.tsv" 2>/dev/null | wc -l)"
[[ $rc -eq 0 && "$g1e" == "3|coloc_susie;hyprcoloc;smr|high" && "$g1s" == "3|coloc_susie;hyprcoloc;smr" && "$na" -eq 0 ]] \
    && ok "COLOC_COMBINE: G1's HyPrColoc row counts under eqtl and sqtl, with coloc_susie and smr (3 methods, high); no NA qtl_type row" \
    || bad "combine: rc=$rc eqtl='$g1e' sqtl='$g1s' na=$na $(tail -3 <<< "$cout")"
[[ "$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "method") m = i; if (!m) exit; next } $m == "hyprcoloc"' "${TD}/comb/os.coloc_combined.tsv" | wc -l)" -eq 1 ]] \
    && ok "COLOC_COMBINE: the combined table keeps HyPrColoc's raw row once (eqtl;sqtl), split only for the consensus" || bad "combined hypr rows"
[[ "$(col "${TD}/comb/os.coloc_combined.tsv" method_detail | grep -c 'coloc.abf (no LD matrix)')" -ge 1 ]] \
    && ok "COLOC_COMBINE: coloc_susie.tsv's own method column kept as method_detail; method is the label (coloc_susie), so n_methods counts methods, not coloc variants" \
    || bad "method_detail: $(head -1 "${TD}/comb/os.coloc_combined.tsv")"

# ---- review 2, 9 Dec 2026 -----------------------------------------------------------------------------
# 11. LD as bin/calculate_cohort_ld.R --format coloc now writes it (signed r, chr / pos / ref / alt; its own
#     chr:pos:ref:alt names, which are not the GWAS's rsIDs): matched by position and alleles, coloc.susie runs.
#     Variant 1:2000 is stored ref G / alt A (the GWAS's A/G swapped), r(1:1000, 1:2000) = 0.5 -> -0.5 for the GWAS
Rscript -e 'a <- commandArgs(TRUE); n <- 30; R <- diag(n); R[1, 2] <- R[2, 1] <- 0.5; ref <- rep("A", n); alt <- rep("G", n); ref[2] <- "G"; alt[2] <- "A"
    k <- paste("1", (1:n) * 1000, ref, alt, sep = ":"); dimnames(R) <- list(k, k)
    saveRDS(list(LD = R, value = "r", snps = 1:n, chr = rep("1", n), pos = (1:n) * 1000L, ref = ref, alt = alt, n = 100), a[1])
    saveRDS(list(LD = unname(R^2), snps = 1:n, pos = (1:n) * 1000L, n = 100), a[2])
    R5 <- R[1:5, 1:5]; saveRDS(list(LD = R5, value = "r", chr = rep("1", 5), pos = (1:5) * 1000L, ref = ref[1:5], alt = alt[1:5]), a[3])' \
    "${TD}/cohort_ld.rds" "${TD}/cohort_ld_old.rds" "${TD}/cohort_ld_5.rds"
rm -f "${TD}/ld_dump.rds"
out="$(TOY_LD_DUMP="${TD}/ld_dump.rds" co --qtl_types eqtl --methods coloc_susie --ld cohort_ld.rds)"; rc=$?
r12="$(Rscript -e 'L <- readRDS(commandArgs(TRUE)[1]); cat(L["rs1", "rs2"], identical(rownames(L), paste0("rs", 1:12)))' "${TD}/ld_dump.rds" 2>&1)"
[[ $rc -eq 0 && "$(col "${TD}/out.coloc_susie.tsv" method | sort -u)" == "coloc.susie" && "$r12" == "-0.5 TRUE" ]] \
    && has "$out" "matched by: chr:pos and alleles (signs oriented to the GWAS effect allele)" \
    && ok "cohort LD (calculate_cohort_ld.R --format coloc): matched by chr:pos + alleles, coloc.susie runs; r(rs1, rs2) = -0.5 (LD alleles swapped, sign oriented to the GWAS)" \
    || bad "cohort LD: rc=$rc r12='$r12' $(col "${TD}/out.coloc_susie.tsv" method | sort -u) $(tail -3 <<< "$out")"
# 12. what calculate_cohort_ld.R wrote before (r^2, no names, snps = SeqArray indices): refused with how to remake it
out="$(co --qtl_types eqtl --methods coloc_susie --ld cohort_ld_old.rds)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "SeqArray variant.id indices" && has "$out" "calculate_cohort_ld.R --format coloc" \
    && ok "old cohort LD RDS: stops, naming why and how to remake it (it used to match nothing and send every gene to coloc.abf, silently)" || bad "old LD: rc=$rc $(tail -2 <<< "$out")"
# 13. LD covering 5 of the 12 tested variants: coloc.abf, and the log says so per gene and in total
out="$(co --qtl_types eqtl --methods coloc_susie --ld cohort_ld_5.rds)"; rc=$?
[[ $rc -eq 0 && "$(col "${TD}/out.coloc_susie.tsv" method | sort -u)" == "coloc.abf (only 5 of 12 SNPs in the LD matrix)" ]] \
    && has "$out" "coloc.susie -> coloc.abf for G1 ( S1 ): only 5 of 12 tested variants in the LD matrix (--min_shared_snps 10)" \
    && has "$out" "LD given, but coloc.abf instead of coloc.susie for 2 of 2 test(s)" \
    && ok "too few variants in the LD: coloc.abf, a log line per gene and a count (was only the method string)" || bad "ld fallback: rc=$rc $(grep -i 'coloc.abf\|LD given' <<< "$out" | head -4)"
# 14. COLOC_COMBINE: coloc_susie.tsv rows whose own method strings differ (coloc.abf, and coloc.abf with why) are one method
rm -f "${TD}"/comb/results/*
printf 'qtl_type\tgene\tdataset\tmethod\tPP4\ncis\tGX\tS1\tcoloc.abf\t0.9\n' > "${TD}/comb/results/os.EUR.os.coloc_susie.tsv"
printf 'qtl_type\tgene\tdataset\tmethod\tPP4\ncis\tGX\tS1\tcoloc.abf (only 3 of 40 SNPs in the LD matrix)\t0.85\n' > "${TD}/comb/results/os.AFR.os.coloc_susie.tsv"
cout="$(cd "${TD}/comb" && Rscript combine.R 2>&1)"; rc=$?
gx="$(awk -F'\t' 'NR > 1 && $1 == "GX" { print $3 "|" $4 "|" $6 "|" $NF }' "${TD}/comb/os.coloc_consensus.tsv" 2>/dev/null)"
mc="$(awk -F'\t' 'NR > 1 { print $1 }' "${TD}/comb/os.method_comparison.tsv" 2>/dev/null | sort -u | paste -sd, -)"
[[ $rc -eq 0 && "$gx" == "1|coloc_susie|AFR;EUR|medium" && "$mc" == "coloc_susie" ]] \
    && ok "COLOC_COMBINE: one gene in two strata, coloc.abf with and without full LD -> n_methods 1 (coloc_susie), not high on coloc alone; method_comparison by label" \
    || bad "combine methods: rc=$rc gx='$gx' mc='$mc' $(tail -3 <<< "$cout")"

# ---- 18 Dec 2026: SMR / OPERA split, ancestry selection -------------------------------------------
# 15. --methods opera without the OPERA program: stops before any work, nothing written as OPERA's
rm -f "${TD}/out.opera.tsv"
for e in bed bim fam; do : > "${TD}/ldref.${e}"; done
out="$(cd "$TD" && PATH="$(dirname "$(command -v Rscript)"):/usr/bin:/bin" OPERA_BIN= R_LIBS="${TD}/lib" Rscript "$CO" --gwas gwas.tsv --qtl_dir qtl --gwas_n 1000 --qtl_n 500 \
       --output_prefix out --qtl_types eqtl --methods opera --geno ldref 2>&1)"; rc=$?
[[ $rc -ne 0 && ! -e "${TD}/out.opera.tsv" ]] && has "$out" "the OPERA program is not available" && has "$out" "nothing is run in its place" \
    && ok "--methods opera, no OPERA binary: stops (fail closed), no out.opera.tsv; no R stand-in" || bad "opera no binary: rc=$rc $(tail -3 <<< "$out")"
out="$(co --qtl_types eqtl --methods opera)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "--methods opera needs --geno" && ok "--methods opera without --geno (the stratum's LD reference): stops" || bad "opera no geno: rc=$rc $(tail -2 <<< "$out")"
out="$(co --qtl_types eqtl --methods smr --opera_fdr 0.05)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "--opera_fdr was removed" && ok "--opera_fdr (the old R stand-in's FDR): refused with what replaced it" || bad "opera_fdr: rc=$rc $(tail -2 <<< "$out")"
# 16. --qtl_selection (SELECT_QTL_BY_ANCESTRY's table): only its datasets are tested; an empty one stops
printf 'stratum\tqtl_group\tdataset\tqtl_type\trole\tsource\nAFR\tAFR\tS2\teqtl\tprimary\tpooling_strategy.AFR.primary\n' > "${TD}/sel.tsv"
out="$(co --qtl_types eqtl --methods smr --qtl_selection sel.tsv)"; rc=$?
[[ $rc -eq 0 && "$(col "${TD}/out.smr.tsv" dataset | sort -u | paste -sd, -)" == S2 ]] && has "$out" "--qtl_selection keeps 1 of 2 dataset(s) of this type" \
    && ok "--qtl_selection: only the stratum's selected dataset (S2) is tested, and the log counts it" || bad "selection: rc=$rc $(col "${TD}/out.smr.tsv" dataset | sort -u) $(grep -i selection <<< "$out")"
printf 'stratum\tqtl_group\tdataset\tqtl_type\trole\tsource\n' > "${TD}/sel0.tsv"
out="$(co --qtl_types eqtl --methods smr --qtl_selection sel0.tsv)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "selects no QTL dataset" && ok "--qtl_selection with no row: stops (nothing to test is not a pass)" || bad "selection empty: rc=$rc $(tail -2 <<< "$out")"
# 17. COLOC_COMBINE reads OPERA's own table (ppa; a 2-exposure row G1;G2 / eqtl;sqtl counts under both pairs)
#     and does not read OPERA's pairwise <prefix>.opera.smr.tsv as the R SMR test
rm -f "${TD}"/comb/results/*
printf 'qtl_type\tgene\tdataset\tmethod\tPP4\neqtl\tG1\tS1\tcoloc.abf\t0.9\n' > "${TD}/comb/results/os.AFR.os.coloc_susie.tsv"
printf 'chr\tgwas_snp\tgwas_bp\tn_exposures\tgene\tqtl_type\tdataset\tprobe_ids\tprobe_bp\tppa\tp_heidi\tsource\treported_by_opera\tthresholds\n1\trs1\t100\t2\tG1;G2\teqtl;sqtl\tS1;SQ\tS1__G1;SQ__G2\t150;450\t0.95\t0.3\tx_2_expos_assoc.ppa\tTRUE\tPPA >= 0.9\n' > "${TD}/comb/results/os.AFR.os.opera.tsv"
printf 'probeID\tdataset\tqtl_type\tgene\tsmr_p\nS1__G9\tS1\teqtl\tG9\t1e-9\n' > "${TD}/comb/results/os.AFR.os.opera.smr.tsv"
cout="$(cd "${TD}/comb" && Rscript combine.R 2>&1)"; rc=$?
g1="$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next } $1 == "G1" && $2 == "eqtl" { print $h["methods"] "|" $h["max_opera_ppa"] "|" $h["confidence"] }' "${TD}/comb/os.coloc_consensus.tsv" 2>/dev/null)"
g2="$(awk -F'\t' 'NR > 1 && $1 == "G2" { print $2 "|" $4 }' "${TD}/comb/os.coloc_consensus.tsv" 2>/dev/null)"
g9="$(awk -F'\t' 'NR > 1 && $1 == "G9"' "${TD}/comb/os.coloc_consensus.tsv" 2>/dev/null | wc -l)"
[[ $rc -eq 0 && "$g1" == "coloc_susie;opera|0.95|high" && "$g2" == "sqtl|opera" && "$g9" -eq 0 ]] \
    && ok "COLOC_COMBINE: OPERA's 2-exposure row splits into G1/eqtl (with coloc_susie: high, max_opera_ppa 0.95) and G2/sqtl; OPERA's own .opera.smr.tsv not read as SMR" \
    || bad "combine opera: rc=$rc g1='$g1' g2='$g2' g9=$g9 $(tail -3 <<< "$cout")"
# 18. COLOC_COMBINE and SMR: only SMR's own call (significant = BH FDR over instrumented rows) counts, never a raw
#     smr_p < 0.05, and SMR (no HEIDI) never makes a gene high on its own, even with a second method that tested it
rm -f "${TD}"/comb/results/*
printf 'qtl_type\tgene\tdataset\tmethod\tPP4\neqtl\tGA\tS1\tcoloc.abf\t0.1\neqtl\tGB\tS1\tcoloc.abf\t0.1\neqtl\tGC\tS1\tcoloc.abf\t0.9\neqtl\tGD\tS1\tcoloc.abf\t0.1\n' \
    > "${TD}/comb/results/os.AFR.os.coloc_susie.tsv"
printf 'gene\tqtl_type\tdataset\tqtl_pvalue\tsmr_p\tinstrument_ok\tfdr_within_qtl\tsignificant\n' > "${TD}/comb/results/os.AFR.os.smr.tsv"
printf 'GA\teqtl\tS1\t1e-12\t1e-6\tTRUE\t1e-5\tTRUE\nGB\teqtl\tS1\t1e-12\t0.01\tTRUE\t0.2\tFALSE\nGC\teqtl\tS1\t1e-12\t0.5\tTRUE\t0.6\tFALSE\nGD\teqtl\tS1\t1e-4\t1e-6\tFALSE\t\tFALSE\n' \
    >> "${TD}/comb/results/os.AFR.os.smr.tsv"
cout="$(cd "${TD}/comb" && Rscript combine.R 2>&1)"; rc=$?
cf() { awk -F'\t' -v g="$1" 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next } $1 == g { print $h["n_methods"] "|" $h["smr_significant"] "|" $h["confidence"] }' "${TD}/comb/os.coloc_consensus.tsv" 2>/dev/null; }
nsig="$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next } $h["method"] == "smr" { print $h["n_significant"] }' "${TD}/comb/os.method_comparison.tsv" 2>/dev/null)"
[[ $rc -eq 0 && "$(cf GA)" == "2|TRUE|medium" && "$(cf GB)" == "2|FALSE|low" && "$(cf GC)" == "2|FALSE|high" && "$(cf GD)" == "2|FALSE|low" && "$nsig" == 1 ]] \
    && ok "COLOC_COMBINE: SMR significant alone -> medium, not high (GA); raw smr_p 0.01 not significant -> low (GB); coloc PP4 0.9 -> high (GC); no instrument -> low (GD); method_comparison counts 1 SMR" \
    || bad "combine smr: rc=$rc GA=$(cf GA) GB=$(cf GB) GC=$(cf GC) GD=$(cf GD) nsig='$nsig' $(tail -3 <<< "$cout")"
printf 'gene\tqtl_type\tdataset\tsmr_p\nGA\teqtl\tS1\t1e-9\n' > "${TD}/comb/results/os.AFR.os.smr.tsv"
cout="$(cd "${TD}/comb" && Rscript combine.R 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(cf GA)" == "2|FALSE|low" ]] && has "$cout" "has no significant / instrument_ok column" \
    && ok "COLOC_COMBINE: an SMR table without significant / instrument_ok (older run) counts as not significant, with a WARNING" \
    || bad "combine old smr: rc=$rc GA=$(cf GA) $(tail -3 <<< "$cout")"

echo "coloc_run passed ${pass}, failed ${failn}"
[[ $failn -eq 0 ]]
