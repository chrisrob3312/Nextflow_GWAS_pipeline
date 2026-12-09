#!/usr/bin/env bash
# ============================================================================
# test_followup_annot_ldsc_plots.sh: the post-GWAS follow-up stages ANNOVAR, MAGMA, LDSC, plots and the filter
# ============================================================================
# Toy inputs only, no cluster, no ANNOVAR / MAGMA / LDSC / Nextflow: the tools that are not installed are
# replaced by stubs, and the code the pipeline wraps around them (bin/ helpers, the Groovy in lib/) is run
# directly. The Groovy checks run when Java and a Groovy jar are there (GROOVY_JAR=/path/groovy-3.x.jar), and
# say they were skipped otherwise.
#
#   tests/test_followup_annot_ldsc_plots.sh [work_dir]      exit 0 only if every check passed
# ============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${HERE}/.." && pwd)"
W="${1:-$(mktemp -d)}"; mkdir -p "$W"; W="$(cd "$W" && pwd)"
B="${REPO}/bin"
pass=0; failn=0
ok()      { echo "  ok   $1"; pass=$((pass + 1)); }
bad()     { echo "  FAIL $1"; failn=$((failn + 1)); }
section() { echo ""; echo "== $*"; }
has()     { grep -qF -- "$2" <<< "$1"; }

# --- toy tables ----------------------------------------------------------------
T="${W}/toy"; rm -rf "${T:?}"; mkdir -p "$T"
# Tractor-GENESIS from the SLURM path: STRATUM first, so CHR is column 2 and the alleles 4-5 (positions 1-5 are wrong)
printf '## covariates=sex,PC1\n## model=binary\nSTRATUM\tCHR\tPOS\tID\tREF\tALT\tN\tSTAT_JOINT\tDF_JOINT\tP_JOINT\tBETA_EUR\tP_EUR\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\n' > "${T}/tractor2.tsv"
printf 'EUR\tchr1\t1000\trs1\tA\tG\t300\t5\t2\t0.01\t0.1\t0.02\t0.1\t0.05\t0.03\nAFR\tchr1\t1000\trs1\tA\tG\t200\t4\t2\t0.02\t0.2\t0.03\t0.2\t0.05\t0.04\n' >> "${T}/tractor2.tsv"
gzip -c "${T}/tractor2.tsv" > "${T}/tractor2.tsv.gz"
# one-stratum Tractor table (the Nextflow route: no STRATUM column)
printf '## covariates=sex\nCHR\tPOS\tID\tREF\tALT\tN\tP_JOINT\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\n1\t1000\trs1\tA\tG\t300\t0.01\t0.1\t0.05\t0.03\n2\t500\t2:500:CT:C\tCT\tC\t300\t0.5\t0.1\t0.05\t0.6\n' | gzip > "${T}/tractor1.tsv.gz"
# REGENIE with a "##" line, LOG10P, an insertion
printf '## covariates=sex,PC1\nCHROM\tGENPOS\tID\tALLELE0\tALLELE1\tA1FREQ\tINFO\tN\tTEST\tBETA\tSE\tCHISQ\tLOG10P\n' > "${T}/regenie.tsv"
printf '1\t100\trs10\tC\tT\t0.2\t0.95\t900\tADD\t0.1\t0.05\t4\t2\n3\t300\trs30\tG\tGTT\t0.3\t0.99\t900\tADD\t-0.2\t0.05\t16\t4.5\n' >> "${T}/regenie.tsv"
# SAIGE: Allele1 is the reference, Allele2 the effect allele
printf 'CHR\tPOS\tMarkerID\tAllele1\tAllele2\tAC_Allele2\tAF_Allele2\tN\tBETA\tSE\tTstat\tvar\tp.value\n1\t5\trs5\tC\tT\t3\t0.1\t200\t0.2\t0.1\t1\t1\t0.05\n' > "${T}/saige.tsv"
# BOLT: no sample-size column
printf 'SNP\tCHR\tBP\tALLELE1\tALLELE0\tA1FREQ\tBETA\tSE\tP_BOLT_LMM\nrs7\t1\t700\tA\tG\t0.3\t0.1\t0.1\t0.01\n' > "${T}/bolt.tsv"
# GENESIS: no allele columns, chr:pos:ref:alt IDs
printf 'variant.id\tchr\tpos\tn.obs\tScore.pval\n1:5:A:G\t1\t5\t100\t0.1\n' > "${T}/genesis.tsv"

# ============================================================================
section "ANNOVAR input: the avinput is built by column NAME (bin/sumstats_to_avinput.sh)"
A="${B}/sumstats_to_avinput.sh"
out="$("$A" "${T}/tractor2.tsv.gz" "${T}/t2.avinput" 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(cat "${T}/t2.avinput")" == $'1\t1000\t1000\tA\tG\trs1' ]] && has "$out" "1 repeated rows" \
    && ok "Tractor table starting with STRATUM: chr/pos/ref/alt by name (not positions 1-5), the variant written once for its 2 strata" \
    || bad "tractor avinput: rc=$rc $out | $(cat "${T}/t2.avinput" 2>&1)"
out="$("$A" "${T}/regenie.tsv" "${T}/r.avinput" 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(cat "${T}/r.avinput")" == $'1\t100\t100\tC\tT\trs10\n3\t300\t300\t-\tTT\trs30' ]] \
    && ok "REGENIE (## line skipped, CHROM/GENPOS/ALLELE0/ALLELE1): an insertion G>GTT written as ANNOVAR does (- / TT, start = end = 300)" \
    || bad "regenie avinput: rc=$rc $out | $(cat "${T}/r.avinput" 2>&1)"
"$A" "${T}/tractor1.tsv.gz" "${T}/t1.avinput" >/dev/null 2>&1
[[ "$(sed -n 2p "${T}/t1.avinput")" == $'2\t501\t501\tT\t-\t2:500:CT:C' ]] && ok "a deletion CT>C: start 501, ref T, alt -" || bad "deletion: $(cat "${T}/t1.avinput")"
"$A" "${T}/genesis.tsv" "${T}/g.avinput" >/dev/null 2>&1
[[ "$(cat "${T}/g.avinput")" == $'1\t5\t5\tA\tG\t1:5:A:G' ]] && ok "GENESIS (no allele columns): alleles from the chr:pos:ref:alt ID" || bad "genesis avinput: $(cat "${T}/g.avinput" 2>&1)"
printf 'CHR\tBP\tP\n1\t5\t0.1\n' > "${T}/noallele.tsv"
out="$("$A" "${T}/noallele.tsv" "${T}/n.avinput" 2>&1)"; rc=$?
[[ $rc -ne 0 && ! -e "${T}/n.avinput" ]] && has "$out" "has no alleles" && ok "no allele columns and no chr:pos:ref:alt IDs: refused (exit $rc), nothing written" || bad "noallele: rc=$rc $out"

# ============================================================================
section "ANNOVAR command: one -protocol list, the matching -operation list, databases from parameters (bin/run_table_annovar.sh)"
FAKE="${W}/fakebin"; rm -rf "${FAKE:?}"; mkdir -p "$FAKE"
cat > "${FAKE}/table_annovar.pl" <<'EOF'
#!/usr/bin/env bash
# stub: records its arguments, writes the multianno table the real one writes
printf '%s\n' "$@" > "${FAKE_ANNOVAR_ARGS:?}"
out=""; build=""; prev=""; for a in "$@"; do [[ "$prev" == -out ]] && out="$a"; [[ "$prev" == -buildver ]] && build="$a"; prev="$a"; done
printf 'Chr\tStart\tEnd\tRef\tAlt\tFunc.refGene\tOtherinfo1\n' > "${out}.${build}_multianno.txt"
awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,$5,"intergenic",$6}' "$1" >> "${out}.${build}_multianno.txt"
EOF
chmod +x "${FAKE}/table_annovar.pl"
DB="${W}/humandb"; rm -rf "${DB:?}"; mkdir -p "$DB"; : > "${DB}/hg38_refGene.txt"; : > "${DB}/hg38_mydb.txt"
R="${B}/run_table_annovar.sh"
export FAKE_ANNOVAR_ARGS="${W}/annovar.args"
out="$(cd "$T" && "$R" --sumstats tractor2.tsv.gz --humandb "$DB" --buildver hg38 --protocols refGene,mydb --operations g,f --out-prefix an --annovar-dir "$FAKE" 2>&1)"; rc=$?
args="$(paste -sd' ' "$FAKE_ANNOVAR_ARGS" 2>/dev/null)"
[[ $rc -eq 0 && "$(grep -c '^-protocol$' "$FAKE_ANNOVAR_ARGS")" -eq 1 ]] && has "$args" "-protocol refGene,mydb -operation g,f" && has "$args" "-otherinfo" \
    && [[ -s "${T}/an.hg38_multianno.txt" && "$(wc -l < "${T}/an.hg38_multianno.txt")" -eq 2 ]] \
    && ok "table_annovar.pl gets ONE -protocol refGene,mydb and -operation g,f; its multianno table kept as written" || bad "annovar args: rc=$rc [$args] $out"
out="$("$R" --sumstats "${T}/regenie.tsv" --humandb "$DB" --buildver hg38 --protocols refGene,mydb --operations g --out-prefix "${T}/x" --annovar-dir "$FAKE" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "annovar_protocols has 2 entries" && ok "2 protocols, 1 operation: refused before ANNOVAR runs" || bad "op count: rc=$rc $out"
out="$("$R" --sumstats "${T}/regenie.tsv" --humandb "$DB" --buildver hg38 --protocols refGene,clinvar_x --operations g,f --out-prefix "${T}/x" --annovar-dir "$FAKE" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "clinvar_x: annotate_variation.pl -buildver hg38 -downdb -webfrom annovar clinvar_x" && ok "a protocol with no database in humandb: named, with its download command" || bad "missing db: rc=$rc $out"
out="$(env PATH=/usr/bin:/bin "$R" --sumstats "${T}/regenie.tsv" --humandb "$DB" --buildver hg38 --protocols refGene --operations g --out-prefix "${T}/x" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "table_annovar.pl is not on PATH" && has "$out" "params.annovar_dir" && ok "no table_annovar.pl: refused, saying to set annovar_dir" || bad "no annovar: rc=$rc $out"
M="${REPO}/modules/local/enhanced_annotation/main.nf"
! grep -q 'collect { "-protocol $it" }' "$M" && grep -q 'run_table_annovar.sh' "$M" && ! grep -q "'gnomad', 'clinvar', 'cadd'" "${REPO}/subworkflows/functional/main.nf" \
    && ok "ANNOVAR_ANNOTATE: no repeated -protocol, no hard-coded gnomad/clinvar/cadd names (annovar_protocols / annovar_operations)" || bad "annovar module still builds -protocol per database"

# ============================================================================
section "MAGMA: sample size from the table or a parameter, never a silent default (bin/magma_inputs.R)"
if command -v Rscript >/dev/null 2>&1 && Rscript -e 'quit(status = !requireNamespace("data.table", quietly = TRUE))' >/dev/null 2>&1; then
    MI="${B}/magma_inputs.R"
    out="$(cd "$T" && Rscript "$MI" --sumstats regenie.tsv --out mg_reg 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(cat "${T}/mg_reg.magma_n.txt")" == "ncol=N" && "$(head -1 "${T}/mg_reg.pval.txt")" == $'SNP\tP\tN' && "$(wc -l < "${T}/mg_reg.snploc.txt")" -eq 2 ]] \
        && ok "REGENIE (N column, LOG10P): ncol=N, P = 10^-LOG10P per SNP" || bad "magma regenie: rc=$rc $out"
    out="$(cd "$T" && Rscript "$MI" --sumstats bolt.tsv --out mg_bolt 2>&1)"; rc=$?
    [[ $rc -ne 0 && ! -e "${T}/mg_bolt.magma_n.txt" ]] && has "$out" "params.magma_n" && ok "no N column, no N given: refused (exit $rc), naming params.magma_n; no N=1000" || bad "magma no N: rc=$rc $out"
    out="$(cd "$T" && Rscript "$MI" --sumstats bolt.tsv --out mg_bolt --n 1234 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(cat "${T}/mg_bolt.magma_n.txt")" == "N=1234" ]] && ok "no N column, --n 1234: N=1234" || bad "magma --n: rc=$rc $out"
    out="$(cd "$T" && Rscript "$MI" --sumstats tractor2.tsv.gz --out mg_t2 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "holds 2 strata" && ok "a table with 2 strata: refused (MAGMA takes one P per SNP)" || bad "magma strata: rc=$rc $out"
    rm -f "${T}"/mg_t1.*
    out="$(cd "$T" && Rscript "$MI" --sumstats tractor1.tsv.gz --out mg_t1 2>&1)"; rc=$?
    [[ $rc -ne 0 && ! -e "${T}/mg_t1.pval.txt" ]] && has "$out" "open owner decision" && has "$out" "params.magma_p_col" \
        && ok "one-stratum Tractor table, no magma_p_col: refused (exit $rc), naming the open decision; no silent P_JOINT" || bad "magma tractor1 no p_col: rc=$rc $out"
    out="$(cd "$T" && Rscript "$MI" --sumstats tractor1.tsv.gz --out mg_t1 --p-col P_TOTAL 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(sed -n 2p "${T}/mg_t1.pval.txt")" == $'rs1\t0.03\t300' ]] && has "$out" "P column P_TOTAL" && [[ "$(cat "${T}/mg_t1.magma_n.txt")" == "ncol=N" ]] \
        && ok "one-stratum Tractor table with --p-col P_TOTAL (the owner's column): P_TOTAL per SNP, ncol=N" || bad "magma tractor1 P_TOTAL: rc=$rc $out"
    out="$(cd "$T" && Rscript "$MI" --sumstats regenie.tsv --out mg_reg2 --p-col P_TOTAL 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(sed -n 2p "${T}/mg_reg2.pval.txt" | cut -f1)" == rs10 ]] && has "$out" "single-P table: its own P column used" \
        && ok "magma_p_col set, a standard REGENIE table: its own P (LOG10P) kept, and said so" || bad "magma reg p_col: rc=$rc $out"
else
    echo "  (R with data.table not available: magma_inputs.R checks skipped)"
fi
PB="${B}/magma_pick_bfile.sh"
REF="${W}/magmaref"; rm -rf "${REF:?}"; mkdir -p "${REF}/one/g1000" "${REF}/many/g1000"
: > "${REF}/one/g1000/g1000_eur.bed"; : > "${REF}/many/g1000/EUR.bed"; : > "${REF}/many/g1000/AFR.bed"
a="$("$PB" "${REF}/one" AFR 2>&1)"; b="$("$PB" "${REF}/many" AFR 2>&1)"; c="$("$PB" "${REF}/many" LATINO 2>&1)"; rc=$?; d="$("$PB" "${W}/toy" EUR 2>&1)"; rd=$?
[[ "$a" == "${REF}/one/g1000/g1000_eur" && "$b" == "${REF}/many/g1000/AFR" && $rc -ne 0 && $rd -ne 0 ]] && has "$c" "none is named 'LATINO.bed'" && has "$d" "no .bed file" \
    && ok "MAGMA LD reference: the one .bed (inside a staged directory too), else <ancestry>.bed; none matching or none at all refused" || bad "pick bfile: $a | $b | $c | $d"
grep -q "params.magma_p_col ? \"--p-col" "${REPO}/modules/local/magma_annotate/main.nf" && grep -q 'magma_p_col *= null' "${REPO}/nextflow.config" \
    && ok "MAGMA_ANNOTATE passes params.magma_p_col as --p-col (declared null in nextflow.config: no default column)" || bad "magma_p_col wiring"
G="${REPO}/modules/local/magma_gene/main.nf"
! grep -q 'n_samples' "$G" && ! grep -q 'params.gwas_n' "${REPO}/subworkflows/functional/main.nf" && grep -q 'NSPEC' "$G" \
    && ok "MAGMA_GENE: no N from params.gwas_n (default 1000); the N argument comes from magma_inputs.R" || bad "magma gene N"

# ============================================================================
section "LDSC munge: column flags from the header, '##' lines out, no hard-coded HapMap3 path (bin/ldsc_helpers.py)"
H="${B}/ldsc_helpers.py"
out="$(cd "$T" && python3 "$H" munge-prep --input regenie.tsv --output reg.munge.tsv --args-out reg.args 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(cat "${T}/reg.args")" == "--snp SNP --a1 A1 --a2 A2 --p P --signed-sumstats BETA,0 --N-col N --frq FRQ --info INFO" \
   && "$(head -1 "${T}/reg.munge.tsv")" == $'SNP\tA1\tA2\tP\tBETA\tN\tFRQ\tINFO' && "$(sed -n 2p "${T}/reg.munge.tsv" | cut -f1-4)" == $'rs10\tT\tC\t0.01' ]] \
    && ! grep -q '^##' "${T}/reg.munge.tsv" && ok "REGENIE: A1 = ALLELE1, A2 = ALLELE0, P = 10^-LOG10P, N, FRQ, INFO; '##' line left out" || bad "munge regenie: rc=$rc $out $(cat "${T}/reg.args" 2>&1)"
python3 "$H" munge-prep --input "${T}/saige.tsv" --output "${T}/sa.munge.tsv" --args-out "${T}/sa.args" >/dev/null 2>&1
[[ "$(sed -n 2p "${T}/sa.munge.tsv" | cut -f1-3)" == $'rs5\tT\tC' ]] && ok "SAIGE: A1 = Allele2 (effect), A2 = Allele1, under munge's own names (no second A1 column for munge to find)" || bad "munge saige: $(cat "${T}/sa.munge.tsv" 2>&1)"
out="$(python3 "$H" munge-prep --input "${T}/tractor1.tsv.gz" --output "${T}/t1.munge.tsv" --args-out "${T}/t1.args" 2>&1)"; rc=$?
[[ $rc -ne 0 && ! -e "${T}/t1.munge.tsv" ]] && has "$out" "open owner decision" && has "$out" "params.ldsc_signed_col" \
    && ok "Tractor table without ldsc_signed_col / ldsc_p_col: refused, naming the open decision" || bad "munge tractor: rc=$rc $out"
out="$(python3 "$H" munge-prep --input "${T}/tractor1.tsv.gz" --output "${T}/t1.munge.tsv" --args-out "${T}/t1.args" --signed-col BETA_TOTAL,0 --p-col P_TOTAL 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(sed -n 2p "${T}/t1.munge.tsv")" == $'rs1\tG\tA\t0.03\t0.1\t300' ]] && ok "Tractor table with the owner's columns given (BETA_TOTAL,0 / P_TOTAL): munges" || bad "munge tractor given: rc=$rc $out"
out="$(python3 "$H" munge-prep --input "${T}/tractor2.tsv.gz" --output "${T}/t2.munge.tsv" --args-out "${T}/t2.args" --signed-col BETA_TOTAL,0 --p-col P_TOTAL 2>&1)"; rc=$?
[[ $rc -ne 0 && ! -e "${T}/t2.munge.tsv" ]] && has "$out" "holds 2 strata" && ok "a 2-stratum table: refused, nothing left behind" || bad "munge strata: rc=$rc $out"
out="$(python3 "$H" munge-prep --input "${T}/bolt.tsv" --output "${T}/b.munge.tsv" --args-out "${T}/b.args" 2>&1)"; rc=$?
o2="$(python3 "$H" munge-prep --input "${T}/bolt.tsv" --output "${T}/b.munge.tsv" --args-out "${T}/b.args" --n 5000 2>&1)"; rc2=$?
[[ $rc -ne 0 && $rc2 -eq 0 ]] && has "$out" "params.ldsc_n" && has "$(cat "${T}/b.args")" "--N 5000" && ok "no N column: refused without ldsc_n, --N 5000 with it" || bad "munge N: rc=$rc/$rc2 $out"
# Python 2.7 (the LDSC container): GzipFile has no read1 of its own, and io.TextIOWrapper calls read1. Emulated
# under Python 3 by making GzipFile.read1 raise as 2.7's does; then with a real python2.7 when there is one
printf '## covariates=sex\nCHROM\tGENPOS\tID\tALLELE0\tALLELE1\tA1FREQ\tINFO\tN\tTEST\tBETA\tSE\tCHISQ\tLOG10P\n1\t100\trs10\tC\tT\t0.2\t0.95\t900\tADD\t0.1\t0.05\t4\t2\n' | gzip > "${T}/reg.tsv.gz"
out="$(python3 -I - "$B" "${T}/reg.tsv.gz" <<'EOF' 2>&1
import gzip, io, sys
sys.path.insert(0, sys.argv[1])
import ldsc_helpers as L
def read1(self, *a):
    raise io.UnsupportedOperation("read1")
gzip.GzipFile.read1 = read1
meta, cols = L.read_header(sys.argv[2])
print("HDR", len(meta), cols[0], cols[-1])
EOF
)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "HDR 1 CHROM LOG10P" && ok "a .gz table read without GzipFile.read1 (Python 2.7's GzipFile): header found, '##' line counted" || bad "gz without read1: rc=$rc $out"
PY2="${LDSC_PY2:-$(command -v python2.7 || command -v python2 || true)}"
if [[ -n "$PY2" && -x "$PY2" ]]; then
    out="$("$PY2" "$H" munge-prep --input "${T}/reg.tsv.gz" --output "${T}/reg2.munge.tsv" --args-out "${T}/reg2.args" 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(sed -n 2p "${T}/reg2.munge.tsv" | cut -f1-5)" == $'rs10\tT\tC\t0.01\t0.1' ]] \
        && ok "Python 2.7 ($("$PY2" --version 2>&1)): munge-prep on a gzipped REGENIE table" || bad "py2 munge gz: rc=$rc $out"
    printf 'Genetic Correlation: -0.1234 (0.0567)\nZ-score: -2.176\nP: 2.95e-02\n' > "${T}/p2.rg.log"
    out="$("$PY2" "$H" parse-rg --log "${T}/p2.rg.log" --trait mrd --anc1 EUR --anc2 AFR --output "${T}/x2.rg.tsv" 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(sed -n 2p "${T}/x2.rg.tsv" | cut -f4)" == "-0.1234" ]] && ok "Python 2.7: parse-rg" || bad "py2 parse-rg: rc=$rc $out"
else
    echo "  (no python2.7 - set LDSC_PY2=/path/python2.7: the real Python 2.7 munge-prep check skipped; emulated above)"
fi
MU="${REPO}/modules/local/ldsc_munge/main.nf"
! grep -q '/opt/ldsc/w_hm3.snplist' "$MU" && grep -q 'params.ldsc_merge_alleles' "$MU" && grep -q 'emit: log' "$MU" \
    && ok "LDSC_MUNGE: HapMap3 list from params.ldsc_merge_alleles (no /opt path), munge log published" || bad "munge module"
grep -q -- '--samp-prev' "${REPO}/modules/local/ldsc_h2/main.nf" && grep -q 'params.ldsc_pop_prev' "${REPO}/modules/local/ldsc_h2/main.nf" \
    && ok "LDSC_H2: --samp-prev / --pop-prev for a binary trait when ldsc_samp_prev / ldsc_pop_prev are given" || bad "h2 prevalence"

# ============================================================================
section "LDSC logs parsed with negative and scientific values; rg carries the cross-ancestry warning"
printf 'Total Observed scale h2: -0.0123 (4.5e-03)\nTotal Liability scale h2: -0.02 (0.007)\nLambda GC: 1.0123\nMean Chi^2: 1.02\nIntercept: 0.9876 (0.0081)\nRatio < 0 (usually indicates GC correction).\n' > "${T}/x.h2.log"
out="$(python3 "$H" parse-h2 --log "${T}/x.h2.log" --trait mrd --ancestry AFR --output "${T}/x.h2.tsv" 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(sed -n 2p "${T}/x.h2.tsv")" == $'mrd\tAFR\t-0.0123\t4.5e-03\t-0.02\t0.007\t0.9876\t0.0081\t1.0123\t1.02\tNA\tok' ]] \
    && ok "h2 -0.0123 (4.5e-03): kept as printed (the old [0-9.]+ pattern gave NA), liability h2 too" || bad "parse-h2: rc=$rc $out $(cat "${T}/x.h2.tsv" 2>&1)"
printf 'Analysis finished\n' > "${T}/y.h2.log"
out="$(python3 "$H" parse-h2 --log "${T}/y.h2.log" --trait mrd --ancestry AFR --output "${T}/y.h2.tsv" 2>&1)"; rc=$?
[[ $rc -ne 0 && "$(sed -n 2p "${T}/y.h2.tsv" | cut -f3)" == NA ]] && ok "no h2 line in the log: an NA row written, then exit $rc (not a silent NA)" || bad "parse-h2 missing: rc=$rc $out"
printf 'Genetic Correlation: -0.1234 (0.0567)\nZ-score: -2.176\nP: 2.95e-02\n' > "${T}/x.rg.log"
out="$(python3 "$H" parse-rg --log "${T}/x.rg.log" --trait mrd --anc1 EUR --anc2 AFR --output "${T}/x.rg.tsv" 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(sed -n 2p "${T}/x.rg.tsv" | cut -f4-7)" == $'-0.1234\t0.0567\t-2.176\t2.95e-02' && "$(head -1 "${T}/x.rg.tsv" | cut -f10)" == warning ]] \
    && has "$(sed -n 2p "${T}/x.rg.tsv")" "NOT a valid cross-ancestry estimate" && has "$out" "WARNING" \
    && ok "rg -0.1234, P 2.95e-02 parsed; the row says EUR LD scores across ancestries are not valid (owner decision pending)" || bad "parse-rg: rc=$rc $out"

# ============================================================================
section "Filter: '##' provenance kept in the filtered table; the full table untouched (bin/filter_gwas_results.py)"
if python3 -c 'import pandas' >/dev/null 2>&1; then
    printf '## covariates=sex,PC1\n## model=quantitative\nCHR\tPOS\tID\tP\tBETA\n1\t100\ta\t1e-9\t0.1\n1\t900000\tb\t1e-6\t0.2\n2\t5\tc\t0.5\t0.3\n' | gzip > "${T}/full.tsv.gz"
    before="$(md5sum < "${T}/full.tsv.gz")"
    out="$(python3 -I "${B}/filter_gwas_results.py" --input "${T}/full.tsv.gz" --output "${T}/f.filtered.tsv.gz" --significant "${T}/f.significant.tsv" 2>&1)"; rc=$?
    l="$(zcat "${T}/f.filtered.tsv.gz")"
    [[ $rc -eq 0 && "$(sed -n 1p <<< "$l")" == "## covariates=sex,PC1" && "$(sed -n 2p <<< "$l")" == "## model=quantitative" ]] && has "$(sed -n 3p <<< "$l")" "## filter=filter_gwas_results.py" \
        && [[ "$(sed -n 4p <<< "$l" | cut -f1-5)" == $'CHR\tPOS\tID\tP\tBETA' && "$(wc -l <<< "$l")" -eq 6 ]] \
        && ok "filtered table: both '##' lines kept, a '## filter=' line added, 2 suggestive rows" || bad "filter ## lines: rc=$rc $out | $l"
    [[ "$(md5sum < "${T}/full.tsv.gz")" == "$before" && "$(head -1 "${T}/f.significant.tsv")" == $'CHR\tPOS\tID\tP\tBETA' ]] \
        && ok "the full unfiltered input is unchanged; the significant file (PLINK --clump input) stays a plain table" || bad "filter input/significant"
    if command -v Rscript >/dev/null 2>&1 && Rscript -e 'quit(status = !all(sapply(c("data.table","argparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
        o="$(Rscript -e "source('${B}/sumstats_utils.R'); x <- read_sumstats_std('${T}/f.filtered.tsv.gz'); cat(nrow(x), attr(x, 'p_col'))" 2>&1)"
        [[ "$o" == "2 P" ]] && ok "the filtered table still reads (read_sumstats_std): 2 rows, P" || bad "read filtered: $o"
    fi
else
    echo "  (pandas not available: filter checks skipped)"
fi

# ============================================================================
section "Regional plots: nothing to plot writes an empty loci table and says so (bin/create_regional_plots.R)"
if command -v Rscript >/dev/null 2>&1 && Rscript -e 'quit(status = !all(sapply(c("data.table","argparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    printf 'CHR\tPOS\tID\tP\n1\t100\ta\t0.5\n1\t200\tb\t0.4\n' > "${T}/null.tsv"
    out="$(Rscript "${B}/create_regional_plots.R" --sumstats "${T}/null.tsv" --output-dir "${T}/reg" --ancestry EUR 2>&1)"; rc=$?
    [[ $rc -eq 0 && -f "${T}/reg/EUR.loci.tsv" && "$(cat "${T}/reg/EUR.loci.tsv")" == $'CHR\tPOS\tID\tP\tstart\tend\tP_COL' ]] && has "$out" "nothing to plot; empty" \
        && ok "no locus below 1e-5: EUR.loci.tsv with its header only, and a log line" || bad "regional empty: rc=$rc $out"
else
    echo "  (R with data.table and argparse not available: regional-plot check skipped)"
fi

# ============================================================================
section "Regional plots on P_TOTAL of a Tractor table: loci not taken from a file filtered on P_JOINT"
if python3 -c 'import pandas' >/dev/null 2>&1 && command -v Rscript >/dev/null 2>&1 \
   && Rscript -e 'quit(status = !all(sapply(c("data.table","argparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    # 2000 null rows; locus A (chr1:1500000) P_JOINT = P_TOTAL = 1e-6; locus B (chr2:1200000) P_JOINT = 1e-3, P_TOTAL = 1e-10
    awk 'BEGIN { OFS = "\t"; srand(7)
        print "CHR", "POS", "ID", "REF", "ALT", "N", "STAT_JOINT", "DF_JOINT", "P_JOINT", "BETA_EUR", "P_EUR", "BETA_TOTAL", "SE_TOTAL", "P_TOTAL"
        for (i = 1; i <= 2000; i++) { c = (i <= 1000) ? 1 : 2; pos = (i <= 1000 ? i : i - 1000) * 3000
            pj = 0.01 + 0.98 * rand(); pt = 0.01 + 0.98 * rand()
            if (c == 1 && pos == 1500000) { pj = 1e-6; pt = 1e-6 }
            if (c == 2 && pos == 1200000) { pj = 1e-3; pt = 1e-10 }
            print c, pos, "v" i, "A", "G", 500, 1, 2, pj, 0.1, pj, 0.1, 0.05, pt } }' | gzip > "${T}/trA.tsv.gz"
    python3 -I "${B}/filter_gwas_results.py" --input "${T}/trA.tsv.gz" --output "${T}/trA.filtered.tsv.gz" --significant "${T}/trA.sig.tsv" >/dev/null 2>&1
    nf="$(zcat "${T}/trA.filtered.tsv.gz" | grep -v "^##" | tail -n +2 | wc -l)"
    rm -rf "${T}/regT" "${T}/regJ"
    out="$(Rscript "${B}/create_regional_plots.R" --sumstats "${T}/trA.tsv.gz" --loci "${T}/trA.filtered.tsv.gz" --p-col P_TOTAL --output-dir "${T}/regT" --ancestry AAC 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$nf" -eq 1 ]] && has "$out" "Loci: 1" && has "$out" "was filtered on P_JOINT not P_TOTAL" && ls "${T}"/regT/AAC.chr2_1200000.regional.* >/dev/null 2>&1 \
        && [[ "$(awk -F'\t' 'NR > 1 && $1 == 2' "${T}/regT/AAC.loci.tsv" | wc -l)" -eq 1 ]] \
        && ok "--p-col P_TOTAL with a GWAS_FILTER file filtered on P_JOINT: that file not used; the genome-wide P_TOTAL locus chr2:1200000 (P_JOINT 1e-3, so not in the file) plotted and listed" \
        || bad "regional P_TOTAL: rc=$rc filtered_rows=$nf $out | $(ls "${T}/regT" 2>&1)"
    out="$(Rscript "${B}/create_regional_plots.R" --sumstats "${T}/trA.tsv.gz" --loci "${T}/trA.filtered.tsv.gz" --p-col P_JOINT --output-dir "${T}/regJ" --ancestry AAC 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "Loci: 1" && ! has "$out" "was filtered on" && ls "${T}"/regJ/AAC.chr1_1500000.regional.* >/dev/null 2>&1 \
        && ok "--p-col P_JOINT, the column the file was filtered on: its loci used (chr1:1500000)" || bad "regional P_JOINT: rc=$rc $out"
else
    echo "  (pandas or R with data.table/argparse not available: Tractor regional-plot check skipped)"
fi

# ============================================================================
section "Wiring: annotation input, Tractor plots, launch check (main.nf, subworkflows)"
MN="${REPO}/main.nf"
grep -q 'ch_annot_inputs = ch_gwas_results.mix(params.run_tractor ? ch_tractor_results : Channel.empty())' "$MN" \
    && ! grep -q 'ch_annot_inputs = params.meta_analysis ? ch_meta_results : ch_gwas_filtered' "$MN" \
    && ok "FUNCTIONAL_ANNOT reads the full per-variant tables (+ Tractor), not MR-MEGA nor the suggestive-only file" || bad "annotation input in main.nf"
v="$(awk '/VISUALIZATION\(/,/\)$/' "$MN" | tr -d ' \n')"
has "$v" "VISUALIZATION(ch_gwas_results,params.run_tractor?ch_tractor_results:Channel.empty(),ch_gwas_filtered," \
    && ok "VISUALIZATION gets the Tractor tables" || bad "visualization call: $v"
VS="${REPO}/subworkflows/visualization/main.nf"
grep -q 'ch_significant.groupTuple(by: 0)' "$VS" && grep -q 'if (row\[1\] == null)' "$VS" && grep -q 'tractorPlotColumns' "$VS" \
    && ok "regional plots: GWAS_FILTER files joined to their own table by meta; one with no table is logged and dropped (no empty sumstats)" || bad "visualization join"
grep -q 'def fcol = FollowupInputs.filterPColumn(ss)' "$VS" && grep -q 'def own_sig = (pc == null || pc == fcol) ? sig : \[\]' "$VS" \
    && ok "regional plots: only the Tractor entry on the column GWAS_FILTER selected on gets its file; the P_TOTAL entry finds its loci in the full table" || bad "visualization per-column loci"

# ============================================================================
section "Groovy (lib/FollowupInputs.groovy): the launch message and the Tractor plot columns"
GJ="${GROOVY_JAR:-}"
[[ -z "$GJ" ]] && GJ="$(ls "${HOME}"/.groovy/*.jar /usr/share/groovy/lib/groovy-[0-9]*.jar /usr/share/java/groovy*.jar /opt/gradle-*/lib/groovy-[0-9]*.jar 2>/dev/null | head -1)"
if command -v java >/dev/null 2>&1 && [[ -n "$GJ" && -f "$GJ" ]]; then
    cat > "${W}/fi_test.groovy" <<EOF
def gcl = new GroovyClassLoader(this.class.classLoader)
def FI = gcl.parseClass(new File('${REPO}/lib/FollowupInputs.groovy'))
def m = FI.functionalAnnotMissing(['magma', 'annovar'], [genome_build: 'GRCh38'])
println "MISSING=" + m.size()
m.each { println it }
println "NONE=" + FI.functionalAnnotMissing(['magma', 'annovar'], [magma_annotation: 'g', magma_reference: 'r', annovar_db: 'd', annovar_protocols: 'refGene,x', annovar_operations: 'g,f']).size()
println "MISMATCH=" + FI.functionalAnnotMissing(['annovar'], [annovar_db: 'd', annovar_protocols: 'refGene,x', annovar_operations: 'g']).join('|')
println "COLS1=" + FI.tractorPlotColumns('${T}/tractor1.tsv.gz')
println "COLS_REG=" + FI.tractorPlotColumns('${T}/regenie.tsv')
println "FCOL1=" + FI.filterPColumn('${T}/tractor1.tsv.gz')
println "FCOL_REG=" + FI.filterPColumn('${T}/regenie.tsv')
def full = [magma_annotation: 'g', magma_reference: 'r']
println "TRACTOR_NOPCOL=" + FI.functionalAnnotMissing(['magma'], full + [run_tractor: true]).join('|')
println "TRACTOR_PCOL=" + FI.functionalAnnotMissing(['magma'], full + [run_tractor: true, magma_p_col: 'P_TOTAL']).size()
println "NOTRACTOR=" + FI.functionalAnnotMissing(['magma'], full + [run_tractor: false]).size()
println "ANNOVAR_ONLY_TRACTOR=" + FI.functionalAnnotMissing(['annovar'], [annovar_db: 'd', annovar_protocols: 'refGene', annovar_operations: 'g', run_tractor: true]).size()
EOF
    printf '## P_JOINT=Fisher combination of the strata\nCHR\tPOS\tID\tP_JOINT\tP_TOTAL\n1\t1\ta\t0.1\t0.2\n' > "${T}/pooled.tsv"
    printf '## P_JOINT=not tested (spagrm)\nCHR\tPOS\tID\tP_JOINT\tP_TOTAL\n1\t1\ta\tNA\t0.2\n' | gzip > "${T}/spagrm.tsv.gz"
    printf 'println "COLS_FISHER=" + new GroovyClassLoader().parseClass(new File("%s")).tractorPlotColumns("%s")\nprintln "COLS_SPAGRM=" + new GroovyClassLoader().parseClass(new File("%s")).tractorPlotColumns("%s")\n' \
        "${REPO}/lib/FollowupInputs.groovy" "${T}/pooled.tsv" "${REPO}/lib/FollowupInputs.groovy" "${T}/spagrm.tsv.gz" >> "${W}/fi_test.groovy"
    printf 'println "FCOL_FISHER=" + new GroovyClassLoader().parseClass(new File("%s")).filterPColumn("%s")\n' "${REPO}/lib/FollowupInputs.groovy" "${T}/pooled.tsv" >> "${W}/fi_test.groovy"
    out="$(java -cp "$GJ" groovy.ui.GroovyMain "${W}/fi_test.groovy" 2>&1 | grep -v '^Picked up')"; rc=$?
    has "$out" "MISSING=5" && has "$out" "--magma_annotation" && has "$out" "--magma_reference" && has "$out" "--annovar_db" && has "$out" "--annovar_protocols" && has "$out" "--annovar_operations" && has "$out" "NONE=0" \
        && ok "default annotation_tools, no references: all 5 missing parameters in one message, each with the file it expects; none when all set" || bad "launch message: $out"
    has "$out" "MISMATCH=  --annovar_operations: has 1 entries but annovar_protocols has 2" && ok "2 protocols, 1 operation: caught at launch" || bad "launch mismatch: $out"
    has "$out" "COLS1=[P_TOTAL, P_JOINT]" && has "$out" "COLS_FISHER=[P_TOTAL]" && has "$out" "COLS_SPAGRM=[P_TOTAL]" && has "$out" "COLS_REG=[null]" \
        && ok "Tractor plot columns: P_TOTAL and P_JOINT; P_TOTAL only when P_JOINT is Fisher's or untested; a table with neither: the default" || bad "plot columns: $out"
    has "$out" "FCOL1=P_JOINT" && has "$out" "FCOL_FISHER=P_TOTAL" && has "$out" "FCOL_REG=null" \
        && ok "GWAS_FILTER's column: P_JOINT on a Tractor table, P_TOTAL on a Fisher one, none on a single-P table" || bad "filter column: $out"
    has "$out" "TRACTOR_NOPCOL=  --magma_p_col       : OPEN OWNER DECISION" && has "$out" "TRACTOR_PCOL=0" && has "$out" "NOTRACTOR=0" && has "$out" "ANNOVAR_ONLY_TRACTOR=0" \
        && ok "run_tractor with 'magma' and no magma_p_col: refused at launch naming the open decision; set, or run_tractor off, or ANNOVAR only: nothing asked" || bad "magma_p_col launch: $out"
else
    echo "  (java or a Groovy jar not available - set GROOVY_JAR=/path/groovy-3.x.jar: lib/FollowupInputs.groovy checks skipped)"
fi

echo ""
echo "passed ${pass}, failed ${failn}"
[[ $failn -eq 0 ]]
