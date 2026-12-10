#!/usr/bin/env bash
# Checks of the COMMON-PRACTICE association engine and the 2 x 2 comparison (10 Dec 2026; docs/COMMON_PRACTICE_2X2.md):
# bin/common_practice_gwas.sh (+ common_practice.R, run_spacox.R), meta_analyze_strata.R --se_source,
# slurm/submit_common_practice.sh, the Nextflow processes (their script blocks, via tests/nf_script_extract.py) and
# bin/compare_2x2.R. On the toy PLINK set (tests/toy/make_toy_plink.R) with a fake SAIGE (tests/fakes_saige/) and a toy
# SPACox package (tests/fakes_saige/toy_spacox.R, installed into a scratch library). Needs R with data.table, optparse,
# survival, and plink2.
#   bash tests/test_common_practice.sh <repo> <scratch dir>
# Prints "  ok ..." / "  FAIL ..." per check, then "common_practice passed N, failed M"; exits 1 on any failure.
set -uo pipefail
REPO="$(cd "${1:-.}" && pwd)"; W="${2:-$(mktemp -d)}"
pass=0; failn=0
ok()  { echo "  ok   $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL $1"; failn=$((failn + 1)); }
has() { grep -qF -- "$2" <<< "$1"; }
G="${REPO}/bin/common_practice_gwas.sh"
FS="${REPO}/tests/fakes_saige"
TD="${W}/common_practice"; rm -rf "${TD:?}"; mkdir -p "${TD}/lib" "${TD}/emptylib" "${TD}/pkg/SPACox/R"
export SAIGE_STEP1="${FS}/step1_fitNULLGLMM.R" SAIGE_STEP2="${FS}/step2_SPAtests.R"
unset FAKE_SAIGE_HIT FAKE_SAIGE_BADALLELE CP_PRUNE_MAF

# ---- inputs --------------------------------------------------------------------------------------------------
Rscript "${REPO}/tests/toy/make_toy_plink.R" "${TD}/toy" 300 2200 duplicate >/dev/null 2>&1 || { bad "make_toy_plink.R failed"; echo "common_practice passed ${pass}, failed $((failn))"; exit 1; }
# strata: AAA = every third sample (T001, T004, ...) and T_DUP (T001's duplicate); BBB = the rest
awk 'BEGIN { OFS = "\t"; print "sample_id", "stratum" } { i++; s = ($2 == "T_DUP" || (i - 1) % 3 == 0) ? "AAA" : "BBB"; print $2, s }' "${TD}/toy.fam" > "${TD}/strata.tsv"
# a survival trait with a planted effect: hazard x exp(0.9) per ALT allele (A) of chr5:30000:G:A; eoi_day 0.05,
# three AAA samples (T004, T007, T010) end before it
plink2 --bfile "${TD}/toy" --snp chr5:30000:G:A --export A --out "${TD}/hit" >/dev/null 2>&1
Rscript -e '
suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE)
ph <- fread(a[1]); r <- fread(a[2]); g <- 2 - r[[7]][match(ph$IID, r$IID)]           # the column counts REF G
stopifnot(grepl("_G$", names(r)[7]))
set.seed(7); n <- nrow(ph)
t_ev <- rexp(n, 0.2 * exp(0.9 * ifelse(is.na(g), 0, g))); t_c <- runif(n, 2, 12)
ph[, os_time := round(pmin(t_ev, t_c), 4) + 0.06]; ph[, os_event := as.integer(t_ev <= t_c)]
ph[, eoi_day := 0.05]; ph[IID %in% c("T004", "T007", "T010"), os_time := 0.04]
fwrite(ph, a[3], sep = "\t", quote = FALSE, na = "NA")' "${TD}/toy.phenotypes.tsv" "${TD}/hit.raw" "${TD}/surv.tsv" \
    || bad "survival phenotype simulation failed"
# the toy SPACox package
cp "${FS}/toy_spacox.R" "${TD}/pkg/SPACox/R/"
printf 'Package: SPACox\nVersion: 0.0.1\nTitle: toy\nDescription: Toy stand-in for tests/test_common_practice.sh; not SPACox.\nLicense: MIT\nAuthor: test\nMaintainer: test <t@example.org>\nImports: survival\n' > "${TD}/pkg/SPACox/DESCRIPTION"
printf 'export(SPACox_Null_Model, SPACox)\nimportFrom(survival, Surv, coxph)\n' > "${TD}/pkg/SPACox/NAMESPACE"
R CMD INSTALL -l "${TD}/lib" "${TD}/pkg/SPACox" >"${TD}/install.log" 2>&1 || bad "R CMD INSTALL of the toy SPACox failed: $(tail -3 "${TD}/install.log")"

cp_run() { bash "$G" --bfile "${TD}/toy" --strata_file "${TD}/strata.tsv" --covariates sex,age_at_diagnosis --n_pcs 3 "$@" 2>&1; }
zbody() { zcat "$1" | grep -v '^##'; }

# ---- refusals: a missing tool or input stops the run before anything, naming it ---------------------------------
out="$(SAIGE_STEP1= SAIGE_STEP2= cp_run --pheno "${TD}/toy.phenotypes.tsv" --trait mrd --model binary --stratum AAA --out_dir "${TD}/r1")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "ERROR: common_practice: SAIGE is not installed: step1_fitNULLGLMM.R is not on PATH and SAIGE_STEP1 is not set" && [[ ! -d "${TD}/r1" ]] \
    && ok "SAIGE missing: refused before anything ran, naming SAIGE and step1_fitNULLGLMM.R" || bad "no SAIGE: rc=$rc $out"
out="$(SAIGE_STEP2=/nonexistent/step2_SPAtests.R cp_run --pheno "${TD}/toy.phenotypes.tsv" --trait mrd --model binary --stratum AAA --out_dir "${TD}/r1")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "SAIGE is not installed: step2_SPAtests.R" && ok "SAIGE step 2 missing: refused, naming step2_SPAtests.R" || bad "no SAIGE step 2: rc=$rc $out"
if Rscript -e 'quit(status = requireNamespace("SPACox", quietly = TRUE))' >/dev/null 2>&1; then
    out="$(R_LIBS="${TD}/emptylib" R_LIBS_USER="${TD}/emptylib" cp_run --pheno "${TD}/surv.tsv" --trait os --model survival --time_col os_time --event_col os_event --stratum AAA --out_dir "${TD}/r1")"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "ERROR: common_practice: SPACox is not installed: the R package SPACox" && ok "SPACox missing: refused before anything ran, naming the R package SPACox" || bad "no SPACox: rc=$rc $out"
else
    out="$(R_LIBS="${TD}/lib" cp_run --pheno "${TD}/surv.tsv" --trait os --model survival --time_col os_time --event_col os_event --stratum AAA --out_dir "${TD}/r1" --chroms 22)"; rc=$?
    [[ $rc -eq 0 ]] && ! has "$out" "SPACox is not installed" && ok "SPACox is installed site-wide here: the guard lets it through (the missing case cannot be staged)" || bad "SPACox site-wide: rc=$rc $out"
fi
out="$(PLINK2=/nonexistent/plink2 cp_run --pheno "${TD}/toy.phenotypes.tsv" --trait mrd --model binary --stratum AAA --out_dir "${TD}/r2")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "ERROR: common_practice: plink2 is not installed: '/nonexistent/plink2' is not on PATH" && ok "plink2 missing: refused, naming plink2" || bad "no plink2: rc=$rc $out"
out="$(bash "$G" --bfile "${TD}/nope" --pheno "${TD}/toy.phenotypes.tsv" --trait mrd --model binary --stratum AAA --covariates sex --n_pcs 2 --out_dir "${TD}/r2" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "--bfile ${TD}/nope: ${TD}/nope.bed is missing or empty" && ok "a --bfile that does not exist: refused, naming the file" || bad "missing bfile: rc=$rc $out"
out="$(cp_run --pheno "${TD}/toy.phenotypes.tsv" --trait mrd --model logistic --stratum AAA --out_dir "${TD}/r2")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "--model must be binary, quantitative or survival (got 'logistic')" && ok "an unknown --model: refused" || bad "bad model: rc=$rc $out"
out="$(cp_run --pheno "${TD}/toy.phenotypes.tsv" --trait mrd --model binary --stratum ZZZ --out_dir "${TD}/r2")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "stratum ZZZ is not in ${TD}/strata.tsv (it has: AAA, BBB)" && ok "a stratum the strata file does not have: refused, listing what it has" || bad "bad stratum: rc=$rc $out"

# ---- binary trait, SAIGE (fake) ---------------------------------------------------------------------------------
B="${TD}/bin"
for s in AAA BBB; do
    out="$(FAKE_SAIGE_HIT=chr3:20000:G:A FAKE_SAIGE_BADALLELE=chr2:40000:G:A cp_run --pheno "${TD}/toy.phenotypes.tsv" --trait mrd --model binary --stratum "$s" --out_dir "$B" --chroms 1-22)"; rc=$?
    [[ $rc -eq 0 && -s "${B}/${s}.sumstats.gz" ]] || bad "binary ${s}: rc=$rc $(tail -3 <<< "$out")"
done
if [[ -s "${B}/AAA.sumstats.gz" ]]; then
    hdr="$(zbody "${B}/AAA.sumstats.gz" | head -1)"
    [[ "$hdr" == "$(printf 'STRATUM\tCHR\tPOS\tID\tREF\tALT\tN\tMAC_STRATUM\tEAF\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\tP_TOTAL_NORMAL\tEV_CARRIER_TOTAL\tTESTABLE_TOTAL\tSE_P_TOTAL')" ]] \
        && ok "the table has our engine's standard columns, in order (STRATUM ... SE_P_TOTAL)" || bad "header: $hdr"
    zbody "${B}/AAA.sumstats.gz" | awk -F'\t' 'NR > 1 { if (p != "" && $12 + 0 < p + 0) bad = 1; p = $12 } END { exit bad }' \
        && ok "rows sorted on P_TOTAL" || bad "not sorted on P_TOTAL"
    top="$(zbody "${B}/AAA.sumstats.gz" | sed -n 2p | cut -f4,10,12)"
    [[ "$top" == "$(printf 'chr3:20000:G:A\t0.8\t1e-12')" ]] && ok "the planted SAIGE hit is the top row: chr3:20000:G:A, BETA_TOTAL 0.8, P 1e-12" || bad "top: $top"
    # every row's BETA_TOTAL is the fake's per-ALT effect, also on the third of rows SAIGE reported with the alleles swapped
    nbad="$(zbody "${B}/AAA.sumstats.gz" | awk -F'\t' 'NR > 1 && $4 != "chr3:20000:G:A" { e = 0.05 * (($3 / 10000) % 7 - 3); d = $10 - e; if (d > 1e-9 || d < -1e-9) n++ } END { print n + 0 }')"
    nsw="$(cat "${B}"/AAA/raw/saige_step2.chr*.txt | awk 'NR > 1 && $4 == "A" && $5 == "G"' | wc -l)"
    [[ "$nbad" == 0 && "$nsw" -gt 500 ]] && ok "allele orientation: all rows carry the effect per ALT, including the ${nsw} rows SAIGE wrote with Allele2 = REF (flipped)" || bad "orientation: ${nbad} rows off, ${nsw} swapped"
    [[ "$(zbody "${B}/AAA.sumstats.gz" | grep -c 'chr2:40000:G:A')" != 0 ]] && bad "the variant with alleles C/T in SAIGE's output is in the table" \
        || { has "$(zcat "${B}/AAA.sumstats.gz" | grep "^##")" "## allele_mismatch=1 of 2200" && ok "a SAIGE row whose alleles match neither REF/ALT order: left out and counted (## allele_mismatch=1)" || bad "allele_mismatch line: $(zcat "${B}/AAA.sumstats.gz" | grep '^##')"; }
    nraw="$(for c in $(seq 1 22); do tail -n +2 "${B}/AAA/raw/saige_step2.chr${c}.txt"; done | wc -l)"
    nss="$(zbody "${B}/AAA.sumstats.gz" | tail -n +2 | wc -l)"
    [[ -s "${B}/AAA/raw/saige_step1.rda" && -s "${B}/AAA/raw/saige_step1.varianceRatio.txt" && "$nraw" -eq 2200 && "$nss" -eq $((nraw - 1)) ]] \
        && ok "SAIGE's raw output kept (step 1 .rda + variance ratio, step 2 for all 22 chromosomes, ${nraw} rows); the table has every row but the mismatch" || bad "raw: ${nraw} raw rows, ${nss} table rows"
    meta="$(zcat "${B}/AAA.sumstats.gz" | grep '^##')"
    has "$meta" "## engine=common_practice" && has "$meta" "## tool=SAIGE" && has "$meta" "## stratum=AAA" && has "$meta" "## trait=mrd" \
        && has "$meta" "## covariates=sex,age_at_diagnosis,PC1,PC2,PC3" && ok "## lines: engine=common_practice, tool=SAIGE, stratum, trait, covariates with the 3 PCs" || bad "meta: $meta"
    grep -qx -- '--covarColList=sex,age_at_diagnosis,PC1,PC2,PC3' "${B}/AAA/raw/saige_step1.fake_args" && grep -qx -- '--LOCO=TRUE' "${B}/AAA/raw/saige_step1.fake_args" \
        && grep -q -- '--plinkFile=.*/AAA/work/grm$' "${B}/AAA/raw/saige_step1.fake_args" \
        && ok "SAIGE step 1: covariates sex, age at diagnosis and the stratum's PCs; LOCO; the GRM from the pruned SNPs" || bad "step1 args: $(cat "${B}/AAA/raw/saige_step1.fake_args")"
    grep -q -- '--is_Firth_beta=TRUE' "${B}/AAA/raw/saige_step2.chr1.txt.fake_args" && grep -q -- '--minMAC=20' "${B}/AAA/raw/saige_step2.chr1.txt.fake_args" \
        && ok "SAIGE step 2: Firth for the binary trait, --minMAC 20" || bad "step2 args: $(cat "${B}/AAA/raw/saige_step2.chr1.txt.fake_args")"
    rc_tab="$(cat "${B}/AAA/run_counts.tsv")"
    n_an="$(awk -F'\t' '$1 == "n_analysable" { print $2 }' "${B}/AAA/run_counts.tsv")"
    nN="$(zbody "${B}/AAA.sumstats.gz" | awk -F'\t' 'NR == 2 { print $7 }')"
    has "$rc_tab" "status	ok" && has "$rc_tab" "n_related_removed	NA" && [[ "$n_an" == 101 && "$nN" == 101 ]] \
        && ok "run_counts.tsv: ok, 101 analysable in AAA (= N in the table), relatives kept for SAIGE (n_related_removed NA)" || bad "run_counts: $rc_tab N=$nN"
    # EAF / MAC against plink2's own counts of the stratum
    awk -F'\t' 'NR > 1 && $2 == "AAA" { print $1 "\t" $1 }' "${TD}/strata.tsv" > "${TD}/aaa.keep"     # the toy's FID = IID
    plink2 --bfile "${TD}/toy" --keep "${TD}/aaa.keep" --freq --out "${TD}/aaa" >/dev/null 2>&1
    d="$(join -t $'\t' <(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "ALT_FREQS") f = i; next } { print $2 "\t" $f }' "${TD}/aaa.afreq" | sort) <(zbody "${B}/AAA.sumstats.gz" | awk -F'\t' 'NR > 1 { print $4 "\t" $9 }' | sort) \
         | awk -F'\t' '{ x = $2 - $3; if (x > 1e-4 || x < -1e-4) n++ } END { print NR, n + 0 }')"
    [[ "$d" == "2199 0" ]] && ok "EAF is the ALT frequency in the stratum (plink2 --freq on the same samples, 2199 variants)" || bad "EAF vs plink2: $d"
fi

# ---- time-to-event trait, SPACox (toy package) -------------------------------------------------------------------
S="${TD}/surv"
out="$(R_LIBS="${TD}/lib" cp_run --pheno "${TD}/surv.tsv" --trait os --model survival --time_col os_time --event_col os_event \
       --time_origin eoi --eoi_col eoi_day --stratum AAA --out_dir "$S" --chroms 4-6)"; rc=$?
if [[ $rc -eq 0 && -s "${S}/AAA.sumstats.gz" ]]; then
    top="$(zbody "${S}/AAA.sumstats.gz" | sed -n 2p | cut -f4,10)"
    awk -v b="${top#*$'\t'}" 'BEGIN { exit !(b > 0.3) }' && [[ "${top%%$'\t'*}" == chr5:30000:G:A ]] \
        && ok "SPACox: the planted variant is the top row with a positive effect per ALT allele (${top})" || bad "survival top: $top"
    rc_tab="$(cat "${S}/AAA/run_counts.tsv")"
    has "$rc_tab" "tool	spacox" && has "$rc_tab" "n_related_removed	1" && ok "time-to-event: one of the duplicate pair (T001 / T_DUP) removed before SPACox (KING > 0.0884)" || bad "king: $rc_tab"
    pr="$(cat "${S}/AAA/work/s.prepare.tsv")"
    has "$pr" "in_stratum	101" && has "$pr" "complete_cases	98" && ok "time from end of induction: the three samples whose follow-up ends before eoi_day are left out (101 -> 98)" || bad "eoi: $pr"
    [[ -s "${S}/AAA/raw/spacox.chr5.raw.tsv" && -s "${S}/AAA/raw/spacox.chr5.orient.tsv" && -s "${S}/AAA/raw/king.king.cutoff.out.id" ]] \
        && ok "SPACox's raw output (per chromosome) and the KING removal list kept in raw/" || bad "survival raw: $(ls "${S}/AAA/raw")"
    zbody "${S}/AAA.sumstats.gz" | awk -F'\t' 'NR > 1 && $14 == "NA" { n++ } END { exit n > 0 }' \
        && ok "EV_CARRIER_TOTAL filled for every row (events among minor-allele carriers)" || bad "EV_CARRIER_TOTAL has NA"
else
    bad "survival AAA: rc=$rc $(tail -4 <<< "$out")"
fi

# ---- a stratum below the minimum N: skipped, as our engine -------------------------------------------------------
out="$(cp_run --pheno "${TD}/toy.phenotypes.tsv" --trait mrd --model binary --stratum AAA --out_dir "${TD}/small" --min_stratum_n 500)"; rc=$?
[[ $rc -eq 0 && ! -e "${TD}/small/AAA.sumstats.gz" ]] && grep -q 'skipped_below_min_stratum_n' "${TD}/small/AAA/run_counts.tsv" \
    && ok "101 samples < --min_stratum_n 500: no table, run_counts.tsv says skipped_below_min_stratum_n, exit 0" || bad "min n: rc=$rc $(cat "${TD}/small/AAA/run_counts.tsv" 2>&1)"

# ---- the meta-analysis across strata ----------------------------------------------------------------------------
M="${TD}/meta"; mkdir -p "$M/in" "$M/nosep"
cp "${B}/AAA.sumstats.gz" "${B}/BBB.sumstats.gz" "$M/in/"
out="$(Rscript "${REPO}/bin/meta_analyze_strata.R" --input_dir "$M/in" --strata AAA,BBB --method fixed --se_source model --output "$M/model.sumstats.gz" --threads 1 2>&1)"; rc=$?
if [[ $rc -eq 0 ]]; then
    chk="$(Rscript -e '
suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE)
x <- fread(a[1]); y <- fread(a[2]); m <- fread(a[3])
v <- merge(x[, .(ID, b1 = BETA_TOTAL, s1 = SE_TOTAL)], y[, .(ID, b2 = BETA_TOTAL, s2 = SE_TOTAL)], by = "ID")
v[, `:=`(w1 = 1 / s1^2, w2 = 1 / s2^2)]; v[, b := (b1 * w1 + b2 * w2) / (w1 + w2)]; v[, s := 1 / sqrt(w1 + w2)]
z <- merge(v, m[, .(ID, B = BETA_TOTAL, S = SE_TOTAL)], by = "ID")
cat(nrow(z), max(abs(z$b - z$B)) < 1e-6, max(abs(z$s - z$S)) < 1e-6, "\n")' "$M/in/AAA.sumstats.gz" "$M/in/BBB.sumstats.gz" "$M/model.sumstats.gz" 2>&1)"
    [[ "$chk" == "2199 TRUE TRUE " ]] && ok "fixed-effect IVW with the model SE (METAL STDERR): pooled BETA / SE equal the hand computation at all 2199 variants" || bad "IVW by hand: $chk"
    has "$(zcat "$M/model.sumstats.gz" | grep "^##")" '## se_source=SE_TOTAL / SE_<anc>: the model SE (--se_source model' && ok "the pooled table says --se_source model in its ## lines" || bad "se_source line: $(zcat "$M/model.sumstats.gz" | grep '^##' | head)"
else
    bad "meta model: rc=$rc $(tail -3 <<< "$out")"
fi
for s in AAA BBB; do zcat "$M/in/${s}.sumstats.gz" | awk -F'\t' 'BEGIN { OFS = "\t" } /^##/ { print; next } { NF = 15; print }' | gzip > "$M/nosep/${s}.sumstats.gz"; done
out="$(Rscript "${REPO}/bin/meta_analyze_strata.R" --input_dir "$M/nosep" --strata AAA,BBB --method fixed --se_source p --output "$M/p.sumstats.gz" --threads 1 2>&1)"; rc=$?
[[ $rc -ne 0 && ! -e "$M/p.sumstats.gz" ]] && has "$out" "SE_P" && ok "--se_source p on tables without SE_P_TOTAL: refused, naming the column" || bad "se_source p refusal: rc=$rc $(tail -2 <<< "$out")"
out="$(Rscript "${REPO}/bin/meta_analyze_strata.R" --input_dir "$M/in" --strata AAA,BBB --method fixed --se_source sometimes --output "$M/q.sumstats.gz" --threads 1 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "se_source" && ok "--se_source other than auto / p / model: refused" || bad "se_source bad value: rc=$rc $(tail -2 <<< "$out")"

# ---- the SLURM route ---------------------------------------------------------------------------------------------
SB="${REPO}/slurm/submit_common_practice.sh"
out="$(cd /tmp && env -u CP_COVARIATES -u CP_N_PCS -u CP_META_SE GWAS_REPO="${REPO}" DRY_RUN=1 bash "$SB" EUR os survival 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "[DRY-RUN]" && has "$out" "common_practice_gwas.sh" && has "$out" "--model survival" && has "$out" "--time_col os_time" \
    && has "$out" "--event_col os_event" && has "$out" "--covariates sex,age_at_diagnosis" && has "$out" "--n_pcs 5" && has "$out" "--strata_file" \
    && has "$out" "--min_mac 20" && has "$out" "--king_cutoff 0.0884" && has "$out" "gwas_common_practice/os" \
    && ok "submit_common_practice.sh EUR os survival (DRY_RUN): one stratum, SPACox inputs, the CP_* defaults from the switch registry" || bad "slurm stratum dry run: rc=$rc $out"
out="$(cd /tmp && GWAS_REPO="${REPO}" DRY_RUN=1 bash "$SB" POOLED mrd binary 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "--model binary" && ! has "$out" "--strata_file" && ok "POOLED: every sample, no --strata_file" || bad "slurm POOLED: rc=$rc $out"
out="$(cd /tmp && env -u CP_META_SE GWAS_REPO="${REPO}" DRY_RUN=1 bash "$SB" meta os EUR,AFR 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "meta_analyze_strata.R" && has "$out" "--method fixed" && has "$out" "--se_source model" && has "$out" "--strata EUR,AFR" \
    && ok "submit_common_practice.sh meta os EUR,AFR (DRY_RUN): fixed-effect IVW, model SE" || bad "slurm meta dry run: rc=$rc $out"
out="$(cd /tmp && GWAS_REPO="${REPO}" DRY_RUN=1 bash "$SB" EUR os 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && ok "submit_common_practice.sh without a model: refused" || bad "slurm no model: rc=$rc $out"

# ---- the Nextflow processes: their script blocks run the same as the bash route ----------------------------------
NF="${REPO}/modules/local/common_practice/main.nf"
N="${TD}/nf"; mkdir -p "$N/gwas" "$N/meta"
for e in bed bim fam; do ln -sf "${TD}/toy.${e}" "$N/gwas/toy.${e}"; done
python3 "${REPO}/tests/nf_script_extract.py" "$NF" COMMON_PRACTICE_GWAS "$N/gwas.raw.sh" stratum=POOLED trait=mrd model=binary bfile=toy \
    phenotype="${TD}/toy.phenotypes.tsv" covariates=sex,age_at_diagnosis n_pcs=3 chroms=1-22 threads=1 surv_args= \
    args="--min_mac 20 --king_cutoff 0.0884 --min_stratum_n 50" 2>"$N/extract.err"
python3 -c 'import sys, textwrap; s = open(sys.argv[1]).read(); open(sys.argv[2], "w").write(textwrap.dedent(s))' "$N/gwas.raw.sh" "$N/gwas.sh"
[[ ! -s "$N/extract.err" ]] && ok "COMMON_PRACTICE_GWAS: every \${...} in its script block is a variable the process defines" || bad "extract: $(cat "$N/extract.err")"
out="$(cd "$N/gwas" && env PATH="${REPO}/bin:${PATH}" bash "$N/gwas.sh" 2>&1)"; rc=$?
out2="$(cp_run --pheno "${TD}/toy.phenotypes.tsv" --trait mrd --model binary --stratum POOLED --strata_file "" --out_dir "$N/bash" --chroms 1-22)"; rc2=$?
if [[ $rc -eq 0 && $rc2 -eq 0 && -s "$N/gwas/POOLED.sumstats.gz" ]]; then
    cmp -s <(zbody "$N/gwas/POOLED.sumstats.gz") <(zbody "$N/bash/POOLED.sumstats.gz") && cmp -s <(zcat "$N/gwas/POOLED.sumstats.gz" | grep "^##" | grep -v "^## \(genotypes\|samples\)=") <(zcat "$N/bash/POOLED.sumstats.gz" | grep "^##" | grep -v "^## \(genotypes\|samples\)=") && [[ -s "$N/gwas/versions.yml" && -d "$N/gwas/POOLED/raw" && -s "$N/gwas/POOLED/run_counts.tsv" ]] \
        && ok "COMMON_PRACTICE_GWAS (script block, POOLED, binary): the same table as the bash route, plus raw/, run_counts.tsv and versions.yml (its declared outputs)" || bad "nf vs bash differ"
else
    bad "nf gwas: rc=$rc rc2=$rc2 $(tail -3 <<< "$out") | $(tail -3 <<< "$out2")"
fi
python3 "${REPO}/tests/nf_script_extract.py" "$NF" COMMON_PRACTICE_META "$N/meta.raw.sh" \
    stage="ln -sf ${B}/AAA.sumstats.gz strata/AAA.sumstats.gz
    ln -sf ${B}/BBB.sumstats.gz strata/BBB.sumstats.gz" strata_csv=AAA,BBB se_source=model prefix=mrd.common_practice threads=1 2>"$N/extract_meta.err"
python3 -c 'import sys, textwrap; s = open(sys.argv[1]).read(); open(sys.argv[2], "w").write(textwrap.dedent(s))' "$N/meta.raw.sh" "$N/meta.sh"
out="$(cd "$N/meta" && env PATH="${REPO}/bin:${PATH}" bash "$N/meta.sh" 2>&1)"; rc=$?
[[ ! -s "$N/extract_meta.err" && $rc -eq 0 && -s "$M/model.sumstats.gz" ]] && cmp -s <(zbody "$N/meta/mrd.common_practice.POOLED.ivw_descriptive.sumstats.gz") <(zbody "$M/model.sumstats.gz") \
    && ok "COMMON_PRACTICE_META (script block): the same pooled table as meta_analyze_strata.R --method fixed --se_source model" || bad "nf meta: rc=$rc $(cat "$N/extract_meta.err") $(tail -3 <<< "$out")"

# ---- the 2 x 2 comparison ----------------------------------------------------------------------------------------
C2="${TD}/c2"; mkdir -p "$C2"/{nc,no,oc,oo}/mrd
# naive:common = the binary run; naive:ours = effects x 2 (slope 2, r 1); ours:common = alleles written the other way
# round (REF <-> ALT, effect negated: matched back, slope 1); ours:ours = one extra genome-wide variant (chr7:500000)
cp "${B}/AAA.sumstats.gz" "${B}/BBB.sumstats.gz" "$C2/nc/mrd/"; cp "$M/model.sumstats.gz" "$C2/nc/mrd/POOLED.ivw_descriptive.sumstats.gz"
for s in AAA BBB; do
    zcat "${B}/${s}.sumstats.gz" | awk -F'\t' 'BEGIN { OFS = "\t" } /^##/ || $1 == "STRATUM" { print; next } { $10 = 2 * $10; print }' | gzip > "$C2/no/mrd/${s}.sumstats.gz"
    zcat "${B}/${s}.sumstats.gz" | awk -F'\t' 'BEGIN { OFS = "\t" } /^##/ || $1 == "STRATUM" { print; next } { t = $5; $5 = $6; $6 = t; $10 = -$10; print }' | gzip > "$C2/oc/mrd/${s}.sumstats.gz"
    zcat "${B}/${s}.sumstats.gz" | awk -F'\t' 'BEGIN { OFS = "\t" } /^##/ || $1 == "STRATUM" { print; next } $4 == "chr7:500000:G:A" { $12 = 1e-9 } { print }' | gzip > "$C2/oo/mrd/${s}.sumstats.gz"
done
CMP="${REPO}/bin/compare_2x2.R"
SETS="naive:common=$C2/nc,naive:ours=$C2/no,ours:common=$C2/oc,ours:ours=$C2/oo"
out="$(Rscript "$CMP" --sets "$SETS" --out_prefix "$C2/out/cmp" 2>&1)"; rc=$?
if [[ $rc -eq 0 && -s "$C2/out/cmp.pairs.tsv" ]]; then
    chk="$(Rscript -e '
suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE)
ps <- fread(paste0(a[1], ".per_set.tsv")); pr <- fread(paste0(a[1], ".pairs.tsv")); x <- fread(a[2])
lam <- median(qchisq(x$P_TOTAL, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
r1 <- ps[stratum == "AAA" & set == "naive:common"]
cat("lambda", isTRUE(abs(r1$lambda - lam) < 1e-9), "\n")
cat("loci", ps[stratum == "AAA"]$n_loci_gw, "|", ps[stratum == "AAA" & set == "ours:ours"]$n_loci_suggestive >= 2, "\n")
p2 <- pr[stratum == "AAA" & set_a == "naive:common" & set_b == "naive:ours"]
cat("scaled", round(p2$beta_slope_all, 6), round(p2$beta_r_all, 6), p2$what_differs, "\n")
p3 <- pr[stratum == "AAA" & set_a == "naive:common" & set_b == "ours:common"]
cat("flip", p3$n_flipped == p3$n_shared, round(p3$beta_slope_all, 6), round(p3$beta_r_all, 6), p3$beta_sign_agree_all, p3$what_differs, "\n")
p4 <- pr[stratum == "AAA" & set_a == "naive:common" & set_b == "ours:ours"]
cat("overlap", p4$loci_gw_a, p4$loci_gw_b, p4$loci_gw_shared, p4$loci_gw_only_b, p4$what_differs, "\n")
cat("pairs", nrow(pr[stratum == "AAA"]), "\n")
cat("meta", paste(ps[stratum == "META"]$status, collapse = ","), "\n")' "$C2/out/cmp" "${B}/AAA.sumstats.gz" 2>&1)"
    has "$chk" "lambda TRUE" && ok "compare_2x2: lambda is the median chi-square of P_TOTAL over 0.455" || bad "c2 lambda: $chk"
    has "$chk" "loci 1 1 1 2 | TRUE" && ok "compare_2x2: loci at 5e-8 per set (1, 1, 1, and 2 with the extra variant); the suggestive count includes them" || bad "c2 loci: $chk"
    has "$chk" "scaled 2 1 engine" && ok "compare_2x2: effects doubled -> slope 2, correlation 1; naive:common vs naive:ours differ in the engine" || bad "c2 scaled: $chk"
    has "$chk" "flip TRUE 1 1 1 harmonization" && ok "compare_2x2: the same variants written REF <-> ALT are matched and flipped (slope 1, r 1, all same direction)" || bad "c2 flip: $chk"
    has "$chk" "overlap 1 2 1 1 both" && ok "compare_2x2: lead-locus overlap (1 shared, 1 only in ours:ours); naive:common vs ours:ours differ in both" || bad "c2 overlap: $chk"
    has "$chk" "pairs 6" && ok "compare_2x2: six pairs per trait x stratum" || bad "c2 pairs: $chk"
    has "$chk" "meta ok,no table,no table,no table" && ok "compare_2x2: a stratum one set lacks (META) is reported as 'no table', not dropped" || bad "c2 meta: $chk"
    md="$(cat "$C2/out/cmp.md")"
    has "$md" "# How much do the harmonization route and the association engine change the GWAS?" && has "$md" "#### Is each result well calibrated, and how many loci does it find?" \
        && has "$md" "#### Do two sets find the same loci, with the same effect sizes?" && has "$md" "### All strata combined (fixed-effect meta-analysis)" \
        && ok "compare_2x2: the report has plain-language headers" || bad "c2 md: $(grep '^#' <<< "$md")"
    if Rscript -e 'quit(status = !capabilities("png"))' >/dev/null 2>&1; then
        [[ -s "$C2/out/cmp.mrd.AAA.png" && -s "$C2/out/cmp.mrd.BBB.png" && -s "$C2/out/cmp.mrd.META.png" ]] \
            && ok "compare_2x2: Manhattan and QQ plots side by side per trait x stratum (PNG)" || bad "c2 png: $(ls "$C2/out")"
    else
        ok "compare_2x2: this R has no PNG device; the plots are not checked here"
    fi
else
    bad "compare_2x2: rc=$rc $(tail -4 <<< "$out")"
fi
out="$(Rscript "$CMP" --sets "$SETS" --strata AAA,META --out_prefix "$C2/out2/cmp" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "set naive:ours, trait mrd: stratum META has no table ($C2/no/mrd/POOLED.ivw_descriptive.sumstats.gz)" \
    && ok "compare_2x2: a stratum named with --strata that a set lacks: refused, naming the set and the file" || bad "c2 strata refusal: rc=$rc $out"
out="$(Rscript "$CMP" --sets "naive:common=$C2/nc,ours:ours=$C2/missing" --out_prefix "$C2/out3/cmp" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "set ours:ours: directory $C2/missing does not exist" && ok "compare_2x2: a set directory that does not exist: refused, naming it" || bad "c2 dir refusal: rc=$rc $out"

echo "common_practice passed ${pass}, failed ${failn}"
[[ $failn -eq 0 ]]
