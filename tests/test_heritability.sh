#!/usr/bin/env bash
# ============================================================================
# test_heritability.sh: checks of bin/estimate_heritability.R and its helpers
# ============================================================================
#   bash tests/test_heritability.sh [repo] [scratch dir]      exit 0 only if every check passed
#
# 1. tests/test_cov_ldsc.py: the cov-LDSC LD scores against a brute-force computation (real numbers).
# 2. The R wrapper's plumbing for cov_ldsc, admix_rg and s_ldxr, with FAKE ldsc.py, munge_sumstats.py,
#    admix, gcta64 and s-ldxr.py written below. The fakes only record how they were called and write
#    files in each tool's documented output format with fixed toy values; the checks are about which
#    files and flags reach the tools, that only what a tool wrote is reported, and that every
#    missing tool, input or unsupported use stops the script. No number here is a real estimate.
# 3. The removed local_ancestry_h2 sum and the Popcorn-to-LDSC fallback stay removed.
# Needs Rscript with data.table + optparse, and python3 with numpy. Light: one process at a time.
# ============================================================================
set -uo pipefail
REPO="$(cd "${1:-$(dirname "${BASH_SOURCE[0]}")/..}" && pwd)"
W="${2:-$(mktemp -d)}"; mkdir -p "$W"; W="$(cd "$W" && pwd)"
pass=0; failn=0
ok()  { echo "  ok   $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL $1"; failn=$((failn + 1)); }
has() { grep -qF -- "$2" <<< "$1"; }
H="${REPO}/bin/estimate_heritability.R"
TD="${W}/h2test"; rm -rf "${TD:?}"; mkdir -p "${TD}/fakes" "${TD}/nofakes"
cd "$TD" || exit 1

echo "== 1. cov-LDSC LD scores (tests/test_cov_ldsc.py)"
out="$(python3 "${REPO}/tests/test_cov_ldsc.py" 2>&1)"; rc=$?
while IFS= read -r line; do
    case "$line" in "  ok   "*) ok "cov_ldsc_scores: ${line#  ok   }" ;; "  FAIL "*) bad "cov_ldsc_scores: ${line#  FAIL }" ;; esac
done <<< "$out"
[[ $rc -eq 0 ]] || bad "tests/test_cov_ldsc.py exited $rc: $(tail -3 <<< "$out")"

# ---------------------------------------------------------------- fakes
F="${TD}/fakes"
cat > "${F}/ldsc.py" <<'EOF'
#!/usr/bin/env bash
# FAKE ldsc.py --h2: checks that every --ref-ld-chr / --w-ld-chr file for chromosomes 1-22 exists,
# records the call, and writes an LDSC-format log with fixed toy values (FAKE_LDSC_NO_H2=1: no h2 line)
echo "ldsc.py $*" >> "${FAKE_CALLS}"
prev=""; for a in "$@"; do
    case "$prev" in --ref-ld-chr) ref="$a" ;; --w-ld-chr) w="$a" ;; --out) out="$a" ;; esac; prev="$a"; done
for c in $(seq 1 22); do
    for p in "$ref" "$w"; do for s in .l2.ldscore.gz .l2.M_5_50; do
        [[ -s "${p}${c}${s}" ]] || { echo "fake ldsc: missing ${p}${c}${s}" >&2; exit 1; }
    done; done
done
{ echo "Total Observed scale h2 line follows"; [[ "${FAKE_LDSC_NO_H2:-0}" == 1 ]] || echo "Total Observed scale h2: 0.1234 (0.0456)"
  echo "Lambda GC: 1.01"; echo "Mean Chi^2: 1.02"; echo "Intercept: 0.9987 (0.0071)"; echo "Ratio < 0 (usually indicates GC correction)."; } > "${out}.log"
EOF
cat > "${F}/munge_sumstats.py" <<'EOF'
#!/usr/bin/env bash
# FAKE munge_sumstats.py: records the call and writes an empty munged file
echo "munge_sumstats.py $*" >> "${FAKE_CALLS}"
prev=""; for a in "$@"; do [[ "$prev" == --out ]] && out="$a"; prev="$a"; done
printf 'SNP\tA1\tA2\tZ\tN\n' | gzip > "${out}.sumstats.gz"; echo "munged" > "${out}.log"
EOF
cat > "${F}/admix" <<'EOF'
#!/usr/bin/env bash
# FAKE admix-kit CLI: records the call; summarize-genet-cor writes FAKE_ADMIX_JSON as <out-prefix>.summary.json
echo "admix $*" >> "${FAKE_CALLS}"
cmd="$1"; shift; prev=""
for a in "$@"; do case "$prev" in --out-prefix) op="$a" ;; --out-dir) od="$a" ;; esac; prev="$a"; done
case "$cmd" in
    admix-grm|admix-grm-merge) : > "${op}.K1.grm.bin"; : > "${op}.K2.grm.bin"; printf 'snp\tPRIOR_VAR\n' > "${op}.weight.tsv" ;;
    genet-cor) mkdir -p "$od" ;;
    summarize-genet-cor) printf '%s\n' "${FAKE_ADMIX_JSON}" > "${op}.summary.json" ;;
    *) echo "fake admix: unknown command $cmd" >&2; exit 1 ;;
esac
EOF
printf '#!/usr/bin/env bash\necho "gcta64 $*" >> "${FAKE_CALLS}"\n' > "${F}/gcta64"
cat > "${F}/s-ldxr.py" <<'EOF'
#!/usr/bin/env python3
# FAKE s-ldxr.py --gcor: records the call, writes S-LDXR's 31 documented columns with toy values
import os, sys
open(os.environ["FAKE_CALLS"], "a").write("s-ldxr.py " + " ".join(sys.argv[1:]) + "\n")
out = sys.argv[sys.argv.index("--out") + 1]
cols = ("ANNOT NSNP STD TAU1 TAU1_SE TAU2 TAU2_SE THETA THETA_SE HSQ1 HSQ1_SE HSQ2 HSQ2_SE GCOV GCOV_SE GCOR GCOR_SE "
        "GCORSQ GCORSQ_SE HSQ1_ENRICHMENT HSQ1_ENRICHMENT_SE HSQ2_ENRICHMENT HSQ2_ENRICHMENT_SE GCOV_ENRICHMENT "
        "GCOV_ENRICHMENT_SE GCORSQ_ENRICHMENT GCORSQ_ENRICHMENT_SE GCORSQ_ENRICHMENT_P GCOVSQ_DIFF GCOVSQ_DIFF_SE GCOVSQ_DIFF_P").split()
if os.environ.get("FAKE_SLDXR_DROP"):
    cols.remove(os.environ["FAKE_SLDXR_DROP"])
with open(out, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    fh.write("\t".join(["base"] + ["0.5"] * (len(cols) - 1)) + "\n")
    fh.write("\t".join(["Coding_UCSC"] + ["0.25"] * (len(cols) - 1)) + "\n")
EOF
chmod +x "${F}"/*
export FAKE_CALLS="${TD}/calls.log"

# ---------------------------------------------------------------- toy genotypes: 22 autosomes x 4 SNPs, 40 samples
python3 - "${TD}/geno" <<'EOF'
import sys, numpy as np
pre = sys.argv[1]; rng = np.random.default_rng(3); n = 40
with open(pre + ".fam", "w") as fh:
    for i in range(n): fh.write("S%d S%d 0 0 0 -9\n" % (i, i))
bim, cols = [], []
for c in range(1, 23):
    for k in range(4):
        bim.append("%d\trs%d_%d\t0\t%d\tA\tG" % (c, c, k, 1000000 + 200000 * k))
        cols.append(rng.binomial(2, rng.uniform(0.2, 0.8), n))
open(pre + ".bim", "w").write("\n".join(bim) + "\n")
code = {0: 0, 1: 2, 2: 3}; bps = (n + 3) // 4; out = bytearray(b"\x6c\x1b\x01")
for g in cols:
    row = bytearray(bps)
    for i, v in enumerate(g): row[i // 4] |= code[int(v)] << (2 * (i % 4))
    out += row
open(pre + ".bed", "wb").write(bytes(out))
with open(pre + ".pcs", "w") as fh:
    fh.write("FID IID PC1 PC2\n")
    for i in range(n): fh.write("S%d S%d %.5f %.5f\n" % (i, i, rng.normal(), rng.normal()))
EOF
printf 'SNP\tCHR\tPOS\tA1\tA2\tBETA\tSE\tP\tN\nrs1_0\t1\t1000000\tA\tG\t0.1\t0.05\t0.04\t40\n' > "${TD}/gwas.tsv"

R() { env PATH="${F}:${PATH}" Rscript "$H" "$@" 2>&1; }

echo "== 2a. cov_ldsc: scores -> munge against the in-sample SNPs -> ldsc --h2 with the scores as ref and weights"
: > "$FAKE_CALLS"
out="$(R --method cov_ldsc --sumstats "${TD}/gwas.tsv" --bfile "${TD}/geno" --cov_file "${TD}/geno.pcs" --ld_wind_kb 100 \
        --trait efs --ancestry LAT1 --output_prefix "${TD}/c1")"; rc=$?
calls="$(cat "$FAKE_CALLS")"
[[ $rc -eq 0 ]] && has "$calls" "--ref-ld-chr ${TD}/c1.covld. --w-ld-chr ${TD}/c1.covld." && [[ -s "${TD}/c1.covld.22.l2.ldscore.gz" ]] \
    && ok "cov_ldsc: 22 per-chromosome cov-LD score sets written and passed to ldsc.py as --ref-ld-chr and --w-ld-chr" || bad "cov_ldsc run: rc=$rc $(tail -5 <<< "$out")"
has "$calls" "--merge-alleles ${TD}/c1.covld.snplist" && [[ "$(head -1 "${TD}/c1.covld.snplist")" == "SNP	A1	A2" && "$(wc -l < "${TD}/c1.covld.snplist")" -eq 89 ]] \
    && ok "munge restricted to the 88 in-sample SNPs (SNP A1 A2 from the .bim)" || bad "merge-alleles: $calls"
t="$(cat "${TD}/c1.h2_results.tsv" 2>&1)"
has "$t" "method	trait	ancestry	h2_observed	h2_observed_se" && has "$t" "cov_ldsc	efs	LAT1	0.1234	0.0456" \
    && ok "h2_results.tsv: method cov_ldsc and exactly what the (fake) LDSC log printed" || bad "h2 table: $t"
grep -q "covariates	PC1,PC2" "${TD}/c1.covld.1.covld.log" && grep -q "window	100 kb" "${TD}/c1.covld.1.covld.log" \
    && ok "cov-LD log records the covariates (PC1,PC2) and the window" || bad "covld log: $(cat "${TD}/c1.covld.1.covld.log")"

echo "== 2b. cov_ldsc fails closed"
out="$(R --method cov_ldsc --sumstats "${TD}/gwas.tsv" --bfile "${TD}/geno" --ld_wind_kb 100 --output_prefix "${TD}/c2")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "--cov_file (FID IID PC1 PC2 ...) is required for cov_ldsc" && ! ls "${TD}"/c2.covld.* >/dev/null 2>&1 \
    && ok "no --cov_file: stops (admixture LD would stay in the scores) and computes nothing" || bad "no cov: rc=$rc $out"
out="$(R --method cov_ldsc --sumstats "${TD}/gwas.tsv" --bfile "${TD}/geno" --ld_wind_kb 100 --allow_unadjusted --output_prefix "${TD}/c3")"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "WITHOUT covariates (not cov-LDSC proper)" && grep -q "covariates	none" "${TD}/c3.covld.1.covld.log" \
    && ok "--allow_unadjusted runs and says plainly the scores have no covariates" || bad "allow_unadjusted: rc=$rc $(tail -3 <<< "$out")"
out="$(env PATH="${TD}/nofakes:${PATH}" Rscript "$H" --method cov_ldsc --sumstats "${TD}/gwas.tsv" --bfile "${TD}/geno" --cov_file "${TD}/geno.pcs" --ld_wind_kb 100 --output_prefix "${TD}/c4" 2>&1)"; rc=$?
if command -v ldsc.py >/dev/null 2>&1; then echo "  skip ldsc.py is installed here: the missing-ldsc check needs a machine without it"
else
    [[ $rc -ne 0 ]] && has "$out" "ldsc.py not found on PATH" && has "$out" "Nothing was estimated" && ! ls "${TD}"/c4.covld.* >/dev/null 2>&1 \
        && ok "ldsc.py missing: stops before computing any score, says nothing was estimated" || bad "no ldsc: rc=$rc $out"
fi
head -n 8 "${TD}/geno.bim" > "${TD}/two.bim"; cp "${TD}/geno.fam" "${TD}/two.fam"
python3 -c 'import sys; d=open(sys.argv[1],"rb").read(); bps=10; open(sys.argv[2],"wb").write(d[:3+8*bps])' "${TD}/geno.bed" "${TD}/two.bed"
out="$(R --method cov_ldsc --sumstats "${TD}/gwas.tsv" --bfile "${TD}/two" --cov_file "${TD}/geno.pcs" --ld_wind_kb 100 --output_prefix "${TD}/c5")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "missing: 3,4,5" && has "$out" "Give --bfile all 22 autosomes" \
    && ok "genotypes for chromosomes 1-2 only: stops naming the chromosomes ldsc would not find" || bad "partial chrom: rc=$rc $(tail -3 <<< "$out")"
out="$(FAKE_LDSC_NO_H2=1 R --method cov_ldsc --sumstats "${TD}/gwas.tsv" --bfile "${TD}/geno" --cov_file "${TD}/geno.pcs" --ld_wind_kb 100 --output_prefix "${TD}/c6")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "no 'Total Observed scale h2' line" \
    && ok "an LDSC log without the h2 line stops the script (no NA h2 reported as a result)" || bad "no h2 line: rc=$rc $(tail -3 <<< "$out")"

echo "== 2c. local_ancestry_h2 is removed; Popcorn does not fall back to LDSC"
printf 'SNP\tBETA_AFR\tBETA_EUR\nrs1\t0.1\t0.2\n' > "${TD}/tractor.tsv"
out="$(R --method local_ancestry_h2 --tractor_sumstats "${TD}/tractor.tsv" --ancestries AFR,EUR --output_prefix "${TD}/la")"; rc=$?
[[ $rc -ne 0 ]] && ! ls "${TD}"/la.* >/dev/null 2>&1 && (has "$out" "was removed" || has "$out" '"tractor_sumstats" is invalid') \
    && ok "local_ancestry_h2 (the sum of squared Tractor betas) no longer runs and writes nothing" || bad "local_ancestry_h2: rc=$rc $out"
out="$(R --method local_ancestry_h2 --output_prefix "${TD}/la2")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "not a heritability estimate" && has "$out" "--method admix_rg" \
    && ok "the old method name explains why it was removed and points to admix_rg" || bad "la explain: rc=$rc $out"
grep -q 'sum(betas\[valid\]^2)\|sum_beta_sq' "$H" && bad "the squared-beta sum is still in estimate_heritability.R" || ok "no squared-beta sum left in estimate_heritability.R"
if command -v popcorn >/dev/null 2>&1; then echo "  skip popcorn is installed here"
else
    : > "$FAKE_CALLS"
    out="$(R --method cov_ldsc --sumstats "${TD}/gwas.tsv" --bfile "${TD}/geno" --cov_file "${TD}/geno.pcs" --ld_wind_kb 100 \
            --estimate_rg --sumstats2 "${TD}/gwas.tsv" --rg_method popcorn --ld_scores "${TD}/c1.covld." --output_prefix "${TD}/pc")"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "no fallback to another method" && ! grep -q -- "--rg" "$FAKE_CALLS" \
        && ok "rg_method popcorn without popcorn: stops; LDSC --rg is not run in its place" || bad "popcorn: rc=$rc $(tail -3 <<< "$out")"
fi

echo "== 2d. admix_rg (admix-kit r_admix)"
printf 'IID\tbmi\tage\tPC1\n' > "${TD}/ph.tsv"; for i in $(seq 0 39); do printf 'S%d\t%s\t%d\t0.%d\n' "$i" "$((20 + i % 7))" "$((5 + i % 9))" "$i" >> "${TD}/ph.tsv"; done
for e in pgen pvar psam lanc; do : > "${TD}/ad.${e}"; done
for c in 1 2; do for e in pgen pvar psam lanc; do : > "${TD}/adc${c}.${e}"; done; done
J1='{"n": 40, "rg_mode": 0.93, "rg_hpdi(50%)": [0.85, 0.98], "rg_hpdi(95%)": [0.71, 1.0], "rg=1_pval": 0.41}'
out="$(R --method admix_rg --trait_type survival --phenotype "${TD}/ph.tsv" --trait bmi --admix_pfile "${TD}/ad" --output_prefix "${TD}/a0")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "admix_rg refuses trait_type 'survival'" && ! ls "${TD}"/a0.* >/dev/null 2>&1 \
    && ok "survival trait refused (GCTA REML on a quantile-normalised trait is not a time-to-event model)" || bad "survival: rc=$rc $out"
out="$(R --method admix_rg --phenotype "${TD}/ph.tsv" --trait bmi --admix_pfile "${TD}/ad" --output_prefix "${TD}/a0")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "--trait_type is required" && ok "no --trait_type: stops" || bad "no trait_type: rc=$rc $out"
out="$(env PATH="${TD}/nofakes:${PATH}" Rscript "$H" --method admix_rg --trait_type quantitative --phenotype "${TD}/ph.tsv" --trait bmi --admix_pfile "${TD}/ad" --output_prefix "${TD}/a1" 2>&1)"; rc=$?
if command -v admix >/dev/null 2>&1; then echo "  skip admix-kit is installed here"
else [[ $rc -ne 0 ]] && has "$out" "admix not found on PATH" && ok "admix-kit missing: stops, nothing estimated" || bad "no admix: rc=$rc $out"; fi
mv "${TD}/ad.lanc" "${TD}/ad.lanc.x"
out="$(R --method admix_rg --trait_type quantitative --phenotype "${TD}/ph.tsv" --trait bmi --admix_pfile "${TD}/ad" --output_prefix "${TD}/a2")"; rc=$?
mv "${TD}/ad.lanc.x" "${TD}/ad.lanc"
[[ $rc -ne 0 ]] && has "$out" ".lanc" && has "$out" "admix lanc-convert" && ok "no .lanc beside the pfile: stops and names admix lanc-convert" || bad "no lanc: rc=$rc $out"
: > "$FAKE_CALLS"
out="$(FAKE_ADMIX_JSON="$J1" R --method admix_rg --trait_type quantitative --phenotype "${TD}/ph.tsv" --trait bmi --covariates age,PC1 \
        --admix_pfile "${TD}/ad" --ancestry LAT1 --output_prefix "${TD}/a3")"; rc=$?
calls="$(cat "$FAKE_CALLS")"; t="$(cat "${TD}/a3.admix_rg.tsv" 2>&1)"
[[ $rc -eq 0 ]] && has "$calls" "admix admix-grm --pfile ${TD}/ad --out-prefix ${TD}/a3.admix_grm --maf-cutoff 0.005 --her-model mafukb" \
    && has "$calls" "admix genet-cor --pheno ${TD}/a3.admix_pheno.tsv --grm-prefix ${TD}/a3.admix_grm --out-dir ${TD}/a3.admix_rg_est" \
    && has "$calls" "admix summarize-genet-cor --est-dir ${TD}/a3.admix_rg_est --out-prefix ${TD}/a3.admix_rg" \
    && ok "admix-kit called as admix-grm -> genet-cor -> summarize-genet-cor with the documented flags" || bad "admix calls: rc=$rc $calls $(tail -3 <<< "$out")"
[[ "$(head -1 "${TD}/a3.admix_pheno.tsv")" == "IID	bmi	age	PC1" ]] && ok "genet-cor phenotype file: ID, trait, then covariates" || bad "pheno: $(head -1 "${TD}/a3.admix_pheno.tsv")"
has "$t" "admix_rg	bmi	LAT1	40	0.93	[0.85, 0.98]	0.71	1	[0.71, 1]	0.41	NA	NA	ok" && has "$t" "h2 at rg=1 not estimated" \
    && ok "table holds only what admix-kit wrote; h2 at rg=1 NA with the reason (no --admix_snp_info)" || bad "admix table: $t"
: > "$FAKE_CALLS"; : > "${TD}/snp_info.tsv"
J2='{"n": 40, "rg_mode": 0.4, "rg_hpdi(50%)": [[0.1, 0.2], [0.5, 0.7]], "rg_hpdi(95%)": [[0.0, 0.3], [0.4, 0.9]], "rg=1_pval": 0.03, "hsq_est": 0.21, "hsq_stderr": 0.08}'
out="$(FAKE_ADMIX_JSON="$J2" R --method admix_rg --trait_type quantitative --phenotype "${TD}/ph.tsv" --trait bmi --admix_pfile "${TD}/adc@" \
        --admix_snp_info "${TD}/snp_info.tsv" --output_prefix "${TD}/a4")"; rc=$?
calls="$(cat "$FAKE_CALLS")"; t="$(cat "${TD}/a4.admix_rg.tsv" 2>&1)"
[[ $rc -eq 0 ]] && has "$calls" "admix-grm --pfile ${TD}/adc1 --out-prefix ${TD}/a4.admix_grm.part1" && has "$calls" "admix-grm --pfile ${TD}/adc2" \
    && has "$calls" "admix-grm-merge --prefix ${TD}/a4.admix_grm.part --out-prefix ${TD}/a4.admix_grm --n-part 2" \
    && has "$calls" "--weight-file ${TD}/a4.admix_grm.weight.tsv --freq-file ${TD}/snp_info.tsv" \
    && ok "'@' pfile: one admix-grm per chromosome found, merged; --admix_snp_info passes weight + freq files for h2" || bad "per-chrom: rc=$rc $calls"
has "$t" "[0, 0.3] [0.4, 0.9]" && has "$t" "0.21	0.08" && has "$t" "multiple HPD intervals" \
    && ok "multimodal HPDI written as its intervals and flagged; h2 at rg=1 from admix-kit's own hsq_est/hsq_stderr" || bad "multi hpdi: $t"
out="$(FAKE_ADMIX_JSON='{"n": 40, "rg_mode": 0.9}' R --method admix_rg --trait_type quantitative --phenotype "${TD}/ph.tsv" --trait bmi --admix_pfile "${TD}/ad" --output_prefix "${TD}/a5")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "has no rg_hpdi(50%), rg_hpdi(95%), rg=1_pval" && ok "a summary.json missing keys stops the script" || bad "bad json: rc=$rc $out"

echo "== 2e. s_ldxr (S-LDXR)"
printf 'SNP\tCHR\tBP\tA1\tA2\tZ\tN\nrs1\t1\t100\tA\tG\t1.2\t500\n' > "${TD}/eas.txt"; cp "${TD}/eas.txt" "${TD}/eur.txt"
SL=(--sldxr "${F}/s-ldxr.py" --sldxr_python python3 --sldxr_ref_ld "${TD}/ld/base_chr,${TD}/ld/avg_chr" --sldxr_w_ld "${TD}/ld/w_chr"
    --sldxr_frq "${TD}/frq/EAS.,${TD}/frq/EUR." --sldxr_annot "${TD}/an/base.,${TD}/an/avg.")
out="$(R --method s_ldxr --sumstats "${TD}/eas.txt" --sumstats2 "${TD}/eur.txt" --ancestry LAT1 --ancestry2 EUR "${SL[@]}" --output_prefix "${TD}/s0")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "s_ldxr refused for LAT1" && has "$out" "homogeneous LD reference panel" \
    && ok "an admixed stratum (LAT1) is refused: S-LDXR needs a homogeneous reference panel per population" || bad "admixed: rc=$rc $out"
out="$(R --method s_ldxr --sumstats "${TD}/eas.txt" --sumstats2 "${TD}/eur.txt" --ancestry POOLED --ancestry2 EUR "${SL[@]}" --output_prefix "${TD}/s0")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "refused for POOLED" && ok "the POOLED stratum is refused too" || bad "pooled: rc=$rc $out"
# An allowlist (--sldxr_homogeneous_labels, default EUR,AFR,EAS,SAS): AHI, HET and any unknown label fail closed
for lab in AHI HET NEWGROUP; do
    out="$(R --method s_ldxr --sumstats "${TD}/eas.txt" --sumstats2 "${TD}/eur.txt" --ancestry EUR --ancestry2 "$lab" "${SL[@]}" --output_prefix "${TD}/s0")"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "s_ldxr refused for ${lab}" && has "$out" "Accepted labels (--sldxr_homogeneous_labels): EUR, AFR, EAS, SAS" \
        && ok "a stratum not on the homogeneous allowlist (${lab}) is refused" || bad "allowlist ${lab}: rc=$rc $out"
done
out="$(R --method s_ldxr --sumstats "${TD}/eas.txt" --sumstats2 "${TD}/eur.txt" --ancestry EAS --ancestry2 EUR --sldxr_admixed_labels AAC "${SL[@]}" --output_prefix "${TD}/s0")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "--sldxr_admixed_labels was removed" && ok "the old denylist option --sldxr_admixed_labels stops the script" || bad "old denylist: rc=$rc $out"
out="$(R --method s_ldxr --sumstats "${TD}/eas.txt" --sumstats2 "${TD}/eur.txt" --ancestry EAS --ancestry2 EUR --sldxr "${TD}/nope.py" \
        --sldxr_python python3 --sldxr_ref_ld a --sldxr_w_ld b --sldxr_frq c,d --sldxr_annot e --output_prefix "${TD}/s1")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "s-ldxr.py not found at ${TD}/nope.py" && ok "s-ldxr.py missing: stops" || bad "no sldxr: rc=$rc $out"
printf 'SNP\tCHR\tBP\tA1\tA2\tBETA\tN\nrs1\t1\t100\tA\tG\t1.2\t500\n' > "${TD}/noz.txt"
out="$(R --method s_ldxr --sumstats "${TD}/noz.txt" --sumstats2 "${TD}/eur.txt" --ancestry EAS --ancestry2 EUR "${SL[@]}" --output_prefix "${TD}/s2")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "lacks S-LDXR's column(s) Z" && ok "summary statistics without Z: stops naming S-LDXR's columns" || bad "no Z: rc=$rc $out"
: > "$FAKE_CALLS"
out="$(R --method s_ldxr --sumstats "${TD}/eas.txt" --sumstats2 "${TD}/eur.txt" --ancestry EAS --ancestry2 EUR "${SL[@]}" --output_prefix "${TD}/s3")"; rc=$?
calls="$(cat "$FAKE_CALLS")"; t="$(cat "${TD}/s3.s_ldxr.tsv" 2>&1)"
[[ $rc -eq 0 ]] && has "$calls" "--gcor ${TD}/eas.txt ${TD}/eur.txt --ref-ld-chr ${TD}/ld/base_chr ${TD}/ld/avg_chr --w-ld-chr ${TD}/ld/w_chr --frqfile ${TD}/frq/EAS. ${TD}/frq/EUR. --annot ${TD}/an/base. ${TD}/an/avg. --apply-shrinkage 0.5 --save-pseudo-coef --out ${TD}/s3.s_ldxr.txt" \
    && ok "s-ldxr.py --gcor called with the documented flags in the documented order" || bad "sldxr call: rc=$rc $calls $(tail -3 <<< "$out")"
[[ "$(wc -l <<< "$t")" -eq 3 ]] && has "$t" "method	population1	population2	ANNOT	NSNP" && has "$t" "s_ldxr	EAS	EUR	Coding_UCSC" \
    && ok "every annotation row kept, labelled with the two populations" || bad "sldxr table: $t"
out="$(FAKE_SLDXR_DROP=GCOR_SE R --method s_ldxr --sumstats "${TD}/eas.txt" --sumstats2 "${TD}/eur.txt" --ancestry EAS --ancestry2 EUR "${SL[@]}" --output_prefix "${TD}/s4")"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "lacks S-LDXR output column(s) GCOR_SE" && ok "an S-LDXR output missing a documented column stops the script" || bad "sldxr cols: rc=$rc $out"

echo "== 3. static"
k="$(grep -c '^[^#]*run_checked(' "$H")"; u="$(grep -v 'run_checked <- function\|rc <- system(' "$H" | grep -c '^[^#]*[^_a-z]system(')"
[[ "$k" -gt 5 && "$u" -eq 0 ]] && ok "every external call goes through run_checked (${k} sites, 0 bare system())" || bad "system(): $k $u"
out="$(python3 -I "${REPO}/bin/admix_rg_summary.py" --json "${TD}/none.json" --trait t --ancestry a --output "${TD}/x.tsv" 2>&1)"; rc=$?
[[ $rc -eq 1 ]] && has "$out" "admix-kit wrote no" && ok "admix_rg_summary.py: missing JSON exits 1" || bad "summary missing json: $rc $out"

cd / && rm -rf "${TD:?}"
echo ""
echo "${pass} passed, ${failn} failed"
[[ $failn -eq 0 ]]
